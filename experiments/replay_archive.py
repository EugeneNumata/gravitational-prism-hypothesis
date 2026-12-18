"""Replay recorded input sets and compare numerical artifacts in disposable storage."""
import argparse
import subprocess
import sys
import csv
import hashlib
import json
import math
import os
from pathlib import Path
import tempfile

import numpy as np

from experiments.suite import run_experiment
from gph.common.experiment import ROOT, RESULTS, json_native


def equivalent(actual, expected):
    if isinstance(expected, dict):
        return actual.keys() == expected.keys() and all(
            equivalent(actual[k], v) for k, v in expected.items())
    if isinstance(expected, list):
        return len(actual) == len(expected) and all(
            equivalent(a, b) for a, b in zip(actual, expected))
    if actual == expected:
        return True
    try:
        return math.isclose(float(actual), float(expected), rel_tol=1e-9, abs_tol=0.0)
    except (ValueError, TypeError):
        return False


def artifact_matches(new, saved):
    if saved.suffix == '.npz':
        with np.load(new, allow_pickle=False) as a, np.load(saved, allow_pickle=False) as b:
            return set(a.files) == set(b.files) and all(
                a[k].shape == b[k].shape and np.allclose(a[k], b[k], rtol=1e-9, atol=0, equal_nan=True)
                for k in b.files)
    if saved.suffix == '.csv':
        with new.open() as a, saved.open() as b:
            left, right = csv.DictReader(a), csv.DictReader(b)
            if left.fieldnames != right.fieldnames:
                return False
            def scientific_rows(reader):
                return [{k: v for k, v in row.items() if k != 'wall_s_three_solves'} for row in reader]
            return equivalent(scientific_rows(left), scientific_rows(right))
    if saved.suffix == '.json':
        return equivalent(json.loads(new.read_text()), json.loads(saved.read_text()))
    if saved.suffix == '.png':
        # Compare decoded pixel arrays, independently of PNG metadata/compression.
        from matplotlib.image import imread
        return np.array_equal(imread(new), imread(saved))
    return new.read_bytes() == saved.read_bytes()


def restore_code(revision, dest):
    files = subprocess.check_output(
        ['git', 'ls-tree', '-r', '--name-only', revision], text=True).splitlines()
    for name in files:
        if not (name.endswith('.py') or ('/' not in name and name.endswith('_results.txt'))):
            continue
        out = dest/name
        out.parent.mkdir(parents=True, exist_ok=True)
        out.write_bytes(subprocess.check_output(['git', 'show', revision+':'+name]))
    (dest/'.research-cache').symlink_to(ROOT/'.research-cache', target_is_directory=True)
    (dest/'results').symlink_to(RESULTS, target_is_directory=True)


def archived_metrics(record, revision, checkout, dest):
    if not checkout.exists():
        checkout.mkdir()
        restore_code(revision, checkout)
    for name, digest in record['source_sha256'].items():
        if hashlib.sha256((checkout/name).read_bytes()).hexdigest() != digest:
            raise ValueError(f'Source checksum mismatch: {name}')
    script = """import json, sys
from pathlib import Path
from experiments.suite import run_experiment
def json_native(value): return value.item()
record=json.loads(sys.argv[1])
value=run_experiment(record['experiment'],record['inputs'],Path(sys.argv[2]))
print(json.dumps(value,default=json_native,allow_nan=False))"""
    raw = subprocess.check_output([sys.executable, '-c', script, json.dumps(record), str(dest)], cwd=checkout)
    return json.loads(raw.decode().splitlines()[-1])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--current', action='store_true', help='Compare current-engine outputs with historical records')
    args = parser.parse_args()
    os.chdir(ROOT)
    cache = ROOT / '.research-cache'
    manifest = json.loads((RESULTS / 'input_manifest.json').read_text())
    for row in manifest:
        data = (cache / row['file']).read_bytes()
        if len(data) != row['bytes'] or hashlib.sha256(data).hexdigest() != row['sha256']:
            raise ValueError('Input differs from the archived product: ' + row['file'])
    print(f'{len(manifest)} input sizes and SHA-256 digests verified', flush=True)
    failures = []
    with (ROOT/'docs/run_sources.csv').open() as file:
        revisions = {r['run_id']: r['source_commit'] for r in csv.DictReader(file)}
    missing = [i for i in revisions if not (RESULTS/'runs'/i/'run.json').is_file()]
    if missing:
        raise FileNotFoundError('Missing archived runs: ' + ', '.join(missing))
    with tempfile.TemporaryDirectory(dir=cache) as code_dir:
        for path in sorted((RESULTS / 'runs').glob('*/run.json')):
            record = json.loads(path.read_text())
            if record['id'] not in revisions or record['outcome'] != 'completed':
                continue
            with tempfile.TemporaryDirectory(dir=cache) as tmp:
                dest = Path(tmp)
                if args.current:
                    metrics = run_experiment(record['experiment'], record['inputs'], dest)
                else:
                    revision = revisions[record['id']]
                    metrics = archived_metrics(record, revision, Path(code_dir)/revision, dest)
                metrics = json.loads(json.dumps(metrics, default=json_native, allow_nan=False))
                differences = [] if equivalent(metrics, record['metrics']) else ['summary metrics']
                for file in record['artifacts']:
                    if not (dest/file).is_file() or not artifact_matches(dest/file, path.parent/file):
                        differences.append(file)
                print(record['id'], 'differences: '+', '.join(differences) if differences else 'MATCH', flush=True)
                failures.extend((record['id'], d) for d in differences)
    return bool(failures)


if __name__ == '__main__':
    raise SystemExit(main())
