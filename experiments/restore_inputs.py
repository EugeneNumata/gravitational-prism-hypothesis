"""Restore the published input manifest to the local data cache."""
import hashlib
import json
from pathlib import Path
import shutil
import tempfile
from urllib.request import urlopen

ROOT = Path(__file__).resolve().parents[1]


def matches(path, row):
    return (path.is_file() and path.stat().st_size == row['bytes']
            and hashlib.sha256(path.read_bytes()).hexdigest() == row['sha256'])


def restore():
    cache = ROOT/'.research-cache'
    cache.mkdir(exist_ok=True)
    rows = json.loads((ROOT/'results/input_manifest.json').read_text())
    for row in rows:
        name = row['file']
        if Path(name).name != name:
            raise ValueError('Expected a single filename in the archived manifest')
        path = cache/name
        if path.exists():
            if not matches(path, row):
                raise ValueError(f'Checksum mismatch for existing {name}. Preserve it for comparison.')
            continue
        with tempfile.TemporaryDirectory(dir=cache) as tmp:
            partial = Path(tmp)/name
            with urlopen(row['url'], timeout=180) as response, partial.open('wb') as output:
                shutil.copyfileobj(response, output)
            if not matches(partial, row):
                raise ValueError(f'Upstream response differs from the archived {name}')
            partial.replace(path)
    print(f'Verified {len(rows)} versioned input files.')


if __name__ == '__main__':
    restore()
