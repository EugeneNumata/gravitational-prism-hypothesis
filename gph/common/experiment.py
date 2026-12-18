"""Durable run records for the local laboratory; JSON inputs and SI-labelled CSV."""
import csv
import hashlib
import importlib.metadata
import json
import platform
import numpy as np
import subprocess
import sys
import time
import traceback
import uuid
from datetime import datetime, timezone
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
RESULTS = ROOT / "results"

def records(path, rows):
    with path.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0])
        writer.writeheader()
        writer.writerows(rows)

def json_native(value):
    if isinstance(value,np.generic):
        return value.item()
    raise TypeError(f"Unsupported experiment value: {type(value).__name__}")

def run(kind, params, research_id=None):
    from experiments.suite import run_experiment
    run_id = f"{kind}-{uuid.uuid4().hex[:12]}"
    out = RESULTS / "runs" / run_id
    out.mkdir(parents=True)
    start = time.perf_counter()
    doc = dict(id=run_id, research_id=research_id, experiment=kind, inputs=params, seed=params.get("seed",20261218),
               utc=datetime.now(timezone.utc).isoformat(), python=sys.version,
               platform=platform.platform(), machine=platform.machine(), precision="float64 / complex128",
               dependencies={n:importlib.metadata.version(n) for n in
                             ["numpy","scipy","h5py","matplotlib","lalsuite","pyerfa"]},
               source_sha256={str(p.relative_to(ROOT)): hashlib.sha256(p.read_bytes()).hexdigest()
                              for d in ["gph","experiments"] for p in sorted((ROOT/d).rglob("*.py"))},
               git_head=subprocess.check_output(["git","-C",str(ROOT),"rev-parse","HEAD"],text=True).strip())
    try:
        doc["metrics"] = json.loads(json.dumps(run_experiment(kind,params,out),default=json_native,allow_nan=False))
        doc["outcome"] = "completed"
    except Exception:
        doc.update(outcome="failed",error=traceback.format_exc())
        raise
    finally:
        doc["elapsed_s"]=time.perf_counter()-start
        doc["artifacts"]=sorted(p.name for p in out.iterdir())
        pending=out/"run.json.part"
        pending.write_text(json.dumps(doc,indent=2,ensure_ascii=False,allow_nan=False)+"\n")
        pending.replace(out/"run.json")
    return doc
