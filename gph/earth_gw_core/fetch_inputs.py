"""Fetch versioned GWTC-1 products. Use the repository root as working directory."""
import concurrent.futures
import hashlib
import json
import subprocess
from pathlib import Path

CACHE = Path(".research-cache")
RESULTS = Path("results")
CATALOG = "https://gwosc.org/eventapi/json/GWTC-1-confident/"


def fetch(pair):
    url, name = pair
    path = CACHE / name
    if not path.exists():
        temp = path.with_suffix(path.suffix + ".part")
        subprocess.run(["curl", "-fLsS", "--retry", "2", "--max-time", "180",
                        "-o", str(temp), url], check=True)
        temp.replace(path)
    return {"url": url, "file": name, "bytes": path.stat().st_size,
            "sha256": hashlib.sha256(path.read_bytes()).hexdigest()}


def main():
    CACHE.mkdir(exist_ok=True)
    RESULTS.mkdir(exist_ok=True)
    catalog = fetch((CATALOG, "catalog.json"))
    events = json.loads((CACHE / "catalog.json").read_text())["events"]
    detail_url = next(e["jsonurl"] for e in events.values() if e["commonName"] == "GW170814")
    detail = fetch((detail_url, "GW170814.json"))
    detail_event = next(iter(json.loads((CACHE / detail["file"]).read_text())["events"].values()))
    pairs = []
    for event in sorted(e["commonName"] for e in events.values()):
        for directory, name in [
            ("0157/P1800370/005", f"{event}_GWTC-1.hdf5"),
            ("0158/P1900011/001", f"GWTC1_{event}_PSDs.dat"),
            ("0158/P1900040/001", f"GWTC1_{event}_CalEnv.tar.gz")]:
            pairs.append((f"https://dcc.ligo.org/public/{directory}/{name}", name))
    for doc in ("P1900011", "P1900040"):
        pairs.append((f"https://dcc.ligo.org/public/0158/{doc}/001/README.txt", doc + ".txt"))
    for item in detail_event["strain"]:
        if item["duration"] == 32 and item["sampling_rate"] == 4096 and item["format"] == "hdf5":
            pairs.append((item["url"], "strain_" + item["detector"] + ".hdf5"))
    with concurrent.futures.ThreadPoolExecutor(max_workers=3) as pool:
        manifest = [catalog, detail] + list(pool.map(fetch, pairs))
    manifest_path = RESULTS / "input_manifest.json"
    if manifest_path.exists():
        expected = json.loads(manifest_path.read_text())
        if {r["file"]:(r["sha256"],r["url"]) for r in expected} != {r["file"]:(r["sha256"],r["url"]) for r in manifest}:
            raise ValueError("Inputs differ from the recorded data release; keep the old manifest and inspect the changed files.")
    else:
        manifest_path.write_text(json.dumps(manifest, indent=2) + "\n")
    print("Verified", len(manifest), "downloaded files")

if __name__ == "__main__":
    main()
