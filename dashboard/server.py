"""Private local laboratory. Run with python -m dashboard.server from the repository."""
import csv
import io
import json
import mimetypes
import os
import re
import threading
from http.server import BaseHTTPRequestHandler,ThreadingHTTPServer
from urllib.parse import urlsplit
from pathlib import Path
from gph.common.experiment import ROOT,RESULTS,run
from experiments.suite import DEFAULTS,validate
from .catalog import items,STATES,KIND_SOURCE
LOCK=threading.Lock()
HERE=Path(__file__).resolve().parent
PORT=int(os.getenv("GPH_PORT","8765"))
FILES={"index.html","lab.js","lab.css"}
RUN_RE=r"[a-z_]+-[0-9a-f]{12}"
def history():
    paths=sorted((RESULTS/"runs").glob("*/run.json"),key=lambda p:p.stat().st_mtime,reverse=True)
    return [json.loads(p.read_text()) for p in paths]

class Handler(BaseHTTPRequestHandler):
    def valid_host(self):
        return self.headers.get("Host") in (f"127.0.0.1:{PORT}",f"localhost:{PORT}")
    def send(self,data,typ="application/json; charset=utf-8",code=200):
        if not isinstance(data,bytes): data=json.dumps(data,ensure_ascii=False,allow_nan=False).encode()
        self.send_response(code);self.send_header("Content-Type",typ);self.send_header("Content-Length",str(len(data)))
        self.send_header("X-Content-Type-Options","nosniff");self.send_header("Cache-Control","no-store");self.end_headers()
        self.wfile.write(data)
    def do_GET(self):
        if not self.valid_host(): return self.send_error(403)
        path=urlsplit(self.path).path.strip("/")
        if not path: path="index.html"
        if path in FILES:
            return self.send((HERE/path).read_bytes(),mimetypes.guess_type(path)[0]+"; charset=utf-8")
        if path=="api/lab":
            return self.send(dict(items=items(),defaults=DEFAULTS,states=STATES,runs=history()))
        if path=="tests": return self.send((ROOT/"results/curvature/tests.txt").read_bytes(),"text/plain; charset=utf-8")
        if path.startswith("source/") and path[7:] in KIND_SOURCE:
            return self.send((ROOT/KIND_SOURCE[path[7:]]).read_bytes(),"text/plain; charset=utf-8")
        reports={"curvature":"CURVATURE.md","phase-ii":"PHASE_II_REVIEW_JA.md","phase-ii-register":"PHASE_II_REGISTER.md","capacitor":"CAPACITOR_REVIEW_JA.md","negative":"E05_E08_NEGATIVE_RESULT.md"}
        if path in reports: return self.send((ROOT/"docs"/reports[path]).read_bytes(),"text/plain; charset=utf-8")
        if path=="report":
            return self.send((ROOT/"docs/REVIEW_JA.md").read_bytes(),"text/plain; charset=utf-8")
        if path=="backlog":
            return self.send((ROOT/"RESEARCH_BACKLOG_98.md").read_bytes(),"text/plain; charset=utf-8")
        match=re.fullmatch(r"(artifact|preview)/("+RUN_RE+r")/([a-zA-Z0-9_]+\.(?:csv|png|json|txt|npz))",path)
        if not match: return self.send_error(404)
        action,runid,name=match.groups()
        folder=RESULTS/"runs"/runid
        if not (folder/"run.json").is_file(): return self.send_error(404)
        manifest=json.loads((folder/"run.json").read_text())
        if name not in [*manifest["artifacts"],"run.json"]: return self.send_error(404)
        file=folder/name
        if action=="preview":
            if file.suffix!=".csv": return self.send_error(404)
            with file.open() as stream:
                rows=list(csv.DictReader(stream))
            step=max(1,(len(rows)+299)//300)
            return self.send(dict(total=len(rows),step=step,rows=rows[::step]))
        return self.send(file.read_bytes(),mimetypes.guess_type(name)[0] or "application/octet-stream")
    def do_POST(self):
        if not self.valid_host() or self.path!="/api/run": return self.send_error(403)
        if self.headers.get("Origin") not in (f"http://{self.headers['Host']}",None) or self.headers.get("X-GPH-Run")!="1":
            return self.send_error(403)
        if not LOCK.acquire(blocking=False): return self.send({"error":"別の実験を実行中です。"},code=409)
        try:
            size=int(self.headers.get("Content-Length",0))
            if not 0<size<=4096: raise ValueError("invalid input size")
            body=json.loads(self.rfile.read(size));kind=body["kind"]
            params=validate(kind,body["inputs"])
            ident=body.get("research_id")
            if ident is not None and ident not in {i["id"] for i in items()}: raise ValueError("unknown research ID")
            self.send(run(kind,params,ident))
        except (KeyError,TypeError,ValueError,UnicodeError) as e: self.send({"error":str(e)},code=400)
        except Exception as e: self.send({"error":str(e)},code=500)
        finally: LOCK.release()

if __name__=="__main__":
    os.chdir(ROOT)
    print(f"GPH Laboratory: http://127.0.0.1:{PORT}",flush=True)
    ThreadingHTTPServer(("127.0.0.1",PORT),Handler).serve_forever()
