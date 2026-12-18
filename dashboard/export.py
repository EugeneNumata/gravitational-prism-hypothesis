"""Export the archived laboratory as a stand-alone, read-only site."""
import argparse
import csv
import io
from html import escape
import json
from pathlib import Path
import subprocess
import tempfile
from urllib.parse import urlparse

ROOT = Path(__file__).resolve().parents[1]


def link(address, title):
    return f'<a href="{escape(address, quote=True)}">{escape(title)}</a>'


def export(destination):
    destination = Path(destination).resolve()
    if destination.exists():
        raise FileExistsError(f'Choose a new output directory: {destination.name}')
    listing = subprocess.check_output(['git', '-C', str(ROOT), 'ls-tree', '-rz', 'HEAD'])
    tracked = {}
    for line in listing.split(b'\0'):
        if not line:
            continue
        fields, name = line.split(b'\t', 1)
        mode, kind, oid = fields.split()
        if kind == b'blob' and mode in (b'100644', b'100755'):
            tracked[name.decode()] = oid.decode()

    def contents(name):
        return subprocess.check_output(['git', '-C', str(ROOT), 'cat-file', 'blob', tracked[name]])

    items = list(csv.DictReader(io.StringIO(contents('results/research_index.csv').decode())))
    destination.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=destination.parent) as work:
        site = Path(work)/'site'
        site.mkdir()
        def asset(relative, title):
            if relative not in tracked or '..' in Path(relative).parts or Path(relative).is_absolute():
                raise ValueError(f'Untracked or invalid evidence path: {relative}')
            path = site/relative
            if not path.exists():
                path.parent.mkdir(parents=True, exist_ok=True)
                path.write_bytes(contents(relative))
            return link(relative, title)

        # Include the Markdown credit chain and pinned references in the offline copy.
        for relative in sorted(tracked):
            if (relative.endswith(('.md', '.cff')) or relative.startswith(('results/open_science/', 'results/curvature/'))
                    or relative in {'results/input_manifest.json', 'results/research_index.csv',
                                    'results/phase_ii/environment.txt', 'docs/run_sources.csv',
                                    'gph_01e_results.txt', 'gph_01e_colored_results.txt', 'geometry_results.txt'}):
                asset(relative, relative)
        runs = {}
        for relative in sorted(tracked):
            path = Path(relative)
            if path.parts[:2] != ('results', 'runs') or path.name != 'run.json':
                continue
            run = json.loads(contents(relative))
            artifacts = [asset(relative, 'run.json')]
            for name in run['artifacts']:
                artifacts.append(asset(str(Path(relative).parent/name), name))
            runs[relative] = ('<details id="'+escape(run['id'])+'"><summary>'+
                              escape(run['id'])+'</summary><p>'+' · '.join(artifacts)+'</p></details>')
        blocks = []
        for item in items:
            evidence = item['linked_experiment']
            if evidence not in runs:
                raise ValueError(f"Missing evidence for {item['id']}")
            rid = Path(evidence).parent.name
            refs = [link(r, urlparse(r).netloc) for r in item['references'].split()
                    if urlparse(r).scheme == 'https']
            blocks.append('<article id="'+escape(item['id'])+'"><h3>'+
                          escape(item['id']+'　'+item['name'])+'</h3><small>'+
                          escape(item['core']+' · '+item['status'])+'</small><p><code>'+
                          escape(item['formula'])+'</code></p><p>'+escape(item['scope'])+'</p><p>'+
                          ' · '.join([link('#'+rid,('関連計算 / ' if item['id'] in ('L07','L08') else '実験結果 / ')+rid),
                                      asset(item['source'],'Code'),*refs])+'</p></article>')
        citations = ' · '.join([asset('CITATION.cff','Citation'),
                                asset('docs/DATA_SOURCES.md','Data credits'),
                                asset('docs/E05_E08_NEGATIVE_RESULT.md','集束の否定的結果'),
                                asset('docs/PHASE_II_REVIEW_JA.md','Phase II'),
                                asset('docs/CURVATURE.md','時空曲率 / Curvature')])
        page = """<!doctype html><html lang="ja"><meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1"><title>GPH Laboratory</title>
<style>body{font:1rem/1.55 system-ui,sans-serif;color:#182e3b;background:#fbfaf7;max-width:72rem;margin:auto;padding:1.3rem}
h1,h2{font-family:Georgia,serif}h1{font-size:2.6rem;margin-bottom:0}h2{border-bottom:1px solid #879ba2}a{color:#00597a;overflow-wrap:anywhere}
article,details{padding:.65rem 1rem;margin:.6rem 0;background:white;border:1px solid #d4dcdf}h3{margin:.3rem 0}small{color:#495e67}
input{padding:.5rem;width:min(90%,27rem)}code{overflow-wrap:anywhere}article:target,details:target{outline:2px solid #a35c22}</style>
<h1>GPH Laboratory</h1><p>公開実験記録 / Research archive · Eugene Numata</p>
<p>仮想装置・物質応答・観測の検証記録。重力波の直接保持と実用発電は未実証です。</p>
<p>Explore the archived evidence offline. Run new experiments with the Python laboratory in the repository.</p>
"""
        page += f'<p>{citations}</p><h2>研究項目 / Research items ({len(items)})</h2>'
        page += '<label>検索 / Search <input type="search" id="q" placeholder="I12, PREM, リング…"></label>'
        page += ''.join(blocks)+f'<h2>実行記録 / Runs ({len(runs)})</h2>'+''.join(runs.values())
        page += """<script>
const q=document.getElementById('q');
q.addEventListener('input',()=>{for(const a of document.querySelectorAll('article'))
  a.hidden=!a.textContent.toLowerCase().includes(q.value.trim().toLowerCase())});
function reveal(){const el=document.getElementById(location.hash.slice(1));if(el?.tagName==='DETAILS')el.open=true}
addEventListener('hashchange',reveal);reveal();
</script></html>"""
        (site/'index.html').write_text(page, encoding='utf-8')
        site.rename(destination)


if __name__ == '__main__':
    cmd = argparse.ArgumentParser(description=__doc__)
    cmd.add_argument('destination', type=Path)
    export(cmd.parse_args().destination)
