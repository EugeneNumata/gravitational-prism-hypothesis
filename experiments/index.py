"""Export exact ID mapping and evidence pointers from the local laboratory."""
import json
from dashboard.catalog import items,KIND_SOURCE
from gph.common.experiment import RESULTS,records
def export():
    runs=[(p,json.loads(p.read_text())) for p in sorted((RESULTS/"runs").glob("*/run.json"),
                                                        key=lambda p:p.stat().st_mtime,reverse=True)]
    rows=[]
    for item in items():
        kind=item["kind"]
        selected=next((p for p,r in runs if r["experiment"]==kind and r["outcome"]=="completed"
                      and all(r["inputs"].get(k)==v for k,v in item["preset"].items())),None)
        rows.append(dict(id=item["id"],name=item["title"],feasibility=item["feasibility"],core=item["core"],
                         status=item["status"],formula=item["formula"],scope=item["note"],source=KIND_SOURCE[kind],
                         linked_experiment=str(selected.relative_to(RESULTS.parent)) if selected else "",
                         references=" ".join(item["refs"].values())))
    records(RESULTS/"research_index.csv",rows)
if __name__=="__main__": export()
