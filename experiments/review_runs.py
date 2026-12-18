"""Populate each field preset with a result and write the complete review index."""
from dashboard.catalog import items
from experiments.suite import validate
from gph.common.experiment import run
from experiments.index import export

if __name__=="__main__":
    for item in items():
        if item["preset"]:
            run(item["kind"],validate(item["kind"],item["preset"]),item["id"])
    export()
