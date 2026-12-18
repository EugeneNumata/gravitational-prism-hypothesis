import argparse
import json
from gph.common.experiment import run
from experiments.suite import DEFAULTS,validate

if __name__=="__main__":
    cli=argparse.ArgumentParser()
    cli.add_argument("kind",choices=[*DEFAULTS,"all"])
    cli.add_argument("--inputs",default="{}")
    a=cli.parse_args()
    for kind in (DEFAULTS if a.kind=="all" else [a.kind]):
        doc=run(kind,validate(kind,json.loads(a.inputs)))
        print(doc["id"],round(doc["elapsed_s"],3),doc["metrics"],flush=True)
