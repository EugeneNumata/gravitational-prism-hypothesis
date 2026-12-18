# GPH Laboratory / 再現と公開閲覧

The laboratory has two entry points. The static edition works in a browser offline. The Python edition runs experiments on the researcher's computer. Both use the same 98-item research register. For attribution see [data sources](DATA_SOURCES.md). 日本語の研究項目は共通のIDで検索できる。

## Read the archive / 保存結果を閲覧する

From a full Git checkout, use the committed snapshot at HEAD to build a portable, read-only directory with Python 3. No scientific packages are required for the export. The destination must be new. Open its index.html directly, or publish the directory on a static host. Linked code, data tables, figures and archived run records travel with the export. External publications require internet access.

```sh
python3 -m dashboard.export .research-cache/public-lab
```

展開済みの閲覧版なら index.html を開く。各項目の「実験結果」から、入力条件、採用したコードのハッシュ、図、CSVに進める。履歴を含む全実行は下部にある。静的配信に実験実行サーバーは不要。

## Run locally / 手元で実行する

Use a full Git clone. Python 3.9.6 on macOS arm64 was used for the archived runs. The file below pins that environment. Availability of packages and numerical agreement on other platforms may differ. Scientific packages are optional for reading saved results.

```sh
python3 -m venv .venv
. .venv/bin/activate
python -m pip install -r results/phase_ii/environment.txt
export MPLBACKEND=Agg VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1
python -m unittest discover -s tests -v
python -m dashboard.server
```

Open the loopback address printed in the terminal. The local server runs on port 8765 by default. A chosen experiment writes a fresh run directory under results/runs. When hosting an online copy, serve the static directory described above. On macOS, dashboard/start.command starts the configured environment.

## Replay the evidence / 入力を照合して再計算する

```sh
python -m experiments.restore_inputs
python -m experiments.replay_archive
```

restore_inputs verifies byte lengths and SHA-256 for the 40 original products. Files are cached in .research-cache. If an upstream response changes, the checksum discrepancy is reported and the published manifest remains intact. Cache availability matters for observational experiments. The baseline and material examples below run without the GWOSC downloads.

```sh
python -m experiments.run baseline
python -m experiments.run gw_power
python -m experiments.run bulk_response
python -m experiments.run orders
python -m experiments.run curvature
python -m experiments.run brill
```

The replay command uses [run-to-commit mappings](run_sources.csv) and verifies each saved source digest before recomputing. A full Git history is needed. Archived outputs are read in place and new outputs are compared in temporary directories. CSV and summary values are compared with relative tolerance 10⁻⁹ and zero absolute tolerance. Wall times are excluded. Figures are compared as decoded pixels, so different plotting stacks may produce a difference. The optional --current comparison instead uses today's engines. Differences from the historical formats are documented in the [release review](OPEN_SCIENCE_REVIEW.md).
