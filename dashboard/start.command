#!/bin/sh
set -eu
cd "$(dirname "$(perl -MCwd=abs_path -e 'print abs_path(shift)' "$0")")/.."
export MPLBACKEND=Agg MPLCONFIGDIR="$PWD/.research-cache/mpl" VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1
exec .venv/bin/python -m dashboard.server
