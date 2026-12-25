#!/usr/bin/env bash
set -euo pipefail
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
sha256sum -c FREEZE.sha
sha256sum -c LOCK71 >/dev/null
bash src/build.sh
python3 -B src/independent.py
python3 -B src/tests.py
python3 -uB src/prepare.py
echo 'All predictions sealed'
sha256sum outputs/predictions.sha.csv
python3 -uB src/eval71.py
python3 -uB src/analyze71.py
