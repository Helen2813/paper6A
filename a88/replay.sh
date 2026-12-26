#!/usr/bin/env bash
# A88. Invoke one phase at a time, with the tagged RC3 root as working directory.
# The caller MUST compare each generated output to expected.pairs before checkpointing.
# Scientific files are never changed. Isolated scratch avoids breaking other branches.
set -euo pipefail
umask 077
unset PYTHONOPTIMIZE PYTHONPATH ONLY_ROT
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 MKL_NUM_THREADS=1
export PYTHONUNBUFFERED=1
PHASE=$1
HERE=$(cd "$(dirname "$0")" && pwd -P)
: "$ROOT" "$WORK" "$A71_PRIVATE" "$A71_IN" "$A82_PRIVATE"
python3 -B - <<'PY'
import os
from pathlib import Path
if not __debug__: raise RuntimeError("Python optimization is not allowed")
code=Path.cwd().resolve()
v=[Path(os.environ[n]).resolve() for n in ('ROOT','WORK','A71_PRIVATE','A71_IN','A82_PRIVATE')]
if not (code/'SHA256SUMS').is_file() or not (code/'run.sh').is_file():
    raise RuntimeError('Expected working directory = original verified RC3')
if len(set(v))!=5 or any(code==d or code in d.parents or d in code.parents for d in v):
    raise RuntimeError('Use five distinct private scratch folders outside the original release')
PY
export PYTHONPATH="$ROOT/a82/src:$ROOT/a82/three:$ROOT/a82/separate:$ROOT/a79/src"
printf '\nA88 / %s\n' "$PHASE"
if [[ "$PHASE" = build ]]; then
  sha256sum --quiet -c SHA256SUMS
  mkdir -p "$ROOT" "$WORK/public" "$A82_PRIVATE" "$A71_PRIVATE" "$A71_IN"
  cp -R km84.csv km84.py a71 a72 a73 a75 a76 a79 a82 a83 "$ROOT/"
fi
cd "$ROOT"
case "$PHASE" in
build)
  python3 a79/src/catalog.py
  echo "C++ / A72 core"
  bash a72/common/build.sh
  bash a72/budget/compile.sh
  echo "C++ / A75 and A80"
  bash a75/run/build.sh
  cp -R a79/a80/weighted "$WORK/"
  bash "$WORK/weighted/build.sh"
  echo "C++ / A82"
  bash a82/src/build.sh
  if python3 -O a83/mode.py >"$WORK/disabled" 2>&1; then exit 1; fi
  grep -q 'Disable Python optimization' "$WORK/disabled"
  ;;
offline)
  echo "A75 / synthetic"
  python3 a75/run/synthetic.py
  cmp "$WORK/solver_qc.json" a75/results/solver_qc.json
  echo "A80 / mixture"
  python3 "$WORK/weighted/test_mixture80.py" > "$WORK/control.json"
  cmp "$WORK/control.json" a79/a80/weighted/control.json
  for i in audit:check small:small stress:stress; do
    echo "A83 / $i"
    python3 "a83/${i%:*}.py" > "$WORK/${i#*:}.json"
    cmp "$WORK/${i#*:}.json" "a83/${i#*:}.json"
  done
  echo "A82 / three models and calendar check"
  python3 a82/three/technical.py > "$WORK/three.json"
  cmp "$WORK/three.json" a82/three/technical.json
  python3 a82/src/test_last.py > "$WORK/test_last.json"
  cmp "$WORK/test_last.json" a82/results/test_last.json
  ;;
actg)
  export ACTG_ARCHIVE="$WORK/speff2trial_1.0.5.tar.gz"
  cp "$DATA_DIR/speff2trial_1.0.5.tar.gz" "$ACTG_ARCHIVE"
  mkdir -p "$WORK/actg72/out"
  cp -R a72/actg a72/common a72/LOCK_ACTG "$WORK/actg72/"
  cd "$WORK/actg72"
  python3 actg/trial.py
  ;;
rot_fit)
  cp "$DATA_DIR/rotterdam.csv" "$WORK/rotterdam.csv"
  python3 a79/src/fit81.py
  ;;
rot)
  echo "A81 / joint"
  ONLY_ROT=1 python3 a79/src/multi.py
  python3 a79/src/extra.py
  python3 a79/src/oracle.py "$WORK" > "$WORK/p81/oracle.json"
  echo "A82 / separate"
  python3 a82/separate/separate.py "$WORK" > "$WORK/separate.json"
  python3 a83/rot.py > "$WORK/rot.json"
  python3 km84.py "$WORK/rotterdam.csv" > "$WORK/km.csv"
  ;;
tcga_data)
  cp "$DATA_DIR/cdr.xlsx" "$A71_PRIVATE/blinded.xlsx"
  echo "$(cat a71/locked/cdr.sha)  $A71_PRIVATE/blinded.xlsx" | sha256sum -c -
  cd "$A71_IN"
  for tumor in blca cesc hnsc lgg lihc sarc stad thca ucec; do
    if ! [[ "$TCGA_DIR/$tumor.tsv" -ef "$tumor.tsv" ]]; then cp "$TCGA_DIR/$tumor.tsv" "$tumor.tsv"; fi
  done
  sha256sum -c "$ROOT/a71/locked/inputs.sha256"
  python3 "$ROOT/a71/src/raw.py"
  python3 "$ROOT/a71/src/prep.py"
  ;;
tcga_fit)
  mkdir -p "$WORK/tcga71/outputs"
  cp -R a71/src a71/locked a71/FREEZE.sha a71/LOCK71 "$WORK/tcga71/"
  cd "$WORK/tcga71"
  sha256sum -c FREEZE.sha
  sha256sum -c LOCK71 >/dev/null
  bash src/build.sh
  python3 -B src/independent.py
  python3 -B src/tests.py
  python3 -uB src/prepare.py
  echo 'All predictions sealed'
  sha256sum outputs/predictions.sha.csv
  ;;
tcga_eval)
  cd "$WORK/tcga71"
  python3 -uB src/eval71.py
  python3 -uB src/analyze71.py
  ;;
mask)
  if [[ "$(uname -s)" == Darwin ]]; then
    python3 -u "$HERE/port/spawn79.py"
  else
    python3 -u a79/src/run79.py
  fi
  python3 a79/src/analyze.py
  ;;
multi)
  python3 a79/src/multi.py
  python3 a79/src/ucec.py
  python3 a79/src/ucec12.py > "$WORK/example12.json"
  python3 a82/three/search.py "$WORK/table.csv"
  ;;
study) python3 -u a82/src/study.py ;;
refine) python3 -u a82/src/refine.py ;;
last)
  python3 -u a82/src/last.py
  python3 a82/src/tables.py "$A82_PRIVATE"
  ;;
audit)
  for f in real reverse; do
    echo "A83 / $f"
    python3 "a83/$f.py" > "$WORK/$f.json"
  done
  ;;
*) echo 'Unknown A88 phase' >&2; exit 2 ;;
esac
