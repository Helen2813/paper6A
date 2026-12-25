#!/usr/bin/env bash
set -euo pipefail
umask 077
cd "$(dirname "$0")"
OLD_REPO="$PWD"
mode=${1:-check}
case "$mode" in check|rotterdam|actg|tcga|all) ;; *) echo "Expected check, rotterdam, actg, tcga or all"; exit 2;; esac
unset PYTHONOPTIMIZE PYTHONPATH ONLY_ROT
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 MKL_NUM_THREADS=1
python3 -c 'import sys;sys.exit(0 if __debug__ else "Optimization disabled checks")'
if [[ -e SHA256SUMS ]];then sha256sum --quiet -c SHA256SUMS;fi
D=$(mktemp -d "${TMPDIR:-/tmp}/joint84.XXXXXXXX")
D=$(cd "$D" && pwd)
echo "Private work (retain locally): $D"
export ROOT=$D/src WORK=$D/work A82_PRIVATE=$D/build A71_PRIVATE=$D/held A71_IN=$D/inputs
mkdir "$ROOT" "$WORK" "$A82_PRIVATE" "$A71_PRIVATE" "$A71_IN" "$WORK/public"
cp -R km84.csv km84.py a71 a72 a73 a75 a76 a79 a82 a83 "$ROOT/"
cd "$ROOT"
export PYTHONPATH="$ROOT/a82/src:$ROOT/a82/three:$ROOT/a82/separate:$ROOT/a79/src"
fetch(){
 if [[ -n "${DATA_DIR:-}" ]];then cp "$DATA_DIR/$1" "$3"; else curl -fLsS --max-time 240 --retry 2 "$2" -o "$3";fi
}
python3 a79/src/catalog.py
bash a72/common/build.sh & p1=$!
bash a72/budget/compile.sh & p2=$!
bash a75/run/build.sh & p3=$!
cp -R a79/a80/weighted "$WORK/"
bash "$WORK/weighted/build.sh" & p4=$!
bash a82/src/build.sh
wait "$p1";wait "$p2";wait "$p3";wait "$p4"
echo 'Built from source'
if python3 -O a83/mode.py >"$WORK/disabled" 2>&1;then exit 1;fi
grep -q 'Disable Python optimization' "$WORK/disabled"
if [[ $mode == check || $mode == all ]];then
 python3 a75/run/synthetic.py
 cmp "$WORK/solver_qc.json" a75/results/solver_qc.json
 python3 "$WORK/weighted/test_mixture80.py" > "$WORK/control.json"
 cmp "$WORK/control.json" a79/a80/weighted/control.json
 for i in audit:check small:small stress:stress;do
  python3 "a83/${i%:*}.py" > "$WORK/${i#*:}.json"
  cmp "$WORK/${i#*:}.json" "a83/${i#*:}.json"
 done
 python3 a82/three/technical.py > "$WORK/three.json"
 cmp "$WORK/three.json" a82/three/technical.json
 python3 a82/src/test_last.py > "$WORK/test_last.json"
 cmp "$WORK/test_last.json" a82/results/test_last.json
 echo 'OFFLINE PASS'
fi
if [[ $mode == actg || $mode == all ]];then
 export ACTG_ARCHIVE="$WORK/speff2trial_1.0.5.tar.gz"
 fetch speff2trial_1.0.5.tar.gz https://cran.r-project.org/src/contrib/speff2trial_1.0.5.tar.gz "$ACTG_ARCHIVE"
 (cd a72;mv out expected;mkdir out;python3 actg/trial.py;for f in split scores pairs regret;do cmp "expected/actg_$f.csv" "out/actg_$f.csv";done)
 echo 'ACTG PASS'
fi
if [[ $mode != check && $mode != actg ]];then
 fetch rotterdam.csv https://vincentarelbundock.github.io/Rdatasets/csv/survival/rotterdam.csv "$WORK/rotterdam.csv"
 python3 a79/src/fit81.py
 cmp a79/a81/scores.sha "$WORK/p81/scores.sha"
 ONLY_ROT=1 python3 a79/src/multi.py
 python3 a79/src/extra.py
 python3 a79/src/oracle.py "$WORK" > "$WORK/p81/oracle.json"
 for f in a79/a81/results/*;do cmp "$f" "$WORK/p81/${f##*/}";done
 python3 a82/separate/separate.py "$WORK" > "$WORK/separate.json"
 cmp a82/separate/summary.json "$WORK/separate.json"
 python3 a83/rot.py > "$WORK/rot.json"
 cmp a83/rot.json "$WORK/rot.json"
 python3 km84.py "$WORK/rotterdam.csv" > "$WORK/km.csv"
 cmp km84.csv "$WORK/km.csv"
 echo 'ROTTERDAM PASS'
fi
if [[ $mode == tcga || $mode == all ]];then
 fetch cdr.xlsx https://pmc-oa-opendata.s3.amazonaws.com/PMC6066282.1/NIHMS978596-supplement-1.xlsx "$A71_PRIVATE/blinded.xlsx"
 echo "$(cat a71/locked/cdr.sha)  $A71_PRIVATE/blinded.xlsx"|sha256sum -c -
 (cd "$A71_IN"
 if [[ -n "${TCGA_DIR:-}" ]];then cp "$TCGA_DIR"/{blca,cesc,hnsc,lgg,lihc,sarc,stad,thca,ucec}.tsv .;else python3 "$OLD_REPO/verify_inputs.py" "$A71_IN" --fetch;fi
 sha256sum -c "$ROOT/a71/locked/inputs.sha256"
 python3 "$ROOT/a71/src/raw.py"; python3 "$ROOT/a71/src/prep.py")
 (cd a71;mv outputs expected;mkdir outputs;bash src/pipeline.sh;for f in expected/*.csv;do cmp "$f" "outputs/${f##*/}";done)
 python3 -u a79/src/run79.py
 python3 a79/src/analyze.py
 for f in a79/results/*.csv;do cmp "$f" "$WORK/public/${f##*/}";done
 python3 a79/src/multi.py
 python3 a79/src/ucec.py
 for f in a79/a80/results/*.csv;do cmp "$f" "$WORK/p80/${f##*/}";done
 python3 a79/src/ucec12.py > "$WORK/example12.json"
 cmp a79/a80/example12.json "$WORK/example12.json"
 python3 a82/three/search.py "$WORK/table.csv"
 cmp a82/three/table.csv "$WORK/table.csv"
 for task in study refine last;do python3 -u a82/src/$task.py;done
 for f in detail.csv refined.csv last.json;do cmp "a82/results/$f" "$A82_PRIVATE/$f";done
 python3 a82/src/tables.py "$A82_PRIVATE"
 for f in all counts ten;do cmp a82/results/$f.csv "$A82_PRIVATE/$f.csv";done
 for f in real reverse;do python3 a83/$f.py > "$WORK/$f.json";cmp a83/$f.json "$WORK/$f.json";done
 echo 'TCGA PASS'
fi
