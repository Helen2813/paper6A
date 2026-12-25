set -eu
python3 -B "$(dirname "$0")/makeprefix.py"
g++ -std=c++17 -shared -fPIC -O3 -march=native "$WORK/prefix75.cpp" -o "$WORK/prefix75.so"
g++ -std=c++17 -shared -fPIC -O3 "$ROOT/a73/extra/ledger.cpp" -o "$ROOT/a73/extra/libledger.so"
