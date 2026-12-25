#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
for f in core candidate; do
 g++ -O3 -std=c++17 -fPIC -march=native -shared "$f.cpp" dp68.cpp -o "$f.so"
done
