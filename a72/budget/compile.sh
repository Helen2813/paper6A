#!/usr/bin/env bash
set -eu
cd "$(dirname "$0")"
bash build_local.sh
g++ -O3 -fPIC -std=c++17 -shared path.cpp -o path.so
