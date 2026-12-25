#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
"${CXX:-g++}" -std=c++17 -O3 -fPIC -shared mixture80.cpp -o libmix80.so
