#!/usr/bin/env bash
set -eu
cd "$(dirname "$0")"
g++ -std=c++17 -O3 -fPIC -shared local.cpp -o local.so
