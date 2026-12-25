#!/bin/bash
set -eu
"${CXX:-g++}" -std=c++17 -O3 -fPIC -shared "$(dirname "$0")/direct.cpp" -o "$A82_PRIVATE/direct.so"
python3 -B "$(dirname "$0")/build_tight.py"
"${CXX:-g++}" -std=c++17 -O3 -fPIC -shared "$A82_PRIVATE/tight.cpp" -o "$A82_PRIVATE/tight.so"
python3 -B "$(dirname "$0")/gen_last.py"
"${CXX:-g++}" -std=c++17 -O3 -fPIC -shared "$A82_PRIVATE/last.cpp" -o "$A82_PRIVATE/last.so"
"${CXX:-g++}" -std=c++17 -O3 -fPIC -shared "$(dirname "$0")/calendar.cpp" -o "$A82_PRIVATE/sweep.so"
