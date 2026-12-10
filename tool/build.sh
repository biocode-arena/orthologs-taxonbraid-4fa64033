#!/bin/sh
set -eu
CDPATH='' cd -- "$(dirname -- "$0")"
"${CXX:-g++}" -std=c++17 -O3 -march=native -pthread -DNDEBUG main.cpp search.cpp graph.cpp -o taxonbraid
