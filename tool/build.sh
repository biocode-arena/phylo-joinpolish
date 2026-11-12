#!/usr/bin/env bash
set -euo pipefail

cd "$(dirname "$0")"

if [ -z "${CXX:-}" ]; then
  CXX=g++
fi
"$CXX" -std=c++17 -O3 -DNDEBUG -ffast-math -march=native -fopenmp \
  -static-libstdc++ -static-libgcc \
  -Wall -Wextra -Wno-unknown-pragmas \
  treebuilder.cpp -o treebuilder
