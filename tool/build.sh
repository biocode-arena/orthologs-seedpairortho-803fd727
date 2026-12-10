#!/usr/bin/env bash
# Compile the C++ homology engine into bin/ inside this tool directory.
set -euo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
mkdir -p "$HERE/bin"
${CXX:-g++} -O3 -std=c++17 -pthread -o "$HERE/bin/ortho_search" "$HERE/src/ortho_search.cpp"
echo "built $HERE/bin/ortho_search"
