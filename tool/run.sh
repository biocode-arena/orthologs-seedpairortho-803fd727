#!/usr/bin/env bash
# usage: run.sh <proteomes.tar> <out.tsv> <threads>
# Writes a headerless TSV (group_id, protein_id) covering every input protein exactly once.
set -euo pipefail
if [ "$#" -lt 2 ]; then
  echo "usage: $0 <proteomes.tar> <out.tsv> <threads>" >&2
  exit 2
fi
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
TAR="$(cd "$(dirname "$1")" && pwd)/$(basename "$1")"
OUT_DIR="$(cd "$(dirname "$2")" && pwd)"
OUT="$OUT_DIR/$(basename "$2")"
THREADS="${3:-1}"
if ! [[ "$THREADS" =~ ^[0-9]+$ ]] || [ "$THREADS" -lt 1 ]; then THREADS=1; fi
if [ ! -x "$HERE/bin/ortho_search" ] || [ "$HERE/src/ortho_search.cpp" -nt "$HERE/bin/ortho_search" ]; then
  "$HERE/build.sh" >&2
fi
exec python3 "$HERE/src/orthogroups.py" "$TAR" "$OUT" "$THREADS"
