#!/bin/bash
# Collect LHAPDF sets (member 0 and the .info file) in one directory:
#   pdfsets.sh <directory> SET [SET ...]
# Each set is linked from the first place that has it: LHAPDF_DATA_PATH, LHAPDF's own data directory,
# the set Sherpa ships (share/SHERPA-MC). Nothing is downloaded: a set that the container lacks stops
# the script.
set -euo pipefail
target=$1
shift
mkdir -p "$target"
places=$(echo "${LHAPDF_DATA_PATH:-}" | tr ':' ' ')
places="$places $(lhapdf-config --datadir 2>/dev/null || true)"
if command -v Sherpa-config > /dev/null; then places="$places $(Sherpa-config --prefix)/share/SHERPA-MC"; fi
for name in "$@"; do
  [ -e "$target/$name/${name}_0000.dat" ] && continue
  found=""
  for place in $places; do
    if [ -e "$place/$name/${name}_0000.dat" ]; then found=$place/$name; break; fi
  done
  if [ -n "$found" ]; then
    ln -sfn "$(realpath "$found")" "$target/$name"
    echo "$name: $found"
  else
    echo "$name: not found in $places" >&2
    echo "The benchmark needs this LHAPDF set in the container (eic_xl has CT14lo and CT14nlo since" >&2
    echo "eic/containers#682, and NNPDF31_nnlo_as_0118_mc with Sherpa), or on LHAPDF_DATA_PATH." >&2
    exit 1
  fi
done
