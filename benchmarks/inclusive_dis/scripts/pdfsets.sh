#!/bin/bash
# Collect LHAPDF sets (member 0 and the .info file) in one directory:
#   pdfsets.sh <directory> SET [SET ...]
# Each set is linked from the first place that has it: LHAPDF_DATA_PATH, LHAPDF's own data directory,
# the set Sherpa ships (share/SHERPA-MC); otherwise it is downloaded from lhapdfsets.web.cern.ch.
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
    curl -sSfL --retry 3 -o "$target/$name.tar.gz" "https://lhapdfsets.web.cern.ch/current/$name.tar.gz"
    # some archives name their members ./<set>/...
    tar -xzf "$target/$name.tar.gz" -C "$target" --wildcards "*$name/$name.info" "*$name/${name}_0000.dat"
    rm "$target/$name.tar.gz"
    echo "$name: downloaded"
  fi
done
