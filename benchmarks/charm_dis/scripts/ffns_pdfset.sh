#!/bin/bash
# The three-flavour LHAPDF set of the boson-gluon-fusion reference and of the massive Sherpa sample:
#   ffns_pdfset.sh <pdfsets.sh of the inclusive benchmark> <directory> SET [SET ...]
#
# THE ONE DOWNLOAD OF THIS REPOSITORY'S DIS BENCHMARKS. Each set is first looked for in the container
# with the inclusive benchmark's pdfsets.sh (LHAPDF_DATA_PATH, LHAPDF's data directory, Sherpa's
# share), which links it and downloads nothing. Only a set that is not there is fetched from
# lhapdfsets.web.cern.ch (member 0 and the .info file): eic_xl does not have
# NNPDF31_nnlo_pch_as_0118_nf_3. Once the container ships it, the download branch is not reached and
# can be deleted.
set -euo pipefail
link=$1
target=$2
shift 2
mkdir -p "$target"
for name in "$@"; do
  if bash "$link" "$target" "$name" 2> /dev/null; then continue; fi
  url=https://lhapdfsets.web.cern.ch/current/$name.tar.gz
  echo "$name: not in the container, downloading $url" >&2
  curl -sSfL --retry 3 -o "$target/$name.tar.gz" "$url"
  # the archive names its members ./<set>/...
  tar -xzf "$target/$name.tar.gz" -C "$target" --wildcards "*$name/$name.info" "*$name/${name}_0000.dat"
  rm "$target/$name.tar.gz"
  echo "$name: downloaded from $url"
done
