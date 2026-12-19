#!/bin/bash
# Provide pythia6-eic, the EIC Pythia6 (PYTHIA-RAD-CORR, also known as pythiaeRHIC: Pythia 6.428 with
# RADGEN and the EIC steering-card driver).
#
#   build_pythia6.sh <build directory> <executable to write>
#
# Uses the pythia6-eic on PATH when there is one. Otherwise builds it from source with gfortran:
# the Fortran driver, the Pythia6 and RADGEN sources, and the ten CERNLIB routines they call, taken
# from nanocernlib. The parton distributions come from LHAPDF (LHAGLUE); the steering card of this
# benchmark uses Pythia's internal CTEQ5L, so no LHAPDF set is read.
set -euo pipefail

BUILD=${1:?build directory}
EXE=${2:?executable to write}
PYTHIA6_URL=${PYTHIA6_EIC_URL:-https://gitlab.com/eic/mceg/PYTHIA-RAD-CORR.git}
PYTHIA6_REF=${PYTHIA6_EIC_REF:-46e9820647c781bc55a4d5fdb10f779b47543f2e} # tag 1.3.0
CERNLIB_URL=${NANOCERNLIB_URL:-https://github.com/sly2j/nanocernlib.git}
CERNLIB_REF=${NANOCERNLIB_REF:-55a2f9a4ebea3d2339f54082c20a50d5c9aa842d}

mkdir -p "$BUILD" "$(dirname "$EXE")"

if command -v pythia6-eic > /dev/null; then
  echo "using $(command -v pythia6-eic)"
  ln -sf "$(command -v pythia6-eic)" "$EXE"
  echo "pythia6-eic: $(command -v pythia6-eic)" > "$BUILD/version.txt"
  exit 0
fi

fetch() { # <url> <ref> <directory>
  if [ ! -d "$3/.git" ]; then
    git init -q "$3"
    git -C "$3" remote add origin "$1"
  fi
  git -C "$3" fetch -q --depth 1 origin "$2" || git -C "$3" fetch -q origin
  git -C "$3" checkout -q FETCH_HEAD 2> /dev/null || git -C "$3" checkout -q "$2"
}
fetch "$PYTHIA6_URL" "$PYTHIA6_REF" "$BUILD/PYTHIA-RAD-CORR"
fetch "$CERNLIB_URL" "$CERNLIB_REF" "$BUILD/nanocernlib"

FC=${FC:-gfortran}
# -fno-automatic: the code relies on local variables keeping their values between calls
FFLAGS="-O2 -fno-automatic -fno-second-underscore -std=legacy -fallow-argument-mismatch -w"
SRC=$BUILD/PYTHIA-RAD-CORR
CERN=$BUILD/nanocernlib
OBJ=$BUILD/obj
mkdir -p "$OBJ/pythia" "$OBJ/cern"

compile() { # <object directory> <flags> <sources...>
  local directory=$1 flags=$2
  shift 2
  printf '%s\n' "$@" | xargs -P "${BUILD_JOBS:-4}" -I{} sh -c \
    "$FC $FFLAGS $flags -c \"\$1\" -o \"$directory/\$(basename \"\${1%.*}\").o\"" _ {}
}

compile "$OBJ/pythia" "-I$SRC/include -I$SRC/include/pythia-radcorr" \
  "$SRC"/src/pythia/*.f "$SRC"/src/radcorr/*.f "$SRC"/src/drivers/pythia6-eic.f

compile "$OBJ/cern" "-cpp -I$CERN/mathlib/gen -I$CERN/mathlib/gen/d -I$CERN/packlib/kernlib/kernnum -I$CERN/packlib/kernlib/kerngen" \
  "$CERN"/mathlib/gen/v/ranlux.F "$CERN"/mathlib/gen/v/rnormx.F "$CERN"/mathlib/gen/d/gauss.F \
  "$CERN"/mathlib/gen/n/mtlprt.F "$CERN"/mathlib/gen/n/mtlset.F \
  "$CERN"/packlib/kernlib/kernnum/e104fort/fint.F "$CERN"/packlib/kernlib/kernnum/n001fort/kerset.F \
  "$CERN"/packlib/kernlib/kerngen/tcgen/flpsor.F "$CERN"/packlib/kernlib/kerngen/tcgen/lenocc.F \
  "$CERN"/packlib/kernlib/kerngen/tcgenc/abend.F

# Nuclear parton distributions (EPS09, called for nuclear beams only) are not built
cat > "$OBJ/structa.f" << 'EOF'
      SUBROUTINE STRUCTA(X,Q,A,UPV,DNV,USEA,DSEA,STR,CHM,BOT,TOP,GLU)
      IMPLICIT DOUBLE PRECISION (A-H,O-Z)
      WRITE(*,*) 'STRUCTA: nuclear PDFs are not available in this build'
      STOP 1
      END
EOF
$FC $FFLAGS -c "$OBJ/structa.f" -o "$OBJ/structa.o"

$FC -o "$EXE" "$OBJ"/pythia/*.o "$OBJ"/cern/*.o "$OBJ/structa.o" \
  -L"$(lhapdf-config --libdir)" -Wl,-rpath,"$(lhapdf-config --libdir)" -lLHAPDF
{
  echo "PYTHIA-RAD-CORR: $PYTHIA6_URL $(git -C "$SRC" rev-parse HEAD)"
  echo "nanocernlib: $CERNLIB_URL $(git -C "$BUILD/nanocernlib" rev-parse HEAD)"
  echo "compiler: $($FC --version | head -n 1)"
} > "$BUILD/version.txt"
echo "built $EXE"
