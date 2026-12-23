#!/bin/bash
# Build MILOU (gitlab.com/eic/mceg/milou) as a 64-bit program without a CERNLIB installation:
#   packlib, mathlib, kernlib  from nanocernlib (in eic_xl; NANOCERNLIB_DIR, default /opt/local)
#   JETSET 7.4                 from the source of eic/pepsi (pepsi/jetseten.F), without its BLOCK DATA
#                              LUDATA, which MILOU brings itself (ludata.f)
#   RLU                        rlu.f next to this script
# MILOU's sources are compiled as they are, with the flags of its Makefile plus those gfortran >= 10
# needs for Fortran 77 of this age.
#
#   build.sh <milou source> <jetseten.F> <install prefix>
# installs <prefix>/bin/milou and the amplitude tables <prefix>/share/milou/*.dat; the objects stay
# in <prefix>/build.
set -euo pipefail
src=$(realpath "$1")
jetset=$(realpath "$2")
prefix=$(realpath -m "$3")
here=$(dirname "$(realpath "$0")")
cernlib=${NANOCERNLIB_DIR:-/opt/local}/lib
FFLAGS="-O2 -g -fno-automatic -fdollar-ok -fno-backslash -finit-local-zero -fno-second-underscore -std=legacy -fallow-argument-mismatch -w"

build=$prefix/build
mkdir -p "$build/bases51" "$prefix/bin" "$prefix/share/milou"
for f in "$src"/bases51/*.f; do
  gfortran -c $FFLAGS -I"$src/bases51" -o "$build/bases51/$(basename "${f%.f}").o" "$f"
done
ar rc "$build/libbases.a" "$build"/bases51/*.o
# the sources of MILOU's Makefile, and calc_kinem2_fixed.f, which it leaves out although fdvcs.f calls it
SOURCES="gdvcs benno_code bsinit calc_kinem2 calc_kinem2_fixed calcphirb smear decdel deceta decnst decpi0 decrho
  define_reso dmy dvcs_end dvcs_ini f2allm fdvcs filllujet forpaw fragpj gener_evt kc_free lorenb8 mcdvcsv1
  pdgcode_reso pxmass qed_isr rambo ranbw readsteer rotations splitp h1stuff ludata print_asc"
for name in $SOURCES; do
  gfortran -c $FFLAGS -I"$src" -o "$build/$name.o" "$src/$name.f"
done
awk '/^ +BLOCK DATA LUDATA/ {skip = 1} !skip {print} skip && /^ +END *$/ {skip = 0}' "$jetset" > "$build/jetset74.F"
gfortran -c $FFLAGS -o "$build/jetset74.o" "$build/jetset74.F"
gfortran -c $FFLAGS -o "$build/rlu.o" "$here/rlu.f"
# MILOU's own bsinit.f takes the place of the one in the BASES library
gfortran -o "$prefix/bin/milou" "$build"/*.o "$build/libbases.a" \
  -L"$cernlib" -lnanocernlib_packlib -lnanocernlib_mathlib
cp "$src"/*.dat "$prefix/share/milou/"
