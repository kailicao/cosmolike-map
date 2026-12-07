#!/usr/bin/env bash
# Build the June 2025 core (cocoa aa1530b2) with the June 2025 Roman interfaces
# (cocoa_roman_real 8a13be5, cocoa_roman_fourier 407a35a), as their MakefileCosmolike
# (-O3 -march=native, strict IEEE, OpenMP), carma 0.6.7. Usage: build25.sh <real|fourier>
set -euo pipefail
T="$(cd "$(dirname "$0")/.." && pwd)"   # build/trace
W="${1:?real|fourier}"
ROOT=$T/root25; CODE=$ROOT/external_modules/code; OUT=$T/c25-$W
# This computer's compilers and libraries, if any (build/env.sh, not in git).
HERE="$(dirname "$T")"; [ -f "$HERE/env.sh" ] && . "$HERE/env.sh"
mkdir -p "$OUT"; cd "$OUT"
FP="-O3 -march=native -fno-fast-math -fno-associative-math -frounding-math -fopenmp -ftrapping-math -fsignaling-nans"
INC="-I $ROOT/.local/include -I $CODE -I /usr/include/hdf5/serial"
DEFS="-DHAVE_INLINE -DGSLLIB -DLOG_USE_COLOR -DHDF5LIB"
PYINC="$(python3 -m pybind11 --includes) -I $(python3 -c "import numpy;print(numpy.get_include())")"
CSRC="cfftlog/cfftlog.c cfftlog/utils_complex.c cfftlog/utils.c cfastpt/cfastpt.c cfastpt/utils_complex_cfastpt.c
cfastpt/utils_cfastpt.c cosmolike/basics.c cosmolike/bias.c cosmolike/baryons.c cosmolike/cosmo3D.c cosmolike/cosmo2D.c
cosmolike/halo.c cosmolike/IA.c cosmolike/radial_weights.c cosmolike/redshift_spline.c cosmolike/structs.c
cosmolike/pt_cfastpt.c log.c/src/log.c"
CPPSRC="cosmolike/generic_interface.cpp cosmolike/cosmo2D_wrapper.cpp"
for f in $CSRC; do gcc -std=gnu99 $FP $INC $DEFS -fPIC -c "$CODE/$f" -o "$(basename "${f%.c}").o" & done; wait
for f in $CPPSRC; do g++ -std=c++20 $FP $INC $DEFS -DARMA -DARMA_DONT_PRINT_FAST_MATH_WARNING -DPYBIND11 $PYINC -fPIC -c "$CODE/$f" -o "$(basename "${f%.cpp}").o" & done; wait
g++ -std=c++20 $FP $INC $DEFS -DARMA -DARMA_DONT_PRINT_FAST_MATH_WARNING -DPYBIND11 $PYINC -DCOBAYA_SAMPLER \
  -shared -fPIC -o cosmolike_roman_${W}_interface.so *.o "$T/iface25/${W}_interface.cpp" \
  -Wl,-rpath,'$ORIGIN' -L$HERE/root/.local/lib -Wl,-rpath,$HERE/root/.local/lib -L/usr/lib -ldl -llapack -lblas -larpack -larmadillo -lgsl -lgslcblas -lfftw3 \
  -lspdlog -lfmt -L/usr/lib/x86_64-linux-gnu/hdf5/serial -lhdf5 -lm
rm -f ./*.o
echo "built $OUT/cosmolike_roman_${W}_interface.so"
