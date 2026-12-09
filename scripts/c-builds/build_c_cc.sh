#!/usr/bin/env bash
# Build cocoa_roman_real's interface module out of tree, as its
# interface/MakefileCosmolike does, with the floating-point flags of a variant
# and, optionally, another compiler than the reference GCC 13.2.0.
# Usage: build_c_cc.sh <variant> [compiler]   (through its link in build/, as build_c.sh)
#   variant:  default | nofma | O0 | fastmath
#   compiler: gcc13 (the reference, the default) | gcc12 | gcc11 | nvhpc | icc | iccc (icc for
#             the C files, GCC 13.2 for the C++) | icx
# Output: build/c-<variant>/cosmolike_roman_real_interface.so with no compiler
#         named (as before), else build/c-<variant>-<compiler>/..., so that a
#         rebuild with another compiler never lands on the reference build.
set -euo pipefail
HERE="$(cd "$(dirname "$0")" && pwd)"
V="${1:?variant}"
CCN="${2:-gcc13}"
ROOT="$HERE/root"
CODE="$ROOT/external_modules/code"
if [ $# -lt 2 ]; then OUT="$HERE/c-$V"; else OUT="$HERE/c-$V-$CCN"; fi  # a compiler named, even gcc13, gets its own folder
# This computer's compilers and libraries, if any (build/env.sh, not in git).
[ -f "$HERE/env.sh" ] && . "$HERE/env.sh"
mkdir -p "$OUT"
cd "$OUT"

# The Makefile's optimized flags (strict IEEE, OpenMP).
STRICT="-fno-fast-math -fno-associative-math -frounding-math -ftrapping-math -fomit-frame-pointer -fopenmp -fsignaling-nans -funroll-loops -ftree-vectorize"
case "$V" in
  default)  FP="-O3 -march=native -flto=auto $STRICT" ;;                       # as CoCoA builds (GCC contracts a*b+c: -ffp-contract=fast)
  nofma)    FP="-O3 -march=native -flto=auto $STRICT -ffp-contract=off" ;;     # same, no fused multiply-adds
  O0)       FP="-O0 -fopenmp -ffp-contract=off" ;;                   # unoptimized, no FMA, no vectorized sums
  fastmath) FP="-O3 -march=native -ffast-math -fopenmp" ;;           # deliberately reordered (not a valid build)
  *) echo "unknown variant $V"; exit 1 ;;
esac

# The compiler. GCC 13.2.0 (build/env.sh) stays on PATH in every case: the Intel
# compilers take its C++ headers and libstdc++, which spdlog, fmt, and Armadillo
# were built against. The Intel compilers get the nearest equivalent of the
# Makefile's GCC flags (only the default variant is defined for them):
# -fp-model=precise (value-safe, no reassociation, contractions to FMA allowed,
# as GCC's default -ffp-contract=fast), and their own OpenMP flag.
LINK_EXTRA=
SPACK="${SPACK:-/apps/spack/0.21/cardinal/linux-rhel9-sapphirerapids}"  # the cluster's compilers (OSC's Cardinal by default)
case "$CCN" in
  gcc13) CC=gcc; CXX=g++ ;;
  gcc12) G12=$SPACK/gcc/gcc/11.3.1/12.3.0-5rcxnod
         export PATH="$G12/bin:$PATH" LD_LIBRARY_PATH="$G12/lib64:${LD_LIBRARY_PATH:-}"
         CC=$G12/bin/gcc; CXX=$G12/bin/g++ ;;
  gcc11) # the system's GCC 11.5 (RHEL 9); GCC 13.2's libstdc++ in the RPATH, which spdlog and fmt need
         G13L="$(dirname "$(dirname "$(command -v gcc)")")/lib64"
         CC=/usr/bin/gcc; CXX=/usr/bin/g++; LINK_EXTRA="-Wl,-rpath,$G13L" ;;
  nvhpc) [ "$V" = default ] || { echo "only the default variant for nvhpc"; exit 1; }
         N=$SPACK/nvhpc/gcc/11.3.1/25.1-3ob4omv/Linux_x86_64/25.1/compilers
         G13=$(dirname "$(dirname "$(command -v gcc)")")
         CC="$N/bin/nvc --gcc-toolchain=$G13/bin/gcc"; CXX="$N/bin/nvc++ --gcc-toolchain=$G13/bin/gcc"
         # -Kieee: IEEE-conforming division and math; -Mnofma off by default, so FMA allowed as GCC's
         FP="-O3 -tp=native -Kieee -mp -Munroll"; LINK_EXTRA="-Wl,-rpath,$G13/lib64 -Wl,-rpath,$N/lib" ;;
  icc)   [ "$V" = default ] || { echo "only the default variant for icc"; exit 1; }
         I=$SPACK/intel-oneapi-compilers-classic/gcc/11.3.1/2021.10.0-6xj4c3p
         CC="$I/bin/icc -diag-disable=10441 -gcc-name=$(command -v gcc) -gxx-name=$(command -v g++)"
         CXX="$I/bin/icpc -diag-disable=10441 -gcc-name=$(command -v gcc) -gxx-name=$(command -v g++)"
         FP="-O3 -march=native -ipo -fp-model precise -qopenmp -funroll-loops -fomit-frame-pointer" ;;
  iccc)  [ "$V" = default ] || { echo "only the default variant for iccc"; exit 1; }
         # icc 2021.10 for the C files only: in C++ it stops on RHEL 9's glibc headers
         # (/usr/include/wchar.h: identifier "_Float32" is undefined), so the C++
         # wrappers and the link stay GCC 13.2's, with GCC's flags; no -ipo, whose
         # objects g++ cannot link.
         I=$SPACK/intel-oneapi-compilers-classic/gcc/11.3.1/2021.10.0-6xj4c3p
         CC="$I/bin/icc -diag-disable=10441 -gcc-name=$(command -v gcc) -O3 -march=native -fp-model precise -qopenmp -funroll-loops -fomit-frame-pointer"
         CXX=g++; FP="-O3 -march=native $STRICT"; LINK_EXTRA="-L$I/lib -Wl,-rpath,$I/lib -liomp5 -lsvml -limf -lirc -lintlc" ;;
  icx)   [ "$V" = default ] || { echo "only the default variant for icx"; exit 1; }
         X=$SPACK/intel-oneapi-compilers/gcc/11.3.1/2025.0.4-qxpizxd/compiler/2025.0
         export LD_LIBRARY_PATH="$X/lib:${LD_LIBRARY_PATH:-}"
         GT="--gcc-toolchain=$(dirname "$(dirname "$(command -v gcc)")")"
         CC="$X/bin/icx $GT"; CXX="$X/bin/icpx $GT"
         # GCC 13.2's libstdc++ in the RPATH, as GCC's own driver puts it there, so that
         # the module does not load Python 3.12's older one (GLIBCXX_3.4.31 not found).
         LINK_EXTRA="-Wl,-rpath,$(dirname "$(dirname "$(command -v gcc)")")/lib64"
         FP="-O3 -march=native -flto -fp-model=precise -fiopenmp -funroll-loops -fomit-frame-pointer" ;;
  *) echo "unknown compiler $CCN"; exit 1 ;;
esac
echo "compiler $CCN: CC=$CC; CXX=$CXX; FP=$FP"

INC="-I $ROOT/.local/include -I $CODE -I $CODE/simde -I $HERE/carma/include -I /usr/include/hdf5/serial"
DEFS="-DHAVE_INLINE -DGSLLIB -DLOG_USE_COLOR -DHDF5LIB"
PYINC="$(python3 -m pybind11 --includes) -I $(python3 -c "import numpy;print(numpy.get_include())")"

CSRC="cfastpt/cfastpt.c cfastpt/utils_complex_cfastpt.c cfastpt/utils_cfastpt.c
cosmolike/basics.c cosmolike/bias.c cosmolike/baryons.c cosmolike/cosmo3D.c cosmolike/cosmo2D.c
cosmolike/cosmo2D_scuts.c cosmolike/halo.c cosmolike/IA.c cosmolike/radial_weights.c
cosmolike/redshift_spline.c cosmolike/structs.c
cosmolike/covariances/nonlimber_cov.c cosmolike/covariances/ia_cov.c cosmolike/covariances/fftlog_cov.c
cosmolike/covariances/spectra_cov.c cosmolike/covariances/gaussian_cov.c cosmolike/covariances/assembly_cov.c
cosmolike/covariances/halo_cov.c cosmolike/covariances/perturbation_cov.c cosmolike/covariances/non_gaussian_cov.c
cosmolike/covariances/ssc_cov.c cosmolike/covariances/operators_cov.c cosmolike/covariances/mask_cov.c
cosmolike/pt_cfastpt.c log.c/src/log.c"
CPPSRC="cosmolike/generic_interface.cpp cosmolike/cosmo2D_wrapper.cpp cosmolike/cosmo2D_scuts_wrapper.cpp
cosmolike/halo_wrapper.cpp cosmolike/covariances/generic_interface_cov.cpp
cosmolike/covariances/matrix_interface_cov.cpp cosmolike/covariances/components_interface_cov.cpp
cosmolike/covariances/production_interface_cov.cpp cosmolike/covariances/python_components_cov.cpp
cosmolike/covariances/components_wrapper_cov.cpp cosmolike/covariances/covariance_wrapper_cov.cpp"

pids=()
for f in $CSRC; do
  $CC -std=gnu99 $FP $INC $DEFS -fPIC -c "$CODE/$f" -o "$(basename "${f%.c}").o" &
  pids+=($!)
  if (( ${#pids[@]} >= 6 )); then wait "${pids[0]}"; pids=("${pids[@]:1}"); fi
done
for f in $CPPSRC; do
  $CXX -std=c++20 $FP $INC $DEFS -DARMA -DARMA_DONT_PRINT_FAST_MATH_WARNING -DPYBIND11 $PYINC -fPIC -c "$CODE/$f" -o "$(basename "${f%.cpp}").o" &
  pids+=($!)
  if (( ${#pids[@]} >= 6 )); then wait "${pids[0]}"; pids=("${pids[@]:1}"); fi
done
for p in "${pids[@]}"; do wait "$p"; done

$CXX -std=c++20 $FP $INC $DEFS -DARMA -DARMA_DONT_PRINT_FAST_MATH_WARNING -DPYBIND11 $PYINC -DCOBAYA_SAMPLER \
  -shared -fPIC -o cosmolike_roman_real_interface.so *.o "$HERE/../cocoa_roman_real/interface/interface.cpp" \
  -Wl,-rpath,'$ORIGIN' -L$ROOT/.local/lib -Wl,-rpath,$ROOT/.local/lib -L/usr/lib -Wl,-rpath,/usr/lib -ldl -llapack -lblas -larpack -larmadillo -lgsl -lgslcblas -lfftw3 \
  -lspdlog -lfmt -L/usr/lib/x86_64-linux-gnu/hdf5/serial -lhdf5 -lm $LINK_EXTRA
rm -f ./*.o
echo "built $OUT/cosmolike_roman_real_interface.so"
