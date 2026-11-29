#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
mode=${1:-enzyme}; shift || true
mkdir -p build
if [[ "$mode" == hand ]]; then
  FC=${FC:-gfortran}
  if [[ $(basename "$FC") == gfortran* ]]; then extra=(-frecursive -ffree-line-length-none); else extra=(); fi
  (cd build; "$FC" -O3 "${extra[@]}" ../kernels.f90 ../bench.F90 -o bench-hand)
  build/bench-hand "$@"
elif [[ "$mode" == enzyme ]]; then
  FLANG=${FLANG:-flang}; OPT=${OPT:-opt}; LLVM_LINK=${LLVM_LINK:-llvm-link}
  : "${ENZYME_LIB:?Set ENZYME_LIB to the matching LLVMEnzyme shared library}"
  command -v "$FLANG" >&2; command -v "$OPT" >&2; command -v "$LLVM_LINK" >&2
  "$FLANG" --version >&2; "$OPT" --version >&2
  (cd build
    "$FLANG" -O2 -S -emit-llvm ../kernels.f90 -o primal.ll
    "$LLVM_LINK" -S primal.ll ../enzyme_bridge.ll -o input.ll
    "$OPT" --load-pass-plugin="$ENZYME_LIB" -passes=enzyme -S input.ll -o differentiated.ll
    if grep -Eq 'call .*@__enzyme_autodiff' differentiated.ll; then echo 'Enzyme call was not lowered' >&2; exit 1; fi
    # Both hand and generated derivative are in the same optimized LLVM module.
    "$OPT" -passes='default<O3>' -S differentiated.ll -o optimized.ll
    "$FLANG" -O3 -c optimized.ll -o kernels-ad.o
    "$FLANG" -O3 -cpp -DWITH_ENZYME ../bench.F90 kernels-ad.o -o bench-enzyme
  )
  build/bench-enzyme "$@"
else echo 'Usage: ./run.sh [hand|enzyme] [l] [n]' >&2; exit 2; fi
