#!/bin/bash
# usage: chi2blocks.sh <vec.npy> [label]
cd "$(dirname "$0")/../../../pycosmolike/tests" && python chi2.py "$1" ../../build/dc1_real/challenge1.modelvector ../../build/dc1_real/dc1.mask ../../build/challenge_lfs/real/cov_dc1 "${2:-x}" | sed 's/Delta chi2 = //' | awk '{printf "%s %s ", $2, $3} END {print ""}'
