#!/bin/bash
# single-threaded runs so that two jobs share two CPUs without oversubscription
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 NUMBA_NUM_THREADS=1
cd "$(dirname "$0")"
${PYTHON:-python} nested_k.py "$1" >> "nested_$1.log" 2>&1
