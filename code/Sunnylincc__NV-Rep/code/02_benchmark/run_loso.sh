#!/bin/bash
cd "$(dirname "$0")"
for s in 42 123 456 789 1024; do ${PYTHON:-python} fm_plus_nvrep.py RGC LOSO_$s > logs_loso_$s.log 2>&1; done
echo DONE
