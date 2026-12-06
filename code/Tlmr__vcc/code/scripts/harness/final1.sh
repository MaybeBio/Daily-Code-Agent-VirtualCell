#!/usr/bin/env bash
cd /home/redman/laba/vcc
P=~/mambaforge/envs/vcc/bin/python
for c in D E F; do $P -m src.stage83_pds_levers plc7$c ens10sh32 ctx$c 10 0.7 0 0.2 none 2>&1 | grep -v -i warn; done
bash scripts/harness/gen_final.sh ens10c2ds3bpl7s045 ens10c2 1.3 --exact-bulk --depth-spread 3 --bulk-pool 'plc7{ctx}' --bulk-scale 0.45
echo FINAL1DONE
