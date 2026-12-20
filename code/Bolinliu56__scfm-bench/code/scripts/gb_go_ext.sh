#!/bin/bash
export PATH=/root/miniconda3/bin:$PATH
cd /root/autodl-tmp/gb || exit 1
pkill -f "gb_eval_ext" 2>/dev/null
pkill -f "bash ./gb_ext_batch" 2>/dev/null
sleep 2
rm -f work/ext_*.json
setsid bash ./gb_ext_batch.sh </dev/null > logs/ext_batch.log 2>&1 &
sleep 3
echo "launched"
