#!/bin/bash
SCR=/tmp/claude-0/s/214443343978/scratchpad; cd $SCR/hotend_test
for w in 0 1 2 3; do
  pgrep -f "python.*chain.py $w" > /dev/null && continue
  (setsid nohup env BUDGET=30000 MAMBA_ROOT_PREFIX=$SCR/mm/root timeout 14400 $SCR/mm/bin/micromamba run -n ph93 python -u chain.py $w >> bracket/chainlog_$w.txt 2>&1 < /dev/null &)
done
