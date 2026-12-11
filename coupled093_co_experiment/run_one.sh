#!/bin/bash
# usage: run_one.sh <run_id> <scenario> <state_pkl> <start_pCO2> <haze>
SCR=/tmp/claude-0/s/214443343978/scratchpad
cd $SCR/step3
STATE_PKL=$3 START_PCO2=$4 HAZE=$5 MAMBA_ROOT_PREFIX=$SCR/mm/root timeout 43200 $SCR/mm/bin/micromamba run -n ph93 python -u /home/user/hab-inhab/coupled093_co_experiment/solve_co_experiment.py $1 $2 /home/user/hab-inhab/coupled093_co_experiment/results > logs/$1_$2.log 2>&1
