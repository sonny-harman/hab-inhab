#!/bin/bash
# Idempotent supervisor: starts any listed job that is not running and not finished. Safe to run repeatedly (e.g. after a machine restart).
# Prints one line per job (running / launched / done) and "uptime" first, so a recent restart is visible. Edit JOBS to add or remove jobs.
SCR=${SCR:-/tmp/claude-0/s/214443343978/scratchpad}; REPO=/home/user/hab-inhab
echo "uptime: $(uptime -p)  ($(date +%H:%M))"
if [ ! -x "$SCR/mm/bin/micromamba" ] || [ ! -d "$SCR/mm/root/envs/ph93" ]; then echo "ERROR: micromamba/ph93 environment missing at $SCR (rebuild needed)"; exit 1; fi
# format: <name>|<process pattern>|<done-marker file>|<launch command>
HZ=$REPO/coupled093_map_hazeoptics/results
HB=$REPO/coupled093_map_hazebranch/results
JOBS=(
"hazeoptics-LOWCO2 GJ876_S1125.00|map_co2_sweep_hazeoptics.py GJ876_S1125.00|$HZ/GJ876_S1125.00/done.txt|env HZ_SKIP_UP=1 $SCR/map/run_one_hz.sh GJ876_S1125.00_CO2-8.944e-04bar_haze"
"hazeoptics-LOWCO2 GJ876_S0850.00|map_co2_sweep_hazeoptics.py GJ876_S0850.00|$HZ/GJ876_S0850.00/done.txt|env HZ_SKIP_UP=1 $SCR/map/run_one_hz.sh GJ876_S0850.00_CO2-9.146e-02bar"
"hazebranch3-up GJ876_S1193.75|map_co2_sweep_hazebranch3.py GJ876_S1193.75_CO2-1.738e-04bar_haze .* up$|$HB/GJ876_S1193.75_up/done.txt|$SCR/map/run_one_hb3.sh GJ876_S1193.75_CO2-1.738e-04bar_haze up"
"hazebranch2-down GJ876_S1193.75|map_co2_sweep_hazebranch2.py GJ876_S1193.75_CO2-1.738e-04bar_haze .* down$|$HB/GJ876_S1193.75_down/done.txt|$SCR/map/run_one_hb2.sh GJ876_S1193.75_CO2-1.738e-04bar_haze down"
"hazebranch3-up GJ876_S1262.50|map_co2_sweep_hazebranch3.py GJ876_S1262.50_CO2-2.207e-05bar_haze .* up$|$HB/GJ876_S1262.50_up/done.txt|$SCR/map/run_one_hb3.sh GJ876_S1262.50_CO2-2.207e-05bar_haze up"
"hazebranch2-down GJ876_S1262.50|map_co2_sweep_hazebranch2.py GJ876_S1262.50_CO2-2.207e-05bar_haze .* down$|$HB/GJ876_S1262.50_down/done.txt|$SCR/map/run_one_hb2.sh GJ876_S1262.50_CO2-2.207e-05bar_haze down"
"hazebranch4-hi GJ876_S1193.75|map_co2_sweep_hazebranch4.py GJ876_S1193.75_CO2-1.738e-04bar_haze .* hi$|$HB/GJ876_S1193.75_hi/done.txt|$SCR/map/run_one_hb4.sh GJ876_S1193.75_CO2-1.738e-04bar_haze hi"
"hazebranch4-hi GJ876_S1262.50|map_co2_sweep_hazebranch4.py GJ876_S1262.50_CO2-2.207e-05bar_haze .* hi$|$HB/GJ876_S1262.50_hi/done.txt|$SCR/map/run_one_hb4.sh GJ876_S1262.50_CO2-2.207e-05bar_haze hi"
)
pending=0
for j in "${JOBS[@]}"; do
  IFS='|' read -r name pat done cmd <<< "$j"
  if [ -f "$done" ]; then echo "done:     $name"; continue; fi
  pending=$((pending+1))
  if pgrep -f "python.*$pat" > /dev/null; then echo "running:  $name"; continue; fi
  (setsid nohup bash -c "$cmd" > /dev/null 2>&1 < /dev/null &)
  echo "LAUNCHED: $name (was not running)"
done
[ $pending -eq 0 ] && echo "ALL JOBS DONE"
