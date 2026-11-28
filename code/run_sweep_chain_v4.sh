#!/bin/bash
# v4 sweeps. Waits for params_multidb_main.json; writes params_calibrated.json through the update sequence; runs main-set sweeps;
# then waits for the calibration chain to finish before the sweeps that need the alternative fits (baseline: SDEF/FIT/FILTER; sens).
cd "$(dirname "$0")"
head -1 ../data/preflight_status.txt | grep -q "^PREFLIGHT PASS" || { echo "PREFLIGHT not passed; abort"; exit 1; }
while [ ! -f ../data/calibration/params_multidb_main.json ]; do sleep 30; done
python3 -c "
import update_sequence as US, json, os
src='../data/calibration/params_multidb_main.json'; r=US.apply_update('../params_calibrated.json', json.load(open(src)), context='params_calibrated.json write (mirror of params_multidb_main.json, sponge OFF)')
print('params_calibrated.json', r['verified'], r['committed'], r['steps']['autocorrect']['n_corrections'])"
python3 run_sweep_v4.py single ablation vtprofile timing
python3 run_sweep_v4.py pairs saturation
while ! grep -q CHAIN_DONE ../data/calibration_chain.log 2>/dev/null; do sleep 30; done
python3 run_sweep_v4.py baseline sens
python3 fill_gradient.py; python3 bk_isolation.py
echo SWEEPS_DONE
