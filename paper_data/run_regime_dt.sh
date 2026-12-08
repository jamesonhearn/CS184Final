#!/usr/bin/env bash
# Regime-map boundary check at half step (dt 1/480 s), 12 s, same recipe as the default-step runs.
# The one boundary case already checked (210 Pa, head 60 %, 3 % noise) went from "bursts, then stands" at 1/240 s
# to "recovers and stands" at 1/480 s; these test the other boundary outcomes of results/regime_map_10ft.csv.
#   THREADS=4 bash paper_data/run_regime_dt.sh      (4 runs at once)
set -u
cd "$(dirname "$0")/.."
PY=out/cipc/venv/bin/python
P=tools/cipc-validation
export OMP_WAIT_POLICY=passive OPENBLAS_NUM_THREADS=1
run12() {  # run12 <name> <profile> <config>
	local out=out/airchain/$1
	[ -e "$out" ] && { echo "skip $1"; return; }
	OMP_NUM_THREADS=${THREADS:-4} "$PY" $P/tube.py --upstream out/cipc/upstream --profile $P/profiles/$2.json --output "$out" \
		--columns 20 --frames 360 --arms --initial-bend-degrees 40 --membrane-stiffness 20000 --dt 0.00208333333333 \
		--surface-density 0.052 --air-chain-config $P/$3 > "$out.log" 2>&1
	echo "finished $1"
}
C=air-chain-12in-lookourway-arms-2100cfm
run12 12in-lw-210pa-nocol-shear-head62-fan6-dthalf-12s air-dancer-10ft-coated-nylon-arms-head62-mu010 $C-210pa-shear-fan6.json &  # default: bursts, then stands
run12 12in-lw-210pa-nocol-shear-fan6-dthalf-12s        air-dancer-10ft-coated-nylon-arms-head60-mu010 $C-210pa-shear-fan6.json &  # default: bursts, then stands
run12 12in-lw-210pa-nocol-shear-fan3-head64-dthalf-12s air-dancer-10ft-coated-nylon-arms-head64-mu010 $C-210pa-shear-fan3.json &  # default: sustained folding
run12 12in-lw-158pa-nocol-shear-fan3-dthalf-12s        air-dancer-10ft-coated-nylon-arms-head60-mu010 $C-158pa-shear-fan3.json &  # low pressure, current model (older 158 Pa runs lacked shear/noise)
wait
