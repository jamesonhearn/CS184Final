#!/usr/bin/env bash
# Single-factor coupling ablation at dt/2 (configs: python3 paper_data/make_ablation_configs.py).
#   bash paper_data/run_ablation.sh all     4 runs at once (THREADS per run, default 4; THREADS=2 for 8 threads total)
#   bash paper_data/run_ablation.sh five    the two 5.5 ft 85 Pa arms only
#   bash paper_data/run_ablation.sh ten     the two 10 ft head63 arms only
# Arm A (full network, step control on) is the existing dt/2 run of each case.
# Existing run folders are skipped. Results in out/airchain/<run>/, logs in out/airchain/<run>.log
set -u
cd "$(dirname "$0")/.."
PY=out/cipc/venv/bin/python
P=tools/cipc-validation
C=paper_data/configs
export OMP_WAIT_POLICY=passive OPENBLAS_NUM_THREADS=1

run12() {  # run12 <name> <profile> <config> <dt> <surface density> <frames>
	local out=out/airchain/$1
	[ -e "$out" ] && { echo "skip $1"; return; }
	OMP_NUM_THREADS=${THREADS:-4} "$PY" $P/tube.py --upstream out/cipc/upstream --profile $P/profiles/$2.json --output "$out" \
		--columns 20 --frames $6 --arms --initial-bend-degrees 40 --membrane-stiffness 20000 --dt $4 \
		--surface-density $5 --air-chain-config $3 > "$out.log" 2>&1
	echo "finished $1"
}
five() {
	for arm in nostep sealed; do
		run12 5p5ft-85pa-sd052-dthalf-$arm-12s air-dancer-5p5ft-coated-nylon-arms-head60-mu010 \
			$C/abl-5p5ft-85pa-$arm.json 0.00151515151515 0.052 360 &
	done
}
ten() {
	for arm in nostep sealed; do
		run12 12in-lw-210pa-nocol-shear-head63-fan6-dthalf-$arm-12s air-dancer-10ft-coated-nylon-arms-head63-mu010 \
			$C/abl-10ft-head63-$arm.json 0.00208333333333 0.052 360 &
	done
}
case "${1:-}" in
	all)  five; ten ;;
	five) five ;;
	ten)  ten ;;
	*) echo "usage: $0 all|five|ten"; exit 1 ;;
esac
wait
