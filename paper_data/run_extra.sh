#!/usr/bin/env bash
# Extra data runs (2026-12-03). From the repo root:
#   python3 paper_data/make_extra_configs.py     write configs (once)
#   bash paper_data/run_extra.sh standup          6 Cros 2.9 cm stand-up runs at once, 2 threads each (minutes)
#   bash paper_data/run_extra.sh buckle           4 Cros self-weight buckling runs (film x2/x4/x8, 16 columns), 2 s (minutes)
#   bash paper_data/run_extra.sh buckle20         4 buckling runs, film x2/x4 at 16 and 20 columns, 2 s (~10 min)
#   bash paper_data/run_extra.sh lowrank         2 Cros runs, Woodbury vs dense gas solve, 0.33 s (minutes)
#   bash paper_data/run_extra.sh ladder         4 Cros matched-speed ladder runs, 2 threads each (minutes)
#   bash paper_data/run_extra.sh small55          4 runs of the 5.5 ft dancer (demo.mp4), 12 s, 3 threads each (hours)
#   bash paper_data/run_extra.sh dtcheck          4 time-step checks (5.5 ft 115/85 Pa at dt/2, 10 ft head63 at dt/2, 10 ft 210 Pa at dt/4)
#   (10 ft and 5.5 ft sets use THREADS threads per run, default 4: THREADS=2 bash paper_data/run_extra.sh dtcheck)
#   bash paper_data/run_extra.sh cycle         5 10 ft cycle runs at once, 3 threads each (hours; overnight)
# Existing run folders are skipped. Results in out/airchain/<run>/ (10 ft) and out/paper_data/<run>/ (Cros).
set -u
cd "$(dirname "$0")/.."
PY=out/cipc/venv/bin/python
P=tools/cipc-validation
C=paper_data/configs
export OMP_WAIT_POLICY=passive OPENBLAS_NUM_THREADS=1

tenft() {  # tenft <name> <config> <surface density kg/m2> <seconds>
	local name=$1 cfg=$2 sd=$3 secs=$4
	local out=out/airchain/$name
	[ -e "$out" ] && { echo "skip $name"; return; }
	OMP_NUM_THREADS=${THREADS:-4} "$PY" $P/tube.py --upstream out/cipc/upstream \
		--profile $P/profiles/air-dancer-10ft-coated-nylon-arms-head60-mu010.json --output "$out" \
		--columns 20 --frames $((secs * 30)) --arms --initial-bend-degrees 40 --membrane-stiffness 20000 \
		--surface-density $sd --air-chain-config $cfg > "$out.log" 2>&1
	echo "finished $name"
}
cros() {  # cros <name> <config> <frames> [extra tube.py args; a later --columns overrides 12]
	local name=$1 cfg=$2 frames=$3; shift 3
	local out=out/paper_data/$name
	[ -e "$out" ] && { echo "skip $name"; return; }
	OMP_NUM_THREADS=2 "$PY" $P/tube.py --upstream out/cipc/upstream \
		--profile $P/profiles/cros-095-029-v1.json --output "$out" --columns 12 --frames $frames \
		--air-chain-config $cfg "$@" > "$out.log" 2>&1
	echo "finished $name"
}

J5=$P/air-chain-12in-lookourway-arms-2100cfm-210pa-shear-fan3-jw5-cf050.json
J5FULL=$P/air-chain-12in-lookourway-arms-2100cfm-210pa-shear-fan3-jw5.json
J8=$P/air-chain-12in-lookourway-arms-2100cfm-210pa-shear-fan3-jw8-cf050.json
L=12in-lw-210pa-nocol-shear-fan3

case "${1:-}" in
standup)
	for v in 03 05 06 07 08; do cros cros029-standup$v-x $C/extra-cros029-standup$v.json 30 & done
	cros cros029-standup09-3s $C/cros029-standup09.json 90 & ;;
buckle)   # self-weight buckling check: a beam with the paper's EI buckles at gamma = 7.84; the base film has gamma 16.7
	for k in 2 4 8; do
		sd=$(python3 -c "print(round(0.083*$k, 4))")
		cros cros029-buckle-x$k $C/extra-cros029-standup03.json 60 --surface-density $sd &
	done
	cros cros029-buckle-x1-c16 $C/extra-cros029-standup03.json 60 --columns 16 & ;;
buckle20)  # mesh dependence of the bending stiffness: film x2 and x4 at 16 and 20 columns (12 columns: x2 stands, x4 falls)
	for k in 2 4; do for c in 16 20; do
		sd=$(python3 -c "print(round(0.083*$k, 4))")
		cros cros029-buckle-x$k-c$c $C/extra-cros029-standup03.json 60 --surface-density $sd --columns $c &
	done; done ;;
lowrank)  # Woodbury vs dense gas Hessian, same sealed-band case, 0.33 s; compare with analyze_extra.py
	for m in low_rank dense; do cros cros029-solve-$m $C/extra-cros029-hold18-sealed-$m.json 10 & done ;;
small55)  # 5.5 ft dancer, 12 s each, 3 threads each; dt 1/330 s (the 10 ft dt x0.73, Froude time scale x0.74)
	S=$P/profiles/air-dancer-5p5ft-coated-nylon-arms-head60-mu010.json
	five() {  # five <name> <config> <surface density>
		local out=out/airchain/$1
		[ -e "$out" ] && { echo "skip $1"; return; }
		OMP_NUM_THREADS=${THREADS:-4} "$PY" $P/tube.py --upstream out/cipc/upstream --profile $S --output "$out" \
			--columns 20 --frames 360 --arms --initial-bend-degrees 40 --membrane-stiffness 20000 --dt 0.0030303030303 \
			--surface-density $3 --air-chain-config $2 > "$out.log" 2>&1
		echo "finished $1"
	}
	five 5p5ft-115pa-sd052-12s $C/extra-5p5ft-115pa-shear-fan3.json 0.052 &   # Froude-scaled blower, same fabric as the 10 ft model
	five 5p5ft-115pa-sd029-12s $C/extra-5p5ft-115pa-shear-fan3.json 0.0286 &  # fabric x0.55 too: fully similar to the 10 ft 210 Pa run
	five 5p5ft-160pa-sd052-12s $C/extra-5p5ft-160pa-shear-fan3.json 0.052 &   # stronger blower
	five 5p5ft-85pa-sd052-12s  $C/extra-5p5ft-85pa-shear-fan3.json  0.052 & ;; # weaker blower
dtcheck)  # time-step convergence of the fold regimes (dt/2 was nearly free in wall time and settled the 210 Pa case)
	run12() {  # run12 <name> <profile> <config> <dt> <surface density> <frames>
		local out=out/airchain/$1
		[ -e "$out" ] && { echo "skip $1"; return; }
		OMP_NUM_THREADS=${THREADS:-4} "$PY" $P/tube.py --upstream out/cipc/upstream --profile $P/profiles/$2.json --output "$out" \
			--columns 20 --frames $6 --arms --initial-bend-degrees 40 --membrane-stiffness 20000 --dt $4 \
			--surface-density $5 --air-chain-config $3 > "$out.log" 2>&1
		echo "finished $1"
	}
	run12 5p5ft-115pa-sd052-dthalf-12s air-dancer-5p5ft-coated-nylon-arms-head60-mu010 $C/extra-5p5ft-115pa-shear-fan3.json 0.00151515151515 0.052 360 &
	run12 5p5ft-85pa-sd052-dthalf-12s  air-dancer-5p5ft-coated-nylon-arms-head60-mu010 $C/extra-5p5ft-85pa-shear-fan3.json  0.00151515151515 0.052 360 &
	run12 12in-lw-210pa-nocol-shear-head63-fan6-dthalf-12s air-dancer-10ft-coated-nylon-arms-head63-mu010 \
		$P/air-chain-12in-lookourway-arms-2100cfm-210pa-shear-fan6.json 0.00208333333333 0.052 360 &
	run12 12in-lw-210pa-nocol-shear-fan3-dtquarter-8s air-dancer-10ft-coated-nylon-arms-head60-mu010 \
		$P/air-chain-12in-lookourway-arms-2100cfm-210pa-shear-fan3.json 0.00104166666667 0.052 240 & ;;
ladder)
	for v in 14 18; do for m in lumped uniform; do
		cros cros029-hold$v-$m-matched $C/extra-cros029-hold$v-$m-matched.json 30 &
	done; done ;;
cycle)
	tenft $L-jw5-cf050-lam08-30s      $J5     0.13  30 &   # does the lean-fold-snap cycle repeat?
	tenft $L-jw8-cf050-lam09-30s      $J8     0.115 30 &   # same question, jet wander 8 deg
	tenft $L-jw5-cf050-lam08-seedB-20s $C/extra-10ft-jw5-cf050-seedB.json 0.13 20 &   # other noise realisation
	tenft $L-jw5-lam08-20s            $J5FULL 0.13  20 &   # full (physical) turning load
	tenft $L-jw5-cf050-lam07-20s      $J5     0.149 20 & ;; # heavier still (lift/weight ~0.7)
*) echo "usage: $0 standup|buckle|buckle20|lowrank|ladder|cycle|small55|dtcheck"; exit 1 ;;
esac
wait
echo "set ${1} done; analyse with: $PY paper_data/analyze_extra.py"
