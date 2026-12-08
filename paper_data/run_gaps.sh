#!/usr/bin/env bash
# Gap runs before the final report (2026-12-03; see history/06-positioning.md, "Outline vs data"). From the repo root:
#   python3 paper_data/make_gap_configs.py      write the seed configs (once)
#   bash paper_data/run_gaps.sh stiffness        is the film tube itself too stiff? (minutes)
#   bash paper_data/run_gaps.sh buckle10         no-air self-weight, 10 s and with a 5 deg start bend (tens of minutes)
#   bash paper_data/run_gaps.sh seeds55          5.5 ft dancer: more seeds, 15 s each, 4 runs x 3 threads (hours)
#   bash paper_data/run_gaps.sh analyze          tables: low-rank vs dense, matched ladder, 5.5 ft folds
# Existing run folders are skipped.
set -u
cd "$(dirname "$0")/.."
PY=out/cipc/venv/bin/python
P=tools/cipc-validation
C=paper_data/configs
export OMP_WAIT_POLICY=passive OPENBLAS_NUM_THREADS=1
mkdir -p out/paper_data

case "${1:-}" in
stiffness)
	# 1. Flat-strip stretch and bending-energy unit checks (existing tests; include the Cros film material).
	CIPC_CHECK_REPORT=out/paper_data/structural-report.json OMP_NUM_THREADS=2 "$PY" $P/test_structural.py \
		StructuralTests.test_extension_and_lateral_contraction StructuralTests.test_bending_energy_and_refinement \
		> out/paper_data/structural-tests.log 2>&1 &
	# 2. Tube bending stiffness: no air, no gravity, tip load, 12/16/20 columns (static solves).
	OMP_NUM_THREADS=2 "$PY" paper_data/stiffness_check.py --columns 12 16 20 > out/paper_data/stiffness-check.log 2>&1 &
	# 3. Self-weight with no air at all (gravity only, 2 s): does the bare film tube stand?
	#    Beam theory with the paper's EI buckles at gamma 7.84; film x1 is gamma 16.7. Compare with the
	#    buckling study at ~3 m/s (x1, x2 stand; x4 falls), F-69.
	for k in 1 2 4; do
		name=cros029-noair-x$k
		out=out/paper_data/$name
		[ -e "$out" ] && { echo "skip $name"; continue; }
		sd=$(python3 -c "print(round(0.083*$k, 4))")
		OMP_NUM_THREADS=2 "$PY" $P/tube.py --upstream out/cipc/upstream --profile $P/profiles/cros-095-029-v1.json \
			--output "$out" --columns 12 --frames 60 --surface-density $sd > "$out.log" 2>&1 &
	done ;;
buckle10)
	# The bare tube has the paper's EI (stiffness_check.py: 1.03-1.05x) yet film x1 stood for 2 s with no air,
	# beyond beam self-weight buckling (gamma 7.84 vs 16.7). Is that slow growth from a 0.3 mm start, or real?
	nb() {  # nb <name> <film factor> <frames> [extra tube.py args]
		local name=$1 k=$2 frames=$3; shift 3
		local out=out/paper_data/$name
		[ -e "$out" ] && { echo "skip $name"; return; }
		local sd=$(python3 -c "print(round(0.083*$k, 4))")
		OMP_NUM_THREADS=2 "$PY" $P/tube.py --upstream out/cipc/upstream --profile $P/profiles/cros-095-029-v1.json \
			--output "$out" --columns 12 --frames $frames --surface-density $sd "$@" > "$out.log" 2>&1
		echo "finished $name"
	}
	nb cros029-noair-x1-10s   1 300 &
	nb cros029-noair-x2-10s   2 300 &
	nb cros029-noair-x1-bend5 1 90 --initial-bend-degrees 5 &
	nb cros029-noair-x2-bend5 2 90 --initial-bend-degrees 5 & ;;
seeds55)
	S=$P/profiles/air-dancer-5p5ft-coated-nylon-arms-head60-mu010.json
	five() {  # five <name> <config> ; same settings as run_extra.sh small55, 15 s
		local out=out/airchain/$1
		[ -e "$out" ] && { echo "skip $1"; return; }
		OMP_NUM_THREADS=3 "$PY" $P/tube.py --upstream out/cipc/upstream --profile $S --output "$out" \
			--columns 20 --frames 450 --arms --initial-bend-degrees 40 --membrane-stiffness 20000 --dt 0.0030303030303 \
			--surface-density 0.052 --air-chain-config $2 > "$out.log" 2>&1
		echo "finished $1"
	}
	five 5p5ft-115pa-sd052-seed1-15s $C/extra-5p5ft-115pa-shear-fan3.json &       # original seed, full length (12 s run stopped at 9.9 s)
	five 5p5ft-115pa-sd052-seed2-15s $C/gap-5p5ft-115pa-shear-fan3-seed2.json &
	five 5p5ft-115pa-sd052-seed3-15s $C/gap-5p5ft-115pa-shear-fan3-seed3.json &
	five 5p5ft-85pa-sd052-seed2-15s  $C/gap-5p5ft-85pa-shear-fan3-seed2.json & ;;
analyze)
	"$PY" paper_data/analyze_extra.py ;;   # includes low-rank vs dense, matched ladder, and folds of every out/airchain/5p5ft-* run
*) echo "usage: $0 stiffness|buckle10|seeds55|analyze"; exit 1 ;;
esac
wait
echo "set ${1} done"
