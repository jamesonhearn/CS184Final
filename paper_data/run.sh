#!/usr/bin/env bash
# Paper-data runs (see paper_data/README.md). From the repo root:
#   bash paper_data/run.sh configs     write configs (once)
#   bash paper_data/run.sh small       15 Cros runs at once, 2 threads each (~1 s simulated each)
#   bash paper_data/run.sh control10   3 10 ft coupling-ladder runs, 8 s, 4 threads each
#   bash paper_data/run.sh energy      5 10 ft energy-ledger runs, 3 s, 4 threads each
#   bash paper_data/run.sh perf        5 timing runs ONE AFTER ANOTHER (machine otherwise idle)
# Existing run folders are skipped. Results in out/paper_data/<run>/.
set -u
cd "$(dirname "$0")/.."
PY=out/cipc/venv/bin/python
P=tools/cipc-validation
C=paper_data/configs
OUT=out/paper_data
mkdir -p "$OUT"
export OMP_WAIT_POLICY=passive OPENBLAS_NUM_THREADS=1

cros() {  # cros <name> <diameter tag 015|022|029> <config> <frames> [extra]
	local name=$1 d=$2 cfg=$3 frames=$4; shift 4
	local out=$OUT/$name
	[ -e "$out" ] && { echo "skip $name"; return; }
	OMP_NUM_THREADS=2 "$PY" $P/tube.py --upstream out/cipc/upstream \
		--profile $P/profiles/cros-095-$d-v1.json --output "$out" --columns 12 --frames $frames \
		--air-chain-config $cfg "$@" > "$out.log" 2>&1 &
	local pid=$!
	"$PY" cros_isolation/watch.py "$out" $pid
	wait $pid; echo "finished $name"
}
tenft() {  # tenft <name> <profile suffix> <config> <frames> [extra]
	local name=$1 prof=$2 cfg=$3 frames=$4; shift 4
	local out=$OUT/$name
	[ -e "$out" ] && { echo "skip $name"; return; }
	OMP_NUM_THREADS=4 "$PY" $P/tube.py --upstream out/cipc/upstream \
		--profile $P/profiles/air-dancer-10ft-coated-nylon-arms-$prof.json --output "$out" \
		--columns 20 --frames $frames --arms --initial-bend-degrees 40 --membrane-stiffness 20000 \
		--air-chain-config $cfg "$@" > "$out.log" 2>&1
	echo "finished $name"
}

case "${1:-}" in
configs) python3 paper_data/make_configs.py ;;
small)
	for v in 14 18; do for m in sealed lumped uniform; do
		cros cros029-hold$v-$m 029 $C/cros029-hold$v-$m.json 30 &
	done; done
	for d in 015 022; do for f in 060 080 100; do
		cros cros$d-hold$f $d $C/cros$d-hold$f.json 30 &
	done; done
	for v in 09 10 11; do cros cros029-standup$v 029 $C/cros029-standup$v.json 30 & done ;;
control10)
	for m in sealed lumped uniform; do
		tenft 10ft-210pa-shear-$m-8s head60-mu010 $C/10ft-210pa-shear-$m.json 240 &
	done ;;
energy)
	for t in corrected jetspeed nofeedback velocitycarry allold; do
		tenft energy-head85-$t-3s head85-mu010 $C/energy-$t.json 90 &
	done ;;
perf)
	for spec in "c12-b64 12 cros_isolation/hold14-shear.json" "c16-b64 16 cros_isolation/hold14-shear.json" \
	            "c20-b64 20 cros_isolation/hold14-shear.json" "c12-b32 12 $C/perf-bands32.json" "c12-b96 12 $C/perf-bands96.json"; do
		set -- $spec; name=perf-$1; out=$OUT/$name
		[ -e "$out" ] && { echo "skip $name"; continue; }
		start=$(date +%s.%N)
		OMP_NUM_THREADS=4 "$PY" $P/tube.py --upstream out/cipc/upstream --profile $P/profiles/cros-095-029-v1.json \
			--output "$out" --columns $2 --frames 30 --air-chain-config $3 > "$out.log" 2>&1
		echo "$name $(echo "$(date +%s.%N) - $start" | bc)" >> $OUT/perf-times.txt
		echo "finished $name"
	done ;;
*) echo "usage: $0 configs|small|control10|energy|perf"; exit 1 ;;
esac
wait
echo "set ${1} done; analyse with: $PY paper_data/analyze.py"
