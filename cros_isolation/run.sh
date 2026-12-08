#!/usr/bin/env bash
# Cros 2012 isolation tests (2.9 cm x 0.95 m film tube, blower held at a constant
# speed after 0.5 s of air pre-flow; 1 s = 30 frames; each run stops ~3 air steps
# after its first collapsed band).
#   cros_isolation/run.sh set1       base collar 2/4 cm, 16 columns, Coriolis off (8 runs)
#   cros_isolation/run.sh set2       turning load x0.5 / x0.25, film damping (6 runs)
#   cros_isolation/run.sh set3       damping amplitude/viscous checks, wall shear at 22/26 m/s (8 runs)
#   cros_isolation/run.sh set4       recovery from a 5-10 deg starting bend (6 runs)
#   cros_isolation/run.sh set5       why bends kink: film membrane, mesh, film bending (6 runs)
#   cros_isolation/run.sh set6       threshold of the film model (Neo-Hookean + wall shear) (6 runs)
#   cros_isolation/run.sh baseline   reference runs at 14 and 18 m/s (2 runs)
# Runs of a set start together, 2 threads each. Existing run folders are skipped
# (delete one by hand to rerun it). Results: out/cros_isolation/<run>/, logs beside.
set -u
cd "$(dirname "$0")/.."
PY=out/cipc/venv/bin/python
P=tools/cipc-validation
H=cros_isolation
OUT=out/cros_isolation
mkdir -p "$OUT"
export OMP_NUM_THREADS=2 OMP_WAIT_POLICY=passive OPENBLAS_NUM_THREADS=1

run_one() {  # run_one <name> <config> [extra tube.py args...]
	local name=$1 cfg=$2; shift 2
	local out=$OUT/$name
	if [ -e "$out" ]; then echo "skip $name (exists)"; return; fi
	"$PY" $P/tube.py --upstream out/cipc/upstream \
		--profile $P/profiles/cros-095-029-v1.json \
		--output "$out" --columns 12 --frames 30 \
		--air-chain-config $H/$cfg "$@" > "$out.log" 2>&1 &
	local pid=$!
	"$PY" $H/watch.py "$out" $pid
	wait $pid
	echo "finished $name (exit $?)"
}

case "${1:-}" in
set1)
	for v in 14 18; do
		run_one c029-hold$v-collar2cm hold$v.json --base-collar-height 0.02 &
		run_one c029-hold$v-collar4cm hold$v.json --base-collar-height 0.04 &
		run_one c029-hold$v-col16     hold$v.json --columns 16 &
		run_one c029-hold$v-nocor     hold$v-nocoriolis.json &
	done ;;
set2)
	for v in 14 18; do
		run_one c029-hold$v-cf050 hold$v-cf050.json &
		run_one c029-hold$v-cf025 hold$v-cf025.json &
	done
	run_one c029-hold18-hyst005 hold18.json --fabric-hysteresis 0.05 &
	run_one c029-hold18-hyst018 hold18.json --fabric-hysteresis 0.18 & ;;
set3)
	# Is the hysteresis stabilization amplitude-limited (friction-like)? Start bent 10 deg.
	run_one c029-hold18-base-bend10    hold18.json --initial-bend-degrees 10 &
	run_one c029-hold18-hyst005-bend10 hold18.json --fabric-hysteresis 0.05 --initial-bend-degrees 10 &
	run_one c029-hold18-hyst018-bend10 hold18.json --fabric-hysteresis 0.18 --initial-bend-degrees 10 &
	# Rate-dependent (viscous) film damping instead of friction-like hysteresis.
	run_one c029-hold18-visc005 hold18.json --fabric-viscous-beta 0.005 &
	run_one c029-hold18-visc020 hold18.json --fabric-viscous-beta 0.02 &
	# Wall shear traction (physics fix) with viscous damping, higher speeds.
	run_one c029-hold22-shvisc hold22-shear.json --fabric-viscous-beta 0.005 &
	run_one c029-hold26-shvisc hold26-shear.json --fabric-viscous-beta 0.005 &
	run_one c029-hold26-shear  hold26-shear.json & ;;
set4)
	# Does a bent tube straighten or kink? (set 3: at 18 m/s a 10 deg bend kinked in 0.2 s)
	run_one c029-hold14-base-bend10  hold14.json --initial-bend-degrees 10 &
	run_one c029-hold14-shear-bend10 hold14-shear.json --initial-bend-degrees 10 &
	run_one c029-hold18-shear-bend10 hold18-shear.json --initial-bend-degrees 10 &
	run_one c029-hold18-shear-bend5  hold18-shear.json --initial-bend-degrees 5 &
	run_one c029-hold18-base-bend5   hold18.json --initial-bend-degrees 5 &
	run_one c029-hold18-cf050-bend10 hold18-cf050.json --initial-bend-degrees 10 & ;;
set5)
	# Set 4: every 5-10 deg start kinks at mid-height in 0.2-0.33 s. Is it the
	# membrane's zero compression stiffness, the crease resolution, or film bending?
	run_one c029-hold18-nh-bend10      hold18.json --membrane-model neo-hookean --initial-bend-degrees 10 &
	run_one c029-hold18-nhshear-bend10 hold18-shear.json --membrane-model neo-hookean --initial-bend-degrees 10 &
	run_one c029-hold14-nhshear-bend10 hold14-shear.json --membrane-model neo-hookean --initial-bend-degrees 10 &
	run_one c029-hold18-col16-bend10   hold18.json --columns 16 --initial-bend-degrees 10 &
	run_one c029-hold18-bendx10-bend10 hold18.json --bending-rigidity 4.12e-6 --initial-bend-degrees 10 &
	run_one c029-hold18-nh-bend5       hold18.json --membrane-model neo-hookean --initial-bend-degrees 5 & ;;
set6)
	# Film membrane (Neo-Hookean) + wall shear: growth from the small default
	# perturbation at 12-22 m/s (threshold estimate), a 10 deg pluck at 12 m/s, mesh check.
	for v in 12 14 18 22; do
		run_one c029-hold$v-film hold$v-shear.json --membrane-model neo-hookean &
	done
	run_one c029-hold12-film-bend10 hold12-shear.json --membrane-model neo-hookean --initial-bend-degrees 10 &
	run_one c029-hold14-film-col16  hold14-shear.json --membrane-model neo-hookean --columns 16 & ;;
baseline)
	run_one c029-hold14-base hold14.json &
	run_one c029-hold18-base hold18.json & ;;
*)
	echo "usage: $0 set1|set2|baseline"; exit 1 ;;
esac
wait
echo "all runs of ${1} done; analyse with: $PY $H/analyze.py"
