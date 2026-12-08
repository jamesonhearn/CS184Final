#!/usr/bin/env bash
# Oscillation frequency of the 2.9 cm Cros film tube just above onset, to compare with De La Rosa Zambrano & Cros
# (2013): nondimensional frequency Omega = sqrt((m_f+m_t)/EI) * omega * L^2, of order 14-16 in theory, and falling as
# the tube gets longer (|gamma| up). Same recipe as cros_isolation/run.sh set6 (film membrane, wall shear, pre-flow,
# 12 columns, default step), but 3 s long so several swings fit before the kink; watch.py stops a run a few air steps
# after its first collapsed band.
#   bash paper_data/run_cros_freq.sh        (5 runs at once, 2 threads each)
set -u
cd "$(dirname "$0")/.."
PY=out/cipc/venv/bin/python
P=tools/cipc-validation
OUT=out/cros_isolation
export OMP_NUM_THREADS=2 OMP_WAIT_POLICY=passive OPENBLAS_NUM_THREADS=1
mkdir -p paper_data/configs
python3 - <<'PY'
import json
base = json.load(open('cros_isolation/hold14-shear.json'))
for v, n in ((13, 0.325),):
	c = dict(base); c['fan_speed_start'] = n
	c['comment'] = f'Cros 2.9 cm frequency run: blower held at relative speed {n} (exit ~{v} m/s); otherwise as hold14-shear.json'
	json.dump(c, open(f'paper_data/configs/cros029-hold{v}-shear.json', 'w'), indent=1)
prof = json.load(open('tools/cipc-validation/profiles/cros-095-029-v1.json'))
for L in (0.80, 0.65):
	p = json.loads(json.dumps(prof)); tag = f'{int(round(L*100)):03d}'
	p['name'] = f'cros-{tag}-029-v1'; p['height_m'] = L
	p.setdefault('provenance', {})['geometry'] = f'Cros 2.9 cm film tube shortened to {L} m (De La Rosa Zambrano & Cros 2013 shortened their tubes in steps)'
	json.dump(p, open(f'tools/cipc-validation/profiles/cros-{tag}-029-v1.json', 'w'), indent=2)
print('configs written')
PY
run_one() {  # run_one <name> <profile> <config>
	local out=$OUT/$1
	[ -e "$out" ] && { echo "skip $1"; return; }
	"$PY" $P/tube.py --upstream out/cipc/upstream --profile $P/profiles/$2.json --output "$out" \
		--columns 12 --frames 90 --membrane-model neo-hookean --air-chain-config $3 > "$out.log" 2>&1 &
	local pid=$!
	"$PY" cros_isolation/watch.py "$out" $pid
	wait $pid; echo "finished $1"
}
run_one c029-hold12-film-3s      cros-095-029-v1 cros_isolation/hold12-shear.json &
run_one c029-hold13-film-3s      cros-095-029-v1 paper_data/configs/cros029-hold13-shear.json &
run_one c029-hold14-film-3s      cros-095-029-v1 cros_isolation/hold14-shear.json &
run_one c029-L080-hold14-film-3s cros-080-029-v1 cros_isolation/hold14-shear.json &
run_one c029-L065-hold14-film-3s cros-065-029-v1 cros_isolation/hold14-shear.json &
wait
