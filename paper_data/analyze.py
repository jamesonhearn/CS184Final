"""Summarise the paper-data runs in out/paper_data/ (and reference runs elsewhere).

usage: out/cipc/venv/bin/python paper_data/analyze.py   -> tables on stdout + out/paper_data/summary.json
Sections: coupling ladder (Cros growth rates; 10 ft lean history), Cros diameters, stand-up
threshold, energy before/after, performance."""
import glob, json, math, os, re, sys
import numpy as np

ROOT = 'out/paper_data'
REF = {  # existing runs used as the "full" rung of the ladder
	'cros029-hold14-full': 'out/cros_isolation/c029-hold14-film',
	'cros029-hold18-full': 'out/cros_isolation/c029-hold18-film',
	'10ft-210pa-shear-full-10s': 'out/airchain/12in-lw-210pa-head60-b40-k20000-nocol-shear-10s',
}


def frames(run):
	return sorted(glob.glob(os.path.join(run, 'shell*.obj')), key=lambda s: int(re.findall(r'\d+', os.path.basename(s))[0]))


def verts(path, limit=None):
	v = np.array([[float(a) for a in l.split()[1:4]] for l in open(path) if l.startswith('v ')])
	return v[:limit] if limit else v


def records(run):
	try:
		return [json.loads(l) for l in open(os.path.join(run, 'coupling.jsonl'))]
	except (OSError, ValueError):
		return []


def meta(run):
	try:
		return json.load(open(os.path.join(run, 'metadata.json')))
	except (OSError, ValueError):
		return {}


def cros_summary(run):
	"""Tip oscillation growth rate (peaks of the tip's distance from the axis), exit speed, collapse,
	and whether the tube stood (top height kept within 10 % of the start)."""
	fs = frames(run)
	if not fs:
		return None
	dt = meta(run).get('frame_dt_s', 1/30)
	tips, tops = [], []
	for f in fs:
		v = verts(f)
		t = v[v[:, 1] > v[:, 1].max()-0.01].mean(axis=0)
		tips.append(math.hypot(t[0], t[2])); tops.append(v[:, 1].max())
	recs = records(run)
	collapse, tt, speeds = None, 0.0, []
	for r in recs:
		tt += r.get('air_dt_s', 0.0) or 0.0
		a = sum(r['outlet_areas_m2'])
		if collapse is None:
			speeds.append(sum(r['outlet_flows_kg_s'])/1.2/a if a else 0.0)
		if collapse is None and r.get('collapsed_bands'):
			collapse = tt
	tips = np.array(tips); times = np.arange(len(tips))*dt
	use = times < (collapse if collapse is not None else 1e9)
	rt, ts = tips[use], times[use]
	peaks = [i for i in range(1, len(rt)-1) if rt[i] >= rt[i-1] and rt[i] > rt[i+1] and rt[i] > 3e-4]
	growth = float(np.polyfit(ts[peaks], np.log(rt[peaks]), 1)[0]) if len(peaks) >= 2 else None
	return {'frames': len(fs)-1, 'exit_m_s': round(float(np.median(speeds[5:])), 1) if len(speeds) > 5 else None,
		'growth_per_s': None if growth is None else round(growth, 2), 'peaks': len(peaks),
		'max_tip_mm': round(1000*float(rt.max()), 1) if len(rt) else None,
		'collapse_s': None if collapse is None else round(collapse, 3),
		'stood': bool(min(tops) > 0.9*tops[0]), 'top_drop_mm': round(1000*(tops[0]-min(tops)), 1)}


def lean_history(run, every=6):
	"""Lean (deg) of the top of the torso about the base, every `every` frames."""
	fs = frames(run)
	torso = (meta(run).get('geometry') or {}).get('arms', {}).get('torso_vertex_count')
	out = []
	for f in fs[::every]:
		v = verts(f, torso)
		top = v[v[:, 1] > v[:, 1].max()-0.15].mean(axis=0)
		out.append(math.degrees(math.atan2(math.hypot(top[0], top[2]), max(top[1]-v[:, 1].min(), 1e-6))))
	return np.array(out), every*meta(run).get('frame_dt_s', 1/30)


def tenft_summary(run):
	lean, step = lean_history(run)
	if not len(lean):
		return None
	over = lean > 15
	episodes = int(((over[1:]) & (~over[:-1])).sum() + over[0])
	moving = np.flatnonzero(lean > 3)
	settle = None if not len(moving) or moving[-1] == len(lean)-1 else round(float((moving[-1]+1)*step), 1)
	recs = records(run)
	p0 = [r['gauge_pressures_pa'][0] for r in recs[len(recs)//2:]] if recs else []
	return {'seconds': round(float((len(lean)-1)*step), 1), 'max_lean_deg': round(float(lean.max()), 1),
		'episodes_over_15deg': episodes, 'settled_from_s': settle, 'late_base_pa': round(float(np.mean(p0))) if p0 else None,
		'lean_every_0.2s': [round(float(x), 1) for x in lean]}


def energy_summary(run):
	recs = records(run)
	if not recs:
		return None
	def total(key):
		return float(sum(r.get('energy_j', {}).get(key, 0.0) for r in recs))
	inj = float(sum(r.get('outside_air', {}).get('added_mass_injection_j', 0.0) for r in recs))
	drag = float(sum(r.get('outside_air', {}).get('drag_power_w', 0.0)*(r.get('dt_s') or r.get('air_dt_s') or 0.0) for r in recs))
	ke = [r.get('energy_j', {}).get('kinetic', 0.0) for r in recs]
	lean, _ = lean_history(run)
	return {'momentum_work_j': round(total('momentum'), 2), 'coriolis_j': round(total('coriolis'), 2),
		'pressure_work_j': round(total('pressure'), 2), 'gravity_work_j': round(total('gravity'), 2),
		'fan_in_j': round(total('fan_in'), 2), 'added_mass_injection_j': round(inj, 2), 'drag_loss_j': round(drag, 2),
		'peak_kinetic_j': round(max(ke), 3), 'max_lean_deg': round(float(lean.max()), 1) if len(lean) else None}


def perf_summary(run, seconds):
	m = meta(run)
	n = len(frames(run))-1
	try:
		iters = [int(l.split()[0]) for l in open(os.path.join(run, 'counter.txt')) if l.strip()]
	except OSError:
		iters = []
	recs = records(run)
	return {'vertices': m.get('vertices'), 'bands': (recs[0] and len(recs[0].get('gauge_pressures_pa', []))) if recs else None,
		'frames': n, 'wall_s': round(seconds, 1), 'wall_s_per_sim_s': round(seconds/(n/30), 1) if n else None,
		'newton_iters_per_step': round(float(np.mean(iters)), 1) if iters else None}


summary = {}
print('== Coupling ladder: Cros 2.9 cm (growth rate of the tip oscillation, /s; >0 grows) ==')
for v in (14, 18):
	for mode in ('full', 'sealed', 'lumped', 'uniform'):
		run = REF.get(f'cros029-hold{v}-{mode}', os.path.join(ROOT, f'cros029-hold{v}-{mode}'))
		s = cros_summary(run) if os.path.isdir(run) else None
		summary[f'ladder-cros-{v}-{mode}'] = s
		print(f'  {v} m/s {mode:8s}', s if s else '(missing)')
print('\n== Coupling ladder: 10 ft, 210 Pa, head 60 %, no collar, 40 deg start ==')
for mode in ('full', 'sealed', 'lumped', 'uniform'):
	run = REF['10ft-210pa-shear-full-10s'] if mode == 'full' else os.path.join(ROOT, f'10ft-210pa-shear-{mode}-8s')
	s = tenft_summary(run) if os.path.isdir(run) else None
	summary[f'ladder-10ft-{mode}'] = s
	if s:
		print(f'  {mode:8s} max lean {s["max_lean_deg"]} deg, episodes >15 deg {s["episodes_over_15deg"]}, '
			f'settled from {s["settled_from_s"]} s, late base {s["late_base_pa"]} Pa ({s["seconds"]} s)')
	else:
		print(f'  {mode:8s} (missing)')
print('\n== Cros diameters (measured onset: 1.5 cm 20.9 m/s, 2.2 cm 27.7, 2.9 cm 32.8) ==')
for d in ('015', '022'):
	for f in ('060', '080', '100'):
		run = os.path.join(ROOT, f'cros{d}-hold{f}')
		s = cros_summary(run) if os.path.isdir(run) else None
		summary[f'diam-{d}-{f}'] = s
		print(f'  {d} at {int(f)/100:.1f}x onset', s if s else '(missing)')
print('\n== Stand-up threshold, 2.9 cm (weight pressure ~107 Pa; paper: threshold = weight pressure) ==')
for v in ('09', '10', '11'):
	run = os.path.join(ROOT, f'cros029-standup{v}')
	s = cros_summary(run) if os.path.isdir(run) else None
	if s:
		recs = records(run)
		s['base_pa'] = round(float(np.median([r['gauge_pressures_pa'][0] for r in recs[5:]]))) if len(recs) > 5 else None
	summary[f'standup-{v}'] = s
	print(f'  ~{int(v)} m/s', s if s else '(missing)')
print('\n== Energy before/after (10 ft head 85 %, 210 Pa, 3 s from 40 deg) ==')
for t in ('corrected', 'jetspeed', 'nofeedback', 'velocitycarry', 'allold'):
	run = os.path.join(ROOT, f'energy-head85-{t}-3s')
	s = energy_summary(run) if os.path.isdir(run) else None
	summary[f'energy-{t}'] = s
	print(f'  {t:13s}', s if s else '(missing)')
print('\n== Performance (Cros 2.9 cm, 14 m/s, 1 s; runs made one at a time) ==')
times = {}
try:
	for l in open(os.path.join(ROOT, 'perf-times.txt')):
		name, sec = l.split(); times[name] = float(sec)
except OSError:
	pass
for name, sec in sorted(times.items()):
	s = perf_summary(os.path.join(ROOT, name), sec)
	summary[name] = s
	print(f'  {name:12s}', s)
json.dump(summary, open(os.path.join(ROOT, 'summary.json'), 'w'), indent=1)
print(f'\nwritten {ROOT}/summary.json')
