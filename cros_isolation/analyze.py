"""Summarise the Cros isolation runs: onset, collapse, oscillation growth rate.

usage: analyze.py [out/cros_isolation]   -> table on stdout, summary.csv, tips.png
Growth rate sigma (1/s): slope of log(peak tip offset) over time, from the local
maxima of the tip's distance from the base axis (before any collapse). sigma > 0:
the oscillation grows (unstable at that speed); sigma <= 0: it decays. For a variant
run at both 14 and 18 m/s, the speed where sigma crosses 0 is interpolated (or
extrapolated, marked ~) as its threshold estimate."""
import csv, glob, json, math, os, re, sys
import numpy as np

root = sys.argv[1] if len(sys.argv) > 1 else 'out/cros_isolation'

def tip_offsets(run):
	files = sorted(glob.glob(os.path.join(run, 'shell*.obj')), key=lambda s: int(re.findall(r'\d+', os.path.basename(s))[0]))
	offsets = []
	for f in files:
		v = np.array([[float(a) for a in l.split()[1:4]] for l in open(f) if l.startswith('v ')])
		top = v[v[:, 1] > v[:, 1].max()-0.01].mean(axis=0)
		offsets.append(math.hypot(top[0], top[2]))
	return np.array(offsets)

def summarise(run):
	name = os.path.basename(run)
	meta = json.load(open(os.path.join(run, 'metadata.json')))
	frame_dt = meta['frame_dt_s']
	try:
		recs = [json.loads(l) for l in open(os.path.join(run, 'coupling.jsonl'))]
	except (OSError, ValueError):
		recs = []
	t, onset, collapse, speeds = 0.0, None, None, []
	for r in recs:
		t += r.get('air_dt_s', 0.0) or 0.0
		area = sum(r['outlet_areas_m2'])
		v = sum(r['outlet_flows_kg_s'])/1.2/area if area else 0.0
		if collapse is None:
			speeds.append(v)
		if onset is None and max(r.get('bend_turn_deg') or [0.0]) > 5:
			onset = t
		if collapse is None and r.get('collapsed_bands'):
			collapse = t
	r_tip = tip_offsets(run)
	times = np.arange(len(r_tip))*frame_dt
	usable = times < (collapse if collapse is not None else 1e9)
	rt, tt = r_tip[usable], times[usable]
	peaks = [i for i in range(1, len(rt)-1) if rt[i] >= rt[i-1] and rt[i] > rt[i+1] and rt[i] > 1e-3]
	sigma, method = None, ''
	if len(peaks) >= 2:
		sigma = float(np.polyfit(tt[peaks], np.log(rt[peaks]), 1)[0]); method = f'{len(peaks)} peaks'
	elif (rt > 1e-3).sum() >= 3:
		m = rt > 1e-3
		sigma = float(np.polyfit(tt[m], np.log(rt[m]), 1)[0]); method = 'log fit (no 2 peaks)'
	return {'run': name, 'frames': len(r_tip)-1, 'records': len(recs),
		'exit_speed_m_s': round(float(np.median(speeds[5:])) if len(speeds) > 5 else float('nan'), 1),
		'onset_s': None if onset is None else round(onset, 3),
		'collapse_s': None if collapse is None else round(collapse, 3),
		'stopped_after_collapse': os.path.exists(os.path.join(run, 'STOPPED_AFTER_COLLAPSE')),
		'max_tip_offset_mm': round(1000*float(rt.max()) if len(rt) else 0.0, 1),
		'growth_per_s': None if sigma is None else round(sigma, 2), 'growth_method': method,
		'_t': times.tolist(), '_r': r_tip.tolist()}

runs = sorted(d for d in glob.glob(os.path.join(root, '*')) if os.path.isdir(d) and os.path.exists(os.path.join(d, 'metadata.json')))
rows = [summarise(d) for d in runs]
cols = ['run', 'frames', 'exit_speed_m_s', 'onset_s', 'collapse_s', 'max_tip_offset_mm', 'growth_per_s', 'growth_method']
print(' | '.join(cols))
for r in rows:
	print(' | '.join(str(r[c]) for c in cols))
with open(os.path.join(root, 'summary.csv'), 'w', newline='') as f:
	w = csv.DictWriter(f, fieldnames=cols+['records', 'stopped_after_collapse'], extrasaction='ignore')
	w.writeheader(); w.writerows(rows)

# Threshold estimates: variant = run name with the speed removed (c029-hold14-X -> X).
groups = {}
for r in rows:
	m = re.match(r'c029-hold(\d+)-(.+)', r['run'])
	if m and r['growth_per_s'] is not None and r['exit_speed_m_s'] == r['exit_speed_m_s']:
		groups.setdefault(m.group(2), []).append((r['exit_speed_m_s'], r['growth_per_s']))
print('\nthreshold estimate (growth rate 0), measured onset 32.8 m/s:')
for k, pts in sorted(groups.items()):
	if len(pts) < 2:
		print(f'  {k}: needs both speeds'); continue
	(v1, s1), (v2, s2) = sorted(pts)[:2]
	if s1 == s2:
		print(f'  {k}: growth equal at both speeds'); continue
	vc = v1-s1*(v2-v1)/(s2-s1)
	mark = '' if min(v1, v2) <= vc <= max(v1, v2) else '~'
	print(f'  {k}: {mark}{vc:.1f} m/s ({vc/32.8:.2f} x measured)  [growth {s1} at {v1}, {s2} at {v2} m/s]')
try:
	import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
	fig, ax = plt.subplots(figsize=(8, 5))
	for r in rows:
		ax.plot(r['_t'], 1000*np.array(r['_r']), label=r['run'])
	ax.set_yscale('log'); ax.set_xlabel('time (s)'); ax.set_ylabel('tip offset from axis (mm)'); ax.legend(fontsize=7)
	fig.savefig(os.path.join(root, 'tips.png'), dpi=110, bbox_inches='tight'); print(f'\nplot: {root}/tips.png')
except Exception as e:
	print(f'(no plot: {e})')
