"""Summaries for the extra runs (paper_data/run_extra.sh). From the repo root:
    out/cipc/venv/bin/python paper_data/analyze_extra.py
Works on finished or partial runs (reads whatever frames exist).

10 ft: lean of the torso top (centroid of the top 15 cm of torso vertices, about the lowest torso vertex), fold
episodes (lean crossing 15 deg), upright spells (lean < 8 deg for >= 0.5 s) and fold-recovery cycles (top height
falls below 3.0 m and climbs back above 3.4 m), with the time each cycle's recovery took.
Cros: did the tube stand (top kept within 10 % of its start), top drop, base pressure, exit speed.
"""
import glob, json, math, os, re
import numpy as np


def frames(run):
	return sorted(glob.glob(os.path.join(run, 'shell*.obj')), key=lambda s: int(re.findall(r'\d+', os.path.basename(s))[0]))


def verts(path, limit=None):
	v = np.array([[float(a) for a in l.split()[1:4]] for l in open(path) if l.startswith('v ')])
	return v[:limit] if limit else v


def records(run):
	out = []
	try:
		for l in open(os.path.join(run, 'coupling.jsonl')):
			try:
				out.append(json.loads(l))
			except ValueError:
				break
	except OSError:
		pass
	return out


def meta(run):
	try:
		return json.load(open(os.path.join(run, 'metadata.json')))
	except (OSError, ValueError):
		return {}


def spells(mask, t, min_len):
	out, i = [], 0
	while i < len(mask):
		if mask[i]:
			j = i
			while j < len(mask) and mask[j]:
				j += 1
			if t[j-1] - t[i] >= min_len:
				out.append((round(float(t[i]), 1), round(float(t[j-1]), 1)))
			i = j
		else:
			i += 1
	return out


def tenft(run, every=2):
	fs = frames(run)
	if len(fs) < 3:
		return None
	m = meta(run)
	fdt = m.get('frame_dt_s', 1/30)
	torso = (m.get('geometry') or {}).get('arms', {}).get('torso_vertex_count')
	lean, top = [], []
	for f in fs[::every]:
		try:
			v = verts(f, torso)
		except ValueError:
			break
		c = v[v[:, 1] > v[:, 1].max()-0.15].mean(axis=0)
		lean.append(math.degrees(math.atan2(math.hypot(c[0], c[2]), max(c[1]-v[:, 1].min(), 1e-6))))
		top.append(v[:, 1].max())
	lean, top = np.array(lean), np.array(top)
	t = np.arange(len(lean))*every*fdt
	over = lean > 15
	starts = [round(float(t[i]), 1) for i in np.flatnonzero(over[1:] & ~over[:-1]) + 1]
	# fold-recovery cycles after the start transient (t > 4 s): top below 3.0 m, then back above 3.4 m
	cycles, i = [], int(np.searchsorted(t, 4.0))
	while i < len(top):
		if top[i] < 3.0:
			j = i
			while j < len(top) and top[j] < 3.4:
				j += 1
			k = i + int(np.argmin(top[i:j])) if j > i else i
			cycles.append({'fold_s': round(float(t[i]), 1), 'lowest_m': round(float(top[k]), 2),
				'recovered_s': round(float(t[j]), 1) if j < len(top) else None,
				'recovery_s': round(float(t[j]-t[k]), 2) if j < len(top) else None})
			i = j
		i += 1
	recs = records(run)
	p0 = [r['gauge_pressures_pa'][0] for r in recs[len(recs)//2:]]
	return {'seconds': round(float(t[-1]), 1), 'max_lean_deg': round(float(lean.max()), 1),
		'fold_episode_starts_s': starts, 'upright_spells_s': spells(lean < 8, t, 0.5),
		'cycles_after_4s': cycles, 'late_base_pa': round(float(np.mean(p0))) if p0 else None,
		'lean_every_0.5s': [round(float(x)) for x in lean[::max(1, int(round(0.5/(every*fdt))))]]}


def cros(run):
	fs = frames(run)
	if len(fs) < 2:
		return None
	vs = [verts(f) for f in fs]
	tops = [v[:, 1].max() for v in vs]
	tips = []
	for v in vs:
		c = v[v[:, 1] > v[:, 1].max()-0.01].mean(axis=0)
		tips.append(math.hypot(c[0], c[2]))
	tips = np.array(tips); times = np.arange(len(tips))*meta(run).get('frame_dt_s', 1/30)
	peaks = [i for i in range(1, len(tips)-1) if tips[i] >= tips[i-1] and tips[i] > tips[i+1] and tips[i] > 3e-4]
	growth = float(np.polyfit(times[peaks], np.log(tips[peaks]), 1)[0]) if len(peaks) >= 2 else None
	recs = records(run)
	speeds = [sum(r['outlet_flows_kg_s'])/1.2/sum(r['outlet_areas_m2']) for r in recs if sum(r['outlet_areas_m2'])]
	p0 = [r['gauge_pressures_pa'][0] for r in recs]
	return {'seconds': round((len(fs)-1)*meta(run).get('frame_dt_s', 1/30), 2),
		'stood': bool(min(tops) > 0.9*tops[0]), 'top_drop_mm': round(1000*(tops[0]-min(tops)), 1),
		'end_top_drop_mm': round(1000*(tops[0]-tops[-1]), 1),
		'base_pa': round(float(np.median(p0[5:])), 1) if len(p0) > 5 else None,
		'exit_m_s': round(float(np.median(speeds[5:])), 2) if len(speeds) > 5 else None,
		'collapsed': any(r.get('collapsed_bands') for r in recs),
		'growth_per_s': None if growth is None else round(growth, 2), 'peaks': len(peaks),
		'max_tip_mm': round(1000*float(tips.max()), 1)}


summary = {}
print('== 10 ft cycle runs')
for run in sorted(glob.glob('out/airchain/12in-lw-210pa-nocol-shear-fan3-*-[23]0s')):
	s = tenft(run)
	if not s:
		print(f'{os.path.basename(run)}: no frames yet'); continue
	summary[os.path.basename(run)] = s
	print(f'{os.path.basename(run)}: {s["seconds"]} s, max lean {s["max_lean_deg"]}, fold episodes at {s["fold_episode_starts_s"]}')
	print(f'   upright spells {s["upright_spells_s"]}')
	print(f'   fold-recovery cycles after 4 s: {s["cycles_after_4s"]}')
	print(f'   lean every 0.5 s: {" ".join(map(str, s["lean_every_0.5s"]))}')
print('== Cros 2.9 cm stand-up (weight pressure ~107 Pa)')
for run in sorted(glob.glob('out/paper_data/cros029-standup*') + glob.glob('out/paper_data/cros029-buckle*')):
	if not os.path.isdir(run):
		continue
	s = cros(run)
	if not s:
		print(f'{os.path.basename(run)}: no frames yet'); continue
	summary[os.path.basename(run)] = s
	print(f'{os.path.basename(run)}: {s["seconds"]} s, exit {s["exit_m_s"]} m/s, base {s["base_pa"]} Pa, stood {s["stood"]}, '
	      f'max top drop {s["top_drop_mm"]} mm (end {s["end_top_drop_mm"]} mm), collapsed {s["collapsed"]}')
print('== Cros 2.9 cm matched-speed coupling ladder (full network: 2.43 /s at 14.0 m/s, 5.48 /s at 18.0 m/s)')
for run in sorted(glob.glob('out/paper_data/cros029-hold*-matched')):
	if not os.path.isdir(run):
		continue
	s = cros(run)
	if not s:
		print(f'{os.path.basename(run)}: no frames yet'); continue
	summary[os.path.basename(run)] = s
	print(f'{os.path.basename(run)}: exit {s["exit_m_s"]} m/s, growth {s["growth_per_s"]} /s ({s["peaks"]} peaks), '
	      f'max tip {s["max_tip_mm"]} mm, collapsed {s["collapsed"]}')
def folds(run, start=3.5, every=3):
	"""Same fold detector as for demo.mp4: torso height / its 95th percentile after `start`; fold < 0.85,
	recovered > 0.95. Returns interval between fold onsets, lowest height, lowest-to-upright time, upright gaps."""
	fs = frames(run)
	if len(fs) < 10:
		return None
	m = meta(run); fdt = m.get('frame_dt_s', 1/30)
	torso = (m.get('geometry') or {}).get('arms', {}).get('torso_vertex_count')
	t, h = [], []
	for f in fs[::every]:
		try:
			v = verts(f, torso)
		except ValueError:
			break
		t.append(int(re.findall(r'\d+', os.path.basename(f))[0])*fdt); h.append(v[:, 1].max()-v[:, 1].min())
	t, h = np.array(t), np.array(h)
	if t[-1] <= start + 1:
		return None
	hn = h/np.percentile(h[t > start], 95)
	ev, i = [], int(np.searchsorted(t, start))
	while i < len(t):
		if hn[i] < 0.85:
			j = i
			while j < len(t) and hn[j] < 0.95:
				j += 1
			k = i + int(np.argmin(hn[i:j]))
			ev.append((float(t[i]), float(hn[k]), float(t[j]-t[k]) if j < len(t) else None, float(t[j]) if j < len(t) else None))
			i = j
		i += 1
	on = [e[0] for e in ev]
	gaps = [on[q+1]-ev[q][3] for q in range(len(ev)-1) if ev[q][3] is not None]
	r2 = lambda x: None if x is None else round(x, 2)
	return {'seconds': round(float(t[-1]), 1), 'folds': len(ev), 'onsets_s': [round(x, 1) for x in on],
		'interval_median_s': r2(float(np.median(np.diff(on)))) if len(on) > 1 else None,
		'lowest_median': r2(float(np.median([e[1] for e in ev]))) if ev else None,
		'recovery_median_s': r2(float(np.median([e[2] for e in ev if e[2] is not None]))) if any(e[2] is not None for e in ev) else None,
		'upright_gap_median_s': r2(float(np.median(gaps))) if gaps else None}


print('== Fold timing (real 5.5 ft dancer, demo.mp4: interval 2.54 s, lowest 0.65, recovery 0.53 s, upright gap 0.67 s;'
      ' x1.35 for 10 ft)')
for run in sorted(glob.glob('out/airchain/5p5ft-*') + glob.glob('out/airchain/12in-lw-210pa-nocol-shear-fan3-*-[23]0s')
		+ glob.glob('out/airchain/12in-lw-210pa-nocol-shear-*dt*') + glob.glob('out/airchain/12in-lw-210pa-nocol-shear-head63-fan6-12s')
		+ glob.glob('out/airchain/12in-lw-210pa-nocol-shear-fan3-12s')):
	if not os.path.isdir(run):
		continue
	s = folds(run)
	if s:
		summary['folds:' + os.path.basename(run)] = s
		print(f'{os.path.basename(run)}: {s}')

print('== Low-rank (Woodbury) vs dense gas solve, sealed bands, 18 m/s')
a, b = 'out/paper_data/cros029-solve-low_rank', 'out/paper_data/cros029-solve-dense'
fa, fb = frames(a), frames(b)
n = min(len(fa), len(fb))
if n:
	diffs = [float(np.abs(verts(fa[i]) - verts(fb[i])).max()) for i in range(n)]
	ra, rb = records(a), records(b)
	pd = max((abs(x - y) for r1, r2 in zip(ra, rb) for x, y in zip(r1['gauge_pressures_pa'], r2['gauge_pressures_pa'])), default=None)
	summary['solve_agreement'] = {'frames': n, 'max_vertex_diff_m_by_frame': diffs, 'max_band_pressure_diff_pa': pd}
	print(f'{n} frames; max vertex difference {max(diffs)*1000:.4f} mm (tube diameter 29 mm); by frame (mm): '
	      f'{" ".join(f"{d*1000:.4f}" for d in diffs)}; max band pressure difference {pd} Pa')
else:
	print('no frames yet')
os.makedirs('out/paper_data', exist_ok=True)
json.dump(summary, open('out/paper_data/extra-summary.json', 'w'), indent=1)
print('wrote out/paper_data/extra-summary.json')
