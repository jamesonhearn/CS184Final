"""Speed at which a crease climbs the torso after a fold, from the air network's throat areas (no new runs).

Castillo Flores and Cros (2009, doi:10.1088/1742-6596/166/1/012017) filmed a 39 cm film tube (4 cm, 0.083 kg/m2):
after a collapse the fold climbed at a roughly constant 1.5 m/s while the air moved at 18.8 m/s, and they estimated
the speed from 0.5 rho v^2 = weight per area of the membrane that shuts the tube (surface density x g), giving 1.2 m/s
for their tube. This script measures the same quantity in model runs.

Method: coupling.jsonl has every step's throat areas; torso throat i sits at rest row cuts[i+1] (band_rows) of the
torso grid. Sampled every 1/30 s after the 3.5 s start transient, the crease is the torso throat with the smallest
area relative to its first-step area, when that ratio is below 0.5. Consecutive samples with a crease form an event;
the climb is the longest run in it where the crease keeps moving up (allowing one sample of backtracking), and its
speed is the least-squares slope of rest height against time over that run (at least 4 samples and 25 % of height).
Air speed = median throat-0 mass flow / (1.2 kg/m3 x rest base area).

Run from the repo root:  python3 paper_data/fold_rise.py out/airchain/<run> [...]
Writes paper_data/results/fold-rise.csv (one row per climb) and prints a per-run summary.
"""
import csv, json, math, os, sys
import numpy as np

RHO, START, CREASE, FPS = 1.2, 3.5, 0.5, 30


def load(run):
	m = json.load(open(os.path.join(run, 'metadata.json')))
	g = m['geometry']
	H, rows = g['height_m'], g['rows']
	t, ratio, flow, cuts, a0 = [], [], [], None, None
	now = 0.0
	for line in open(os.path.join(run, 'coupling.jsonl')):
		try:
			r = json.loads(line)
		except ValueError:
			continue   # a run stopped mid-write leaves a truncated last line
		now += r['dt_s']
		if cuts is None:
			cuts = r['band_rows']
		n = len(cuts) - 2
		a = np.array(r['throat_areas_m2'][:n])
		if a0 is None:
			a0 = a.copy()
		t.append(now); ratio.append(a / a0); flow.append(r['ring_mass_flows_kg_s'][0])
	s = np.array(cuts[1:-1]) / (rows - 1) * H
	return np.array(t), np.array(ratio), np.array(flow), s, H, a0, m


def climbs(t, ratio, s, H):
	ts = np.arange(START, t[-1], 1 / FPS)
	idx = np.minimum(np.searchsorted(t, ts), len(t) - 1)
	r = ratio[idx]
	j = r.argmin(1)
	pos = np.where(r[np.arange(len(j)), j] < CREASE, s[j], np.nan)
	depth = r[np.arange(len(j)), j]
	out, i = [], 0
	while i < len(ts):
		if np.isnan(pos[i]):
			i += 1; continue
		k = i
		while k < len(ts) and not np.isnan(pos[k]):
			k += 1
		best, a = (0, 0), i            # longest rising run inside [i, k)
		while a < k:
			b, back = a, 0
			while b + 1 < k and (pos[b + 1] >= pos[b] or (back == 0 and pos[b + 1] >= pos[b] - 0.05 * H)):
				back += pos[b + 1] < pos[b]; b += 1
			if b - a > best[1] - best[0]:
				best = (a, b)
			a = b + 1
		a, b = best
		if b - a + 1 >= 4 and pos[b] - pos[a] >= 0.25 * H:
			v = np.polyfit(ts[a:b + 1], pos[a:b + 1], 1)[0]
			out.append({'start_s': round(float(ts[a]), 2), 'end_s': round(float(ts[b]), 2), 'from_frac': round(float(pos[a] / H), 2),
			            'to_frac': round(float(pos[b] / H), 2), 'speed_m_s': round(float(v), 2),
			            'min_area_ratio': round(float(np.nanmin(depth[a:b + 1])), 2)})
		i = k
	return out


if __name__ == '__main__':
	rows = []
	for run in sys.argv[1:]:
		t, ratio, flow, s, H, a0, m = load(run)
		v_air = float(np.median(flow[t > START])) / (RHO * a0[0])
		sd = m['material']['surface_density_kg_m2'] if 'material' in m else m.get('surface_density_kg_m2')
		v_est = math.sqrt(2 * sd * 9.81 / RHO)
		ev = climbs(t, ratio, s, H)
		for e in ev:
			rows.append({'run': os.path.basename(run.rstrip('/')), 'air_speed_m_s': round(v_air, 1), **e})
		sp = [e['speed_m_s'] for e in ev]
		print(f'{os.path.basename(run.rstrip("/"))}: H {H:.2f} m, air {v_air:.1f} m/s, {len(ev)} climbs, speed '
		      f'{"median %.2f m/s (%.2f-%.2f), %.3f of air" % (np.median(sp), min(sp), max(sp), np.median(sp) / v_air) if sp else "-"}; '
		      f'weight-pressure estimate {v_est:.2f} m/s')
	if rows:
		os.makedirs('paper_data/results', exist_ok=True)
		with open('paper_data/results/fold-rise.csv', 'w', newline='') as f:
			w = csv.DictWriter(f, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
		print('wrote paper_data/results/fold-rise.csv')
