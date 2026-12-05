"""Cros 2.9 cm growth-rate figure (paper Fig. cros). Run from the repo root:
    python3 paper_data/make_cros_growth_figure.py
Reads out/cros_isolation/c029-hold{12,14,18,22}-film and c029-hold{14,18}-film-dthalf; writes
paper_data/results/cros_growth.png. Growth rate as in cros_isolation/analyze.py (log of successive tip-offset peaks,
before any collapsed band); at 12 m/s all peaks are used because they stay below 1 mm.
"""
import glob, json, math, os, re
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import FuncFormatter

ROOT = Path(__file__).resolve().parent.parent
RUNS = ROOT / 'out' / 'cros_isolation'
OUT = ROOT / 'paper_data' / 'results' / 'cros_growth.png'


def tip_offsets(run):
	files = sorted(glob.glob(str(run / 'shell*.obj')), key=lambda s: int(re.findall(r'\d+', os.path.basename(s))[0]))
	out = []
	for f in files:
		v = np.array([[float(a) for a in l.split()[1:4]] for l in open(f) if l.startswith('v ')])
		top = v[v[:, 1] > v[:, 1].max() - 0.01].mean(axis=0)
		out.append(math.hypot(top[0], top[2]))
	return np.array(out)


def summarise(name, threshold=1e-3):
	run = RUNS / name
	meta = json.load(open(run / 'metadata.json'))
	t, collapse = 0.0, None
	for line in open(run / 'coupling.jsonl'):
		try:
			r = json.loads(line)
		except ValueError:
			continue
		t += r.get('air_dt_s', 0.0) or 0.0
		if collapse is None and r.get('collapsed_bands'):
			collapse = t
	rt = tip_offsets(run)
	tt = np.arange(len(rt)) * meta['frame_dt_s']
	m = tt < (collapse if collapse is not None else 1e9)
	ru, tu = rt[m], tt[m]
	peaks = [i for i in range(1, len(ru) - 1) if ru[i] >= ru[i - 1] and ru[i] > ru[i + 1] and ru[i] > threshold]
	growth = float(np.polyfit(tu[peaks], np.log(ru[peaks]), 1)[0]) if len(peaks) >= 2 else None
	return dict(t=tt, r=rt, growth=growth)


S = {n: summarise(n) for n in ('c029-hold14-film', 'c029-hold18-film', 'c029-hold22-film', 'c029-hold14-film-dthalf', 'c029-hold18-film-dthalf')}
S['c029-hold12-film'] = summarise('c029-hold12-film', threshold=0.0)
v_def = np.array([12, 14, 18, 22.])
g_def = np.array([S[f'c029-hold{v}-film']['growth'] for v in (12, 14, 18, 22)])
v_half = np.array([14, 18.])
g_half = np.array([S[f'c029-hold{v}-film-dthalf']['growth'] for v in (14, 18)])
a, b = np.polyfit(v_def[:2], g_def[:2], 1)
onset_model = -b / a
theory = 4.33 / 0.4127   # gamma = 0 Galerkin boundary u = 4.33 over u per m/s (results/cros-theory.csv)
measured = 32.8          # Cros et al., 2.9 cm tube
print('growth', dict(zip(v_def, np.round(g_def, 2))), 'half step', dict(zip(v_half, np.round(g_half, 2))), 'onset', round(onset_model, 1))

plt.rcParams.update({'font.size': 9, 'axes.labelsize': 9, 'axes.titlesize': 9, 'legend.fontsize': 8, 'xtick.labelsize': 7,
                     'ytick.labelsize': 7, 'axes.spines.top': False, 'axes.spines.right': False, 'legend.frameon': False,
                     'savefig.dpi': 400, 'savefig.bbox': 'tight', 'axes.titlelocation': 'left'})
INK, LIGHT, ACC, GREY = '#1f3b73', '#6a8ccf', '#c0392b', '#7f7f7f'
fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(3.33, 4.3), gridspec_kw=dict(height_ratios=[1.05, 1], hspace=0.6))
ax1.axhline(0, color=GREY, lw=0.6)
ax1.plot(v_def, g_def, 'o-', color=INK, ms=4.5, lw=1.1, label='step 1/240 s')
ax1.plot(v_half, g_half, 's', mfc='white', mec=INK, mew=1.0, ms=6.5, label='step 1/480 s')
ax1.axvline(measured, color=ACC, ls='--', lw=0.9)
ax1.text(measured - 0.4, 10.6, 'measured\nonset', color=ACC, ha='right', va='top', fontsize=7)
ax1.axvline(theory, color=GREY, ls=':', lw=0.9)
ax1.text(theory + 0.3, 10.6, 'beam theory,\nno gravity', color=GREY, ha='left', va='top', fontsize=7)
ax1.annotate(f'model onset {onset_model:.1f} m/s', xy=(onset_model, 0), xytext=(16, -0.85), fontsize=7, va='center',
             arrowprops=dict(arrowstyle='-', lw=0.6, color=INK), color=INK)
ax1.set_xlim(9, 34.5); ax1.set_ylim(-1.5, 11)
ax1.set_xlabel('Held air speed (m/s)'); ax1.set_ylabel('Growth rate (1/s)')
ax1.set_title('Model flutters at a third of the measured speed', x=-0.12)
ax1.legend(loc='center left', bbox_to_anchor=(0.5, 0.52), handlelength=1.4)
ax1.text(-0.2, 1.04, 'a', transform=ax1.transAxes, fontweight='bold', fontsize=10)
for key, col in (('c029-hold18-film', INK), ('c029-hold14-film', LIGHT)):
	for suf, ls in (('', '-'), ('-dthalf', '--')):
		s = S[key + suf]; m = s['r'] > 0
		ax2.plot(s['t'][m], 1000 * s['r'][m], ls, color=col, lw=1.0)
ax2.text(0.74, 45, '18 m/s', color=INK, fontsize=8, ha='center', va='bottom')
ax2.text(0.86, 1.2, '14 m/s', color=LIGHT, fontsize=8, ha='center', va='top')
ax2.plot([], [], '-', color=GREY, lw=1.0, label='step 1/240 s'); ax2.plot([], [], '--', color=GREY, lw=1.0, label='step 1/480 s')
ax2.set_yscale('log'); ax2.set_xlim(0, 1.0); ax2.set_ylim(0.005, 300)
ax2.yaxis.set_major_formatter(FuncFormatter(lambda y, _: f'{y:g}'))
ax2.set_xlabel('Time (s)'); ax2.set_ylabel('Tip offset (mm)')
ax2.set_title('Half the time step gives the same growth', x=-0.12)
ax2.legend(loc='upper left', handlelength=1.8)
ax2.text(-0.2, 1.04, 'b', transform=ax2.transAxes, fontweight='bold', fontsize=10)
fig.savefig(OUT)
print('wrote', OUT)
