"""Data panel for a pressure shot: the simulated slice pressures, timed to the render.

Writes transparent PNG frames (one per render frame) to overlay on a render_dancer.py shot:
  top    pressure map: position along the torso (base -> head) against simulated time, colored like the fabric
         (pale = low, dark = high pressure); a traveling crease shows as a diagonal band; a cursor marks "now"
  bottom pressure profile at the current moment, drawn upright like the dancer (base at the bottom)
  header simulated time and playback speed

Use the same --start/--end/--speed/--fps (and --offset for that run) as the render, so frame k of the panel matches
frame k of the shot. Data: the pressures stored in the bake_run.py cache (band gauge pressures at each saved frame,
linearly interpolated between frames for slow motion). Needs numpy and matplotlib.

  python3 tools/video/pressure_panel.py out/video/5p5ft-85pa-sd052-dthalf-12s.npz --start 4.6 --end 8.2 --speed 0.5 \
      --out out/video/shots/04_hero_slowmo_panel/frame_
  then overlay (one line, from out/video/shots):
  ffmpeg -y -i 04_hero_slowmo.mp4 -framerate 30 -i 04_hero_slowmo_panel/frame_%04d.png -filter_complex "[0:v][1:v]overlay=40:(H-h)/2" -c:v libx264 -crf 16 -preset veryfast -pix_fmt yuv420p 04_hero_slowmo_data.mp4
"""
import argparse
import os

import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.colors import LinearSegmentedColormap  # noqa: E402

# same ramp as render_dancer.PRESSURE_STOPS (pale = low, dark = high); on the dark panel the darkest end is lifted a
# little so it stays visible against the background
STOPS = [(0.0, '#fde68a'), (0.25, '#f6841f'), (0.5, '#c73e4c'), (0.75, '#6a176e'), (1.0, '#3a1a78')]
CMAP = LinearSegmentedColormap.from_list('pressure', [(p, c) for p, c in STOPS])
BG = (0.043, 0.059, 0.102, 0.78)  # stage colour #0b0f1a, partly transparent
FG = '#e9ecf2'


def despike(P, nt=5, ns=3, smooth=3):
	"""Median over nt frames x ns slices (removes one-frame spikes in collapsed slices), then a short moving average
	in time. Used for the profile only; the pressure map shows the raw data."""
	F, B = P.shape
	pt, ps = nt//2, ns//2
	Q = np.pad(P, ((pt, pt), (ps, ps)), mode='edge')
	stack = [Q[i:i + F, j:j + B] for i in range(nt) for j in range(ns)]
	M = np.median(np.stack(stack), axis=0)
	if smooth > 1:
		k = np.ones(smooth)/smooth
		Mp = np.pad(M, ((smooth//2, smooth//2), (0, 0)), mode='edge')
		M = np.stack([np.convolve(Mp[:, b], k, mode='valid') for b in range(B)], axis=1)
	return M


def main():
	ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
	ap.add_argument('cache')
	ap.add_argument('--start', type=float, required=True); ap.add_argument('--end', type=float, required=True)
	ap.add_argument('--speed', type=float, default=1.0); ap.add_argument('--fps', type=int, default=30)
	ap.add_argument('--offset', type=float, default=0.0, help='same time shift as the render used for this run')
	ap.add_argument('--pmin', type=float, default=0.0); ap.add_argument('--pmax', type=float, default=75.0)
	ap.add_argument('--torso-bands', type=int, default=None,
		help='number of torso slices (bands above this are arms); default 60 for 80-band runs, else all')
	ap.add_argument('--window', type=float, default=None,
		help='seconds of simulated time shown in the pressure map (default: the shot window plus 0.5 s each side)')
	ap.add_argument('--size', default='620x1000', help='panel size in pixels, WxH')
	ap.add_argument('--raw-profile', action='store_true', help='plot the profile without the spike filter')
	ap.add_argument('--out', required=True, help='frame prefix, e.g. out/video/shots/04_hero_slowmo_panel/frame_')
	a = ap.parse_args()

	d = np.load(a.cache)
	times = d['times'].astype(float) - a.offset  # shot time t shows run time t + offset
	P = d['pressure'].astype(float)
	nb = a.torso_bands or (60 if P.shape[1] == 80 else P.shape[1])
	P = P[:, :nb]
	frames = max(1, int(round((a.end - a.start)/a.speed*a.fps)) + 1)
	t_shot = a.start + np.arange(frames)/a.fps*a.speed

	Ps = P if a.raw_profile else despike(P)

	def at(t, A=None):
		A = Ps if A is None else A
		i = np.clip(np.searchsorted(times, t) - 1, 0, len(times) - 2)
		w = np.clip((t - times[i])/(times[i + 1] - times[i]), 0, 1)
		return (1 - w)*A[i] + w*A[i + 1]

	w0 = a.start - 0.5 if a.window is None else a.start - 0.5*a.window
	w1 = a.end + 0.5 if a.window is None else a.start + 0.5*a.window
	w0, w1 = max(w0, times[0]), min(w1, times[-1])
	sel = (times >= w0) & (times <= w1)
	pos = (np.arange(nb) + 0.5)/nb  # 0 = base, 1 = head

	W, H = (int(v) for v in a.size.lower().split('x'))
	dpi = 100
	fig = plt.figure(figsize=(W/dpi, H/dpi), dpi=dpi)
	fig.patch.set_alpha(0)
	panel = fig.add_axes([0, 0, 1, 1]); panel.set_axis_off()
	panel.add_patch(plt.Rectangle((0.01, 0.005), 0.98, 0.99, transform=panel.transAxes, facecolor=BG,
		edgecolor=(1, 1, 1, 0.15), lw=1.2, joinstyle='round'))
	title = fig.text(0.07, 0.955, 'Air pressure in each slice', color=FG, fontsize=17, weight='bold')
	sub = fig.text(0.07, 0.925, '', color=FG, fontsize=12, alpha=0.8)

	# pressure map (kymograph)
	ax1 = fig.add_axes([0.17, 0.56, 0.72, 0.33])
	ax1.imshow(P[sel].T, origin='lower', aspect='auto', cmap=CMAP, vmin=a.pmin, vmax=a.pmax,
		extent=[times[sel][0], times[sel][-1], 0, 1], interpolation='bilinear')
	cursor = ax1.axvline(a.start, color='white', lw=2)
	ax1.axvspan(a.start, a.end, color='white', alpha=0.07)
	ax1.set_xlabel('simulated time (s)', color=FG, fontsize=11)
	ax1.set_ylabel('base  →  head', color=FG, fontsize=11)
	ax1.set_yticks([])
	ax1.set_title('slice pressure over time', color=FG, fontsize=12, loc='left')

	# live profile, upright
	ax2 = fig.add_axes([0.17, 0.08, 0.52, 0.38])
	prof_line, = ax2.plot(at(a.start), pos, color='white', lw=1.5, alpha=0.9)
	prof_pts = ax2.scatter(at(a.start), pos, c=at(a.start), cmap=CMAP, vmin=a.pmin, vmax=a.pmax, s=26, zorder=3,
		edgecolors='none')
	lo = min(a.pmin, float(np.percentile(Ps[sel], 0.5)) - 5); hi = max(a.pmax, float(np.percentile(Ps[sel], 99.5)) + 5)
	ax2.set_xlim(lo, hi); ax2.set_ylim(0, 1)
	ax2.set_xlabel('gauge pressure (Pa)', color=FG, fontsize=11)
	ax2.set_ylabel('base  →  head', color=FG, fontsize=11); ax2.set_yticks([])
	ax2.set_title('right now' + ('' if a.raw_profile else ' (spikes filtered)'), color=FG, fontsize=12, loc='left')
	ax2.grid(axis='x', color='white', alpha=0.12)
	# colour bar beside the profile
	axc = fig.add_axes([0.78, 0.08, 0.04, 0.38])
	grad = np.linspace(0, 1, 256)[:, None]
	axc.imshow(grad, origin='lower', aspect='auto', cmap=CMAP, extent=[0, 1, a.pmin, a.pmax])
	axc.set_xticks([]); axc.yaxis.tick_right()
	axc.set_ylabel('Pa', color=FG, fontsize=10, rotation=0, labelpad=10); axc.yaxis.set_label_position('right')

	for ax in (ax1, ax2, axc):
		ax.set_facecolor((0, 0, 0, 0))
		ax.tick_params(colors=FG, labelsize=10)
		for sp in ax.spines.values():
			sp.set_color((1, 1, 1, 0.35))

	os.makedirs(os.path.dirname(os.path.abspath(a.out)), exist_ok=True)
	speed_txt = 'real time' if abs(a.speed - 1) < 1e-6 else f'{1/a.speed:.0f}x slower than real time' if a.speed < 1 else f'{a.speed:g}x'
	for k, t in enumerate(t_shot):
		p = np.clip(at(t), lo, hi)
		prof_line.set_xdata(p)
		prof_pts.set_offsets(np.c_[p, pos]); prof_pts.set_array(p)
		cursor.set_xdata([t, t])
		sub.set_text(f'simulated t = {t:5.2f} s   ·   {speed_txt}')
		fig.savefig(f'{a.out}{k + 1:04d}.png', dpi=dpi, transparent=True)
	plt.close(fig)
	print(f'[pressure_panel] {frames} frames ({t_shot[0]:.2f}-{t_shot[-1]:.2f} s, {nb} torso slices) -> {a.out}####.png')


if __name__ == '__main__':
	main()
