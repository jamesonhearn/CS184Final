"""Render a coupled air-chain run: tube colored by band pressure + time series.

  python3 tools/cipc-validation/render_air_chain.py RUN_DIR OUT.gif [--fps 15]

Works on a cancelled tube.py run too (reads the streamed coupling.jsonl).
"""
import argparse
import json
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib import animation, cm, colors
from mpl_toolkits.mplot3d.art3d import Poly3DCollection


def read_obj(path, count):
	return np.array([[float(v) for v in line.split()[1:4]] for line in path.read_text().splitlines()
		if line.startswith('v ')][:count])


def main():
	parser = argparse.ArgumentParser()
	parser.add_argument('run_dir', type=Path)
	parser.add_argument('output', type=Path)
	parser.add_argument('--fps', type=int, default=15)
	args = parser.parse_args()
	meta = json.loads((args.run_dir/'metadata.json').read_text())
	# run_air_chain.py stores columns/rows at top level; tube.py nests them in 'geometry'.
	geometry = meta.get('geometry', {})
	columns = meta.get('columns', geometry.get('columns'))
	rows = meta.get('rows', geometry.get('rows'))
	# Armed meshes store their vertex count and per-face bands (the torso is not a full grid).
	count = int(geometry.get('vertices', columns*rows)) if 'face_bands' in geometry else columns*rows
	# coupling.json is written at the end of a run; coupling.jsonl is streamed per
	# step, so a cancelled run can still be rendered up to its last step.
	if (args.run_dir/'coupling.json').exists():
		records = json.loads((args.run_dir/'coupling.json').read_text())
	else:
		lines = (args.run_dir/'coupling.jsonl').read_text().splitlines()
		records = []
		for line in lines:
			try:
				records.append(json.loads(line))
			except json.JSONDecodeError:
				break  # last line cut off by the interrupt
		if not records:
			raise SystemExit('No air records in coupling.jsonl')
	faces = np.array([[int(v)-1 for v in line.split()[1:4]] for line in (args.run_dir/'tube.obj').read_text().splitlines()
		if line.startswith('f ')])
	if 'face_bands' in geometry:
		face_band = np.asarray(geometry['face_bands'], dtype=int)
	else:
		cuts = records[0]['band_rows']
		face_band = np.searchsorted(np.asarray(cuts[1:-1]), faces.min(axis=1)//columns, side='right')
	times = np.cumsum([r['dt_s'] for r in records])
	pressure = np.array([r['gauge_pressures_pa'] for r in records])
	throat = np.array([r['throat_areas_m2'] for r in records])/np.array(records[0]['throat_areas_m2'])
	frame_dt = meta.get('frame_dt_s', 1/30)
	frames = sorted((int(p.stem[5:]), p) for p in args.run_dir.glob('shell*.obj'))
	# Only frames covered by air records (a cancelled run may have written one more).
	frames = [f for f in frames if f[0]*frame_dt <= times[-1]+0.5*frame_dt] or frames[:1]
	norm = colors.Normalize(vmin=0, vmax=max(20.0, float(np.percentile(pressure, 99))))
	cmap = cm.viridis
	fig = plt.figure(figsize=(11, 6.5))
	ax3 = fig.add_axes([0.0, 0.02, 0.48, 0.9], projection='3d')
	axp = fig.add_axes([0.58, 0.55, 0.40, 0.36])
	axt = fig.add_axes([0.58, 0.1, 0.40, 0.36], sharex=axp)
	for k in range(pressure.shape[1]):
		axp.plot(times, pressure[:, k], lw=0.8, label=f'band {k}')
	axp.set_ylabel('band gauge pressure (Pa)')
	if pressure.shape[1] <= 10:
		axp.legend(fontsize=6, ncol=4)
	for j in range(throat.shape[1]):
		axt.plot(times, throat[:, j], lw=0.8, label=f'throat {j+1}')
	axt.set_ylabel('throat area / initial'); axt.set_xlabel('time (s)')
	if throat.shape[1] <= 10:
		axt.legend(fontsize=6, ncol=4)
	cursor = [axp.axvline(0, color='k', lw=0.6), axt.axvline(0, color='k', lw=0.6)]
	fig.colorbar(cm.ScalarMappable(norm=norm, cmap=cmap), cax=fig.add_axes([0.40, 0.25, 0.012, 0.5]), label='band pressure (Pa)')
	# Fit the view to the recorded motion (tube.py raises reference tubes 0.45 m).
	first = read_obj(frames[0][1], count)
	height = max(float(first[:, 1].max()), meta.get('height_m', 2.0))

	def draw(i):
		index, path = frames[i]
		t = index*frame_dt
		x = read_obj(path, count)
		r = min(np.searchsorted(times, t), len(records)-1)
		ax3.cla()
		polys = x[faces]
		facecolors = cmap(norm(pressure[r][face_band]))
		ax3.add_collection3d(Poly3DCollection(polys, facecolors=facecolors, edgecolor='k', linewidths=0.1))
		ax3.set_xlim(-0.45*height, 0.45*height); ax3.set_ylim(-0.45*height, 0.45*height); ax3.set_zlim(0, 1.05*height)
		ax3.set_box_aspect((0.9, 0.9, 1.05))
		ax3.view_init(elev=12, azim=-60)
		ax3.set_title(f't = {t:.2f} s', fontsize=9)
		ax3.set_axis_off()
		# OBJ y is up; matplotlib z is up.
		for coll in ax3.collections:
			coll.set_verts([p[:, [0, 2, 1]] for p in polys])
		for c in cursor:
			c.set_xdata([t, t])
		return []

	fig.suptitle('C-IPC cloth + implicit axial air chain (two-way, uncalibrated demo values)', fontsize=10)
	anim = animation.FuncAnimation(fig, draw, frames=len(frames), interval=1000/args.fps)
	anim.save(args.output, writer=animation.PillowWriter(fps=args.fps), dpi=80)


if __name__ == '__main__':
	main()
