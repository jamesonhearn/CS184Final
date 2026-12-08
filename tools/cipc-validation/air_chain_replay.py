"""One-way replay: drive the air chain with recorded C-IPC frames.

The recorded cloth never felt this air; this shows how the chain's geometry
measures (band volumes, ring throats) and pressures respond to real folded
C-IPC meshes. Two-way coupling uses tube.py --air-chain-config instead.

  python3 air_chain_replay.py RUN_DIR --config air-chain-example.json --output OUT
"""
import argparse
import json
import math
from pathlib import Path
import numpy as np
from air_chain import AirChain, ChainParams, TubeLayout


def read_obj(path, count):
	x = [[float(v) for v in line.split()[1:4]] for line in path.read_text().splitlines() if line.startswith('v ')]
	return np.array(x[:count])


def main():
	parser = argparse.ArgumentParser()
	parser.add_argument('run_dir', type=Path)
	parser.add_argument('--config', type=Path, required=True)
	parser.add_argument('--output', type=Path, required=True)
	parser.add_argument('--dt', type=float, default=1/240)
	args = parser.parse_args()
	meta = json.loads((args.run_dir/'metadata.json').read_text())
	geometry = meta['geometry']
	columns, rows = geometry['columns'], geometry['rows']
	cap_rows = geometry['profile'].get('cap_radial_segments', 0) if geometry.get('outlet_shape') == 'flat_cap' else 0
	config = json.loads(args.config.read_text())
	faces = [[int(v)-1 for v in line.split()[1:4]] for line in (args.run_dir/'tube.obj').read_text().splitlines() if line.startswith('f ')]
	layout = TubeLayout(columns, rows, faces, bands=config.get('bands', 8), cap_rows=config.get('cap_rows', cap_rows))
	params = ChainParams.from_dict(config)
	frames = sorted((int(p.stem[5:]), p) for p in args.run_dir.glob('shell*.obj'))
	frame_dt = meta.get('frame_dt_s', 1/30)
	x0 = read_obj(frames[0][1], columns*rows)
	rest = layout.measure(x0)
	chain = AirChain(params, rest)
	# Inflate on the initial shape first so the replay starts from steady flow.
	for _ in range(int(round(1.0/args.dt))):
		chain.step(rest, args.dt)
	records = []
	previous, previous_index = rest, frames[0][0]
	for index, path in frames:
		x = read_obj(path, columns*rows)
		g = layout.measure(x)
		span = max(index-previous_index, 1)*frame_dt  # frames may be a sparse subset
		steps = max(1, int(round(span/args.dt)))
		for s in range(steps):
			# Interpolate volumes between recorded frames (smooth wall motion).
			w0, w1 = s/steps, (s+1)/steps
			v0 = previous['volumes']+w0*(g['volumes']-previous['volumes'])
			v1 = previous['volumes']+w1*(g['volumes']-previous['volumes'])
			record = chain.step(dict(g, volumes=v1), span/steps, previous_volumes=v0)
		previous, previous_index = g, index
		record.update({'frame': index, 'time_s': index*frame_dt,
			'throat_fraction': (np.asarray(g['throat_areas'])/rest['throat_areas']).tolist(),
			'volume_fraction': (np.asarray(g['volumes'])/rest['volumes']).tolist(),
			'tip_height_m': float(x[-columns:, 1].mean())})
		records.append(record)
	args.output.mkdir(parents=True, exist_ok=True)
	(args.output/'replay.json').write_text(json.dumps({'run': str(args.run_dir), 'band_rows': layout.cuts,
		'config': config, 'records': records}, indent=1))
	try:
		import matplotlib
		matplotlib.use('Agg')
		import matplotlib.pyplot as plt
	except ImportError:
		return
	t = np.array([r['time_s'] for r in records])
	throat = np.array([r['throat_fraction'] for r in records])
	pressure = np.array([r['gauge_pressures_pa'] for r in records])
	fig, axes = plt.subplots(3, 1, figsize=(8, 9), sharex=True)
	for j in range(throat.shape[1]):
		axes[0].plot(t, throat[:, j], label=f'ring {layout.cuts[j+1]}')
	axes[0].set_yscale('log'); axes[0].set_ylabel('throat area / rest'); axes[0].legend(fontsize=7, ncol=4)
	for k in range(pressure.shape[1]):
		axes[1].plot(t, pressure[:, k], label=f'band {k}')
	axes[1].set_ylabel('gauge pressure (Pa)'); axes[1].legend(fontsize=7, ncol=4)
	axes[2].plot(t, [r['tip_height_m'] for r in records], 'k')
	axes[2].set_ylabel('outlet height (m)'); axes[2].set_xlabel('time (s)')
	fig.suptitle('Air chain driven one-way by recorded C-IPC frames (cloth did not feel this air)', fontsize=10)
	fig.tight_layout()
	fig.savefig(args.output/'replay.png', dpi=130)


if __name__ == '__main__':
	main()
