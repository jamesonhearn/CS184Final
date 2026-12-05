"""Pack an air-chain run into one small .npz for render_dancer.py (Blender).

Reads a run folder written by tube.py / run_air_chain.py:
  shell<N>.obj     one mesh per frame (fabric vertices first, then floor obstacle)
  metadata.json    geometry (vertex count, face_bands), frame_dt_s, inlet elevation
  coupling.jsonl   one air record per solver step (dt_s, gauge_pressures_pa)

Writes:
  positions   (F, V, 3) float32  fabric vertex positions per frame, OBJ axes (y up)
  faces       (T, 3)    int32    fabric triangles (0-based)
  face_band   (T,)      int16    air band of each triangle
  pressure    (F, B)    float32  band gauge pressure (Pa) at each frame time
  times       (F,)      float32  simulated time of each frame (s)
  frame_dt, inlet_elevation, height (scalars), run (name)

Only numpy is needed. Example:
  python tools/video/bake_run.py out/airchain/5p5ft-85pa-sd052-dthalf-12s out/video/full.npz
"""
import argparse
import json
from pathlib import Path

import numpy as np


def read_obj(path, n_vertices, n_faces=None):
	verts, faces = [], []
	with open(path) as f:
		for line in f:
			if line.startswith('v '):
				if len(verts) < n_vertices:
					verts.append(line.split()[1:4])
			elif n_faces is not None and line.startswith('f '):
				if len(faces) < n_faces:
					faces.append([int(v.split('/')[0]) - 1 for v in line.split()[1:4]])
	return np.asarray(verts, dtype=np.float32), (np.asarray(faces, dtype=np.int32) if n_faces is not None else None)


def load_records(run_dir):
	"""Air records from coupling.jsonl (streamed) or coupling.json (list), or [] if neither exists."""
	recs = []
	if (run_dir/'coupling.jsonl').exists():
		with open(run_dir/'coupling.jsonl') as f:
			for line in f:
				try:
					recs.append(json.loads(line))
				except json.JSONDecodeError:
					break  # last line cut off by an interrupted run
	elif (run_dir/'coupling.json').exists():
		data = json.loads((run_dir/'coupling.json').read_text())
		recs = data if isinstance(data, list) else data.get('records', [])
	return recs


def read_air_records(recs):
	"""Step end times and band gauge pressures; None if the records carry no band pressures (e.g. packet solver)."""
	if not recs or 'gauge_pressures_pa' not in recs[0]:
		return None, None
	if 'dt_s' in recs[0]:
		times = np.cumsum([r['dt_s'] for r in recs])
	else:
		times = np.asarray([r.get('time', 0.0) for r in recs], dtype=float)
	return times, np.asarray([r['gauge_pressures_pa'] for r in recs], dtype=np.float32)


def _pad(lists):
	n = max((len(l) for l in lists), default=0)
	out = -np.ones((len(lists), n), dtype=np.int32)
	for i, l in enumerate(lists):
		out[i, :len(l)] = l
	return out


def air_extras(recs, rec, geometry, n_frames):
	"""Per-frame air fields and the mesh rings they belong to (newer air-chain runs only; else {}).
	  flows (F, T) kg/s through each throat; throat_area (F, T) m2; outlet_flow (F, O) kg/s (head, right arm, left arm)
	  force_turn, force_coriolis (F, B, 3) N on each band (OBJ axes, y up); dyn_pressure (F, B) Pa; band_volume (F, B) m3
	  throat_rings (T, n) / outlet_rings (O, n) vertex indices (-1 padded); torso_grid (rows, cols); band_rows"""
	if rec is None or not recs or 'momentum' not in recs[0] or 'torso_grid' not in geometry:
		return {}
	sel = [recs[i] for i in rec]
	ex = {
		'flows': np.asarray([r['ring_mass_flows_kg_s'] for r in sel], dtype=np.float32),
		'throat_area': np.asarray([r['throat_areas_m2'] for r in sel], dtype=np.float32),
		'outlet_flow': np.asarray([r['outlet_flows_kg_s'] for r in sel], dtype=np.float32),
		'force_turn': np.asarray([r['momentum']['momentum_band_forces_n'] for r in sel], dtype=np.float32),
		'force_coriolis': np.asarray([r['momentum']['coriolis_band_forces_n'] for r in sel], dtype=np.float32),
		'dyn_pressure': np.asarray([r['wall_flow']['dynamic_pressure_pa'] for r in sel], dtype=np.float32),
		'band_volume': np.asarray([r['band_volumes_m3'] for r in sel], dtype=np.float32),
	}
	grid = geometry['torso_grid']
	arms = geometry.get('arms', {}).get('arms', [])
	rings = [list(r) for r in grid] + [list(r) for a in arms for r in a['rings']]
	by_first = {r[0]: r for r in rings}
	by_min = {min(r): r for r in rings}
	tr = []
	for v in recs[0]['throat_rows']:
		tr.append(by_first.get(v) or by_min.get(v) or [])
	missing = sum(1 for r in tr if not r)
	outlets = [list(geometry.get('outlet_vertex_indices', []))] + [list(a['rings'][-1]) for a in arms]
	ex.update(throat_rings=_pad(tr), outlet_rings=_pad(outlets), torso_grid=np.asarray(grid, dtype=np.int32),
		band_rows=np.asarray(recs[0]['band_rows'], dtype=np.int32))
	print(f'  air extras: {ex["flows"].shape[1]} throats ({missing} without a ring), {len(outlets)} outlets, '
		f'{ex["force_turn"].shape[1]} bands; max turning force {np.abs(ex["force_turn"]).max():.2f} N')
	return ex


def main():
	parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
	parser.add_argument('run_dir', type=Path)
	parser.add_argument('output', type=Path)
	args = parser.parse_args()

	meta = json.loads((args.run_dir/'metadata.json').read_text())
	geometry = meta.get('geometry') if isinstance(meta.get('geometry'), dict) else {}
	cfg_geom = meta.get('config', {}).get('geometry', {}) if isinstance(meta.get('config'), dict) else {}
	frame_dt = float(meta.get('frame_dt_s', 1/30))
	recs = load_records(args.run_dir)
	step_times, step_pressure = read_air_records(recs)

	frames = sorted((int(p.stem[5:]), p) for p in args.run_dir.glob('shell*.obj'))
	if not frames:
		raise SystemExit('No shell*.obj frames')
	frame_times = meta.get('frame_times_s')
	def t_of(index):
		return float(frame_times[index]) if isinstance(frame_times, list) and index < len(frame_times) else index*frame_dt
	if step_times is not None:  # keep frames covered by air records (an interrupted run may have one extra mesh)
		frames = [f for f in frames if t_of(f[0]) <= step_times[-1] + 0.5*frame_dt] or frames[:1]

	# Fabric vertex count: newer runs store it; older grid tubes are columns x rows; otherwise every vertex used
	# by a triangle in the first frame that is not part of the floor/obstacle quad at the end.
	columns = geometry.get('columns') or meta.get('columns') or cfg_geom.get('columns')
	rows = geometry.get('rows') or meta.get('rows') or cfg_geom.get('rows')
	n_vertices = geometry.get('vertices') or meta.get('vertices') or (columns*rows if columns and rows else None)
	if n_vertices is None:
		obstacles = len(meta.get('fixed_obstacle_vertex_indices', [])) or 4
		n_all = sum(1 for line in open(frames[0][1]) if line.startswith('v '))
		n_vertices = n_all - obstacles
	n_vertices = int(n_vertices)
	_, all_faces = read_obj(frames[0][1], n_vertices, 10**9)
	faces = all_faces[(all_faces < n_vertices).all(axis=1)]

	if 'face_bands' in geometry:
		face_band = np.asarray(geometry['face_bands'], dtype=np.int16)
		faces = faces[:len(face_band)]
	elif recs and 'band_rows' in recs[0] and columns:
		cuts = np.asarray(recs[0]['band_rows'])
		face_band = np.searchsorted(cuts[1:-1], faces.min(axis=1)//columns, side='right').astype(np.int16)
	else:
		face_band = np.zeros(len(faces), dtype=np.int16)

	positions = np.empty((len(frames), n_vertices, 3), dtype=np.float32)
	times = np.empty(len(frames), dtype=np.float32)
	for k, (index, path) in enumerate(frames):
		positions[k], _ = read_obj(path, n_vertices)
		times[k] = t_of(index)
	if step_times is not None:
		# Air record at (or just after) each frame time, as render_air_chain.py does.
		rec = np.minimum(np.searchsorted(step_times, times), len(step_times) - 1)
		pressure = step_pressure[rec]
	else:
		pressure = np.zeros((len(frames), int(face_band.max()) + 1), dtype=np.float32)
		print('  (no band pressures in this run: pressure colors will be flat; use --style studio)')

	args.output.parent.mkdir(parents=True, exist_ok=True)
	extra = air_extras(recs, rec if step_times is not None else None, geometry, len(frames))
	inlet = geometry.get('inlet_elevation_m', meta.get('inlet_elevation_m'))
	if inlet is None:  # packet-solver runs: base height of the first frame
		inlet = float(np.min(positions[0][:, 1]))
	np.savez_compressed(args.output, positions=positions, faces=faces, face_band=face_band, pressure=pressure,
		times=times, frame_dt=frame_dt, inlet_elevation=float(inlet),
		height=float(geometry.get('height_m', meta.get('height_m', 1.0))), run=args.run_dir.name, **extra)
	print(f'{args.run_dir.name}: {len(frames)} frames ({times[-1]:.2f} s), {n_vertices} vertices, {len(faces)} triangles, '
		f'{pressure.shape[1]} bands, pressure {pressure.min():.0f} to {pressure.max():.0f} Pa (p1 {np.percentile(pressure, 1):.0f}, '
		f'p99 {np.percentile(pressure, 99):.0f}) -> {args.output}')


if __name__ == '__main__':
	main()
