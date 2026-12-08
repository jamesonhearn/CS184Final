"""Standalone two-way C-IPC + air-chain run, mirroring tube.py's legacy
(strain-limited, non-reference) setup so it needs no profile/material modules.

  python3 tools/cipc-validation/run_air_chain.py --upstream out/cipc/upstream --output OUT \
      [--frames 90] [--implicit]   (--implicit needs patch_cipc_gas.py + rebuilt JGSL)
"""
import argparse
import json
import math
import os
from pathlib import Path
import sys
import time


def bend_vertices(vertices, height, elevation, degrees):
	if degrees == 0:
		return list(vertices)
	curvature = math.radians(degrees) / height
	result = []
	for x, y, z in vertices:
		angle = curvature * (y - elevation)
		result.append(((1 - math.cos(angle)) / curvature + x * math.cos(angle),
			elevation + math.sin(angle) / curvature - x * math.sin(angle), z))
	return result


def make_tube(path, columns, rows, height):
	radius = 1.0 / (2 * columns * math.sin(math.pi / columns))  # 1 m circumference
	vertices, faces = [], []
	for row in range(rows):
		for col in range(columns):
			angle = 2 * math.pi * col / columns
			vertices.append((radius * math.cos(angle), height * row / (rows - 1), radius * math.sin(angle)))
	for row in range(rows - 1):
		for col in range(columns):
			a = row * columns + col; b = row * columns + (col + 1) % columns
			c = a + columns; d = b + columns
			faces.extend(((a, c, b), (b, c, d)))
	with path.open("w") as out:
		for x, y, z in vertices:
			out.write(f"v {x:.17g} {y:.17g} {z:.17g}\n")
		for a, b, c in faces:
			out.write(f"f {a+1} {b+1} {c+1}\n")
	return vertices, faces


def check_gas_bindings(adapter):
	"""Compare the compiled gas energy/gradient with the Python formulas at x0."""
	import numpy as np
	import JGSL
	x = adapter.positions()
	g = adapter.layout.measure(x)
	adapter.register_gas_bands(x, g)
	P, chain = adapter.params, adapter.chain
	energy, grad = 0.0, np.zeros(len(list(JGSL.Gas_Gradient_At(adapter.sim.X))))
	for k in range(adapter.layout.count):
		verts, vectors = adapter.layout.band_load_vectors(x, k)
		V0, mRT = g['volumes'][k], chain.m[k]*P.R*P.T
		energy += P.p_atm*V0-mRT*np.log(V0)
		for v, n in zip(verts, vectors):
			grad[3*v:3*v+3] += (P.p_atm-mRT/V0)*n
	cpp_energy = JGSL.Gas_Energy_At(adapter.sim.X)
	cpp_grad = np.array(list(JGSL.Gas_Gradient_At(adapter.sim.X)))
	JGSL.Clear_Gas_Bands()
	assert JGSL.Gas_Band_Count() == 0
	assert abs(cpp_energy-energy) <= 1e-9*abs(energy), (cpp_energy, energy)
	assert np.allclose(cpp_grad, grad, rtol=1e-10, atol=1e-12), np.abs(cpp_grad-grad).max()
	print('GAS BINDING CHECK ok: energy %.6g, |grad| %.6g' % (cpp_energy, np.linalg.norm(cpp_grad)), flush=True)


def main():
	parser = argparse.ArgumentParser()
	parser.add_argument("--upstream", type=Path, required=True)
	parser.add_argument("--output", type=Path, required=True)
	parser.add_argument("--config", type=Path)
	parser.add_argument("--frames", type=int, default=60)
	parser.add_argument("--columns", type=int, default=12)
	parser.add_argument("--rows", type=int, default=25)
	parser.add_argument("--height", type=float, default=2.0)
	parser.add_argument("--dt", type=float, default=0.01)
	parser.add_argument("--bend-degrees", type=float, default=1.0)
	parser.add_argument("--no-air", action="store_true")
	parser.add_argument("--implicit", action="store_true", help="implicit gas bands (patched C-IPC)")
	args = parser.parse_args()
	upstream = args.upstream.resolve()
	config = json.loads(args.config.read_text()) if args.config else {"bands": 8}
	if args.implicit:
		config["implicit_pressure"] = True
	output = args.output.resolve()
	output.mkdir(parents=True, exist_ok=True)
	mesh = output / "tube.obj"
	vertices, faces = make_tube(mesh, args.columns, args.rows, args.height)
	sys.path[:0] = [str(upstream / "build"), str(upstream / "Python"), str(Path(__file__).resolve().parent)]
	from Drivers.FEMDiscreteShellBase import FEMDiscreteShellBase
	from JGSL import Vector2d, Vector3d, Vector4i
	os.chdir(output)
	(output / "output").mkdir(exist_ok=True)
	sys.argv = ["cipc_tube"]

	class AcceptedStepSimulation(FEMDiscreteShellBase):
		adapter = None
		def advance_one_time_step(self, dt):
			nominal_dt = self.dt
			self.dt = dt
			try:
				tic = time.time()
				if self.adapter:
					self.adapter.advance(dt, lambda h: super(AcceptedStepSimulation, self).advance_one_time_step(h))
					r = self.adapter.records[-1]
					r['wall_s'] = time.time()-tic
					print('STEP t=%.4f wall=%.2fs p=%s' % (self.t, r['wall_s'], [round(v) for v in r['gauge_pressures_pa']]), flush=True)
					if len(self.adapter.records) % 10 == 0:
						Path(self.output_folder, 'coupling.json').write_text(json.dumps(self.adapter.records))
				else:
					super().advance_one_time_step(dt)
			finally:
				self.dt = nominal_dt

	sim = AcceptedStepSimulation("double", 3)
	sim.output_folder = str(output) + os.sep
	sim.dt = args.dt
	sim.frame_dt = 1 / 30
	sim.frame_num = args.frames
	sim.withCollision = True
	sim.mu = 0.3
	sim.PNTol = 1e-4
	sim.add_shell_3D(str(mesh), Vector3d(0, 0, 0), Vector3d(0, 0, 0), Vector3d(0, 1, 0), 0)
	sim.set_DBC_with_range(Vector3d(-0.1, -0.1, -0.1), Vector3d(1.1, 1.1, 1.1),
		Vector3d(0, 0, 0), Vector3d(0, 0, 0), Vector3d(0, 1, 0), 0, Vector4i(0, 0, args.columns, -1))
	floor = output / "floor.obj"
	floor.write_text("v -3 -0.001 -3\nv 3 -0.001 -3\nv 3 -0.001 3\nv -3 -0.001 3\nf 1 3 2\nf 1 4 3\n")
	floor_range = sim.add_shell_3D(str(floor), Vector3d(0, 0, 0), Vector3d(0, 0, 0), Vector3d(0, 1, 0), 0)
	sim.set_DBC_with_range(Vector3d(-0.1, -0.1, -0.1), Vector3d(1.1, 1.1, 1.1),
		Vector3d(0, 0, 0), Vector3d(0, 0, 0), Vector3d(0, 1, 0), 0, floor_range)
	# Same legacy strain-limited fabric as tube.py (uncalibrated prototype values).
	thickness, youngs, poisson, membrane_multiplier = 0.0002, 3e6, 0.3, 0.01
	sim.initialize(0.083 / thickness, youngs * membrane_multiplier, poisson, thickness, 0)
	sim.bendingStiffMult = 0.1 / membrane_multiplier
	for i in range(len(sim.edgeInfo)):
		hinge = sim.edgeInfo[i]
		sim.edgeInfo[i] = Vector3d(0, hinge[1], hinge[2])
	sim.kappa_s = Vector2d(1e3, 0)
	sim.s = Vector2d(1.06, 0)
	sim.initialize_OIPC(0.001, thickness)
	lines = mesh.read_text().splitlines()
	for i, (px, py, pz) in enumerate(bend_vertices(vertices, args.height, 0, args.bend_degrees)):
		lines[i] = f"v {px:.17g} {py:.17g} {pz:.17g}"
	initial = output / "initial.obj"
	floor_lines = floor.read_text().splitlines()[:4]
	n = len(vertices)
	initial.write_text("\n".join(lines[:n] + floor_lines + lines[n:] +
		[f"f {n+1} {n+3} {n+2}", f"f {n+1} {n+4} {n+3}"]) + "\n")
	sim.load_frame(str(initial))
	if not args.no_air:
		from air_chain_adapter import AirChainAdapter
		sim.adapter = AirChainAdapter(sim, mesh, args.columns, args.rows, config=config)
		if args.implicit:
			check_gas_bindings(sim.adapter)
	meta = {"columns": args.columns, "rows": args.rows, "height_m": args.height, "dt_s": args.dt,
		"frames": args.frames, "frame_dt_s": sim.frame_dt, "air_chain_config": None if args.no_air else config,
		"fabric": "tube.py legacy strain-limited prototype (uncalibrated)"}
	(output / "metadata.json").write_text(json.dumps(meta, indent=2))
	start = time.time()
	try:
		sim.run()
	finally:
		meta.update({"accepted_time_s": sim.t, "wall_seconds": time.time() - start})
		(output / "metadata.json").write_text(json.dumps(meta, indent=2))
		if sim.adapter:
			(output / "coupling.json").write_text(json.dumps(sim.adapter.records))


if __name__ == "__main__":
	main()
