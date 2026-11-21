"""Base-mounted, open-ended shell experiment using upstream C-IPC, no air model."""
import argparse
import json
import math
import os
from pathlib import Path
import sys
from geometry import generate, write_obj


def make_tube(path, columns, rows):
	radius = 1.0 / (2 * columns * math.sin(math.pi / columns))
	vertices = []
	faces = []
	for row in range(rows):
		y = 2.0 * row / (rows - 1)
		for col in range(columns):
			angle = 2 * math.pi * col / columns
			vertices.append((radius * math.cos(angle), y, radius * math.sin(angle)))
	for row in range(rows - 1):
		for col in range(columns):
			a = row * columns + col
			b = row * columns + (col + 1) % columns
			c = a + columns
			d = b + columns
			faces.extend(((a, c, b), (b, c, d)))
	with path.open("w") as out:
		for x, y, z in vertices:
			out.write(f"v {x:.17g} {y:.17g} {z:.17g}\n")
		for a, b, c in faces:
			out.write(f"f {a+1} {b+1} {c+1}\n")
	return vertices


def main():
	parser = argparse.ArgumentParser()
	parser.add_argument("--upstream", type=Path, required=True)
	parser.add_argument("--profile", type=Path)
	parser.add_argument("--geometry-only", action="store_true")
	parser.add_argument("--output", type=Path, required=True)
	parser.add_argument("--frames", type=int, default=60)
	parser.add_argument("--columns", type=int, default=20)
	parser.add_argument("--rows", type=int, default=60)
	parser.add_argument("--mode", choices=("baseline", "strain-limited"), default="strain-limited")
	parser.add_argument("--extension-limit", type=float, default=1.06)
	pressure_options = parser.add_mutually_exclusive_group()
	pressure_options.add_argument("--prescribed-pressure-pa", type=float)
	pressure_options.add_argument("--air-config", type=Path)
	parser.add_argument("--air-module-dir", type=Path)
	args = parser.parse_args()
	if args.frames < 1 or args.columns < 4 or args.rows < 3:
		parser.error("positive frames, at least four columns and three rows required")
	if not math.isfinite(args.extension_limit) or args.extension_limit <= 1:
		parser.error("extension limit must be finite and greater than 1")
	upstream = args.upstream.resolve()
	air_config = json.loads(args.air_config.read_text()) if args.air_config else None
	module_dir = args.air_module_dir.resolve() if args.air_module_dir else upstream.parent / "air-build"
	output = args.output.resolve()
	output.mkdir(parents=True, exist_ok=True)
	if any(output.glob("shell*.obj")):
		parser.error("use a fresh output directory to avoid mixing recorded experiments")
	mesh = output / "tube.obj"
	profile = json.loads(args.profile.read_text()) if args.profile else None
	if profile:
		vertices, faces, geometry_report = generate(profile, args.columns, args.rows)
		write_obj(mesh, vertices, faces)
	else:
		vertices = make_tube(mesh, args.columns, args.rows)
		geometry_report = {"height_m": 2.0, "nominal_circumference_m": 1.0}
	if args.geometry_only:
		if not profile:
			parser.error("geometry-only requires a profile")
		write_obj(output / "shell0.obj", vertices, faces)
		(output / "metadata.json").write_text(json.dumps(geometry_report, indent=2))
		print(json.dumps(geometry_report, indent=2))
		return
	sys.path[:0] = [str(upstream / "build"), str(upstream / "Python")]
	from Drivers.FEMDiscreteShellBase import FEMDiscreteShellBase
	from JGSL import Vector2d, Vector3d, Vector4i, MeshIO
	os.chdir(output)
	(output / "output").mkdir(exist_ok=True)
	sys.argv = ["cipc_tube"]
	class CoupledSimulation(FEMDiscreteShellBase):
		adapter = None
		def advance_one_time_step(self, dt):
			nominal = self.dt
			self.dt = dt
			try:
				if self.adapter:
					self.adapter.advance(dt, lambda h: super(CoupledSimulation, self).advance_one_time_step(h))
				else:
					super().advance_one_time_step(dt)
			finally:
				self.dt = nominal
	sim = CoupledSimulation("double", 3)
	sim.output_folder = str(output) + os.sep
	sim.dt = 0.01
	sim.frame_dt = 1 / 30
	sim.frame_num = args.frames
	sim.withCollision = True
	sim.mu = 0.3
	sim.PNTol = 1e-4
	mesh_range = sim.add_shell_3D(str(mesh), Vector3d(0, 0, 0), Vector3d(0, 0, 0), Vector3d(0, 1, 0), 0)
	# DBC selection is relative to the mesh bounding box; select only the base ring.
	sim.set_DBC_with_range(Vector3d(-0.1, -0.1, -0.1), Vector3d(1.1, 1.1, 1.1),
				Vector3d(0, 0, 0), Vector3d(0, 0, 0), Vector3d(0, 1, 0), 0,
				Vector4i(0, 0, args.columns, -1))
	floor_mesh = output / "floor.obj"
	floor_mesh.write_text("v -3 -0.001 -3\nv 3 -0.001 -3\nv 3 -0.001 3\nv -3 -0.001 3\nf 1 3 2\nf 1 4 3\n")
	floor_range = sim.add_shell_3D(str(floor_mesh), Vector3d(0, 0, 0),
								Vector3d(0, 0, 0), Vector3d(0, 1, 0), 0)
	sim.set_DBC_with_range(Vector3d(-0.1, -0.1, -0.1), Vector3d(1.1, 1.1, 1.1),
						   Vector3d(0, 0, 0), Vector3d(0, 0, 0), Vector3d(0, 1, 0), 0, floor_range)
	thickness = 0.0002
	density = 0.083 / thickness
	youngs = 3e6
	poisson = 0.3
	membrane_multiplier = 0.01 if args.mode == "strain-limited" else 1.0
	sim.initialize(density, youngs * membrane_multiplier, poisson, thickness, 0)
	sim.bendingStiffMult = 0.1 / membrane_multiplier
	# edgeInfo[0] is the upstream hinge rest angle; a sewn sheet has zero rest curvature.
	for i in range(len(sim.edgeInfo)):
		hinge = sim.edgeInfo[i]
		sim.edgeInfo[i] = Vector3d(0, hinge[1], hinge[2])
	sim.kappa_s = Vector2d(1e3, 0) if args.mode == "strain-limited" else Vector2d(0, 0)
	sim.s = Vector2d(args.extension_limit, 0)
	sim.initialize_OIPC(0.001, thickness)
	# Smooth centerline bend avoids a discontinuous rotation next to the fixed cuff.
	curvature = math.radians(1.0) / geometry_report["height_m"]
	lines = mesh.read_text().splitlines()
	for i, (x, y, z) in enumerate(vertices):
		angle = curvature * y
		px = (1 - math.cos(angle)) / curvature + x * math.cos(angle)
		py = math.sin(angle) / curvature - x * math.sin(angle)
		lines[i] = f"v {px:.17g} {py:.17g} {z:.17g}"
	lines.extend(floor_mesh.read_text().splitlines()[:4])
	# Reorder vertices ahead of faces and retain both components' topology.
	initial = output / "initial.obj"
	initial.write_text("\n".join(lines[:len(vertices)] + lines[-4:] +
		lines[len(vertices):-4] + [f"f {len(vertices)+1} {len(vertices)+3} {len(vertices)+2}",
		f"f {len(vertices)+1} {len(vertices)+4} {len(vertices)+3}"]) + "\n")
	sim.load_frame(str(initial))
	if args.prescribed_pressure_pa is not None or air_config is not None:
		from pressure_adapter import PressureAdapter
		sys.path.insert(0, str(module_dir))
		from cipc_air import AirParams, FanPoint
		params = AirParams()
		if air_config is not None:
			for key, value in air_config.items():
				if key == "fan_curve":
					points = []
					for pressure, flow in value:
						point = FanPoint(); point.p_gauge = pressure; point.Q_ambient = flow; points.append(point)
					params.fan_curve = points
				elif key in ("p_atm", "T", "R", "Cd", "p_fan_max", "Q_fan_max", "substeps"):
					setattr(params, key, value)
				else:
					raise ValueError(f"Unknown air setting: {key}")
		sim.adapter = PressureAdapter(sim, mesh, args.columns, args.rows, module_dir=module_dir,
			prescribed_pressure=args.prescribed_pressure_pa, air_params=params)
	metadata = {
		"backend": "C-IPC", "upstream_commit": "9c6cbe3a5bef09a967ca8d420056adfafdf1fc9a",
		"uncalibrated": True, "height_m": geometry_report["height_m"],
		"circumference_m": geometry_report["nominal_circumference_m"],
		"geometry": geometry_report,
		"surface_density_kg_m2": 0.083, "density_kg_m3": density,
		"youngs_pa": youngs, "poisson": poisson, "thickness_m": thickness,
		"mode": args.mode, "membrane_multiplier": membrane_multiplier,
		"membrane_youngs_pa": youngs * membrane_multiplier,
		"extension_limit": args.extension_limit if args.mode == "strain-limited" else None,
		"extension_barrier_coefficient": 1e3 if args.mode == "strain-limited" else 0,
		"bending_multiplier": sim.bendingStiffMult, "dt_s": sim.dt,
		"frame_dt_s": sim.frame_dt, "frames": args.frames,
		"vertices": len(vertices), "base_attachment": True, "floor": True,
		"floor_height_m": -0.001, "bending_reference": "flat",
		"initial_tip_tangent_lean_degrees": 1.0,
		"initial_perturbation": "smooth centerline bend",
		"pressure": sim.adapter is not None,
		"pressure_formulation": "staggered lagged fabric traction" if sim.adapter else None,
		"air_config": air_config, "prescribed_pressure_pa": args.prescribed_pressure_pa,
		"warning": "Prototype parameters, not measured fabric."
	}
	(output / "metadata.json").write_text(json.dumps(metadata, indent=2))
	sim.run()
	if sim.adapter:
		(output / "coupling.json").write_text(json.dumps(sim.adapter.records, indent=2))
	metadata["accepted_time_s"] = sim.t
	(output / "metadata.json").write_text(json.dumps(metadata, indent=2))


if __name__ == "__main__":
	main()
