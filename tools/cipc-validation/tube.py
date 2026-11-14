"""Base-mounted, open-ended shell experiment using upstream C-IPC, no air model."""
import argparse
import json
import math
import os
from pathlib import Path
import sys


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
	parser.add_argument("--output", type=Path, required=True)
	parser.add_argument("--frames", type=int, default=60)
	parser.add_argument("--columns", type=int, default=12)
	parser.add_argument("--rows", type=int, default=20)
	args = parser.parse_args()
	if args.frames < 1 or args.columns < 4 or args.rows < 3:
		parser.error("positive frames, at least four columns and three rows required")
	upstream = args.upstream.resolve()
	output = args.output.resolve()
	output.mkdir(parents=True, exist_ok=True)
	mesh = output / "tube.obj"
	vertices = make_tube(mesh, args.columns, args.rows)
	sys.path[:0] = [str(upstream / "build"), str(upstream / "Python")]
	from Drivers.FEMDiscreteShellBase import FEMDiscreteShellBase
	from JGSL import Vector2d, Vector3d, MeshIO
	os.chdir(output)
	(output / "output").mkdir(exist_ok=True)
	sys.argv = ["cipc_tube"]
	sim = FEMDiscreteShellBase("double", 3)
	sim.output_folder = str(output) + os.sep
	sim.dt = 0.01
	sim.frame_dt = 1 / 30
	sim.frame_num = args.frames
	sim.withCollision = True
	sim.mu = 0.3
	sim.PNTol = 1e-4
	mesh_range = sim.add_shell_3D(str(mesh), Vector3d(0, 0, 0), Vector3d(0, 0, 0), Vector3d(0, 1, 0), 0)
	# Rotate the reference specimen before selecting its fixed base.
	MeshIO.Transform_Points(Vector3d(0, 0, 0), Vector3d(0, 0, 0),
							Vector3d(0, 0, 1), 1.0, Vector3d(1, 1, 1), mesh_range, sim.X)
	# DBC selection is relative to the mesh bounding box; select only the base ring.
	sim.set_DBC(Vector3d(-0.1, -0.01, -0.1), Vector3d(1.1, 0.01, 1.1),
				Vector3d(0, 0, 0), Vector3d(0, 0, 0), Vector3d(0, 1, 0), 0)
	thickness = 0.0002
	density = 0.083 / thickness
	youngs = 3e6
	poisson = 0.3
	sim.initialize(density, youngs, poisson, thickness, 0)
	sim.bendingStiffMult = 0.1
	sim.kappa_s = Vector2d(0, 0)
	sim.initialize_OIPC(0.001, thickness)
	metadata = {
		"backend": "C-IPC", "upstream_commit": "9c6cbe3a5bef09a967ca8d420056adfafdf1fc9a",
		"uncalibrated": True, "height_m": 2, "circumference_m": 1,
		"surface_density_kg_m2": 0.083, "density_kg_m3": density,
		"youngs_pa": youngs, "poisson": poisson, "thickness_m": thickness,
		"bending_multiplier": sim.bendingStiffMult, "dt_s": sim.dt,
		"frame_dt_s": sim.frame_dt, "frames": args.frames,
		"vertices": len(vertices), "base_attachment": True, "floor": False,
		"pressure": False, "warning": "Prototype parameters, not measured fabric."
	}
	(output / "metadata.json").write_text(json.dumps(metadata, indent=2))
	sim.run()


if __name__ == "__main__":
	main()
