"""Static bending stiffness of the simulated Cros film tube (gap check, 2026-12-03).

Question: the buckling study (claude/final-runs-2026-12-03.md, F-69) found the model's 2.9 cm film tube 4-8.5x
stiffer in bending than beam theory with the paper's EI (42e-4 N m^2, Cros et al. 2012 Table 1). This script measures
the tube's bending stiffness directly, with no air and no gravity, so the shell alone is tested:

  base ring clamped (as in tube.py), lateral load F on the top ring, one static solve per load;
  EI_eff = F L^3 / (3 delta_tip)   (cantilever with an end load)

and compares EI_eff with the paper's EI and with the thin-tube value pi r^3 (E t). If EI_eff matches the paper, the
shell is fine and the extra stiffness in the flow runs comes from the air loads; if it is 4-8x high, the shell itself
is too stiff. Membrane model: C-IPC Neo-Hookean (the patched fabric terms stay off, as for the Cros film profiles).

Run from the repo root with the C-IPC interpreter (the Azure VM build):
    OMP_NUM_THREADS=2 out/cipc/venv/bin/python paper_data/stiffness_check.py [--columns 12 16 20]
Writes out/paper_data/stiffness/summary.json and prints a table.
"""
import argparse, json, math, os, sys, tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
TOOLS = ROOT / 'tools' / 'cipc-validation'
UPSTREAM = Path(os.environ.get('CIPC_UPSTREAM', ROOT / 'out' / 'cipc' / 'upstream'))
sys.path[:0] = [str(TOOLS), str(UPSTREAM / 'build'), str(UPSTREAM / 'Python')]

from geometry import generate, write_obj                       # noqa: E402
from material import constitutive_from_profile, from_profile, initialize  # noqa: E402

PAPER_EI = 42e-4   # N m^2, Cros et al. 2012 Table 1, d = 2.9 cm


def solve(profile, columns, force, folder):
	from Drivers.FEMDiscreteShellBase import FEMDiscreteShellBase
	from JGSL import Vector3d, Vector4i
	rows = math.ceil(profile['height_m'] * columns / (math.pi * profile['diameter_m'])) + 1   # tube.py default
	vertices, faces, _ = generate(profile, columns, rows)
	material = from_profile(profile)
	folder.mkdir(parents=True, exist_ok=True)
	mesh = folder / 'rest.obj'
	write_obj(mesh, vertices, faces)
	stdout, argv = sys.stdout, sys.argv
	sys.argv = ['stiffness-check']
	try:
		sim = FEMDiscreteShellBase('double', 3)
	finally:
		logger = sys.stdout
		sys.stdout, sys.argv = stdout, argv
		if logger is not stdout:
			logger.log.close()
	sim.output_folder = str(folder) + os.sep
	sim.dt = 1 / 240
	sim.PNTol = 1e-9
	sim.add_shell_3D(str(mesh), Vector3d(0, 0, 0), Vector3d(0, 0, 0), Vector3d(0, 1, 0), 0)
	sim.set_DBC_with_range(Vector3d(-0.1, -0.1, -0.1), Vector3d(1.1, 1.1, 1.1),   # base ring only, as tube.py
		Vector3d(0, 0, 0), Vector3d(0, 0, 0), Vector3d(0, 1, 0), 0, Vector4i(0, 0, columns, -1))
	initialize(sim, material, gravity=False, contact=False, strain_limit=constitutive_from_profile(profile))
	top = range((rows - 1) * columns, rows * columns)
	for i in top:
		sim.bodyForce[3 * i + 0] = force / columns
	sim.staticSolve = True
	sim.advance_one_time_step(sim.dt)
	sim.write(0)
	pts = [tuple(float(v) for v in line.split()[1:4]) for line in (folder / 'shell0.obj').read_text().splitlines()
		   if line.startswith('v ')]
	ring = lambda r: [pts[r * columns + c] for c in range(columns)]
	mean = lambda ps, k: sum(p[k] for p in ps) / len(ps)
	tip = mean(ring(rows - 1), 0)
	mid_row = (rows - 1) // 2
	mid = mean(ring(mid_row), 0)
	# ovality of the top ring (max/min radius about its centre), to flag cross-section collapse
	cx, cz = tip, mean(ring(rows - 1), 2)
	radii = [math.hypot(p[0] - cx, p[2] - cz) for p in ring(rows - 1)]
	residual = (folder / 'residual.txt').read_text().splitlines()[-1].split() if (folder / 'residual.txt').exists() else []
	return {'columns': columns, 'rows': rows, 'vertices': len(vertices), 'force_n': force, 'tip_deflection_m': tip,
			'mid_deflection_m': mid, 'mid_height_m': profile['height_m'] * mid_row / (rows - 1),
			'top_ring_ovality': max(radii) / max(min(radii), 1e-12), 'final_residual': residual[-1] if residual else None}


def main():
	ap = argparse.ArgumentParser()
	ap.add_argument('--columns', type=int, nargs='+', default=[12, 16, 20])
	ap.add_argument('--profile', default=str(TOOLS / 'profiles' / 'cros-095-029-v1.json'))
	ap.add_argument('--output', default=str(ROOT / 'out' / 'paper_data' / 'stiffness'))
	args = ap.parse_args()
	profile = json.loads(Path(args.profile).read_text())
	L, r = profile['height_m'], profile['diameter_m'] / 2
	et = profile['material']['membrane_stiffness_n_m']
	ei_tube = math.pi * r ** 3 * et
	out = Path(args.output)
	results = []
	for columns in args.columns:
		for target in (0.002, 0.005, 0.01):   # tip deflection / L expected with the paper's EI
			force = 3 * PAPER_EI * target * L / L ** 3
			res = solve(profile, columns, force, out / f'c{columns}-d{int(target * 1000):03d}')
			ei = force * L ** 3 / (3 * res['tip_deflection_m']) if res['tip_deflection_m'] > 0 else float('nan')
			# cantilever shape check: mid deflection / tip deflection, theory z^2 (3L - z) / (2 L^3)
			z = res['mid_height_m']
			res.update(ei_eff_n_m2=ei, ei_eff_over_paper=ei / PAPER_EI, ei_eff_over_thin_tube=ei / ei_tube,
					   mid_over_tip=res['mid_deflection_m'] / res['tip_deflection_m'],
					   mid_over_tip_theory=z * z * (3 * L - z) / (2 * L ** 3), target_tip_over_L=target)
			results.append(res)
			print(f"{columns:3d} col  F {force:.3e} N  tip {res['tip_deflection_m'] * 1000:8.3f} mm  "
				  f"EI_eff {ei:.3e} = {ei / PAPER_EI:5.2f}x paper, {ei / ei_tube:5.2f}x pi r^3 Et  "
				  f"mid/tip {res['mid_over_tip']:.3f} (beam {res['mid_over_tip_theory']:.3f})  "
				  f"ovality {res['top_ring_ovality']:.3f}", flush=True)
	out.mkdir(parents=True, exist_ok=True)
	json.dump({'paper_ei_n_m2': PAPER_EI, 'thin_tube_ei_n_m2': ei_tube, 'membrane_et_n_m': et, 'results': results},
			  open(out / 'summary.json', 'w'), indent=1)
	print('wrote', out / 'summary.json')


if __name__ == '__main__':
	main()
