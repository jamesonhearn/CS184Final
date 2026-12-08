"""Check the compiled normal-air term against exact answers (needs the patched JGSL).

A free-falling horizontal sheet, no contact. Backward Euler is exact here:
  none : v_y = -g t
  mass : added mass m_a = m on every vertex (vertical normal) -> v_y = -g t / 2
  drag : damping b = 20 m per vertex          -> v_{k+1} = (v_k - g h) / (1 + 20 h)

    python3 tools/cipc-validation/check_normal_air.py --upstream out/cipc/upstream
"""
import argparse
import json
import os
import subprocess
import sys
import tempfile
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
G, H, STEPS, BETA = 9.80665, 1/240, 24, 20.0


def expected(mode):
	if mode == 'none':
		return -G*STEPS*H
	if mode == 'mass':
		return -G*STEPS*H/2
	v = 0.0
	for _ in range(STEPS):
		v = (v-G*H)/(1+H*BETA)
	return v


def run_case(upstream, mode, out):
	sys.path[:0] = [str(HERE), str(upstream/'build'), str(upstream/'Python')]
	n = 6
	verts = [(i/(n-1)*0.5, 1.0, j/(n-1)*0.5) for j in range(n) for i in range(n)]
	faces = []
	for j in range(n-1):
		for i in range(n-1):
			a = j*n+i
			faces += [(a, a+n, a+1), (a+1, a+n, a+n+1)]
	(out/'sheet.obj').write_text(''.join(f'v {x} {y} {z}\n' for x, y, z in verts)
		+ ''.join(f'f {a+1} {b+1} {c+1}\n' for a, b, c in faces))
	os.chdir(out)
	sys.argv = ['check_normal_air']
	from Drivers.FEMDiscreteShellBase import FEMDiscreteShellBase
	from JGSL import Vector3d, surface_positions, StdVectorXi, StdVectorXd
	import JGSL
	from normal_air import vertex_normals_areas
	sim = FEMDiscreteShellBase('double', 3)
	sim.output_folder = str(out)+os.sep
	sim.dt = H
	sim.PNTol = 1e-7
	sim.add_shell_3D('sheet.obj', Vector3d(0, 0, 0), Vector3d(0, 0, 0), Vector3d(0, 1, 0), 0)
	sim.gravity = Vector3d(0, -G, 0)
	sigma, thick = 0.041, 6e-5
	sim.initialize(sigma/thick, 1e5, 0.3, thick, 0)
	sim.initialize_OIPC(1e-3, thick)
	sim.withCollision = False
	sim.load_frame(str(out/'sheet.obj'))
	def X():
		return np.array([[p[0], p[1], p[2]] for p in surface_positions(sim.X)])
	_, area = vertex_normals_areas(X(), faces, len(verts))
	m = sigma*area
	v = np.zeros((len(verts), 3))
	normal = np.tile([0.0, 1.0, 0.0], (len(verts), 1)).ravel().tolist()
	for _ in range(STEPS):
		x = X()
		if mode != 'none':
			k, t = (m, x[:, 1]+H*v[:, 1]) if mode == 'mass' else (H*BETA*m, x[:, 1])
			JGSL.Set_Normal_Air(StdVectorXi(list(range(len(verts)))), StdVectorXd(normal),
				StdVectorXd(k.tolist()), StdVectorXd(t.tolist()))
		sim.advance_one_time_step(H)
		JGSL.Clear_Normal_Air()
		v = (X()-x)/H
	return float(v[:, 1].mean())


def main():
	parser = argparse.ArgumentParser()
	parser.add_argument('--upstream', type=Path, required=True)
	parser.add_argument('--case', choices=('none', 'mass', 'drag'))
	args = parser.parse_args()
	upstream = args.upstream.resolve()
	if args.case:
		with tempfile.TemporaryDirectory() as tmp:
			print('RESULT ' + json.dumps({'case': args.case, 'vy': run_case(upstream, args.case, Path(tmp))}), flush=True)
		return
	failed = False
	env = dict(os.environ, OMP_PROC_BIND=os.environ.get('OMP_PROC_BIND', 'false'))
	for mode in ('none', 'mass', 'drag'):
		done = subprocess.run([sys.executable, __file__, '--upstream', str(upstream), '--case', mode],
			capture_output=True, text=True, env=env)
		line = next((l for l in done.stdout.splitlines() if l.startswith('RESULT ')), None)
		if line is None:
			print(done.stdout[-2000:], done.stderr[-2000:])
			raise SystemExit(f'{mode}: no result (is JGSL rebuilt after patch_cipc_gas.py?)')
		vy = json.loads(line[7:])['vy']
		error = abs(vy-expected(mode))/abs(expected(mode))
		ok = error < 1e-6
		failed |= not ok
		print(f'{mode:5s} v_y = {vy:.9f}  expected {expected(mode):.9f}  rel. error {error:.1e}  {"ok" if ok else "FAIL"}')
	raise SystemExit(1 if failed else 0)


if __name__ == '__main__':
	main()
