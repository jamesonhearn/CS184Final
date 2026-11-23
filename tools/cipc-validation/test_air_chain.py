"""Air-chain checks: geometry, conservation, single-chamber agreement,
alternating-pressure response, pinched-ring choking, adapter load handling.
Runs without C-IPC:  python3 test_air_chain.py
"""
import math
import shutil
import subprocess
import sys
import tempfile
import types
import unittest
from pathlib import Path
import numpy as np
from air_chain import AirChain, ChainParams, TubeLayout, fan_mass_flow, outlet_mass_flow

HERE = Path(__file__).resolve().parent


def cylinder(columns=16, rows=25, radius=0.15, height=3.0, base=0.0):
	x = np.array([[radius*math.cos(2*math.pi*k/columns), base+height*r/(rows-1), radius*math.sin(2*math.pi*k/columns)]
		for r in range(rows) for k in range(columns)])
	faces = []
	for r in range(rows-1):
		for k in range(columns):
			a = r*columns+k; b = r*columns+(k+1) % columns; c = a+columns; d = b+columns
			faces += [(a, c, b), (b, c, d)]
	return x, faces


def run(chain, geometry, seconds, dt=1/240):
	record = None
	for _ in range(int(round(seconds/dt))):
		record = chain.step(geometry, dt)
	return record


def single_chamber_steady(params, outlet_area):
	"""Root of fan(p) = outlet(p) with outlet density at that pressure."""
	lo, hi = 0.0, params.p_fan_max
	for _ in range(200):
		p = 0.5*(lo+hi)
		rho = (p+params.p_atm)/(params.R*params.T)
		if fan_mass_flow(params, p) > outlet_mass_flow(params, p, rho, outlet_area):
			lo = p
		else:
			hi = p
	return 0.5*(lo+hi)


class Geometry(unittest.TestCase):
	def test_band_volumes_partition_the_tube(self):
		x, faces = cylinder()
		whole = TubeLayout(16, 25, faces, bands=1).measure(x)['volumes'].sum()
		split = TubeLayout(16, 25, faces, bands=6).measure(x)['volumes']
		polygon = 0.5*16*0.15**2*math.sin(2*math.pi/16)*3.0
		self.assertAlmostEqual(whole, polygon, places=10)
		self.assertAlmostEqual(split.sum(), whole, places=10)
		self.assertTrue((split > 0).all())

	def test_folded_ring_does_not_throw_and_shrinks(self):
		x, faces = cylinder()
		layout = TubeLayout(16, 25, faces, bands=4)
		row = layout.cuts[2]
		ring = layout.ring(row)
		x[ring, 2] *= 0.02  # flatten that ring into a slit
		g = layout.measure(x)
		self.assertLess(g['throat_areas'][1], 0.03*TubeLayout(16, 25, faces, bands=4).measure(cylinder()[0])['throat_areas'][1])


	def test_band_load_vectors_match_pressure_loads(self):
		x, faces = cylinder()
		x[:, 0] += 0.02*np.sin(3*x[:, 1])  # bent, non-uniform shape
		layout = TubeLayout(16, 25, faces, bands=5)
		p = np.linspace(100, 500, layout.count)
		total = np.zeros_like(x)
		for k in range(layout.count):
			verts, vectors = layout.band_load_vectors(x, k)
			total[verts] += p[k]*vectors
		np.testing.assert_allclose(total, layout.pressure_loads(x, p), rtol=1e-12, atol=1e-14)

	def test_load_vectors_are_volume_derivatives_at_interior_vertices(self):
		"""What makes the implicit gas energy consistent with the pressure load."""
		x, faces = cylinder()
		x[:, 0] += 0.02*np.sin(3*x[:, 1])
		layout = TubeLayout(16, 25, faces, bands=4)
		k = 1
		verts, vectors = layout.band_load_vectors(x, k)
		lo, hi = layout.cuts[k], layout.cuts[k+1]
		interior = [i for i, v in enumerate(verts) if lo < v//16 < hi]
		self.assertTrue(interior)
		eps = 1e-7
		for i in interior[::7]:
			for d in range(3):
				xp, xm = x.copy(), x.copy()
				xp[verts[i], d] += eps; xm[verts[i], d] -= eps
				fd = (layout.band_volume(xp, k)-layout.band_volume(xm, k))/(2*eps)
				self.assertAlmostEqual(fd, vectors[i, d], places=8)


class Dynamics(unittest.TestCase):
	def setUp(self):
		self.x, self.faces = cylinder()
		self.params = ChainParams.from_dict({'p_fan_max': 400.0, 'Q_fan_max': 0.3})

	def test_mass_is_conserved_to_roundoff(self):
		layout = TubeLayout(16, 25, self.faces, bands=8)
		chain = AirChain(self.params, layout.measure(self.x))
		record = run(chain, layout.measure(self.x), 1.0)
		self.assertLess(abs(record['mass_balance_error_kg']), 1e-12*record['air_mass_kg'])

	def test_open_tube_matches_single_chamber(self):
		layout = TubeLayout(16, 25, self.faces, bands=8)
		g = layout.measure(self.x)
		g['outlet_area'] *= 0.25  # restricted outlet so the tube pressurizes
		chain = AirChain(self.params, g)
		p = np.array(run(chain, g, 3.0)['gauge_pressures_pa'])
		target = single_chamber_steady(self.params, g['outlet_area'])
		self.assertLess(abs(p.mean()-target)/target, 0.02, (p, target))
		self.assertLess((p.max()-p.min())/target, 0.05, p)

	def test_single_band_reduces_to_air_chamber(self):
		"""N=1 uses the same fan/outlet laws and backward Euler as AirChamber."""
		compiler = shutil.which('g++')
		source = HERE.parents[1]/'air_model'
		if compiler is None or not (source/'src'/'air_chamber.cpp').exists():
			self.skipTest('g++ or air_model sources unavailable')
		layout = TubeLayout(16, 25, self.faces, bands=1)
		g = layout.measure(self.x)
		g['outlet_area'] *= 0.25
		V = float(g['volumes'][0])
		with tempfile.TemporaryDirectory() as tmp:
			harness = Path(tmp)/'h.cpp'
			harness.write_text(f'''#include "air_chamber.h"
#include <cstdio>
int main(){{AirParams P;P.p_fan_max={self.params.p_fan_max};P.Q_fan_max={self.params.Q_fan_max};
P.A_out={g["outlet_area"]!r};P.Cd={self.params.Cd_out};P.T={self.params.T};P.substeps=200;
AirChamber c(P,{V!r});AirOutput o;for(int i=0;i<240;++i)o=c.step({V!r},1.0/240);std::printf("%.12g\\n",o.p_gauge);}}''')
			exe = Path(tmp)/'h'
			subprocess.run([compiler, '-O2', '-std=c++17', '-I', str(source/'include'), str(harness),
				str(source/'src'/'air_chamber.cpp'), '-o', str(exe)], check=True)
			reference = float(subprocess.run([str(exe)], check=True, capture_output=True, text=True).stdout)
		chain = AirChain(self.params, g)
		p = run(chain, g, 1.0)['gauge_pressures_pa'][0]
		self.assertLess(abs(p-reference), 1e-3*abs(reference)+1e-6, (p, reference))

	def test_alternating_pressure_drives_flow_and_does_not_grow(self):
		"""The checkerboard mode the packet model could not see."""
		params = ChainParams.from_dict({'p_fan_max': 400.0, 'Q_fan_max': 0.0})
		layout = TubeLayout(16, 25, self.faces, bands=8)
		g = layout.measure(self.x)
		g['outlet_area'] = 0.0  # sealed: fan off, outlet closed
		chain = AirChain(params, g)
		signs = np.array([(-1)**k for k in range(len(chain.m))], dtype=float)
		chain.m *= 1+1e-3*signs  # ~ +/-100 Pa alternating
		V = g['volumes']
		chain.step(g, 1e-3)
		self.assertGreater(np.abs(chain.Q).max(), 1e-6)  # the mode drives ring flow
		start = chain.acoustic_energy(V)
		energy = []
		for _ in range(4000):
			chain.step(g, 1e-3)
			energy.append(chain.acoustic_energy(V)/start)
		first, last = max(energy[:1000]), max(energy[-1000:])
		# Staggered (symplectic) stepping shows a bounded measurement overshoot
		# that shrinks with the substep; real growth would make `last` exceed `first`.
		self.assertLess(first, 1.3, first)
		self.assertLess(last, first, (first, last))

	def test_pinched_ring_chokes_flow(self):
		layout = TubeLayout(16, 25, self.faces, bands=8)
		g = layout.measure(self.x)
		chain = AirChain(self.params, g)
		open_p = np.array(run(chain, g, 2.0)['gauge_pressures_pa'])
		pinched = dict(g, throat_areas=g['throat_areas'].copy())
		pinched['throat_areas'][3] *= 1e-3  # ring between bands 3 and 4
		p = np.array(run(chain, pinched, 3.0)['gauge_pressures_pa'])
		below, above = p[:4].mean(), p[4:].mean()
		self.assertGreater(below, 3*open_p[:4].mean())
		self.assertGreater(below, 0.8*self.params.p_fan_max)
		self.assertLess(above, 0.05*below)


class ImplicitIntegrator(unittest.TestCase):
	"""Backward-Euler air step: same steady physics, ringing damped."""
	def setUp(self):
		self.x, self.faces = cylinder()
		self.params = ChainParams.from_dict({'p_fan_max': 400.0, 'Q_fan_max': 0.3, 'integrator': 'implicit'})

	def test_matches_single_chamber_and_conserves_mass(self):
		layout = TubeLayout(16, 25, self.faces, bands=8)
		g = layout.measure(self.x)
		g['outlet_area'] *= 0.25
		chain = AirChain(self.params, g)
		record = run(chain, g, 3.0)
		p = np.array(record['gauge_pressures_pa'])
		target = single_chamber_steady(self.params, g['outlet_area'])
		self.assertLess(abs(p.mean()-target)/target, 0.02, (p, target))
		self.assertLess(abs(record['mass_balance_error_kg']), 1e-12*record['air_mass_kg'])

	def test_pinched_ring_chokes_flow(self):
		layout = TubeLayout(16, 25, self.faces, bands=8)
		g = layout.measure(self.x)
		chain = AirChain(self.params, g)
		run(chain, g, 2.0)
		pinched = dict(g, throat_areas=g['throat_areas'].copy())
		pinched['throat_areas'][3] *= 1e-3
		p = np.array(run(chain, pinched, 3.0)['gauge_pressures_pa'])
		self.assertGreater(p[:4].mean(), 0.8*self.params.p_fan_max)
		self.assertLess(p[4:].mean(), 0.05*p[:4].mean())

	def test_alternating_band_ringing_is_damped(self):
		"""The mode that grew in the coupled 10 ft run with the explicit integrator."""
		params = ChainParams.from_dict({'p_fan_max': 400.0, 'Q_fan_max': 0.0, 'integrator': 'implicit'})
		layout = TubeLayout(16, 25, self.faces, bands=8)
		g = layout.measure(self.x)
		g['outlet_area'] = 0.0
		chain = AirChain(params, g)
		chain.m *= 1+1e-3*np.array([(-1)**k for k in range(len(chain.m))], dtype=float)
		start = np.ptp(chain.gauge(chain.m, g['volumes']))
		for _ in range(10):
			chain.step(g, 1/240)
		self.assertLess(np.ptp(chain.gauge(chain.m, g['volumes'])), 0.01*start)


class Adapter(unittest.TestCase):
	def test_loads_applied_during_step_and_restored(self):
		x, faces = cylinder(columns=8, rows=9, height=1.0)
		fake = types.ModuleType('JGSL')
		fake.surface_positions = lambda X: [list(p) for p in X]
		sys.modules['JGSL'] = fake
		from air_chain_adapter import AirChainAdapter
		class Sim:
			pass
		sim = Sim()
		sim.X = x.tolist()+[[0, -1, 0]]*4  # four obstacle vertices after the fabric
		sim.bodyForce = [0.0, -0.1, 0.0]*len(sim.X)
		seen = {}
		with tempfile.TemporaryDirectory() as tmp:
			mesh = Path(tmp)/'tube.obj'
			mesh.write_text(''.join(f'f {a+1} {b+1} {c+1}\n' for a, b, c in faces))
			adapter = AirChainAdapter(sim, mesh, 8, 9, config={'bands': 4, 'p_fan_max': 300.0, 'Q_fan_max': 0.05})
			def mechanics(dt):
				seen['loads'] = list(sim.bodyForce)
				seen['x'] = np.array(sim.X, dtype=float)
			for _ in range(20):
				adapter.advance(1/240, mechanics)
		self.assertEqual(sim.bodyForce[3*72:], [0.0]*12)  # obstacles keep no gravity
		self.assertEqual(sim.bodyForce[:3], [0.0, -0.1, 0.0])  # restored after step
		self.assertNotEqual(seen['loads'][:3*72], adapter.base[:3*72])
		record = adapter.records[-1]
		self.assertEqual(len(record['gauge_pressures_pa']), 4)
		# Loads written for the native step equal the band-pressure quadrature.
		expected = adapter.layout.pressure_loads(seen['x'], record['gauge_pressures_pa']).ravel()
		applied = np.array(seen['loads'][:3*72])-np.array(adapter.base[:3*72])
		np.testing.assert_allclose(applied, expected, rtol=1e-12, atol=1e-15)

	def test_implicit_mode_registers_bands_instead_of_loads(self):
		x, faces = cylinder(columns=8, rows=9, height=1.0)
		calls = {'add': [], 'clear': 0}
		fake = types.ModuleType('JGSL')
		fake.surface_positions = lambda X: [list(p) for p in X]
		fake.StdVectorXi = list
		fake.StdVectorXd = list
		def clear():
			calls['clear'] += 1
		fake.Clear_Gas_Bands = clear
		fake.Add_Gas_Band = lambda verts, n, x0, V0, mRT, patm: calls['add'].append((verts, n, x0, V0, mRT, patm))
		sys.modules['JGSL'] = fake
		from air_chain_adapter import AirChainAdapter
		class Sim:
			pass
		sim = Sim()
		sim.X = x.tolist()
		sim.bodyForce = [0.0, -0.1, 0.0]*len(sim.X)
		seen = {}
		with tempfile.TemporaryDirectory() as tmp:
			mesh = Path(tmp)/'tube.obj'
			mesh.write_text(''.join(f'f {a+1} {b+1} {c+1}\n' for a, b, c in faces))
			adapter = AirChainAdapter(sim, mesh, 8, 9, config={'bands': 4, 'implicit_pressure': True})
			def mechanics(dt):
				seen['loads'] = list(sim.bodyForce)
				seen['bands'] = len(calls['add'])
			adapter.advance(1/240, mechanics)
		self.assertEqual(seen['loads'], adapter.base)  # no explicit pressure load
		self.assertEqual(seen['bands'], 4)  # registered before the native step
		verts, n, x0, V0, mRT, patm = calls['add'][0]
		self.assertEqual(len(n), 3*len(verts)); self.assertEqual(len(x0), 3*len(verts))
		self.assertAlmostEqual(mRT/V0-patm, adapter.records[-1]['gauge_pressures_pa'][0], places=6)
		self.assertGreaterEqual(calls['clear'], 2)  # cleared again after the step
		self.assertIn('end_gauge_pressures_pa', adapter.records[-1])


if __name__ == '__main__':
	unittest.main(verbosity=2)
