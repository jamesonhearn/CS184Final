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


	def test_throat_windows_cover_the_span_between_pressure_nodes_once(self):
		_, faces = cylinder()
		layout = TubeLayout(16, 25, faces, bands=6)
		rows = [r for w in layout.throat_windows() for r in w]
		self.assertEqual(rows, list(range(layout.mid_rows[0]+1, layout.mid_rows[-1]+1)))

	def test_kink_inside_a_band_sets_the_throat(self):
		"""A pinch between band cuts (where the old single-ring measure was blind)."""
		x, faces = cylinder()
		layout = TubeLayout(16, 25, faces, bands=4)
		rest = layout.measure(x)
		self.assertTrue(np.all(rest['throat_nonplanarity'] < 1e-12))
		row = layout.cuts[2]+2  # interior row of band 2, not a cut ring
		self.assertNotIn(row, layout.cuts)
		x[layout.ring(row), 2] *= 0.02
		g = layout.measure(x)
		j = next(i for i, w in enumerate(layout.throat_windows()) if row in w)
		self.assertEqual(g['throat_rows'][j], row)
		self.assertLess(g['throat_areas'][j], 0.03*rest['throat_areas'][j])
		others = [i for i in range(len(g['throat_areas'])) if i != j]
		np.testing.assert_allclose(g['throat_areas'][others], rest['throat_areas'][others], rtol=1e-9)

	def test_band_folded_through_its_end_plane_falls_back_to_frustum(self):
		x, faces = cylinder()
		layout = TubeLayout(16, 25, faces, bands=6)
		honest = layout.band_volume
		layout.band_volume = lambda xx, k: -1.0 if k == 2 else honest(xx, k)
		g = layout.measure(x)
		self.assertEqual(g['volume_fallbacks'], 1)
		self.assertGreater(g['volumes'][2], 0)
		ref = TubeLayout(16, 25, faces, bands=6).measure(x)['volumes'][2]
		self.assertLess(abs(g['volumes'][2]-ref)/ref, 0.05)  # frustum ~ true volume for a straight band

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

	def test_open_rings_cost_only_friction_and_pinches_approach_borda(self):
		x, faces = cylinder()
		layout = TubeLayout(16, 25, faces, bands=6)
		chain = AirChain(ChainParams(), layout.measure(x))
		tube = np.array([0.07, 0.07, 0.07])
		friction = np.array([0.01, 0.01, 0.01])
		A = np.array([0.07, 0.035, 0.0007])
		loss = chain.throat_loss(A, tube, friction)
		self.assertAlmostEqual(loss[0], 0.01/0.07**2)  # open ring: friction only, no vena contracta
		cd = ChainParams().Cd_ring
		borda_sharp = (1/(cd*0.0007)-1/0.07)**2
		self.assertLess(abs(loss[2]-0.01/0.07**2-borda_sharp)/borda_sharp, 1e-4)
		cc = cd+(1-cd)*0.5**3
		self.assertAlmostEqual(loss[1], (1/(cc*0.035)-1/0.07)**2+0.01/0.07**2)

	def test_straight_tube_pressure_drop_does_not_grow_with_band_count(self):
		drops = []
		for bands in (6, 12):
			x, faces = cylinder()
			layout = TubeLayout(16, 25, faces, bands=bands)
			P = ChainParams(integrator='implicit', p_fan_max=200.0, Q_fan_max=0.5)
			g = layout.measure(x)
			chain = AirChain(P, g)
			for _ in range(400):
				r = chain.step(g, 1/240)
			drops.append(r['gauge_pressures_pa'][0]-r['gauge_pressures_pa'][-1])
		self.assertLess(abs(drops[0]-drops[1]), 0.15*max(drops)+0.5)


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


class MomentumFlux(unittest.TestCase):
	"""air_chain.momentum_band_forces: centrifugal (turning), jet and Coriolis forces."""
	def setUp(self):
		from air_chain import momentum_band_forces
		self.f = momentum_band_forces
		self.P = ChainParams()
		self.rho = self.P.rho_atm()

	def geometry(self, directions, area=0.07):
		count = len(directions)-1
		return {'inlet_area': area, 'throat_areas': [area]*(count-1), 'outlet_area': area,
			'flow_directions': directions}

	def test_straight_tube_has_no_wall_force_even_with_changing_flow(self):
		up = [0.0, 1.0, 0.0]
		g = self.geometry([up]*6)
		forces, info = self.f(self.P, g, [0.07]*4, 0.07, [0.3, 0.5, 0.7, 0.9], [self.rho]*5, 0.2, 1.1, 1e3)
		np.testing.assert_allclose(forces, 0, atol=1e-12)

	def test_bend_pushes_away_from_the_centre_of_curvature(self):
		x, y = np.array([1.0, 0.0, 0.0]), np.array([0.0, 1.0, 0.0])
		a = (x+y)/np.sqrt(2)
		g = self.geometry([x, x, y, y])  # band 1 turns the flow from x to y
		q = 0.5
		forces, _ = self.f(self.P, g, [0.07]*2, 0.07, [q]*2, [self.rho]*3, q, q, 1e3)
		pi = q*q/(self.rho*0.07)  # open rings: Cc = 1
		np.testing.assert_allclose(forces[1], pi*(x-y), rtol=1e-12)
		np.testing.assert_allclose(forces[[0, 2]], 0, atol=1e-12)
		# x-then-y bend: centre of curvature at (-x, +y) side, force points away from it.
		self.assertGreater(forces[1]@np.array([1.0, -1.0, 0.0]), 0)

	def test_flow_direction_does_not_flip_the_force(self):
		x, y = np.array([1.0, 0.0, 0.0]), np.array([0.0, 1.0, 0.0])
		a = (x+y)/np.sqrt(2)
		g = self.geometry([x, x, y, y])
		f1, _ = self.f(self.P, g, [0.07]*2, 0.07, [0.3, 0.3], [self.rho]*3, 0.3, 0.3, 1e3)
		f2, _ = self.f(self.P, g, [0.07]*2, 0.07, [-0.3, -0.3], [self.rho]*3, 0.3, 0.3, 1e3)
		np.testing.assert_allclose(f1, f2, rtol=1e-12)

	def test_jet_turning_at_a_kink_pushes_against_the_turn(self):
		up, side = np.array([0.0, 1.0, 0.0]), np.array([1.0, 0.0, 0.0])
		collinear = self.geometry([up]*4)
		collinear['throat_areas'] = [0.07, 0.007]
		f, info = self.f(self.P, collinear, [0.07]*2, 0.07, [0.2, 0.2], [self.rho]*3, 0.2, 0.2, 1e3)
		np.testing.assert_allclose(f, 0, atol=1e-12)  # collinear jet: Borda expansion, already in the law
		# Kink at face 2: the centerline turns from up to side there. The fast jet
		# through the pinch is what turns, so it dominates the force on both sides.
		kinked = self.geometry([up, up, side, side])
		kinked['throat_areas'] = [0.07, 0.007]
		f, info = self.f(self.P, kinked, [0.07]*2, 0.07, [0.2, 0.2], [self.rho]*3, 0.2, 0.2, 1e3)
		cc = self.P.Cd_ring+(1-self.P.Cd_ring)*0.1**3  # sigma = 0.1
		jet = 0.04/(self.rho*cc*0.007)
		slow = 0.04/(self.rho*0.07)
		a = (up+side)/np.sqrt(2)
		np.testing.assert_allclose(f[1], slow*(up-a)+jet*(a-side), rtol=1e-12)
		np.testing.assert_allclose(f[2], 0, atol=1e-12)
		self.assertGreater(-(f[1]@side), 0.25*jet)  # the fast jet dominates the turning force

	def test_coriolis_force_from_flow_along_a_rotating_band(self):
		up = [0.0, 1.0, 0.0]
		g = self.geometry([up]*4)
		g['band_lengths'] = [0.15]*3
		omega = np.array([[0.0, 0.0, 0.0], [2.0, 0.0, 0.0], [0.0, 0.0, 0.0]])  # band 1 axis tipping toward +x
		f, info = self.f(self.P, g, [0.07]*2, 0.07, [0.5, 0.5], [self.rho]*3, 0.5, 0.5, 1e3, axis_rates=omega)
		np.testing.assert_allclose(f[1], -2*0.5*0.15*omega[1], rtol=1e-12)
		np.testing.assert_allclose(f[[0, 2]], 0, atol=1e-12)
		self.assertAlmostEqual(info['max_coriolis_n'], 0.3)

	def test_jet_speed_cap(self):
		up = [0.0, 1.0, 0.0]
		g = self.geometry([up]*3)
		g['throat_areas'] = [1e-6]
		forces, info = self.f(self.P, g, [0.07], 0.07, [0.1], [self.rho]*2, 0.1, 0.1, 50.0)
		self.assertEqual(info['capped_jets'], 1)
		self.assertAlmostEqual(info['max_jet_speed_m_s'], 50.0)

	def test_measured_flow_directions_follow_the_tube(self):
		x, faces = cylinder(columns=16, rows=25)
		layout = TubeLayout(16, 25, faces, bands=6)
		g = layout.measure(x)
		axis = np.array([0.0, 1.0, 0.0])
		self.assertEqual(len(g['flow_directions']), 7)
		for t in g['flow_directions']:
			self.assertAlmostEqual(float(np.asarray(t)@axis), 1.0, places=9)

	def test_distribution_preserves_each_band_force(self):
		from air_chain import distribute_band_forces
		x, faces = cylinder(columns=16, rows=25)
		layout = TubeLayout(16, 25, faces, bands=6)
		forces = np.arange(18, dtype=float).reshape(6, 3)
		loads = distribute_band_forces(layout, x, forces)
		np.testing.assert_allclose(loads.sum(axis=0), forces.sum(axis=0), rtol=1e-12)


class OutsideAir(unittest.TestCase):
	"""Added mass and drag of normal_air.py on a translating circular tube."""
	def setUp(self):
		from normal_air import NormalAir
		self.columns, self.rows, self.r, self.L = 64, 25, 0.15, 3.0
		self.x, faces = cylinder(columns=self.columns, rows=self.rows, radius=self.r, height=self.L)
		self.layout = TubeLayout(self.columns, self.rows, faces, bands=6)
		self.g = self.layout.measure(self.x)
		self.params = ChainParams()
		self.rho = self.params.rho_atm()
		self.make = lambda settings: NormalAir(settings, self.layout, self.x, self.g['band_lengths'], self.rho)
		self.mass = self.rho*self.g['volumes']

	def lateral(self, k, n):
		e = np.array([1.0, 0.0, 0.0])
		return float((k*(n@e)**2).sum())

	def test_translation_added_mass_matches_potential_flow(self):
		# End rows carry half areas; compare per unit length over the whole mesh.
		for settings, factor in (({'internal_added_mass': False, 'drag_coefficient': 0}, 1),
				({'external_added_mass': False, 'drag_coefficient': 0}, 1), ({'drag_coefficient': 0}, 2)):
			n, k, t, info = self.make(settings).entries(self.x, None, 1/240, self.mass, self.g['volumes'])
			expected = factor*self.rho*math.pi*self.r**2*self.L
			self.assertLess(abs(self.lateral(k, n)-expected)/expected, 0.02, settings)

	def test_translation_drag_matches_cylinder_drag(self):
		v, h = 3.0, 1/240
		velocity = np.tile([v, 0.0, 0.0], (len(self.x), 1))
		air = self.make({'internal_added_mass': False, 'external_added_mass': False, 'drag_coefficient': 1.2})
		n, k, t, info = air.entries(self.x, velocity, h, self.mass, self.g['volumes'])
		drag = k/h  # only drag present: k = h*b
		force = float((drag*(n@velocity[0])*n[:, 0]).sum())
		expected = 0.5*self.rho*1.2*v**2*2*self.r*self.L
		self.assertLess(abs(force-expected)/expected, 0.02)
		self.assertAlmostEqual(info['drag_power_w'], force*v, delta=1e-9*force*v)

	def test_target_is_the_backward_euler_inertial_prediction(self):
		h = 1/240
		velocity = np.tile([0.5, -0.2, 0.1], (len(self.x), 1))
		n, k, t, _ = self.make({'drag_coefficient': 0}).entries(self.x, velocity, h, self.mass, self.g['volumes'])
		np.testing.assert_allclose(t, np.einsum('ij,ij->i', n, self.x+h*velocity), rtol=0, atol=1e-12)
		n, k, t, _ = self.make({}).entries(self.x, velocity, h, self.mass, self.g['volumes'])
		xn = np.einsum('ij,ij->i', n, self.x)
		self.assertTrue(np.all(t <= np.maximum(xn, xn+h*np.einsum('ij,ij->i', n, velocity))+1e-12))
		self.assertTrue(np.all(t >= np.minimum(xn, xn+h*np.einsum('ij,ij->i', n, velocity))-1e-12))

	def test_collapsed_band_entrains_less_internal_air(self):
		air = self.make({'external_added_mass': False, 'drag_coefficient': 0})
		volumes = self.g['volumes'].copy()
		n, k_open, _, _ = air.entries(self.x, None, 1/240, self.mass, volumes)
		volumes[2] *= 0.1
		n, k_flat, _, _ = air.entries(self.x, None, 1/240, self.mass, volumes)
		band2 = air.vertex_band == 2
		self.assertTrue(np.all(k_flat[~band2] == k_open[~band2]))
		# Same mass in a tenth of the volume: density x10, radius x1/sqrt(10).
		np.testing.assert_allclose(k_flat[band2], k_open[band2]*10/math.sqrt(10), rtol=1e-12)

	def test_rejects_unknown_settings(self):
		with self.assertRaises(ValueError):
			self.make({'drag_coeficient': 1.0})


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

	def test_outside_air_registers_normal_terms_and_streams_records(self):
		x, faces = cylinder(columns=8, rows=9, height=1.0)
		calls = {'normal': [], 'clear_normal': 0}
		fake = types.ModuleType('JGSL')
		fake.surface_positions = lambda X: [list(p) for p in X]
		fake.StdVectorXi = list
		fake.StdVectorXd = list
		fake.Clear_Gas_Bands = lambda: None
		fake.Add_Gas_Band = lambda *args: None
		def clear_normal():
			calls['clear_normal'] += 1
		fake.Clear_Normal_Air = clear_normal
		fake.Set_Normal_Air = lambda verts, n, k, t: calls['normal'].append((verts, n, k, t))
		sys.modules['JGSL'] = fake
		from air_chain_adapter import AirChainAdapter
		class Sim:
			pass
		sim = Sim()
		sim.X = x.tolist()
		sim.bodyForce = [0.0, -0.1, 0.0]*len(sim.X)
		seen = []
		with tempfile.TemporaryDirectory() as tmp:
			mesh = Path(tmp)/'tube.obj'
			mesh.write_text(''.join(f'f {a+1} {b+1} {c+1}\n' for a, b, c in faces))
			config = {'bands': 4, 'implicit_pressure': True, 'outside_air': {'drag_coefficient': 1.2}}
			adapter = AirChainAdapter(sim, mesh, 8, 9, config=config)
			adapter.records_path = Path(tmp)/'coupling.jsonl'
			def mechanics(dt):
				seen.append(len(calls['normal']))
				for p in sim.X:
					p[0] += 0.01  # move sideways so the second step sees a velocity
			adapter.advance(1/240, mechanics)
			adapter.advance(1/240, mechanics)
			lines = adapter.records_path.read_text().splitlines()
			with self.assertRaises(ValueError):
				AirChainAdapter(sim, mesh, 8, 9, config={'bands': 4, 'outside_air': {}})
		self.assertEqual(seen, [1, 2])  # registered before each native step
		self.assertGreaterEqual(calls['clear_normal'], 3)  # init + after each step
		verts, n, k, t = calls['normal'][-1]
		self.assertEqual(len(verts), 72); self.assertEqual(len(n), 3*72); self.assertEqual(len(k), 72)
		self.assertGreater(min(k), 0)
		self.assertEqual(len(lines), 2)
		import json
		self.assertGreater(json.loads(lines[1])['outside_air']['max_normal_speed_m_s'], 1.0)
		self.assertGreater(json.loads(lines[1])['outside_air']['drag_power_w'], 0.0)

	def test_momentum_loads_applied_during_the_step_and_restored(self):
		x, faces = cylinder(columns=8, rows=9, height=1.0)
		fake = types.ModuleType('JGSL')
		fake.surface_positions = lambda X: [list(p) for p in X]
		fake.StdVectorXi = list
		fake.StdVectorXd = list
		fake.Clear_Gas_Bands = lambda: None
		fake.Add_Gas_Band = lambda *args: None
		sys.modules['JGSL'] = fake
		from air_chain_adapter import AirChainAdapter
		class Sim:
			pass
		sim = Sim()
		bent = x.copy()
		bent[:, 0] += 0.4*bent[:, 1]**2  # curved tube, so the flow must turn
		sim.X = bent.tolist()
		base = [0.0, -0.1, 0.0]*len(sim.X)
		sim.bodyForce = list(base)
		seen = []
		with tempfile.TemporaryDirectory() as tmp:
			mesh = Path(tmp)/'tube.obj'
			mesh.write_text(''.join(f'f {a+1} {b+1} {c+1}\n' for a, b, c in faces))
			adapter = AirChainAdapter(sim, mesh, 8, 9, config={'bands': 4, 'implicit_pressure': True,
				'momentum_flux': True, 'p_fan_max': 300.0, 'Q_fan_max': 0.5})
			def mechanics(dt):
				seen.append(np.array(sim.bodyForce[:3*72]).reshape(72, 3)-np.array(base[:3*72]).reshape(72, 3))
			for _ in range(3):
				adapter.advance(1/240, mechanics)
			with self.assertRaises(ValueError):
				AirChainAdapter(sim, mesh, 8, 9, config={'bands': 4, 'momentum_flux': {'cap': 1}})
		info = adapter.records[-1]['momentum']
		np.testing.assert_allclose(seen[-1].sum(axis=0), info['momentum_net_force_n'], rtol=1e-9, atol=1e-12)
		self.assertIn('max_face_momentum_flux_n', info)
		# x = 0.4 y^2 curves toward +x (centre of curvature on +x); turning the flow
		# pushes the walls to the outside of the bend, -x, which straightens it.
		self.assertLess(info['momentum_net_force_n'][0], -1e-4)
		self.assertEqual(sim.bodyForce, base)  # restored after each step

	def test_gas_hessian_mode_is_passed_to_the_solver(self):
		x, faces = cylinder(columns=8, rows=9, height=1.0)
		calls = []
		fake = types.ModuleType('JGSL')
		fake.surface_positions = lambda X: [list(p) for p in X]
		fake.StdVectorXi = list
		fake.StdVectorXd = list
		fake.Clear_Gas_Bands = lambda: None
		fake.Add_Gas_Band = lambda *args: None
		fake.Set_Gas_Low_Rank = lambda on: calls.append(on)
		sys.modules['JGSL'] = fake
		from air_chain_adapter import AirChainAdapter
		class Sim:
			pass
		sim = Sim()
		sim.X = x.tolist()
		sim.bodyForce = [0.0, -0.1, 0.0]*len(sim.X)
		with tempfile.TemporaryDirectory() as tmp:
			mesh = Path(tmp)/'tube.obj'
			mesh.write_text(''.join(f'f {a+1} {b+1} {c+1}\n' for a, b, c in faces))
			a = AirChainAdapter(sim, mesh, 8, 9, config={'bands': 4, 'implicit_pressure': True})
			b = AirChainAdapter(sim, mesh, 8, 9, config={'bands': 4, 'implicit_pressure': True, 'gas_hessian': 'dense'})
			with self.assertRaises(ValueError):
				AirChainAdapter(sim, mesh, 8, 9, config={'bands': 4, 'implicit_pressure': True, 'gas_hessian': 'sparse'})
			a.advance(1/240, lambda dt: None)
		self.assertEqual(calls[:2], [True, False])
		self.assertEqual(a.records[-1]['gas_hessian'], 'low_rank')
		self.assertEqual(b.gas_hessian, 'dense')


if __name__ == '__main__':
	unittest.main(verbosity=2)
