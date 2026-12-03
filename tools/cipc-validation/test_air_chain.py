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

	def test_section_speed_turns_the_conveyed_flow_not_the_jet(self):
		# With band sections given (the default face_speed 'section'), a pinched bend
		# turns the flow at the tube's mean section: |Pi| = mdot^2/(rho A_section),
		# not the throat jet (whose excess momentum is lost in its expansion).
		x, y = np.array([1.0, 0.0, 0.0]), np.array([0.0, 1.0, 0.0])
		g = self.geometry([x, x, y, y])
		g['throat_areas'] = [0.07, 0.007]  # pinched second face
		g['volumes'] = [0.07*0.1]*3
		g['band_lengths'] = [0.1]*3
		q = 0.5
		f_sec, _ = self.f(self.P, g, [0.07]*2, 0.07, [q]*2, [self.rho]*3, q, q, 1e3, band_sections=[0.07]*3)
		f_jet, _ = self.f(self.P, g, [0.07]*2, 0.07, [q]*2, [self.rho]*3, q, q, 1e3, band_sections=[0.07]*3, face_speed='jet')
		pi = q*q/(self.rho*0.07)
		np.testing.assert_allclose(f_sec[1], pi*(x-y), rtol=1e-12)
		self.assertGreater(np.linalg.norm(f_jet[1]), 3*np.linalg.norm(f_sec[1]))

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

	def test_momentum_carry_never_creates_air_kinetic_energy(self):
		# Step 1: the wall slides tangentially (spin about the tube axis), so the air
		# has no normal momentum. Step 2: the normals have turned about the axis (as
		# at a travelling crease) while the fabric velocity is unchanged, so it now has
		# normal components.
		# 'velocity' carry hands that tangential fabric velocity to the air (creates
		# kinetic energy); 'momentum' carry keeps the air's own (zero) momentum.
		h = 1/240
		c, s = math.cos(0.3), math.sin(0.3)
		Ry = np.array([[c, 0, s], [0, 1.0, 0], [-s, 0, c]])
		v = np.cross([0.0, 4.0, 0.0], self.x*[1, 0, 1])
		gains = {}
		for mode in ('velocity', 'momentum'):
			air = self.make({'drag_coefficient': 0, 'added_mass_carry': mode})
			air.entries(self.x, v, h, self.mass, self.g['volumes'])
			_, _, _, info = air.entries(self.x@Ry.T, v, h, self.mass, self.g['volumes'])
			gains[mode] = info['added_mass_injection_j']
		self.assertLessEqual(gains['momentum'], 1e-12)
		self.assertGreater(gains['velocity'], 1e-3)

	def test_momentum_carry_refill_and_collapse(self):
		# Same normals, band 2 refills (x4 volume, same mass: density /4, radius x2,
		# added mass /2 ... use mass x4 so it grows) or collapses; uniform wall velocity.
		h = 1/240
		air = self.make({'external_added_mass': False, 'drag_coefficient': 0, 'added_mass_carry': 'momentum'})
		n, k, _, _ = air.entries(self.x, None, h, self.mass, self.g['volumes'])
		band2 = air.vertex_band == 2
		v = np.tile([0.0, 0.0, 0.0], (len(self.x), 1))+1.5*n  # wall moving outward along n
		air.previous = (n, k.copy())
		mass = self.mass.copy(); mass[2] *= 4  # band 2 holds 4x the air: added mass x4
		_, k2, t2, _ = air.entries(self.x, v, h, mass, self.g['volumes'])
		xn = np.einsum('ij,ij->i', n, self.x)
		carried = (t2-xn)/h
		np.testing.assert_allclose(carried[band2], 1.5*k[band2]/k2[band2], rtol=1e-9)  # new air accelerated
		np.testing.assert_allclose(carried[~band2], 1.5, rtol=1e-9)
		air.previous = (n, k2.copy())
		_, k3, t3, _ = air.entries(self.x, v, h, self.mass, self.g['volumes'])  # back down: air leaves
		np.testing.assert_allclose((t3-xn)[band2]/h, 1.5, rtol=1e-9)  # remaining air keeps its speed

	def test_rejects_unknown_settings(self):
		with self.assertRaises(ValueError):
			self.make({'drag_coeficient': 1.0})
		with self.assertRaises(ValueError):
			self.make({'ambient_wind': {'gust_rms': 0.3}})

	def test_steady_wind_on_a_still_tube_gives_cylinder_drag(self):
		u, h = 3.0, 1/240
		air = self.make({'internal_added_mass': False, 'external_added_mass': False, 'drag_coefficient': 1.2,
			'ambient_wind': {'mean_m_s': [u, 0.0]}})
		n, k, t, info = air.entries(self.x, None, h, self.mass, self.g['volumes'])
		xn = np.einsum('ij,ij->i', n, self.x)
		# Force from the term 1/2 k (n.x - t)^2 at x: -k (xn - t) / h^2 along n.
		force = float((-(k*(xn-t))/h**2*n[:, 0]).sum())
		expected = 0.5*self.rho*1.2*u**2*2*self.r*self.L
		self.assertLess(abs(force-expected)/expected, 0.02)
		self.assertEqual(info['wind_m_s'], [u, 0.0])

	def test_gusts_are_reproducible_with_the_requested_rms(self):
		settings = {'ambient_wind': {'gust_rms_m_s': 0.5, 'gust_time_s': 0.5, 'seed': 3}}
		a, b = self.make(settings), self.make(settings)
		ua = np.array([a.wind_velocity(1/240) for _ in range(24000)])
		ub = np.array([b.wind_velocity(1/240) for _ in range(24000)])
		np.testing.assert_array_equal(ua, ub)
		self.assertAlmostEqual(float(ua[2000:, 0].std()), 0.5, delta=0.1)
		self.assertTrue(np.all(ua[:, 1] == 0))


class FlowNormalAreaAndSpread(unittest.TestCase):
	def test_throat_area_is_the_cross_section_of_a_leaning_tube(self):
		x, faces = cylinder(16, 25, radius=0.15, height=3.0)
		layout = TubeLayout(16, 25, faces, bands=8)
		lean = math.radians(30)
		sheared = x.copy()
		sheared[:, 0] += np.tan(lean)*x[:, 1]  # rings stay horizontal, axis leans 30 deg
		g = layout.measure(sheared)
		polygon = 0.5*16*0.15**2*math.sin(2*math.pi/16)
		np.testing.assert_allclose(g['throat_areas'], polygon*math.cos(lean), rtol=1e-6)
		layout.throat_area_mode = 'vector'
		np.testing.assert_allclose(layout.measure(sheared)['throat_areas'], polygon, rtol=1e-6)

	def test_straight_tube_is_unchanged(self):
		x, faces = cylinder(16, 25, radius=0.15, height=3.0)
		layout = TubeLayout(16, 25, faces, bands=8)
		a = layout.measure(x)['throat_areas']
		layout.throat_area_mode = 'vector'
		np.testing.assert_allclose(layout.measure(x)['throat_areas'], a, rtol=1e-12)

	def test_spread_conserves_force_and_reaches_about_a_diameter(self):
		from air_chain import spread_band_forces
		count = 12
		forces = np.zeros((count, 3))
		forces[6] = [1.0, 0.0, 0.0]
		edges = [(k-1, k) for k in range(1, count)]
		geometry = {'band_lengths': np.full(count, 0.1), 'throat_spacing': np.full(count-1, 0.1),
			'volumes': np.full(count, 0.1*math.pi*0.15**2)}
		out = spread_band_forces(forces, edges, geometry, None, 1.0)
		np.testing.assert_allclose(out.sum(axis=0), forces.sum(axis=0), atol=1e-12)
		touched = np.flatnonzero(np.abs(out[:, 0]) > 0)
		self.assertEqual(list(touched), [4, 5, 6, 7, 8])  # within 0.3 m (one diameter)
		self.assertGreater(out[6, 0], out[5, 0])
		np.testing.assert_allclose(out[5], out[7])


class WallLeak(unittest.TestCase):
	"""Porous fabric: Darcy leak through each band's wall area."""
	def test_leak_conserves_mass_and_matches_darcy(self):
		x, faces = cylinder(16, 25, radius=0.15, height=3.0)
		layout = TubeLayout(16, 25, faces, bands=8)
		g = layout.measure(x)
		self.assertAlmostEqual(g['band_wall_areas'].sum(), 16*0.15*2*math.sin(math.pi/16)*3.0, delta=1e-9)
		tight = AirChain(ChainParams.from_dict({'p_fan_max': 280.0, 'Q_fan_max': 1.32, 'integrator': 'implicit'}), g)
		porous = AirChain(ChainParams.from_dict({'p_fan_max': 280.0, 'Q_fan_max': 1.32, 'integrator': 'implicit',
			'wall_permeability_m_s': 0.05}), g)
		a, b = run(tight, g, 1.0), run(porous, g, 1.0)
		self.assertLess(abs(b['mass_balance_error_kg']), 1e-12*b['air_mass_kg'])
		p = np.array(b['gauge_pressures_pa'])
		rho = porous.m/porous.gas_volume(g['volumes'])
		expected = float((rho*0.05/125.0*g['band_wall_areas']*p).sum())
		self.assertAlmostEqual(b['wall_leak_kg_s'], expected, delta=1e-3*expected)
		self.assertLess(max(b['gauge_pressures_pa']), max(a['gauge_pressures_pa']))
		inflow = b['mass_in_kg']*240
		self.assertAlmostEqual(sum(b['outlet_flows_kg_s'])+b['wall_leak_kg_s'], inflow, delta=2e-3*inflow)

	def test_network_response_includes_the_leak(self):
		import copy
		x, faces = cylinder(16, 25, radius=0.15, height=3.0)
		layout = TubeLayout(16, 25, faces, bands=8)
		g = layout.measure(x)
		chain = AirChain(ChainParams.from_dict({'p_fan_max': 280.0, 'Q_fan_max': 1.32, 'integrator': 'implicit',
			'wall_permeability_m_s': 0.05}), g)
		run(chain, g, 0.5)
		p0, S = chain.predict_response(g, 1/240)
		np.testing.assert_allclose(p0, copy.deepcopy(chain).step(g, 1/240)['gauge_pressures_pa'], atol=1e-8)


class NetworkResponse(unittest.TestCase):
	"""Linear response of the air network over one step (network gas coupling)."""
	def setUp(self):
		self.x, self.faces = cylinder()
		self.params = ChainParams.from_dict({'p_fan_max': 220.0, 'Q_fan_max': 0.99, 'integrator': 'implicit'})
		self.layout = TubeLayout(16, 25, self.faces, bands=8)
		self.g = self.layout.measure(self.x)
		self.chain = AirChain(self.params, self.g)
		run(self.chain, self.g, 0.5)

	def test_prediction_matches_the_air_step_and_leaves_the_state(self):
		import copy
		m, Q = self.chain.m.copy(), self.chain.Q.copy()
		p0, S = self.chain.predict_response(self.g, 1/240)
		np.testing.assert_array_equal(self.chain.m, m)
		np.testing.assert_array_equal(self.chain.Q, Q)
		record = copy.deepcopy(self.chain).step(self.g, 1/240)
		np.testing.assert_allclose(p0, record['gauge_pressures_pa'], rtol=0, atol=1e-8)

	def test_response_matches_finite_differences_of_the_air_step(self):
		import copy
		h = 1/240
		p0, S = self.chain.predict_response(self.g, h)
		for k in (0, 3, 7):
			volumes = np.array(self.g['volumes'], dtype=float)
			dv = 1e-5*volumes[k]
			volumes[k] += dv
			# Hold the flow coefficients (as the linearization does): same lengths/areas.
			g = dict(self.g, volumes=volumes, band_lengths=np.asarray(self.g['band_lengths'])*volumes/np.asarray(self.g['volumes']))
			p = np.array(copy.deepcopy(self.chain).step(g, h)['gauge_pressures_pa'])
			np.testing.assert_allclose((p-p0)/dv, S[:, k], rtol=1e-2, atol=1e-2*np.abs(S[:, k]).max())

	def test_open_tube_is_far_softer_than_sealed_bands(self):
		p0, S = self.chain.predict_response(self.g, 1/240)
		V = np.asarray(self.g['volumes'])
		sealed = self.chain.m*self.params.R*self.params.T/V**2
		self.assertLess((-np.diag(S)/sealed).max(), 0.2)
		self.assertTrue((np.linalg.eigvalsh(-0.5*(S+S.T)) > 0).all())

	def test_closed_band_tends_to_sealed_stiffness(self):
		pinched = dict(self.g, throat_areas=np.asarray(self.g['throat_areas'])*1e-6)
		chain = AirChain(self.params, pinched)
		chain.m = self.chain.m.copy()
		p0, S = chain.predict_response(pinched, 1/240)
		V = np.asarray(self.g['volumes'])
		sealed = chain.m*self.params.R*self.params.T/V**2
		# An interior band cut off from both neighbours behaves as sealed.
		self.assertGreater(-S[4, 4]/sealed[4], 0.95)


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

	def test_frame_boundary_half_steps_do_not_spike_the_pressure(self):
		"""C-IPC halves a step to land on each frame; the air must follow the wall motion
		at its real rate, so a steadily shrinking tube gives the same pressures either way."""
		x0, faces = cylinder(columns=8, rows=9, height=1.0)
		fake = types.ModuleType('JGSL')
		fake.surface_positions = lambda X: [list(p) for p in X]
		sys.modules['JGSL'] = fake
		from air_chain_adapter import AirChainAdapter
		def simulate(steps):
			class Sim:
				pass
			sim = Sim()
			sim.X = x0.tolist()
			sim.bodyForce = [0.0]*(3*len(sim.X))
			clock = {'t': 0.0}
			def mechanics(dt):
				clock['t'] += dt
				scale = 1-0.5*clock['t']  # radius shrinks at a constant rate
				sim.X = (x0*[scale, 1, scale]).tolist()
			with tempfile.TemporaryDirectory() as tmp:
				mesh = Path(tmp)/'tube.obj'
				mesh.write_text(''.join(f'f {a+1} {b+1} {c+1}\n' for a, b, c in faces))
				adapter = AirChainAdapter(sim, mesh, 8, 9, config={'bands': 4, 'p_fan_max': 400.0, 'Q_fan_max': 0.0,
					'integrator': 'implicit'})
				for dt in steps:
					adapter.advance(dt, mechanics)
			return np.array([r['gauge_pressures_pa'] for r in adapter.records])
		full = 1/240
		uniform = simulate([full]*48)
		framed = simulate(([full]*7+[full/2, full/2])*6)
		# After the start-up frame the expulsion pressure is ~2.3 Pa and drifts slowly;
		# the old coupling swung it by about +120 / -90 Pa at every frame boundary.
		settled = uniform[8:]
		self.assertLess(np.abs(np.diff(framed[9:], axis=0)).max(), 0.2)
		self.assertGreater(framed[9:].min(), settled.min()-0.2)
		self.assertLess(framed[9:].max(), settled.max()+0.2)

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
		fake.Set_Gas_Band_Surface = lambda k, tri, rs, rv: calls.setdefault('surface', []).append((k, list(tri), list(rs), list(rv)))
		fake.Add_Gas_Suction_Ring = lambda ring, params: calls.setdefault('suction', []).append((list(ring), list(params)))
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
		# Exact volumes (default): every band also gets its closed surface, whose
		# volume at the registered positions is the measured band volume.
		self.assertEqual([c[0] for c in calls['surface']][:4], [0, 1, 2, 3])
		k, tri, rs, rv = calls['surface'][0]
		verts = calls['add'][0][0]
		surface = {'verts': np.asarray(verts), 'tri': tri, 'ring_start': rs, 'ring_vert': rv}
		self.assertAlmostEqual(surface_volume(surface, x), adapter.layout.band_volume(x, 0), delta=1e-12)

	def test_network_coupling_registers_the_air_response(self):
		x, faces = cylinder(columns=8, rows=9, height=1.0)
		calls = {'add': 0, 'net': []}
		fake = types.ModuleType('JGSL')
		fake.surface_positions = lambda X: [list(p) for p in X]
		fake.StdVectorXi = list
		fake.StdVectorXd = list
		fake.Clear_Gas_Bands = lambda: None
		def add(*args):
			calls['add'] += 1
		fake.Add_Gas_Band = add
		fake.Set_Gas_Band_Surface = lambda *args: None
		fake.Add_Gas_Suction_Ring = lambda *args: None
		fake.Set_Gas_Low_Rank = lambda enabled: None
		fake.Set_Gas_Network = lambda g, C: calls['net'].append((list(g), list(C), calls['add']))
		fake.Save_Mechanics_State = lambda X, attr: None
		fake.Restore_Mechanics_State = lambda X, attr: None
		sys.modules['JGSL'] = fake
		from air_chain_adapter import AirChainAdapter
		class Sim:
			pass
		sim = Sim()
		sim.X = x.tolist()
		sim.bodyForce = [0.0]*(3*len(sim.X))
		with tempfile.TemporaryDirectory() as tmp:
			mesh = Path(tmp)/'tube.obj'
			mesh.write_text(''.join(f'f {a+1} {b+1} {c+1}\n' for a, b, c in faces))
			config = {'bands': 4, 'implicit_pressure': True, 'integrator': 'implicit', 'gas_coupling': 'network'}
			adapter = AirChainAdapter(sim, mesh, 8, 9, config=config)
			for _ in range(3):
				adapter.advance(1/240, lambda dt: None)
			# Step control: the coupling check compares the felt pressure with a trial
			# air step (walls still: they agree), and a restored adapter repeats a step
			# exactly (air state, records).
			self.assertTrue(adapter.step_control['enabled'])
			self.assertLess(adapter.check_step(), 1e-6)
			state = adapter.save_state()
			n_records = len(adapter.records)
			adapter.advance(1/240, lambda dt: None)
			first = (adapter.chain.m.copy(), adapter.records[-1]['gauge_pressures_pa'])
			adapter.restore_state(state)
			self.assertEqual(len(adapter.records), n_records)
			adapter.advance(1/240, lambda dt: None)
			np.testing.assert_allclose(adapter.chain.m, first[0], rtol=0, atol=0)
			np.testing.assert_allclose(adapter.records[-1]['gauge_pressures_pa'], first[1], rtol=0, atol=0)
			self.assertFalse(AirChainAdapter(sim, mesh, 8, 9, config=dict(config, step_control=False)).step_control['enabled'])
			with self.assertRaises(ValueError):
				AirChainAdapter(sim, mesh, 8, 9, config=dict(config, gas_hessian='dense'))
			with self.assertRaises(ValueError):
				AirChainAdapter(sim, mesh, 8, 9, config=dict(config, gas_coupling='leaky'))
		g, C, added = calls['net'][-1]
		self.assertEqual(added, 4*5)  # set after each step's four bands (5 steps)
		self.assertEqual(len(g), 4); self.assertEqual(len(C), 16)
		C = np.array(C).reshape(4, 4)
		np.testing.assert_allclose(C, C.T)
		record = adapter.records[-1]
		self.assertIn('gas_network', record)
		self.assertIn('end_sealed_gauge_pressures_pa', record)
		# Walls did not move: the felt pressure is the prediction.
		np.testing.assert_allclose(record['end_gauge_pressures_pa'], record['gas_network']['predicted_gauge_pa'])

	def test_outside_air_registers_normal_terms_and_streams_records(self):
		x, faces = cylinder(columns=8, rows=9, height=1.0)
		calls = {'normal': [], 'clear_normal': 0}
		fake = types.ModuleType('JGSL')
		fake.surface_positions = lambda X: [list(p) for p in X]
		fake.StdVectorXi = list
		fake.StdVectorXd = list
		fake.Clear_Gas_Bands = lambda: None
		fake.Add_Gas_Band = lambda *args: None
		fake.Set_Gas_Band_Surface = lambda *args: None
		fake.Add_Gas_Suction_Ring = lambda *args: None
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
		fake.Set_Gas_Band_Surface = lambda *args: None
		fake.Add_Gas_Suction_Ring = lambda *args: None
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
		fake.Set_Gas_Band_Surface = lambda *args: None
		fake.Add_Gas_Suction_Ring = lambda *args: None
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


from armed_geometry import DEFAULT_ARMS


class Arms(unittest.TestCase):
	"""Armed mesh (torso + two side branches) and the branching air network."""
	def setUp(self):
		from armed_geometry import add_arms, check_mesh, ArmedLayout
		self.columns, self.rows = 32, 101
		x, faces = cylinder(self.columns, self.rows, radius=0.1524, height=3.048)
		report = {'profile': {'height_m': 3.048, 'diameter_m': 0.3048}, 'outlet_shape': 'open'}
		self.v, self.f, self.arms = add_arms(x.tolist(), faces, report, self.columns, self.rows)
		self.check = check_mesh(self.v, self.f, self.arms, self.columns, self.rows)
		self.layout = ArmedLayout(self.columns, self.rows, self.f, self.arms, bands=24, arm_bands=6)
		self.x = np.asarray(self.v)
		self.g = self.layout.measure(self.x)

	def test_mesh_is_closed_except_base_head_and_arm_tips(self):
		self.assertEqual(self.check['boundary_loops'], 4)
		self.assertEqual(self.layout.vertex_count, len(self.v))

	def test_band_volumes_are_positive_and_partition_the_enclosed_volume(self):
		x, f = self.x, np.asarray(self.f)
		a, b, c = x[f[:, 0]], x[f[:, 1]], x[f[:, 2]]
		total = np.einsum('ij,ij->i', a, np.cross(b, c)).sum()/6
		def cap(ring, sign):
			p = x[ring]; q = np.roll(p, -1, axis=0)
			return sign*np.einsum('j,ij->i', p.mean(axis=0), np.cross(p, q)).sum()/6
		total += cap(self.layout.ring(0), 1)+cap(self.layout.ring(self.rows-1), -1)
		total += sum(cap(self.layout.arm_outlet_ring(a), -1) for a in range(len(self.arms['arms'])))
		self.assertGreater(self.g['volumes'].min(), 0)
		self.assertAlmostEqual(self.g['volumes'].sum(), total, delta=1e-12)
		self.assertEqual(self.g['volume_fallbacks'], 0)

	def test_arm_outlet_lip_narrows_the_opening(self):
		# Default lip: opening radius 0.775 of the arm radius (area ~0.60 of the arm section);
		# the lip faces belong to the arm's last band and the outlet loop is the inner lip ring.
		d_arm = DEFAULT_ARMS['diameter_fraction']*0.3048
		f = DEFAULT_ARMS['outlet_radius_fraction']
		for a, arm in enumerate(self.arms['arms']):
			self.assertTrue(arm['lip'])
			ring = self.layout.arm_outlet_ring(a)
			self.assertEqual(list(ring), arm['lip'][-1])
			# polygon (n-gon) of radius f r_arm
			n = len(ring)
			expected = 0.5*n*math.sin(2*math.pi/n)*(f*d_arm/2)**2
			self.assertAlmostEqual(self.g['outlet_areas'][1+a], expected, delta=0.02*expected)
			last = self.layout.arm_offset[a]+len(self.layout.arm_cuts[a])-2
			lip_vertices = set(v for r in arm['lip'] for v in r)
			bands = {int(self.layout.band_of_face[i]) for i, face in enumerate(np.asarray(self.f)) if set(face.tolist()) & lip_vertices}
			self.assertEqual(bands, {last})

	def test_open_arm_end_has_no_lip(self):
		from armed_geometry import add_arms, check_mesh, ArmedLayout
		x, faces = cylinder(self.columns, self.rows, radius=0.1524, height=3.048)
		report = {'profile': {'height_m': 3.048, 'diameter_m': 0.3048}, 'outlet_shape': 'open'}
		v, f, arms = add_arms(x.tolist(), faces, report, self.columns, self.rows, {'outlet_radius_fraction': 1.0})
		check_mesh(v, f, arms, self.columns, self.rows)
		self.assertEqual([arm['lip'] for arm in arms['arms']], [[], []])
		layout = ArmedLayout(self.columns, self.rows, f, arms, bands=24, arm_bands=6)
		g = layout.measure(np.asarray(v))
		self.assertGreater(g['outlet_areas'][1], 1.5*self.g['outlet_areas'][1])

	def test_arms_leave_at_the_requested_angle(self):
		for direction in self.g['outlet_directions'][1:]:
			self.assertAlmostEqual(math.degrees(math.acos(direction[1])), 35.0, delta=1.0)

	def test_branching_air_conserves_mass_and_splits_symmetrically(self):
		params = ChainParams.from_dict({'p_fan_max': 220.0, 'Q_fan_max': 0.99, 'integrator': 'implicit'})
		chain = AirChain(params, self.g)
		record = run(chain, self.g, 2.0)
		flows = np.asarray(record['outlet_flows_kg_s'])
		self.assertLess(abs(record['mass_balance_error_kg']), 1e-12*record['air_mass_kg'])
		self.assertAlmostEqual(flows[1], flows[2], delta=1e-9*flows[1])
		self.assertAlmostEqual(flows.sum(), record['mass_in_kg']/(1/240), delta=1e-3*flows.sum())
		self.assertGreater(flows[1], 0)

	def test_load_vectors_and_vertex_maps_cover_the_mesh(self):
		loads = self.layout.pressure_loads(self.x, np.ones(self.layout.count))
		self.assertEqual(loads.shape, self.x.shape)
		self.assertEqual(len(self.layout.face_bands()), len(self.f))
		bands = self.layout.vertex_bands()
		self.assertEqual(bands.min(), 0)
		self.assertEqual(bands.max(), self.layout.count-1)
		radius = self.layout.vertex_rest_radius(self.x)
		self.assertAlmostEqual(radius[0], 0.1524, delta=0.003)
		self.assertAlmostEqual(radius[-1], DEFAULT_ARMS['diameter_fraction']*0.1524, delta=0.003)

	def test_failed_air_step_is_retried_in_halves(self):
		import air_chain
		params = ChainParams.from_dict({'p_fan_max': 220.0, 'Q_fan_max': 0.99, 'integrator': 'implicit'})
		chain = AirChain(params, self.g)
		run(chain, self.g, 0.2)
		reference = __import__('copy').deepcopy(chain)
		original = AirChain._implicit_step
		calls = {'n': 0}
		def flaky(self_, V, A, inertance, tube, loss, h, outlet_areas, **kw):
			calls['n'] += 1
			if calls['n'] == 1:
				raise RuntimeError('Implicit air step did not converge')
			return original(self_, V, A, inertance, tube, loss, h, outlet_areas, **kw)
		AirChain._implicit_step = flaky
		try:
			record = chain.step(self.g, 1/240)
		finally:
			AirChain._implicit_step = original
		self.assertEqual(record['air_retries'], 1)
		self.assertLess(abs(record['mass_balance_error_kg']), 1e-12*record['air_mass_kg'])
		halves = __import__('copy').deepcopy(reference)
		halves.P = ChainParams.from_dict({'p_fan_max': 220.0, 'Q_fan_max': 0.99, 'integrator': 'implicit', 'implicit_substeps': 2})
		expected = halves.step(self.g, 1/240)
		np.testing.assert_allclose(record['gauge_pressures_pa'], expected['gauge_pressures_pa'], rtol=1e-9, atol=1e-9)

	def test_momentum_forces_are_mirror_symmetric(self):
		from air_chain import momentum_band_forces
		params = ChainParams.from_dict({'p_fan_max': 220.0, 'Q_fan_max': 0.99, 'integrator': 'implicit'})
		chain = AirChain(params, self.g)
		record = run(chain, self.g, 1.0)
		density = chain.m/self.g['volumes']
		forces, _ = momentum_band_forces(params, self.g, chain.rest_throats, chain.rest_sections[chain.outlet_bands],
			chain.Q, density, record['mass_in_kg']*240, np.asarray(record['outlet_flows_kg_s']), 100.0)
		self.assertTrue(np.isfinite(forces).all())
		self.assertLess(abs(forces[:, 0].sum()), 1e-9)


def surface_volume(surface, x):
	"""Volume of a band surface from AirChainAdapter._band_surfaces (same formula as GAS_BANDS.h)."""
	p = np.asarray(x, dtype=float)[surface['verts']]
	rs, rv = surface['ring_start'], surface['ring_vert']
	centres = [p[rv[rs[r]:rs[r+1]]].mean(axis=0) for r in range(len(rs)-1)]
	pts = np.vstack([p]+([np.array(centres)] if centres else []))
	t = np.asarray(surface['tri']).reshape(-1, 3)
	a, b, c = pts[t[:, 0]], pts[t[:, 1]], pts[t[:, 2]]
	return float(np.einsum('ij,ij->i', a, np.cross(b, c)).sum()/6)


class ExactBandSurfaces(unittest.TestCase):
	"""The closed band surfaces handed to C-IPC measure the same volumes as the air model."""
	def surfaces(self, layout):
		from air_chain_adapter import AirChainAdapter
		holder = type('Holder', (), {})()
		holder.layout = layout
		return AirChainAdapter._band_surfaces(holder)

	def check(self, layout, x):
		surfaces = self.surfaces(layout)
		rng = np.random.default_rng(3)
		for trial in range(2):
			y = x+(0.01*rng.standard_normal(x.shape) if trial else 0.0)
			for k, surface in enumerate(surfaces):
				self.assertAlmostEqual(surface_volume(surface, y), layout.band_volume(y, k), delta=1e-12)

	def test_tube_layout(self):
		x, faces = cylinder(8, 9)
		layout = TubeLayout(8, 9, faces, bands=4)
		self.check(layout, np.asarray(x, dtype=float))

	def test_armed_layout(self):
		from armed_geometry import add_arms, ArmedLayout
		x, faces = cylinder(32, 101, radius=0.1524, height=3.048)
		report = {'profile': {'height_m': 3.048, 'diameter_m': 0.3048}, 'outlet_shape': 'open'}
		v, f, arms = add_arms(x.tolist(), faces, report, 32, 101)
		layout = ArmedLayout(32, 101, f, arms, bands=24, arm_bands=6)
		self.check(layout, np.asarray(v, dtype=float))


class ConsistentReplay(unittest.TestCase):
	"""With use_pending the air step after a native step uses the in-step coefficients,
	so its pressures match the linear response the fabric felt to first order."""
	def test_replay_matches_felt_response(self):
		x, faces = cylinder(8, 17)
		layout = TubeLayout(8, 17, faces, bands=8)
		g = layout.measure(x)
		params = ChainParams.from_dict({'p_fan_max': 220.0, 'Q_fan_max': 0.3, 'integrator': 'implicit'})
		chain = AirChain(params, g)
		run(chain, g, 0.3)
		h = 1/240
		# A band nearly cut off: its throats close within the step.
		g_now = dict(g, throat_areas=np.asarray(g['throat_areas'])*np.r_[1, 1, 0.02, 0.02, 1, 1, 1])
		p0, S = chain.predict_response(g_now, h)
		dV = np.zeros(len(g['volumes'])); dV[3] = -0.01*g['volumes'][3]
		felt = p0+S@dV
		g_end = dict(g_now, volumes=np.asarray(g['volumes'])+dV, throat_areas=np.asarray(g_now['throat_areas'])*0.2)
		import copy
		stale = copy.deepcopy(chain)
		replay = np.asarray(chain.step(g_end, h, previous_volumes=g['volumes'], use_pending=True)['gauge_pressures_pa'])
		old = np.asarray(stale.step(g_end, h, previous_volumes=g['volumes'])['gauge_pressures_pa'])
		err_new = np.abs(replay-felt).max()
		err_old = np.abs(old-felt).max()
		self.assertLess(err_new, 0.05*np.abs(felt-p0).max())
		self.assertGreater(err_old, 5*err_new)
		self.assertLess(abs(chain.mass_balance_error()), 1e-12*chain.m.sum())


class WallSuction(unittest.TestCase):
	"""Bernoulli suction at narrowings (the C-IPC term mirrors wall_suction_pressure)."""
	def test_suction_is_bernoulli_at_the_start_area_and_bounded_when_closing(self):
		from air_chain import wall_suction_pressure, throat_loss_coefficient
		rho, Q, A_ref = 1.2, 0.6, 0.073
		K0 = Q*Q/(2*rho)
		A0, tube, friction, Cd = 0.3*A_ref, A_ref, 0.003, 0.8
		s0 = wall_suction_pressure(A0, A_ref, K0, A0, Cd, tube, friction)
		self.assertAlmostEqual(s0, 0.5*rho*((Q/(rho*A0))**2-(Q/(rho*A_ref))**2), delta=1e-9*s0)
		self.assertEqual(wall_suction_pressure(1.01*A_ref, A_ref, K0, A0, Cd, tube, friction), 0.0)
		# Closing the throat at a held pressure drop: the flow follows the throat law,
		# so the suction stays near Cc^2 times the drop instead of growing as 1/A^2.
		drop = K0*throat_loss_coefficient(A0, tube, friction, Cd)
		closed = wall_suction_pressure(1e-3*A_ref, A_ref, K0, A0, Cd, tube, friction)
		self.assertLess(closed, 1.05*drop)
		self.assertGreater(closed, 0.5*Cd**2*drop)
		# A ring folded nearly shut inside a throat that is still open (the chain's
		# flow went through A_t): bounded by the throat's dynamic pressure, not
		# Q^2/(2 rho A^2) at the ring (~10^6 Pa in the first suction runs).
		A_t = 0.6*A_ref
		folded = wall_suction_pressure(1e-3*A_ref, A_ref, K0, A_t, Cd, tube, friction)
		q_throat = K0/A_t**2
		drop_t = K0*throat_loss_coefficient(A_t, tube, friction, Cd)
		self.assertLess(folded, 1.05*max(q_throat, drop_t))
		self.assertLess(folded, 1e-3*K0/(1e-3*A_ref)**2)

	def test_cap_holds_at_every_area(self):
		from air_chain import wall_suction_pressure, capped_suction_k0
		A_ref, tube, friction, Cd = 0.02, 0.073, 0.003, 0.8
		for A_t in (0.005, 0.02, 0.06):  # throat narrower than, equal to, wider than the band section
			K = capped_suction_k0(0.6, A_ref, A_t, Cd, tube, friction, 280.0)
			worst = max(wall_suction_pressure(a, A_ref, K, A_t, Cd, tube, friction) for a in A_ref*np.logspace(-3, 0, 400, endpoint=False))
			raw = max(wall_suction_pressure(a, A_ref, 0.6, A_t, Cd, tube, friction) for a in A_ref*np.logspace(-3, 0, 400, endpoint=False))
			self.assertLessEqual(worst, 280.0*1.02)
			if raw > 280.0:
				self.assertGreater(worst, 280.0*0.9)  # binding: scaled to the cap
			else:
				self.assertAlmostEqual(K, 0.6)  # not binding: unchanged

	def test_suction_rings_cover_the_throat_windows(self):
		x, faces = cylinder(8, 17)
		layout = TubeLayout(8, 17, faces, bands=8)
		rings = layout.suction_rings()
		rows = sorted(int(r['ring'][0])//8 for r in rings)
		expected = sorted(r for w in layout.throat_windows() for r in w if 0 < r < layout.torso_top)
		self.assertEqual(rows, expected)
		self.assertTrue(all(0 <= r['band'] < layout.count for r in rings))

	def test_armed_suction_rings_skip_the_slots_and_reach_the_arms(self):
		from armed_geometry import add_arms, ArmedLayout
		x, faces = cylinder(32, 101, radius=0.1524, height=3.048)
		report = {'profile': {'height_m': 3.048, 'diameter_m': 0.3048}, 'outlet_shape': 'open'}
		v, f, arms = add_arms(x.tolist(), faces, report, 32, 101)
		layout = ArmedLayout(32, 101, f, arms, bands=24, arm_bands=6)
		rings = layout.suction_rings()
		torso = [r for r in rings if r['throat'] < layout.n_torso-1]
		arm = [r for r in rings if r['throat'] >= layout.n_torso-1]
		self.assertTrue(all(len(r['ring']) == 32 for r in torso))
		self.assertTrue(all(r['band'] >= layout.n_torso for r in arm))
		self.assertEqual(len({r['throat'] for r in arm}), len(layout.edges)-(layout.n_torso-1))
		self.assertGreater(len(arm), 10)


class OutletContraction(unittest.TestCase):
	def test_open_end_discharges_at_full_area_and_small_vent_at_cd(self):
		x, faces = cylinder(8, 17)
		layout = TubeLayout(8, 17, faces, bands=8)
		g = layout.measure(x)
		section = g['volumes'][-1]/g['band_lengths'][-1]
		for ratio, expected in ((1.0, 1.0), (0.5, 0.6+0.4*0.125), (0.1, 0.6+0.4*1e-3)):
			geo = dict(g, outlet_area=ratio*section)
			chain = AirChain(ChainParams.from_dict({'p_fan_max': 220.0, 'Q_fan_max': 0.3, 'integrator': 'implicit'}), geo)
			record = run(chain, geo, 0.05)
			self.assertAlmostEqual(record['outlet_contraction'][0], expected, delta=1e-9)
		fixed = AirChain(ChainParams.from_dict({'p_fan_max': 220.0, 'Q_fan_max': 0.3, 'integrator': 'implicit', 'outlet_contraction': 'fixed'}), g)
		self.assertEqual(run(fixed, g, 0.05)['outlet_contraction'], [])


class CollapsedBands(unittest.TestCase):
	"""Collapse treatment: a flattened band stops acting as a stiff air chamber."""
	def chain(self):
		x, faces = cylinder(8, 17)
		layout = TubeLayout(8, 17, faces, bands=8)
		g = layout.measure(x)
		chain = AirChain(ChainParams.from_dict({'p_fan_max': 220.0, 'Q_fan_max': 0.3, 'integrator': 'implicit'}), g)
		run(chain, g, 0.3)
		return chain, g

	def test_effective_volume(self):
		chain, g = self.chain()
		V0 = chain.rest_volumes
		for frac, slope in ((1.0, 0.995), (0.5, 0.981), (0.1, 0.7071), (0.0, 0.0), (-0.05, 0.0)):
			self.assertAlmostEqual(float(chain.gas_volume_slope(frac*V0)[0]), slope, delta=1e-3)
		self.assertLess(abs(float(chain.gas_volume(V0)[0])/V0[0]-1), 0.006)
		self.assertAlmostEqual(float(chain.gas_volume(-0.05*V0)[0]), 0.1*V0[0], delta=1e-12)
		self.assertEqual(chain.pressures(g['volumes']).shape, (8,))

	def test_response_matches_finite_differences_open_and_flattened(self):
		# The in-step response S must match the air step that follows the native step
		# (same coefficients, use_pending), for an open and a flattened band.
		import copy
		chain, g = self.chain()
		h = 1/240
		V = np.asarray(g['volumes'], dtype=float).copy()
		V[3] = 0.04*chain.rest_volumes[3]  # flattened band
		geo = dict(g, volumes=V)
		p0, S = chain.predict_response(geo, h)
		def replay(Vend):
			c = copy.deepcopy(chain)
			return np.asarray(c.step(dict(geo, volumes=Vend), h, previous_volumes=V, use_pending=True)['gauge_pressures_pa'])
		for k in (3, 5):
			d = 1e-4*chain.rest_volumes[k]
			Vp, Vm = V.copy(), V.copy()
			Vp[k] += d
			Vm[k] -= d
			fd = (replay(Vp)-replay(Vm))/(2*d)
			np.testing.assert_allclose(fd, S[:, k], rtol=0, atol=2e-3*np.abs(S[:, k]).max())
		# The flattened band's own stiffness is far below a sealed chamber at that volume.
		sealed = chain.m[3]*chain.P.R*chain.P.T/V[3]**2
		self.assertLess(-S[3, 3], 0.05*sealed)


class BendLoss(unittest.TestCase):
	"""Direction-change loss (air_chain.BendWindows, weisbach_elbow)."""
	D = 0.3

	def chain(self, n, length, turn_at=None, radius=None):
		"""Band axes along a polyline of n bands over length: straight, a sharp turn of
		90 deg at arc length turn_at, or a circular 90 deg bend of the given radius."""
		from air_chain import BendWindows
		s = (np.arange(n)+0.5)*length/n
		if radius is not None:
			start = 0.5*length-0.25*math.pi*radius
			ang = np.clip((s-start)/radius, 0, 0.5*math.pi)
		elif turn_at is not None:
			ang = np.where(s > turn_at, 0.5*math.pi, 0.0)
		else:
			ang = np.zeros(n)
		axes = np.stack([np.sin(ang), np.cos(ang), np.zeros(n)], axis=1)
		eu, ev = np.arange(n-1), np.arange(1, n)
		w = BendWindows(eu, ev, np.tile([0.0, 1.0, 0.0], (n, 1)), np.full(n-1, self.D), 1.0)
		phi, share = w.turns(axes, np.full(n-1, length/n))
		from air_chain import weisbach_elbow
		return float((weisbach_elbow(phi)*share).sum())

	def test_weisbach_values(self):
		from air_chain import weisbach_elbow
		self.assertAlmostEqual(float(weisbach_elbow(0.0)), 0.0)
		self.assertAlmostEqual(float(weisbach_elbow(0.5*math.pi)), 0.9457*0.5+2.047*0.25, places=12)
		self.assertAlmostEqual(float(weisbach_elbow(math.pi)), 0.9457+2.047, places=12)

	def test_straight_tube_has_no_bend_loss(self):
		self.assertEqual(self.chain(64, 3.0), 0.0)

	def test_sharp_kink_costs_one_elbow_whatever_the_band_size(self):
		from air_chain import weisbach_elbow
		zeta = float(weisbach_elbow(0.5*math.pi))
		for n in (32, 64, 128):
			total = self.chain(n, 3.0, turn_at=1.5+1e-6)
			self.assertLess(abs(total-zeta)/zeta, 0.12, n)

	def test_gentle_bend_costs_much_less_than_a_mitre(self):
		gentle = self.chain(128, 3.0, radius=4*self.D)
		sharp = self.chain(128, 3.0, turn_at=1.5+1e-6)
		self.assertLess(gentle, 0.25*sharp)
		self.assertGreater(gentle, 0.0)

	def test_branch_window_follows_its_own_branch(self):
		from air_chain import BendWindows
		# Trunk 0-1-2-3-4 (vertical), branch 2-5-6 (horizontal). The trunk throat 1->2
		# must look downstream along the trunk (no turn), not into the branch.
		eu, ev = np.array([0, 1, 2, 3, 2, 5]), np.array([1, 2, 3, 4, 5, 6])
		axes = np.array([[0, 1, 0]]*5+[[1, 0, 0]]*2, dtype=float)
		w = BendWindows(eu, ev, axes, np.full(6, 0.2), 1.0)
		phi, share = w.turns(axes, np.full(6, 0.1))
		self.assertAlmostEqual(phi[1], 0.0)
		self.assertAlmostEqual(phi[3], 0.0)
		self.assertAlmostEqual(phi[4], 0.5*math.pi)  # junction into the branch turns 90 deg

	def test_chain_uses_bend_loss_and_none_restores(self):
		x, faces = cylinder(columns=16, rows=25, radius=0.15, height=3.0)
		layout = TubeLayout(16, 25, faces, bands=8)
		g = layout.measure(x)
		for mode, expect in (('weisbach', True), ('none', False)):
			params = ChainParams(); params.bend_loss = mode
			chain = AirChain(params, g)
			bent = dict(g); axes = np.array(g['band_axes'], dtype=float).copy()
			axes[4:] = [1.0, 0.0, 0.0]  # 90 deg kink between bands 3 and 4
			bent['band_axes'] = axes
			K = chain.bend_coefficients(bent, np.asarray(g['throat_spacing'], dtype=float))
			self.assertEqual(bool(K.sum() > 0.5), expect, mode)


class FanRamp(unittest.TestCase):
	def test_affinity_scaling_and_ramp_profile(self):
		from air_chain import fan_speed, fan_mass_flow_smooth
		P = ChainParams.from_dict({'p_fan_max': 400.0, 'Q_fan_max': 0.3, 'fan_ramp_s': 2.0, 'fan_speed_start': 0.5})
		for p in (0.0, 50.0, 90.0):  # shutoff 0.25 x 400 = 100 Pa at half speed
			self.assertAlmostEqual(fan_mass_flow(P, p, 0.5), 0.5*fan_mass_flow(P, 4*p))
			self.assertAlmostEqual(fan_mass_flow_smooth(P, p, 0.5), 0.5*fan_mass_flow_smooth(P, 4*p))
		self.assertEqual(fan_mass_flow(P, 101.0, 0.5), 0.0)
		self.assertEqual(fan_mass_flow(P, 10.0, 0.0), 0.0)
		self.assertAlmostEqual(fan_speed(P, 0.0), 0.5)
		self.assertAlmostEqual(fan_speed(P, 1.0), 0.75)  # smoothstep midpoint
		self.assertAlmostEqual(fan_speed(P, 2.0), 1.0)
		self.assertAlmostEqual(fan_speed(P, 9.0), 1.0)
		self.assertAlmostEqual(fan_speed(ChainParams(), 0.0), 1.0)

	def test_ramped_tube_reaches_the_full_speed_state(self):
		x, faces = cylinder()
		layout = TubeLayout(16, 25, faces, bands=6)
		g = layout.measure(x)
		full = AirChain(ChainParams(integrator='implicit', p_fan_max=200.0, Q_fan_max=0.5), g)
		ramp = AirChain(ChainParams(integrator='implicit', p_fan_max=200.0, Q_fan_max=0.5, fan_ramp_s=0.5, fan_speed_start=0.2), g)
		early = None
		for k in range(480):
			a, b = full.step(g, 1/240), ramp.step(g, 1/240)
			if k == 10:
				early = (a['gauge_pressures_pa'][0], b['gauge_pressures_pa'][0])
		self.assertLess(early[1], 0.5*early[0])  # slow start: far below the impulsive start
		self.assertAlmostEqual(b['fan_speed'], 1.0)
		self.assertLess(abs(a['gauge_pressures_pa'][0]-b['gauge_pressures_pa'][0]), 1e-3*abs(a['gauge_pressures_pa'][0])+1e-3)
		self.assertLess(abs(b['mass_balance_error_kg']), 1e-12*b['air_mass_kg'])


class WallFlowAndPreflow(unittest.TestCase):
	def _adapter(self, config, tmp):
		x, faces = cylinder(columns=8, rows=9, height=1.0)
		fake = types.ModuleType('JGSL')
		fake.surface_positions = lambda X: [list(p) for p in X]
		sys.modules['JGSL'] = fake
		from air_chain_adapter import AirChainAdapter
		class Sim:
			pass
		sim = Sim()
		sim.X = x.tolist()
		sim.bodyForce = [0.0]*(3*len(sim.X))
		mesh = Path(tmp)/'tube.obj'
		mesh.write_text(''.join(f'f {a+1} {b+1} {c+1}\n' for a, b, c in faces))
		return sim, AirChainAdapter(sim, mesh, 8, 9, config=config)

	def test_preflow_starts_from_steady_flow(self):
		with tempfile.TemporaryDirectory() as tmp:
			_, cold = self._adapter({'bands': 4, 'p_fan_max': 300.0, 'Q_fan_max': 0.05, 'integrator': 'implicit'}, tmp)
			_, warm = self._adapter({'bands': 4, 'p_fan_max': 300.0, 'Q_fan_max': 0.05, 'integrator': 'implicit', 'preflow_s': 0.5}, tmp)
		self.assertEqual(warm.chain.time, 0.0)
		self.assertEqual(warm.chain.mass_in_total, 0.0)
		self.assertTrue(np.all(cold.chain.Q == 0))
		q = warm.chain.Q
		self.assertTrue(np.all(q > 0))
		self.assertLess(np.ptp(q)/q.mean(), 1e-3)  # steady: the same flow through every ring

	def test_wall_shear_traction_is_the_darcy_drop(self):
		config = {'bands': 4, 'p_fan_max': 300.0, 'Q_fan_max': 0.05, 'integrator': 'implicit',
			'preflow_s': 0.5, 'wall_flow_loads': {'static_pressure': False, 'wall_shear': True}}
		with tempfile.TemporaryDirectory() as tmp:
			sim, adapter = self._adapter(config, tmp)
			seen = {}
			def mechanics(dt):
				seen['loads'] = np.array(sim.bodyForce, dtype=float).reshape(-1, 3)
				seen['x'] = np.array(sim.X, dtype=float)
			adapter.advance(1/240, mechanics)
			adapter.advance(1/240, mechanics)
		record = adapter.records[-1]
		applied = seen['loads']-adapter.layout.pressure_loads(seen['x'], record['gauge_pressures_pa'])
		g = adapter.layout.measure(seen['x'])
		section = adapter.chain.rest_sections
		q = np.array(record['wall_flow']['dynamic_pressure_pa'])
		expected = (adapter.params.friction_factor/4*q*2*np.sqrt(math.pi*np.asarray(g['volumes'])/np.asarray(g['band_lengths']))*np.asarray(g['band_lengths'])).sum()
		axis = np.asarray(g['band_axes'])[0]
		self.assertGreater(expected, 0)
		self.assertAlmostEqual(float(applied.sum(axis=0)@axis), expected, delta=1e-6*expected)
		self.assertLess(np.linalg.norm(applied.sum(axis=0)-expected*axis), 1e-6*expected)

	def test_static_pressure_needs_network_coupling(self):
		with tempfile.TemporaryDirectory() as tmp:
			with self.assertRaises(ValueError):
				self._adapter({'bands': 4, 'wall_flow_loads': True}, tmp)


class FanNoise(unittest.TestCase):
	def test_fluctuation_statistics_and_determinism(self):
		from air_chain import fan_speed
		P = ChainParams.from_dict({'fan_noise_rms': 0.03, 'fan_noise_time_s': 0.5, 'fan_noise_seed': 3})
		t = np.arange(0, 400, 0.01)
		n = np.array([fan_speed(P, x) for x in t])
		self.assertAlmostEqual(n.mean(), 1.0, delta=0.005)
		self.assertAlmostEqual(n.std(), 0.03, delta=0.006)
		x = n-n.mean()
		lag = int(0.5/0.01)  # Lorentzian -> autocorrelation ~exp(-1) at tau
		r = float((x[:-lag]*x[lag:]).mean()/(x*x).mean())
		self.assertGreater(r, 0.2); self.assertLess(r, 0.55)
		self.assertEqual(fan_speed(P, 1.234), fan_speed(P, 1.234))
		self.assertEqual(fan_speed(ChainParams(), 5.0), 1.0)


class JetWander(unittest.TestCase):
	def test_outlet_directions_tilt_by_the_configured_angle(self):
		x, faces = cylinder(columns=8, rows=9, height=1.0)
		fake = types.ModuleType('JGSL')
		fake.surface_positions = lambda X: [list(p) for p in X]
		sys.modules['JGSL'] = fake
		from air_chain_adapter import AirChainAdapter
		class Sim:
			pass
		sim = Sim(); sim.X = x.tolist(); sim.bodyForce = [0.0]*(3*len(sim.X))
		with tempfile.TemporaryDirectory() as tmp:
			mesh = Path(tmp)/'tube.obj'
			mesh.write_text(''.join(f'f {a+1} {b+1} {c+1}\n' for a, b, c in faces))
			adapter = AirChainAdapter(sim, mesh, 8, 9, config={'bands': 4, 'momentum_flux': {'jet_wander_deg': 5.0, 'jet_wander_time_s': 0.3}})
		g = adapter.layout.measure(np.asarray(sim.X, dtype=float))
		key = 'outlet_directions' if 'edge_directions' in g else 'flow_directions'
		d0 = np.asarray(g[key], dtype=float)[-1]
		angles = []
		for t in np.arange(0, 60, 0.05):
			adapter.chain.time = t
			d = np.asarray(adapter._wander_outlets(g)[key], dtype=float)[-1]
			angles.append(math.degrees(math.acos(min(1.0, abs(float(d@d0)/np.linalg.norm(d0))))))
		angles = np.array(angles)
		# two lateral axes with 5 deg rms each -> rms tilt ~ 5*sqrt(2)
		self.assertAlmostEqual(math.sqrt((angles**2).mean()), 5*math.sqrt(2), delta=1.5)
		adapter.chain.time = 1.0
		a = np.asarray(adapter._wander_outlets(g)[key], dtype=float)[-1]
		b = np.asarray(adapter._wander_outlets(g)[key], dtype=float)[-1]
		np.testing.assert_array_equal(a, b)


if __name__ == '__main__':
	unittest.main(verbosity=2)
