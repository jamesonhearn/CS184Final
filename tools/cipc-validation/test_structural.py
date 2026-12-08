"""Backend structural checks. Run with the built WSL C-IPC interpreter."""
from dataclasses import replace
import json
import math
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

from geometry import generate, write_obj
from material import constitutive_from_profile, exclude_fixed_obstacle_gravity, from_profile, initialize


ROOT = Path(__file__).resolve().parent
UPSTREAM = Path(os.environ.get("CIPC_UPSTREAM", ROOT.parent.parent / "out" / "cipc" / "upstream"))
REPORT = os.environ.get("CIPC_CHECK_REPORT")


def strip(nx, ny, length=0.1, width=0.02):
	vertices = [(length * i / nx, width * j / ny, 0)
				for i in range(nx + 1) for j in range(ny + 1)]
	faces = []
	for i in range(nx):
		for j in range(ny):
			a = i * (ny + 1) + j
			b, c = a + ny + 1, a + 1
			faces.extend(((a, b, c), (b, b + 1, c)))
	return vertices, faces


def positions(sim, folder, frame=0):
	sim.write(frame)
	return [tuple(float(value) for value in line.split()[1:4])
			for line in (folder / f"shell{frame}.obj").read_text().splitlines()
			if line.startswith("v ")]


class StructuralTests(unittest.TestCase):
	records = []

	@classmethod
	def setUpClass(cls):
		if sys.platform != "linux":
			raise unittest.SkipTest("C-IPC .so requires the WSL/Linux interpreter")
		if not list((UPSTREAM / "build").glob("JGSL*.so")):
			raise unittest.SkipTest(f"C-IPC build missing at {UPSTREAM}; build the documented backend")
		sys.path[:0] = [str(UPSTREAM / "build"), str(UPSTREAM / "Python")]
		import numpy as np
		from Drivers.FEMDiscreteShellBase import FEMDiscreteShellBase
		from JGSL import Vector3d, Vector4i
		cls.np, cls.driver = np, FEMDiscreteShellBase
		cls.vector, cls.indices = Vector3d, Vector4i
		cls.materials = [
			from_profile(json.loads((ROOT / "profiles" / name).read_text()))
			for name in ("fabric-10-open-v1.json", "cros-095-022-v1.json")
		]

	@classmethod
	def tearDownClass(cls):
		if REPORT:
			path = Path(REPORT)
			path.parent.mkdir(parents=True, exist_ok=True)
			result = cls.result
			path.write_text(json.dumps({
				"scope": "numerical structural verification; no physical calibration",
				"overall": "PASS" if result.wasSuccessful() and not result.skipped else "FAIL",
				"runner_tests": result.testsRun, "failures": len(result.failures),
				"errors": len(result.errors), "skipped": len(result.skipped),
				"backend": str(UPSTREAM), "checks": cls.records,
			}, indent=2))

	def setUp(self):
		self.__class__.result = self._outcome.result
		self.temp = tempfile.TemporaryDirectory()
		self.folder = Path(self.temp.name)
		self.original_cwd = Path.cwd()
		os.chdir(self.folder)
		self.counter = 0
		(self.folder / "output").mkdir()

	def tearDown(self):
		os.chdir(self.original_cwd)
		self.temp.cleanup()

	def make_sim(self, vertices, faces, material, *, fixed=(), gravity=False,
				 contact=False, dt=1 / 240, activation=None, strain_limit=None):
		self.counter += 1
		folder = self.folder / str(self.counter)
		folder.mkdir()
		mesh = folder / "rest.obj"
		write_obj(mesh, vertices, faces)
		stdout, argv = sys.stdout, sys.argv
		sys.argv = ["structural-check"]
		try:
			sim = self.driver("double", 3)
		finally:
			# The test runner owns output capture; do not stack upstream loggers.
			logger = sys.stdout
			sys.stdout, sys.argv = stdout, argv
			if logger is not stdout:
				logger.log.close()
		sim.output_folder = str(folder) + os.sep
		sim.dt = dt
		sim.PNTol = 1e-4
		sim.add_shell_3D(str(mesh), self.vector(0, 0, 0), self.vector(0, 0, 0),
						self.vector(0, 1, 0), 0)
		for index in fixed:
			sim.set_DBC_with_range(
				self.vector(-0.1, -0.1, -0.1), self.vector(1.1, 1.1, 1.1),
				self.vector(0, 0, 0), self.vector(0, 0, 0), self.vector(0, 1, 0),
				0, self.indices(index, 0, index + 1, -1))
		initialize(sim, material, gravity=gravity, contact=contact, activation_distance=activation,
			strain_limit=strain_limit)
		return sim, folder

	def load_positions(self, sim, folder, vertices, faces):
		mesh = folder / "deformed.obj"
		write_obj(mesh, vertices, faces)
		sim.load_frame(str(mesh))

	def check_state(self, sim, folder):
		points = self.np.asarray(positions(sim, folder))
		self.assertTrue(self.np.isfinite(points).all())
		residual = (folder / "residual.txt").read_text().splitlines()[-1].split()
		self.assertTrue(all(math.isfinite(float(value)) for value in residual))
		self.assertLess(float(residual[-1]), max(1e-6, sim.PNTol * 1.01))
		return points

	def record(self, check, material, *, strain_limit=None, **values):
		self.records.append({"check": check, "material": material.metadata(strain_limit), **values})

	def test_assembled_mass_and_independent_mapping(self):
		profile = json.loads((ROOT / "profiles" / "fabric-10-open-v1.json").read_text())
		vertices, faces, geometry = generate(profile, 8, 12)
		for original in self.materials:
			for material in (original, replace(original, reference_thickness_m=0.0002,
											  contact_thickness_m=0.00005)):
				with self.subTest(material=material):
					sim, folder = self.make_sim(vertices, faces, material, gravity=True)
					mass = sum(sim.massMatrix[3 * i, 3 * i] for i in range(len(vertices)))
					expected = geometry["surface_area_m2"] * material.surface_density_kg_m2
					self.assertAlmostEqual(mass / expected, 1, delta=1e-6)
					total_force = sum(sim.bodyForce[3 * i + 1] for i in range(len(vertices)))
					self.assertAlmostEqual(total_force / (-9.80665 * mass), 1, delta=1e-6)
					self.record("assembled-mass", material, mass_kg=mass, expected_mass_kg=expected,
								gravity_force_n=total_force)

	def test_extension_and_lateral_contraction(self):
		nx, ny, length, width = 20, 4, 0.1, 0.02
		vertices, faces = strip(nx, ny, length, width)
		for material in self.materials:
			for strain in (0.0005, 0.001, 0.002):
				for axis in (0, 1):
					with self.subTest(C=material.membrane_stiffness_n_m, strain=strain, axis=axis):
						rest = vertices if axis == 0 else [(y, x, z) for x, y, z in vertices]
						sim, folder = self.make_sim(rest, faces, material, fixed=range(ny + 1))
						sim.staticSolve = True
						sim.PNTol = 1e-8
						for j in range(ny + 1):
							index = nx * (ny + 1) + j
							force = material.membrane_stiffness_n_m * strain * width / ny
							sim.bodyForce[3 * index + axis] = force * (0.5 if j in (0, ny) else 1)
						sim.advance_one_time_step(sim.dt)
						points = self.check_state(sim, folder)
						start = 3 * nx // 4
						near = points[start * (ny + 1):(start + 1) * (ny + 1), axis].mean()
						far = points[nx * (ny + 1):, axis].mean()
						measured = (far - near) / (length * (nx - start) / nx) - 1
						measured_width = abs(points[-1, 1 - axis] - points[-ny - 1, 1 - axis])
						lateral = measured_width / width - 1
						self.assertAlmostEqual(measured / strain, 1, delta=0.02)
						self.assertAlmostEqual(lateral / strain, -material.poisson, delta=0.02)
						self.assertEqual(sim.kappa_s[0], 0)
						self.record("extension", material, direction=axis, applied_strain=strain,
									measured_strain=measured, lateral_strain=lateral)

	def measured_energy(self, sim, folder, deformed, faces):
		sim.PNTol = 1e-4
		self.load_positions(sim, folder, deformed, faces)
		initial_points = self.np.asarray(positions(sim, folder, -1))
		sim.advance_one_time_step(sim.dt)
		points = self.check_state(sim, folder)
		self.assertLess(float(self.np.max(self.np.abs(points - initial_points))), 1e-7)
		row = (folder / "residual.txt").read_text().splitlines()[-1].split()
		return float(row[3]) / sim.dt ** 2

	def test_shear_energy(self):
		vertices, faces = strip(10, 2)
		for material in self.materials:
			for shear in (0.001, 0.002):
				with self.subTest(C=material.membrane_stiffness_n_m, shear=shear):
					sim, folder = self.make_sim(vertices, faces, material, dt=1e-7)
					deformed = [(x + shear * y, y, z) for x, y, z in vertices]
					energy = self.measured_energy(sim, folder, deformed, faces)
					expected = 0.5 * material.membrane_stiffness_n_m / (
						2 * (1 + material.poisson)) * shear ** 2 * 0.1 * 0.02
					self.assertAlmostEqual(energy / expected, 1, delta=0.02)
					self.record("shear-energy", material, shear=shear, energy_j=energy,
								expected_energy_j=expected, frozen_shape_dt_s=sim.dt)

	def test_compressive_membrane_energy(self):
		vertices, faces = strip(10, 2)
		strain = -0.001
		for material in self.materials:
			with self.subTest(C=material.membrane_stiffness_n_m):
				sim, folder = self.make_sim(vertices, faces, material, dt=1e-7)
				deformed = [(x * (1 + strain), y, z) for x, y, z in vertices]
				energy = self.measured_energy(sim, folder, deformed, faces)
				expected = 0.5 * material.membrane_stiffness_n_m / (
					1 - material.poisson ** 2) * strain ** 2 * 0.1 * 0.02
				self.assertAlmostEqual(energy / expected, 1, delta=0.02)
				self.assertEqual(sim.kappa_s[0], 0)
				self.record("compression-energy", material, axial_strain=strain,
							energy_j=energy, expected_energy_j=expected,
							interpretation="elastic membrane resists compression; not tension-field relaxation")

	def test_native_coupled_barrier_energy_and_force(self):
		from JGSL import Vector2d
		vertices, faces = strip(10, 2)
		material = replace(self.materials[0], membrane_stiffness_n_m=2.61078, poisson=0.243)
		limit, surface, area = 1.0608, 0.318, 0.002

		def barrier_energy(strain, thickness):
			value = replace(material, reference_thickness_m=thickness)
			energies = []
			for enabled in (False, True):
				sim, folder = self.make_sim(vertices, faces, value, dt=1e-8)
				if enabled:
					sim.kappa_s = Vector2d(surface / thickness, 0)
					sim.s = Vector2d(limit, 0)
				energy = self.measured_energy(sim, folder,
					[(x * (1 + strain), y, z) for x, y, z in vertices], faces)
				energies.append(energy)
				self.assertFalse(sim.split)
				if enabled:
					self.record("native-upper-barrier", value, axial_strain=strain,
						limit=limit, activation=sim.sHat[0],
						initial_surface_coefficient_n_m=surface,
						final_surface_coefficient_n_m=sim.kappa_s[0] * thickness,
						total_energy_j=energy)
			return energies[1] - energies[0]

		for strain in (0.001, 0.01, 0.03, 0.05):
			z = strain / (limit - 1)
			expected = surface * area * (-z * z * math.log1p(-z))
			for thickness in (0.00005, 0.0001, 0.0002):
				with self.subTest(strain=strain, thickness=thickness):
					energy = barrier_energy(strain, thickness)
					self.assertAlmostEqual(energy / expected, 1, delta=0.02)
		strain, increment = 0.03, 1e-5
		measured_force = (barrier_energy(strain + increment, 0.0001) -
			barrier_energy(strain - increment, 0.0001)) / (2 * increment * area)
		z = strain / (limit - 1)
		expected_force = surface / (limit - 1) * (
			-2 * z * math.log1p(-z) + z * z / (1 - z))
		self.assertAlmostEqual(measured_force / expected_force, 1, delta=0.02)
		self.record("native-barrier-force", material, axial_strain=strain,
			measured_force_n_m=measured_force, expected_force_n_m=expected_force)

	def test_native_anisotropic_material_frame_audit(self):
		vertices, faces = strip(4, 2)
		material = replace(self.materials[0], reference_thickness_m=0.00018,
			membrane_stiffness_n_m=193.68, poisson=0, surface_density_kg_m2=0.018648)
		for kind, deformation in (
			("axis-0-tension", lambda x, y, z: (1.001*x, y, z)),
			("axis-1-tension", lambda x, y, z: (x, 1.001*y, z)),
			("axis-0-compression", lambda x, y, z: (0.999*x, y, z)),
			("axis-1-compression", lambda x, y, z: (x, 0.999*y, z)),
			("shear", lambda x, y, z: (x + 0.001*y, y, z)),
			("biaxial", lambda x, y, z: (1.001*x, 1.001*y, z)),
		):
			energies = []
			for variant in ("original", "rigid-rotation", "cyclic-face-order"):
				rest = vertices
				current = [deformation(*point) for point in vertices]
				topology = faces
				if variant == "rigid-rotation":
					rest = [(-y, x, z) for x, y, z in rest]
					current = [(-y, x, z) for x, y, z in current]
				elif variant == "cyclic-face-order":
					topology = [(b, c, a) for a, b, c in faces]
				rest = [(x, z, y) for x, y, z in rest]
				current = [(x, z, y) for x, y, z in current]
				sim, folder = self.make_sim(rest, topology, material, dt=1e-9)
				sim.fiberStiffMult = sim.cloth_weftWarpMult[0] * 0.01
				sim.inextLimit = sim.cloth_inextLimit[0]
				energy = self.measured_energy(sim, folder, current, topology)
				self.assertGreater(energy, 0)
				self.assertTrue(math.isfinite(energy))
				energies.append(energy)
			self.record("anisotropic-frame-audit", material, deformation=kind,
				variants=["original", "rigid-rotation", "cyclic-face-order"],
				energies_j=energies, relative_to_original=[value/energies[0] for value in energies],
				preset="native cotton; fiber coefficient multiplier 0.01",
				selection="not selected for tube; explicit wrapped material-coordinate mapping unverified")

	def test_cloth_combined_shear_compression_and_bending(self):
		from geometry import stretch_range
		profile = json.loads((ROOT / "profiles" / "fabric-10-woven-v2.json").read_text())
		material, law = from_profile(profile), constitutive_from_profile(profile)
		vertices, faces = strip(10, 2)
		mu = material.membrane_stiffness_n_m / (2 * (1 + material.poisson))
		lam = material.membrane_stiffness_n_m * material.poisson / (1 - material.poisson**2)
		for kind, deformed in (
			("compression", [(0.97*x, y, z) for x, y, z in vertices]),
			("tension", [(1.03*x, y, z) for x, y, z in vertices]),
			("shear", [(x + 0.01*y, y, z) for x, y, z in vertices]),
		):
			sim, folder = self.make_sim(vertices, faces, material, dt=1e-8, strain_limit=law)
			energy = self.measured_energy(sim, folder, deformed, faces)
			first, second = stretch_range(vertices, deformed, faces)
			log_j = math.log(first*second)
			base = mu/2 * (first*first + second*second - 2) - mu*log_j + lam/2*log_j**2
			barrier = law.energy_density(first) + law.energy_density(second)
			expected = (base + barrier) * 0.002
			self.assertAlmostEqual(energy / expected, 1, delta=0.02)
			self.record("cloth-combined-energy", material, strain_limit=law, deformation=kind,
				energy_j=energy, expected_energy_j=expected,
				base_energy_j=base*0.002, barrier_energy_j=barrier*0.002,
				strain_limiting=profile["strain_limiting"])
		vertices, faces = strip(40, 8)
		angle_step = 2 * math.asin(0.1 / 40 / 2)
		deformed = [(math.sin(round(x / 0.1 * 40) * angle_step), y,
			1-math.cos(round(x / 0.1 * 40) * angle_step)) for x, y, z in vertices]
		for thickness in (0.00005, 0.0001, 0.0002):
			value = replace(material, reference_thickness_m=thickness)
			sim, folder = self.make_sim(vertices, faces, value, dt=1e-7, strain_limit=law)
			mass = sum(sim.massMatrix[3*i, 3*i] for i in range(len(vertices)))
			self.assertAlmostEqual(mass / (value.surface_density_kg_m2 * 0.002), 1, delta=1e-6)
			energy = self.measured_energy(sim, folder, deformed, faces)
			expected = 0.5 * value.bending_rigidity_n_m * 0.002
			self.assertAlmostEqual(energy / expected, 1, delta=0.05)
			self.record("cloth-bending-energy", value, strain_limit=law,
				energy_j=energy, expected_energy_j=expected, assembled_mass_kg=mass)

	def test_cloth_freely_bending_compression(self):
		from geometry import stretch_range
		profile = json.loads((ROOT / "profiles" / "fabric-10-woven-v2.json").read_text())
		material, law = from_profile(profile), constitutive_from_profile(profile)
		vertices, faces = strip(20, 4)
		sim, folder = self.make_sim(vertices, faces, material, fixed=range(5),
			dt=1 / 960, strain_limit=law)
		initial = [(x, y, 0.0001*math.sin(math.pi*x/0.2)) for x, y, z in vertices]
		self.load_positions(sim, folder, initial, faces)
		for j in range(5):
			sim.bodyForce[3*(20*5+j)] = -0.0001/4 * (0.5 if j in (0, 4) else 1)
		for _ in range(96):
			sim.advance_one_time_step(sim.dt)
		points = self.check_state(sim, folder)
		tip_bend = float(self.np.abs(points[-5:, 2]).mean())
		self.assertGreater(tip_bend, 0.00011)
		self.assertLess(float(points[-5:, 0].mean()), 0.1)
		minimum, maximum = stretch_range(vertices, points, faces)
		self.assertLess(maximum, law.limit)
		self.record("cloth-free-bending-compression", material, strain_limit=law, duration_s=0.1,
			tip_lateral_deflection_m=tip_bend, initial_tip_deflection_m=0.0001,
			minimum_principal_stretch=minimum, maximum_principal_stretch=maximum)

	def test_cloth_near_bound_adaptation_observation(self):
		profile = json.loads((ROOT / "profiles" / "fabric-10-woven-v2.json").read_text())
		original, law = from_profile(profile), constitutive_from_profile(profile)
		vertices, faces = strip(4, 2)
		stretch = law.limit - 1e-6
		deformed = [(x*stretch, y, z) for x, y, z in vertices]
		reference_energies = None
		for thickness in (0.00005, 0.0001, 0.0002):
			material = replace(original, reference_thickness_m=thickness)
			sim, folder = self.make_sim(vertices, faces, material, dt=1e-12, strain_limit=law)
			coefficients, energies = [sim.kappa_s[0]], []
			for _ in range(7):
				energy = self.measured_energy(sim, folder, deformed, faces)
				self.assertGreater(energy, 0)
				energies.append(energy)
				coefficients.append(sim.kappa_s[0])
			self.assertTrue(all(first <= second for first, second in zip(coefficients, coefficients[1:])))
			if reference_energies is not None:
				for first, second in zip(reference_energies, energies):
					self.assertAlmostEqual(first/second, 1, delta=0.02)
			reference_energies = energies
			self.record("cloth-near-bound-adaptation", material, strain_limit=law, imposed_stretch=stretch,
				coefficient_history_pa=coefficients,
				native_volume_thickness_m=sim.shell_thickness,
				surface_coefficient_history_n_m=[value*sim.shell_thickness for value in coefficients],
				energy_history_j=energies,
				adaptation_observed=coefficients[0] != coefficients[-1],
				scope="frozen near-bound coupon; native accepted-step stiffness observations")

	def test_cloth_folded_self_contact_release(self):
		from test_gravity import self_contact
		from geometry import stretch_range
		profile = json.loads((ROOT / "profiles" / "fabric-10-woven-v2.json").read_text())
		material, law = from_profile(profile), constitutive_from_profile(profile)
		nx, ny, segment, arm, arc = 56, 4, 0.004, 24, 8
		vertices, faces = strip(nx, ny, nx*segment, ny*segment)
		rest = [(x, 0, y) for x, y, z in vertices]
		radius = segment / (2*math.sin(math.pi/(2*arc)))
		folded = []
		for i in range(nx+1):
			if i <= arm:
				x, y = i*segment, 0
			elif i <= arm+arc:
				angle = (i-arm)*math.pi/arc
				x, y = arm*segment + radius*math.sin(angle), radius*(1-math.cos(angle))
			else:
				x, y = arm*segment - (i-arm-arc)*segment, 2*radius
			folded.extend((x, y, j*segment) for j in range(ny+1))
		fixed_count = (arm+1)*(ny+1)
		gaps = []
		for activation in (0.0001, 0.000025, 0.000003125):
			sim, folder = self.make_sim(rest, faces, material, fixed=range(fixed_count),
				gravity=True, contact=True, dt=1/960, strain_limit=law, activation=activation)
			self.load_positions(sim, folder, folded, faces)
			first_contact, minimum_gap = None, math.inf
			for step in range(128):
				sim.advance_one_time_step(sim.dt)
				if (step+1) % 8:
					continue
				points = self.check_state(sim, folder)
				self.assertLess(float(self.np.max(self.np.abs(points[:fixed_count] -
					self.np.asarray(folded[:fixed_count])))), 1e-8)
				gap, pairs = self_contact(points, faces, material.contact_thickness_m+activation+2e-5)
				if gap is not None:
					minimum_gap = min(minimum_gap, gap)
					self.assertGreaterEqual(gap, material.contact_thickness_m - 1e-5)
					if gap <= material.contact_thickness_m+activation+1e-5 and first_contact is None:
						first_contact = (step+1)*sim.dt
				_, maximum = stretch_range(rest, points, faces)
				self.assertLess(maximum, law.limit + 0.001)
			self.assertIsNotNone(first_contact, "folded release did not exercise self-contact")
			gaps.append(minimum_gap)
			self.record("cloth-folded-self-contact-release", material, strain_limit=law, duration_s=128*sim.dt,
				first_sampled_contact_time_s=first_contact, minimum_sampled_gap_m=minimum_gap,
				sampling_interval_s=8*sim.dt, physical_contact_thickness_m=material.contact_thickness_m,
				contact_activation_m=activation,
				scope="one connected isometrically folded strip; lower arm clamped; Earth gravity; no floor")
		self.assertLess(abs(gaps[-1]/material.contact_thickness_m-1), 0.05)

	def test_bending_energy_and_refinement(self):
		for material in self.materials:
			errors = []
			for nx in (10, 20, 40):
				ny, length, width, curvature = nx // 5, 0.1, 0.02, 1.0
				vertices, faces = strip(nx, ny, length, width)
				sim, folder = self.make_sim(vertices, faces, material, dt=1e-6)
				angle_step = 2 * math.asin(curvature * length / nx / 2)
				deformed = [(math.sin(round(x / length * nx) * angle_step) / curvature,
							 y, (1 - math.cos(round(x / length * nx) * angle_step)) / curvature)
							for x, y, z in vertices]
				energy = self.measured_energy(sim, folder, deformed, faces)
				expected = 0.5 * material.bending_rigidity_n_m * curvature ** 2 * length * width
				error = abs(energy / expected - 1)
				errors.append(error)
				self.record("bending-energy", material, axial_intervals=nx, energy_j=energy,
							expected_energy_j=expected, relative_error=error)
			self.assertLess(errors[-1], 0.05)
			self.assertLess(errors[-1], errors[0])

	def drape(self, material, nx, dt):
		ny = nx // 5
		vertices, faces = strip(nx, ny)
		rest = [(x, 0, y) for x, y, z in vertices]
		fixed = range(ny + 1)
		sim, folder = self.make_sim(rest, faces, material, fixed=fixed, gravity=True, dt=dt)
		count = round((1 / 30) / dt)
		for _ in range(count):
			sim.advance_one_time_step(dt)
		points = self.check_state(sim, folder)
		self.assertLess(float(points[-ny - 1:, 1].mean()), 0)
		self.assertLess(float(self.np.max(self.np.abs(points[:ny + 1] - self.np.asarray(rest[:ny + 1])))), 1e-8)
		deflection = -float(points[-ny - 1:, 1].mean())
		self.record("gravity-drape", material, axial_intervals=nx, dt_s=dt,
					duration_s=count * dt, tip_deflection_m=deflection,
					pn_iterations=sim.PNIterCount)
		return deflection

	def test_gravity_drape_and_refinement(self):
		for material in self.materials:
			with self.subTest(C=material.membrane_stiffness_n_m):
				time_values = [self.drape(material, 20, dt) for dt in (1 / 240, 1 / 480, 1 / 960)]
				self.assertLess(abs(time_values[-1] / time_values[-2] - 1), 0.05)
				mesh_values = [self.drape(material, nx, 1 / 960) for nx in (10, 40)]
				self.assertLess(abs(mesh_values[-1] / time_values[-1] - 1), 0.05)

	def test_contact_and_fixed_obstacle_mass(self):
		for material in self.materials:
			gaps = []
			for activation in (0.0001, 0.000025, 0.00000625, 0.000003125):
				with self.subTest(C=material.membrane_stiffness_n_m, activation=activation):
					vertices, faces = strip(2, 2, 0.02, 0.02)
					rest = [(x, 0.003, y) for x, y, z in vertices]
					obstacle = [(-0.01, 0, -0.01), (0.03, 0, -0.01),
								(0.03, 0, 0.03), (-0.01, 0, 0.03)]
					n = len(rest)
					all_faces = faces + [(n, n + 2, n + 1), (n, n + 3, n + 2)]
					sim, folder = self.make_sim(rest + obstacle, all_faces, material,
						fixed=range(n, n + 4), gravity=True, contact=True, dt=1 / 960,
						activation=activation)
					exclude_fixed_obstacle_gravity(sim, range(n, n + 4))
					mass = sum(sim.massMatrix[3 * i, 3 * i] for i in range(n))
					self.assertAlmostEqual(mass / (0.02 ** 2 * material.surface_density_kg_m2), 1, delta=1e-6)
					self.assertTrue(all(sim.bodyForce[3 * i + axis] == 0
										for i in range(n, n + 4) for axis in range(3)))
					for _ in range(48):
						sim.advance_one_time_step(sim.dt)
					points = self.check_state(sim, folder)
					self.assertLess(float(self.np.max(self.np.abs(points[n:] - self.np.asarray(obstacle)))), 1e-8)
					gap = float(points[:n, 1].min())
					gaps.append(gap)
					self.assertGreaterEqual(gap, material.contact_thickness_m * (1 - 1e-6))
					self.assertLess(gap, 0.003)
					self.record("contact", material, activation_m=activation,
								minimum_midsurface_gap_m=gap, assembled_fabric_mass_kg=mass)
			self.assertLess(abs(gaps[-1] / material.contact_thickness_m - 1), 0.05)
			self.assertLess(abs(gaps[-1] / gaps[-2] - 1), 0.05)

	def test_reference_driver_diagnostics_and_clock(self):
		for profile, floor in (("fabric-10-open-v1.json", True), ("cros-095-022-v1.json", False),
							  ("fabric-10-woven-v2.json", True)):
			with self.subTest(profile=profile):
				output = self.folder / profile
				command = [
					sys.executable, str(ROOT / "tube.py"), "--upstream", str(UPSTREAM),
					"--profile", str(ROOT / "profiles" / profile), "--output", str(output),
					"--columns", "8", "--rows", "12", "--frames", "1", "--dt", "0.007",
				]
				if floor:
					command.append("--floor")
				if "woven" in profile:
					command.extend(("--pn-tolerance", "0.001"))
				result = subprocess.run(command, capture_output=True, text=True, timeout=60)
				self.assertEqual(result.returncode, 0, result.stderr)
				metadata = json.loads((output / "metadata.json").read_text())
				diagnostics = json.loads((output / "diagnostics.json").read_text())
				self.assertEqual(metadata["mode"], "reference")
				self.assertEqual(metadata["floor"], floor)
				self.assertAlmostEqual(metadata["extension_barrier_coefficient"],
					1000 if "woven" in profile else 0)
				self.assertAlmostEqual(diagnostics["accepted_time_s"], 1 / 30)
				self.assertAlmostEqual(metadata["native_integrated_time_s"], 1 / 30)
				self.assertEqual(metadata["solver_pn_tolerance"], 0.001 if "woven" in profile else 0.0001)
				self.assertAlmostEqual(diagnostics["fabric_mass_kg"] /
									  diagnostics["expected_fabric_mass_kg"], 1, delta=1e-6)
				self.assertTrue(all(frame["cuff_error_m"] < 1e-8 for frame in diagnostics["frames"]))

	def test_legacy_driver_accepted_native_clock(self):
		output = self.folder / "legacy-clock"
		result = subprocess.run([
			sys.executable, str(ROOT / "tube.py"), "--upstream", str(UPSTREAM),
			"--output", str(output), "--columns", "8", "--rows", "12",
			"--frames", "1", "--dt", "0.01", "--no-floor",
		], capture_output=True, text=True, timeout=60)
		self.assertEqual(result.returncode, 0, result.stderr)
		metadata = json.loads((output / "metadata.json").read_text())
		self.assertAlmostEqual(metadata["native_integrated_time_s"], 1 / 30)
		self.assertAlmostEqual(metadata["accepted_time_s"], 1 / 30)
		self.assertEqual(metadata["membrane_youngs_pa"], 30000)


if __name__ == "__main__":
	unittest.main()
