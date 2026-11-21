"""Reference profile and CLI checks that do not require the C-IPC build."""
from dataclasses import replace
import json
import math
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

from geometry import generate, stretch_range
from material import from_profile
import material as materials
from tube import bend_vertices


ROOT = Path(__file__).resolve().parent


class ReferenceTests(unittest.TestCase):
	def test_initial_bend_fixed_cuff_and_zero_control(self):
		rest = [(-0.1, 0.45, 0), (0.1, 0.45, 0), (0, 3.498, 0)]
		self.assertEqual(bend_vertices(rest, 3.048, 0.45, 0), rest)
		bent = bend_vertices(rest, 3.048, 0.45, 1)
		self.assertEqual(bent[:2], rest[:2])
		curvature = math.radians(1) / 3.048
		self.assertAlmostEqual(bent[-1][0], (1 - math.cos(math.radians(1))) / curvature)
		self.assertAlmostEqual(bent[-1][1], 0.45 + math.sin(math.radians(1)) / curvature)

	def test_declared_cloth_barrier_and_invalid_models(self):
		profile = json.loads((ROOT / "profiles" / "fabric-10-open-v1.json").read_text())
		self.assertIsNone(materials.constitutive_from_profile(profile))
		with self.assertRaisesRegex(ValueError, "constitutive model"):
			from_profile({**profile, "constitutive_model": "anisotropic"})
		law = materials.StrainLimit(limit=1.0608, activation=1, surface_stiffness_n_m=0.318)
		for thickness in (0.00005, 0.0001, 0.0002):
			self.assertAlmostEqual(law.volume_coefficient(thickness) * thickness, 0.318)
		self.assertEqual(law.energy_density(0.99), 0)
		self.assertEqual(law.energy_density(1), 0)
		z = 0.03 / 0.0608
		self.assertAlmostEqual(law.energy_density(1.03), -0.318*z*z*math.log1p(-z))
		increment = 1e-6
		force = (law.energy_density(1.03 + increment) -
			law.energy_density(1.03 - increment)) / (2 * increment)
		self.assertAlmostEqual(force / law.tension(1.03), 1, delta=1e-6)
		with self.assertRaises(ValueError):
			replace(law, activation=law.limit)
		with self.assertRaises(ValueError):
			law.energy_density(law.limit)
		film = json.loads((ROOT / "profiles" / "cros-095-022-v1.json").read_text())
		with self.assertRaisesRegex(ValueError, "must remain elastic"):
			from_profile({**film, "constitutive_model": "isotropic-strain-limited",
				"strain_limiting": {"limit": 1.06, "activation": 1, "surface_stiffness_n_m": 0.318}})

	def test_specimens_and_polygon_refinement(self):
		for path in sorted((ROOT / "profiles").glob("*-v[12].json")):
			with self.subTest(profile=path.name):
				profile = json.loads(path.read_text())
				material = from_profile(profile)
				previous = math.inf
				for columns in (20, 40, 80):
					vertices, faces, report = generate(profile, columns, 12)
					circular_area = math.pi * profile["diameter_m"] * profile["height_m"]
					cap_area = 0.0
					if profile.get("outlet_shape") == "flat_cap":
						cap_area = math.pi * (profile["diameter_m"] / 2)**2 * (1-profile["outlet_area_ratio"])
						circular_area += cap_area
					error = abs(report["surface_area_m2"] / circular_area - 1)
					self.assertLess(error, previous)
					previous = error
					self.assertEqual(report["base_vertex_indices"], list(range(columns)))
					self.assertEqual(report["outlet_vertex_indices"],
									 list(range(len(vertices) - columns, len(vertices))))
					discrete_mass = material.surface_density_kg_m2 * report["surface_area_m2"]
					side_factor = math.sin(math.pi / columns) / (math.pi / columns)
					cap_factor = math.sin(2 * math.pi / columns) / (2 * math.pi / columns)
					expected_area = (circular_area-cap_area)*side_factor + cap_area*cap_factor
					self.assertAlmostEqual(discrete_mass / (material.surface_density_kg_m2 * circular_area),
										  expected_area / circular_area)
				self.assertLess(previous, 0.001)

	def test_independent_material_mapping(self):
		profile = json.loads((ROOT / "profiles" / "fabric-10-open-v1.json").read_text())
		material = from_profile(profile)
		changed = replace(material, reference_thickness_m=0.0002, contact_thickness_m=0.00005)
		self.assertEqual(changed.membrane_stiffness_n_m, material.membrane_stiffness_n_m)
		self.assertEqual(changed.bending_rigidity_n_m, material.bending_rigidity_n_m)
		self.assertEqual(changed.surface_density_kg_m2, material.surface_density_kg_m2)
		for value in (material, changed):
			self.assertAlmostEqual(value.youngs * value.reference_thickness_m, 30000)
			mapped_b = 3 * value.bending_multiplier * value.youngs * value.reference_thickness_m ** 3 / (
				12 * (1 - value.poisson ** 2))
			self.assertAlmostEqual(mapped_b / value.bending_rigidity_n_m, 1)
		for invalid in (0, -1, math.nan, math.inf):
			with self.subTest(invalid=invalid), self.assertRaises(ValueError):
				replace(material, membrane_stiffness_n_m=invalid)
		with self.assertRaisesRegex(ValueError, "floating-point range"):
			replace(material, reference_thickness_m=1e-300)

	def test_reference_cli_and_overrides(self):
		with tempfile.TemporaryDirectory() as folder:
			output = Path(folder) / "reference"
			command = [sys.executable, str(ROOT / "tube.py"), "--upstream", folder,
					   "--profile", str(ROOT / "profiles" / "cros-095-022-v1.json"),
					   "--geometry-only", "--output", str(output), "--membrane-stiffness", "900"]
			result = subprocess.run(command, capture_output=True, text=True)
			self.assertEqual(result.returncode, 0, result.stderr)
			report = json.loads((output / "metadata.json").read_text())
			self.assertEqual(report["material"]["membrane_stiffness_n_m"], 900)
			self.assertEqual(report["material"]["extension_barrier_coefficient"], 0)
			self.assertFalse(report["floor"])
			self.assertEqual(report["rows"], math.ceil(0.95 * 20 / (math.pi * 0.022)) + 1)
			self.assertAlmostEqual(report["fabric_mass_kg"],
								  0.083 * report["surface_area_m2"])
			bad = subprocess.run(command + ["--mode", "strain-limited"],
								 capture_output=True, text=True)
			self.assertNotEqual(bad.returncode, 0)
			self.assertIn("reference material profiles require", bad.stderr)

	def test_legacy_geometry_cli(self):
		with tempfile.TemporaryDirectory() as folder:
			output = Path(folder) / "legacy"
			result = subprocess.run([
				sys.executable, str(ROOT / "tube.py"), "--upstream", folder,
				"--profile", str(ROOT / "profiles" / "ten-foot-open.json"),
				"--geometry-only", "--output", str(output)
			], capture_output=True, text=True)
			self.assertEqual(result.returncode, 0, result.stderr)
			report = json.loads((output / "metadata.json").read_text())
			self.assertEqual(report["rows"], 60)
			self.assertEqual(report["vertices"], 1200)
			self.assertNotIn("material", report)

	def test_cloth_cli_model_selection_and_overrides(self):
		with tempfile.TemporaryDirectory() as folder:
			command = [sys.executable, str(ROOT / "tube.py"), "--upstream", folder,
				"--profile", str(ROOT / "profiles" / "fabric-10-woven-v2.json"),
				"--geometry-only", "--output", str(Path(folder) / "cloth"),
				"--extension-limit", "1.02", "--strain-barrier-surface-stiffness", "0.159"]
			result = subprocess.run(command, capture_output=True, text=True)
			self.assertEqual(result.returncode, 0, result.stderr)
			metadata = json.loads((Path(folder) / "cloth" / "metadata.json").read_text())
			self.assertTrue(metadata["floor"])
			self.assertEqual(metadata["material"]["extension_limit"], 1.02)
			self.assertAlmostEqual(metadata["material"]["extension_barrier_coefficient"], 500)
			self.assertEqual(metadata["material"]["constitutive_model"], "isotropic-strain-limited")
			bad = subprocess.run(command + ["--extension-limit", "1"],
				capture_output=True, text=True)
			self.assertNotEqual(bad.returncode, 0)
			self.assertIn("strain barrier requires", bad.stderr)
			profile = json.loads((ROOT / "profiles" / "fabric-10-woven-v2.json").read_text())
			profile["initial_bend_degrees"] = "invalid"
			invalid = Path(folder) / "invalid.json"
			invalid.write_text(json.dumps(profile))
			bad = subprocess.run([sys.executable, str(ROOT / "tube.py"), "--upstream", folder,
				"--profile", str(invalid), "--geometry-only", "--output", str(Path(folder) / "bad")],
				capture_output=True, text=True)
			self.assertNotEqual(bad.returncode, 0)
			self.assertIn("bend must be numeric", bad.stderr)

	def test_stretch_diagnostics_and_film_poisson_case(self):
		rest = [(0, 0, 0), (1, 0, 0), (0, 1, 0)]
		current = [(0, 0, 0), (1.02, 0, 0), (0, 0.98, 0)]
		minimum, maximum = stretch_range(rest, current, [(0, 1, 2)])
		self.assertAlmostEqual(minimum, 0.98)
		self.assertAlmostEqual(maximum, 1.02)
		with self.assertRaises(ValueError):
			stretch_range(rest, [(0, 0, 0)] * 3, [(0, 1, 2)])
		profile = json.loads((ROOT / "profiles" / "cros-095-022-v1.json").read_text())
		material = from_profile(profile, {"poisson": 0.4})
		self.assertAlmostEqual(material.bending_rigidity_n_m,
							  4.5e6 * 1e-12 / (12 * (1 - 0.4**2)))


if __name__ == "__main__":
	unittest.main()
