"""Check recorded gravity-only tube runs, including sampled-frame self-contact."""
import argparse
import json
import math
from pathlib import Path
import tempfile
import unittest

from geometry import read_vertices, stretch_range


def subtract(a, b):
	return tuple(x - y for x, y in zip(a, b))


def dot(a, b):
	return sum(x * y for x, y in zip(a, b))


def cross(a, b):
	return (a[1] * b[2] - a[2] * b[1],
			a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0])


def point_segment_squared(point, a, b):
	direction, offset = subtract(b, a), subtract(point, a)
	length = dot(direction, direction)
	fraction = min(1, max(0, dot(offset, direction) / length)) if length else 0
	delta = tuple(offset[i] - fraction * direction[i] for i in range(3))
	return dot(delta, delta)


def inside_triangle(point, triangle):
	a, b, c = triangle
	u, v, w = subtract(b, a), subtract(c, a), subtract(point, a)
	uu, uv, vv, wu, wv = dot(u, u), dot(u, v), dot(v, v), dot(w, u), dot(w, v)
	determinant = uu * vv - uv * uv
	if determinant <= 0:
		raise ValueError("degenerate triangle in contact check")
	s, t = (vv * wu - uv * wv) / determinant, (uu * wv - uv * wu) / determinant
	return s >= -1e-12 and t >= -1e-12 and s + t <= 1 + 1e-12


def point_triangle_squared(point, triangle):
	a, b, c = triangle
	normal = cross(subtract(b, a), subtract(c, a))
	length = dot(normal, normal)
	if length <= 0:
		raise ValueError("degenerate triangle in contact check")
	height = dot(subtract(point, a), normal) / length
	projected = tuple(point[i] - height * normal[i] for i in range(3))
	if inside_triangle(projected, triangle):
		return height * height * length
	return min(point_segment_squared(point, triangle[i], triangle[(i + 1) % 3])
			   for i in range(3))


def segment_segment_squared(a, b, c, d):
	u, v, w = subtract(b, a), subtract(d, c), subtract(a, c)
	uu, uv, vv, uw, vw = dot(u, u), dot(u, v), dot(v, v), dot(u, w), dot(v, w)
	if not uu:
		return point_segment_squared(a, c, d)
	if not vv:
		return point_segment_squared(c, a, b)
	determinant = uu * vv - uv * uv
	s = min(1, max(0, (uv * vw - vv * uw) / determinant)) if determinant > 1e-14 * uu * vv else 0
	t = (uv * s + vw) / vv
	if t < 0:
		t, s = 0, min(1, max(0, -uw / uu))
	elif t > 1:
		t, s = 1, min(1, max(0, (uv - uw) / uu))
	delta = tuple(w[i] + s * u[i] - t * v[i] for i in range(3))
	return dot(delta, delta)


def segment_intersects_triangle(a, b, triangle):
	normal = cross(subtract(triangle[1], triangle[0]), subtract(triangle[2], triangle[0]))
	direction = subtract(b, a)
	denominator = dot(normal, direction)
	if denominator == 0:
		return False
	fraction = dot(normal, subtract(triangle[0], a)) / denominator
	if not 0 <= fraction <= 1:
		return False
	point = tuple(a[i] + fraction * direction[i] for i in range(3))
	return inside_triangle(point, triangle)


def triangle_distance(first, second):
	for a, b in ((first, second), (second, first)):
		if any(segment_intersects_triangle(a[i], a[(i + 1) % 3], b) for i in range(3)):
			return 0.0
	values = [point_triangle_squared(point, second) for point in first]
	values.extend(point_triangle_squared(point, first) for point in second)
	values.extend(segment_segment_squared(first[i], first[(i + 1) % 3],
										 second[j], second[(j + 1) % 3])
				  for i in range(3) for j in range(3))
	return math.sqrt(max(0, min(values)))


def self_contact(points, faces, search_distance):
	import numpy as np
	triangles = np.asarray(points)[np.asarray(faces)]
	lower, upper = triangles.min(axis=1), triangles.max(axis=1)
	order = np.argsort(lower[:, 0])
	sorted_lower = lower[order, 0]
	minimum, checked = None, 0
	for position, index in enumerate(order):
		stop = np.searchsorted(sorted_lower, upper[index, 0] + search_distance, side="right")
		candidates = order[position + 1:stop]
		near = ((upper[candidates] + search_distance >= lower[index]).all(axis=1) &
				(lower[candidates] <= upper[index] + search_distance).all(axis=1))
		for other in candidates[near]:
			if set(faces[index]).intersection(faces[other]):
				continue
			distance = triangle_distance(triangles[index], triangles[other])
			checked += 1
			minimum = distance if minimum is None else min(minimum, distance)
			if minimum == 0:
				return minimum, checked
	return minimum, checked


def tube_shape_metrics(rest, points, faces, columns, rows):
	rest_area, area, compressed_area, compressed_faces = 0.0, 0.0, 0.0, 0
	for face in faces:
		a, b, c = face
		reference_normal = cross(subtract(rest[b], rest[a]), subtract(rest[c], rest[a]))
		current_normal = cross(subtract(points[b], points[a]), subtract(points[c], points[a]))
		reference_area = math.sqrt(dot(reference_normal, reference_normal)) / 2
		rest_area += reference_area
		area += math.sqrt(dot(current_normal, current_normal)) / 2
		minimum, _ = stretch_range(rest, points, [face])
		if minimum < 0.9:
			compressed_faces += 1
			compressed_area += reference_area
	axial, hoop, shear = [], [], []
	for col in range(columns):
		lengths = []
		for vertices in (rest, points):
			lengths.append(sum(math.sqrt(dot(edge, edge)) for edge in (
				subtract(vertices[(row+1)*columns+col], vertices[row*columns+col])
				for row in range(rows-1))))
		axial.append(lengths[1] / lengths[0])
	for row in range(rows):
		perimeters = []
		for vertices in (rest, points):
			perimeters.append(sum(math.sqrt(dot(edge, edge)) for edge in (
				subtract(vertices[row*columns+(col+1)%columns], vertices[row*columns+col])
				for col in range(columns))))
		hoop.append(perimeters[1] / perimeters[0])
		if row < rows-1:
			for col in range(columns):
				a = row*columns+col
				u = subtract(points[a+columns], points[a])
				v = subtract(points[row*columns+(col+1)%columns], points[a])
				cosine = dot(u, v) / math.sqrt(dot(u, u)*dot(v, v))
				shear.append(abs(90-math.degrees(math.acos(max(-1, min(1, cosine))))))
	centers = [tuple(sum(points[row*columns+col][axis] for col in range(columns)) / columns
		for axis in range(3)) for row in range(rows)]
	tangents = [subtract(second, first) for first, second in zip(centers, centers[1:])]
	turns = []
	for first, second in zip(tangents, tangents[1:]):
		length_product = math.sqrt(dot(first, first)*dot(second, second))
		if length_product > 1e-16:
			turns.append(math.degrees(math.acos(max(-1, min(1, dot(first, second)/length_product)))))
	return {
		"surface_area_ratio": area / rest_area,
		"compressed_triangle_count_below_0_9": compressed_faces,
		"compressed_rest_area_fraction_below_0_9": compressed_area / rest_area,
		"axial_material_path_ratio_min": min(axial),
		"axial_material_path_ratio_mean": sum(axial)/len(axial),
		"axial_material_path_ratio_max": max(axial),
		"hoop_material_path_ratio_min": min(hoop),
		"hoop_material_path_ratio_mean": sum(hoop)/len(hoop),
		"hoop_material_path_ratio_max": max(hoop),
		"maximum_grid_shear_angle_degrees": max(shear),
		"maximum_centerline_turn_degrees": max(turns, default=0),
		"centerline_length_m": sum(math.sqrt(dot(tangent, tangent)) for tangent in tangents),
	}


def summarize_run(folder):
	metadata = json.loads((folder / "metadata.json").read_text())
	diagnostics = json.loads((folder / "diagnostics.json").read_text())
	if metadata["mode"] != "reference" or metadata["pressure"]:
		raise ValueError("validation requires an unpressurized reference run")
	if metadata.get("constitutive_model", "elastic") not in ("elastic", "isotropic-strain-limited"):
		raise ValueError("unsupported constitutive model in gravity validation")
	count = metadata["vertices"]
	rest = read_vertices(folder / "tube.obj")
	faces = [tuple(int(value.split("/")[0]) - 1 for value in line.split()[1:])
			 for line in (folder / "tube.obj").read_text().splitlines() if line.startswith("f ")]
	if len(rest) != count or any(len(face) != 3 for face in faces):
		raise ValueError("unexpected physical tube topology")
	rows = count // len(metadata["geometry"]["base_vertex_indices"])
	columns = count // rows
	weights = [0.0] * count
	for a, b, c in faces:
		area = math.sqrt(dot(cross(subtract(rest[b], rest[a]), subtract(rest[c], rest[a])),
							 cross(subtract(rest[b], rest[a]), subtract(rest[c], rest[a])))) / 2
		for index in (a, b, c):
			weights[index] += area / 3
	total_area = sum(weights)
	initial = read_vertices(folder / "shell0.obj")
	height = metadata["height_m"]
	thickness = metadata["contact_thickness_m"]
	activation = metadata["contact_activation_m"]
	precision = 1e-5
	minimum_edge_length = min(math.sqrt(dot(subtract(rest[b], rest[a]), subtract(rest[b], rest[a])))
		for face in faces for a, b in zip(face, face[1:] + face[:1]))
	frames, errors = [], []
	fixed = metadata["geometry"]["base_vertex_indices"] + metadata["fixed_obstacle_vertex_indices"]
	for frame in range(metadata["frames"] + 1):
		points = read_vertices(folder / f"shell{frame}.obj")
		if len(points) != count + len(metadata["fixed_obstacle_vertex_indices"]):
			raise ValueError(f"vertex count changed in frame {frame}")
		minimum, maximum = stretch_range(rest, points[:count], faces)
		pin_error = max(abs(points[i][axis] - initial[i][axis]) for i in fixed for axis in range(3))
		gap = min(point[1] for point in points[:count]) - metadata["floor_height_m"] if metadata["floor"] else None
		self_gap, pairs = self_contact(points[:count], faces, thickness + activation + 2 * precision)
		centers = [tuple(sum(points[row * columns + col][axis] for col in range(columns)) / columns
						 for axis in range(3)) for row in range(rows)]
		shape_metrics = tube_shape_metrics(rest, points[:count], faces, columns, rows)
		frames.append({
			**shape_metrics,
			"frame": frame, "time_s": frame * metadata["frame_dt_s"],
			"tip_height_m": centers[-1][1],
			"center_of_mass_height_m": sum(weights[i] * points[i][1] for i in range(count)) / total_area,
			"maximum_centerline_lateral_offset_m": max(math.hypot(x, z) for x, y, z in centers),
			"minimum_principal_stretch": minimum, "maximum_principal_stretch": maximum,
			"fixed_vertex_error_m": pin_error, "minimum_floor_gap_m": gap,
			"nearby_nonadjacent_triangle_gap_m": self_gap, "self_contact_pairs_checked": pairs,
		})
		if pin_error > 1e-8:
			errors.append(f"fixed vertices moved in frame {frame}")
		if minimum <= 0:
			errors.append(f"nonpositive stretch in frame {frame}")
		if metadata["extension_barrier_coefficient"] > 0:
			if maximum > metadata["extension_limit"] + 4*precision/minimum_edge_length:
				errors.append(f"upper constitutive stretch bound violated in frame {frame}")
		if gap is not None and gap < thickness - precision:
			errors.append(f"floor separation violated in frame {frame}")
		if self_gap is not None and self_gap < thickness - precision:
			errors.append(f"nonadjacent triangle separation violated in frame {frame}")
	expected_time = metadata["frames"] * metadata["frame_dt_s"]
	if abs(diagnostics["accepted_time_s"] - expected_time) > 1e-10:
		errors.append("accepted solver time does not match recorded duration")
	if "native_integrated_time_s" in metadata and abs(metadata["native_integrated_time_s"] - expected_time) > 1e-10:
		errors.append("native integrated time does not match recorded duration")
	if abs(diagnostics["fabric_mass_kg"] / (total_area * metadata["surface_density_kg_m2"]) - 1) > 1e-6:
		errors.append("assembled fabric mass does not match rest-area mass")
	tip_drop = frames[0]["tip_height_m"] - frames[-1]["tip_height_m"]
	com_drop = frames[0]["center_of_mass_height_m"] - frames[-1]["center_of_mass_height_m"]
	# N_z = -sigma*g*(L-z), epsilon_z = N_z/C on the straight, free-hoop branch.
	straight_shortening = metadata["surface_density_kg_m2"] * metadata["gravity_m_s2"] * height ** 2 / (
		2 * metadata["membrane_stiffness_n_m"])
	return {
		"output": str(folder), "case_id": metadata["case_id"],
		"columns": columns, "rows": rows, "dt_s": metadata["dt_s"],
		"solver_pn_tolerance": metadata.get("solver_pn_tolerance"),
		"duration_s": diagnostics["accepted_time_s"], "height_m": height,
		"material": metadata["material"], "floor": metadata["floor"],
		"gravity_m_s2": metadata["gravity_m_s2"],
		"perturbation_amplitude_diameters": metadata["perturbation_amplitude_diameters"],
		"initial_tip_tangent_lean_degrees": metadata.get("initial_tip_tangent_lean_degrees"),
		"contact_activation_m": activation,
		"fabric_mass_kg": diagnostics["fabric_mass_kg"],
		"numerical_integrity": "FAIL" if errors else "PASS", "errors": errors,
		"tip_drop_m": tip_drop, "center_of_mass_drop_m": com_drop,
		"tip_drop_fraction_of_length": tip_drop / height,
		"straight_axial_compression_prediction_m": straight_shortening,
		"tip_drop_over_straight_compression_prediction": tip_drop / straight_shortening,
		"compression_prediction_scope": "small-strain straight uniform tube; free hoop stress; ignores boundary-layer and bending corrections",
		"minimum_principal_stretch": min(frame["minimum_principal_stretch"] for frame in frames),
		"maximum_principal_stretch": max(frame["maximum_principal_stretch"] for frame in frames),
		"maximum_fixed_vertex_error_m": max(frame["fixed_vertex_error_m"] for frame in frames),
		"fall_demonstration": "PASS" if expected_time >= 2 and tip_drop >= 0.1 * height else "NOT_DEMONSTRATED",
		"fall_criterion": "at least 2 seconds and tip drop >= 10% of tube length; a demonstration criterion, not material calibration",
		"fold_geometry": "OBSERVED" if max(f["maximum_centerline_turn_degrees"] for f in frames) >= 30 else "NOT_OBSERVED",
		"fold_criterion": "recorded centerline turn >= 30 degrees; geometric screening, not calibrated cloth validation",
		"final_shape_metrics": shape_metrics,
		"shape_metric_scope": "ring-aligned geometric paths and grid shear, not a verified anisotropic constitutive frame; compressed patches require refinement",
		"strain_barrier_adaptation_observed": metadata.get("strain_barrier_adaptation_observed"),
		"first_floor_contact_time_s": next((f["time_s"] for f in frames if f["minimum_floor_gap_m"] is not None and
			f["minimum_floor_gap_m"] <= thickness + activation + precision), None),
		"first_self_contact_time_s": next((f["time_s"] for f in frames if f["nearby_nonadjacent_triangle_gap_m"] is not None and
			f["nearby_nonadjacent_triangle_gap_m"] <= thickness + activation + precision), None),
		"floor_contact_exercised": any(f["minimum_floor_gap_m"] is not None and
			f["minimum_floor_gap_m"] <= thickness + activation + precision for f in frames),
		"self_contact_exercised": any(f["nearby_nonadjacent_triangle_gap_m"] is not None and
			f["nearby_nonadjacent_triangle_gap_m"] <= thickness + activation + precision for f in frames),
		"contact_scope": "recorded frames only; adjacent triangles excluded; no independent substep CCD audit",
		"obj_contact_distance_tolerance_m": precision, "frames": frames,
	}


def compare_runs(first, second):
	invariants = ("case_id", "material", "floor", "gravity_m_s2",
				  "perturbation_amplitude_diameters", "contact_activation_m", "initial_tip_tangent_lean_degrees")
	if any(first.get(key) != second.get(key) for key in invariants):
		raise ValueError("refinement comparison changed specimen or material assumptions")
	if abs(first["duration_s"] - second["duration_s"]) > 1e-10:
		raise ValueError("refinement comparison changed duration")
	metrics = ("tip_drop_m", "center_of_mass_drop_m")
	differences = {key: abs(first[key] - second[key]) / max(abs(second[key]), 1e-12) for key in metrics}
	if "final_shape_metrics" in first and "final_shape_metrics" in second:
		for key in ("surface_area_ratio", "axial_material_path_ratio_mean", "hoop_material_path_ratio_mean"):
			a, b = first["final_shape_metrics"][key], second["final_shape_metrics"][key]
			differences[key] = abs(a-b) / max(abs(b), 1e-12)
	for key in ("first_floor_contact_time_s", "first_self_contact_time_s"):
		if first.get(key) is not None and second.get(key) is not None:
			differences[key] = abs(first[key]-second[key]) / max(second["duration_s"], 1e-12)
	status = "PASS" if all(value < 0.05 and not math.isclose(value, 0.05, rel_tol=0, abs_tol=1e-12)
		for value in differences.values()) else "UNRESOLVED"
	axes = []
	if any(first.get(key) != second.get(key) for key in ("columns", "rows")):
		axes.append("mesh")
	if first.get("dt_s") != second.get("dt_s"):
		axes.append("timestep")
	if first.get("solver_pn_tolerance") != second.get("solver_pn_tolerance"):
		axes.append("solver-tolerance")
	if len(axes) > 1:
		status = "MIXED_REFINEMENT"
	if any(first.get(key) != second.get(key) for key in ("floor_contact_exercised", "self_contact_exercised")):
		status = "UNRESOLVED_CONTACT_EVENTS"
	if first["fall_demonstration"] != "PASS" or second["fall_demonstration"] != "PASS":
		status = "NO_FALL_TO_VALIDATE"
	return {"first": first["output"], "second": second["output"],
			"relative_differences": differences, "status": status, "changed_axes": axes,
			"scope": "two-resolution screening, not a three-level asymptotic convergence study"}


def timed_out_run(folder):
	metadata = json.loads((folder / "metadata.json").read_text())
	frames = sorted(int(path.stem[5:]) for path in folder.glob("shell*.obj"))
	return {
		"output": str(folder), "simulation_exit_code": 124, "status": "TIMEOUT",
		"recorded_frames": len(frames), "requested_frames": metadata["frames"] + 1,
		"last_recorded_time_s": frames[-1] * metadata["frame_dt_s"] if frames else None,
		"scope": "incomplete run; not accepted as a completed refinement comparison",
	}


class GravityValidationTests(unittest.TestCase):
	def test_contact_timing_cannot_be_hidden_by_matching_final_shapes(self):
		run = {"case_id": "test", "material": {}, "floor": True, "duration_s": 2,
			"columns": 8, "rows": 25, "dt_s": 1/120, "output": "coarse",
			"tip_drop_m": 3, "center_of_mass_drop_m": 1.7, "fall_demonstration": "PASS",
			"gravity_m_s2": 9.80665, "perturbation_amplitude_diameters": None,
			"initial_tip_tangent_lean_degrees": 1, "contact_activation_m": 0.001,
			"floor_contact_exercised": True, "self_contact_exercised": True,
			"first_floor_contact_time_s": 1, "first_self_contact_time_s": 0.5}
		second = {**run, "dt_s": 1/240, "output": "fine", "first_floor_contact_time_s": 1.3}
		result = compare_runs(run, second)
		self.assertEqual(result["status"], "UNRESOLVED")
		self.assertAlmostEqual(result["relative_differences"]["first_floor_contact_time_s"], 0.15)
		self.assertEqual(result["changed_axes"], ["timestep"])
		boundary = compare_runs(run, {**run, "dt_s": 1/240, "first_self_contact_time_s": 0.4})
		self.assertEqual(boundary["status"], "UNRESOLVED")
		tolerance_change = {**run, "solver_pn_tolerance": 0.001}
		self.assertEqual(compare_runs(run, tolerance_change)["changed_axes"], ["solver-tolerance"])
		mixed = compare_runs(run, {**tolerance_change, "columns": 10, "rows": 33})
		self.assertEqual(mixed["status"], "MIXED_REFINEMENT")
		self.assertEqual(mixed["changed_axes"], ["mesh", "solver-tolerance"])

	def test_shape_metrics_distinguish_shortening_from_folding(self):
		profile = {"height_m": 2, "diameter_m": 0.2, "outlet_area_ratio": 1, "taper_height_m": 0}
		from geometry import generate
		rest, faces, _ = generate(profile, 8, 3)
		shortened = [(x, 0.5*y, z) for x, y, z in rest]
		metrics = tube_shape_metrics(rest, shortened, faces, 8, 3)
		self.assertAlmostEqual(metrics["axial_material_path_ratio_mean"], 0.5)
		self.assertAlmostEqual(metrics["surface_area_ratio"], 0.5)
		self.assertLess(metrics["maximum_centerline_turn_degrees"], 1e-6)
		folded = rest[:16] + [(y-1, 1-x, z) for x, y, z in rest[16:]]
		self.assertAlmostEqual(tube_shape_metrics(rest, folded, faces, 8, 3)["maximum_centerline_turn_degrees"], 90)

	def test_crossing_and_separated_triangles(self):
		triangle = ((0, 0, 0), (1, 0, 0), (0, 1, 0))
		crossing = ((0.25, 0.25, -1), (0.25, 0.25, 1), (0.75, 0.25, 1))
		self.assertEqual(triangle_distance(triangle, crossing), 0)
		self.assertAlmostEqual(triangle_distance(triangle, tuple((x, y, z + 0.1) for x, y, z in triangle)), 0.1)
		coplanar = ((0.1, 0.1, 0), (0.2, 0.1, 0), (0.1, 0.2, 0))
		self.assertEqual(triangle_distance(triangle, coplanar), 0)

	def test_refinement_does_not_certify_a_stationary_tube(self):
		run = {"case_id": "test", "material": {}, "floor": True, "duration_s": 2,
			   "output": "test", "tip_drop_m": 0.0001, "center_of_mass_drop_m": 0.00001,
			   "fall_demonstration": "NOT_DEMONSTRATED", "gravity_m_s2": 9.80665,
			   "perturbation_amplitude_diameters": 0.01, "contact_activation_m": 0.000025}
		self.assertEqual(compare_runs(run, run)["status"], "NO_FALL_TO_VALIDATE")
		with self.assertRaisesRegex(ValueError, "specimen"):
			compare_runs(run, {**run, "material": {"changed": True}})
		with self.assertRaisesRegex(ValueError, "specimen"):
			compare_runs(run, {**run, "initial_tip_tangent_lean_degrees": 1})

	def test_timeout_records_actual_partial_duration(self):
		with tempfile.TemporaryDirectory() as directory:
			folder = Path(directory)
			(folder / "metadata.json").write_text(json.dumps({"frames": 60, "frame_dt_s": 1 / 30}))
			for frame in (0, 1):
				(folder / f"shell{frame}.obj").write_text("")
			result = timed_out_run(folder)
			self.assertEqual(result["status"], "TIMEOUT")
			self.assertEqual(result["simulation_exit_code"], 124)
			self.assertEqual(result["recorded_frames"], 2)
			self.assertEqual(result["requested_frames"], 61)
			self.assertAlmostEqual(result["last_recorded_time_s"], 1 / 30)


if __name__ == "__main__":
	parser = argparse.ArgumentParser()
	parser.add_argument("--run", type=Path, action="append")
	parser.add_argument("--control-run", type=Path, action="append", default=[])
	parser.add_argument("--timed-out-run", type=Path, action="append", default=[])
	parser.add_argument("--report", type=Path)
	args = parser.parse_args()
	if not args.run and not args.timed_out_run:
		unittest.main(argv=[__file__])
	else:
		runs = [summarize_run(folder) for folder in args.run or []]
		controls = [summarize_run(folder) for folder in args.control_run]
		failures = [timed_out_run(folder) for folder in args.timed_out_run]
		comparisons = [compare_runs(runs[0], run) for run in runs[1:]]
		demonstrated = bool(runs) and all(run["numerical_integrity"] == "PASS" and
			run["fall_demonstration"] == "PASS" and run["fold_geometry"] == "OBSERVED" for run in runs)
		axes = {axis for comparison in comparisons if comparison["status"] == "PASS"
			for axis in comparison["changed_axes"]}
		refined = {"mesh", "timestep"}.issubset(axes) and all(check["status"] == "PASS" for check in comparisons)
		result = {
			"scope": "gravity-only reference behavior; not calibrated nylon or airflow validation",
			"overall": "PASS" if demonstrated and refined and not failures else "NEEDS_WORK",
			"demonstration_status": "PASS" if demonstrated else "NOT_DEMONSTRATED",
			"refinement_status": "PASS" if refined else "UNRESOLVED",
			"physical_calibration_status": "NOT_CALIBRATED",
			"runs": runs, "controls": controls, "comparisons": comparisons, "failed_runs": failures,
		}
		if args.report:
			args.report.write_text(json.dumps(result, indent=2))
		print(json.dumps({**result, **{name: [
			{key: value for key, value in run.items() if key != "frames"}
			for run in result[name]] for name in ("runs", "controls")}}, indent=2))
		raise SystemExit(0 if result["overall"] == "PASS" else 1)
