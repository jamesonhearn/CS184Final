"""Base-mounted, open-ended shell experiment using upstream C-IPC, no air model."""
import argparse
from dataclasses import replace
import json
import math
import os
from pathlib import Path
import sys
from geometry import generate, read_vertices, stretch_range, write_obj
from material import constitutive_from_profile, exclude_fixed_obstacle_gravity, from_profile, initialize, native_material


def bend_vertices(vertices, height, elevation, degrees, azimuth_degrees=0.0, radius=0.0):
	"""Smooth bend of `degrees` over the height, toward the horizontal direction at
	`azimuth_degrees` from +x (0 = +x, the right arm; 90 = +z).

	With `radius` (the tube radius) the fibre on the outside of the bend keeps its
	length and the inside is shortened (fabric can gather but is stretch-limited):
	a centreline arc bend stretches the outer fibre by r*theta/L, which exceeds a
	2 % stretch limit beyond ~20 deg for a 12 in, 10 ft tube and leaves C-IPC
	without a feasible start. radius=0 gives the plain centreline bend."""
	if degrees == 0:
		return list(vertices)
	theta = math.radians(degrees)
	centre_radius = height / theta - radius  # centreline radius; outer fibre radius = height/theta
	ca, sa = math.cos(math.radians(azimuth_degrees)), math.sin(math.radians(azimuth_degrees))
	result = []
	for x, y, z in vertices:
		u, w = ca*x + sa*z, -sa*x + ca*z  # u along the bend direction
		angle = (y - elevation) * theta / height
		ub = centre_radius * (1 - math.cos(angle)) + u * math.cos(angle)
		yb = elevation + centre_radius * math.sin(angle) - u * math.sin(angle)
		result.append((ca*ub - sa*w, yb, sa*ub + ca*w))
	return result


def carry_arms_rigidly(vertices, bent, arms_report, height, elevation, degrees, azimuth_degrees, radius=0.0):
	"""Move each arm (rings 1..) with the torso's local frame at its slot: the
	bend's rotation there and its fibre shortening factor (R - u)/(R + r) <= 1
	along the torso axis, so the arm is never stretched. Applying the bend
	formula itself to the arm stretches an arm that lies outside the bend.
	A slot spanning several torso rows (finer meshes) bends with the torso, so
	its loop departs slightly (sub-millimetre) from the rigid motion; that
	offset is faded into the arm over about one arm diameter (smoothstep in
	arc length) so the root strip is not stretched."""
	theta = math.radians(degrees)
	centre_radius = height / theta - radius
	ca, sa = math.cos(math.radians(azimuth_degrees)), math.sin(math.radians(azimuth_degrees))
	out = list(bent)
	for arm in arms_report["arms"]:
		slot = arm["rings"][0]
		c = [sum(vertices[i][k] for i in slot)/len(slot) for k in range(3)]
		cb = [sum(bent[i][k] for i in slot)/len(slot) for k in range(3)]
		a = (c[1] - elevation) * theta / height
		u0 = ca*c[0] + sa*c[2]
		shorten = (centre_radius - u0) / (centre_radius + radius)
		cu, cw = ca*cb[0] + sa*cb[2], -sa*cb[0] + ca*cb[2]
		def rigid(i):
			x, y, z = vertices[i]
			du = ca*(x - c[0]) + sa*(z - c[2])
			dw = -sa*(x - c[0]) + ca*(z - c[2])
			dy = (y - c[1]) * shorten
			ub = cu + du*math.cos(a) + dy*math.sin(a)
			yb = cb[1] - du*math.sin(a) + dy*math.cos(a)
			wb = cw + dw
			return (ca*ub - sa*wb, yb, sa*ub + ca*wb)
		offset = [[bent[i][k] - rigid(i)[k] for k in range(3)] for i in slot]
		rings = arm["rings"]
		centres = [[sum(vertices[i][k] for i in ring)/len(ring) for k in range(3)] for ring in rings]
		arc = [0.0]
		for j in range(1, len(rings)):
			arc.append(arc[-1] + math.dist(centres[j], centres[j-1]))
		blend = 2.0*math.sqrt(sum((vertices[i][k]-centres[1][k])**2 for i in rings[1] for k in range(3))/len(rings[1]))
		lip = arm.get("lip", [])
		rings = rings + lip
		arc = arc + [arc[-1]]*len(lip)
		for j, ring in enumerate(rings[1:], start=1):
			w = min(1.0, arc[j]/blend) if blend > 0 else 1.0
			keep = 1.0 - w*w*(3 - 2*w)
			for n, i in enumerate(ring):
				r = rigid(i)
				d = offset[n] if len(ring) == len(slot) else (0.0, 0.0, 0.0)
				out[i] = tuple(r[k] + keep*d[k] for k in range(3))
	return out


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


# Woven polyester filament fabrics: Kawabata tensile resilience RT 63-74 % (Singha & Behera,
# Indian J. Fibre Text. Res. 43 (2018) 53-58, Table 3). Internal friction proportional to
# tension gives RT = (1 - mu_h) / (1 + mu_h); RT = 0.69 -> mu_h = 0.18.
DEFAULT_FABRIC_HYSTERESIS = 0.18


def fabric_from_profile(profile, args):
	"""Fabric mechanics settings: profile "fabric" object, then command-line overrides."""
	values = dict(profile.get("fabric", {})) if profile else {}
	unknown = set(values) - {"membrane", "tension_field_smoothing", "hysteresis", "hysteresis_form", "hysteresis_stretch_eps",
		"hysteresis_rate_eps_per_s", "viscous_beta_s", "provenance"}
	if unknown:
		raise ValueError(f"unknown fabric settings: {sorted(unknown)}")
	woven = profile is not None and profile.get("reference_family") != "cros-film-v1"
	settings = {
		# Woven fabric buckles under almost no compression (tension field); a polymer
		# film (Cros et al.) carries compression as a thin shell until it buckles, which
		# the Neo-Hookean membrane with bending represents. With the tension field the
		# Cros film tube creased from any 5-10 deg bend within 0.2 s (mesh and 10x
		# bending stiffness made no difference); with Neo-Hookean it swings as a smooth
		# beam (cros_isolation set 5, 2026-12-01).
		"membrane": values.get("membrane", "tension-field" if woven else "neo-hookean"),
		# softplus width in stretch: C-infinity transitions taut/wrinkled/slack (Newton), <= ~0.01 N/m residual stress
		"tension_field_smoothing": float(values.get("tension_field_smoothing", 1e-3)),
		"hysteresis": float(values.get("hysteresis", DEFAULT_FABRIC_HYSTERESIS if woven else 0.0)),
		"hysteresis_form": values.get("hysteresis_form", "lagged"),
		"hysteresis_stretch_eps": float(values.get("hysteresis_stretch_eps", 1e-5)),
		"hysteresis_rate_eps_per_s": float(values.get("hysteresis_rate_eps_per_s", 1e-4)),
		"viscous_beta_s": float(values.get("viscous_beta_s", 0.0)),
	}
	if args.membrane_model is not None:
		settings["membrane"] = args.membrane_model
	if args.fabric_hysteresis is not None:
		settings["hysteresis"] = args.fabric_hysteresis
	if args.fabric_viscous_beta is not None:
		settings["viscous_beta_s"] = args.fabric_viscous_beta
	if args.fabric_hysteresis_form is not None:
		settings["hysteresis_form"] = args.fabric_hysteresis_form
	if settings["hysteresis_form"] not in ("lagged", "implicit"):
		raise ValueError("fabric hysteresis_form is lagged or implicit")
	if settings["membrane"] not in ("tension-field", "neo-hookean"):
		raise ValueError("fabric membrane is tension-field or neo-hookean")
	for key in ("tension_field_smoothing", "hysteresis", "hysteresis_stretch_eps", "hysteresis_rate_eps_per_s", "viscous_beta_s"):
		if not (math.isfinite(settings[key]) and settings[key] >= 0):
			raise ValueError(f"fabric {key} must be finite and >= 0")
	if settings["hysteresis"] >= 1:
		raise ValueError("fabric hysteresis must be < 1 (RT = (1-mu)/(1+mu))")
	settings["tensile_resilience"] = (1-settings["hysteresis"])/(1+settings["hysteresis"])
	return settings


def main():
	parser = argparse.ArgumentParser()
	parser.add_argument("--upstream", type=Path, required=True)
	parser.add_argument("--profile", type=Path)
	parser.add_argument("--geometry-only", action="store_true")
	parser.add_argument("--output", type=Path, required=True)
	parser.add_argument("--frames", type=int, default=60)
	parser.add_argument("--columns", type=int, default=20)
	parser.add_argument("--rows", type=int)
	parser.add_argument("--base-collar-height", type=float, default=0.0,
		help="rigid base collar, m: torso rings up to this height above the inlet are held fixed, as if the "
			"fabric were sleeved over a rigid band (commercial blowers vary; 0.076-0.152 m = 3-6 in). Rounded to "
			"whole mesh rows; 0 = the inlet ring only (default)")
	parser.add_argument("--mode", choices=("baseline", "strain-limited", "reference"))
	parser.add_argument("--extension-limit", type=float)
	parser.add_argument("--strain-barrier-surface-stiffness", type=float)
	parser.add_argument("--dt", type=float)
	parser.add_argument("--pn-tolerance", type=float, default=1e-4)
	parser.add_argument("--surface-density", type=float)
	parser.add_argument("--membrane-stiffness", type=float)
	parser.add_argument("--bending-rigidity", type=float)
	parser.add_argument("--poisson", type=float)
	parser.add_argument("--contact-thickness", type=float)
	parser.add_argument("--contact-activation", type=float)
	fabric_options = parser.add_argument_group("fabric mechanics (FABRIC.h; reference profiles; profile key \"fabric\")")
	fabric_options.add_argument("--membrane-model", choices=("tension-field", "neo-hookean"),
		help="tension-field (default): no stress in compression, as woven fabric wrinkles; neo-hookean: C-IPC's original membrane")
	fabric_options.add_argument("--fabric-hysteresis", type=float,
		help="internal friction coefficient mu_h; tensile resilience RT = (1-mu_h)/(1+mu_h); default 0.18 (RT 0.69, woven polyester filament fabric)")
	fabric_options.add_argument("--fabric-hysteresis-form", choices=("lagged", "implicit"),
		help="lagged (default): friction viscosity lagged on the previous step's stretch rate (fast); implicit: mollified |rate| inside the step (IPC style, slower)")
	fabric_options.add_argument("--fabric-viscous-beta", type=float,
		help="optional stiffness-proportional viscous damping coefficient, s (default 0)")
	initial_options = parser.add_mutually_exclusive_group()
	initial_options.add_argument("--perturbation-amplitude", type=float)
	initial_options.add_argument("--initial-bend-degrees", type=float)
	parser.add_argument("--initial-bend-azimuth", type=float,
		help="direction of the initial bend, degrees from +x (the right arm) toward +z; profile key initial_bend_azimuth_degrees, default 0")
	floor_options = parser.add_mutually_exclusive_group()
	floor_options.add_argument("--floor", dest="floor", action="store_true")
	floor_options.add_argument("--no-floor", dest="floor", action="store_false")
	parser.set_defaults(floor=None)
	pressure_options = parser.add_mutually_exclusive_group()
	pressure_options.add_argument("--prescribed-pressure-pa", type=float)
	pressure_options.add_argument("--air-config", type=Path)
	pressure_options.add_argument("--air-chain-config", type=Path,
		help="multi-band axial air chain (air_chain.py); pure Python, no C++ rebuild")
	parser.add_argument("--air-module-dir", type=Path)
	arm_options = parser.add_argument_group("arms (side branches; defaults from the visual samples)")
	arm_options.add_argument("--arms", action="store_true",
		help="add two arms through side slots; needs a profile and works with --air-chain-config")
	arm_options.add_argument("--arm-angle", type=float, help="arm direction from vertical, degrees (default 35)")
	arm_options.add_argument("--arm-height-fraction", type=float, help="arm root height / torso height (default 0.75)")
	arm_options.add_argument("--arm-length-fraction", type=float, help="arm length / torso height (default 0.31)")
	arm_options.add_argument("--arm-diameter-fraction", type=float, help="arm diameter / torso diameter (default 0.45)")
	arm_options.add_argument("--arm-outlet-radius-fraction", type=float,
		help="arm-end opening radius / arm radius: rounded lip ring (default 0.775, from the 10 ft product's 20-25 %% radius reduction; 1 = open end)")
	args = parser.parse_args()
	profile = json.loads(args.profile.read_text()) if args.profile else None
	reference = profile is not None and "material" in profile
	args.mode = args.mode or ("reference" if reference else "strain-limited")
	if reference != (args.mode == "reference"):
		parser.error("reference material profiles require --mode reference; legacy profiles use baseline or strain-limited")
	overrides = {
		"surface_density_kg_m2": args.surface_density,
		"membrane_stiffness_n_m": args.membrane_stiffness,
		"bending_rigidity_n_m": args.bending_rigidity,
		"poisson": args.poisson, "contact_thickness_m": args.contact_thickness,
	}
	if not reference and any(value is not None for value in overrides.values()):
		parser.error("material overrides require a reference profile")
	try:
		material = from_profile(profile, overrides) if reference else None
		strain_limit = constitutive_from_profile(profile) if reference else None
		if reference and (args.extension_limit is not None or args.strain_barrier_surface_stiffness is not None):
			if strain_limit is None:
				raise ValueError("strain barrier overrides require a strain-limited material profile")
			strain_limit = replace(strain_limit,
				limit=args.extension_limit if args.extension_limit is not None else strain_limit.limit,
				surface_stiffness_n_m=args.strain_barrier_surface_stiffness
				if args.strain_barrier_surface_stiffness is not None else strain_limit.surface_stiffness_n_m)
		if not reference and args.strain_barrier_surface_stiffness is not None:
			raise ValueError("surface strain barrier overrides require a reference profile")
		material_metadata = material.metadata(strain_limit) if reference else None
	except (ValueError, TypeError) as error:
		parser.error(str(error))
	args.extension_limit = args.extension_limit if args.extension_limit is not None else 1.06
	args.rows = args.rows if args.rows is not None else (
		math.ceil(profile["height_m"] * args.columns / (math.pi * profile["diameter_m"])) + 1
		if reference else 60)
	args.dt = args.dt if args.dt is not None else (1 / 240 if reference else 0.01)
	args.floor = args.floor if args.floor is not None else (not reference or strain_limit is not None)
	args.contact_activation = args.contact_activation if args.contact_activation is not None else (
		profile.get("contact_activation_m", material.contact_thickness_m / 4) if reference else 0.001)
	if not math.isfinite(args.dt) or args.dt <= 0:
		parser.error("dt must be finite and positive")
	if not math.isfinite(args.pn_tolerance) or args.pn_tolerance <= 0:
		parser.error("PN tolerance must be finite and positive")
	if not math.isfinite(args.contact_activation) or args.contact_activation <= 0:
		parser.error("contact activation must be finite and positive")
	if args.perturbation_amplitude is not None and (
		not reference or not math.isfinite(args.perturbation_amplitude) or args.perturbation_amplitude < 0):
		parser.error("perturbation amplitude must be finite, nonnegative, and used with a reference")
	if reference and args.initial_bend_degrees is None and args.perturbation_amplitude is None:
		args.initial_bend_degrees = profile.get("initial_bend_degrees")
	if args.initial_bend_degrees is not None and not isinstance(args.initial_bend_degrees, (int, float)):
		parser.error("initial bend must be numeric")
	if args.initial_bend_degrees is not None and not math.isfinite(args.initial_bend_degrees):
		parser.error("initial bend must be finite")
	if args.frames < 1 or args.columns < 4 or args.rows < 3:
		parser.error("positive frames, at least four columns and three rows required")
	if not math.isfinite(args.extension_limit) or args.extension_limit <= 1:
		parser.error("extension limit must be finite and greater than 1")
	if args.arms and (args.prescribed_pressure_pa is not None or args.air_config is not None):
		parser.error("--arms works with --air-chain-config (the lumped pressure adapter assumes one tube)")
	upstream = args.upstream.resolve()
	air_config = json.loads(args.air_config.read_text()) if args.air_config else None
	chain_config = json.loads(args.air_chain_config.read_text()) if args.air_chain_config else None
	module_dir = args.air_module_dir.resolve() if args.air_module_dir else upstream.parent / "air-build"
	output = args.output.resolve()
	output.mkdir(parents=True, exist_ok=True)
	if any(output.glob("shell*.obj")):
		parser.error("use a fresh output directory to avoid mixing recorded experiments")
	mesh = output / "tube.obj"
	if profile:
		vertices, faces, geometry_report = generate(profile, args.columns, args.rows)
		if args.arms:
			from armed_geometry import add_arms, check_mesh
			arm_settings = {key: value for key, value in (
				("angle_deg", args.arm_angle), ("height_fraction", args.arm_height_fraction),
				("length_fraction", args.arm_length_fraction), ("diameter_fraction", args.arm_diameter_fraction),
				("outlet_radius_fraction", args.arm_outlet_radius_fraction))
				if value is not None}
			try:
				vertices, faces, arms_report = add_arms(vertices, faces, geometry_report, args.columns, args.rows, arm_settings)
				mesh_check = check_mesh(vertices, faces, arms_report, args.columns, args.rows)
			except ValueError as error:
				parser.error(str(error))
			head = arms_report["torso_grid"][args.rows-1]
			geometry_report.update({
				"arms": {key: value for key, value in arms_report.items() if key != "torso_grid"},
				"torso_grid": arms_report["torso_grid"],
				"surface_area_m2": mesh_check["surface_area_m2"], "vertices": len(vertices),
				"triangles": len(faces), "boundary_loops": 4, "outlet_vertex_indices": head,
			})
		collar_rows = 0
		if args.base_collar_height:
			if not math.isfinite(args.base_collar_height) or args.base_collar_height < 0:
				parser.error("--base-collar-height must be >= 0")
			cap_segments = int(profile.get("cap_radial_segments", 0)) if geometry_report.get("outlet_shape") == "flat_cap" else 0
			row_spacing = float(profile["height_m"]) / (args.rows - 1 - cap_segments)
			collar_rows = int(round(args.base_collar_height / row_spacing))
			if args.arms and collar_rows >= int(arms_report["slot_row"]) - 1:
				parser.error("--base-collar-height reaches the arm slots")
			if collar_rows >= args.rows // 2:
				parser.error("--base-collar-height covers too much of the tube")
			geometry_report["base_vertex_indices"] = list(range(args.columns * (collar_rows + 1)))
			geometry_report["base_collar"] = {"requested_height_m": args.base_collar_height,
				"rows": collar_rows, "height_m": collar_rows * row_spacing,
				"note": "torso rings up to this height above the inlet are fixed (rigid sleeve/band)"}
		if reference:
			elevation = 0.45 if args.floor else 0.0
			vertices = [(x, y + elevation, z) for x, y, z in vertices]
			geometry_report.update({
				"reference_family": profile["reference_family"],
				"case_id": profile["name"], "material": material_metadata,
				"fabric_mass_kg": material.surface_density_kg_m2 * geometry_report["surface_area_m2"],
				"inlet_elevation_m": elevation, "floor": args.floor,
				"dt_s": args.dt, "gravity_m_s2": 9.80665,
			})
		write_obj(mesh, vertices, faces)
	else:
		if args.arms:
			parser.error("--arms requires a profile")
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
	class AcceptedStepSimulation(FEMDiscreteShellBase):
		adapter = None
		def advance_one_frame(self, f):
			# Upstream's frame loop with a round-off tolerance. frame_dt / dt = 8 is
			# exact in theory, but the remainder after the full steps came out a
			# hair above dt, so upstream split the last step into two halves every
			# frame. A periodic step-length change excites the step-size-dependent
			# coupling (sealed gas bands within a native step) 30 times a second.
			from JGSL import TIMER_FLUSH, Get_Parameter
			remain_dt = self.frame_dt
			tol = 1e-9*self.dt
			while remain_dt > tol:
				if remain_dt > self.dt*2+tol:
					current_dt = self.dt
				elif remain_dt > self.dt+tol:
					current_dt = remain_dt/2
				else:
					current_dt = remain_dt
				self.advance_one_time_step(current_dt)
				print("Advance dt with %.2e" % current_dt)
				remain_dt -= current_dt
				TIMER_FLUSH(f, self.frame_num, self.frame_dt-remain_dt, self.frame_dt)
				if Get_Parameter("Terminate", False):
					break
		def native_step(self, h):
			# Fabric damping/hysteresis are lagged on the state at the start of each native step.
			if getattr(self, 'fabric_lagged', False):
				self.fabric_jgsl.Set_Fabric_Step_Start(self.X, h)
			super(AcceptedStepSimulation, self).advance_one_time_step(h)

		def advance_one_time_step(self, dt, depth=0):
			nominal_dt = self.dt
			self.dt = dt
			try:
				control = getattr(self.adapter, 'step_control', None) if self.adapter else None
				if control and control['enabled'] and depth < self.control_depth:
					# Recently needed this depth: split without trying the larger step.
					self.advance_one_time_step(dt/2, depth+1)
					self.advance_one_time_step(dt/2, depth+1)
					return
				if control and control['enabled'] and depth < control['max_halvings']:
					# Step control: snapshot, step, check the coupling; on failure restore
					# and redo the step as two halves (see AirChainAdapter.check_step).
					jgsl = self.adapter.jgsl
					jgsl.Save_Mechanics_State(self.X, self.nodeAttr)
					kappa_s, kappa = [self.kappa_s[i] for i in range(2)], [self.kappa[i] for i in range(3)]
					state = self.adapter.save_state()
					self.adapter.advance(dt, self.native_step)
					mismatch = self.adapter.check_step()
					if mismatch is not None and mismatch > control['max_mismatch_pa']:
						jgsl.Restore_Mechanics_State(self.X, self.nodeAttr)
						self.kappa_s, self.kappa = Vector2d(*kappa_s), Vector3d(*kappa)
						self.adapter.restore_state(state)
						self.rejected_steps.append({'dt_s': dt, 'mismatch_pa': mismatch, 'depth': depth})
						self.control_depth, self.control_successes = max(self.control_depth, depth+1), 0
						print("Step control: coupling mismatch %.0f Pa, redoing dt %.2e as two halves" % (mismatch, dt))
						self.advance_one_time_step(dt/2, depth+1)
						self.advance_one_time_step(dt/2, depth+1)
						return
				elif self.adapter:
					self.adapter.advance(dt, self.native_step)
				else:
					self.native_step(dt)
				self.native_step_durations.append(self.dt)
				self.barrier_coefficients.append(self.kappa_s[0])
				if control and control['enabled'] and depth == self.control_depth and depth > 0:
					# Try the next larger step again after 8 accepted steps at this depth.
					self.control_successes += 1
					if self.control_successes >= 8:
						self.control_depth, self.control_successes = depth-1, 0
			finally:
				self.dt = nominal_dt

	sim = AcceptedStepSimulation("double", 3)
	sim.native_step_durations = []
	sim.rejected_steps = []
	sim.control_depth, sim.control_successes = 0, 0
	sim.barrier_coefficients = []
	sim.output_folder = str(output) + os.sep
	sim.dt = args.dt
	sim.frame_dt = 1 / 30
	sim.frame_num = args.frames
	sim.withCollision = True
	sim.mu = 0.3
	sim.PNTol = args.pn_tolerance
	mesh_range = sim.add_shell_3D(str(mesh), Vector3d(0, 0, 0), Vector3d(0, 0, 0), Vector3d(0, 1, 0), 0)
	# DBC selection is relative to the mesh bounding box; select only the base ring.
	sim.set_DBC_with_range(Vector3d(-0.1, -0.1, -0.1), Vector3d(1.1, 1.1, 1.1),
				Vector3d(0, 0, 0), Vector3d(0, 0, 0), Vector3d(0, 1, 0), 0,
				Vector4i(0, 0, args.columns * (1 + (collar_rows if profile else 0)), -1))
	floor_mesh = output / "floor.obj"
	floor_height = 0.0 if reference else -0.001
	if args.floor:
		floor_extent = max(3.0, geometry_report["height_m"]) if reference else 3.0
		floor_mesh.write_text(
			f"v {-floor_extent} {floor_height} {-floor_extent}\n"
			f"v {floor_extent} {floor_height} {-floor_extent}\n"
			f"v {floor_extent} {floor_height} {floor_extent}\n"
			f"v {-floor_extent} {floor_height} {floor_extent}\nf 1 3 2\nf 1 4 3\n")
		floor_range = sim.add_shell_3D(str(floor_mesh), Vector3d(0, 0, 0),
								Vector3d(0, 0, 0), Vector3d(0, 1, 0), 0)
		sim.set_DBC_with_range(Vector3d(-0.1, -0.1, -0.1), Vector3d(1.1, 1.1, 1.1),
						   Vector3d(0, 0, 0), Vector3d(0, 0, 0), Vector3d(0, 1, 0), 0, floor_range)
	thickness = 0.0002
	density = 0.083 / thickness
	youngs = 3e6
	poisson = 0.3
	membrane_multiplier = 0.01 if args.mode == "strain-limited" else 1.0
	if reference:
		initialize(sim, material, activation_distance=args.contact_activation, strain_limit=strain_limit)
		import JGSL as fabric_jgsl
		fabric_settings = fabric_from_profile(profile, args)
		if not hasattr(fabric_jgsl, "Set_Fabric_Tension_Field"):
			if fabric_settings["membrane"] != "neo-hookean" or fabric_settings["hysteresis"] or fabric_settings["viscous_beta_s"]:
				raise SystemExit("This JGSL build has no fabric mechanics: run patch_cipc_gas.py and rebuild JGSL "
					"(or pass --membrane-model neo-hookean --fabric-hysteresis 0)")
		else:
			fabric_jgsl.Set_Fabric_Tension_Field(fabric_settings["membrane"] == "tension-field")
			fabric_jgsl.Set_Fabric_Tension_Field_Smoothing(fabric_settings["tension_field_smoothing"])
			fabric_jgsl.Set_Fabric_Hysteresis(fabric_settings["hysteresis"], fabric_settings["hysteresis_stretch_eps"])
			fabric_jgsl.Set_Fabric_Hysteresis_Form(fabric_settings["hysteresis_form"] == "lagged", fabric_settings["hysteresis_rate_eps_per_s"])
			fabric_jgsl.Set_Fabric_Damping(fabric_settings["viscous_beta_s"])
			sim.fabric_jgsl = fabric_jgsl
			sim.fabric_lagged = bool(fabric_settings["hysteresis"] or fabric_settings["viscous_beta_s"])
		# The floor is a fixed obstacle, not an additional fabric specimen.
		if args.floor:
			exclude_fixed_obstacle_gravity(sim, range(len(vertices), len(vertices) + 4))
	else:
		sim.initialize(density, youngs * membrane_multiplier, poisson, thickness, 0)
		sim.bendingStiffMult = 0.1 / membrane_multiplier
		# edgeInfo[0] is the upstream hinge rest angle; a sewn sheet has zero rest curvature.
		for i in range(len(sim.edgeInfo)):
			hinge = sim.edgeInfo[i]
			sim.edgeInfo[i] = Vector3d(0, hinge[1], hinge[2])
		sim.kappa_s = Vector2d(1e3, 0) if args.mode == "strain-limited" else Vector2d(0, 0)
		sim.s = Vector2d(args.extension_limit, 0)
		sim.initialize_OIPC(args.contact_activation, thickness)
	# Smooth centerline bend avoids a discontinuous rotation next to the fixed cuff.
	lines = mesh.read_text().splitlines()
	amplitude = args.perturbation_amplitude if args.perturbation_amplitude is not None else 0.01
	bend_degrees = args.initial_bend_degrees
	bend_azimuth = args.initial_bend_azimuth
	if bend_azimuth is None:
		bend_azimuth = float(profile.get("initial_bend_azimuth_degrees", 0.0)) if reference else 0.0
	if not math.isfinite(bend_azimuth):
		parser.error("--initial-bend-azimuth must be finite")
	if not reference and bend_degrees is None:
		bend_degrees = 1.0
	if bend_degrees is not None:
		# With a base collar the bend starts at its top (the collar stays vertical and fixed).
		collar_h = geometry_report.get("base_collar", {}).get("height_m", 0.0) if profile else 0.0
		bend_base = (elevation if reference else 0) + collar_h
		bend_height = geometry_report["height_m"] - collar_h
		initial_vertices = bend_vertices(vertices, bend_height, bend_base, bend_degrees, bend_azimuth,
			0.5*float(profile["diameter_m"]) if reference else 0.0)
		if collar_h:
			fixed_count = args.columns * (collar_rows + 1)
			initial_vertices[:fixed_count] = vertices[:fixed_count]
		if args.arms and bend_degrees:
			initial_vertices = carry_arms_rigidly(vertices, initial_vertices, arms_report, bend_height,
				bend_base, bend_degrees, bend_azimuth, 0.5*float(profile["diameter_m"]))
	else:
		initial_vertices = [(x + amplitude * profile["diameter_m"] * math.sin(
			math.pi * (y - elevation) / (2 * profile["height_m"])), y, z)
			for x, y, z in vertices]
	for i, (px, py, z) in enumerate(initial_vertices):
		lines[i] = f"v {px:.17g} {py:.17g} {z:.17g}"
	# Reorder vertices ahead of faces and retain both components' topology.
	initial = output / "initial.obj"
	floor_lines = floor_mesh.read_text().splitlines()[:4] if args.floor else []
	floor_faces = [f"f {len(vertices)+1} {len(vertices)+3} {len(vertices)+2}",
		f"f {len(vertices)+1} {len(vertices)+4} {len(vertices)+3}"] if args.floor else []
	initial.write_text("\n".join(lines[:len(vertices)] + floor_lines +
		lines[len(vertices):] + floor_faces) + "\n")
	sim.load_frame(str(initial))
	if chain_config is not None:
		from air_chain_adapter import AirChainAdapter
		cap_rows = int(geometry_report.get("profile", {}).get("cap_radial_segments", 0)) \
			if geometry_report.get("outlet_shape") == "flat_cap" else 0
		layout = None
		if args.arms:
			from armed_geometry import ArmedLayout
			layout = ArmedLayout(args.columns, args.rows, faces, arms_report, bands=chain_config.get("bands", 8),
				arm_bands=chain_config.get("arm_bands", 8), cap_rows=chain_config.get("cap_rows", cap_rows))
			geometry_report["face_bands"] = layout.face_bands().tolist()
			geometry_report["arms"]["band_ranges"] = [[layout.arm_offset[a], layout.arm_offset[a]+len(layout.arm_cuts[a])-1]
				for a in range(len(layout.arms))]
			geometry_report["arms"]["shoulder_band"] = layout.shoulder
		sim.adapter = AirChainAdapter(sim, mesh, args.columns, args.rows, config=chain_config, cap_rows=cap_rows,
			layout=layout)
		# Stream each step's air record so a cancelled run keeps its history.
		sim.adapter.records_path = output / "coupling.jsonl"
		sim.adapter.records_path.write_text("")
	elif args.prescribed_pressure_pa is not None or air_config is not None:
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
		"solver_pn_tolerance": sim.PNTol,
		"frame_dt_s": sim.frame_dt, "frames": args.frames,
		"vertices": len(vertices), "base_attachment": True, "floor": args.floor,
		"floor_height_m": floor_height if args.floor else None, "bending_reference": "flat",
		"initial_tip_tangent_lean_degrees": 1.0,
		"initial_perturbation": "smooth centerline bend",
		"pressure": sim.adapter is not None,
		"pressure_formulation": (("axial air chain, implicit gas bands" if chain_config.get("implicit_pressure")
			else "axial air chain, staggered lagged band traction") if chain_config is not None else "staggered lagged fabric traction") if sim.adapter else None,
		"air_chain_config": chain_config,
		"air_config": air_config, "prescribed_pressure_pa": args.prescribed_pressure_pa,
		"warning": "Prototype parameters, not measured fabric."
	}
	if reference:
		native = native_material(material, strain_limit)
		metadata.update({
			**material_metadata, "material": material_metadata,
			"case_id": profile["name"], "reference_family": profile["reference_family"],
			"material_overrides": {key: value for key, value in overrides.items() if value is not None},
			"mode": "reference", "membrane_multiplier": 1.0,
			"youngs_pa": native.youngs, "poisson": material.poisson,
			"thickness_m": native.reference_thickness_m, "density_kg_m3": native.density,
			"fabric_mass_kg": material.surface_density_kg_m2 * geometry_report["surface_area_m2"],
			"floor": args.floor, "floor_height_m": floor_height if args.floor else None,
			"inlet_elevation_m": elevation, "contact_activation_m": args.contact_activation,
			"physical_fabric_vertex_indices": list(range(len(vertices))),
			"fixed_obstacle_vertex_indices": list(range(len(vertices), len(vertices) + 4)) if args.floor else [],
			"obstacle_mass_convention": "auxiliary backend diagonal; excluded from physical fabric mass",
			"initial_tip_tangent_lean_degrees": None,
			"initial_perturbation": "sinusoidal centerline offset",
			"perturbation_amplitude_diameters": amplitude,
			"gravity_m_s2": 9.80665,
			"provenance": profile.get("provenance", {}),
			"fabric_mechanics": {**fabric_settings,
				"membrane_note": "tension-field: relaxed Neo-Hookean (no stress in compression; wrinkling), FABRIC.h",
				"hysteresis_note": "internal friction ~ lagged principal tension; RT = (1-mu)/(1+mu); Singha & Behera 2018 RT 63-74 %"},
			**({"membrane_energy": "tension-field relaxed Neo-Hookean (FABRIC.h) plus coupled upper singular-value barrier"}
				if fabric_settings["membrane"] == "tension-field" else {}),
			"sensitivity_envelope": profile.get("sensitivity_envelope"),
			"warning": "Declared reference assumptions; not product calibration.",
		})
	if bend_degrees is not None:
		metadata.update({
			"initial_tip_tangent_lean_degrees": bend_degrees,
			"initial_perturbation": "smooth centerline bend" if bend_degrees else "none",
			"initial_bend_azimuth_degrees": bend_azimuth if bend_degrees else None,
			"perturbation_amplitude_diameters": None,
			"initial_shape_is_rest_shape": False,
		})
	(output / "metadata.json").write_text(json.dumps(metadata, indent=2))
	initial_barrier_coefficient = sim.kappa_s[0]
	sim.run()
	if sim.adapter:
		(output / "coupling.json").write_text(json.dumps(sim.adapter.records, indent=2))
	barrier_range = [min([initial_barrier_coefficient] + sim.barrier_coefficients),
		max([initial_barrier_coefficient] + sim.barrier_coefficients)]
	metadata.update({
		"accepted_time_s": sim.t,
		"native_integrated_time_s": math.fsum(sim.native_step_durations),
		"native_step_count": len(sim.native_step_durations),
		"step_control_rejections": len(sim.rejected_steps),
		"step_control_rejected": sim.rejected_steps[:200],
		"native_substep_dt_range_s": [min(sim.native_step_durations), max(sim.native_step_durations)],
		"strain_barrier_initial_coefficient_pa": initial_barrier_coefficient,
		"strain_barrier_final_coefficient_pa": sim.kappa_s[0],
		"strain_barrier_observed_coefficient_range_pa": barrier_range,
		"strain_barrier_adaptation_observed": barrier_range[0] != barrier_range[1],
		"strain_barrier_observation_scope": "after accepted native substeps; not within-substep transitions",
	})
	(output / "metadata.json").write_text(json.dumps(metadata, indent=2))
	if reference:
		assembled_mass = sum(sim.massMatrix[3*i, 3*i] for i in range(len(vertices)))
		expected_mass = metadata["fabric_mass_kg"]
		if abs(assembled_mass / expected_mass - 1) > 1e-6:
			raise RuntimeError("Assembled fabric mass does not match the reference mesh")
		records = []
		fixed = geometry_report["base_vertex_indices"]
		# Compare like-for-like serialized coordinates; the backend OBJ writer rounds.
		initial_points = read_vertices(output / "shell0.obj")
		for frame in range(args.frames + 1):
			points = read_vertices(output / f"shell{frame}.obj")
			minimum, maximum = stretch_range(vertices, points[:len(vertices)], faces)
			pin_error = max(abs(points[i][axis] - initial_points[i][axis])
							for i in fixed for axis in range(3))
			if pin_error > 1e-8:
				raise RuntimeError(f"Reference cuff moved in frame {frame}")
			if args.floor:
				floor_error = max(abs(points[i][axis] - initial_points[i][axis])
								  for i in range(len(vertices), len(vertices)+4) for axis in range(3))
				if floor_error > 1e-8:
					raise RuntimeError(f"Fixed floor moved in frame {frame}")
			records.append({"frame": frame, "time_s": frame * sim.frame_dt,
				"minimum_principal_stretch": minimum, "maximum_principal_stretch": maximum,
				"cuff_error_m": pin_error})
		(output / "diagnostics.json").write_text(json.dumps({
			"fabric_mass_kg": assembled_mass, "expected_fabric_mass_kg": expected_mass,
			"accepted_time_s": sim.t, "pn_iterations": sim.PNIterCount,
			"pin_check_reference": "decoded backend frame 0; limited by OBJ precision",
			"frames": records, "physical_contact_validation": "see structural contact fixture",
		}, indent=2))


if __name__ == "__main__":
	main()
