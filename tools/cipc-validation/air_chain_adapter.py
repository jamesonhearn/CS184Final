"""Coupling of the axial air chain to native C-IPC steps.

Explicit mode (default, same contract as PressureAdapter): advance the air,
write band pressure loads into bodyForce, take one native step. Loads lag one
step; this is unstable once the tube is split into small bands (AIR-CHAIN.md).

Implicit mode (config "implicit_pressure": true; needs C-IPC patched with
patch_cipc_gas.py): advance the air, then register each band's mass, volume
and load directions with C-IPC as an isothermal gas energy, so the native
solve sees pressure respond to its own volume change. No bodyForce loads.

Outside air (config "outside_air": {...}; implicit mode only, needs the same
patch): air added mass and normal drag on every wall vertex, registered with
C-IPC as quadratic per-vertex terms (normal_air.py has the physics).

Momentum flux (config "momentum_flux": true): the force of the air moving
along the curved tube (centrifugal and Coriolis terms of pipe flow, including
the fast jet turning at a kink) is added to bodyForce for the coming step,
lagged like the explicit pressure loads (air_chain.momentum_band_forces has
the physics).

Records stream to `records_path` (JSON lines) when it is set, so a cancelled
run keeps its air history.
"""
import math
from pathlib import Path
import numpy as np
import copy
import json
import os
from air_chain import AirChain, ChainParams, TubeLayout, momentum_band_forces, distribute_band_forces, ring_vector_area, wall_suction_pressure, capped_suction_k0
from normal_air import NormalAir


class AirChainAdapter:
	def __init__(self, sim, mesh_path, columns, rows, *, config=None, cap_rows=0, layout=None):
		"""layout: a prebuilt band layout (e.g. armed_geometry.ArmedLayout); otherwise
		a single-tube TubeLayout is built from the mesh's faces."""
		from JGSL import surface_positions
		self.snapshot = surface_positions
		self.sim = sim
		config = dict(config or {})
		if layout is not None:
			self.layout = layout
			self.count = layout.vertex_count
		else:
			self.count = columns*rows
			faces = []
			for line in Path(mesh_path).read_text().splitlines():
				if line.startswith('f '):
					ids = [int(v.split('/')[0])-1 for v in line.split()[1:]]
					if len(ids) != 3 or any(i < 0 or i >= self.count for i in ids):
						raise ValueError('Air-chain mesh must contain only fabric triangles')
					faces.append(ids)
			self.layout = TubeLayout(columns, rows, faces, bands=config.get('bands', 8),
				cap_rows=config.get('cap_rows', cap_rows))
		self.params = ChainParams.from_dict(config)
		self.implicit = bool(config.get('implicit_pressure', False))
		self.outside_settings = config.get('outside_air')
		if self.outside_settings is not None and not self.implicit:
			raise ValueError('outside_air needs "implicit_pressure": true (it is an implicit C-IPC term)')
		if self.implicit:
			import JGSL
			needed = ['Clear_Gas_Bands', 'Add_Gas_Band', 'StdVectorXi', 'StdVectorXd']
			if self.outside_settings is not None:
				needed += ['Clear_Normal_Air', 'Set_Normal_Air']
			missing = [name for name in needed if not hasattr(JGSL, name)]
			if missing:
				raise RuntimeError('This configuration needs C-IPC rebuilt after the current patch_cipc_gas.py; missing ' + ', '.join(missing))
			self.jgsl = JGSL
			self.jgsl.Clear_Gas_Bands()
			# Gas-band Hessian: rank-one terms applied by Woodbury in the linear solve
			# ("low_rank", needs the current patch) or as dense blocks ("dense").
			mode = config.get('gas_hessian', 'low_rank')
			if mode not in ('low_rank', 'dense'):
				raise ValueError('gas_hessian must be "low_rank" or "dense"')
			if hasattr(JGSL, 'Set_Gas_Low_Rank'):
				JGSL.Set_Gas_Low_Rank(mode == 'low_rank')
				self.gas_hessian = mode
			else:
				self.gas_hessian = 'dense (JGSL built without the low-rank solve)'
			if hasattr(JGSL, 'Clear_Normal_Air'):
				self.jgsl.Clear_Normal_Air()
		# Gas coupling inside the native step: "sealed" holds each band's air mass
		# fixed for the step; "network" gives the fabric the air network's linear
		# pressure response over the step (AirChain.predict_response), so air can
		# move between bands and out of the outlets while the walls move.
		self.gas_coupling = config.get('gas_coupling', 'sealed')
		if self.gas_coupling not in ('sealed', 'network'):
			raise ValueError('gas_coupling must be "sealed" or "network"')
		if self.gas_coupling == 'network':
			if not self.implicit:
				raise ValueError('gas_coupling "network" needs "implicit_pressure": true')
			if self.params.integrator != 'implicit':
				raise ValueError('gas_coupling "network" needs "integrator": "implicit"')
			if not hasattr(self.jgsl, 'Set_Gas_Network'):
				raise RuntimeError('gas_coupling "network" needs C-IPC rebuilt after the current patch_cipc_gas.py; missing Set_Gas_Network')
			if self.gas_hessian != 'low_rank':
				raise ValueError('gas_coupling "network" needs the low-rank gas solve (gas_hessian "low_rank")')
		# Linearize the in-step air response about the volumes the walls are heading
		# to (previous step's rate extrapolated over this step) rather than the
		# start-of-step volumes; folds change band volumes by large fractions.
		self.network_predictor = bool(config.get('gas_network_predictor', False))
		# Bands whose network self-stiffness is at least this fraction of the
		# sealed value get the nonlinear trapped-air term (1 disables it).
		self.trapped_threshold = float(config.get('gas_trapped_threshold', 0.5))
		# Throat areas the walls are heading to (previous step's rate over this
		# step) for the in-step response: an arm fold closes a throat within a step
		# or two, and the air column behind it surges; linearizing at the
		# start-of-step opening let the fabric miss that surge until the next step.
		self.throat_predictor = bool(config.get('gas_throat_predictor', True))
		# Band volume in the native gas term: "exact" (the closed band surface the
		# air model measures, re-evaluated at every Newton iterate) or "linear"
		# (V0 + n.dx with start-of-step load vectors n; the earlier behaviour).
		self.gas_volume = config.get('gas_volume', 'exact')
		if self.gas_volume not in ('exact', 'linear'):
			raise ValueError('gas_volume must be "exact" or "linear"')
		if self.implicit and self.gas_volume == 'exact' and not hasattr(self.jgsl, 'Set_Gas_Band_Surface'):
			raise RuntimeError('gas_volume "exact" (the default) needs C-IPC rebuilt after the current patch_cipc_gas.py '
				'(missing Set_Gas_Band_Surface); rebuild, or set "gas_volume": "linear" for the old behaviour')
		self.band_surfaces = self._band_surfaces() if (self.implicit and self.gas_volume == 'exact') else None
		if self.band_surfaces is not None:
			self.layout.volume_fallback = False
		# Bernoulli wall suction at narrowings (GAS_BANDS.h): the fabric of a
		# throat feels the static pressure of the accelerated air there, not the
		# band pressure. Implicit C-IPC term; needs the same rebuild.
		self.wall_suction = bool(config.get('wall_suction', True)) and self.implicit
		# Wall loads of the conveyed flow that the band (plenum) pressures miss
		# (see wall_flow_loads): 'static_pressure' (walls feel p - 1/2 rho U^2)
		# and 'wall_shear' (Darcy friction traction along the flow). Off by default.
		# Air pre-flow (s): before the first coupled step the air runs through the
		# initial (held) figure at the blower's starting speed until it is steady, as
		# for a blower started long before t = 0 with the tube held up; avoids the
		# start-up surge of air at rest meeting a running blower. 0 = air at rest.
		self.preflow_s = float(config.get('preflow_s', 0.0))
		if not (math.isfinite(self.preflow_s) and self.preflow_s >= 0):
			raise ValueError('preflow_s must be >= 0')
		flow = config.get('wall_flow_loads', False)
		if isinstance(flow, dict):
			unknown = set(flow)-{'static_pressure', 'wall_shear', 'comment'}
			if unknown:
				raise ValueError('Unknown wall_flow_loads settings: ' + ', '.join(sorted(unknown)))
			self.wall_static = bool(flow.get('static_pressure', True))
			self.wall_shear = bool(flow.get('wall_shear', True))
		else:
			self.wall_static = self.wall_shear = bool(flow)
		if self.wall_static and self.gas_coupling != 'network':
			raise ValueError('wall_flow_loads static_pressure needs gas_coupling "network"')
		if self.wall_suction and not hasattr(self.jgsl, 'Add_Gas_Suction_Ring'):
			raise RuntimeError('wall_suction (default on) needs C-IPC rebuilt after the current patch_cipc_gas.py '
				'(missing Add_Gas_Suction_Ring); rebuild, or set "wall_suction": false')
		self.suction_layout = self.layout.suction_rings() if self.wall_suction else None
		self.suction_cap = float(config.get('suction_cap_pa', self.params.p_fan_max))
		# Step control (tube.py): after each native step a trial air step checks the
		# pressure the fabric felt against the air's; above max_mismatch_pa the step
		# is restored and redone as two halves (at most max_halvings deep). The
		# in-step air response is linear in the band volume change, which fails when
		# a band changes volume by a large fraction within one step (collapsing
		# arms: 60-75 % in 4 ms gave felt +41 kPa against -57 Pa).
		control = config.get('step_control', {})
		if control is False:
			control = {'enabled': False}
		unknown = set(control)-{'enabled', 'max_mismatch_pa', 'max_halvings', 'comment'}
		if unknown:
			raise ValueError('Unknown step_control settings: ' + ', '.join(sorted(unknown)))
		self.step_control = {'enabled': bool(control.get('enabled', True)) and self.implicit and self.gas_coupling == 'network',
			'max_mismatch_pa': float(control.get('max_mismatch_pa', 100.0)), 'max_halvings': int(control.get('max_halvings', 3))}
		if self.step_control['enabled'] and not hasattr(self.jgsl, 'Save_Mechanics_State'):
			raise RuntimeError('step_control (default on) needs C-IPC rebuilt after the current patch_cipc_gas.py '
				'(missing Save_Mechanics_State); rebuild, or set "step_control": false')
		self.last_felt = None
		self.previous_throats = None
		self.predicted_throats = None
		self.predicted_dV = None
		self.network_state = None
		self.records_path = None
		momentum = config.get('momentum_flux', False)
		if isinstance(momentum, dict):
			unknown = set(momentum)-{'max_jet_speed_m_s', 'spread_diameters', 'coriolis', 'centrifugal', 'centrifugal_scale', 'face_speed', 'energy_feedback', 'jet_wander_deg', 'jet_wander_time_s', 'jet_wander_seed', 'comment'}
			if unknown:
				raise ValueError('Unknown momentum_flux settings: ' + ', '.join(sorted(unknown)))
			self.momentum = True
			self.momentum_spread = float(momentum.get('spread_diameters', 0.0))
			self.momentum_coriolis = bool(momentum.get('coriolis', True))
			self.momentum_centrifugal = bool(momentum.get('centrifugal', True))
			# Diagnostic multiplier on the turning (centrifugal) load, default 1.
			self.momentum_centrifugal_scale = float(momentum.get('centrifugal_scale', 1.0))
			# Outlet jet wander (turbulent jets and flapping outlet lips do not leave
			# exactly along the outlet axis): each outlet direction is tilted by a
			# seeded random angle (rms jet_wander_deg per lateral axis, correlation
			# time jet_wander_time_s), so the jet reaction gets a fluctuating side
			# component ~ mdot v theta. 0 = jets along the outlet axis (default).
			self.jet_wander_deg = float(momentum.get('jet_wander_deg', 0.0))
			self.jet_wander_time = float(momentum.get('jet_wander_time_s', 0.3))
			self.jet_wander_seed = int(momentum.get('jet_wander_seed', 7))
			self.momentum_face_speed = momentum.get('face_speed', 'section')
			self.momentum_feedback = bool(momentum.get('energy_feedback', True))
			cap = momentum.get('max_jet_speed_m_s')
		else:
			self.momentum = bool(momentum)
			cap = None
		# Default cap: Mach 0.3, the low-Mach limit the chain's isothermal model assumes.
		self.max_jet_speed = float(cap) if cap is not None else 0.3*math.sqrt(1.4*self.params.R*self.params.T)
		self.base = list(sim.bodyForce)
		if len(self.base) < 3*self.count:
			raise ValueError('C-IPC bodyForce is shorter than the fabric nodal force vector')
		self.base[3*self.count:] = [0.0]*(len(self.base)-3*self.count)
		self.records = []
		self.failed = False
		self.reset()

	def _band_surfaces(self):
		"""Per band: vertex ids (fabric and cap vertices), the closed surface as
		local triangles over vertices and ring centres, and the rings."""
		out = []
		for k in range(self.layout.count):
			faces, caps = self.layout.band_surface(k)
			faces = np.asarray(faces, dtype=int)
			verts = np.unique(np.concatenate([faces.ravel()]+[np.asarray(r, dtype=int) for r, _ in caps]))
			local = {int(v): i for i, v in enumerate(verts)}
			tri = [local[int(v)] for v in faces.ravel()]
			ring_start, ring_vert = [0], []
			nv = len(verts)
			for r, (ring, side) in enumerate(caps):
				ring = [local[int(v)] for v in ring]
				ring_vert += ring
				ring_start.append(len(ring_vert))
				c = nv+r
				for i in range(len(ring)):
					a, b = ring[i], ring[(i+1) % len(ring)]
					tri += [c, a, b] if side > 0 else [c, b, a]
			face_verts = np.unique(faces)
			out.append({'verts': verts, 'tri': tri, 'ring_start': ring_start, 'ring_vert': ring_vert,
				'fabric': np.searchsorted(verts, face_verts)})
		return out

	_STATIC_STATE = ('sim', 'jgsl', 'layout', 'snapshot', 'base', 'records', 'band_surfaces', 'suction_layout',
		'params', 'step_control', 'normal_air', '_measure_cache')

	def save_state(self):
		"""Everything advance() changes, for a step that step control may reject."""
		state = {k: copy.deepcopy(v) for k, v in self.__dict__.items() if k not in self._STATIC_STATE}
		state['_records'] = len(self.records)
		state['_records_bytes'] = os.path.getsize(self.records_path) if self.records_path is not None and os.path.exists(self.records_path) else None
		# Outside air: only its gust state (wind random stream) changes per step.
		state['_wind'] = copy.deepcopy(self.normal_air.wind) if self.normal_air is not None else None
		state['_air_previous'] = copy.deepcopy(self.normal_air.previous) if self.normal_air is not None else None
		return state

	def restore_state(self, state):
		state = dict(state)
		del self.records[state.pop('_records'):]
		size = state.pop('_records_bytes')
		if size is not None:
			with open(self.records_path, 'r+') as stream:
				stream.truncate(size)
		wind = state.pop('_wind')
		air_previous = state.pop('_air_previous', None)
		if self.normal_air is not None:
			self.normal_air.wind = copy.deepcopy(wind)
			self.normal_air.previous = copy.deepcopy(air_previous)
		for k, v in state.items():
			setattr(self, k, copy.deepcopy(v))
		self._measure_cache = None

	def check_step(self):
		"""Coupling check after a native step: the largest difference (Pa) between the
		pressure the fabric felt at the end of the step and what the air step for
		that motion gives (a trial on a copy of the air). None when there is nothing
		to compare (first step, no network coupling)."""
		if self.last_felt is None or self.gas_coupling != 'network':
			return None
		trial = copy.deepcopy(self.chain)
		geometry = self.measure(self.positions())
		try:
			record = trial.step(geometry, self.previous_dt, previous_volumes=self.previous_volumes, use_pending=True)
		except RuntimeError:
			return math.inf
		return float(np.abs(np.asarray(record['gauge_pressures_pa'])-self.last_felt).max())

	def positions(self):
		return np.array([[p[0], p[1], p[2]] for p in self.snapshot(self.sim.X)], dtype=float)

	def restore_loads(self, force=False):
		if not (force or getattr(self, 'loads_applied', True)):
			return  # nothing was written since the last restore
		for i, value in enumerate(self.base):
			self.sim.bodyForce[i] = value
		self.loads_applied = False

	def measure(self, x):
		"""layout.measure with a one-entry cache (end of one step = start of the next)."""
		cached = getattr(self, '_measure_cache', None)
		if cached is not None and cached[0].shape == x.shape and np.array_equal(cached[0], x):
			return cached[1]
		geometry = self.layout.measure(x)
		self._measure_cache = (x.copy(), geometry)
		return geometry

	def reset(self):
		"""Call only after restoring the mechanical state; recreates ambient air."""
		x = self.positions()
		self._measure_cache = None
		geometry = self.measure(x)
		self.chain = AirChain(self.params, geometry)
		if getattr(self, 'preflow_s', 0.0) > 0:
			h = 1/240
			for _ in range(int(math.ceil(self.preflow_s/h))):
				self.chain.time = -h  # hold the blower at its t = 0 speed
				self.chain.step(geometry, h)
			chain = self.chain
			chain.time = 0.0
			chain.m0 = float(chain.m.sum())
			chain.mass_in_total = chain.mass_out_total = 0.0
		self.previous_volumes = geometry['volumes']
		self.previous_throats = None
		self.previous_x = None
		self.previous_axes = None
		self.normal_air = None if self.outside_settings is None else NormalAir(
			self.outside_settings, self.layout, x, geometry['band_lengths'], self.params.rho_atm())
		self.records = []
		self.failed = False
		self.restore_loads(force=True)

	def advance(self, dt, advance_mechanics):
		if self.failed:
			raise RuntimeError('Coupled run failed; restore mechanics and reset before reuse')
		if not math.isfinite(dt) or dt <= 0:
			raise ValueError('Invalid coupling timestep')
		try:
			x = self.positions()
			geometry = self.measure(x)
			# The air step replays the wall motion of the previous native step
			# (previous_volumes -> current volumes), so it must span that step's
			# duration. Using the coming step's dt instead compressed a full step's
			# volume change into each half step that C-IPC takes to land on a frame
			# time (and stretched a half step's over the next full one), which put
			# a pressure spike and rebound at every frame boundary.
			air_dt = self.previous_dt if self.previous_x is not None else dt
			record = self.chain.step(geometry, air_dt, previous_volumes=self.previous_volumes,
				use_pending=self.gas_coupling == 'network')
			record['air_dt_s'] = air_dt
			if self.last_felt is not None:
				# Air pressure after the step against what the fabric felt at the end of it.
				record['coupling_mismatch_pa'] = float(np.abs(np.asarray(record['gauge_pressures_pa'])-self.last_felt).max())
			self.last_felt = None
			if self.previous_volumes is not None and air_dt > 0:
				current = np.asarray(geometry['volumes'], dtype=float)
				step = (current-np.asarray(self.previous_volumes, dtype=float))*(dt/air_dt)
				self.predicted_dV = np.clip(step, -0.5*current, 0.5*current)
			else:
				self.predicted_dV = None
			current_A = np.asarray(geometry['throat_areas'], dtype=float)
			if self.previous_throats is not None and air_dt > 0 and len(current_A):
				floor_A = self.params.min_area_fraction*self.chain.rest_throats
				trend = current_A+(current_A-self.previous_throats)*(dt/air_dt)
				self.predicted_throats = np.clip(trend, np.maximum(floor_A, 0.25*current_A), 1.5*current_A)
			else:
				self.predicted_throats = None
			self.previous_throats = current_A
			self.previous_volumes = geometry['volumes']
			self.restore_loads()
			momentum_loads = None
			if self.momentum:
				momentum_loads, info = self.momentum_loads(x, geometry, record, air_dt)
				record['momentum'] = info
			if self.wall_static or self.wall_shear:
				flow_loads, info = self.wall_flow_loads(x, geometry, record, air_dt)
				record['wall_flow'] = info
				momentum_loads = flow_loads if momentum_loads is None else momentum_loads+flow_loads
			if self.implicit:
				if momentum_loads is not None:
					self.apply_loads(momentum_loads)
				network_info = self.register_gas_bands(x, geometry, dt)
				if network_info is not None:
					record['gas_network'] = network_info
				if self.wall_suction:
					record['wall_suction'] = self.suction_info
				if self.normal_air is not None:
					record['outside_air'] = self.register_normal_air(x, dt, geometry)
				advance_mechanics(dt)
				x_end = self.positions()
				after = np.asarray(self.measure(x_end)['volumes'], dtype=float)
				floor = self.params.min_volume_fraction*self.chain.rest_volumes
				end = self.chain.pressures(after)
				record.update({'end_gauge_pressures_pa': end.tolist(),
					'pressure_state_convention': 'implicit gas bands; band mass fixed during the native step'})
				self.last_felt = end
				if self.network_state is not None:
					# The pressure the fabric felt at the end of the step (sealed value kept above for comparison).
					p0, S, V0, trapped, V_raw = self.network_state
					# C-IPC moved the fabric against the exact closed-volume change.
					felt = p0+S@(after-V_raw)
					# Trapped part: nonlinear law in place of its tangent.
					Va = np.maximum(V0+(after-V_raw), floor)
					felt += trapped*(1/Va-1/V0+(Va-V0)/V0**2)
					self.last_felt = felt
					record.update({'end_gauge_pressures_pa': felt.tolist(), 'end_sealed_gauge_pressures_pa': end.tolist(),
						'pressure_state_convention': 'implicit gas bands; network response of the air over the native step'})
				record['energy_j'] = self.energy_ledger(x, x_end, dt, momentum_loads, geometry, after, record)
				if momentum_loads is not None and getattr(self, 'momentum_feedback', True):
					# Energy feedback: the net work the momentum loads did on the fabric comes
					# out of the flow. Charge it to the blower as an extra pressure P/Q
					# (smoothed over ~20 ms; it swings sign within a whip). Without it the
					# air delivered its full flow and outlet energy while the fabric gained
					# up to ~80 W net (turning +199 W, Coriolis -119 W) on top.
					power = record['energy_j']['momentum']/dt
					a = min(1.0, dt/0.02)
					self.momentum_power = (1-a)*getattr(self, 'momentum_power', 0.0)+a*power
					q_fan = max(record['mass_in_kg']/max(record.get('air_dt_s', dt), 1e-9)/self.params.rho_atm(), 1e-6)
					self.chain.fan_extra_pa = float(np.clip(self.momentum_power/q_fan, -0.25*self.params.p_fan_max, self.params.p_fan_max))
					record['energy_j']['feedback_pa'] = self.chain.fan_extra_pa
			else:
				loads = self.layout.pressure_loads(x, record['gauge_pressures_pa'])
				if momentum_loads is not None:
					loads = loads+momentum_loads
				self.apply_loads(loads)
				advance_mechanics(dt)
				record.update({'force_norm_sum_n': float(np.linalg.norm(loads, axis=1).sum()),
					'pressure_state_convention': 'held pre-mechanics geometry; next step reconciles'})
			record.update({'dt_s': dt, 'band_rows': self.layout.cuts})
			if self.implicit:
				record['gas_hessian'] = self.gas_hessian
			self.records.append(record)
			self.previous_x, self.previous_dt = x, dt
			if self.records_path is not None:
				with open(self.records_path, 'a') as stream:
					stream.write(json.dumps(record)+'\n')
		except Exception:
			self.failed = True
			raise
		finally:
			self.restore_loads()
			if self.implicit:
				self.jgsl.Clear_Gas_Bands()
				if self.normal_air is not None:
					self.jgsl.Clear_Normal_Air()

	def energy_ledger(self, x0, x1, dt, momentum_loads, geometry, after, record):
		"""Work done on the fabric over the step by each load (J), the fabric's kinetic
		energy (backward difference) and the blower's input, for energy audits."""
		x0 = np.asarray(x0, dtype=float)[:self.count]
		x1 = np.asarray(x1, dtype=float)[:self.count]
		dx = x1-x0
		base = np.asarray([self.base[i] for i in range(3*self.count)], dtype=float).reshape(-1, 3)
		mass = np.abs(base[:, 1])/9.81
		out = {'gravity': float((base*dx).sum()),
			'kinetic': float(0.5*(mass*(dx*dx).sum(axis=1)).sum()/dt**2),
			'momentum': float((momentum_loads*dx).sum()) if momentum_loads is not None else 0.0,
			'coriolis': float((self.last_coriolis_loads*dx).sum()) if momentum_loads is not None and getattr(self, 'last_coriolis_loads', None) is not None else 0.0}
		raw0 = np.asarray(geometry['volumes'], dtype=float)
		p_start = np.asarray(record['gauge_pressures_pa'], dtype=float)
		p_end = np.asarray(record['end_gauge_pressures_pa'], dtype=float)
		out['pressure'] = float((0.5*(p_start+p_end)*(after-raw0)).sum())
		if self.wall_suction and getattr(self, 'suction_terms_last', None):
			w = 0.0
			for ring, params, _, _ in self.suction_terms_last:
				t = np.asarray(params[:3]); sign = params[3]
				a0 = sign*float(ring_vector_area(x0, ring)[0]@t)
				a1 = sign*float(ring_vector_area(x1, ring)[0]@t)
				s0 = wall_suction_pressure(a0, params[4], params[6], params[7], params[8], params[9], params[10])
				s1 = wall_suction_pressure(a1, params[4], params[6], params[7], params[8], params[9], params[10])
				w += -params[5]*0.5*(s0+s1)*(a1-a0)
			out['suction'] = w
		rho = self.params.rho_atm()
		air_dt = record.get('air_dt_s', dt) or dt
		out['fan_in'] = float(max(p_start[0], 0.0)*record['mass_in_kg']/rho*dt/air_dt)
		return out

	def register_gas_bands(self, x, geometry, dt=None):
		"""Hand each band's air state to C-IPC for the coming implicit step.
		Network coupling also hands over the air network's pressure response over
		the step; returns its diagnostics (or None for sealed bands)."""
		P = self.params
		self.jgsl.Clear_Gas_Bands()
		self.network_state = None
		floor = P.min_volume_fraction*self.chain.rest_volumes
		V0 = np.maximum(np.asarray(geometry['volumes'], dtype=float), floor)
		for k in range(self.layout.count):
			verts, vectors = self.layout.band_load_vectors(x, k)
			surface = self.band_surfaces[k] if self.band_surfaces is not None else None
			if surface is not None:
				# Cap-only vertices join the band (their frozen n is unused with the exact surface).
				full = np.zeros((len(surface['verts']), 3))
				full[surface['fabric']] = vectors
				verts, vectors = surface['verts'], full
			self.jgsl.Add_Gas_Band(self.jgsl.StdVectorXi([int(v) for v in verts]),
				self.jgsl.StdVectorXd(vectors.ravel().tolist()),
				self.jgsl.StdVectorXd(x[verts].ravel().tolist()),
				float(V0[k]), float(self.chain.m[k]*P.R*P.T), float(P.p_atm))
			if surface is not None:
				self.jgsl.Set_Gas_Band_Surface(k, self.jgsl.StdVectorXi(surface['tri']),
					self.jgsl.StdVectorXi(surface['ring_start']), self.jgsl.StdVectorXi(surface['ring_vert']))
		if self.wall_suction:
			self.suction_info = self.register_wall_suction(x, geometry)
		if self.gas_coupling != 'network' or dt is None:
			return None
		dV = self.predicted_dV if (self.network_predictor and self.predicted_dV is not None) else None
		A_pred = self.predicted_throats if self.throat_predictor else None
		p_lin, S = self.chain.predict_response(geometry, dt, dV, A_pred)
		# Pressure at the step's start volumes from the linearization at V0 + dV.
		p0 = p_lin-S@dV if dV is not None else p_lin
		C = -0.5*(S+S.T)
		# Trapped air: the part of a band's response that is its own sealed
		# compressibility (ratio of network to sealed self-stiffness, kept where
		# the band is mostly cut off) uses the nonlinear gas law in C-IPC instead
		# of its tangent, so the fabric cannot crush a pinched pocket to a
		# volume its air would not allow (the replayed air step then showed
		# multi-kPa spikes).
		mRT = self.chain.predicted_mass*P.R*P.T
		raw = np.asarray(geometry['volumes'], dtype=float)
		V_gas = self.chain.gas_volume(raw)
		slope = self.chain.gas_volume_slope(raw)
		# Sealed self-stiffness in measured-volume terms (with the collapse treatment
		# the air's state uses V_gas; d p / d V = mRT slope / V_gas^2).
		sealed = np.maximum(mRT*slope/V_gas**2, 1e-30)
		ratio = np.clip(-np.diag(S)/sealed, 0.0, 1.0)
		share = np.where(ratio >= self.trapped_threshold, ratio, 0.0) if self.trapped_threshold < 1 else np.zeros_like(ratio)
		# The trapped term (C-IPC) uses the plain gas law mRT/V; keep it to bands that
		# are not collapsing (there V_gas ~ V), so a flattening band is never made stiff.
		share = np.where(slope >= 0.9, share, 0.0)
		C = C-np.diag(share*sealed)
		wall_q = getattr(self, 'wall_q', None) if self.wall_static else None
		p_wall = p0-wall_q if wall_q is not None else p0
		self.jgsl.Set_Gas_Network(self.jgsl.StdVectorXd(p_wall.tolist()), self.jgsl.StdVectorXd(C.ravel().tolist()))
		if share.any() and hasattr(self.jgsl, 'Set_Gas_Network_Trapped'):
			self.jgsl.Set_Gas_Network_Trapped(self.jgsl.StdVectorXd((share*mRT).tolist()))
		self.network_state = (p0, S, V0, share*mRT, raw)
		return {'predicted_gauge_pa': p0.tolist(), 'trapped_bands': int((share > 0).sum()),
			'self_stiffness_vs_sealed_min': float(ratio.min()),
			'self_stiffness_vs_sealed_max': float(ratio.max()),
			'asymmetry': float(np.abs(S-S.T).max()/max(np.abs(S).max(), 1e-300))}

	def suction_terms(self, x, geometry):
		"""Per suction ring: (vertices, params for Add_Gas_Suction_Ring, start-of-step suction in Pa)."""
		P = self.params
		chain = self.chain
		floor = P.min_volume_fraction*chain.rest_volumes
		V = np.maximum(np.asarray(geometry['volumes'], dtype=float), floor)
		lengths = np.maximum(np.asarray(geometry['band_lengths'], dtype=float), 1e-6)
		section = V/lengths
		spacing = np.maximum(np.asarray(geometry['throat_spacing'], dtype=float), 1e-6)
		eu, ev = chain.eu, chain.ev
		tube = 0.5*(section[eu]+section[ev])
		perimeter = np.asarray(geometry.get('throat_perimeters', 2*np.sqrt(math.pi*tube)), dtype=float)
		friction = P.friction_factor*spacing/np.maximum(4*tube/np.maximum(perimeter, 1e-9), 1e-6)
		V_gas = chain.gas_volume(geometry['volumes'])
		density = chain.m/V_gas
		pressure = chain.gauge(chain.m, V_gas)
		throats = np.maximum(np.asarray(geometry['throat_areas'], dtype=float), P.min_area_fraction*chain.rest_throats)
		out = []
		for entry in self.suction_layout:
			j = entry['throat']
			Q = float(chain.Q[j])
			if Q == 0:
				continue
			up = eu[j] if Q > 0 else ev[j]
			A_t = float(throats[j])
			dn = ev[j] if Q > 0 else eu[j]
			# Throat jet speed capped at the model's low-Mach limit (as the momentum loads).
			K0 = min(Q*Q/(2*density[up]), 0.5*density[up]*self.max_jet_speed**2*A_t**2)
			vector, centre = ring_vector_area(x, entry['ring'])
			t = x[entry['next']].mean(axis=0)-x[entry['prev']].mean(axis=0)
			n = float(np.linalg.norm(t))
			if n < 1e-9:
				continue
			t = t/n
			a = float(vector@t)
			A0 = abs(a)
			A_ref = float(section[entry['band']])
			if A0 < 1e-9 or A0 >= A_ref:
				continue
			# The suction peaks at A = A_t (Q^2/(2 rho A_t^2) less the reference
			# section's dynamic pressure). The wall static at a narrowing does not fall
			# below the downstream band's static by more than the incoming dynamic
			# pressure: cap that peak at (p_up - p_dn)+ + 1/2 rho u_up^2. In steady flow
			# the two agree; the cap removes the excess of a flow that lags (air-column
			# inertia) behind a closing throat (seen as 4-6 kPa suction).
			q_up = Q*Q/(2*density[up]*float(section[up])**2)
			# Absolute bound: in steady flow the dynamic pressure anywhere in the figure
			# cannot exceed the total pressure the blower delivers (its shutoff
			# pressure); unlike the band pressures this cannot feed on a spike.
			cap = min(max(float(pressure[up]-pressure[dn]), 0.0)+q_up, self.suction_cap)
			# Scale K0 so the suction stays within cap at every ring area (the peak is
			# at A_t only when A_t < A_ref; in a flattened band A_ref is small).
			K0 = capped_suction_k0(K0, A_ref, A_t, P.Cd_ring, float(tube[j]), float(friction[j]), cap)
			ell = 0.5*(float(np.linalg.norm(centre-x[entry['prev']].mean(axis=0)))+float(np.linalg.norm(x[entry['next']].mean(axis=0)-centre)))
			params = [*t.tolist(), 1.0 if a >= 0 else -1.0, A_ref, ell, K0, A_t, P.Cd_ring, float(tube[j]), float(friction[j])]
			suction = wall_suction_pressure(A0, A_ref, K0, A_t, P.Cd_ring, float(tube[j]), float(friction[j]))
			out.append((entry['ring'], params, suction, j))
		return out

	def register_wall_suction(self, x, geometry):
		terms = self.suction_terms(x, geometry)
		self.suction_terms_last = terms
		for ring, params, _, _ in terms:
			self.jgsl.Add_Gas_Suction_Ring(self.jgsl.StdVectorXi([int(v) for v in ring]), self.jgsl.StdVectorXd(params))
		if not terms:
			return {'rings': 0, 'max_suction_pa': 0.0}
		k = int(np.argmax([t[2] for t in terms]))
		return {'rings': len(terms), 'max_suction_pa': float(terms[k][2]), 'max_suction_throat': int(terms[k][3]),
			'max_suction_area_ratio': float(terms[k][1][7]/terms[k][1][4])}

	def register_normal_air(self, x, dt, geometry):
		"""Added mass and drag for the coming implicit step (start-of-step state)."""
		# Backward Euler: the start-of-step velocity is the last step's displacement / dt.
		v = None if self.previous_x is None else (x-self.previous_x)/self.previous_dt
		floor = self.params.min_volume_fraction*self.chain.rest_volumes
		volumes = np.maximum(geometry['volumes'], floor)
		n, k, t, info = self.normal_air.entries(x, v, dt, self.chain.m, volumes)
		verts = list(range(self.count))
		self.jgsl.Set_Normal_Air(self.jgsl.StdVectorXi(verts), self.jgsl.StdVectorXd(n.ravel().tolist()),
			self.jgsl.StdVectorXd(k.tolist()), self.jgsl.StdVectorXd(t.tolist()))
		return info

	def apply_loads(self, loads):
		"""bodyForce = base + loads for the fabric vertices (restored after the step)."""
		self.loads_applied = True
		for vertex in range(self.count):
			for axis in range(3):
				self.sim.bodyForce[3*vertex+axis] = self.base[3*vertex+axis]+loads[vertex, axis]

	def wall_flow_loads(self, x, geometry, record, dt):
		"""Wall loads of the flow conveyed through each band (explicit, from the air step just taken).

		The chain's band pressure p_k is a plenum (total) pressure: the outlet law
		discharges the last band as from rest (an open tube end gives p ~ 1/2 rho U^2
		there, where the wall static pressure of a pipe is ambient) and the pressure
		gradient along the chain includes the friction drop. In a pipe the wall
		feels the static pressure p_k - 1/2 rho U_k^2 (U_k the conveyed speed at the
		band's mean section) and the friction as an axial shear traction
		tau_w = (f/4) 1/2 rho U^2. For a free-discharging tube the shear builds the
		wall tension T = p A that cancels the destabilizing p A w'' of the internal
		pressure on a bent wall, leaving M U^2 w'' (Paidoussis); without it that
		pressure term acts as an extra follower load.
		  static_pressure: the band's wall pressure in the native step is p - q_k
		    (handed over with the network response), U_k at the band's rest section (the narrowing's extra suction
		    is the wall-suction model's), q_k = min(1/2 rho_k U_k^2, max(p_k, 0)) so the correction
		    never reverses the wall load (narrowings are the wall-suction model's).
		  wall_shear: F_k = (f/4) q_k * perimeter * length along the band's flow
		    direction, spread over the band by area (net force exact).
		"""
		chain = self.chain
		P = self.params
		count = self.layout.count
		vols = np.maximum(np.asarray(geometry['volumes'], dtype=float), P.min_volume_fraction*chain.rest_volumes)
		lengths = np.maximum(np.asarray(geometry['band_lengths'], dtype=float), 1e-6)
		section = vols/lengths
		density = chain.m/chain.gas_volume(geometry['volumes'])
		pressure = chain.gauge(chain.m, chain.gas_volume(geometry['volumes']))
		inflow = np.zeros(count)
		outflow = np.zeros(count)
		inflow[0] += record['mass_in_kg']/dt if dt > 0 else 0.0
		for j in range(len(chain.eu)):
			q = float(chain.Q[j])
			outflow[chain.eu[j]] += q
			inflow[chain.ev[j]] += q
		outs = np.atleast_1d(record.get('outlet_flows_kg_s', [record['mass_out_kg']/dt if dt > 0 else 0.0]))
		for o, b in enumerate(chain.outlet_bands):
			outflow[b] += float(outs[o]) if o < len(outs) else 0.0
		through = 0.5*(inflow+outflow)
		# Conveyed speed at the band's rest section: the offset between the band's
		# (total) pressure and the open tube's wall static. The extra suction of a
		# narrowed section (Bernoulli, relative to the rest section) is the wall
		# suction model's, applied implicitly in the native step; using the current
		# section here would add it a second time, explicitly and lagged (a band
		# that narrows gets a larger inward load next step), which collapsed the
		# tube in the first steps.
		speed = np.minimum(np.abs(through)/(density*chain.rest_sections), self.max_jet_speed)
		q = np.minimum(0.5*density*speed**2, np.maximum(pressure, 0.0))
		loads = np.zeros((self.layout.vertex_count, 3))
		# The static correction enters the implicit gas term (register_gas_bands
		# hands the native step p0 - q): applied as a lagged body force it fed the
		# film's breathing mode (period ~1 ms against the 4 ms step at the Cros
		# scale) and the base pressure oscillated by kPa within three steps.
		self.wall_q = q if self.wall_static else None
		shear = np.zeros((count, 3))
		if self.wall_shear:
			axes = np.asarray(geometry['band_axes'], dtype=float)
			perimeter = 2*np.sqrt(math.pi*section)
			shear = (P.friction_factor/4*q*perimeter*lengths*np.sign(through))[:, None]*axes
			loads += distribute_band_forces(self.layout, x, shear)
		return loads, {'max_dynamic_pressure_pa': float(q.max()) if count else 0.0,
			'dynamic_pressure_pa': q.tolist(), 'shear_total_n': float(np.linalg.norm(shear.sum(axis=0)))}

	def _wander_outlets(self, geometry):
		"""Copy of geometry with each outlet direction tilted by the jet-wander angles at the chain's time."""
		from air_chain import colored_noise
		g = dict(geometry)
		key = 'outlet_directions' if 'edge_directions' in geometry else 'flow_directions'
		dirs = np.array(geometry[key], dtype=float, copy=True)
		rows = range(len(dirs)) if key == 'outlet_directions' else [len(dirs)-1]
		rms = math.radians(self.jet_wander_deg)
		t = self.chain.time
		for n, r in enumerate(rows):
			d = dirs[r]/max(np.linalg.norm(dirs[r]), 1e-12)
			e1 = np.cross(d, [0.0, 0.0, 1.0])
			if np.linalg.norm(e1) < 1e-6:
				e1 = np.cross(d, [1.0, 0.0, 0.0])
			e1 /= np.linalg.norm(e1)
			e2 = np.cross(d, e1)
			a1 = colored_noise(rms, self.jet_wander_time, self.jet_wander_seed+17*n, t)
			a2 = colored_noise(rms, self.jet_wander_time, self.jet_wander_seed+17*n+1, t)
			v = d+a1*e1+a2*e2
			dirs[r] = v/np.linalg.norm(v)
		g[key] = dirs if key == 'flow_directions' else [dirs[i] for i in range(len(dirs))]
		self.last_jet_wander_t = t
		return g

	def momentum_loads(self, x, geometry, record, dt):
		"""Per-vertex momentum-flux loads from the air step just taken (step-mean boundary flows)."""
		density = self.chain.m/self.chain.gas_volume(geometry['volumes'])
		axes = np.asarray(geometry['band_axes'], dtype=float)
		rates = None
		if getattr(self, 'previous_axes', None) is not None:
			rates = (axes-self.previous_axes)/self.previous_dt
		self.previous_axes = axes
		if not getattr(self, 'momentum_coriolis', True):
			rates = None
		if getattr(self, 'jet_wander_deg', 0.0) > 0:
			geometry = self._wander_outlets(geometry)
		forces, info = momentum_band_forces(self.params, geometry, self.chain.rest_throats,
			self.chain.rest_sections[self.chain.outlet_bands], self.chain.Q, density, record['mass_in_kg']/dt,
			np.asarray(record['outlet_flows_kg_s']) if len(record.get('outlet_flows_kg_s', [])) else record['mass_out_kg']/dt,
			self.max_jet_speed, axis_rates=rates, spread_diameters=getattr(self, 'momentum_spread', 0.0),
			band_sections=self.chain.rest_sections, centrifugal=getattr(self, 'momentum_centrifugal', True),
			centrifugal_scale=getattr(self, 'momentum_centrifugal_scale', 1.0),
			face_speed=getattr(self, 'momentum_face_speed', 'section'),
			outlet_speed_cap=math.sqrt(2*self.params.p_fan_max/self.params.rho_atm()))
		loads = distribute_band_forces(self.layout, x, forces)
		self.last_coriolis_loads = distribute_band_forces(self.layout, x, np.asarray(info['coriolis_band_forces_n']))
		info['max_vertex_force_n'] = float(np.linalg.norm(loads, axis=1).max()) if len(loads) else 0.0
		return loads, info
