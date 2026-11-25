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
import json
from air_chain import AirChain, ChainParams, TubeLayout, momentum_band_forces, distribute_band_forces
from normal_air import NormalAir


class AirChainAdapter:
	def __init__(self, sim, mesh_path, columns, rows, *, config=None, cap_rows=0):
		from JGSL import surface_positions
		self.snapshot = surface_positions
		self.sim = sim
		self.count = columns*rows
		faces = []
		for line in Path(mesh_path).read_text().splitlines():
			if line.startswith('f '):
				ids = [int(v.split('/')[0])-1 for v in line.split()[1:]]
				if len(ids) != 3 or any(i < 0 or i >= self.count for i in ids):
					raise ValueError('Air-chain mesh must contain only fabric triangles')
				faces.append(ids)
		config = dict(config or {})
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
		self.records_path = None
		momentum = config.get('momentum_flux', False)
		if isinstance(momentum, dict):
			unknown = set(momentum)-{'max_jet_speed_m_s', 'comment'}
			if unknown:
				raise ValueError('Unknown momentum_flux settings: ' + ', '.join(sorted(unknown)))
			self.momentum = True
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
		self.previous_volumes = geometry['volumes']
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
			record = self.chain.step(geometry, dt, previous_volumes=self.previous_volumes)
			self.previous_volumes = geometry['volumes']
			self.restore_loads()
			momentum_loads = None
			if self.momentum:
				momentum_loads, info = self.momentum_loads(x, geometry, record, dt)
				record['momentum'] = info
			if self.implicit:
				if momentum_loads is not None:
					self.apply_loads(momentum_loads)
				self.register_gas_bands(x, geometry)
				if self.normal_air is not None:
					record['outside_air'] = self.register_normal_air(x, dt, geometry)
				advance_mechanics(dt)
				after = self.measure(self.positions())['volumes']
				floor = self.params.min_volume_fraction*self.chain.rest_volumes
				end = self.chain.m*self.params.R*self.params.T/np.maximum(after, floor)-self.params.p_atm
				record.update({'end_gauge_pressures_pa': end.tolist(),
					'pressure_state_convention': 'implicit gas bands; band mass fixed during the native step'})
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

	def register_gas_bands(self, x, geometry):
		"""Hand each band's air state to C-IPC for the coming implicit step."""
		P = self.params
		self.jgsl.Clear_Gas_Bands()
		floor = P.min_volume_fraction*self.chain.rest_volumes
		for k in range(self.layout.count):
			verts, vectors = self.layout.band_load_vectors(x, k)
			self.jgsl.Add_Gas_Band(self.jgsl.StdVectorXi([int(v) for v in verts]),
				self.jgsl.StdVectorXd(vectors.ravel().tolist()),
				self.jgsl.StdVectorXd(x[verts].ravel().tolist()),
				float(max(geometry['volumes'][k], floor[k])),
				float(self.chain.m[k]*P.R*P.T), float(P.p_atm))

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

	def momentum_loads(self, x, geometry, record, dt):
		"""Per-vertex momentum-flux loads from the air step just taken (step-mean boundary flows)."""
		floor = self.params.min_volume_fraction*self.chain.rest_volumes
		density = self.chain.m/np.maximum(np.asarray(geometry['volumes'], dtype=float), floor)
		axes = np.asarray(geometry['band_axes'], dtype=float)
		rates = None
		if getattr(self, 'previous_axes', None) is not None:
			rates = (axes-self.previous_axes)/self.previous_dt
		self.previous_axes = axes
		forces, info = momentum_band_forces(self.params, geometry, self.chain.rest_throats, float(self.chain.rest_sections[-1]), self.chain.Q, density,
			record['mass_in_kg']/dt, record['mass_out_kg']/dt, self.max_jet_speed, axis_rates=rates)
		loads = distribute_band_forces(self.layout, x, forces)
		info['max_vertex_force_n'] = float(np.linalg.norm(loads, axis=1).max()) if len(loads) else 0.0
		return loads, info
