"""Coupling of the axial air chain to native C-IPC steps.

Explicit mode (default, same contract as PressureAdapter): advance the air,
write band pressure loads into bodyForce, take one native step. Loads lag one
step; this is unstable once the tube is split into small bands (AIR-CHAIN.md).

Implicit mode (config "implicit_pressure": true; needs C-IPC patched with
patch_cipc_gas.py): advance the air, then register each band's mass, volume
and load directions with C-IPC as an isothermal gas energy, so the native
solve sees pressure respond to its own volume change. No bodyForce loads.
"""
import math
from pathlib import Path
import numpy as np
from air_chain import AirChain, ChainParams, TubeLayout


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
		if self.implicit:
			import JGSL
			missing = [name for name in ('Clear_Gas_Bands', 'Add_Gas_Band', 'StdVectorXi', 'StdVectorXd')
				if not hasattr(JGSL, name)]
			if missing:
				raise RuntimeError('implicit_pressure needs C-IPC rebuilt after patch_cipc_gas.py; missing ' + ', '.join(missing))
			self.jgsl = JGSL
			self.jgsl.Clear_Gas_Bands()
		self.base = list(sim.bodyForce)
		if len(self.base) < 3*self.count:
			raise ValueError('C-IPC bodyForce is shorter than the fabric nodal force vector')
		self.base[3*self.count:] = [0.0]*(len(self.base)-3*self.count)
		self.records = []
		self.failed = False
		self.reset()

	def positions(self):
		return np.array([[p[0], p[1], p[2]] for p in self.snapshot(self.sim.X)], dtype=float)

	def restore_loads(self):
		for i, value in enumerate(self.base):
			self.sim.bodyForce[i] = value

	def reset(self):
		"""Call only after restoring the mechanical state; recreates ambient air."""
		geometry = self.layout.measure(self.positions())
		self.chain = AirChain(self.params, geometry)
		self.previous_volumes = geometry['volumes']
		self.records = []
		self.failed = False
		self.restore_loads()

	def advance(self, dt, advance_mechanics):
		if self.failed:
			raise RuntimeError('Coupled run failed; restore mechanics and reset before reuse')
		if not math.isfinite(dt) or dt <= 0:
			raise ValueError('Invalid coupling timestep')
		try:
			x = self.positions()
			geometry = self.layout.measure(x)
			record = self.chain.step(geometry, dt, previous_volumes=self.previous_volumes)
			self.previous_volumes = geometry['volumes']
			self.restore_loads()
			if self.implicit:
				self.register_gas_bands(x, geometry)
				advance_mechanics(dt)
				after = self.layout.measure(self.positions())['volumes']
				floor = self.params.min_volume_fraction*self.chain.rest_volumes
				end = self.chain.m*self.params.R*self.params.T/np.maximum(after, floor)-self.params.p_atm
				record.update({'end_gauge_pressures_pa': end.tolist(),
					'pressure_state_convention': 'implicit gas bands; band mass fixed during the native step'})
			else:
				loads = self.layout.pressure_loads(x, record['gauge_pressures_pa'])
				for vertex in range(self.count):
					for axis in range(3):
						self.sim.bodyForce[3*vertex+axis] = self.base[3*vertex+axis]+loads[vertex, axis]
				advance_mechanics(dt)
				record.update({'force_norm_sum_n': float(np.linalg.norm(loads, axis=1).sum()),
					'pressure_state_convention': 'held pre-mechanics geometry; next step reconciles'})
			record.update({'dt_s': dt, 'band_rows': self.layout.cuts})
			self.records.append(record)
		except Exception:
			self.failed = True
			raise
		finally:
			self.restore_loads()
			if self.implicit:
				self.jgsl.Clear_Gas_Bands()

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
