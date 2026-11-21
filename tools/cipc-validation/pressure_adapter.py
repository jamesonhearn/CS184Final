"""Staggered uniform-pressure coupling: native state -> air -> lagged nodal loads."""
import math
from pathlib import Path
import sys


class PressureAdapter:
	def __init__(self, sim, mesh_path, columns, rows, *, module_dir,
				 prescribed_pressure=None, air_params=None):
		sys.path.insert(0, str(Path(module_dir).resolve()))
		import cipc_air
		from JGSL import surface_positions
		self.api = cipc_air
		self.snapshot = surface_positions
		self.sim = sim
		self.faces = []
		self.count = columns * rows
		for line in Path(mesh_path).read_text().splitlines():
			if line.startswith('f '):
				ids = [int(v.split('/')[0])-1 for v in line.split()[1:]]
				if len(ids) != 3 or any(i < 0 or i >= self.count for i in ids):
					raise ValueError('Pressure mesh must contain only fabric triangles')
				self.faces.append(ids)
		self.bottom = list(range(columns))
		self.top = list(range((rows-1)*columns, rows*columns))
		self.prescribed = prescribed_pressure
		if prescribed_pressure is not None and not math.isfinite(prescribed_pressure):
			raise ValueError('Prescribed gauge pressure must be finite')
		self.params = air_params or cipc_air.AirParams()
		self.base = list(sim.bodyForce)
		if len(self.base) != 3*len(self.positions()):
			raise ValueError('C-IPC bodyForce is not a 3N nodal force vector')
		# Obstacles are fixed auxiliaries; retain fabric gravity but not obstacle loads.
		self.base[3*self.count:] = [0.0]*(len(self.base)-3*self.count)
		self.records = []
		self.failed = False
		self.chamber = None
		self.reset()

	def positions(self):
		return [[p[0], p[1], p[2]] for p in self.snapshot(self.sim.X)]

	def restore_loads(self):
		for i, value in enumerate(self.base):
			self.sim.bodyForce[i] = value

	def reset(self):
		"""Call only after restoring the mechanical state; recreates ambient air."""
		x = self.positions()
		volume = self.api.tube_volume(x, self.faces, self.bottom, self.top)
		self.params.A_out = self.api.opening_area(x, self.top)
		self.chamber = self.api.AirChamber(self.params, volume)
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
			volume = self.api.tube_volume(x, self.faces, self.bottom, self.top)
			outlet = self.api.opening_area(x, self.top)
			self.chamber.setOutletArea(outlet)
			output = None
			if self.prescribed is None:
				output = self.chamber.step(volume, dt)
				pressure = output.p_gauge
			else:
				pressure = self.prescribed
			loads = self.api.pressure_forces(x, self.faces, pressure)
			self.restore_loads()
			# Forces are held fixed during the native implicit mechanical step.
			for vertex in range(self.count):
				for axis in range(3):
					self.sim.bodyForce[3*vertex+axis] = self.base[3*vertex+axis]+loads[vertex][axis]
			advance_mechanics(dt)
			after = self.positions()
			accepted_volume = self.api.tube_volume(after, self.faces, self.bottom, self.top)
			self.records.append({
				'dt_s': dt, 'load_geometry_volume_m3': volume,
				'accepted_geometry_volume_m3': accepted_volume,
				'outlet_area_m2': outlet, 'applied_gauge_pressure_pa': pressure,
				'force_norm_sum_n': sum(math.sqrt(sum(v*v for v in f)) for f in loads),
				'air_mass_kg': self.chamber.mass() if output else None,
				'mass_balance_error_kg': self.chamber.massBalanceError() if output else None,
				'mass_in_kg': output.mass_in if output else None,
				'mass_out_kg': output.mass_out if output else None,
				'pressure_state_convention': 'held pre-mechanics volume; next step reconciles volume',
			})
		except Exception:
			self.failed = True
			# No mechanical rollback guarantee: stop the run instead of retrying air advancement.
			raise
		finally:
			self.restore_loads()
