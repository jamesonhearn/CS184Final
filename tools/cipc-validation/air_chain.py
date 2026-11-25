"""Staggered axial air chain for the tube: band masses + ring mass flows.

Reduced 1D model, deliberately small:
  * The tube is split into N axial bands between selected mesh rings.
  * Each band k stores air mass m_k; pressure follows the isothermal ideal gas
    law p_k = m_k R T / V_k with V_k measured from the deformed mesh.
  * Each interior ring j (between bands j-1 and j) carries a mass flow Q_j with
    its own momentum (inertance) equation
        I_j dQ_j/dt = (p_{j-1} - p_j) - K_j Q_j |Q_j|
        K_j = (1/(Cd A_j) - 1/A_tube)^2 / (2 rho)      (Borda-Carnot loss)
    where A_j is the throat area (the narrowest ring between the two bands'
    mid rings) and A_tube the local mean tube section. An open ring costs (almost) nothing; a kinked ring shrinks
    A_j, the jet loss grows like 1/A_j^2, and Q_j chokes. Pressure lives in bands and flow on rings (staggered),
    so an alternating band-pressure pattern drives flow and cannot hide.
  * Band 0 takes the fan inflow; the top band discharges through the outlet.
    Both boundary laws match air_model/src/air_chamber.cpp.

Assumptions (state these in any report): 1D plug flow, isothermal air, throat
area = the smallest ring vector area between neighbouring pressure nodes (exact
for a planar ring, approximate for a ring folded out of its own plane; records
carry each controlling ring's out-of-plane spread), band mass held fixed during
each structural step. Not calibrated.
"""
from dataclasses import dataclass, field
import math
import numpy as np


@dataclass
class ChainParams:
	p_atm: float = 101325.0
	T: float = 293.15
	R: float = 287.0
	Cd_out: float = 0.6            # outlet discharge coefficient (as AirChamber Cd)
	Cd_ring: float = 0.8           # interior throat discharge coefficient
	p_fan_max: float = 800.0       # fan shutoff gauge pressure (Pa)
	Q_fan_max: float = 1.5         # fan free flow (m^3/s, ambient density)
	fan_curve: list = field(default_factory=list)  # optional [[p_gauge, Q], ...]
	min_area_fraction: float = 1e-3  # throat clamp, fraction of the rest throat area
	min_volume_fraction: float = 0.02  # band volume clamp, fraction of rest volume
	friction_factor: float = 0.02  # Darcy wall friction along each ring spacing
	cfl: float = 0.5               # acoustic substep factor (explicit integrator)
	max_substeps: int = 5000
	integrator: str = 'explicit'   # 'explicit' (acoustic substeps) or 'implicit' (backward Euler)
	implicit_substeps: int = 1     # backward-Euler steps per call for the implicit integrator

	def rho_atm(self):
		return self.p_atm/(self.R*self.T)

	@classmethod
	def from_dict(cls, values):
		params = cls()
		for key, value in (values or {}).items():
			if key in ('bands', 'cap_rows', 'comment', 'implicit_pressure', 'outside_air'):
				continue
			if not hasattr(params, key):
				raise ValueError(f'Unknown air-chain setting: {key}')
			setattr(params, key, value)
		params.validate()
		return params

	def validate(self):
		for name in ('p_atm', 'T', 'R', 'p_fan_max', 'cfl'):
			value = getattr(self, name)
			if not math.isfinite(value) or value <= 0:
				raise ValueError(f'{name} must be finite and positive')
		if not 0 < self.Cd_out <= 1 or not 0 < self.Cd_ring <= 1:
			raise ValueError('Discharge coefficients must lie in (0, 1]')
		if self.Q_fan_max < 0 or not 0 < self.min_area_fraction < 1 or not 0 < self.min_volume_fraction < 1:
			raise ValueError('Invalid fan flow or clamp fractions')
		if self.integrator not in ('explicit', 'implicit') or int(self.implicit_substeps) < 1:
			raise ValueError('integrator must be explicit or implicit, with implicit_substeps >= 1')
		if self.fan_curve:
			curve = [tuple(map(float, point)) for point in self.fan_curve]
			if len(curve) < 2 or curve[0][0] != 0 or curve[-1][1] != 0:
				raise ValueError('Fan curve must run from zero pressure to zero flow')
			for (p0, q0), (p1, q1) in zip(curve, curve[1:]):
				if p1 <= p0 or q1 > q0:
					raise ValueError('Fan curve must increase pressure and not increase flow')
			self.fan_curve = curve


def fan_mass_flow(params, p_gauge):
	"""Same check-valved fan law as AirChamber::fanMassFlow."""
	if params.fan_curve:
		curve = params.fan_curve
		if p_gauge <= 0:
			return params.rho_atm()*curve[0][1]
		if p_gauge >= curve[-1][0]:
			return 0.0
		for (p0, q0), (p1, q1) in zip(curve, curve[1:]):
			if p_gauge <= p1:
				return params.rho_atm()*(q0 + (p_gauge-p0)/(p1-p0)*(q1-q0))
	if p_gauge > params.p_fan_max:
		return 0.0
	if p_gauge < 0:
		return params.rho_atm()*params.Q_fan_max
	return params.rho_atm()*params.Q_fan_max*math.sqrt(1 - p_gauge/params.p_fan_max)


def outlet_mass_flow(params, p_gauge, rho, area):
	"""Same opening law as AirChamber::outletMassFlow (upstream density)."""
	if area <= 0 or p_gauge == 0:
		return 0.0
	if p_gauge < 0:
		return -params.Cd_out*area*math.sqrt(2*params.rho_atm()*(-p_gauge))
	return params.Cd_out*area*math.sqrt(2*rho*p_gauge)


def _smooth_sqrt(value, eps):
	"""sign(value)*sqrt(|value|), with a linear (laminar-like) core below eps."""
	return value/math.sqrt(abs(value)+eps)


def fan_mass_flow_smooth(params, p_gauge):
	"""fan_mass_flow with a finite slope at shutoff (for the Newton solve)."""
	if params.fan_curve:
		return fan_mass_flow(params, p_gauge)
	if p_gauge <= 0:
		return params.rho_atm()*params.Q_fan_max
	s = 1-p_gauge/params.p_fan_max
	s = 0.5*(s+math.sqrt(s*s+1e-6))  # smooth max(s, 0): the check valve closes without a corner
	return params.rho_atm()*params.Q_fan_max*_smooth_sqrt(s, 1e-3)


def outlet_mass_flow_smooth(params, p_gauge, rho, area, eps=1.0):
	"""outlet_mass_flow with a linear core below eps Pa (finite slope at 0)."""
	if area <= 0:
		return 0.0
	density = rho if p_gauge >= 0 else params.rho_atm()
	return params.Cd_out*area*math.sqrt(2*density)*_smooth_sqrt(p_gauge, eps)


# ---------------------------------------------------------------- geometry

def ring_vector_area(x, ring):
	"""Vector area and centroid of a closed vertex loop. Never throws on folds."""
	points = x[ring]
	center = points.mean(axis=0)
	a = points - center
	b = np.roll(points, -1, axis=0) - center
	return 0.5*np.cross(a, b).sum(axis=0), center


class TubeLayout:
	"""Ring/band bookkeeping for the row-major tube mesh from geometry.generate."""

	def __init__(self, columns, rows, faces, bands=8, cap_rows=0):
		if columns < 3 or rows < 3:
			raise ValueError('Tube layout needs at least three columns and rows')
		torso_top = rows-1-int(cap_rows)
		if torso_top < 1:
			raise ValueError('Cap rows leave no torso')
		bands = max(1, min(int(bands), torso_top))
		self.columns, self.rows = columns, rows
		self.torso_top = torso_top
		self.faces = np.asarray(faces, dtype=int)
		if self.faces.ndim != 2 or self.faces.shape[1] != 3 or self.faces.max() >= columns*rows:
			raise ValueError('Faces must be fabric triangles of the tube mesh')
		# Band boundaries on torso rings; the top band also owns any cap rows.
		cuts = sorted(set(int(round(torso_top*k/bands)) for k in range(bands+1)))
		cuts[-1] = rows-1
		self.cuts = cuts
		self.count = len(cuts)-1
		face_row = self.faces.min(axis=1)//columns
		self.band_of_face = np.searchsorted(np.asarray(cuts[1:-1]), face_row, side='right')
		self.band_faces = [self.faces[self.band_of_face == k] for k in range(self.count)]
		self.mid_rows = [(cuts[k]+min(cuts[k+1], torso_top))//2 for k in range(self.count)]

	def ring(self, row):
		return np.arange(row*self.columns, (row+1)*self.columns)

	def band_volume(self, x, k):
		"""Closed signed volume of band k: fabric faces plus planar-fan ring caps.

		Bottom fan (c, r_i, r_i+1) points down and the top fan is reversed, which
		matches the outward fabric winding of geometry.generate.
		"""
		lo, hi = self.ring(self.cuts[k]), self.ring(self.cuts[k+1])
		origin = x[lo].mean(axis=0)
		f = self.band_faces[k]
		a, b, c = x[f[:, 0]]-origin, x[f[:, 1]]-origin, x[f[:, 2]]-origin
		volume = np.einsum('ij,ij->i', a, np.cross(b, c)).sum()/6
		top_center = x[hi].mean(axis=0)-origin
		u, v = x[hi]-origin, np.roll(x[hi], -1, axis=0)-origin
		volume += np.einsum('j,ij->i', top_center, np.cross(v, u)).sum()/6
		# The bottom fan passes through the origin and adds no volume.
		return float(volume)

	def throat_windows(self):
		"""Rows each interior throat spans: (mid_{j-1}, mid_j] between the two pressure nodes.

		Flow from band j-1 to band j passes every ring between the two bands'
		mid rings, so the narrowest of them sets the throat. Each torso ring
		above mid_0 and up to the last mid ring belongs to exactly one window;
		cap rows (concentric cap rings, not cross-sections) are never included.
		"""
		return [list(range(self.mid_rows[j-1]+1, self.mid_rows[j]+1)) for j in range(1, self.count)]

	def measure(self, x):
		"""All geometry the chain needs, from current vertex positions."""
		x = np.asarray(x, dtype=float)[:self.columns*self.rows]
		volumes = np.array([self.band_volume(x, k) for k in range(self.count)])
		ring_area = {}
		ring_center = {}
		ring_normal = {}
		windows = self.throat_windows()
		for row in set(self.cuts) | set(self.mid_rows) | {r for w in windows for r in w}:
			area, center = ring_vector_area(x, self.ring(row))
			ring_area[row] = float(np.linalg.norm(area))
			ring_center[row] = center
			ring_normal[row] = area
		throats, throat_rows, nonplanar = [], [], []
		for window in windows:
			row = min(window, key=lambda r: ring_area[r])
			throats.append(ring_area[row])
			throat_rows.append(row)
			# Out-of-plane spread of the controlling ring relative to its size. The
			# vector area is the exact open area of a planar ring; a strongly
			# nonplanar ring (folded through the ring itself) makes it approximate.
			n = ring_normal[row]
			points = x[self.ring(row)]-ring_center[row]
			size = math.sqrt(max(float((points**2).sum(axis=1).mean()), 1e-300))
			norm = float(np.linalg.norm(n))
			spread = float(np.sqrt(((points@(n/norm))**2).mean()))/size if norm > 0 else 1.0
			nonplanar.append(spread)
		throats = np.array(throats)
		mids = [ring_center[r] for r in self.mid_rows]
		spacing = np.array([np.linalg.norm(mids[k]-mids[k-1]) for k in range(1, self.count)])
		lengths = np.array([np.linalg.norm(ring_center.get(self.cuts[k+1], mids[k])-ring_center[self.cuts[k]])
			for k in range(self.count)])
		return {'volumes': volumes, 'throat_areas': throats, 'throat_spacing': spacing,
			'band_lengths': lengths, 'outlet_area': ring_area[self.cuts[-1]],
			'inlet_area': ring_area[self.cuts[0]], 'throat_rows': throat_rows,
			'throat_nonplanarity': np.array(nonplanar)}

	def row_band(self, row):
		"""Band that owns mesh row `row` (boundary rings go to the band above)."""
		return int(min(np.searchsorted(np.asarray(self.cuts[1:-1]), row, side='right'), self.count-1))

	def band_load_vectors(self, x, k):
		"""Unique vertices of band k and their unit-pressure load vectors.

		n_j = sum over the band's triangles at j of (b-a)x(c-a)/6, so the band's
		pressure load is p_k n_j. For a closed surface n_j is also dV/dx_j; the
		implicit C-IPC gas term uses it as the frozen volume-change direction.
		"""
		x = np.asarray(x, dtype=float)[:self.columns*self.rows]
		f = self.band_faces[k]
		share = np.cross(x[f[:, 1]]-x[f[:, 0]], x[f[:, 2]]-x[f[:, 0]])/6
		vectors = np.zeros_like(x)
		for i in range(3):
			np.add.at(vectors, f[:, i], share)
		verts = np.unique(f)
		return verts, vectors[verts]

	def pressure_loads(self, x, pressures):
		"""Per-vertex forces from band gauge pressures (same quadrature as C++)."""
		x = np.asarray(x, dtype=float)[:self.columns*self.rows]
		forces = np.zeros_like(x)
		for k, f in enumerate(self.band_faces):
			a, b, c = x[f[:, 0]], x[f[:, 1]], x[f[:, 2]]
			share = pressures[k]*np.cross(b-a, c-a)/6
			for i in range(3):
				np.add.at(forces, f[:, i], share)
		return forces


# ---------------------------------------------------------------- dynamics

class AirChain:
	def __init__(self, params, geometry):
		self.P = params
		self.rest_volumes = np.asarray(geometry['volumes'], dtype=float).copy()
		self.rest_throats = np.asarray(geometry['throat_areas'], dtype=float).copy()
		if (self.rest_volumes <= 0).any() or not np.isfinite(self.rest_volumes).all():
			raise ValueError('Initial band volumes must be positive')
		self.m = params.rho_atm()*self.rest_volumes
		self.m0 = float(self.m.sum())
		self.Q = np.zeros(len(self.m)-1)
		self.mass_in_total = 0.0
		self.mass_out_total = 0.0

	def acoustic_energy(self, V):
		"""Linearized acoustic + slug kinetic energy (J); a stability diagnostic."""
		rho = self.m/V
		p = self.gauge(self.m, V)
		c2 = self.P.R*self.P.T
		kinetic = 0.0
		if len(self.Q) and hasattr(self, 'inertance'):
			upstream = 0.5*(rho[:-1]+rho[1:])
			kinetic = float((0.5*self.inertance*self.Q**2/upstream).sum())
		mean = float((p*V).sum()/V.sum())
		return kinetic+float((((p-mean)**2)*V/(2*rho*c2)).sum())

	def mass_balance_error(self):
		return float(self.m.sum()-(self.m0+self.mass_in_total-self.mass_out_total))

	def gauge(self, m, V):
		return m*self.P.R*self.P.T/V-self.P.p_atm

	def _end_band(self, k, m_old, V, h, through, outlet_area):
		"""Backward-Euler mass of an end band with implicit fan/outlet flow.

		through = net interior ring inflow (already updated, held fixed).
		Net flow is nonincreasing in mass, so bisection is safe (as AirChamber).
		"""
		P, last = self.P, len(self.m)-1
		def boundary(mass):
			p = self.gauge(mass, V)
			inflow = fan_mass_flow(P, p) if k == 0 else 0.0
			outflow = outlet_mass_flow(P, p, mass/V, outlet_area) if k == last else 0.0
			return inflow, outflow
		def residual(mass):
			inflow, outflow = boundary(mass)
			return mass-m_old-h*(inflow-outflow+through)
		lower = 0.0
		upper = max(m_old, 1e-12)
		while residual(upper) < 0:
			upper *= 2
			if upper > 1e6*max(m_old, 1e-12):
				raise RuntimeError('Air chain could not bracket end-band mass')
		if residual(lower) > 0:
			raise RuntimeError('Air chain end band would need negative mass')
		for _ in range(200):
			mid = 0.5*(lower+upper)
			if residual(mid) < 0:
				lower = mid
			else:
				upper = mid
			if upper-lower <= 1e-14*upper:
				break
		mass = upper
		inflow, outflow = boundary(mass)
		# Book the boundary transfer so it equals the accepted mass change exactly.
		net = (mass-m_old)/h-through
		if k == 0 and k != last:
			inflow = net
		else:
			outflow = inflow-net
		return mass, inflow, outflow

	def _implicit_step(self, V, A, inertance, tube, friction, h, outlet_area):
		"""One backward-Euler step for band masses and ring flows (Newton).

		Unknowns z = [m_0..m_{N-1}, Q_1..Q_{N-1}], all evaluated at the new time:
		  m_k - m_k^old - h (fan_k - out_k + Qin_k - Qout_k) = 0
		  I_j (Q_j - Q_j^old)/h - (p_{j-1} - p_j) + K_j Q_j |Q_j| = 0
		Backward Euler strongly damps the fast band-to-band acoustic ringing
		(frequency x step >> 1) that is irrelevant to the fold dynamics, while
		resolving slow mass/volume changes. Interior fluxes cancel exactly.
		"""
		P, n = self.P, len(self.m)
		m_old, Q_old = self.m.copy(), self.Q.copy()
		RT = P.R*P.T
		scale_m = np.maximum(m_old, 1e-12)
		scale_Q = max(1e-6, float(np.abs(Q_old).max()) if n > 1 else 1e-6, fan_mass_flow(P, 0.0))
		def residual(z):
			m, Q = z[:n], z[n:]
			p = m*RT/V-P.p_atm
			fan = fan_mass_flow_smooth(P, p[0])
			out = outlet_mass_flow_smooth(P, p[-1], m[-1]/V[-1], outlet_area)
			flow = np.zeros(n)
			flow[0] += fan
			flow[-1] -= out
			r = []
			if n > 1:
				flow[:-1] -= Q
				flow[1:] += Q
				rho = 0.5*(m[:-1]/V[:-1]+m[1:]/V[1:])
				k = (np.maximum(1/(P.Cd_ring*A)-1/tube, 0.0)**2+friction/tube**2)/(2*rho)
				rq = inertance*(Q-Q_old)/h-(p[:-1]-p[1:])+k*Q*np.abs(Q)
			rm = m-m_old-h*flow
			return np.concatenate([rm/scale_m, rq/(np.abs(inertance)*scale_Q/h+1e-30)]) if n > 1 else rm/scale_m
		z = np.concatenate([m_old, Q_old])
		r = residual(z)
		for _ in range(50):
			if np.abs(r).max() < 1e-11:
				break
			J = np.empty((len(z), len(z)))
			for c in range(len(z)):
				e = 1e-7*max(abs(z[c]), scale_m.mean() if c < n else scale_Q)
				zp = z.copy(); zp[c] += e
				J[:, c] = (residual(zp)-r)/e
			try:
				step = np.linalg.solve(J, -r)
			except np.linalg.LinAlgError:
				step = np.linalg.lstsq(J, -r, rcond=None)[0]
			alpha = 1.0
			while alpha > 1e-4:
				trial = z+alpha*step
				if (trial[:n] > 0).all():
					rt = residual(trial)
					if np.abs(rt).max() < (1-1e-4*alpha)*np.abs(r).max():
						z, r = trial, rt
						break
				alpha *= 0.5
			else:
				break
		if np.abs(r).max() > 1e-6:
			raise RuntimeError('Implicit air step did not converge; reduce dt or use implicit_substeps')
		m, Q = z[:n], z[n:]
		p = m*RT/V-P.p_atm
		inflow = fan_mass_flow_smooth(P, p[0])
		# Book the outlet so the boundary transfer equals the accepted total mass change.
		outflow = inflow-(m.sum()-m_old.sum())/h
		self.m, self.Q = m, Q
		return inflow, outflow, float(np.abs(p).max())

	def step(self, geometry, dt, previous_volumes=None):
		"""Advance the air by dt; returns a record.

		Throats and lengths are held at `geometry`. Band volumes move linearly from
		previous_volumes (if given) to geometry['volumes'] across the substeps, so
		wall motion compresses the air smoothly instead of as a per-step piston jump.
		"""
		P = self.P
		V_end = np.maximum(np.asarray(geometry['volumes'], dtype=float), P.min_volume_fraction*self.rest_volumes)
		V_start = V_end if previous_volumes is None else np.maximum(
			np.asarray(previous_volumes, dtype=float), P.min_volume_fraction*self.rest_volumes)
		V = V_end
		A = np.maximum(np.asarray(geometry['throat_areas'], dtype=float), P.min_area_fraction*self.rest_throats)
		lengths = np.maximum(np.asarray(geometry['band_lengths'], dtype=float), 1e-6)
		spacing = np.maximum(np.asarray(geometry['throat_spacing'], dtype=float), 1e-6)
		mean_area = V_end/lengths
		inertance = spacing/(0.5*(mean_area[:-1]+mean_area[1:])) if len(V) > 1 else np.zeros(0)
		c = math.sqrt(P.R*P.T)
		h_max = P.cfl*float(lengths.min())/c
		substeps = min(P.max_substeps, max(1, math.ceil(dt/h_max)))
		h = dt/substeps
		mass_in = mass_out = 0.0
		self.inertance = inertance
		tube = 0.5*(mean_area[:-1]+mean_area[1:]) if len(V) > 1 else np.zeros(0)
		hydraulic = 2*np.sqrt(tube/math.pi)
		friction = P.friction_factor*spacing/hydraulic if len(V) > 1 else np.zeros(0)
		peak = 0.0
		if P.integrator == 'implicit':
			substeps = int(P.implicit_substeps)
			h = dt/substeps
			for s in range(substeps):
				V = V_start+(s+1)/substeps*(V_end-V_start)
				inflow, outflow, top = self._implicit_step(V, A, inertance, tube, friction, h, geometry['outlet_area'])
				peak = max(peak, top)
				mass_in += h*inflow
				mass_out += h*outflow
			self.mass_in_total += mass_in
			self.mass_out_total += mass_out
			p = self.gauge(self.m, V)
			return self._record(geometry, p, substeps, peak, mass_in, mass_out)
		for s in range(substeps):
			V = V_start+(s+1)/substeps*(V_end-V_start)
			rho = self.m/V
			p = self.gauge(self.m, V)
			if len(self.Q):
				upstream = np.where(self.Q >= 0, rho[:-1], rho[1:])
				k_loss = (np.maximum(1/(P.Cd_ring*A)-1/tube, 0.0)**2+friction/tube**2)/(2*upstream)
				# Explicit pressure drive, implicit (linearized) throat loss.
				self.Q = (self.Q+h*(p[:-1]-p[1:])/inertance)/(1+h*k_loss*np.abs(self.Q)/inertance)
			through = np.zeros(len(self.m))
			through[:-1] -= self.Q
			through[1:] += self.Q
			new_m = self.m+h*through
			first, inflow, out0 = self._end_band(0, self.m[0], V[0], h, through[0], geometry['outlet_area'])
			new_m[0] = first
			outflow = out0
			if len(self.m) > 1:
				new_m[-1], _, outflow = self._end_band(len(self.m)-1, self.m[-1], V[-1], h, through[-1], geometry['outlet_area'])
			if (new_m <= 0).any():
				raise RuntimeError('Air chain produced nonpositive band mass; reduce dt or cfl')
			self.m = new_m
			peak = max(peak, float(np.abs(self.gauge(self.m, V)).max()))
			mass_in += h*inflow
			mass_out += h*outflow
		self.mass_in_total += mass_in
		self.mass_out_total += mass_out
		p = self.gauge(self.m, V)
		return self._record(geometry, p, substeps, peak, mass_in, mass_out)

	def _record(self, geometry, p, substeps, peak, mass_in, mass_out):
		P = self.P
		return {'gauge_pressures_pa': p.tolist(), 'ring_mass_flows_kg_s': self.Q.tolist(),
			'throat_areas_m2': np.asarray(geometry['throat_areas']).tolist(),
			'throat_rows': list(geometry.get('throat_rows', [])),
			'throat_nonplanarity': np.asarray(geometry.get('throat_nonplanarity', [])).tolist(),
			'band_volumes_m3': np.asarray(geometry['volumes']).tolist(),
			'outlet_area_m2': float(geometry['outlet_area']), 'substeps': substeps,
			'peak_abs_gauge_pa': peak, 'low_mach_valid': peak < 0.1*P.p_atm,
			'mass_in_kg': mass_in, 'mass_out_kg': mass_out,
			'air_mass_kg': float(self.m.sum()), 'mass_balance_error_kg': self.mass_balance_error(),
			'clamped_volumes': int((np.asarray(geometry['volumes']) < P.min_volume_fraction*self.rest_volumes).sum()),
			'clamped_throats': int((np.asarray(geometry['throat_areas']) < P.min_area_fraction*self.rest_throats).sum())}
