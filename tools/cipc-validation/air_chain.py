"""Staggered axial air chain for the tube: band masses + ring mass flows.

Reduced 1D model, deliberately small:
  * The tube is split into N axial bands between selected mesh rings.
  * Each band k stores air mass m_k; pressure follows the isothermal ideal gas
    law p_k = m_k R T / V_k with V_k measured from the deformed mesh.
  * Each interior ring j (between bands j-1 and j) carries a mass flow Q_j with
    its own momentum (inertance) equation
        I_j dQ_j/dt = (p_{j-1} - p_j) - K_j Q_j |Q_j|
        K_j = [(1/(Cc A_j) - 1/A_tube)^2 + (f s_j / D_h) / A_tube^2] / (2 rho)
    (Borda-Carnot expansion loss from the vena contracta, plus Darcy friction),
    where A_j is the throat area (the narrowest ring between the two bands'
    mid rings), A_tube the local mean tube section, Cc = Cd + (1 - Cd) sigma^3
    a Weisbach-type contraction coefficient (sigma = A_j / A_tube), and D_h =
    4 A_tube / P the hydraulic diameter with P the ring's fabric perimeter. An
    unconstricted ring (sigma = 1) has no vena contracta and costs only wall
    friction; a kinked ring shrinks A_j, the jet loss grows like 1/A_j^2, and
    Q_j chokes. A uniformly flattened passage pays friction on its small
    hydraulic diameter, not an orifice loss at every ring. Pressure lives in bands and flow on rings (staggered),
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
	# Outlet contraction: 'weisbach' (Cc = Cd_out + (1 - Cd_out) sigma^3 with sigma =
	# outlet area / the outlet band's section, as the interior throats: a sharp
	# small vent discharges at ~Cd_out, an open tube end at ~1) or 'fixed' (Cd_out).
	outlet_contraction: str = 'weisbach'
	p_fan_max: float = 800.0       # fan shutoff gauge pressure (Pa)
	Q_fan_max: float = 1.5         # fan free flow (m^3/s, ambient density)
	fan_curve: list = field(default_factory=list)  # optional [[p_gauge, Q], ...]
	# Blower speed ramp (a speed control turned up over time, e.g. the potentiometer of
	# Cros et al. 2012): relative speed n goes from fan_speed_start at t = 0 to 1 at
	# t = fan_ramp_s ('linear' or C1 'smooth' = smoothstep), then holds. Fan
	# affinity laws: the curve scales as Q -> n Q and p -> n^2 p (shutoff n^2 p_fan_max,
	# free flow n Q_fan_max). fan_ramp_s = 0: full speed from the start (default).
	fan_ramp_s: float = 0.0
	fan_speed_start: float = 1.0
	fan_ramp_shape: str = 'smooth'
	# Blower flow fluctuation (turbulence, motor ripple): relative speed
	# n(t) = n_ramp(t) (1 + xi(t)), xi a seeded, smooth random signal with rms
	# fan_noise_rms and a Lorentzian (Ornstein-Uhlenbeck-like) spectrum of
	# correlation time fan_noise_time_s, built from fixed random-phase sinusoids
	# so it is a pure function of time (retried steps see the same blower).
	fan_noise_rms: float = 0.0
	fan_noise_time_s: float = 0.5
	fan_noise_seed: int = 1
	# Porous fabric: face velocity (m/s) through the wall at the reference
	# pressure drop (ASTM D737 uses 125 Pa); 0 = airtight (coated) fabric.
	wall_permeability_m_s: float = 0.0
	wall_permeability_ref_pa: float = 125.0
	min_area_fraction: float = 1e-3  # throat clamp, fraction of the rest throat area
	min_volume_fraction: float = 0.02  # band volume clamp, fraction of rest volume
	# Collapsed bands (implicit integrator): the air's state uses the effective volume
	# V_eff = sqrt(max(V, 0)^2 + V_c^2), V_c = collapse_volume_fraction x rest volume.
	# An open band (V >> V_c) is unchanged; as a band flattens its pressure stops
	# responding to further squeezing (dV_eff/dV = 0.98 at half volume, 0.71 at
	# V_c, 0 when flat) and follows the flow through it instead: flattened fabric
	# holds no air chamber, its layers' contact carries the load. Without it a
	# band at 1-16 % volume was a tiny stiff chamber (p_atm/V): -0.4..-1.6 kPa
	# readings and coupling failures. 0 restores the plain floor.
	collapse_volume_fraction: float = 0.1
	friction_factor: float = 0.02  # Darcy wall friction along each ring spacing
	# Direction-change (bend/elbow) loss. Air that turns a corner separates from the
	# inside wall and contracts even where the section does not narrow; the throat
	# law above only charges narrowing and friction. 'weisbach': Weisbach's elbow
	# coefficient zeta(phi) = 0.9457 sin^2(phi/2) + 2.047 sin^4(phi/2) (~1 at
	# 90 deg, ~3 at 180 deg), phi the turn of the centreline across a window of
	# bend_window_diameters tube diameters around the throat, shared over the
	# throats in that window (so a sharp kink costs ~zeta(phi) in total and the
	# result does not depend on the band size), referenced to the local section
	# (a flattened crease turns fast air). 'none' restores the old law.
	bend_loss: str = 'weisbach'
	bend_window_diameters: float = 1.0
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
			if key in ('bands', 'cap_rows', 'comment', 'implicit_pressure', 'outside_air', 'momentum_flux', 'gas_hessian', 'arm_bands', 'gas_coupling', 'gas_network_predictor', 'gas_trapped_threshold', 'gas_throat_predictor', 'gas_volume', 'wall_suction', 'step_control', 'suction_cap_pa', 'wall_flow_loads', 'preflow_s'):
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
		if not 0 <= self.collapse_volume_fraction < 1:
			raise ValueError('collapse_volume_fraction must be in [0, 1)')
		if self.bend_loss not in ('weisbach', 'none'):
			raise ValueError("bend_loss is 'weisbach' or 'none'")
		if not (math.isfinite(self.bend_window_diameters) and self.bend_window_diameters >= 0):
			raise ValueError('bend_window_diameters must be finite and >= 0')
		if self.outlet_contraction not in ('weisbach', 'fixed'):
			raise ValueError('outlet_contraction must be "weisbach" or "fixed"')
		if self.integrator not in ('explicit', 'implicit') or int(self.implicit_substeps) < 1:
			raise ValueError('integrator must be explicit or implicit, with implicit_substeps >= 1')
		if not (math.isfinite(self.fan_ramp_s) and self.fan_ramp_s >= 0) or not 0 <= self.fan_speed_start <= 1:
			raise ValueError('fan_ramp_s must be >= 0 and fan_speed_start in [0, 1]')
		if not (math.isfinite(self.fan_noise_rms) and 0 <= self.fan_noise_rms < 0.5) or not self.fan_noise_time_s > 0:
			raise ValueError('fan_noise_rms must be in [0, 0.5) and fan_noise_time_s > 0')
		if self.fan_ramp_shape not in ('linear', 'smooth'):
			raise ValueError("fan_ramp_shape is 'linear' or 'smooth'")
		if self.fan_curve:
			curve = [tuple(map(float, point)) for point in self.fan_curve]
			if len(curve) < 2 or curve[0][0] != 0 or curve[-1][1] != 0:
				raise ValueError('Fan curve must run from zero pressure to zero flow')
			for (p0, q0), (p1, q1) in zip(curve, curve[1:]):
				if p1 <= p0 or q1 > q0:
					raise ValueError('Fan curve must increase pressure and not increase flow')
			self.fan_curve = curve


_FAN_NOISE_CACHE = {}


def fan_noise(params, t):
	"""Blower fluctuation xi(t): 64 random-phase sinusoids, log-spaced frequencies
	from 0.02/tau to 20/tau Hz, amplitudes from a Lorentzian spectrum
	S(f) ~ 1/(1+(2 pi f tau)^2), scaled to rms fan_noise_rms. Deterministic in t."""
	if params.fan_noise_rms <= 0:
		return 0.0
	key = (params.fan_noise_rms, params.fan_noise_time_s, params.fan_noise_seed)
	if key not in _FAN_NOISE_CACHE:
		tau = params.fan_noise_time_s
		rng = np.random.default_rng(params.fan_noise_seed)
		edges = np.geomspace(0.02/tau, 20/tau, 65)
		f = np.sqrt(edges[1:]*edges[:-1])
		power = (edges[1:]-edges[:-1])/(1+(2*math.pi*f*tau)**2)
		amp = np.sqrt(2*power)
		amp *= params.fan_noise_rms/math.sqrt(0.5*(amp**2).sum())
		_FAN_NOISE_CACHE[key] = (2*math.pi*f, amp, rng.uniform(0, 2*math.pi, len(f)))
	w, amp, phase = _FAN_NOISE_CACHE[key]
	return float((amp*np.sin(w*t+phase)).sum())


def colored_noise(rms, tau, seed, t):
	"""Seeded smooth random signal (rms `rms`, Lorentzian spectrum, correlation time `tau`),
	a pure function of t: the generator behind fan_noise, for other disturbances."""
	if rms <= 0:
		return 0.0
	class _P:
		pass
	p = _P()
	p.fan_noise_rms, p.fan_noise_time_s, p.fan_noise_seed = rms, tau, seed
	return fan_noise(p, t)


def fan_speed(params, t):
	"""Relative blower speed at time t (s): ramp (1 without one) times (1 + fluctuation)."""
	if params.fan_ramp_s <= 0 or t >= params.fan_ramp_s:
		n = 1.0
	else:
		s = max(t, 0.0)/params.fan_ramp_s
		if params.fan_ramp_shape == 'smooth':
			s = s*s*(3-2*s)
		n = params.fan_speed_start+(1-params.fan_speed_start)*s
	if params.fan_noise_rms > 0:
		n *= max(1+fan_noise(params, t), 0.0)
	return n


def fan_mass_flow(params, p_gauge, speed=1.0):
	"""Same check-valved fan law as AirChamber::fanMassFlow, at relative speed
	`speed` (affinity laws: Q -> n Q at p -> n^2 p)."""
	if speed != 1.0:
		if speed <= 0:
			return 0.0
		return speed*fan_mass_flow(params, p_gauge/(speed*speed))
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


def fan_mass_flow_smooth(params, p_gauge, speed=1.0):
	"""fan_mass_flow with a finite slope at shutoff (for the Newton solve)."""
	if speed != 1.0:
		if speed <= 0:
			return 0.0
		return speed*fan_mass_flow_smooth(params, p_gauge/(speed*speed))
	if params.fan_curve:
		return fan_mass_flow(params, p_gauge)
	if p_gauge <= 0:
		return params.rho_atm()*params.Q_fan_max
	s = 1-p_gauge/params.p_fan_max
	s = 0.5*(s+math.sqrt(s*s+1e-6))  # smooth max(s, 0): the check valve closes without a corner
	return params.rho_atm()*params.Q_fan_max*_smooth_sqrt(s, 1e-3)


def wall_leak_mass_flow(params, p_gauge, rho, coefficients):
	"""Mass flow out through porous fabric, per band: Darcy (linear) in the gauge
	pressure, q = permeability * p / p_ref through the band's wall area; band
	density for outflow, ambient for inflow. Fabric permeability is reported as
	the face velocity at a reference pressure drop (ASTM D737 / ISO 9237)."""
	p_gauge = np.asarray(p_gauge, dtype=float)
	density = np.where(p_gauge >= 0, rho, params.rho_atm())
	return density*coefficients*p_gauge


def outlet_mass_flow_smooth(params, p_gauge, rho, area, eps=1.0):
	"""outlet_mass_flow with a linear core below eps Pa (finite slope at 0)."""
	if area <= 0:
		return 0.0
	density = rho if p_gauge >= 0 else params.rho_atm()
	return params.Cd_out*area*math.sqrt(2*density)*_smooth_sqrt(p_gauge, eps)


def weisbach_elbow(phi):
	"""Weisbach's elbow (mitre bend) loss coefficient for a turn of phi radians."""
	s2 = np.sin(0.5*np.asarray(phi, dtype=float))**2
	return 0.9457*s2+2.047*s2*s2


class BendWindows:
	"""Throat neighbourhoods for the bend loss on a chain or tree of bands.

	Each throat j (bands eu[j] -> ev[j]) looks upstream (towards the blower) and
	downstream along its own branch until about half a window (window x the
	throat's rest diameter) is covered on each side. The turn phi_j is the angle
	between the band axes at the two window ends and the throat's share is its
	spacing over the window's total spacing."""
	def __init__(self, eu, ev, rest_axes, rest_diameters, window):
		self.eu, self.ev = np.asarray(eu, dtype=int), np.asarray(ev, dtype=int)
		self.half = 0.5*float(window)*np.asarray(rest_diameters, dtype=float)
		self.parent = {}
		children = {}
		for j, (u, v) in enumerate(zip(self.eu, self.ev)):
			self.parent[int(v)] = (int(u), j)
			children.setdefault(int(u), []).append((int(v), j))
		axes = np.asarray(rest_axes, dtype=float)
		# Downstream continuation: the child whose rest axis best continues the band's own
		# (the torso past an arm junction; an arm's next band along the arm).
		self.child = {u: max(c, key=lambda vj: float(axes[u]@axes[vj[0]])) for u, c in children.items()}

	def turns(self, axes, spacing):
		axes = np.asarray(axes, dtype=float)
		spacing = np.asarray(spacing, dtype=float)
		phi = np.zeros(len(self.eu))
		share = np.ones(len(self.eu))
		for j, (u, v) in enumerate(zip(self.eu, self.ev)):
			total = float(spacing[j])
			up, acc = int(u), 0.0
			while acc < self.half[j] and up in self.parent:
				up, e = self.parent[up]
				acc += float(spacing[e])
			total += acc
			down, acc = int(v), 0.0
			while acc < self.half[j] and down in self.child:
				down, e = self.child[down]
				acc += float(spacing[e])
			total += acc
			c = float(np.clip(axes[up]@axes[down], -1.0, 1.0))
			phi[j] = math.acos(c)
			share[j] = float(spacing[j])/max(total, 1e-12)
		return phi, share


def throat_loss_coefficient(A, tube, friction, Cd):
	"""K_j * 2 rho of the throat law (see AirChain.throat_loss), scalar."""
	sigma = min(1.0, A/tube)
	cc = Cd+(1-Cd)*sigma**3
	return max(max(1/(cc*A)-1/tube, 0.0)**2+friction/tube**2, 1e-9/tube**2)


def wall_suction_pressure(A, A_ref, K0, A_t, Cd, tube, friction):
	"""Bernoulli suction (Pa, >= 0) at a wall ring of open area A, as GAS_BANDS.h:
	s = K(A) (1/A^2 - 1/A_ref^2), K(A) = K0 L(A_t)/L(min(A, A_t)), K0 = Q^2/(2 rho),
	A_t the throat area the chain's flow Q went through."""
	if A >= A_ref:
		return 0.0
	A = max(A, 1e-3*A_ref)
	A_t = max(A_t, 1e-3*A_ref)
	L = lambda a: throat_loss_coefficient(a, tube, friction, Cd)
	return K0*L(A_t)/L(min(A, A_t))*(1/A**2-1/A_ref**2)


def capped_suction_k0(K0, A_ref, A_t, Cd, tube, friction, cap, samples=48):
	"""K0 scaled so the ring's suction never exceeds cap at any open area: the
	largest s(A) over A in [1e-3 A_ref, A_ref] (log-spaced) is found
	numerically (where the peak sits depends on A_t against A_ref), and s is
	linear in K0."""
	if K0 <= 0 or cap <= 0:
		return 0.0 if cap <= 0 else K0
	grid = A_ref*np.logspace(-3, 0, samples, endpoint=False)
	peak = max(wall_suction_pressure(float(a), A_ref, K0, A_t, Cd, tube, friction) for a in np.append(grid, min(A_t, A_ref)*(1-1e-9)))
	return K0*min(1.0, cap/peak) if peak > 0 else K0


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
		self.vertex_count = columns*rows

	def vertex_rest_radius(self, rest_x):
		"""Per-vertex rest radius from its ring's vector area (cap rows: top torso ring)."""
		rest_x = np.asarray(rest_x, dtype=float)
		radius = [math.sqrt(float(np.linalg.norm(ring_vector_area(rest_x, self.ring(min(row, self.torso_top)))[0]))/math.pi)
			for row in range(self.rows)]
		return np.array(radius)[np.arange(self.vertex_count)//self.columns]

	def vertex_bands(self):
		return np.array([self.row_band(r) for r in np.arange(self.vertex_count)//self.columns])

	def face_bands(self):
		return np.asarray(self.band_of_face, dtype=int)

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
		x = np.asarray(x, dtype=float)[:self.vertex_count]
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
		throats, throat_rows, nonplanar, perimeters = [], [], [], []
		flow_normal = getattr(self, 'throat_area_mode', 'flow_normal') == 'flow_normal'
		for j, window in enumerate(windows):
			if flow_normal:
				# Open area seen along the flow: the ring's vector area projected on the
				# chord between the two pressure nodes. An oblique ring in a bent tube
				# (mesh rows are not cross-sections there) and a warped ring at a fold
				# both overstate or understate the passage as a raw vector area.
				t = ring_center[self.mid_rows[j+1]]-ring_center[self.mid_rows[j]]
				tn = float(np.linalg.norm(t))
				t = t/tn if tn > 1e-9 else None
			else:
				t = None
			area_of = (lambda r: abs(float(ring_normal[r]@t))) if t is not None else (lambda r: ring_area[r])
			row = min(window, key=area_of)
			throats.append(area_of(row))
			throat_rows.append(row)
			ring_points = x[self.ring(row)]
			perimeters.append(float(np.linalg.norm(np.roll(ring_points, -1, axis=0)-ring_points, axis=1).sum()))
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
		# A band folded back through one of its own end planes makes the closed
		# planar-cap volume meaningless (it can even go negative). Fall back to
		# the frustum of its two end rings there, and count the fallbacks.
		# With exact band volumes in C-IPC the adapter turns this off
		# (volume_fallback = False): C-IPC moves the fabric against the closed
		# volume, so the air must use it too (floored at min_volume_fraction).
		# Switching between the closed volume (~0) and the frustum (~0.4 V0) on
		# alternate steps at a flat-folded arm root put 15 kPa spikes in.
		fallbacks = 0
		for k in range(self.count):
			if volumes[k] <= 0 and getattr(self, 'volume_fallback', True):
				lo, hi = self.cuts[k], self.cuts[k+1]
				volumes[k] = 0.5*(ring_area[lo]+ring_area[hi])*float(np.linalg.norm(ring_center[hi]-ring_center[lo]))
				fallbacks += 1
		# Flow direction at each face for the momentum (turning) force: the discrete
		# centerline through base ring centre, band mid-ring centres and outlet ring
		# centre. Ring-plane tilt is not used (a tilted or sheared ring does not
		# turn the flow); centroids average over the whole ring, so the polyline is
		# smooth except where the tube really bends or kinks.
		points = [ring_center[self.cuts[0]], *mids, ring_center[self.cuts[-1]]]
		flow_directions = []
		previous = np.array([0.0, 1.0, 0.0])
		for k in range(len(points)-1):
			d = points[k+1]-points[k]
			n = float(np.linalg.norm(d))
			previous = d/n if n > 1e-9 else previous
			flow_directions.append(previous)
		flow_directions = np.array(flow_directions)
		band_axes = []
		for k in range(self.count):
			a = flow_directions[k]+flow_directions[k+1]
			n = float(np.linalg.norm(a))
			band_axes.append(a/n if n > 1e-12 else flow_directions[k])
		band_axes = np.array(band_axes)
		spacing = np.array([np.linalg.norm(mids[k]-mids[k-1]) for k in range(1, self.count)])
		lengths = np.array([np.linalg.norm(ring_center.get(self.cuts[k+1], mids[k])-ring_center[self.cuts[k]])
			for k in range(self.count)])
		return {'volumes': volumes, 'throat_areas': throats, 'throat_spacing': spacing,
			'band_wall_areas': self.band_wall_areas(x),
			'band_lengths': lengths, 'outlet_area': (abs(float(ring_normal[self.cuts[-1]]@flow_directions[-1]))
				if getattr(self, 'throat_area_mode', 'flow_normal') == 'flow_normal' else ring_area[self.cuts[-1]]),
			'inlet_area': ring_area[self.cuts[0]], 'throat_rows': throat_rows,
			'throat_nonplanarity': np.array(nonplanar), 'flow_directions': flow_directions, 'band_axes': band_axes,
			'throat_perimeters': np.array(perimeters), 'volume_fallbacks': fallbacks}

	def row_band(self, row):
		"""Band that owns mesh row `row` (boundary rings go to the band above)."""
		return int(min(np.searchsorted(np.asarray(self.cuts[1:-1]), row, side='right'), self.count-1))

	def band_surface(self, k):
		"""Closed surface of band k as band_volume measures it: fabric faces and
		end-ring caps [(ring vertex ids, +1 inflow side (c, r_i, r_i+1) / -1 outflow
		side (c, r_i+1, r_i))], fan centre = ring vertex mean."""
		return self.band_faces[k], [(self.ring(self.cuts[k]), +1), (self.ring(self.cuts[k+1]), -1)]

	def suction_rings(self):
		"""Mesh rings exposed to wall suction: every ring of every throat window,
		with the throat index, the band owning the ring and its neighbour rings
		(local flow direction and tributary length)."""
		out = []
		for j, window in enumerate(self.throat_windows()):
			for row in window:
				if not 0 < row < self.torso_top:
					continue
				out.append({'throat': j, 'band': self.row_band(row), 'ring': self.ring(row),
					'prev': self.ring(row-1), 'next': self.ring(row+1)})
		return out

	def band_wall_areas(self, x):
		"""Fabric area of each band (m^2), for wall leakage."""
		x = np.asarray(x, dtype=float)[:self.vertex_count]
		out = np.zeros(self.count)
		for k in range(self.count):
			f = self.band_faces[k]
			out[k] = 0.5*np.linalg.norm(np.cross(x[f[:, 1]]-x[f[:, 0]], x[f[:, 2]]-x[f[:, 0]]), axis=1).sum()
		return out

	def band_load_vectors(self, x, k):
		"""Unique vertices of band k and their unit-pressure load vectors.

		n_j = sum over the band's triangles at j of (b-a)x(c-a)/6, so the band's
		pressure load is p_k n_j. For a closed surface n_j is also dV/dx_j; the
		implicit C-IPC gas term uses it as the frozen volume-change direction.
		"""
		x = np.asarray(x, dtype=float)[:self.vertex_count]
		f = self.band_faces[k]
		share = np.cross(x[f[:, 1]]-x[f[:, 0]], x[f[:, 2]]-x[f[:, 0]])/6
		vectors = np.zeros_like(x)
		for i in range(3):
			np.add.at(vectors, f[:, i], share)
		verts = np.unique(f)
		return verts, vectors[verts]

	def pressure_loads(self, x, pressures):
		"""Per-vertex forces from band gauge pressures (same quadrature as C++)."""
		x = np.asarray(x, dtype=float)[:self.vertex_count]
		forces = np.zeros_like(x)
		for k, f in enumerate(self.band_faces):
			a, b, c = x[f[:, 0]], x[f[:, 1]], x[f[:, 2]]
			share = pressures[k]*np.cross(b-a, c-a)/6
			for i in range(3):
				np.add.at(forces, f[:, i], share)
		return forces


# ---------------------------------------------------------------- momentum

def spread_band_forces(forces, edges, geometry, band_sections, spread_diameters):
	"""Spread each band's turning force over the bands within spread_diameters
	local tube diameters along the flow path (triangular kernel weighted by band
	length; total force conserved). The discrete centreline puts all of a bend's
	curvature at one node, so at a fold the whole turning force landed on one
	band and creased it; the flow actually turns over roughly a diameter
	(separation and reattachment), so the force is spread over that length."""
	count = len(forces)
	lengths = np.maximum(np.asarray(geometry.get('band_lengths', np.ones(count)), dtype=float), 1e-6)
	spacing = np.asarray(geometry['throat_spacing'], dtype=float)
	if band_sections is None:
		band_sections = np.asarray(geometry['volumes'], dtype=float)/lengths
	diameters = 2*np.sqrt(np.maximum(np.asarray(band_sections, dtype=float), 1e-12)/math.pi)
	neighbours = [[] for _ in range(count)]
	for j, (u, v) in enumerate(edges):
		neighbours[u].append((v, float(spacing[j])))
		neighbours[v].append((u, float(spacing[j])))
	out = np.zeros_like(forces)
	for k in range(count):
		if not forces[k].any():
			continue
		radius = spread_diameters*diameters[k]
		dist = {k: 0.0}
		frontier = [k]
		while frontier:
			nxt = []
			for a in frontier:
				for b, d in neighbours[a]:
					nd = dist[a]+d
					if nd < radius and nd < dist.get(b, math.inf):
						dist[b] = nd
						nxt.append(b)
			frontier = nxt
		bands = np.array(list(dist))
		w = np.array([(1-dist[b]/radius if radius > 0 else 1.0)*lengths[b] for b in bands])
		out[bands] += np.outer(w/w.sum(), forces[k])
	return out


def momentum_band_forces(params, geometry, rest_throats, outlet_section, flows, band_density, fan_flow, outlet_flow, max_jet_speed,
		axis_rates=None, spread_diameters=0.0, band_sections=None, centrifugal=True, face_speed='section', outlet_speed_cap=None,
		centrifugal_scale=1.0):
	"""Force of the moving air on each band's walls from its curved path (N, per band).

	The 1D chain already carries the momentum balance along the flow path
	(inertance, throat and friction losses, pressure differences between
	bands): in a straight tube the walls take no momentum force, whatever the
	speed changes, and a collinear jet out of a narrow throat is the
	Borda-Carnot expansion already in the throat law. What the band pressure
	loads miss is the force needed to turn the flow, the fluid-conveying-pipe
	term rho*A*U^2*curvature. The flow direction at each face is the discrete
	centerline s_0..s_N (base centre -> band mid-ring centres -> outlet centre).
	Band k turns the flow from s_k to s_{k+1}; with a = unit bisector,
	    F_k = |Pi_k| (s_k - a) + |Pi_{k+1}| (a - s_{k+1}),
	    |Pi| = mdot^2 / (rho * Cc * A)  at the face,
	which is |Pi| (s_k - s_{k+1}) for steady flow: away from the centre of
	curvature. This is the centrifugal term M U^2 w'' of a fluid-conveying
	pipe; it acts like an axial compression and is what drives fire-hose
	divergence and garden-hose flutter (Paidoussis), so it tends to amplify
	bends, not straighten them. At a kink the centerline turns sharply and the
	face momentum is the fast jet through the throat.

	axis_rates (count x 3, d a_k / dt of each band's axis, lagged) adds the
	Coriolis term -2 mdot_k L_k da_k/dt (the 2 M U w_dot' term): flow along a
	rotating band. Without it the pipe-flow model has the centrifugal term but
	not the velocity-dependent coupling that sets flutter versus divergence. Cc = Cd + (1 - Cd) sigma^3
	is a Weisbach-type contraction coefficient (sigma = opening / open tube
	section; no vena contracta for an open ring). Faces: fan inlet (ambient
	density, base ring), controlling throat rings (upwind density, same area
	floor as the flow law), outlet (Cd_out, last band's rest section as its
	tube section). Jet speed is capped at max_jet_speed, the chain's low-Mach
	limit. Returns (forces[count, 3], info).

	face_speed 'section' (default, 2026-11-28): interior faces carry the flow at
	the mean section of their two bands (the conveyed-fluid speed U of pipe
	theory), not the jet through the throat. A jet's excess momentum is lost in
	its expansion (the Borda-Carnot term already in the throat law); turning it
	at full jet speed (median 24-27 m/s, up to 103 m/s, against ~13 m/s in the
	tube) made the momentum loads do more work on the fabric than the blower
	supplied (150 W against 139 W). Outlets keep their jet (a real thrust),
	capped at outlet_speed_cap (the speed the blower pressure can produce).
	'jet' restores the throat jet speeds.
	"""
	P = params
	count = len(band_density)
	rest = np.asarray(rest_throats, dtype=float)
	areas = np.maximum(np.asarray(geometry['throat_areas'], dtype=float), P.min_area_fraction*rest)
	edges = geometry.get('edges', [(k-1, k) for k in range(1, count)])
	outs = list(geometry.get('outlet_bands', [count-1]))
	outlet_areas = list(geometry.get('outlet_areas', [geometry['outlet_area']]))
	outlet_flows = list(np.atleast_1d(outlet_flow))
	if len(outlet_flows) == 1 and len(outs) > 1:
		outlet_flows = outlet_flows*len(outs)
	sections = list(np.atleast_1d(outlet_section))
	if len(sections) == 1 and len(outs) > 1:
		sections = sections*len(outs)
	if 'edge_directions' in geometry:
		inlet_dir = geometry['inlet_direction']
		edge_dirs = geometry['edge_directions']
		outlet_dirs = geometry['outlet_directions']
	else:
		s = np.asarray(geometry['flow_directions'], dtype=float)
		inlet_dir, edge_dirs, outlet_dirs = s[0], s[1:-1], [s[-1]]
	def contraction(cd, area, section):
		sigma = min(1.0, area/section) if section > 0 else 1.0
		return cd+(1-cd)*sigma**3
	# Faces: (signed mdot, density, jet area, unit direction, from band, to band);
	# -1 marks the fan (from) or the atmosphere (to).
	faces = [(fan_flow, P.rho_atm(), max(float(geometry['inlet_area']), 1e-12), inlet_dir, -1, 0)]
	if face_speed not in ('section', 'jet'):
		raise ValueError('face_speed must be "section" or "jet"')
	current_sections = None
	if face_speed == 'section' and ('volumes' not in geometry or 'band_lengths' not in geometry):
		face_speed = 'jet'  # no band sections given (synthetic geometry)
	if face_speed == 'section':
		vols = np.maximum(np.asarray(geometry['volumes'], dtype=float), 0.0)
		lens = np.maximum(np.asarray(geometry['band_lengths'], dtype=float), 1e-6)
		floor = np.asarray(band_sections, dtype=float)*P.min_volume_fraction if band_sections is not None else 0.0
		current_sections = np.maximum(vols/lens, floor)
	for j, (u, v) in enumerate(edges):
		q = float(flows[j])
		rho = band_density[u] if q >= 0 else band_density[v]
		if face_speed == 'section':
			area = max(0.5*(current_sections[u]+current_sections[v]), contraction(P.Cd_ring, areas[j], rest[j])*areas[j])
		else:
			area = contraction(P.Cd_ring, areas[j], rest[j])*areas[j]
		faces.append((q, rho, area, edge_dirs[j], u, v))
	n_inner = len(faces)
	for o, b in enumerate(outs):
		area = max(float(outlet_areas[o]), 1e-12)
		faces.append((float(outlet_flows[o]), band_density[b], contraction(P.Cd_out, area, float(sections[o]))*area,
			outlet_dirs[o], b, -1))
	magnitude, speeds, capped = [], [], 0
	for i, (mdot, rho, area, *_) in enumerate(faces):
		speed = abs(mdot)/(rho*area) if mdot else 0.0
		limit = max_jet_speed if (outlet_speed_cap is None or i < n_inner) else min(max_jet_speed, outlet_speed_cap)
		if speed > limit:
			speed, capped = limit, capped+1
		speeds.append(speed)
		magnitude.append(abs(mdot)*speed)
	forces = np.zeros((count, 3))
	coriolis = np.zeros((count, 3))
	turn = [0.0]*count
	lengths = np.asarray(geometry.get('band_lengths', np.zeros(count)), dtype=float)
	for k in range(count):
		incoming = [i for i, f in enumerate(faces) if f[5] == k]
		outgoing = [i for i, f in enumerate(faces) if f[4] == k]
		dirs = [np.asarray(faces[i][3], dtype=float) for i in incoming+outgoing]
		a = np.sum(dirs, axis=0) if dirs else np.zeros(3)
		n = float(np.linalg.norm(a))
		a = a/n if n > 1e-12 else (dirs[0] if dirs else np.zeros(3))
		for i in incoming:
			forces[k] += magnitude[i]*(np.asarray(faces[i][3], dtype=float)-a)
		for i in outgoing:
			forces[k] += magnitude[i]*(a-np.asarray(faces[i][3], dtype=float))
		turn[k] = max([float(np.degrees(np.arccos(np.clip(np.asarray(faces[i][3])@np.asarray(faces[o][3]), -1, 1))))
			for i in incoming for o in outgoing] or [0.0])
		if axis_rates is not None:
			through = 0.5*(sum(faces[i][0] for i in incoming)+sum(faces[i][0] for i in outgoing))
			coriolis[k] = -2*through*lengths[k]*np.asarray(axis_rates[k], dtype=float)
	if not centrifugal:
		forces = np.zeros_like(forces)
	elif spread_diameters > 0:
		forces = spread_band_forces(forces, edges, geometry, band_sections, spread_diameters)
	if centrifugal_scale != 1.0:
		# Diagnostic only (sensitivity of the instability threshold to the turning
		# load; not a physical setting).
		forces = centrifugal_scale*forces
	info_parts = {'max_centrifugal_band_force_n': float(np.linalg.norm(forces, axis=1).max()) if count else 0.0,
		'max_coriolis_band_force_n': float(np.linalg.norm(coriolis, axis=1).max()) if count else 0.0}
	forces = forces+coriolis
	info = {**info_parts, 'momentum_band_forces_n': forces.tolist(), 'coriolis_band_forces_n': coriolis.tolist(), 'max_jet_speed_m_s': float(max(speeds)),
		'capped_jets': capped, 'momentum_net_force_n': forces.sum(axis=0).tolist(),
		'max_face_momentum_flux_n': float(max(magnitude)), 'max_turn_deg': float(max(turn)),
		'max_coriolis_n': float(np.linalg.norm(coriolis, axis=1).max()) if count else 0.0}
	return forces, info


def distribute_band_forces(layout, x, forces):
	"""Spread each band's force over its vertices by lumped area (net force exact)."""
	x = np.asarray(x, dtype=float)[:layout.vertex_count]
	loads = np.zeros_like(x)
	for k, f in enumerate(layout.band_faces):
		area = 0.5*np.linalg.norm(np.cross(x[f[:, 1]]-x[f[:, 0]], x[f[:, 2]]-x[f[:, 0]]), axis=1)
		weight = np.zeros(len(x))
		for i in range(3):
			np.add.at(weight, f[:, i], area/3)
		total = weight.sum()
		if total > 0:
			loads += np.outer(weight/total, forces[k])
	return loads


# ---------------------------------------------------------------- dynamics

class AirChain:
	def __init__(self, params, geometry):
		self.P = params
		self.rest_volumes = np.asarray(geometry['volumes'], dtype=float).copy()
		self.rest_throats = np.asarray(geometry['throat_areas'], dtype=float).copy()
		self.rest_sections = self.rest_volumes/np.maximum(np.asarray(geometry['band_lengths'], dtype=float), 1e-9)
		if (self.rest_volumes <= 0).any() or not np.isfinite(self.rest_volumes).all():
			raise ValueError('Initial band volumes must be positive')
		self.m = params.rho_atm()*self.gas_volume(self.rest_volumes)
		# Extra pressure the blower works against (Pa): the adapter charges the net
		# work the air's momentum loads do on the fabric to the flow (energy
		# feedback); 0 without it.
		self.fan_extra_pa = 0.0
		# Air time advanced so far (s) and the blower's relative speed for the step
		# being solved (fan_ramp_s): set at the end of the interval (the implicit
		# step's state), identically in predict_response and the step it predicts.
		self.time = 0.0
		self.fan_speed = fan_speed(params, 0.0)
		self.m0 = float(self.m.sum())
		# Topology: interior throats as (upstream, downstream) band pairs and the
		# bands that discharge to atmosphere. A plain tube is the chain
		# (k-1, k) with the outlet on the last band; a figure with arms is a tree.
		n = len(self.m)
		edges = geometry.get('edges', [(k-1, k) for k in range(1, n)])
		self.eu = np.array([int(e[0]) for e in edges], dtype=int)
		self.ev = np.array([int(e[1]) for e in edges], dtype=int)
		self.outlet_bands = np.array(geometry.get('outlet_bands', [n-1]), dtype=int)
		self.is_chain = len(self.outlet_bands) == 1 and self.outlet_bands[0] == n-1 and \
			np.array_equal(self.eu, np.arange(n-1)) and np.array_equal(self.ev, np.arange(1, n))
		self.Q = np.zeros(len(self.eu))
		self.bend_windows = None
		if params.bend_loss != 'none' and len(self.eu) and 'band_axes' in geometry and 'throat_spacing' in geometry:
			self.bend_windows = BendWindows(self.eu, self.ev, geometry['band_axes'],
				2*np.sqrt(self.rest_throats/math.pi), params.bend_window_diameters)
		self.last_bend = None
		self.mass_in_total = 0.0
		self.mass_out_total = 0.0

	def acoustic_energy(self, V):
		"""Linearized acoustic + slug kinetic energy (J); a stability diagnostic."""
		rho = self.m/V
		p = self.gauge(self.m, V)
		c2 = self.P.R*self.P.T
		kinetic = 0.0
		if len(self.Q) and hasattr(self, 'inertance'):
			upstream = 0.5*(rho[self.eu]+rho[self.ev])
			kinetic = float((0.5*self.inertance*self.Q**2/upstream).sum())
		mean = float((p*V).sum()/V.sum())
		return kinetic+float((((p-mean)**2)*V/(2*rho*c2)).sum())

	def mass_balance_error(self):
		return float(self.m.sum()-(self.m0+self.mass_in_total-self.mass_out_total))

	def gauge(self, m, V):
		return m*self.P.R*self.P.T/V-self.P.p_atm

	def collapse_active(self):
		return self.P.integrator == 'implicit' and self.P.collapse_volume_fraction > 0

	def gas_volume(self, volumes):
		"""Volume the air's state uses for measured band volumes: the floored volume,
		or with collapse treatment sqrt(max(V, 0)^2 + V_c^2) (see ChainParams)."""
		V = np.asarray(volumes, dtype=float)
		if not self.collapse_active():
			return np.maximum(V, self.P.min_volume_fraction*self.rest_volumes)
		Vc = self.P.collapse_volume_fraction*self.rest_volumes
		return np.sqrt(np.maximum(V, 0.0)**2+Vc**2)

	def gas_volume_slope(self, volumes):
		"""d gas_volume / d measured volume."""
		V = np.asarray(volumes, dtype=float)
		if not self.collapse_active():
			return (V > self.P.min_volume_fraction*self.rest_volumes).astype(float)
		Vp = np.maximum(V, 0.0)
		return Vp/np.sqrt(Vp**2+(self.P.collapse_volume_fraction*self.rest_volumes)**2)

	def pressures(self, volumes):
		"""Gauge pressures of the current air state at measured band volumes."""
		return self.gauge(self.m, self.gas_volume(volumes))

	def _end_band(self, k, m_old, V, h, through, outlet_area):
		"""Backward-Euler mass of an end band with implicit fan/outlet flow.

		through = net interior ring inflow (already updated, held fixed).
		Net flow is nonincreasing in mass, so bisection is safe (as AirChamber).
		"""
		P, last = self.P, len(self.m)-1
		def boundary(mass):
			p = self.gauge(mass, V)
			inflow = fan_mass_flow(P, p, self.fan_speed) if k == 0 else 0.0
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

	def bend_coefficients(self, geometry, spacing):
		"""Per-throat bend loss coefficient (referenced to the throat's local section,
		added beside the friction term) and the turn angles, or zeros."""
		if self.bend_windows is None or 'band_axes' not in geometry:
			return np.zeros(len(self.eu))
		phi, share = self.bend_windows.turns(geometry['band_axes'], spacing)
		K = weisbach_elbow(phi)*share
		self.last_bend = (phi, K)
		return K

	def throat_loss(self, A, tube, friction):
		"""K_j * 2 rho: contraction/expansion loss plus friction (see module doc)."""
		P = self.P
		sigma = np.clip(A/tube, 0.0, 1.0)
		cc = P.Cd_ring+(1-P.Cd_ring)*sigma**3
		return np.maximum(1/(cc*A)-1/tube, 0.0)**2+friction/tube**2

	def _implicit_step(self, V, A, inertance, tube, loss, h, outlet_areas, z0=None):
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
		scale_Q = max(1e-6, float(np.abs(Q_old).max()) if n > 1 else 1e-6, fan_mass_flow(P, 0.0, self.fan_speed))
		eu, ev, outs = self.eu, self.ev, self.outlet_bands
		def outflows(m, p):
			return np.array([outlet_mass_flow_smooth(P, p[b], m[b]/V[b], a) for b, a in zip(outs, outlet_areas)])
		leak_c = getattr(self, 'wall_leak_coefficients', None)
		def leaks(m, p):
			return wall_leak_mass_flow(P, p, m/V, leak_c) if leak_c is not None else 0.0
		def residual(z):
			m, Q = z[:n], z[n:]
			p = m*RT/V-P.p_atm
			flow = np.zeros(n)
			flow[0] += fan_mass_flow_smooth(P, p[0]+self.fan_extra_pa, self.fan_speed)
			np.subtract.at(flow, outs, outflows(m, p))
			flow -= leaks(m, p)
			if len(Q):
				np.subtract.at(flow, eu, Q)
				np.add.at(flow, ev, Q)
				rho = 0.5*(m[eu]/V[eu]+m[ev]/V[ev])
				k = loss/(2*rho)
				rq = inertance*(Q-Q_old)/h-(p[eu]-p[ev])+k*Q*np.abs(Q)
			rm = m-m_old-h*flow
			return np.concatenate([rm/scale_m, rq/(np.abs(inertance)*scale_Q/h+1e-30)]) if len(Q) else rm/scale_m
		z = np.concatenate([m_old, Q_old])
		r = residual(z)
		if z0 is not None and (np.asarray(z0)[:n] > 0).all():
			# Start from the in-step linear prediction when it is the better guess.
			r0 = residual(np.asarray(z0, dtype=float))
			if np.abs(r0).max() < np.abs(r).max():
				z, r = np.asarray(z0, dtype=float).copy(), r0
		# Finite-difference Jacobian by column groups: a band mass appears only in
		# its own mass row and in the momentum rows of its throats; a throat flow
		# only in its two bands' mass rows and its own momentum row. Columns with
		# no row in common are perturbed together (greedy colouring: 3 groups for
		# a chain, a few more at junctions) with the same differences as one at a
		# time, since each row sees exactly one perturbed column of a group.
		size = len(z)
		rows_of = [[c] for c in range(n)]+[[] for _ in range(len(eu))]
		for e, (u, v) in enumerate(zip(eu, ev)):
			rows_of[u].append(n+e)
			rows_of[v].append(n+e)
			rows_of[n+e] = [u, v, n+e]
		rows_of = [np.array(sorted(r)) for r in rows_of]
		groups, used = [], []
		for c in range(size):
			for g, taken in zip(groups, used):
				if not taken.intersection(rows_of[c].tolist()):
					g.append(c)
					taken.update(rows_of[c].tolist())
					break
			else:
				groups.append([c])
				used.append(set(rows_of[c].tolist()))
		groups = [np.array(g) for g in groups]
		mean_m = scale_m.mean()
		for _ in range(50):
			if np.abs(r).max() < 1e-11:
				break
			J = np.zeros((size, size))
			for group in groups:
				if not len(group):
					continue
				zp = z.copy()
				steps = np.array([1e-7*max(abs(z[c]), mean_m if c < n else scale_Q) for c in group])
				zp[group] += steps
				diff = residual(zp)-r
				for c, e in zip(group, steps):
					rows = rows_of[c]
					J[rows, c] = diff[rows]/e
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
		inflow = fan_mass_flow_smooth(P, p[0]+self.fan_extra_pa, self.fan_speed)
		# Book the outlets so the boundary transfer equals the accepted total mass
		# change; split between outlets in proportion to their flow laws.
		outflow = inflow-(m.sum()-m_old.sum())/h
		leak_total = float(np.sum(leaks(m, p)))
		self.wall_leak_flow = leak_total
		laws = outflows(m, p)
		share = laws/laws.sum() if laws.sum() > 0 else np.full(len(laws), 1/len(laws))
		self.outlet_flows = (outflow-leak_total)*share
		self.m, self.Q = m, Q
		return inflow, outflow, float(np.abs(p).max())

	def _implicit_advance(self, V_a, V_b, A, inertance, tube, loss, h, outlet_areas, depth=0, z0=None):
		"""One backward-Euler step from volumes V_a to V_b; if Newton fails (very
		small throats can leave it without a usable Jacobian at zero flow), the
		step is retried as two half steps, down to h/64. A purely numerical
		fallback: the equations solved are unchanged. Returns (mass in, mass out, peak)."""
		try:
			inflow, outflow, top = self._implicit_step(V_b, A, inertance, tube, loss, h, outlet_areas, z0=z0)
			return h*inflow, h*outflow, top
		except RuntimeError:
			if depth >= 6:
				raise
		self.retries += 1
		V_mid = 0.5*(V_a+V_b)
		in1, out1, top1 = self._implicit_advance(V_a, V_mid, A, inertance, tube, loss, 0.5*h, outlet_areas, depth+1)
		in2, out2, top2 = self._implicit_advance(V_mid, V_b, A, inertance, tube, loss, 0.5*h, outlet_areas, depth+1)
		return in1+in2, out1+out2, max(top1, top2)

	def _coefficients(self, geometry):
		"""End-of-step volumes and flow coefficients from a measured geometry (as in step)."""
		P = self.P
		V_geom = np.maximum(np.asarray(geometry['volumes'], dtype=float), P.min_volume_fraction*self.rest_volumes)
		V = self.gas_volume(geometry['volumes'])
		A = np.maximum(np.asarray(geometry['throat_areas'], dtype=float), P.min_area_fraction*self.rest_throats)
		lengths = np.maximum(np.asarray(geometry['band_lengths'], dtype=float), 1e-6)
		spacing = np.maximum(np.asarray(geometry['throat_spacing'], dtype=float), 1e-6)
		mean_area = V_geom/lengths
		eu, ev = self.eu, self.ev
		outlet_areas = self.outlet_flow_areas(geometry, mean_area)
		inertance = spacing/(0.5*(mean_area[eu]+mean_area[ev])) if len(eu) else np.zeros(0)
		tube = 0.5*(mean_area[eu]+mean_area[ev]) if len(eu) else np.zeros(0)
		if len(eu):
			perimeter = np.asarray(geometry.get('throat_perimeters', 2*np.sqrt(math.pi*tube)), dtype=float)
			hydraulic = np.maximum(4*tube/np.maximum(perimeter, 1e-9), 1e-6)
			friction = P.friction_factor*spacing/hydraulic+self.bend_coefficients(geometry, spacing)
		else:
			friction = np.zeros(0)
		loss = self.throat_loss(A, tube, friction) if len(eu) else np.zeros(0)
		self._set_wall_leak(geometry)
		return V, A, inertance, tube, loss, outlet_areas

	def outlet_flow_areas(self, geometry, mean_area):
		"""Outlet areas as seen by the outlet law (which multiplies by Cd_out): with
		Weisbach contraction each is scaled by Cc/Cd_out, Cc = Cd_out + (1 - Cd_out)
		sigma^3, sigma = area / the outlet band's mean section (capped at 1)."""
		areas = [float(a) for a in geometry.get('outlet_areas', [geometry['outlet_area']])]
		if self.P.outlet_contraction == 'fixed':
			return areas
		cd = self.P.Cd_out
		out = []
		for b, a in zip(self.outlet_bands, areas):
			sigma = min(1.0, a/float(mean_area[b])) if mean_area[b] > 0 else 1.0
			out.append(a*(cd+(1-cd)*sigma**3)/cd)
		self.outlet_cc = [o*cd/a if a > 0 else cd for o, a in zip(out, areas)]
		return out

	def _set_wall_leak(self, geometry):
		"""Per-band leak coefficient (m^3/s per Pa) through porous fabric."""
		P = self.P
		if P.wall_permeability_m_s <= 0 or 'band_wall_areas' not in geometry:
			self.wall_leak_coefficients = None
			return
		self.wall_leak_coefficients = P.wall_permeability_m_s/P.wall_permeability_ref_pa*np.asarray(geometry['band_wall_areas'], dtype=float)

	def _residual_in_volume(self, m_old, Q_old, A, inertance, loss, h, outlet_areas):
		"""The backward-Euler residual of _implicit_step as a function of (z, V), scaled the same way."""
		P, n = self.P, len(m_old)
		RT = P.R*P.T
		scale_m = np.maximum(m_old, 1e-12)
		scale_Q = max(1e-6, float(np.abs(Q_old).max()) if n > 1 else 1e-6, fan_mass_flow(P, 0.0, self.fan_speed))
		eu, ev, outs = self.eu, self.ev, self.outlet_bands
		leak_c = getattr(self, 'wall_leak_coefficients', None)
		def residual(z, V):
			m, Q = z[:n], z[n:]
			p = m*RT/V-P.p_atm
			flow = np.zeros(n)
			flow[0] += fan_mass_flow_smooth(P, p[0]+self.fan_extra_pa, self.fan_speed)
			np.subtract.at(flow, outs, np.array([outlet_mass_flow_smooth(P, p[b], m[b]/V[b], a) for b, a in zip(outs, outlet_areas)]))
			if leak_c is not None:
				flow -= wall_leak_mass_flow(P, p, m/V, leak_c)
			if not len(Q):
				return (m-m_old-h*flow)/scale_m
			np.subtract.at(flow, eu, Q)
			np.add.at(flow, ev, Q)
			rm = m-m_old-h*flow
			rho = 0.5*(m[eu]/V[eu]+m[ev]/V[ev])
			rq = inertance*(Q-Q_old)/h-(p[eu]-p[ev])+loss/(2*rho)*Q*np.abs(Q)
			return np.concatenate([rm/scale_m, rq/(np.abs(inertance)*scale_Q/h+1e-30)])
		return residual

	def predict_response(self, geometry, h, dV=None, throat_areas=None):
		"""Gauge pressures after a backward-Euler air step of length h with the walls
		held at `geometry` (p0), and their linear response to the end-of-step band
		volumes, S = dp/dV (n x n). Used to couple the air network into the native
		step: the fabric then sees p0 + S dV, so a band whose volume changes draws
		air from (or pushes it into) its neighbours and the outlets within the step,
		instead of behaving as a sealed volume. The chain state is not changed.
		With dV (predicted end-of-step volume change), the step is solved and
		linearized at volumes + dV instead (p0 is then the pressure there)."""
		self.fan_speed = fan_speed(self.P, self.time+h)
		P, n = self.P, len(self.m)
		RT = P.R*P.T
		if dV is not None:
			geometry = dict(geometry, volumes=np.asarray(geometry['volumes'], dtype=float)+np.asarray(dV, dtype=float))
		if throat_areas is not None:
			geometry = dict(geometry, throat_areas=np.asarray(throat_areas, dtype=float))
		V, A, inertance, tube, loss, outlet_areas = self._coefficients(geometry)
		saved = (self.m.copy(), self.Q.copy(), getattr(self, 'outlet_flows', None), getattr(self, 'retries', 0))
		m_old, Q_old = self.m.copy(), self.Q.copy()
		try:
			self.retries = 0
			self._implicit_advance(V, V, A, inertance, tube, loss, h, outlet_areas)
			z = np.concatenate([self.m, self.Q])
		finally:
			self.m, self.Q, self.outlet_flows, self.retries = saved
		residual = self._residual_in_volume(m_old, Q_old, A, inertance, loss, h, outlet_areas)
		eu, ev = self.eu, self.ev
		size = len(z)
		rows_of = [[c] for c in range(n)]+[[] for _ in range(len(eu))]
		for e, (u, v) in enumerate(zip(eu, ev)):
			rows_of[u].append(n+e)
			rows_of[v].append(n+e)
			rows_of[n+e] = [u, v, n+e]
		rows_of = [np.array(sorted(r)) for r in rows_of]
		groups, used = [], []
		for c in range(size):
			for g, taken in zip(groups, used):
				if not taken.intersection(rows_of[c].tolist()):
					g.append(c)
					taken.update(rows_of[c].tolist())
					break
			else:
				groups.append([c])
				used.append(set(rows_of[c].tolist()))
		r0 = residual(z, V)
		scale_Q = max(1e-6, float(np.abs(Q_old).max()) if n > 1 else 1e-6, fan_mass_flow(P, 0.0, self.fan_speed))
		mean_m = float(np.maximum(m_old, 1e-12).mean())
		J = np.zeros((size, size))
		RV = np.zeros((size, n))
		for group in groups:
			zp = z.copy()
			steps = np.array([1e-7*max(abs(z[c]), mean_m if c < n else scale_Q) for c in group])
			zp[group] += steps
			diff = residual(zp, V)-r0
			for c, e in zip(group, steps):
				J[rows_of[c], c] = diff[rows_of[c]]/e
			volume_cols = [c for c in group if c < n]
			if volume_cols:
				Vp = V.copy()
				dv = 1e-7*V[volume_cols]
				Vp[volume_cols] += dv
				diff = residual(z, Vp)-r0
				for c, e in zip(volume_cols, dv):
					RV[rows_of[c], c] = diff[rows_of[c]]/e
		dz = -np.linalg.solve(J, RV)
		m = z[:n]
		self.predicted_mass = m.copy()
		# What the coming native step is coupled to; step(..., use_pending=True)
		# advances the air over that step with these same flow coefficients.
		self.pending = {'coefficients': (A, inertance, tube, loss, outlet_areas), 'z': z.copy(), 'dz': dz, 'V': V.copy(), 'h': h}
		p0 = m*RT/V-P.p_atm
		S = (RT/V)[:, None]*dz[:n]-np.diag(m*RT/V**2)
		# S is d p / d gas volume; the fabric moves the measured volume.
		S = S*self.gas_volume_slope(geometry['volumes'])[None, :]
		return p0, S

	def step(self, geometry, dt, previous_volumes=None, use_pending=False):
		"""Advance the air by dt (see _step); the blower runs at its ramp speed for
		the end of the interval and the air time advances by dt."""
		self.fan_speed = fan_speed(self.P, self.time+dt)
		record = self._step(geometry, dt, previous_volumes, use_pending)
		self.time += dt
		record['fan_speed'] = float(self.fan_speed)
		return record

	def _step(self, geometry, dt, previous_volumes=None, use_pending=False):
		"""Advance the air by dt; returns a record.

		use_pending (network coupling): advance with the flow coefficients
		(throat and outlet areas, inertances, losses) that the last
		predict_response handed to the native step, from its linear prediction,
		to the measured end volumes. The fabric was moved against exactly that
		air response; re-solving the step with the end-of-step throats instead
		(a throat can open or close within one step at a fold) gave the air a
		different history than the one the fabric felt, and in a band whose air
		is cut off that mismatch alone was kPa (alternating pressure spikes).

		Otherwise throats and lengths are held at `geometry`. Band volumes move linearly from
		previous_volumes (if given) to geometry['volumes'] across the substeps, so
		wall motion compresses the air smoothly instead of as a per-step piston jump.
		"""
		P = self.P
		self._set_wall_leak(geometry)
		V_geom = np.maximum(np.asarray(geometry['volumes'], dtype=float), P.min_volume_fraction*self.rest_volumes)
		V_end = self.gas_volume(geometry['volumes'])
		V_start = V_end if previous_volumes is None else self.gas_volume(previous_volumes)
		V = V_end
		A = np.maximum(np.asarray(geometry['throat_areas'], dtype=float), P.min_area_fraction*self.rest_throats)
		lengths = np.maximum(np.asarray(geometry['band_lengths'], dtype=float), 1e-6)
		spacing = np.maximum(np.asarray(geometry['throat_spacing'], dtype=float), 1e-6)
		mean_area = V_geom/lengths
		eu, ev = self.eu, self.ev
		outlet_areas = self.outlet_flow_areas(geometry, mean_area)
		inertance = spacing/(0.5*(mean_area[eu]+mean_area[ev])) if len(eu) else np.zeros(0)
		c = math.sqrt(P.R*P.T)
		h_max = P.cfl*float(lengths.min())/c
		substeps = min(P.max_substeps, max(1, math.ceil(dt/h_max)))
		h = dt/substeps
		mass_in = mass_out = 0.0
		self.inertance = inertance
		tube = 0.5*(mean_area[eu]+mean_area[ev]) if len(eu) else np.zeros(0)
		if len(eu):
			# Hydraulic diameter 4A/P with the fabric perimeter of the controlling ring:
			# the tube diameter when round, the slot gap scale when flattened.
			perimeter = np.asarray(geometry.get('throat_perimeters', 2*np.sqrt(math.pi*tube)), dtype=float)
			hydraulic = np.maximum(4*tube/np.maximum(perimeter, 1e-9), 1e-6)
			friction = P.friction_factor*spacing/hydraulic+self.bend_coefficients(geometry, spacing)
		else:
			friction = np.zeros(0)
		loss = self.throat_loss(A, tube, friction) if len(eu) else np.zeros(0)
		peak = 0.0
		pending = getattr(self, 'pending', None)
		self.pending = None
		if use_pending and pending is not None and P.integrator == 'implicit' and abs(pending['h']-dt) <= 1e-9*dt:
			A, inertance, tube, loss, outlet_areas = pending['coefficients']
			self.inertance = inertance
			self.retries = 0
			z0 = pending['z']+pending['dz']@(V_end-pending['V'])
			mass_in, mass_out, peak = self._implicit_advance(V_start, V_end, A, inertance, tube, loss, dt, outlet_areas, z0=z0)
			self.mass_in_total += mass_in
			self.mass_out_total += mass_out
			p = self.gauge(self.m, V_end)
			record = self._record(geometry, p, 1, peak, mass_in, mass_out)
			record['air_coefficients'] = 'in-step prediction'
			return record
		if P.integrator == 'implicit':
			substeps = int(P.implicit_substeps)
			h = dt/substeps
			self.retries = 0
			for s in range(substeps):
				V_a = V_start+s/substeps*(V_end-V_start)
				V_b = V_start+(s+1)/substeps*(V_end-V_start)
				d_in, d_out, top = self._implicit_advance(V_a, V_b, A, inertance, tube, loss, h, outlet_areas)
				peak = max(peak, top)
				mass_in += d_in
				mass_out += d_out
			self.mass_in_total += mass_in
			self.mass_out_total += mass_out
			p = self.gauge(self.m, V)
			return self._record(geometry, p, substeps, peak, mass_in, mass_out)
		if not self.is_chain:
			raise ValueError('The explicit air integrator supports a single tube only; use "integrator": "implicit"')
		for s in range(substeps):
			V = V_start+(s+1)/substeps*(V_end-V_start)
			rho = self.m/V
			p = self.gauge(self.m, V)
			if len(self.Q):
				upstream = np.where(self.Q >= 0, rho[:-1], rho[1:])
				k_loss = loss/(2*upstream)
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
			'volume_fallbacks': int(geometry.get('volume_fallbacks', 0)),
			'throat_nonplanarity': np.asarray(geometry.get('throat_nonplanarity', [])).tolist(),
			'band_volumes_m3': np.asarray(geometry['volumes']).tolist(),
			'outlet_area_m2': float(geometry['outlet_area']), 'substeps': substeps,
			'outlet_areas_m2': [float(a) for a in geometry.get('outlet_areas', [geometry['outlet_area']])],
			'outlet_flows_kg_s': [float(f) for f in getattr(self, 'outlet_flows', [])],
			'outlet_contraction': [float(c) for c in getattr(self, 'outlet_cc', [])],
			'fan_extra_pa': float(self.fan_extra_pa),
			'bend_turn_deg': np.degrees(self.last_bend[0]).tolist() if self.last_bend is not None else [],
			'bend_loss_k': self.last_bend[1].tolist() if self.last_bend is not None else [],
			'peak_abs_gauge_pa': peak, 'low_mach_valid': peak < 0.1*P.p_atm,
			'air_retries': int(getattr(self, 'retries', 0)),
			'wall_leak_kg_s': float(getattr(self, 'wall_leak_flow', 0.0)),
			'mass_in_kg': mass_in, 'mass_out_kg': mass_out,
			'air_mass_kg': float(self.m.sum()), 'mass_balance_error_kg': self.mass_balance_error(),
			'clamped_volumes': int((np.asarray(geometry['volumes']) < P.min_volume_fraction*self.rest_volumes).sum()),
			'collapsed_bands': [int(k) for k in np.flatnonzero(np.asarray(geometry['volumes']) < P.collapse_volume_fraction*self.rest_volumes)] if self.collapse_active() else [],
			'clamped_throats': int((np.asarray(geometry['throat_areas']) < P.min_area_fraction*self.rest_throats).sum())}
