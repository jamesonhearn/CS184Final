"""Air inertia and drag on the tube wall, as per-vertex normal terms for C-IPC.

Physics (state these assumptions in any report):
  * Added mass. A wall moving along its normal must also accelerate air. For a
    circular tube translating sideways, 2D potential flow gives an added mass
    per unit length of rho*pi*r^2 from the outside air, and the air inside
    moves with the tube (another rho_in*pi*r^2). A lumped normal-only added
    mass of mu = rho*r per unit wall area reproduces each exactly, because
    sum over the circumference of mu*(n.e)^2 = mu*pi*r. For ovalling and
    higher circumferential modes (wall motion ~ cos(n*theta)) potential flow
    gives rho*r/n, so this lumping overestimates those modes by a factor n.
    Internal air uses the band's current density and mean section (band
    volume / rest band length), so a collapsed band entrains less air.
    External air uses the rest radius (a flattened tube behaves more like a
    plate; not modelled separately).
  * Drag. Quadratic normal drag f = -1/2 rho C_loc |v_n| v_n A on each vertex,
    still ambient air. C_loc = 0.75*C_d makes a translating circular tube feel
    the textbook cylinder drag 1/2 rho C_d v^2 (2r) per unit length, because
    the integral of |cos|^3 over the circumference is 8/3. Linearized at the
    start of the step (semi-implicit), so it is unconditionally stable.
  * Ambient wind (optional, "ambient_wind"): drag acts on the wall velocity
    relative to a uniform horizontal wind u(t) = mean + gust, with the gust an
    Ornstein-Uhlenbeck process (rms gust_rms_m_s, correlation time
    gust_time_s, fixed seed), so runs are reproducible. Uniform in space: no
    shear layer, no spatial coherence model, no pressure-gradient (Froude-Krylov)
    force on the tube from accelerating air.
  * No wake, vortex shedding, ground effect or tangential (skin) drag.

The C-IPC side (GAS_BANDS.h, Set_Normal_Air) adds 1/2 k (n.x - t)^2 per vertex
with k = m_a + h*b and t = (m_a*n.(x_n + h v_n) + h*b*n.x_n)/k, which is the
backward-Euler form of (m + m_a) a_n = F_n - b v_n.
"""
import math
import numpy as np
from air_chain import ring_vector_area


DEFAULTS = {'internal_added_mass': True, 'external_added_mass': True, 'drag_coefficient': 1.2, 'ambient_wind': None,
	'added_mass_carry': 'momentum'}
WIND_KEYS = {'mean_m_s', 'gust_rms_m_s', 'gust_time_s', 'seed', 'comment'}
LOCAL_DRAG_FACTOR = 0.75  # C_loc / C_d for a circular section (3/4 = 2 / (8/3))


def vertex_normals_areas(x, faces, count):
	"""Unit area-weighted vertex normals and lumped areas (one third of each triangle)."""
	x = np.asarray(x, dtype=float)[:count]
	f = np.asarray(faces, dtype=int)
	cross = np.cross(x[f[:, 1]]-x[f[:, 0]], x[f[:, 2]]-x[f[:, 0]])
	tri_area = 0.5*np.linalg.norm(cross, axis=1)
	normal = np.zeros((count, 3))
	area = np.zeros(count)
	for i in range(3):
		np.add.at(normal, f[:, i], cross)
		np.add.at(area, f[:, i], tri_area/3)
	length = np.linalg.norm(normal, axis=1)
	unit = np.zeros_like(normal)
	ok = length > 0
	unit[ok] = normal[ok]/length[ok, None]
	return unit, area


class NormalAir:
	def __init__(self, settings, layout, rest_x, rest_band_lengths, rho_atm):
		unknown = set(settings or {})-set(DEFAULTS)-{'comment'}
		if unknown:
			raise ValueError('Unknown outside_air settings: ' + ', '.join(sorted(unknown)))
		self.settings = dict(DEFAULTS, **{k: v for k, v in (settings or {}).items() if k != 'comment'})
		cd = float(self.settings['drag_coefficient'])
		if not math.isfinite(cd) or cd < 0:
			raise ValueError('drag_coefficient must be finite and nonnegative')
		self.layout = layout
		self.rho_atm = float(rho_atm)
		self.count = layout.vertex_count
		# Rest radius of each vertex's own cross-section (torso ring, arm ring, or
		# the top torso ring for flat-cap rows) and the band that owns it.
		self.rest_radius = layout.vertex_rest_radius(rest_x)
		self.vertex_band = layout.vertex_bands()
		self.rest_band_lengths = np.maximum(np.asarray(rest_band_lengths, dtype=float), 1e-9)
		self.c_loc = LOCAL_DRAG_FACTOR*cd
		if self.settings['added_mass_carry'] not in ('momentum', 'velocity'):
			raise ValueError("added_mass_carry is 'momentum' or 'velocity'")
		# (normal, added mass) per vertex used in the last step: the air's normal
		# momentum carried into the next step (see entries()).
		self.previous = None
		wind = self.settings.get('ambient_wind')
		self.wind = None
		if wind:
			unknown = set(wind)-WIND_KEYS
			if unknown:
				raise ValueError('Unknown ambient_wind settings: ' + ', '.join(sorted(unknown)))
			mean = np.asarray(wind.get('mean_m_s', [0.0, 0.0]), dtype=float)
			if mean.shape != (2,):
				raise ValueError('ambient_wind mean_m_s is [x, z] (horizontal) in m/s')
			rms, tau = float(wind.get('gust_rms_m_s', 0.0)), float(wind.get('gust_time_s', 1.0))
			if not (rms >= 0 and tau > 0 and np.isfinite(mean).all()):
				raise ValueError('ambient_wind needs gust_rms_m_s >= 0 and gust_time_s > 0')
			self.wind = {'mean': mean, 'rms': rms, 'tau': tau, 'rng': np.random.default_rng(int(wind.get('seed', 0))),
				'gust': np.zeros(2)}

	def wind_velocity(self, h):
		"""Current ambient wind (3D, horizontal) and advance the gust by h."""
		if self.wind is None:
			return np.zeros(3)
		w = self.wind
		u = w['mean']+w['gust']
		a = math.exp(-h/w['tau'])
		w['gust'] = a*w['gust']+w['rms']*math.sqrt(max(0.0, 1-a*a))*w['rng'].standard_normal(2)
		return np.array([u[0], 0.0, u[1]])

	def entries(self, x, v, h, band_mass, band_volume):
		"""Per-vertex (n, k, t) for the coming step, plus diagnostics."""
		x = np.asarray(x, dtype=float)[:self.count]
		v = np.zeros_like(x) if v is None else np.asarray(v, dtype=float)[:self.count]
		n, area = vertex_normals_areas(x, self.layout.faces, self.count)
		mu = np.zeros(self.count)
		if self.settings['internal_added_mass']:
			rho = np.asarray(band_mass)/np.asarray(band_volume)
			section = np.asarray(band_volume)/self.rest_band_lengths
			mu += (rho*np.sqrt(section/math.pi))[self.vertex_band]
		if self.settings['external_added_mass']:
			mu += self.rho_atm*self.rest_radius
		added = mu*area
		vn = np.einsum('ij,ij->i', n, v)
		# Air carried into this step. At the end of the last step the air moved with
		# the wall along the old normal: momentum P = m_old (n_old.v) n_old, kinetic
		# energy 1/2 m_old (n_old.v)^2.
		#  'velocity' (original): the air starts the step at the wall's velocity along
		#    the new normal, n.v. When normals turn (creases, whips) this hands the air
		#    the fabric's tangential velocity, and when a band refills (m grows) the
		#    new air starts at the wall speed: both create kinetic energy from nothing.
		#  'momentum': the air keeps its own momentum, P.n along the new normal, shared
		#    over max(m_old, m): air entering a refilling band (axially, no normal
		#    momentum) must be accelerated by the wall; air leaving a collapsing band
		#    takes its momentum with it (the rest keeps its speed). Never creates
		#    energy; for a smooth motion it differs from the exact added-mass
		#    Lagrangian by O(dt).
		carried = vn
		previous_ke = None
		if self.previous is not None and self.previous[0].shape == n.shape:
			n_old, m_old = self.previous
			vn_old = np.einsum('ij,ij->i', n_old, v)
			previous_ke = float(0.5*(m_old*vn_old**2).sum())
			if self.settings['added_mass_carry'] == 'momentum':
				turn = np.einsum('ij,ij->i', n_old, n)
				carried = np.where(added > 0, m_old*vn_old*turn/np.maximum(np.maximum(added, m_old), 1e-300), 0.0)
		self.previous = (n, added)
		wind = self.wind_velocity(h)
		un = n@wind
		rel = vn-un
		drag = 0.5*self.rho_atm*self.c_loc*area*np.abs(rel)  # f = -drag*(v_n - u_n) along n
		k = added+h*drag
		xn = np.einsum('ij,ij->i', n, x)
		t = np.where(k > 0, (added*(xn+h*carried)+h*drag*(xn+h*un))/np.where(k > 0, k, 1), xn)
		info = {'added_mass_kg': float(added.sum()), 'drag_power_w': float((drag*rel**2).sum()),
			'added_kinetic_j': float(0.5*(added*carried**2).sum()),
			'added_mass_injection_j': float(0.5*(added*carried**2).sum()-previous_ke) if previous_ke is not None else 0.0,
			'max_normal_speed_m_s': float(np.abs(vn).max()) if len(vn) else 0.0}
		if self.wind is not None:
			info['wind_m_s'] = [float(wind[0]), float(wind[2])]
		return n, k, t, info
