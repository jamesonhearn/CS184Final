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
  * No wake, vortex shedding, wind, ground effect or tangential (skin) drag.

The C-IPC side (GAS_BANDS.h, Set_Normal_Air) adds 1/2 k (n.x - t)^2 per vertex
with k = m_a + h*b and t = (m_a*n.(x_n + h v_n) + h*b*n.x_n)/k, which is the
backward-Euler form of (m + m_a) a_n = F_n - b v_n.
"""
import math
import numpy as np
from air_chain import ring_vector_area


DEFAULTS = {'internal_added_mass': True, 'external_added_mass': True, 'drag_coefficient': 1.2}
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
		self.count = layout.columns*layout.rows
		rows = np.arange(self.count)//layout.columns
		# Rest radius per row from the ring's own vector area; cap rows (concentric
		# rings of a flat cap, beyond the torso) inherit the top torso ring's radius.
		rest_x = np.asarray(rest_x, dtype=float)
		radius = [math.sqrt(float(np.linalg.norm(ring_vector_area(rest_x, layout.ring(min(row, layout.torso_top)))[0]))/math.pi)
			for row in range(layout.rows)]
		self.rest_radius = np.array(radius)[rows]
		self.vertex_band = np.array([layout.row_band(r) for r in rows])
		self.rest_band_lengths = np.maximum(np.asarray(rest_band_lengths, dtype=float), 1e-9)
		self.c_loc = LOCAL_DRAG_FACTOR*cd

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
		drag = 0.5*self.rho_atm*self.c_loc*area*np.abs(vn)  # f = -drag*v_n along n
		k = added+h*drag
		xn = np.einsum('ij,ij->i', n, x)
		t = np.where(k > 0, (added*(xn+h*vn)+h*drag*xn)/np.where(k > 0, k, 1), xn)
		info = {'added_mass_kg': float(added.sum()), 'drag_power_w': float((drag*vn**2).sum()),
			'max_normal_speed_m_s': float(np.abs(vn).max()) if len(vn) else 0.0}
		return n, k, t, info
