"""Air dancer with arms: mesh generator and the branching band layout for the air model.

Mesh. The torso is geometry.generate's tube (row-major rings, base ring first,
optional flat-cap head vent), so the base ring, DBC selection and cap handling
are unchanged. Each arm leaves the torso side through a one-row slot of k quads
(k chosen so the slot perimeter is close to the arm circumference), follows a
quadratic Bezier centreline that starts along the outward normal and turns to
the arm direction (angle from vertical), blends from the slot shape to a circle
over about two arm diameters, and ends in an outlet. The outlet may carry a flat
annular lip (the rounded ring sewn into commercial dancers' arm ends) that
narrows it to outlet_radius_fraction of the arm radius; the lip rings are
listed separately (arm['lip']) so the tube rings and band cuts are unchanged.
Arm vertices are appended after the torso vertices.

Default proportions follow the user's visual samples of armed commercial
dancers: arm diameter 0.45 of the torso diameter (samples: 0.40-0.50), arm root
centred at 0.75 of the height (samples: 0.70-0.80), so the arm tops end just
below the torso top (0.98 H with these settings). Arm length 0.31 of the height
and 35 degrees from vertical were measured from the reference product photo
(an earlier photo-based default had 0.33 D at 0.58 H). The Gazit/Dranger patent
(US 6,186,857) reports good performance for arm angles of about 5 to 30 degrees
from vertical, combined outlet area close to the torso cross-section, and
slower motion with longer arms; these are all options.

Layout. Bands are torso bands (as TubeLayout) plus bands along each arm. The
shoulder band (the torso band holding the slots) connects to the first band of
each arm; the torso's top band and each arm's last band discharge to air.
measure() returns the same keys as TubeLayout.measure plus the topology
('edges', 'outlet_bands', 'outlet_areas') and per-face flow directions, which
AirChain and momentum_band_forces use.
"""
import math
import numpy as np
from air_chain import ring_vector_area

DEFAULT_ARMS = {
	'height_fraction': 0.75,    # arm root (slot) height / torso height
	'length_fraction': 0.31,    # arm centreline length / torso height
	'diameter_fraction': 0.45,  # arm diameter / torso diameter
	'angle_deg': 35.0,          # arm direction from vertical
	# Arm-end opening radius / arm radius. The user's visual samples of the 10 ft product
	# (2026-11-30): a small rounded ring narrows both the arm and head openings by about
	# 20-25 % in radius at most -> 0.775 (opening area ~0.60 of the arm section). 1.0 = open.
	'outlet_radius_fraction': 0.775,
}


def _bezier(b0, b1, b2, t):
	t = np.asarray(t, dtype=float)[:, None]
	return (1-t)**2*b0+2*(1-t)*t*b1+t**2*b2


def add_arms(vertices, faces, report, columns, rows, settings=None):
	"""Cut two side slots into the torso mesh and attach arms.

	Returns (vertices, faces, arms_report). arms_report holds everything the
	layout needs: the slot row, removed faces, and per-arm ring index lists.
	"""
	arms = dict(DEFAULT_ARMS, **(settings or {}))
	unknown = set(arms)-set(DEFAULT_ARMS)
	if unknown:
		raise ValueError('Unknown arm settings: ' + ', '.join(sorted(unknown)))
	profile = report['profile']
	height, diameter = float(profile['height_m']), float(profile['diameter_m'])
	cap = int(profile.get('cap_radial_segments', 0)) if report.get('outlet_shape') == 'flat_cap' else 0
	torso_segments = rows-1-cap
	if not 0.1 < arms['height_fraction'] < 0.95 or arms['length_fraction'] <= 0 or not 0 < arms['diameter_fraction'] < 0.8:
		raise ValueError('Arm proportions out of range')
	if not 0 <= arms['angle_deg'] < 90:
		raise ValueError('Arm angle must be in [0, 90) degrees from vertical')
	if not 0.2 <= arms['outlet_radius_fraction'] <= 1.0:
		raise ValueError('Arm outlet radius fraction must be in [0.2, 1]')
	x = np.array(vertices, dtype=float)
	col_spacing = math.pi*diameter/columns
	row_spacing = height/torso_segments
	d_arm = arms['diameter_fraction']*diameter
	r_arm = d_arm/2
	# Near-square slot (m rows x k columns) with the arm's cross-section area, so the
	# arm root is not a constriction (side sqrt(pi)/2 d; its perimeter is ~13% longer
	# than the arm circumference and is gathered into the circle over the blend).
	side = math.sqrt(math.pi)/2*d_arm
	m = max(1, int(round(side/row_spacing)))
	k = max(2, int(round(math.pi*d_arm**2/4/(m*row_spacing)/col_spacing)))
	slot_row = int(round(arms['height_fraction']*torso_segments-m/2))
	slot_row = min(max(slot_row, 2), torso_segments-m-2)
	if k+1 > columns//2-1:
		raise ValueError('Arm too wide for the torso mesh resolution')
	face_list = [tuple(f) for f in faces]
	removed_faces, removed_vertices = set(), set()
	slots = []
	for side, centre_col in (('right', 0), ('left', columns//2)):
		c0 = centre_col-k//2
		cols = [(c0+i) % columns for i in range(k+1)]
		for r in range(slot_row, slot_row+m):
			for c in cols[:-1]:
				base = 2*(r*columns+c)
				removed_faces.update((base, base+1))
		for r in range(slot_row+1, slot_row+m):
			for c in cols[1:-1]:
				removed_vertices.add(r*columns+c)
		lower = [slot_row*columns+c for c in cols]
		right = [(slot_row+i)*columns+cols[-1] for i in range(1, m)]
		upper = [(slot_row+m)*columns+c for c in reversed(cols)]
		left = [(slot_row+m-i)*columns+cols[0] for i in range(1, m)]
		slots.append((side, centre_col, cols, lower+right+upper+left))
	# Compact torso indices (slot interiors removed); arm vertices follow.
	keep = [i for i in range(len(x)) if i not in removed_vertices]
	new_index = -np.ones(len(x), dtype=int)
	new_index[keep] = np.arange(len(keep))
	torso_grid = new_index.reshape(rows, columns)
	face_list = [tuple(int(new_index[v]) for v in f) for i, f in enumerate(face_list) if i not in removed_faces]
	x = x[keep]
	out_vertices = [tuple(v) for v in x]
	arms_report = {'slot_row': slot_row, 'slot_rows': m, 'slot_columns': k, 'arm_diameter_m': d_arm,
		'arm_length_m': arms['length_fraction']*height, 'angle_deg': arms['angle_deg'], 'arms': [],
		'settings': arms, 'torso_grid': torso_grid.tolist(), 'torso_vertex_count': len(keep)}
	up = np.array([0.0, 1.0, 0.0])
	for side, centre_col, cols, loop_old in slots:
		loop = [int(new_index[v]) for v in loop_old]
		theta = 2*math.pi*centre_col/columns
		normal = np.array([math.cos(theta), 0.0, math.sin(theta)])
		area, _ = ring_vector_area(x, loop)
		if area@normal > 0:
			loop = loop[::-1]  # vector area must point back into the torso (flow is outward)
		area, b0 = ring_vector_area(x, loop)
		angle = math.radians(arms['angle_deg'])
		direction = math.cos(angle)*up+math.sin(angle)*normal
		length = arms['length_fraction']*height
		root = min(1.0*d_arm, 0.4*length)
		b1 = b0+normal*root
		b2 = b1+direction*(length-root)
		t = np.linspace(0, 1, 2001)
		curve = _bezier(b0, b1, b2, t)
		arc = np.concatenate([[0], np.cumsum(np.linalg.norm(np.diff(curve, axis=0), axis=1))])
		n_loop = len(loop)
		ring_spacing = math.pi*d_arm/n_loop
		n_rings = max(3, int(round(arc[-1]/ring_spacing)))
		s_rings = np.linspace(0, arc[-1], n_rings+1)
		t_rings = np.interp(s_rings, arc, t)
		centres = _bezier(b0, b1, b2, t_rings)
		tangents = np.array([2*(1-tt)*(b1-b0)+2*tt*(b2-b1) for tt in t_rings])
		tangents /= np.linalg.norm(tangents, axis=1)[:, None]
		# Loop coordinates in the starting frame (e1 up, e2 = T x e1).
		e1 = up-(up@tangents[0])*tangents[0]
		e1 /= np.linalg.norm(e1)
		e2 = np.cross(tangents[0], e1)
		offsets = x[loop]-b0
		u, v = offsets@e1, offsets@e2
		# Circle target: same angular order as the loop, equal spacing, phase from loop vertex 0.
		signed = 0.5*np.sum(u*np.roll(v, -1)-np.roll(u, -1)*v)
		phi = math.atan2(v[0], u[0])+math.copysign(1.0, signed)*2*math.pi*np.arange(n_loop)/n_loop
		blend_length = 2.0*d_arm
		rings = [list(loop)]
		frame_e1 = e1
		for j in range(1, n_rings+1):
			T = tangents[j]
			frame_e1 = frame_e1-(frame_e1@T)*T
			frame_e1 /= np.linalg.norm(frame_e1)
			frame_e2 = np.cross(T, frame_e1)
			w = min(1.0, s_rings[j]/blend_length)
			w = w*w*(3-2*w)
			du = (1-w)*u+w*r_arm*np.cos(phi)
			dv = (1-w)*v+w*r_arm*np.sin(phi)
			start = len(out_vertices)
			for a, b in zip(du, dv):
				out_vertices.append(tuple(centres[j]+a*frame_e1+b*frame_e2))
			rings.append(list(range(start, start+n_loop)))
		# Flat annular lip at the outlet, in the plane of the last ring (same frame and angular
		# order, so the strip faces below follow the tube's winding).
		lip = []
		lip_width = (1.0-arms['outlet_radius_fraction'])*r_arm
		if lip_width > 1e-9:
			n_lip = max(1, int(round(lip_width/ring_spacing)))
			for i in range(1, n_lip+1):
				radius_i = r_arm-lip_width*i/n_lip
				start = len(out_vertices)
				for angle in phi:
					out_vertices.append(tuple(centres[-1]+radius_i*(math.cos(angle)*frame_e1+math.sin(angle)*frame_e2)))
				lip.append(list(range(start, start+n_loop)))
		strips = rings+lip
		for j in range(len(strips)-1):
			ra, rb = strips[j], strips[j+1]
			for i in range(n_loop):
				a, b = ra[i], ra[(i+1) % n_loop]
				c, d = rb[i], rb[(i+1) % n_loop]
				face_list.extend(((a, c, b), (b, c, d)))
		arms_report['arms'].append({'side': side, 'rings': rings, 'lip': lip, 'slot_columns': cols,
			'normal': normal.tolist(), 'direction': direction.tolist(),
			'outlet_radius_m': r_arm-lip_width})
	return out_vertices, face_list, arms_report


def check_mesh(vertices, faces, arms_report, columns, rows):
	"""Manifold, outward-wound, and exactly four boundary loops (base, head vent, two arm tips)."""
	x = np.asarray(vertices, dtype=float)
	f = np.asarray(faces, dtype=int)
	edges = {}
	for face in f:
		for i in range(3):
			a, b = int(face[i]), int(face[(i+1) % 3])
			edges.setdefault(tuple(sorted((a, b))), []).append((a, b))
	boundary = []
	for key, uses in edges.items():
		if len(uses) == 1:
			boundary.append(key)
		elif len(uses) != 2 or uses[0] != uses[1][::-1]:
			raise ValueError('Nonmanifold or inconsistently wound edge')
	head = np.asarray(arms_report['torso_grid'][rows-1])
	expected = {tuple(sorted((c, (c+1) % columns))) for c in range(columns)}
	expected |= {tuple(sorted((int(head[c]), int(head[(c+1) % columns])))) for c in range(columns)}
	for arm in arms_report['arms']:
		tip = (arm.get('lip') or arm['rings'])[-1]
		expected |= {tuple(sorted((tip[i], tip[(i+1) % len(tip)]))) for i in range(len(tip))}
	if set(boundary) != expected:
		raise ValueError('Expected exactly the base, head-vent and two arm-tip boundary loops')
	used = np.zeros(len(x), dtype=bool)
	used[f.ravel()] = True
	if not used.all():
		raise ValueError('Mesh has vertices no triangle uses')
	area = 0.5*np.linalg.norm(np.cross(x[f[:, 1]]-x[f[:, 0]], x[f[:, 2]]-x[f[:, 0]]), axis=1)
	if area.min() <= 1e-10:
		raise ValueError('Degenerate triangle')
	# Arm faces point away from their centreline.
	torso_vertices = int(arms_report['torso_vertex_count'])
	for arm in arms_report['arms']:
		for j in range(1, len(arm['rings'])-1):
			ring = arm['rings'][j]
			centre = x[ring].mean(axis=0)
			for i in range(len(ring)):
				a, b, c = ring[i], ring[(i+1) % len(ring)], arm['rings'][j+1][i]
				normal = np.cross(x[c]-x[a], x[b]-x[a])
				if normal@(x[a]-centre) <= 0:
					raise ValueError('Arm triangle is not outward wound')
	return {'surface_area_m2': float(area.sum()), 'vertices': len(x), 'triangles': len(f),
		'boundary_loops': 4, 'arm_vertices': len(x)-torso_vertices}


class ArmedLayout:
	"""Band layout for the armed mesh (same interface as air_chain.TubeLayout)."""

	def __init__(self, columns, rows, faces, arms_report, bands=48, arm_bands=8, cap_rows=0):
		self.columns, self.rows = columns, rows
		self.faces = np.asarray(faces, dtype=int)
		self.vertex_count = int(self.faces.max())+1
		torso_top = rows-1-int(cap_rows)
		self.torso_top = torso_top
		self.grid = np.asarray(arms_report['torso_grid'], dtype=int)
		torso_vertices = int(arms_report['torso_vertex_count'])
		self.torso_vertex_count = torso_vertices
		self.vertex_row = np.empty(torso_vertices, dtype=int)
		for r in range(rows):
			g = self.grid[r]
			self.vertex_row[g[g >= 0]] = r
		slot_row, slot_rows = int(arms_report['slot_row']), int(arms_report.get('slot_rows', 1))
		self.slot_row, self.slot_rows = slot_row, slot_rows
		bands = max(1, min(int(bands), torso_top))
		cuts = sorted(set(int(round(torso_top*k/bands)) for k in range(bands+1)))
		# Cut rings must be whole torso rings: none strictly inside the slots.
		cuts = [c for c in cuts if not slot_row < c < slot_row+slot_rows]
		cuts[-1] = rows-1
		self.cuts = cuts
		n_torso = len(cuts)-1
		self.n_torso = n_torso
		self.mid_rows = [(cuts[k]+min(cuts[k+1], torso_top))//2 for k in range(n_torso)]
		self.arms = arms_report['arms']
		self.shoulder = int(np.searchsorted(np.asarray(cuts[1:-1]), slot_row, side='right'))
		# Global band list: torso bands, then each arm's bands.
		face_band = np.full(len(self.faces), -1, dtype=int)
		is_torso_face = self.faces.max(axis=1) < torso_vertices
		face_row = self.vertex_row[self.faces[is_torso_face].min(axis=1)]
		face_band[is_torso_face] = np.searchsorted(np.asarray(cuts[1:-1]), face_row, side='right')
		vertex_arm_ring = {}
		for a, arm in enumerate(self.arms):
			for j, ring in enumerate(arm['rings']):
				if j == 0:
					continue
				for v in ring:
					vertex_arm_ring[v] = (a, j)
			for ring in arm.get('lip', []):
				for v in ring:
					vertex_arm_ring[v] = (a, len(arm['rings'])-1)  # lip belongs to the last band
		self.arm_cuts, self.arm_offset, self.arm_mids = [], [], []
		count = n_torso
		for a, arm in enumerate(self.arms):
			n_rings = len(arm['rings'])-1
			nb = max(1, min(int(arm_bands), n_rings//2))
			ac = sorted(set(int(round(n_rings*i/nb)) for i in range(nb+1)))
			self.arm_cuts.append(ac)
			self.arm_offset.append(count)
			self.arm_mids.append([max(1, (ac[i]+ac[i+1])//2) for i in range(len(ac)-1)])
			count += len(ac)-1
		self.count = count
		# Arm faces: band from the lower ring index of the face (rings j, j+1).
		for fi in np.flatnonzero(~is_torso_face):
			ring_ids = [vertex_arm_ring.get(int(v), None) for v in self.faces[fi]]
			a = next(r[0] for r in ring_ids if r is not None)
			# A face touching torso vertices sits between the slot loop (ring 0) and ring 1.
			lower = 0 if any(r is None for r in ring_ids) else min(r[1] for r in ring_ids)
			face_band[fi] = self.arm_offset[a]+int(np.searchsorted(np.asarray(self.arm_cuts[a][1:-1]), lower, side='right'))
		if (face_band < 0).any():
			raise ValueError('Unassigned faces in armed layout')
		self.band_of_face = face_band
		self.band_faces = [self.faces[face_band == b] for b in range(count)]
		# Caps per band: (ring, +1 inflow side / -1 outflow side).
		self.caps = [[] for _ in range(count)]
		for k in range(n_torso):
			self.caps[k].append((self.ring(cuts[k]), +1))
			self.caps[k].append((self.ring(cuts[k+1]), -1))
		for a, arm in enumerate(self.arms):
			self.caps[self.shoulder].append((np.asarray(arm['rings'][0]), -1))
			ac = self.arm_cuts[a]
			for i in range(len(ac)-1):
				b = self.arm_offset[a]+i
				self.caps[b].append((np.asarray(arm['rings'][ac[i]]), +1))
				last = i == len(ac)-2
				self.caps[b].append((self.arm_outlet_ring(a) if last else np.asarray(arm['rings'][ac[i+1]]), -1))
		# Throats: (u, v, window rings, centre ring of u, centre ring of v).
		self.throats = []
		for k in range(1, n_torso):
			window = [self.ring(r) for r in range(self.mid_rows[k-1]+1, self.mid_rows[k]+1)]
			self.throats.append((k-1, k, window, self.ring(self.mid_rows[k-1]), self.ring(self.mid_rows[k])))
		for a, arm in enumerate(self.arms):
			rings = [np.asarray(r) for r in arm['rings']]
			mids = self.arm_mids[a]
			off = self.arm_offset[a]
			# Ring 0 is the slot cut in the torso wall; the arm passage starts at ring 1.
			self.throats.append((self.shoulder, off, rings[1:mids[0]+1], self.ring(self.mid_rows[self.shoulder]), rings[mids[0]]))
			for i in range(1, len(mids)):
				self.throats.append((off+i-1, off+i, rings[mids[i-1]+1:mids[i]+1], rings[mids[i-1]], rings[mids[i]]))
		self.edges = [(t[0], t[1]) for t in self.throats]
		self.outlets = [(n_torso-1, self.ring(rows-1))]
		for a, arm in enumerate(self.arms):
			self.outlets.append((self.arm_offset[a]+len(self.arm_cuts[a])-2, self.arm_outlet_ring(a)))
		self.centre_rings = [self.ring(r) for r in self.mid_rows]
		for a, arm in enumerate(self.arms):
			self.centre_rings += [np.asarray(arm['rings'][m]) for m in self.arm_mids[a]]
		self.length_rings = [(self.ring(cuts[k]), self.ring(cuts[k+1])) for k in range(n_torso)]
		for a, arm in enumerate(self.arms):
			ac = self.arm_cuts[a]
			self.length_rings += [(np.asarray(arm['rings'][ac[i]]), np.asarray(arm['rings'][ac[i+1]])) for i in range(len(ac)-1)]
		self.vertex_arm_ring = vertex_arm_ring

	def ring(self, row):
		g = self.grid[row]
		return g[g >= 0]

	def arm_outlet_ring(self, a):
		"""Outlet loop of arm a: the inner lip ring if the arm end has a lip."""
		arm = self.arms[a]
		return np.asarray((arm.get('lip') or arm['rings'])[-1])

	def band_volume(self, x, k):
		"""Closed volume of band k: its fabric triangles plus planar-fan caps."""
		f = self.band_faces[k]
		origin = x[self.caps[k][0][0]].mean(axis=0)
		a, b, c = x[f[:, 0]]-origin, x[f[:, 1]]-origin, x[f[:, 2]]-origin
		volume = np.einsum('ij,ij->i', a, np.cross(b, c)).sum()/6
		for ring, side in self.caps[k]:
			centre = x[ring].mean(axis=0)-origin
			p, q = x[ring]-origin, np.roll(x[ring], -1, axis=0)-origin
			# Inflow caps (c, r_i, r_i+1) face backward; outflow caps are reversed.
			fan = np.einsum('j,ij->i', centre, np.cross(p, q)) if side > 0 else np.einsum('j,ij->i', centre, np.cross(q, p))
			volume += fan.sum()/6
		return float(volume)

	def measure(self, x):
		x = np.asarray(x, dtype=float)[:self.vertex_count]
		volumes = np.array([self.band_volume(x, k) for k in range(self.count)])
		areas, rows_used, nonplanar, perimeters = [], [], [], []
		flow_normal = getattr(self, 'throat_area_mode', 'flow_normal') == 'flow_normal'
		for i, (u, v, window, cu, cv) in enumerate(self.throats):
			t = x[cv].mean(axis=0)-x[cu].mean(axis=0)
			tn = float(np.linalg.norm(t))
			t = t/tn if (flow_normal and tn > 1e-9) else None
			best = None
			for ring in window:
				vector, centre = ring_vector_area(x, ring)
				# Open area seen along the flow (projection on the chord between the
				# pressure nodes); see TubeLayout.measure.
				a = abs(float(vector@t)) if t is not None else float(np.linalg.norm(vector))
				if best is None or a < best[0]:
					best = (a, ring, vector, centre)
			a, ring, vector, centre = best
			areas.append(a)
			rows_used.append(int(ring[0]))
			pts = x[ring]-centre
			size = math.sqrt(max(float((pts**2).sum(axis=1).mean()), 1e-300))
			nonplanar.append(float(np.sqrt(((pts@(vector/a))**2).mean()))/size if a > 0 else 1.0)
			perimeters.append(float(np.linalg.norm(np.roll(x[ring], -1, axis=0)-x[ring], axis=1).sum()))
		fallbacks = 0
		for k in range(self.count):
			if volumes[k] <= 0 and getattr(self, 'volume_fallback', True):
				lo, hi = self.length_rings[k]
				a_lo = float(np.linalg.norm(ring_vector_area(x, lo)[0]))
				a_hi = float(np.linalg.norm(ring_vector_area(x, hi)[0]))
				volumes[k] = 0.5*(a_lo+a_hi)*float(np.linalg.norm(x[hi].mean(axis=0)-x[lo].mean(axis=0)))
				fallbacks += 1
		centres = [x[r].mean(axis=0) for r in self.centre_rings]
		spacing = np.array([np.linalg.norm(x[cv].mean(axis=0)-x[cu].mean(axis=0)) for (_, _, _, cu, cv) in self.throats])
		lengths = np.array([np.linalg.norm(x[hi].mean(axis=0)-x[lo].mean(axis=0)) for lo, hi in self.length_rings])
		def unit(d, fallback=(0.0, 1.0, 0.0)):
			n = float(np.linalg.norm(d))
			return d/n if n > 1e-9 else np.asarray(fallback, dtype=float)
		base_centre = x[self.ring(0)].mean(axis=0)
		inlet_direction = unit(centres[0]-base_centre)
		edge_directions = [unit(centres[v]-centres[u]) for u, v in self.edges]
		outlet_directions = [unit(x[ring].mean(axis=0)-centres[b]) for b, ring in self.outlets]
		if getattr(self, 'throat_area_mode', 'flow_normal') == 'flow_normal':
			outlet_areas = [abs(float(ring_vector_area(x, ring)[0]@d)) for (_, ring), d in zip(self.outlets, outlet_directions)]
		else:
			outlet_areas = [float(np.linalg.norm(ring_vector_area(x, ring)[0])) for _, ring in self.outlets]
		axes = []
		for k in range(self.count):
			dirs = [inlet_direction] if k == 0 else []
			dirs += [edge_directions[i] for i, (u, v) in enumerate(self.edges) if u == k or v == k]
			dirs += [outlet_directions[i] for i, (b, _) in enumerate(self.outlets) if b == k]
			axes.append(unit(np.sum(dirs, axis=0)))
		return {'volumes': volumes, 'throat_areas': np.array(areas), 'throat_spacing': spacing,
			'band_wall_areas': self.band_wall_areas(x),
			'band_lengths': lengths, 'outlet_area': outlet_areas[0], 'outlet_areas': outlet_areas,
			'inlet_area': float(np.linalg.norm(ring_vector_area(x, self.ring(0))[0])),
			'throat_rows': rows_used, 'throat_nonplanarity': np.array(nonplanar),
			'throat_perimeters': np.array(perimeters), 'volume_fallbacks': fallbacks,
			'edges': list(self.edges), 'outlet_bands': [b for b, _ in self.outlets],
			'inlet_direction': inlet_direction, 'edge_directions': edge_directions,
			'outlet_directions': outlet_directions, 'band_axes': np.array(axes)}

	def suction_rings(self):
		"""Rings exposed to wall suction (see TubeLayout.suction_rings). Torso rows
		at the arm slots are skipped (their ring is cut open by the slot)."""
		out = []
		lo, hi = self.slot_row, self.slot_row+self.slot_rows
		cuts = np.asarray(self.cuts[1:-1])
		for j, (u, v, window, cu, cv) in enumerate(self.throats):
			if j < self.n_torso-1:
				for row in range(self.mid_rows[j]+1, self.mid_rows[j+1]+1):
					if row <= 0 or row >= self.torso_top or lo <= row <= hi:
						continue
					band = int(min(np.searchsorted(cuts, row, side='right'), self.n_torso-1))
					out.append({'throat': j, 'band': band, 'ring': self.ring(row),
						'prev': self.ring(row-1), 'next': self.ring(row+1)})
			else:
				a = next(i for i in range(len(self.arms)) if self.arm_offset[i] <= v < self.arm_offset[i]+len(self.arm_cuts[i])-1)
				rings = self.arms[a]['rings']
				ac, mids = self.arm_cuts[a], self.arm_mids[a]
				i = v-self.arm_offset[a]
				indices = range(1, mids[0]+1) if i == 0 else range(mids[i-1]+1, mids[i]+1)
				for idx in indices:
					if idx < 1 or idx >= len(rings)-1:
						continue
					band = self.arm_offset[a]+min(int(np.searchsorted(np.asarray(ac[1:-1]), idx, side='right')), len(ac)-2)
					out.append({'throat': j, 'band': band, 'ring': np.asarray(rings[idx]),
						'prev': np.asarray(rings[idx-1]), 'next': np.asarray(rings[idx+1])})
		return out

	def band_surface(self, k):
		"""Closed surface of band k as band_volume measures it (see TubeLayout.band_surface)."""
		return self.band_faces[k], [(np.asarray(ring), side) for ring, side in self.caps[k]]

	def band_wall_areas(self, x):
		"""Fabric area of each band (m^2), for wall leakage."""
		x = np.asarray(x, dtype=float)[:self.vertex_count]
		out = np.zeros(self.count)
		for k in range(self.count):
			f = self.band_faces[k]
			out[k] = 0.5*np.linalg.norm(np.cross(x[f[:, 1]]-x[f[:, 0]], x[f[:, 2]]-x[f[:, 0]]), axis=1).sum()
		return out

	def band_load_vectors(self, x, k):
		x = np.asarray(x, dtype=float)[:self.vertex_count]
		f = self.band_faces[k]
		share = np.cross(x[f[:, 1]]-x[f[:, 0]], x[f[:, 2]]-x[f[:, 0]])/6
		vectors = np.zeros_like(x)
		for i in range(3):
			np.add.at(vectors, f[:, i], share)
		verts = np.unique(f)
		return verts, vectors[verts]

	def pressure_loads(self, x, pressures):
		x = np.asarray(x, dtype=float)[:self.vertex_count]
		loads = np.zeros_like(x)
		for k in range(self.count):
			verts, vectors = self.band_load_vectors(x, k)
			loads[verts] += pressures[k]*vectors
		return loads

	def vertex_rest_radius(self, rest_x):
		rest_x = np.asarray(rest_x, dtype=float)
		torso = [math.sqrt(float(np.linalg.norm(ring_vector_area(rest_x, self.ring(min(r, self.torso_top)))[0]))/math.pi)
			for r in range(self.rows)]
		radius = np.empty(self.vertex_count)
		radius[:self.torso_vertex_count] = np.array(torso)[self.vertex_row]
		for a, arm in enumerate(self.arms):
			for j, ring in enumerate(arm['rings'][1:], start=1):
				radius[ring] = math.sqrt(float(np.linalg.norm(ring_vector_area(rest_x, ring)[0]))/math.pi)
			for ring in arm.get('lip', []):
				radius[ring] = radius[arm['rings'][-1][0]]  # the air column behind the lip is the arm's
		return radius

	def vertex_bands(self):
		bands = np.empty(self.vertex_count, dtype=int)
		bands[:self.torso_vertex_count] = np.minimum(np.searchsorted(np.asarray(self.cuts[1:-1]), self.vertex_row, side='right'), self.n_torso-1)
		for v, (a, j) in self.vertex_arm_ring.items():
			ac = self.arm_cuts[a]
			bands[v] = self.arm_offset[a]+min(int(np.searchsorted(np.asarray(ac[1:-1]), j, side='right')), len(ac)-2)
		return bands

	def face_bands(self):
		return np.asarray(self.band_of_face, dtype=int)
