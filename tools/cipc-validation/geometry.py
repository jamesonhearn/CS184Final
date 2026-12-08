"""Indexed textile-tube geometry; no pneumatic or material calibration."""
import math
from collections import defaultdict


def generate(profile, columns, rows):
	height = float(profile['height_m'])
	diameter = float(profile['diameter_m'])
	ratio = float(profile['outlet_area_ratio'])
	taper = float(profile['taper_height_m'])
	shape = profile.get('outlet_shape', 'conical' if ratio < 1 else 'open')
	if shape not in ('open', 'conical', 'flat_cap') or (shape == 'open' and ratio < 1):
		raise ValueError('Invalid outlet shape for area ratio')
	if not all(math.isfinite(v) for v in (height, diameter, ratio, taper)):
		raise ValueError('Geometry dimensions must be finite')
	if height <= 0 or diameter <= 0 or not 0 < ratio <= 1 or not 0 <= taper < height:
		raise ValueError('Invalid height, diameter, outlet ratio or taper')
	if ratio < 1 and shape == 'conical' and taper <= 0:
		raise ValueError('Restricted outlet requires a positive taper height')
	if shape == 'flat_cap' and (ratio >= 1 or taper != 0):
		raise ValueError('Flat cap requires a restricted outlet and zero taper height')
	if columns < 4 or rows < 3:
		raise ValueError('At least four circumference and three axial points required')
	# Preserve the taper transition as a distinct ring rather than straddling it.
	cap_segments = int(profile.get('cap_radial_segments', 1))
	if cap_segments < 1 or (shape == 'flat_cap' and cap_segments >= rows-1):
		raise ValueError('Invalid cap radial subdivision count')
	if shape == 'flat_cap':
		torso_segments = rows-1-cap_segments
		levels = [height*i/torso_segments for i in range(torso_segments+1)] + [height]*cap_segments
	elif ratio < 1:
		taper_segments = max(1, min(rows - 2, round((rows - 1) * taper / height)))
		torso_segments = rows - 1 - taper_segments
		levels = [(height-taper)*i/torso_segments for i in range(torso_segments+1)]
		levels += [height-taper+taper*i/taper_segments for i in range(1,taper_segments+1)]
	else:
		levels = [height*i/(rows-1) for i in range(rows)]
	vertices, faces = [], []
	for ring, y in enumerate(levels):
		fraction = max(0.0, (y-(height-taper))/taper) if taper else 0
		radius = diameter/2 * (1-fraction*(1-math.sqrt(ratio)))
		if shape == 'flat_cap' and ring > torso_segments:
			fraction = (ring-torso_segments)/cap_segments
			radius = diameter/2 * (1-fraction*(1-math.sqrt(ratio)))
		for col in range(columns):
			theta = 2*math.pi*col/columns
			vertices.append((radius*math.cos(theta),y,radius*math.sin(theta)))
	for row in range(rows-1):
		for col in range(columns):
			a=row*columns+col; b=row*columns+(col+1)%columns
			c=a+columns; d=b+columns
			faces.extend(((a,c,b),(b,c,d)))
	edges = defaultdict(list)
	area = 0.0
	cap_start = 2*columns*(rows-1-cap_segments)
	for face_index, face in enumerate(faces):
		a,b,c = [vertices[i] for i in face]
		u=[b[i]-a[i] for i in range(3)]; v=[c[i]-a[i] for i in range(3)]
		n=(u[1]*v[2]-u[2]*v[1],u[2]*v[0]-u[0]*v[2],u[0]*v[1]-u[1]*v[0])
		triangle_area=0.5*math.sqrt(sum(x*x for x in n))
		if triangle_area <= 1e-14:
			raise ValueError('Degenerate triangle')
		orientation = n[1] if shape == 'flat_cap' and face_index >= cap_start else n[0]*(a[0]+b[0]+c[0])+n[2]*(a[2]+b[2]+c[2])
		if orientation <= 0:
			raise ValueError('Triangle is not outward wound')
		area += triangle_area
		for i in range(3):
			edge=(face[i],face[(i+1)%3])
			edges[tuple(sorted(edge))].append(edge)
	boundary=[]
	for key,directions in edges.items():
		if len(directions)==1:
			boundary.append(key)
		elif len(directions)!=2 or directions[0]!=directions[1][::-1]:
			raise ValueError('Nonmanifold or inconsistent edge')
	expected = {tuple(sorted((r*columns+c,r*columns+(c+1)%columns)))
				for r in (0,rows-1) for c in range(columns)}
	if set(boundary)!=expected:
		raise ValueError('Expected exactly base and outlet boundary loops')
	polygon_factor=columns*math.sin(2*math.pi/columns)/(2*math.pi)
	report={
		'height_m':height,'diameter_m':diameter,'nominal_circumference_m':math.pi*diameter,
		'polygon_circumference_m':columns*diameter*math.sin(math.pi/columns),
		'nominal_outlet_area_ratio':ratio,
		'outlet_shape':shape,
		'polygon_base_area_m2':math.pi*(diameter/2)**2*polygon_factor,
		'polygon_outlet_area_m2':math.pi*(diameter/2)**2*ratio*polygon_factor,
		'surface_area_m2':area,'boundary_loops':2,'vertices':len(vertices),'triangles':len(faces),
		'columns':columns,'rows':rows,'base_vertex_indices':list(range(columns)),
		'outlet_vertex_indices':list(range((rows-1)*columns,rows*columns)),
		'profile':profile,'geometry_only':True,'uncalibrated':True,'frame_dt_s':1/30
	}
	return vertices,faces,report


def write_obj(path, vertices, faces):
	with path.open('w') as out:
		for x,y,z in vertices:
			out.write(f'v {x:.17g} {y:.17g} {z:.17g}\n')
		for a,b,c in faces:
			out.write(f'f {a+1} {b+1} {c+1}\n')


def read_vertices(path):
	vertices = [tuple(float(value) for value in line.split()[1:4])
				for line in path.read_text().splitlines() if line.startswith('v ')]
	if not vertices or any(len(point) != 3 or not all(math.isfinite(v) for v in point)
						   for point in vertices):
		raise ValueError(f'Invalid or nonfinite OBJ vertices: {path}')
	return vertices


def stretch_range(rest, current, faces):
	if len(rest) != len(current):
		raise ValueError('Reference and current vertex counts differ')
	minimum, maximum = math.inf, 0.0
	for face in faces:
		metrics = []
		for points in (rest, current):
			a, b, c = (points[i] for i in face)
			u = [b[i] - a[i] for i in range(3)]
			v = [c[i] - a[i] for i in range(3)]
			metrics.append((sum(x*x for x in u), sum(x*y for x, y in zip(u, v)), sum(x*x for x in v)))
		a, b, c = metrics[0]
		x, y, z = metrics[1]
		det = a*c - b*b
		current_det = x*z - y*y
		if det <= 0 or current_det <= 0 or not all(math.isfinite(v) for v in (det, current_det)):
			raise ValueError('Degenerate reference or deformed triangle')
		trace = (c*x + a*z - 2*b*y) / det
		product = current_det / det
		discriminant = max(0.0, trace*trace - 4*product)
		largest = (trace + math.sqrt(discriminant)) / 2
		smallest = product / largest
		minimum = min(minimum, math.sqrt(smallest))
		maximum = max(maximum, math.sqrt(largest))
	if not faces:
		raise ValueError('Stretch diagnostics require faces')
	return minimum, maximum
