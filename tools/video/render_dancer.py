"""Render air-dancer runs in Blender, with the fabric colored by air-slice (band) pressure.

Input: one or more .npz caches from bake_run.py (one per run). Each run becomes one dancer; several runs stand
side by side (e.g. full network vs sealed bands). Mesh positions are interpolated between saved frames, so slow
motion (--speed 0.33) and motion blur stay smooth.

Run with Blender 4.2 or newer (tested with the bpy 5.3 module). Arguments go after "--":

  # Test still at simulated t = 4.4 s (a fold), pressure colors
  blender -b --python tools/video/render_dancer.py -- out/video/full.npz --style pressure --still 4.4 --out out/video/test.png

  # Side by side, 3x slow motion from 4.0 to 6.5 s, PNG frames for the editor
  blender -b --python tools/video/render_dancer.py -- out/video/full.npz out/video/sealed.npz \
      --style pressure --start 4.0 --end 6.5 --speed 0.33 --out out/video/fold_vs_sealed/frame_

  # Open the scene in the Blender UI to frame the camera by hand (animation plays; the handler is live)
  blender --python tools/video/render_dancer.py -- out/video/full.npz --style studio

  # Real-vs-sim split screen: flat blue fabric on yellow, square, front view
  blender -b --python tools/video/render_dancer.py -- out/video/full.npz --style match --out out/video/match/frame_

Then assemble frames, for example: ffmpeg -framerate 30 -i out/video/match/frame_%04d.png -pix_fmt yuv420p match.mp4

Styles:
  pressure  fabric colored by slice gauge pressure (inferno-like ramp), dark stage   -- the "how it works" shots
  studio    solid fabric color on a light backdrop                                    -- clean beauty shots
  match     flat background color, square frame, front view (to sit next to demo.mp4; set --fabric-color/--bg-color
            to colors picked from the clip)

Coordinates: the solver's OBJ files are y-up; Blender is z-up, so (x, y, z) -> (x, -z, y). The floor is z = 0.
"""
import argparse
import math
import os
import sys
from pathlib import Path

import numpy as np

try:
	import bpy
	from mathutils import Vector
except ImportError:  # allows `python render_dancer.py --help` outside Blender
	bpy = None


# ----------------------------------------------------------------------------- arguments

def parse_args(argv):
	p = argparse.ArgumentParser(prog='render_dancer.py', description=__doc__,
		formatter_class=argparse.RawDescriptionHelpFormatter)
	p.add_argument('caches', nargs='+', type=Path, help='.npz files from bake_run.py, left to right')
	p.add_argument('--style', choices=['pressure', 'studio', 'match', 'carlot', 'gallery'], default='pressure')
	p.add_argument('--clip-start', type=float, action='append', default=None,
		help='track camera: simulated time each run starts playing from (repeat per run, in order)')
	p.add_argument('--label', type=str, action='append', default=None,
		help='gallery: placard text in front of each dancer (repeat per run, in order)')
	p.add_argument('--track-dt', type=float, default=1.6, help='track camera: seconds between dancers')
	p.add_argument('--track-lead', type=float, default=1.2,
		help='track camera: a dancer starts playing this many seconds before the camera is centred on it')
	p.add_argument('--track-pad', type=float, default=1.2, help='track camera: seconds before the first / after the last dancer')
	p.add_argument('--track-hold', type=float, default=0.0,
		help='track camera: extra seconds at the end, camera stopped on the last dancer and slowly moving in on it')
	p.add_argument('--track-step', type=float, default=0.0,
		help='track camera: fraction of --track-dt the camera stands still on each dancer (e.g. 0.6), easing between '
		'dancers, so labels are read while the image is still; 0 = glide at constant speed')
	p.add_argument('--note', type=str, default=None,
		help='fixed text in the top left of the frame for the whole shot (\\n for a new line)')
	p.add_argument('--exaggerate', type=float, default=1.0,
		help='multiply sideways motion (from the first frame) by this factor, for runs whose motion is millimetres; '
		'label the shot (e.g. "sideways motion x5")')
	p.add_argument('--front-height', type=float, default=None,
		help='front camera: lens height as a fraction of the dancer height (default: level with the target, 0.55)')
	p.add_argument('--placard-gap', type=float, default=None,
		help='gallery placards: distance in front of each dancer (m); default 1.3 (x sqrt of --placard-scale above 1)')
	p.add_argument('--placard-scale', type=float, default=1.0,
		help='gallery placards: size factor (e.g. 2.5 for a static wide shot of 10 ft dancers)')
	p.add_argument('--caption-fade', type=float, default=0.35,
		help='gallery --labels screen: seconds each caption takes to fade in / out')
	p.add_argument('--labels', choices=['placard', 'screen', 'both'], default='placard',
		help='gallery: placard = signs in front of the dancers; screen = fixed caption in the lower left of the frame '
		'that fades from one dancer to the next as the camera passes; both = both')
	p.add_argument('--layout', choices=['row', 'lot'], default=None,
		help='row: evenly spaced in a line; lot: spaced along a car-lot frontage, alternate dancers set back '
		'(default: lot for --style carlot, else row). Use the same layout for the carlot and pressure renders of a '
		'peel-back so the dancers and camera line up.')
	p.add_argument('--colors', type=str, default=None,
		help='comma-separated hex fabric colors, one per dancer (studio/carlot); cycles if shorter')
	p.add_argument('--focus', type=int, default=0, help='dancer index the push-in / pull-out camera moves to or from')
	p.add_argument('--solo', type=int, default=None,
		help='show only this dancer (and its blower); the others keep their places so the camera matches a full '
		'render. Used for the lot-to-stage crossfade: render the push-in as --style carlot and as --style pressure '
		'--layout lot --solo k, then crossfade.')
	p.add_argument('--transition', type=str, default=None,
		help='car lot only: "A,B" fractions of the shot over which everything but the --focus dancer fades away, the sky '
		'turns into the light stage and the focus dancer\'s fabric turns into the pressure colors (e.g. 0.45,0.85)')
	p.add_argument('--move', type=float, default=None,
		help='fraction of the shot the camera move takes (pandown default 0.45, pushin 0.7, pullout 1.0)')
	p.add_argument('--start', type=float, default=0.0, help='simulated start time (s)')
	p.add_argument('--end', type=float, default=None, help='simulated end time (s); default: end of the longest run')
	p.add_argument('--speed', type=float, default=1.0, help='playback speed; 0.33 = 3x slow motion')
	p.add_argument('--fps', type=int, default=30)
	p.add_argument('--offset', type=float, action='append', default=None,
		help='time shift (s) per run, in cache order, to line up folds between runs (repeat the flag)')
	p.add_argument('--spacing', type=float, default=None, help='distance between dancers (m); default 0.8 x height')
	p.add_argument('--still', type=float, default=None, help='render one still at this simulated time and exit')
	p.add_argument('--frame', type=int, default=None, help='render one still of this frame of the shot (camera moves included)')
	p.add_argument('--out', type=str, default=None, help='output: file for --still, else frame prefix (e.g. dir/frame_)')
	p.add_argument('--save', type=str, default=None, help='also save the scene as a .blend')
	p.add_argument('--res', type=str, default=None, help='WxH; default 1920x1080 (1080x1080 for match)')
	p.add_argument('--engine', choices=['eevee', 'cycles', 'workbench'], default='eevee')
	p.add_argument('--samples', type=int, default=64)
	p.add_argument('--camera', choices=['front', 'low', 'orbit', 'pandown', 'pushin', 'pullout', 'reveal', 'track'], default=None,
		help='default: low (front for match, pandown for carlot). reveal: start close on --focus, pull back to show '
		'the whole row (e.g. the sealed twin beside it). pandown: tilt from the sky down to the dancers; '
		'pushin: wide to a close-up of --focus; pullout: close-up of --focus out to a high wide view')
	p.add_argument('--orbit-deg', type=float, default=60.0, help='camera sweep over the shot for --camera orbit')
	p.add_argument('--zoom', type=float, default=1.0, help='>1 moves the camera closer')
	p.add_argument('--cam-height', type=float, default=0.22, help='low/orbit camera height as a fraction of the dancer height')
	p.add_argument('--motion-blur', action='store_true')
	p.add_argument('--transparent', action='store_true', help='transparent background (PNG with alpha) for compositing')
	p.add_argument('--pmin', type=float, default=None, help='pressure (Pa) at the bottom of the color ramp; default p1')
	p.add_argument('--pmax', type=float, default=None, help='pressure (Pa) at the top of the color ramp; default p99')
	p.add_argument('--fabric-color', type=str, default=None, help='hex, for studio/match (default #e8432e / #1d4fd6)')
	p.add_argument('--bg-color', type=str, default=None, help='hex background for match/studio (default #f3c81b / #d9dde3)')
	p.add_argument('--no-blower', action='store_true', help='hide the stand-in blower box')
	p.add_argument('--no-ground', action='store_true', help='no floor (e.g. Cros tubes that hang below their base)')
	# air overlays (need a cache baked with the air extras: newer air-chain runs)
	p.add_argument('--color-by', choices=['pressure', 'speed'], default='pressure',
		help='pressure style: color each slice by gauge pressure or by air speed (from the dynamic pressure)')
	p.add_argument('--rings', type=int, default=0, help='draw every Nth torso throat as a ring colored by its open area')
	p.add_argument('--jets', action='store_true', help='exhaust cones at the head and arm outlets, length from exit speed')
	p.add_argument('--forces', action='store_true', help='arrows: turning force of the flow (orange) and Coriolis (cyan)')
	p.add_argument('--force-every', type=int, default=2, help='draw force arrows on every Nth slice')
	p.add_argument('--cutaway', action='store_true', help='clip the camera-facing half of the fabric')
	p.add_argument('--discs', action='store_true', help='cross-section disc of torso slices, pressure colored')
	p.add_argument('--disc-every', type=int, default=2, help='draw a disc for every Nth torso slice')
	p.add_argument('--no-orient', action='store_true',
		help='keep the solver orientation (default: turn each dancer so its main sway in the shot is across the screen)')
	p.add_argument('--azimuth', type=float, default=0.0, help='extra turn of each dancer about its axis (deg)')
	p.add_argument('--mirror', action='store_true', help='mirror the dancers left-right (e.g. to match demo.mp4)')
	p.add_argument('--subdiv', type=int, default=1, help='render subdivision level for smoother fabric (0 = off)')
	return p.parse_intermixed_args(argv)  # caches may be interleaved with per-run --clip-start/--label


def hex_rgb(h):
	h = h.lstrip('#')
	srgb = [int(h[i:i+2], 16)/255 for i in (0, 2, 4)]
	# Blender colors are linear; convert from sRGB so the hex looks right on screen.
	return tuple(c/12.92 if c <= 0.04045 else ((c + 0.055)/1.055)**2.4 for c in srgb)


# ----------------------------------------------------------------------------- data

class Run:
	def __init__(self, path, x_offset, t_offset, window=None, orient=True, azimuth_deg=0.0, mirror=False, y_offset=0.0,
			exaggerate=1.0):
		d = np.load(path, allow_pickle=False)
		pos = d['positions']  # (F, V, 3), y up
		p = np.stack([pos[..., 0], -pos[..., 2], pos[..., 1]], axis=-1).astype(np.float64)  # z up, base at x = y = 0
		if exaggerate != 1.0:
			# visual aid for tiny motions (--exaggerate): scale every vertex's sideways (x, y) displacement from the
			# first frame; heights are left alone. Label the shot when this is used.
			p[..., :2] = p[0, :, :2] + exaggerate*(p[..., :2] - p[0, :, :2])
		times = d['times']
		# Turn the dancer about its vertical axis so its main sway plane faces the camera (x-z plane). The setup is
		# axisymmetric, so this changes only the viewpoint, not the physics.
		ang = math.radians(azimuth_deg)
		if orient:
			t0, t1 = window if window else (times[0], times[-1])
			sel = np.nonzero((times + t_offset >= t0) & (times + t_offset <= t1))[0]
			if len(sel) < 2:
				sel = np.arange(len(times))
			top = p[sel, np.argmax(p[sel, :, 2], axis=1), :2]  # highest vertex per frame (head region)
			top = top - top.mean(axis=0)
			w, v = np.linalg.eigh(top.T @ top)
			major = v[:, np.argmax(w)]
			ang -= math.atan2(major[1], major[0])
		self._ang, self._mirror = ang, mirror
		c, s_ = math.cos(ang), math.sin(ang)
		x, y = p[..., 0].copy(), p[..., 1].copy()
		p[..., 0], p[..., 1] = c*x - s_*y, s_*x + c*y
		faces = d['faces']
		if mirror:
			p[..., 0] *= -1
			faces = faces[:, [0, 2, 1]]  # keep outward winding after the reflection
		p[..., 0] += x_offset
		p[..., 1] += y_offset
		self.positions = p.astype(np.float32)
		self.y = y_offset
		self.faces = faces
		self.face_band = d['face_band'].astype(np.int64)
		air_keys = ('flows', 'throat_area', 'outlet_flow', 'force_turn', 'force_coriolis', 'dyn_pressure', 'band_volume',
			'throat_rings', 'outlet_rings', 'torso_grid', 'band_rows')
		self.air = {k: d[k] for k in air_keys if k in d.files}
		self.color_field = d['pressure']
		self.pressure = d['pressure']  # (F, B)
		self.times = d['times']
		self.frame_dt = float(d['frame_dt'])
		self.inlet = float(d['inlet_elevation'])
		self.height = float(d['height'])
		self.name = str(d['run'])
		self.x = x_offset
		self.t_offset = t_offset
		first = self.positions[0]
		near_base = first[first[:, 2] < self.inlet + 0.01]
		self.base_radius = float(np.max(np.hypot(near_base[:, 0] - x_offset, near_base[:, 1] - y_offset))) if len(near_base) else 0.1
		self.duration = float(self.times[-1])
		self.t_min = 0.0  # never show earlier than this run time (track camera holds the clip-start pose)

	def _fw(self, t):
		f = max(t + self.t_offset, self.t_min)/self.frame_dt
		f = min(max(f, 0.0), len(self.times) - 1.0)
		i0 = int(math.floor(f)); i1 = min(i0 + 1, len(self.times) - 1)
		return i0, i1, f - i0

	def sample(self, t):
		"""Vertex positions and per-face color value (pressure, or speed) at simulated time t (linear between frames)."""
		i0, i1, w = self._fw(t)
		x = (1 - w)*self.positions[i0] + w*self.positions[i1]
		p = (1 - w)*self.color_field[i0] + w*self.color_field[i1]
		return x, p[self.face_band]

	def vec(self, v):
		"""Solver-frame (y-up) vectors to this dancer's scene frame (same turn/mirror as the positions)."""
		v = np.asarray(v, dtype=np.float64)
		x, y, z = v[..., 0], -v[..., 2], v[..., 1]
		c, s_ = math.cos(self._ang), math.sin(self._ang)
		x, y = c*x - s_*y, s_*x + c*y
		if self._mirror:
			x = -x
		return np.stack([x, y, z], axis=-1)

	def sample_air(self, t, key):
		i0, i1, w = self._fw(t)
		a = self.air[key]
		return (1 - w)*a[i0] + w*a[i1]


# ----------------------------------------------------------------------------- scene helpers

def clear_scene():
	bpy.ops.wm.read_factory_settings(use_empty=True)


def make_material(name):
	m = bpy.data.materials.new(name)
	m.use_nodes = True
	return m, m.node_tree.nodes, m.node_tree.links


def principled(nodes):
	b = nodes.get('Principled BSDF')
	if b is None:
		b = nodes.new('ShaderNodeBsdfPrincipled')
		nodes.get('Material Output') or nodes.new('ShaderNodeOutputMaterial')
	return b


def set_input(node, names, value):
	for n in names if isinstance(names, (list, tuple)) else [names]:
		if n in node.inputs:
			node.inputs[n].default_value = value
			return


# inferno-like ramp, reversed: pale yellow = low pressure, deep purple = high pressure
PRESSURE_STOPS = [(0.0, '#fde68a'), (0.25, '#f6841f'), (0.5, '#c73e4c'), (0.75, '#6a176e'), (1.0, '#24104f')]
STAGE_WORLD, STAGE_FLOOR = '#0b0f1a', '#1a1f2b'  # dark stage


SPEED_STOPS = [(0.0, '#16264f'), (0.35, '#1f6fd1'), (0.7, '#41d3ff'), (1.0, '#f2fdff')]  # slow -> fast


def fabric_material(style, color, pmin, pmax, stops=None):
	if style == 'transition':
		return transition_fabric_material(color, pmin, pmax)
	m, nodes, links = make_material('fabric')
	b = principled(nodes)
	out = nodes.get('Material Output')
	links.new(b.outputs[0], out.inputs['Surface'])
	set_input(b, 'Roughness', 0.42)
	set_input(b, ['Sheen Weight', 'Sheen'], 0.35)
	set_input(b, ['Coat Weight', 'Clearcoat'], 0.25)
	set_input(b, ['Coat Roughness', 'Clearcoat Roughness'], 0.2)
	if style == 'pressure':
		attr = nodes.new('ShaderNodeAttribute'); attr.attribute_type = 'GEOMETRY'; attr.attribute_name = 'pressure'
		rng = nodes.new('ShaderNodeMapRange')
		rng.inputs['From Min'].default_value = pmin; rng.inputs['From Max'].default_value = pmax
		rng.clamp = True
		ramp = nodes.new('ShaderNodeValToRGB')
		el = ramp.color_ramp.elements
		stops = stops or PRESSURE_STOPS  # light = low, dark = high pressure
		el[0].position, el[0].color = stops[0][0], (*hex_rgb(stops[0][1]), 1)
		el[1].position, el[1].color = stops[-1][0], (*hex_rgb(stops[-1][1]), 1)
		for pos, hx in stops[1:-1]:
			e = el.new(pos); e.color = (*hex_rgb(hx), 1)
		links.new(attr.outputs['Fac'], rng.inputs['Value'])
		links.new(rng.outputs['Result'], ramp.inputs['Fac'])
		links.new(ramp.outputs['Color'], b.inputs['Base Color'])
		# a touch of self-glow so the colors stay saturated
		if 'Emission Color' in b.inputs:
			links.new(ramp.outputs['Color'], b.inputs['Emission Color'])
		set_input(b, 'Emission Strength', 0.12)
	else:
		set_input(b, 'Base Color', (*color, 1))
		if style == 'match':  # matte polyester like the real dancer
			set_input(b, 'Roughness', 0.65)
			set_input(b, ['Coat Weight', 'Clearcoat'], 0.0)
			set_input(b, ['Sheen Weight', 'Sheen'], 0.15)
	return m


def plain_material(name, color, roughness=0.5, emission=0.0):
	m, nodes, links = make_material(name)
	b = principled(nodes)
	set_input(b, 'Base Color', (*color, 1))
	set_input(b, 'Roughness', roughness)
	if emission:
		set_input(b, ['Emission Color', 'Emission'], (*color, 1))
		set_input(b, 'Emission Strength', emission)
	return m


def add_area_light(name, loc, target, energy, size, color=(1, 1, 1)):
	data = bpy.data.lights.new(name, 'AREA'); data.energy = energy; data.size = size; data.color = color
	obj = bpy.data.objects.new(name, data); bpy.context.scene.collection.objects.link(obj)
	obj.location = loc
	obj.rotation_euler = (Vector(target) - Vector(loc)).to_track_quat('-Z', 'Y').to_euler()
	return obj


def set_world(color, strength=1.0):
	w = bpy.data.worlds.new('world'); bpy.context.scene.world = w
	w.use_nodes = True
	bg = w.node_tree.nodes.get('Background')
	bg.inputs['Color'].default_value = (*color, 1); bg.inputs['Strength'].default_value = strength


def dancer_object(run, mat, subdiv):
	x, p = run.sample(0.0)
	mesh = bpy.data.meshes.new(run.name)
	mesh.from_pydata(x.tolist(), [], run.faces.tolist())
	mesh.update()
	mesh.attributes.new('pressure', 'FLOAT', 'FACE')
	mesh.attributes['pressure'].data.foreach_set('value', p.astype(np.float32))
	for poly in mesh.polygons:
		poly.use_smooth = True
	obj = bpy.data.objects.new(run.name, mesh)
	bpy.context.scene.collection.objects.link(obj)
	obj.data.materials.append(mat)
	if subdiv > 0:
		m = obj.modifiers.new('subdiv', 'SUBSURF'); m.levels = 0; m.render_levels = subdiv
	return obj


def blower_object(run, mat):
	bpy.ops.mesh.primitive_cylinder_add(vertices=32, radius=1.35*run.base_radius, depth=run.inlet*0.97,
		location=(run.x, run.y, run.inlet*0.97/2))
	obj = bpy.context.active_object; obj.name = f'blower_{run.name}'
	obj.data.materials.append(mat)
	bev = obj.modifiers.new('bevel', 'BEVEL'); bev.width = 0.01; bev.segments = 3
	return obj


# ----------------------------------------------------------------------------- animation

STATE = {'runs': [], 'objects': [], 'start': 0.0, 'speed': 1.0, 'fps': 30}


def sim_time(scene):
	f = scene.frame_current + scene.frame_subframe - scene.frame_start
	return STATE['start'] + f/STATE['fps']*STATE['speed']


def update_meshes(t):
	for run, obj in zip(STATE['runs'], STATE['objects']):
		x, p = run.sample(t)
		mesh = obj.data
		mesh.vertices.foreach_set('co', x.ravel())
		mesh.attributes['pressure'].data.foreach_set('value', p.astype(np.float32))
		mesh.update()
		for ov in STATE.get('overlays', []):
			if ov.run is run:
				ov.update(t, x)


def on_frame_post(scene, depsgraph=None):
	pass  # the cut-away follows the camera through a constraint; nothing to update


def on_frame(scene, depsgraph=None):
	update_meshes(sim_time(scene))


# ----------------------------------------------------------------------------- car lot set and camera moves

CARLOT_FABRICS = ['#e8312a', '#1f5fd8', '#f5c400', '#20a34a', '#ff7a00', '#8b3fd1', '#ff4fa0', '#12b5c9']
CAR_PAINTS = ['#e9ecef', '#9aa1a9', '#1d2025', '#b3261e', '#1c3f8c', '#d8d2c4', '#5f6670']


def _box(name, size, loc, mat, bevel=0.0):
	bpy.ops.mesh.primitive_cube_add(size=1, location=loc)
	o = bpy.context.active_object; o.name = name; o.scale = size
	bpy.ops.object.transform_apply(scale=True)
	o.data.materials.append(mat)
	if bevel:
		b = o.modifiers.new('bevel', 'BEVEL'); b.width = bevel; b.segments = 3
	return o


def _sky_world(sun_elev_deg=32.0, sun_rot_deg=-35.0):
	w = bpy.data.worlds.new('sky'); bpy.context.scene.world = w
	w.use_nodes = True
	nt = w.node_tree; bg = nt.nodes.get('Background')
	sky = nt.nodes.new('ShaderNodeTexSky')
	ok = False
	for t in ('NISHITA', 'MULTIPLE_SCATTERING', 'SINGLE_SCATTERING', 'HOSEK_WILKIE', 'PREETHAM'):
		try:
			sky.sky_type = t; ok = True; break
		except TypeError:
			continue
	for attr, val in (('sun_elevation', math.radians(sun_elev_deg)), ('sun_rotation', math.radians(sun_rot_deg)),
			('altitude', 0.0), ('air_density', 1.0), ('dust_density', 0.6), ('sun_disc', False)):
		if hasattr(sky, attr):
			try:
				setattr(sky, attr, val)
			except (TypeError, AttributeError):
				pass
	nt.links.new(sky.outputs['Color'], bg.inputs['Color'])
	bg.inputs['Strength'].default_value = 0.5 if sky.sky_type in ('NISHITA', 'MULTIPLE_SCATTERING', 'SINGLE_SCATTERING') else 1.0
	sun = bpy.data.lights.new('sun', 'SUN'); sun.energy = 4.5; sun.angle = math.radians(1.5); sun.color = (1.0, 0.95, 0.88)
	so = bpy.data.objects.new('sun', sun); bpy.context.scene.collection.objects.link(so)
	# sun direction from elevation/rotation (light points along -Z of the object)
	el, rot = math.radians(sun_elev_deg), math.radians(sun_rot_deg)
	d = Vector((math.cos(el)*math.sin(rot), -math.cos(el)*math.cos(rot), math.sin(el)))  # toward the sun
	so.rotation_euler = (-d).to_track_quat('-Z', 'Y').to_euler()


def _flags_mesh(name, pts, color, size):
	"""Triangular pennants hanging from a polyline of points."""
	verts, faces = [], []
	for k in range(len(pts) - 1):
		a, b = Vector(pts[k]), Vector(pts[k + 1])
		m = (a + b)/2 + Vector((0, 0, -size*1.25))
		i = len(verts); verts += [tuple(a), tuple(b), tuple(m)]; faces.append((i, i + 1, i + 2))
	mesh = bpy.data.meshes.new(name); mesh.from_pydata(verts, [], faces); mesh.update()
	o = bpy.data.objects.new(name, mesh); bpy.context.scene.collection.objects.link(o)
	o.data.materials.append(plain_material(name + '_m', hex_rgb(color), roughness=0.6))
	return o


def _catenary(p0, p1, sag, n):
	p0, p1 = Vector(p0), Vector(p1)
	return [tuple(p0.lerp(p1, t) + Vector((0, 0, -sag*4*t*(1 - t)))) for t in np.linspace(0, 1, n)]


def _mat(name, hexcol, rough=0.5, metal=0.0, emission=0.0, coat=0.0):
	key = f'{name}'
	if key in bpy.data.materials:
		return bpy.data.materials[key]
	m = plain_material(key, hex_rgb(hexcol), rough, emission)
	b = principled(m.node_tree.nodes)
	set_input(b, 'Metallic', metal)
	if coat:
		set_input(b, ['Coat Weight', 'Clearcoat'], coat)
	return m


def _extrude_profile(name, prof, width, x, y, mat, bevel=0.0, rot_z=0.0):
	"""Mesh from a closed side profile [(along, up)] extruded across `width` (local x), placed at (x, y).
	The profile's 'along' axis maps to -y (front of the car toward the camera)."""
	n = len(prof)
	verts = [(-width/2, -a, z) for a, z in prof] + [(width/2, -a, z) for a, z in prof]
	faces = [tuple(range(n))[::-1], tuple(range(n, 2*n))]
	for i in range(n):
		j = (i + 1) % n
		faces.append((i, j, n + j, n + i))
	mesh = bpy.data.meshes.new(name); mesh.from_pydata(verts, [], faces); mesh.update()
	o = bpy.data.objects.new(name, mesh); bpy.context.scene.collection.objects.link(o)
	o.location = (x, y, 0); o.rotation_euler = (0, 0, rot_z)
	o.data.materials.append(mat)
	if bevel:
		b = o.modifiers.new('bevel', 'BEVEL'); b.width = bevel; b.segments = 3; b.limit_method = 'ANGLE'
	for p in mesh.polygons:
		p.use_smooth = True
	return o


def _parent(children, parent):
	for c in children:
		c.parent = parent


def _car(name, x, y, paint_hex, kind='sedan', rot_z=0.0, sticker=True):
	"""Low-poly car facing -y: shaped body, glass cabin, roof, wheels with hubs, lights, grille, plate, price sticker."""
	root = bpy.data.objects.new(name, None); bpy.context.scene.collection.objects.link(root)
	paint = _mat(f'paint_{paint_hex}', paint_hex, 0.22, 0.4, coat=0.8)
	glass = _mat('car_glass', '#18202a', 0.05, 0.0)
	trim = _mat('car_trim', '#1a1a1a', 0.5)
	chrome = _mat('chrome', '#c9ccd1', 0.15, 1.0)
	tire = _mat('tire', '#121212', 0.85)
	head = _mat('headlight', '#f3f1e8', 0.1, emission=0.4)
	tail = _mat('taillight', '#b0141b', 0.2, emission=0.3)
	plate = _mat('plate', '#f2f2ee', 0.6)
	if kind == 'suv':
		L, W, belt = 4.7, 1.9, 1.05
		body = [(-2.35, 0.32), (-2.40, 0.62), (-2.25, 0.95), (-1.35, 1.08), (2.30, 1.08), (2.38, 0.95), (2.40, 0.40), (2.30, 0.32)]
		cabin = [(-1.35, 1.06), (-0.75, 1.72), (2.05, 1.76), (2.28, 1.06)]
		wheel_r, wb = 0.38, 1.45
	else:
		L, W, belt = 4.6, 1.8, 0.92
		body = [(-2.30, 0.26), (-2.36, 0.55), (-2.20, 0.78), (-1.05, 0.92), (1.55, 0.95), (2.25, 0.92), (2.33, 0.58), (2.25, 0.26)]
		cabin = [(-1.05, 0.90), (-0.30, 1.38), (0.85, 1.40), (1.60, 0.93)]
		wheel_r, wb = 0.33, 1.38
	objs = [_extrude_profile(name + '_body', body, W, 0, 0, paint, bevel=0.07)]
	g = _extrude_profile(name + '_glass', cabin, W*0.86, 0, 0, glass, bevel=0.04)
	objs.append(g)
	# painted roof skin and pillars over the glass
	roof = [(cabin[1][0] + 0.05, cabin[1][1] - 0.04), (cabin[1][0] + 0.08, cabin[1][1] + 0.02),
		(cabin[2][0] - 0.08, cabin[2][1] + 0.02), (cabin[2][0] - 0.05, cabin[2][1] - 0.04)]
	objs.append(_extrude_profile(name + '_roof', roof, W*0.88, 0, 0, paint, bevel=0.02))
	for ax in (-1, 1):  # B-pillar
		bpy.ops.mesh.primitive_cube_add(size=1, location=(ax*W*0.43, -(cabin[1][0] + cabin[2][0])/2, (belt + cabin[1][1])/2))
		o = bpy.context.active_object; o.scale = (0.03, 0.12, cabin[1][1] - belt); o.data.materials.append(paint); objs.append(o)
	# wheels
	for wx in (-W/2 + 0.12, W/2 - 0.12):
		for wy in (-wb, wb):
			bpy.ops.mesh.primitive_cylinder_add(vertices=24, radius=wheel_r, depth=0.24, location=(wx, wy, wheel_r),
				rotation=(0, math.pi/2, 0))
			t = bpy.context.active_object; t.data.materials.append(tire); objs.append(t)
			bpy.ops.mesh.primitive_cylinder_add(vertices=16, radius=wheel_r*0.58, depth=0.03,
				location=(wx + math.copysign(0.115, wx), wy, wheel_r), rotation=(0, math.pi/2, 0))
			h = bpy.context.active_object; h.data.materials.append(chrome); objs.append(h)
	# front: grille, headlights, plate; rear: tail lights
	fy = body[0][0] - 0.06; fz = (body[1][1] + body[2][1])/2
	for loc, sc, m in [((0, fy - 0.01, fz - 0.02), (W*0.42, 0.04, 0.14), trim),
			((-W*0.36, fy + 0.03, fz + 0.04), (0.30, 0.04, 0.10), head), ((W*0.36, fy + 0.03, fz + 0.04), (0.30, 0.04, 0.10), head),
			((0, fy - 0.02, body[1][1] - 0.16), (0.42, 0.02, 0.12), plate),
			((-W*0.38, body[-2][0] + 0.03, body[-3][1] - 0.12), (0.30, 0.04, 0.12), tail),
			((W*0.38, body[-2][0] + 0.03, body[-3][1] - 0.12), (0.30, 0.04, 0.12), tail)]:
		bpy.ops.mesh.primitive_cube_add(size=1, location=(loc[0], -loc[1], loc[2]))
		o = bpy.context.active_object; o.scale = sc; o.data.materials.append(m); objs.append(o)
	if sticker:  # bright price sticker on the windshield
		a0, z0 = cabin[0]; a1, z1 = cabin[1]
		ang = math.atan2(z1 - z0, a1 - a0)
		bpy.ops.mesh.primitive_plane_add(size=1, location=(W*0.18, -(a0 + 0.55*(a1 - a0)) - 0.015, z0 + 0.55*(z1 - z0) + 0.012),
			rotation=(math.pi/2 - ang, 0, 0))
		o = bpy.context.active_object; o.scale = (0.42, 0.26, 1); o.data.materials.append(_mat('sticker', '#ffd21a', 0.6, emission=0.15))
		objs.append(o)
	_parent(objs, root)
	root.location = (x, y, 0); root.rotation_euler = (0, 0, rot_z)
	return root


def _tree(x, y, h, rng, mat_leaf, mat_trunk):
	bpy.ops.mesh.primitive_cylinder_add(vertices=8, radius=0.09*h/5, depth=0.45*h, location=(x, y, 0.225*h))
	bpy.context.active_object.data.materials.append(mat_trunk)
	for k in range(3):
		r = h*(0.28 - 0.05*k)
		bpy.ops.mesh.primitive_ico_sphere_add(subdivisions=3, radius=r,
			location=(x + rng.uniform(-0.15, 0.15)*h, y + rng.uniform(-0.15, 0.15)*h, h*(0.55 + 0.17*k)))
		o = bpy.context.active_object; o.data.materials.append(mat_leaf)
		o.scale = (1.0, 1.0, 0.85)
		d = o.modifiers.new('displace', 'DISPLACE')
		tex = bpy.data.textures.new(f'leaf{x:.1f}{k}', 'CLOUDS'); tex.noise_scale = 0.35*r
		d.texture = tex; d.strength = 0.35*r
		for p in o.data.polygons:
			p.use_smooth = True


def _shrub(x, y, r, mat):
	bpy.ops.mesh.primitive_ico_sphere_add(subdivisions=2, radius=r, location=(x, y, 0.55*r))
	o = bpy.context.active_object; o.scale = (1.2, 1.0, 0.75); o.data.materials.append(mat)
	d = o.modifiers.new('displace', 'DISPLACE')
	tex = bpy.data.textures.new(f'shrub{x:.2f}', 'CLOUDS'); tex.noise_scale = 0.3*r
	d.texture = tex; d.strength = 0.3*r
	for p in o.data.polygons:
		p.use_smooth = True


def _text(body, size, loc, mat, extrude=0.03, rot=(math.pi/2, 0, 0)):
	curve = bpy.data.curves.new('txt', 'FONT'); curve.body = body; curve.align_x = 'CENTER'; curve.align_y = 'CENTER'
	curve.size = size; curve.extrude = extrude
	t = bpy.data.objects.new('txt_' + body[:8], curve); bpy.context.scene.collection.objects.link(t)
	t.location = loc; t.rotation_euler = rot
	t.data.materials.append(mat)
	return t


def build_carlot(xs, ys, H):
	"""Compact generic dealership: road and curb, sidewalk, planted strip, lot with stripes and detailed cars,
	light poles, pennant strings, showroom with glass front, sign band, entrance and banner, trees behind."""
	rng = np.random.default_rng(3)
	_sky_world(sun_elev_deg=28.0, sun_rot_deg=-40.0)
	sc = bpy.context.scene
	for attr, val in (('use_raytracing', True), ('use_shadows', True)):
		try:
			setattr(sc.eevee, attr, val)
		except AttributeError:
			pass
	x0, x1 = min(xs) - 0.9*H, max(xs) + 0.9*H
	width = x1 - x0; cxl = (x0 + x1)/2
	front = min(ys) - 0.35*H  # lot edge in front of the dancers

	# ground layers (front to back): road, curb + sidewalk, planted strip, lot
	asphalt, nodes, links = make_material('asphalt')
	b = principled(nodes)
	noise = nodes.new('ShaderNodeTexNoise'); noise.inputs['Scale'].default_value = 25.0
	noise.inputs['Detail'].default_value = 8.0
	ramp = nodes.new('ShaderNodeValToRGB')
	ramp.color_ramp.elements[0].color = (*hex_rgb('#2a2d31'), 1); ramp.color_ramp.elements[1].color = (*hex_rgb('#45494f'), 1)
	links.new(noise.outputs['Fac'], ramp.inputs['Fac']); links.new(ramp.outputs['Color'], b.inputs['Base Color'])
	set_input(b, 'Roughness', 0.92)
	bpy.ops.mesh.primitive_plane_add(size=1, location=(cxl, 15, 0))
	g = bpy.context.active_object; g.scale = (width + 80, 120, 1); g.data.materials.append(asphalt)
	concrete = _mat('concrete', '#bdb9b0', 0.85)
	curb = _mat('curb', '#d6d3cc', 0.8)
	grass = _mat('grass', '#4f7a2e', 0.95)
	road_y = front - 6.0
	_box('sidewalk', (width + 80, 2.2, 0.14), (cxl, front - 2.4, 0.07), concrete)
	_box('curb', (width + 80, 0.25, 0.18), (cxl, front - 3.6, 0.09), curb)
	_box('planter', (width + 80, 1.1, 0.12), (cxl, front - 0.75, 0.06), grass)
	yellow = _mat('road_yellow', '#e2b52a', 0.6)
	for dx in np.arange(cxl - width/2 - 40, cxl + width/2 + 40, 6.0):
		_box('dash', (3.0, 0.14, 0.004), (dx, road_y, 0.003), yellow)
	shrub = _mat('shrub', '#2f5a24', 0.9)
	for sx in np.arange(x0 - 6, x1 + 6, 1.15):
		if min(abs(sx - x) for x in xs) > 0.5:  # keep shrubs clear of the blowers
			_shrub(sx + rng.uniform(-0.2, 0.2), front - 0.75, rng.uniform(0.32, 0.45), shrub)

	# parking stalls and cars (two rows, noses out), plus stall stripes
	white = _mat('paint_line', '#e8e8e2', 0.6)
	stall = 2.75
	row1 = max(ys) + 0.55*H + 3.0
	row2 = row1 + 6.8
	paints = ['#e9ecef', '#9aa1a9', '#1d2025', '#b3261e', '#1c3f8c', '#d8d2c4', '#5f6670', '#2e5e3a']
	k = 0
	for sx in np.arange(x0 - 3*stall, x1 + 3*stall, stall):
		for ry, flip in ((row1, 0.0), (row2, math.pi)):
			_box(f'stripe{k}', (0.12, 5.0, 0.004), (sx, ry, 0.003), white)
			if rng.uniform() < 0.82:
				kind = 'suv' if rng.uniform() < 0.4 else 'sedan'
				_car(f'car{k}', sx + stall/2, ry, paints[int(rng.integers(len(paints)))], kind,
					rot_z=flip + rng.uniform(-0.03, 0.03), sticker=(flip == 0.0))
			k += 1

	# showroom: glass front with mullions, sign band, entrance, parapet
	bx0, bx1 = x0 - 4, x1 + 4; bw = bx1 - bx0; bcx = (bx0 + bx1)/2
	by = row2 + 7.5; bd = 14.0; bh = 5.6
	wall = _mat('wall', '#e4e2dd', 0.8)
	band = _mat('signband', '#1f3b73', 0.5)
	frame = _mat('mullion', '#2b2e33', 0.4, 0.6)
	shop_glass = _mat('shop_glass', '#2b3a4a', 0.04, 0.25)
	_box('apron', (bw + 4, 3.0, 0.1), (bcx, by - 1.5, 0.05), concrete)
	_box('showroom', (bw, bd, bh), (bcx, by + bd/2, bh/2), wall)
	_box('parapet', (bw + 0.4, bd + 0.4, 0.35), (bcx, by + bd/2, bh + 0.17), wall)
	gh = 3.9
	_box('glass', (bw - 1.2, 0.06, gh), (bcx, by - 0.02, 0.15 + gh/2), shop_glass)
	for mx in np.arange(bx0 + 0.6, bx1 - 0.5, 2.4):
		_box('mullion', (0.09, 0.12, gh), (mx, by - 0.06, 0.15 + gh/2), frame)
	_box('transom', (bw - 1.2, 0.12, 0.09), (bcx, by - 0.06, 3.0), frame)
	_box('sill', (bw - 1.0, 0.18, 0.15), (bcx, by - 0.08, 0.08), frame)
	_box('signband', (bw, 0.25, 1.15), (bcx, by - 0.12, bh - 0.75), band)
	white_txt = _mat('sign_txt', '#ffffff', 0.4, emission=0.3)
	_text('AUTO SALES', 0.75, (bcx - bw*0.22, by - 0.27, bh - 0.75), white_txt)
	_text('SERVICE  •  PARTS', 0.45, (bcx + bw*0.25, by - 0.27, bh - 0.75), white_txt)
	# entrance tower with canopy
	ex = bcx + 0.5
	_box('tower', (4.4, 1.2, bh + 1.6), (ex, by - 0.4, (bh + 1.6)/2), band)
	_box('tower_glass', (3.2, 0.08, 3.4), (ex, by - 1.03, 1.85), shop_glass)
	_box('door_frame', (0.08, 0.1, 3.4), (ex, by - 1.08, 1.85), frame)
	_box('canopy', (5.4, 2.2, 0.18), (ex, by - 1.9, 3.85), wall)
	_text('OPEN', 0.5, (ex, by - 1.04, bh + 0.6), white_txt)
	# banner on the glass
	_box('banner', (6.0, 0.03, 1.0), (bcx - bw*0.22, by - 0.1, 2.25), _mat('banner', '#d4211c', 0.55))
	_text('BIG SALE', 0.62, (bcx - bw*0.22, by - 0.14, 2.25), white_txt, extrude=0.01)

	# light poles and pennant strings
	pole = _mat('pole', '#8d939a', 0.35, 0.5)
	lamp = _mat('lamp', '#f5f2e6', 0.3, emission=0.5)
	light_xs = (x0 - 1.0, cxl + 0.01*width, x1 + 1.0)
	for lx in light_xs:
		ly = (row1 + row2)/2
		bpy.ops.mesh.primitive_cylinder_add(vertices=12, radius=0.09, depth=8.0, location=(lx, ly, 4.0))
		bpy.context.active_object.data.materials.append(pole)
		_box('lamp_arm', (1.6, 0.12, 0.12), (lx, ly, 7.95), pole)
		for sx in (-0.8, 0.8):
			_box('lamp_head', (0.6, 0.35, 0.18), (lx + sx, ly, 7.85), lamp)
	flag_colors = ['#e8312a', '#f5c400', '#1f5fd8', '#ffffff', '#20a34a']
	fs = 0.22
	def string(p0, p1, sag, tag):
		pts = _catenary(p0, p1, sag, max(6, int(math.dist(p0, p1)/(2.1*fs))))
		for c in range(len(flag_colors)):
			vv, ff = [], []
			for j in range(len(pts) - 1):
				if j % len(flag_colors) != c:
					continue
				a, bb = Vector(pts[j]), Vector(pts[j + 1]); mm = (a + bb)/2 + Vector((0, 0, -fs*1.4))
				q = len(vv); vv += [tuple(a), tuple(bb), tuple(mm)]; ff.append((q, q + 1, q + 2))
			if ff:
				mesh = bpy.data.meshes.new(f'fl{tag}{c}'); mesh.from_pydata(vv, [], ff); mesh.update()
				fo = bpy.data.objects.new(f'fl{tag}{c}', mesh); bpy.context.scene.collection.objects.link(fo)
				fo.data.materials.append(_mat(f'flag_{c}', flag_colors[c], 0.6))
	# pennant strings hang from the light poles (behind the dancers) to each other and up to the roof line
	tops = [(lx, (row1 + row2)/2, 7.4) for lx in light_xs]
	for i in range(len(tops) - 1):
		string(tops[i], tops[i + 1], 1.1, f'a{i}')
	for i, t in enumerate(tops):
		string(t, (t[0] + 0.25*(t[0] - cxl), by - 0.2, bh + 0.25), 0.9, f'b{i}')

	# trees: beside and behind the building, and at the lot ends
	leaf = _mat('leaf', '#3d6b2a', 0.9); trunk = _mat('trunk', '#5a4330', 0.9)
	for tx in np.arange(bx0 - 14, bx1 + 16, 4.5):
		_tree(tx + rng.uniform(-1, 1), by + bd + 2 + rng.uniform(0, 3), rng.uniform(7, 10), rng, leaf, trunk)
	for tx in (x0 - 5.5, x1 + 5.5, bx0 - 4, bx1 + 4):
		_tree(tx, rng.uniform(row1, row2 + 4), rng.uniform(5.5, 7.5), rng, leaf, trunk)


def _ease_keys(obj, data_path, values_by_frame):
	for f, v in values_by_frame:
		setattr(obj, data_path, v)
		obj.keyframe_insert(data_path, frame=f)
	for fc in _fcurves(obj):
		for kp in fc.keyframe_points:
			kp.interpolation = 'BEZIER'
			kp.handle_left_type = kp.handle_right_type = 'AUTO_CLAMPED'


def camera_setup(args, runs, xs, H):
	"""Camera mode, lens, resolution and framing distance (no Blender needed)."""
	style = args.style
	cam_mode = args.camera or {'match': 'front', 'carlot': 'pandown'}.get(style, 'low')
	lens = 35 if cam_mode != 'front' else 50
	res = args.res or ('1080x1080' if style == 'match' else '1920x1080')
	rx, ry = (int(v) for v in res.lower().split('x'))
	span = (max(xs) - min(xs)) if len(xs) > 1 else 0.0
	half_w_tan = 18.0/lens*(1.0 if rx >= ry else rx/ry)
	half_h_tan = 18.0/lens*(ry/rx if rx >= ry else 1.0)
	need_h, need_w = 0.62*H, 0.5*span + 0.5*H  # room for sway and arms
	if cam_mode in ('pandown', 'pushin', 'pullout'):
		need_h, need_w = 0.5*H, 0.5*span + 0.1*H
	if cam_mode == 'track':
		sp = (xs[1] - xs[0]) if len(xs) > 1 else H
		need_h, need_w = 0.72*H, 1.35*sp
	dist = max(need_h/half_h_tan, need_w/half_w_tan)/args.zoom
	return cam_mode, lens, rx, ry, span, half_w_tan, half_h_tan, dist


def camera_path(mode, runs, xs, ys, H, dist, frames, args, half_h_tan):
	"""Keyframes (frame, xyz) for camera and target of the pandown / pushin / pullout moves."""
	v = lambda *a: np.array(a, dtype=float)
	cx = float(np.mean(xs)); eye = 2.0
	wide_cam = v(cx, -dist, eye); wide_tgt = v(cx, 0.1*H, 0.55*H)
	k = max(0, min(args.focus, len(runs) - 1)); r = runs[k]
	hk = r.height + r.inlet
	d_close = 0.75*hk/half_h_tan
	az = math.radians(-18)
	close_tgt = v(r.x, r.y, 0.52*hk)
	close_cam = close_tgt + v(d_close*math.sin(-az), -d_close*math.cos(az), 0.16*hk)
	if mode == 'pandown':
		f1 = max(2, int(frames*(args.move if args.move is not None else 0.45)))
		up_tgt = v(cx, 0.1*H, eye + dist*math.tan(math.radians(24)))
		return ([(1, wide_cam + v(0, 0.06*dist, 0)), (frames, wide_cam - v(0, 0.04*dist, 0))],
			[(1, up_tgt), (f1, wide_tgt)])
	if mode == 'reveal':  # close on the focus dancer, back to the standard low view of the row
		f1 = max(2, int(frames*(args.move if args.move is not None else 0.5)))
		# start from the row-centre side, close and at 40 deg, so the neighbour stands beside/behind the camera
		side = 1.0 if r.x <= cx else -1.0
		d0 = 0.55*hk/half_h_tan; a0 = math.radians(40)
		close_cam = close_tgt + v(side*d0*math.sin(a0), -d0*math.cos(a0), 0.05*hk)
		ang = math.radians(-20)
		low_cam = v(cx + dist*math.sin(-ang), -dist*math.cos(ang), 0.22*H); low_tgt = v(cx, 0.0, 0.55*H)
		return [(1, close_cam), (f1, low_cam)], [(1, close_tgt), (f1, low_tgt)]
	if mode == 'pushin':
		f1 = max(2, int(frames*(args.move if args.move is not None else 0.7)))
		return [(1, wide_cam), (f1, close_cam)], [(1, wide_tgt), (f1, close_tgt)]
	f1 = max(2, int(frames*(args.move if args.move is not None else 1.0)))
	high_cam = v(cx, -1.35*dist, 0.95*H + 2.0); high_tgt = v(cx, 0.4*H, 0.45*H)
	return [(1, close_cam), (f1, high_cam)], [(1, close_tgt), (f1, high_tgt)]


def ease_eval(keys, f):
	"""Value of eased keyframes at frame f (smoothstep between keys; close to Blender's auto-clamped Bezier)."""
	if f <= keys[0][0]:
		return keys[0][1]
	for (f0, a), (f1, b) in zip(keys, keys[1:]):
		if f <= f1:
			u = (f - f0)/max(1e-9, f1 - f0); u = u*u*(3 - 2*u)
			return a + (b - a)*u
	return keys[-1][1]


def animate_camera_move(mode, cam, target, runs, xs, ys, H, dist, frames, args, half_h_tan):
	cam_keys, tgt_keys = camera_path(mode, runs, xs, ys, H, dist, frames, args, half_h_tan)
	_ease_keys(target, 'location', [(f, Vector(p)) for f, p in tgt_keys])
	_ease_keys(cam, 'location', [(f, Vector(p)) for f, p in cam_keys])


# ----------------------------------------------------------------------------- main

def make_runs(args):
	"""Load the runs and place them (no Blender needed; audio_from_runs.py uses this too)."""
	n = len(args.caches)
	offsets = (args.offset or []) + [0.0]*n
	heights = []
	for c in args.caches:
		with np.load(c) as d:
			heights.append(float(d['height']) + float(d['inlet_elevation']))
	H = max(heights)
	layout = args.layout or ('lot' if args.style == 'carlot' else 'row')
	if args.camera == 'track' and args.spacing is None:
		args.spacing = 0.85*H
	if layout == 'lot':
		spacing = args.spacing if args.spacing is not None else 0.7*H
		xs = [(k - (n - 1)/2)*spacing for k in range(n)]
		ys = [0.25*H*(k % 2) for k in range(n)]  # even positions in front (put the focus dancer there)
	else:
		spacing = args.spacing if args.spacing is not None else 1.0*H
		xs = [(k - (n - 1)/2)*spacing for k in range(n)]
		ys = [0.0]*n
	window = (args.start, args.end if args.end is not None else 1e9)
	if args.still is not None and args.end is None:
		window = (args.still - 1.0, args.still + 1.0)
	if args.camera == 'track':
		# each dancer plays from its clip start, beginning track_lead s before the camera is centred on it
		clips = (args.clip_start or []) + [0.0]*n
		for k in range(n):
			arrive = args.track_pad + k*args.track_dt
			offsets[k] = clips[k] - (arrive - args.track_lead)
		window = (0.0, 1e9)
		args.start, args.speed = 0.0, 1.0
		args.end = 2*args.track_pad + (n - 1)*args.track_dt + args.track_hold
	runs = [Run(c, x, offsets[k], window, not args.no_orient, args.azimuth, args.mirror, y, args.exaggerate)
		for k, (c, x, y) in enumerate(zip(args.caches, xs, ys))]
	if args.camera == 'track':
		for k, r in enumerate(runs):
			r.t_min = clips[k]
	if getattr(args, 'color_by', 'pressure') == 'speed':
		for r in runs:
			if 'dyn_pressure' not in r.air:
				raise SystemExit(f'{r.name}: cache has no air extras; re-bake it with the current bake_run.py')
			r.color_field = np.sqrt(2.0*np.clip(r.air['dyn_pressure'], 0, None)/1.2).astype(np.float32)  # m/s
	return runs, xs, ys, H



# ----------------------------------------------------------------------------- lot-to-stage transition

def _fade_attr(nodes):
	a = nodes.new('ShaderNodeAttribute'); a.attribute_type = 'VIEW_LAYER'; a.attribute_name = 'fade'
	return a


def transition_fabric_material(color, pmin, pmax):
	"""Focus dancer: solid lot color at fade 0, pressure colors at fade 1."""
	m = fabric_material('pressure', color, pmin, pmax); m.name = 'fabric_transition'
	nt = m.node_tree; nodes, links = nt.nodes, nt.links
	out = nodes.get('Material Output'); press = out.inputs['Surface'].links[0].from_socket
	solid = nodes.new('ShaderNodeBsdfPrincipled')
	set_input(solid, 'Base Color', (*color, 1)); set_input(solid, 'Roughness', 0.42)
	set_input(solid, ['Sheen Weight', 'Sheen'], 0.35); set_input(solid, ['Coat Weight', 'Clearcoat'], 0.25)
	mix = nodes.new('ShaderNodeMixShader')
	links.new(_fade_attr(nodes).outputs['Fac'], mix.inputs['Fac'])
	links.new(solid.outputs[0], mix.inputs[1]); links.new(press, mix.inputs[2])
	links.new(mix.outputs[0], out.inputs['Surface'])
	return m


def wrap_fade(m, appear=False):
	"""Make a material fade to transparent as the view-layer value 'fade' goes 0 -> 1 (or appear if appear=True)."""
	if not m.use_nodes:
		return
	nt = m.node_tree; nodes, links = nt.nodes, nt.links
	out = next((n for n in nodes if n.type == 'OUTPUT_MATERIAL'), None)
	if out is None or not out.inputs['Surface'].links:
		return
	src = out.inputs['Surface'].links[0].from_socket
	tr = nodes.new('ShaderNodeBsdfTransparent'); mix = nodes.new('ShaderNodeMixShader')
	links.new(_fade_attr(nodes).outputs['Fac'], mix.inputs['Fac'])
	if appear:
		links.new(tr.outputs[0], mix.inputs[1]); links.new(src, mix.inputs[2])
	else:
		links.new(src, mix.inputs[1]); links.new(tr.outputs[0], mix.inputs[2])
	links.new(mix.outputs[0], out.inputs['Surface'])
	for attr, val in (('surface_render_method', 'DITHERED'), ('use_transparent_shadow', True), ('blend_method', 'HASHED')):
		try:
			setattr(m, attr, val)
		except (AttributeError, TypeError):
			pass


def setup_transition(scene, focus_run, keep_mats, H, f0, f1):
	"""Fade the lot away around the focus dancer between frames f0 and f1."""
	for m in list(bpy.data.materials):
		if m not in keep_mats:
			wrap_fade(m)
	# light stage floor under the asphalt, revealed as the lot fades
	floor = plain_material('stage_floor', hex_rgb(STAGE_FLOOR), roughness=0.85)
	wrap_fade(floor, appear=True)
	bpy.ops.mesh.primitive_plane_add(size=400, location=(focus_run.x, 0, -0.004))
	bpy.context.active_object.data.materials.append(floor)
	# sky -> stage color
	w = scene.world; nt = w.node_tree
	out = next(n for n in nt.nodes if n.type == 'OUTPUT_WORLD')
	sky_bg = out.inputs['Surface'].links[0].from_socket
	stage = nt.nodes.new('ShaderNodeBackground'); stage.inputs['Color'].default_value = (*hex_rgb(STAGE_WORLD), 1)
	mix = nt.nodes.new('ShaderNodeMixShader')
	nt.links.new(_fade_attr(nt.nodes).outputs['Fac'], mix.inputs['Fac'])
	nt.links.new(sky_bg, mix.inputs[1]); nt.links.new(stage.outputs[0], mix.inputs[2])
	nt.links.new(mix.outputs[0], out.inputs['Surface'])
	# sun out, stage area lights in
	cx, cy, tz = focus_run.x, focus_run.y, 0.55*(focus_run.height + focus_run.inlet)
	h = focus_run.height + focus_run.inlet
	lights = [add_area_light('key', (cx - 1.6*h, cy - 2.0*h, 1.6*h), (cx, cy, tz), 300*h*h, 1.2*h, (1.0, 0.92, 0.82)),
		add_area_light('fill', (cx + 2.0*h, cy - 1.6*h, 0.8*h), (cx, cy, tz), 120*h*h, 1.5*h, (0.85, 0.9, 1.0)),
		add_area_light('rim', (cx + 0.6*h, cy + 2.0*h, 1.8*h), (cx, cy, tz), 260*h*h, 0.8*h, (0.7, 0.8, 1.0))]
	for lo in lights:
		full = lo.data.energy
		lo.data.energy = 0.0; lo.data.keyframe_insert('energy', frame=f0)
		lo.data.energy = full; lo.data.keyframe_insert('energy', frame=f1)
	for lo in [o for o in scene.objects if o.type == 'LIGHT' and o.data.type == 'SUN']:
		full = lo.data.energy
		lo.data.keyframe_insert('energy', frame=f0)
		lo.data.energy = 0.0; lo.data.keyframe_insert('energy', frame=f1)
	scene['fade'] = 0.0; scene.keyframe_insert('["fade"]', frame=f0)
	scene['fade'] = 1.0; scene.keyframe_insert('["fade"]', frame=f1)
	vl = bpy.context.view_layer
	vl['fade'] = 0.0  # attribute lookup checks the view layer first; keep it in step with the scene value
	vl.keyframe_insert('["fade"]', frame=f0)
	vl['fade'] = 1.0; vl.keyframe_insert('["fade"]', frame=f1)



# ----------------------------------------------------------------------------- progression lineup (track camera)

def setup_track(scene, cam, target, runs, xs, H, dist, frames, args):
	"""Camera glides along the row at constant speed, centred on dancer k at track_pad + k*track_dt; key, fill and rim
	lights ride along with it."""
	rig = bpy.data.objects.new('track_rig', None); scene.collection.objects.link(rig)
	cam.parent = rig; target.parent = rig
	cam.location = (0.2*H, -dist, 0.5*H); target.location = (0.0, 0.0, 0.48*H)
	sp = (xs[1] - xs[0]) if len(xs) > 1 else H
	fps = args.fps
	def x_at(t):
		return xs[0] + (t - args.track_pad)/args.track_dt*sp
	t_last = args.track_pad + (len(runs) - 1)*args.track_dt
	f_last = 1 + int(round(t_last*fps))
	if args.track_step > 0:
		# stop-and-go: stand still on dancer k for step*dt around its centre time, ease to the next one in between
		for f, x in track_stops(len(runs), xs, args):
			rig.location = (x, 0, 0); rig.keyframe_insert('location', frame=f)
		for fc in _fcurves(rig):
			for kp in fc.keyframe_points:
				kp.interpolation = 'BEZIER'
				kp.handle_left_type = kp.handle_right_type = 'AUTO_CLAMPED'  # flat at equal neighbours = full stop
	else:
		# constant speed up to the last dancer, then ease to a stop on it and hold for the end pad
		rig.location = (x_at(0.0), 0, 0); rig.keyframe_insert('location', frame=1)
		rig.location = (x_at(t_last - 0.5*args.track_dt), 0, 0); rig.keyframe_insert('location', frame=max(2, f_last - int(0.5*args.track_dt*fps)))
		rig.location = (xs[-1], 0, 0); rig.keyframe_insert('location', frame=f_last + int(0.4*args.track_dt*fps))
		for fc in _fcurves(rig):
			kps = fc.keyframe_points
			for i, kp in enumerate(kps):
				kp.interpolation = 'LINEAR' if i == 0 else 'BEZIER'
				kp.handle_left_type = kp.handle_right_type = 'AUTO_CLAMPED'
	# hold: once stopped, move in slowly on the last dancer so its full height fills the frame
	if args.track_hold > 0:
		last = runs[-1]; hl = last.height + last.inlet
		f_stop = f_last + int(0.4*args.track_dt*fps)
		d_close = max(0.5*dist, dist*min(1.0, 1.2*hl/H))
		_ease_keys(cam, 'location', [(f_stop, Vector((0.2*H, -dist, 0.5*H))),
			(frames, Vector((0.12*hl, -d_close, 0.5*hl)))])
		_ease_keys(target, 'location', [(f_stop, Vector((0.0, 0.0, 0.48*H))), (frames, Vector((0.0, last.y, 0.5*hl)))])
	for name, loc, e, size, col in (('key', (-1.4*H, -2.0*H, 1.6*H), 260, 1.2*H, (1.0, 0.92, 0.82)),
			('fill', (1.8*H, -1.6*H, 0.8*H), 70, 1.5*H, (0.85, 0.9, 1.0)),
			('rim', (0.6*H, 2.0*H, 1.8*H), 420, 0.8*H, (0.7, 0.8, 1.0))):
		lo = add_area_light(name, loc, (0, 0, 0.55*H), e*H*H, size, col)
		lo.parent = rig


def track_windows(n, args):
	"""(first, last) frame the track camera stands still on each dancer (stop-and-go mode). No Blender needed."""
	fps = args.fps; dw = min(0.9, args.track_step)*args.track_dt
	out = []
	for k in range(n):
		tc = args.track_pad + k*args.track_dt
		out.append((1 + int(round((tc - 0.5*dw)*fps)), 1 + int(round((tc + 0.5*dw)*fps))))
	return out


def track_stops(n, xs, args):
	"""Keyframes (frame, x) of the stop-and-go track camera: start a pad before the first dancer, then arrive at and
	leave each dancer. The last dancer has only its arrival; the camera stays there (the hold follows)."""
	sp = (xs[1] - xs[0]) if len(xs) > 1 else 1.0
	keys = [(1, xs[0] - args.track_pad/args.track_dt*sp)]
	for k, (fa, fb) in enumerate(track_windows(n, args)):
		keys.append((max(fa, keys[-1][0] + 1), xs[k]))
		if k < n - 1:
			keys.append((fb, xs[k]))
	return keys


def caption_windows(n, frames, args):
	"""(first, last) frame each dancer's on-screen caption is shown. Stop-and-go camera: while it stands on the dancer.
	Glide: from the midpoint before the dancer to the midpoint after it, so one caption hands over to the next while
	the camera is between two dancers. The last caption stays to the end."""
	fps = args.fps
	if args.track_step > 0:
		wins = track_windows(n, args)
	else:
		mid = lambda k: 1 + int(round((args.track_pad + (k - 0.5)*args.track_dt)*fps))
		wins = [(max(1, mid(k)), mid(k + 1)) for k in range(n)]
	wins[-1] = (wins[-1][0], frames + 1)
	return wins


def _fading_material(name, hexcol, emission):
	m = plain_material(name, hex_rgb(hexcol), 0.5, emission=emission)
	for a_, v_ in (('surface_render_method', 'BLENDED'), ('blend_method', 'BLEND')):
		try:
			setattr(m, a_, v_)
		except (AttributeError, TypeError):
			pass
	return m


def add_screen_labels(cam, runs, labels, frames, args, half_w_tan, half_h_tan):
	"""Caption in the lower left of the frame (parented to the camera, so it never moves), one per dancer. Each fades
	in, stays, and fades out as the next one fades in (--caption-fade s). No box: white text with a thin dark outline
	behind it so it stays readable over the pale floor. Emission only and no shadows, so it looks the same in every
	frame."""
	d = 0.5                                   # caption plane distance in front of the lens (m)
	hh, hw = half_h_tan*d, half_w_tan*d       # half height / width of the frame at that distance
	size = 0.055*2*hh                         # text height: ~5.5 % of the frame height per line
	x0, y0 = -0.92*hw, -0.66*hh               # top-left corner of the first line
	nf = max(1, int(round(args.caption_fade*args.fps)))
	for k, (fa, fb) in enumerate(caption_windows(len(runs), frames, args)):
		if k >= len(labels) or not labels[k]:
			continue
		lines = labels[k].split('\\n')
		mats = []
		for i, line in enumerate(lines):
			date = (i == 0 and len(lines) > 1)
			fs = size*(0.8 if date else 1.0)
			y = y0 - 1.15*size*i
			for outline in (False, True):
				if outline:
					m = _fading_material(f'cap{k}_{i}_outline', '#05070c', 0.0); peak = 0.8
				else:
					m = _fading_material(f'cap{k}_{i}', '#f2b36b' if date else '#f2f4f8', 1.6); peak = 1.0
				cu = bpy.data.curves.new(f'cap{k}_{i}', 'FONT'); cu.body = line; cu.size = fs
				cu.align_x = 'LEFT'; cu.align_y = 'TOP'
				if outline:
					cu.offset = 0.05*fs        # fattened copy behind the text = outline
				o = bpy.data.objects.new(f'caption{k}_{i}' + ('_ol' if outline else ''), cu)
				bpy.context.scene.collection.objects.link(o)
				o.data.materials.append(m); o.parent = cam
				o.location = (x0, y, -d - (0.001 if outline else 0.0))
				for attr in ('visible_shadow', 'visible_diffuse', 'visible_glossy'):
					if hasattr(o, attr):
						setattr(o, attr, False)
				mats.append((m, peak))
		# fade in over nf frames from fa, fade out over nf frames ending at fb (the next caption starts at fb)
		keys = [(fa, 0.0), (fa + nf, 1.0)]
		if fb <= frames:
			keys += [(max(fa + nf + 1, fb - nf), 1.0), (fb, 0.0)]
		if fa > 1:
			keys = [(1, 0.0)] + keys
		for m, peak in mats:
			alpha = principled(m.node_tree.nodes).inputs['Alpha']
			for f, v in keys:
				alpha.default_value = v*peak
				alpha.keyframe_insert('default_value', frame=f)
			ad = m.node_tree.animation_data
			if ad and ad.action:
				for fc in _fcurves(m.node_tree):
					for kp in fc.keyframe_points:
						kp.interpolation = 'BEZIER'
						kp.handle_left_type = kp.handle_right_type = 'AUTO_CLAMPED'


def add_screen_note(cam, text, half_w_tan, half_h_tan):
	"""Fixed note in the lower left of the frame for the whole shot (--note), e.g. "sideways motion x5"."""
	m = plain_material('screen_note', hex_rgb('#f2b36b'), 0.5, emission=1.6)
	d = 0.5; hh, hw = half_h_tan*d, half_w_tan*d; size = 0.045*2*hh
	for i, line in enumerate(text.split('\\n')):
		cu = bpy.data.curves.new(f'note{i}', 'FONT'); cu.body = line; cu.size = size
		cu.align_x = 'LEFT'; cu.align_y = 'TOP'
		o = bpy.data.objects.new(f'note{i}', cu); bpy.context.scene.collection.objects.link(o)
		o.data.materials.append(m); o.parent = cam
		o.location = (-0.94*hw, 0.90*hh - 1.2*size*i, -d)
		for attr in ('visible_shadow', 'visible_diffuse', 'visible_glossy'):
			if hasattr(o, attr):
				setattr(o, attr, False)


def add_placards(runs, xs, H, labels, scale=1.0, gap=None):
	"""Small upright dark placards with white text in front of each dancer (--placard-scale enlarges them)."""
	plate = _mat('placard', '#11151f', 0.6)
	txt = _mat('placard_txt', '#f2f4f8', 0.5, emission=0.6)
	for k, r in enumerate(runs):
		if k >= len(labels) or not labels[k]:
			continue
		lines = labels[k].split('\\n')
		fs = 0.09*scale
		w = max(0.7, 0.062*max(len(s) for s in lines))*scale; h = (0.08 + 0.12*len(lines))*scale
		y = r.y - (gap if gap is not None else 1.3*max(1.0, scale**0.5))
		# low, slightly tilted back like a museum label, in front of and below the dancer
		_box(f'placard{k}', (w, 0.03*scale, h), (r.x, y, 0.03 + h/2), plate)
		for i, line in enumerate(lines):
			_text(line, fs, (r.x, y - 0.02*scale, 0.03 + h - (0.09 + 0.12*i)*scale), txt, extrude=0.002*scale)



# ----------------------------------------------------------------------------- air overlays

def _ring_frame(P):
	"""Centre, unit normal (Newell) and mean radius of a closed vertex loop P (n, 3)."""
	c = P.mean(axis=0)
	nrm = np.zeros(3)
	for i in range(len(P)):
		a, b = P[i] - c, P[(i + 1) % len(P)] - c
		nrm += np.cross(a, b)
	ln = np.linalg.norm(nrm)
	nrm = nrm/ln if ln > 1e-12 else np.array([0.0, 0.0, 1.0])
	return c, nrm, float(np.linalg.norm(P - c, axis=1).mean())


def _emit_ramp_material(name, attr, stops, vmin, vmax, strength=2.0, alpha=1.0):
	m, nodes, links = make_material(name)
	b = principled(nodes)
	at = nodes.new('ShaderNodeAttribute'); at.attribute_type = 'GEOMETRY'; at.attribute_name = attr
	rng = nodes.new('ShaderNodeMapRange'); rng.inputs['From Min'].default_value = vmin; rng.inputs['From Max'].default_value = vmax
	rng.clamp = True
	ramp = nodes.new('ShaderNodeValToRGB'); el = ramp.color_ramp.elements
	el[0].position, el[0].color = stops[0][0], (*hex_rgb(stops[0][1]), 1)
	el[1].position, el[1].color = stops[-1][0], (*hex_rgb(stops[-1][1]), 1)
	for pos, hx in stops[1:-1]:
		e = el.new(pos); e.color = (*hex_rgb(hx), 1)
	links.new(at.outputs['Fac'], rng.inputs['Value']); links.new(rng.outputs['Result'], ramp.inputs['Fac'])
	links.new(ramp.outputs['Color'], b.inputs['Base Color'])
	if 'Emission Color' in b.inputs:
		links.new(ramp.outputs['Color'], b.inputs['Emission Color'])
	set_input(b, 'Emission Strength', strength); set_input(b, 'Roughness', 0.4)
	if alpha < 1.0:
		set_input(b, 'Alpha', alpha)
		for a_, v_ in (('surface_render_method', 'BLENDED'), ('blend_method', 'BLEND')):
			try:
				setattr(m, a_, v_)
			except (AttributeError, TypeError):
				pass
	return m


def _live_mesh(name, verts, faces, mat, attr=None):
	mesh = bpy.data.meshes.new(name); mesh.from_pydata(np.asarray(verts).tolist(), [], faces); mesh.update()
	if attr:
		mesh.attributes.new(attr, 'FLOAT', 'FACE')
	o = bpy.data.objects.new(name, mesh); bpy.context.scene.collection.objects.link(o)
	o.data.materials.append(mat)
	return o


class RingsOverlay:
	"""Thin glowing band around every Nth torso throat, colored by its open area (white = open, red = pinched)."""
	def __init__(self, run, every, H):
		self.run = run
		tr = run.air['throat_rings']
		lens = (tr >= 0).sum(axis=1)
		n_torso = int(np.argmax(lens != lens[0])) if np.any(lens != lens[0]) else len(lens)  # torso throats come first
		self.ids = [i for i in range(0, n_torso, max(1, every)) if lens[i] > 2]
		self.loops = [tr[i][tr[i] >= 0] for i in self.ids]
		self.A0 = run.air['throat_area'][0][self.ids]
		self.w, self.eps = 0.005*H, 0.003*H
		faces, k = [], 0
		for lp in self.loops:
			n = len(lp)
			for j in range(n):
				a, b = k + j, k + (j + 1) % n
				faces.append((a, b, n + b, n + a))
			k += 2*n
		self.nv = k
		mat = _emit_ramp_material('ring_m', 'area', [(0.0, '#ff2a2a'), (0.45, '#ffcf3a'), (1.0, '#d9f4ff')], 0.0, 1.0, 1.2)
		self.obj = _live_mesh('throat_rings', np.zeros((k, 3)), faces, mat, 'area')

	def update(self, t, x):
		V = np.empty((self.nv, 3)); k = 0
		vals = []
		area = self.run.sample_air(t, 'throat_area')[self.ids]/np.maximum(self.A0, 1e-9)
		for lp, ar in zip(self.loops, area):
			P = x[lp]; c, nrm, _ = _ring_frame(P)
			u = P - c; u /= np.maximum(np.linalg.norm(u, axis=1, keepdims=True), 1e-9)
			base = P + u*self.eps
			n = len(lp)
			V[k:k + n] = base + nrm*self.w/2; V[k + n:k + 2*n] = base - nrm*self.w/2
			vals += [ar]*n; k += 2*n
		m = self.obj.data
		m.vertices.foreach_set('co', V.astype(np.float32).ravel())
		m.attributes['area'].data.foreach_set('value', np.clip(np.asarray(vals, dtype=np.float32), 0, 1.5))
		m.update()


class JetsOverlay:
	"""Translucent cones out of the head and arm openings; length from the exit speed (flow / (rho * opening area))."""
	def __init__(self, run, H, seg=24):
		self.run = run
		orr = run.air['outlet_rings']
		self.loops = [r[r >= 0] for r in orr]
		self.seg = seg; self.H = H
		faces = []
		for j in range(len(self.loops)):
			b = j*(seg + 1)
			for i in range(seg):
				faces.append((b + i, b + (i + 1) % seg, b + seg))
		mat = _emit_ramp_material('jet_m', 'speed', [(0.0, '#2b6cff'), (1.0, '#dff8ff')], 0.0, 8.0, 3.0, alpha=0.35)
		self.obj = _live_mesh('jets', np.zeros((len(self.loops)*(seg + 1), 3)), faces, mat, 'speed')

	def update(self, t, x):
		flows = self.run.sample_air(t, 'outlet_flow')
		body = x.mean(axis=0)
		V, vals = [], []
		hk = self.run.height + self.run.inlet
		for lp, q in zip(self.loops, flows):
			P = x[lp]; c, nrm, r = _ring_frame(P)
			if np.dot(nrm, c - body) < 0:
				nrm = -nrm
			speed = float(q)/(1.2*math.pi*max(r, 1e-3)**2)
			L = min(0.06*hk*speed, 0.8*hk)
			u = np.cross(nrm, [0.0, 0.0, 1.0] if abs(nrm[2]) < 0.9 else [1.0, 0.0, 0.0]); u /= np.linalg.norm(u)
			v = np.cross(nrm, u)
			for i in range(self.seg):
				a = 2*math.pi*i/self.seg
				V.append(c + 0.92*r*(math.cos(a)*u + math.sin(a)*v))
			V.append(c + nrm*max(L, 1e-4))
			vals += [speed]*self.seg
		m = self.obj.data
		m.vertices.foreach_set('co', np.asarray(V, dtype=np.float32).ravel())
		m.attributes['speed'].data.foreach_set('value', np.asarray(vals, dtype=np.float32))
		m.update()


class ForcesOverlay:
	"""Arrows at slice centres: turning force of the flow (orange) and Coriolis force (cyan), common scale."""
	SEG = 6

	def __init__(self, run, every, H, scale=None):
		self.run = run
		fb = run.face_band; faces = run.faces
		nb = len(run.air['band_rows']) - 1 if 'band_rows' in run.air else run.air['force_turn'].shape[1]  # torso slices
		self.bands = list(range(0, nb, max(1, every)))
		self.vids = [np.unique(faces[fb == b].ravel()) for b in self.bands]
		F = np.linalg.norm(run.air['force_turn'], axis=2)
		self.k = scale or 0.55*(run.height + run.inlet)/max(float(np.percentile(F[:, :nb], 99)), 1e-6)  # metres per newton
		self.Lmax = 0.6*(run.height + run.inlet)
		self.rs = 0.006*H
		nA = len(self.bands)
		self.tf = self._template_faces()
		faces_all = []
		per = 2*self.SEG + self.SEG + 1
		for a in range(nA):
			faces_all += [tuple(i + a*per for i in f) for f in self.tf]
		self.per = per
		self.objs = {}
		for key, col in (('force_turn', '#ff9f1c'), ('force_coriolis', '#3ad7ff')):
			mat = plain_material(f'arrow_{key}', hex_rgb(col), 0.35, emission=2.0)
			self.objs[key] = _live_mesh(f'arrows_{key}', np.zeros((nA*per, 3)), faces_all, mat)
		print(f'[render_dancer] force arrows: {self.k:.2f} m per N (99th percentile turning force '
			f'{np.percentile(F, 99):.3f} N)')

	def _template_faces(self):
		S = self.SEG; f = []
		for i in range(S):  # shaft sides: ring0 0..S-1, ring1 S..2S-1
			f.append((i, (i + 1) % S, S + (i + 1) % S, S + i))
		for i in range(S):  # head: ring2 2S..3S-1, tip 3S
			f.append((2*S + i, 2*S + (i + 1) % S, 3*S))
		return f

	def _arrow(self, p, vec):
		S = self.SEG
		L = np.linalg.norm(vec)
		if L > self.Lmax:
			vec = vec*(self.Lmax/L); L = self.Lmax
		if L < 4*self.rs:
			return np.repeat(p[None, :], 3*S + 1, axis=0)
		d = vec/L
		u = np.cross(d, [0.0, 0.0, 1.0] if abs(d[2]) < 0.9 else [1.0, 0.0, 0.0]); u /= np.linalg.norm(u)
		v = np.cross(d, u)
		hl = min(0.3*L, 10*self.rs); sh = L - hl
		out = []
		for ring, (off, rad) in enumerate(((0.0, self.rs), (sh, self.rs), (sh, 2.6*self.rs))):
			for i in range(S):
				a = 2*math.pi*i/S
				out.append(p + d*off + rad*(math.cos(a)*u + math.sin(a)*v))
		out.append(p + d*L)
		return np.asarray(out)

	def update(self, t, x):
		cents = [x[v].mean(axis=0) for v in self.vids]
		for key, o in self.objs.items():
			F = self.run.vec(self.run.sample_air(t, key))[self.bands]
			V = np.concatenate([self._arrow(c, f*self.k) for c, f in zip(cents, F)])
			o.data.vertices.foreach_set('co', V.astype(np.float32).ravel()); o.data.update()


class DiscsOverlay:
	"""Cross-section of each torso slice (its middle mesh ring, filled), colored by that slice's pressure."""
	def __init__(self, run, mat, every=2):
		self.run = run
		grid = run.air['torso_grid']; br = run.air['band_rows']
		self.bands = list(range(0, len(br) - 1, max(1, every)))
		self.rows = [grid[(br[k] + br[k + 1])//2] for k in self.bands]
		faces, k = [], 0
		for row in self.rows:
			n = len(row)
			for j in range(n):
				faces.append((k + j, k + (j + 1) % n, k + n))
			k += n + 1
		self.nv = k
		self.obj = _live_mesh('slice_discs', np.zeros((k, 3)), faces, mat, 'pressure')

	def update(self, t, x):
		p = self.run.sample_air(t, 'band_volume')  # touch to keep the same timing path
		pr = (lambda i0, i1, w: (1 - w)*self.run.pressure[i0] + w*self.run.pressure[i1])(*self.run._fw(t))
		V, vals = [], []
		for b, row in zip(self.bands, self.rows):
			P = x[row]; c = P.mean(axis=0)
			V.append(c + 0.96*(P - c)); V.append(c[None, :])
			vals += [pr[b]]*len(row)
		m = self.obj.data
		m.vertices.foreach_set('co', np.concatenate(V).astype(np.float32).ravel())
		m.attributes['pressure'].data.foreach_set('value', np.asarray(vals, dtype=np.float32))
		m.update()


def add_cutaway(mat, run, cam):
	"""Fabric material: every surface facing the camera turns transparent, so you look into the tube and see the inside
	of its far wall (and anything inside, e.g. the slice discs). Follows the tube through any bend, arms included."""
	nt = mat.node_tree; nodes, links = nt.nodes, nt.links
	out = next(n for n in nodes if n.type == 'OUTPUT_MATERIAL')
	src = out.inputs['Surface'].links[0].from_socket
	geo = nodes.new('ShaderNodeNewGeometry')
	tr = nodes.new('ShaderNodeBsdfTransparent'); mix = nodes.new('ShaderNodeMixShader')
	links.new(geo.outputs['Backfacing'], mix.inputs['Fac'])  # front-facing (near wall) -> transparent, back-facing -> shown
	links.new(tr.outputs[0], mix.inputs[1]); links.new(src, mix.inputs[2])
	links.new(mix.outputs[0], out.inputs['Surface'])
	for a_, v_ in (('surface_render_method', 'DITHERED'), ('blend_method', 'CLIP'), ('use_backface_culling', False),
			('use_transparent_shadow', True)):
		try:
			setattr(mat, a_, v_)
		except (AttributeError, TypeError):
			pass
	return None


def build(args):
	clear_scene()
	scene = bpy.context.scene
	style = args.style
	runs, xs, ys, H = make_runs(args)
	n = len(runs)

	allp = np.concatenate([r.color_field.ravel() for r in runs])
	pmin = args.pmin if args.pmin is not None else float(np.percentile(allp, 1))
	pmax = args.pmax if args.pmax is not None else float(np.percentile(allp, 99))
	if pmax <= pmin:
		pmax = pmin + 1.0

	fabric_hex = args.fabric_color or ('#1d4fd6' if style == 'match' else '#e8432e')
	bg_hex = args.bg_color or ('#f3c81b' if style == 'match' else '#d9dde3')
	if args.colors and style in ('studio', 'carlot', 'gallery'):
		palette = [c.strip() for c in args.colors.split(',') if c.strip()]
		mats = [fabric_material('studio', hex_rgb(palette[k % len(palette)]), pmin, pmax) for k in range(n)]
	elif style == 'carlot':
		palette = CARLOT_FABRICS
		mats = [fabric_material('studio', hex_rgb(palette[k % len(palette)]), pmin, pmax) for k in range(n)]
	elif style == 'gallery':  # early runs cool grey, latest bright orange
		c0, c1 = np.array(hex_rgb('#7d8796')), np.array(hex_rgb('#ff7a1a'))
		mats = [fabric_material('studio', tuple(c0 + (c1 - c0)*(k/max(1, n - 1))**1.3), pmin, pmax) for k in range(n)]
	else:
		mats = [fabric_material(style, hex_rgb(fabric_hex), pmin, pmax,
			SPEED_STOPS if args.color_by == 'speed' else None)]*n
	transition = bool(args.transition) and style == 'carlot'  # in-Blender fade (dithered); the crossfade route is cleaner
	focus = max(0, min(args.focus, n - 1))
	if transition:
		pal = [c.strip() for c in args.colors.split(',')] if args.colors else CARLOT_FABRICS
		mats[focus] = fabric_material('transition', hex_rgb(pal[focus % len(pal)]), pmin, pmax)
	objects = [dancer_object(r, m, args.subdiv) for r, m in zip(runs, mats)]
	if args.solo is not None:
		for k, o in enumerate(objects):
			o.hide_render = o.hide_viewport = (k != args.solo)
	# air overlays on the focus dancer (or the only one)
	STATE['overlays'] = []; STATE['cut_run'] = None
	tgt = runs[min(max(args.focus, 0), n - 1)] if n > 1 else runs[0]
	want = args.rings or args.jets or args.forces or args.discs
	if want and not tgt.air:
		raise SystemExit(f'{tgt.name}: cache has no air extras; re-bake it with the current bake_run.py')
	hk_t = tgt.height + tgt.inlet
	if args.rings:
		STATE['overlays'].append(RingsOverlay(tgt, args.rings, hk_t))
	if args.jets:
		STATE['overlays'].append(JetsOverlay(tgt, hk_t))
	if args.forces:
		STATE['overlays'].append(ForcesOverlay(tgt, args.force_every, hk_t))
	if args.discs:
		dm = fabric_material('pressure', (1, 1, 1), pmin if args.color_by == 'pressure' else 0.0,
			pmax if args.color_by == 'pressure' else 75.0)
		dm.name = 'disc_m'
		STATE['overlays'].append(DiscsOverlay(tgt, dm, args.disc_every))
	STATE['cutaway'] = (mats[runs.index(tgt)], tgt) if args.cutaway else None

	# stage
	if style == 'pressure':
		set_world(hex_rgb(STAGE_WORLD), 1.0)
		ground = plain_material('ground', hex_rgb(STAGE_FLOOR), roughness=0.35)
	elif style == 'studio':
		set_world(hex_rgb(bg_hex), 0.6)
		ground = plain_material('ground', hex_rgb(bg_hex), roughness=0.8)
	elif style == 'carlot':
		build_carlot(xs, ys, H)
		ground = None
	elif style == 'gallery':
		set_world(hex_rgb(STAGE_WORLD), 1.0)
		ground = plain_material('ground', hex_rgb(STAGE_FLOOR), roughness=0.35)
	else:
		set_world(hex_rgb(bg_hex), 1.0)
		ground = None
	if ground is not None and not args.no_ground:
		bpy.ops.mesh.primitive_plane_add(size=max(30, 10*H, 3*(max(xs) - min(xs) + 10)), location=(float(np.mean(xs)), 0, 0))
		bpy.context.active_object.data.materials.append(ground)
	if not args.no_blower:
		bmat = plain_material('blower', hex_rgb('#1a1a1a' if style == 'match' else '#2b2e33'), roughness=0.3)
		blowers = [blower_object(r, bmat) for r in runs]
		if args.solo is not None:
			for k, b in enumerate(blowers):
				b.hide_render = b.hide_viewport = (k != args.solo)
		if transition:
			fb = bmat.copy(); fb.name = 'blower_focus'
			blowers[focus].data.materials.clear(); blowers[focus].data.materials.append(fb)

	# lights (key warm, fill, cool rim); scaled to the figure. The car lot is lit by its sun and sky instead.
	cx = float(np.mean(xs)); tz = 0.55*H
	if style not in ('carlot', 'gallery') or (style == 'gallery' and args.camera != 'track'):
		span_l = max(1.0, (max(xs) - min(xs))/H + 1.0) if n > 1 else 1.0
		if args.solo is not None:  # light the one dancer that is shown
			cx = runs[args.solo].x; span_l = 1.0
		key_e, fill_e, rim_e = {'pressure': (260, 70, 420), 'studio': (420, 160, 220), 'match': (80, 45, 20)}.get(style, (260, 70, 420))
		add_area_light('key', (cx - 1.6*H, -2.0*H, 1.6*H), (cx, 0, tz), key_e*H*H*span_l**0.5, 1.2*H*span_l, (1.0, 0.92, 0.82))
		add_area_light('fill', (cx + 2.0*H, -1.6*H, 0.8*H), (cx, 0, tz), fill_e*H*H*span_l**0.5, 1.5*H*span_l, (0.85, 0.9, 1.0))
		add_area_light('rim', (cx + 0.6*H, 2.0*H, 1.8*H), (cx, 0, tz), rim_e*H*H*span_l**0.5, 0.8*H*span_l, (0.7, 0.8, 1.0))

	# render settings
	res = args.res or ('1080x1080' if style == 'match' else '1920x1080')
	rx, ry = (int(v) for v in res.lower().split('x'))
	scene.render.resolution_x, scene.render.resolution_y, scene.render.resolution_percentage = rx, ry, 100
	scene.render.fps = args.fps
	if args.engine == 'cycles':
		scene.render.engine = 'CYCLES'; scene.cycles.samples = args.samples; scene.cycles.use_denoising = True
	elif args.engine == 'workbench':
		scene.render.engine = 'BLENDER_WORKBENCH'
	else:
		for eid in ('BLENDER_EEVEE', 'BLENDER_EEVEE_NEXT'):
			try:
				scene.render.engine = eid; break
			except TypeError:
				continue
		try:
			scene.eevee.taa_render_samples = args.samples
		except AttributeError:
			pass
	try:
		scene.view_settings.view_transform = 'Standard' if style == 'match' else 'AgX'
		if style != 'match':
			scene.view_settings.look = 'AgX - Punchy'
	except TypeError:
		pass
	scene.render.film_transparent = bool(args.transparent)
	scene.render.image_settings.file_format = 'PNG'
	scene.render.image_settings.color_mode = 'RGBA' if args.transparent else 'RGB'
	if args.motion_blur:
		scene.render.use_motion_blur = True
		scene.render.motion_blur_shutter = 0.5

	# camera
	cam_mode, lens, rx, ry, span, half_w_tan, half_h_tan, dist = camera_setup(args, runs, xs, H)
	cam_data = bpy.data.cameras.new('camera'); cam_data.lens = lens
	cam_data.clip_end = 1000
	cam = bpy.data.objects.new('camera', cam_data); scene.collection.objects.link(cam); scene.camera = cam
	target = bpy.data.objects.new('camera_target', None); scene.collection.objects.link(target)
	target.location = (cx, 0, tz)
	track = cam.constraints.new('TRACK_TO'); track.target = target
	track.track_axis = 'TRACK_NEGATIVE_Z'; track.up_axis = 'UP_Y'
	if style == 'match' and cam_mode == 'front':
		# demo.mp4 framing: square, straight on, blower just inside the bottom edge, upright top ~10 % from the top
		cam_data.type = 'ORTHO'
		inlet = max(r.inlet for r in runs); height = max(r.height for r in runs)
		cam_data.ortho_scale = max(1.15*height/args.zoom, span + 1.0*height)
		bottom = inlet - 0.04*height
		target.location = (cx, 0, bottom + cam_data.ortho_scale/2*(ry/rx if rx >= ry else 1.0))
		cam.location = (cx, -10*height, target.location.z)
	elif cam_mode == 'front':
		cam.location = (cx, -dist, tz if args.front_height is None else args.front_height*H)
	elif cam_mode in ('pandown', 'pushin', 'pullout', 'reveal', 'track'):
		pass  # keyframed below, once the frame count is known
	else:
		ang = math.radians(-20)
		cam.location = (cx + dist*math.sin(-ang), -dist*math.cos(ang), args.cam_height*H)
	if cam_mode == 'orbit':
		pivot = bpy.data.objects.new('orbit_pivot', None); scene.collection.objects.link(pivot)
		pivot.location = (cx, 0, 0)
		cam.parent = pivot
		cam.location = (0 + dist*math.sin(math.radians(20)), -dist*math.cos(math.radians(20)), args.cam_height*H)

	# timing
	end = args.end if args.end is not None else max(r.duration - r.t_offset for r in runs)
	STATE.update(runs=runs, objects=objects, start=args.start, speed=args.speed, fps=args.fps)
	frames = max(1, int(round((end - args.start)/args.speed*args.fps)) + 1)
	scene.frame_start, scene.frame_end = 1, frames
	if cam_mode == 'orbit':
		pivot.rotation_euler = (0, 0, 0); pivot.keyframe_insert('rotation_euler', frame=1)
		pivot.rotation_euler = (0, 0, math.radians(args.orbit_deg)); pivot.keyframe_insert('rotation_euler', frame=frames)
		for fc in _fcurves(pivot):
			for kp in fc.keyframe_points:
				kp.interpolation = 'BEZIER'
	if STATE.get('cutaway'):
		add_cutaway(STATE['cutaway'][0], STATE['cutaway'][1], cam)
	if cam_mode == 'track':
		setup_track(scene, cam, target, runs, xs, H, dist, frames, args)
	if style == 'gallery':
		if args.labels in ('placard', 'both'):
			add_placards(runs, xs, H, args.label or [], args.placard_scale, args.placard_gap)
		if args.labels in ('screen', 'both') and cam_mode == 'track':
			add_screen_labels(cam, runs, args.label or [], frames, args, half_w_tan, half_h_tan)
	if args.note:
		add_screen_note(cam, args.note, half_w_tan, half_h_tan)
	if cam_mode in ('pandown', 'pushin', 'pullout', 'reveal'):
		animate_camera_move(cam_mode, cam, target, runs, xs, ys, H, dist, frames, args, half_h_tan)
	if transition:
		a, b = (float(v) for v in args.transition.split(','))
		keep = {mats[focus]} | ({bpy.data.materials['blower_focus']} if 'blower_focus' in bpy.data.materials else set())
		setup_transition(scene, runs[focus], keep, H, max(1, int(frames*a)), max(2, int(frames*b)))
	bpy.app.handlers.frame_change_pre.clear()
	bpy.app.handlers.frame_change_pre.append(on_frame)
	bpy.app.handlers.frame_change_post.clear()
	scene.frame_set(1)

	print(f'[render_dancer] {n} run(s): {", ".join(r.name for r in runs)}')
	print(f'[render_dancer] sim {args.start:.2f}-{end:.2f} s at speed {args.speed} -> {frames} frames at {args.fps} fps')
	if style == 'pressure':
		if args.color_by == 'speed':
			print(f'[render_dancer] color ramp: air speed {pmin:.1f} m/s (dark) to {pmax:.1f} m/s (bright); put this on the legend')
		else:
			print(f'[render_dancer] color ramp: {pmin:.0f} Pa (light) to {pmax:.0f} Pa (dark); put this on the legend')
	return scene, end


def _fcurves(obj):
	"""F-curves of an object's action (works for the layered actions of Blender 4.4+ too)."""
	ad = obj.animation_data
	if not ad or not ad.action:
		return []
	act = ad.action
	if hasattr(act, 'fcurves') and len(getattr(act, 'fcurves', [])):
		return list(act.fcurves)
	out = []
	for layer in getattr(act, 'layers', []):
		for strip in layer.strips:
			for bag in getattr(strip, 'channelbags', []):
				out.extend(bag.fcurves)
	return out


def main():
	argv = sys.argv[sys.argv.index('--') + 1:] if '--' in sys.argv else sys.argv[1:]
	args = parse_args(argv)
	if bpy is None:
		raise SystemExit('Run inside Blender: blender -b --python render_dancer.py -- <cache.npz> ...')
	scene, end = build(args)
	if args.save:
		bpy.ops.wm.save_as_mainfile(filepath=str(Path(args.save).resolve()))
	if args.frame is not None:
		scene.frame_set(args.frame)
		scene.render.filepath = os.path.abspath(args.out or 'frame.png')
		bpy.ops.render.render(write_still=True)
		print(f'[render_dancer] wrote {scene.render.filepath}')
	elif args.still is not None:
		STATE['start'] = 0.0
		update_meshes(args.still)
		on_frame_post(scene)
		bpy.app.handlers.frame_change_pre.clear()  # keep the still pose
		scene.render.filepath = str(Path(args.out or 'still.png').resolve())
		bpy.ops.render.render(write_still=True)
		print(f'[render_dancer] wrote {scene.render.filepath}')
	elif args.out:
		out = os.path.abspath(args.out)
		if args.out.endswith(('/', '\\')):
			out += os.sep
		os.makedirs(os.path.dirname(out), exist_ok=True)
		scene.render.filepath = out
		bpy.ops.render.render(animation=True)
		print(f'[render_dancer] wrote frames {scene.render.filepath}####.png')
	bpy.app.handlers.frame_change_pre.clear()  # release mesh references before Blender shuts down
	bpy.app.handlers.frame_change_post.clear()


if __name__ == '__main__':
	main()
