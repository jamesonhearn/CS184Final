"""Blooper: the original packet solver's interior gas mesh inverting at a fold (Blender).

Phase 1: the cloth tube plays its last simulated 0.19 s (from a bake_run.py cache of the run).
Phase 2: the interior tetrahedral gas mesh fades in (cyan wireframe) and the camera closes in on the tetrahedron
that would have inverted (red), which is where the run stopped ("Coupled residual merit backtracking failed";
rejected step: "Volume mesh inverts or degenerates during linear trajectory").

Inputs come from CS184Final/out/cipc/elastic-geometry-comparison-1s-v1:
  failed-geometry.npz   nodes, tetrahedra, failing_tetrahedra, cloth, faces (saved by the solver at failure)
  bake_run.py cache of the same run folder (cloth frames)

  blender -b --python tools/video/render_packet_failure.py -- out/video/blooper/elastic-geometry-comparison-1s-v1.npz \
      out/video/blooper/packet_failed_geometry.npz --out out/video/shots/13_blooper_packet/frame_
"""
import argparse
import math
import os
import sys

import numpy as np
import bpy
from mathutils import Vector

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import render_dancer as rd  # noqa: E402


def zup(p):
	p = np.asarray(p, dtype=float)
	return np.stack([p[..., 0], -p[..., 2], p[..., 1]], axis=-1)


def main():
	argv = sys.argv[sys.argv.index('--') + 1:] if '--' in sys.argv else []
	ap = argparse.ArgumentParser()
	ap.add_argument('cache'); ap.add_argument('failed')
	ap.add_argument('--out', default=None); ap.add_argument('--frame', type=int, default=None)
	ap.add_argument('--res', default='1920x1080'); ap.add_argument('--samples', type=int, default=64)
	ap.add_argument('--fps', type=int, default=30)
	ap.add_argument('--play-s', type=float, default=1.6, help='seconds of shot for the cloth phase')
	ap.add_argument('--reveal-s', type=float, default=3.4, help='seconds of shot for the gas-mesh phase')
	ap.add_argument('--motion-blur', action='store_true')
	a = ap.parse_args(argv)

	rd.clear_scene()
	scene = bpy.context.scene
	c = np.load(a.cache); fg = np.load(a.failed)
	cloth_frames = zup(c['positions']); faces = c['faces']
	nodes = zup(fg['nodes']); tets = fg['tetrahedra']; bad = int(fg['failing_tetrahedra'][0])

	# cloth
	mesh = bpy.data.meshes.new('cloth'); mesh.from_pydata(cloth_frames[0].tolist(), [], faces.tolist()); mesh.update()
	for poly in mesh.polygons:
		poly.use_smooth = True
	cloth = bpy.data.objects.new('cloth', mesh); scene.collection.objects.link(cloth)
	m, nodes_t, links = rd.make_material('cloth_m')
	b = rd.principled(nodes_t)
	rd.set_input(b, 'Base Color', (*rd.hex_rgb('#e8432e'), 1)); rd.set_input(b, 'Roughness', 0.45)
	rd.set_input(b, 'Alpha', 1.0)
	try:
		m.surface_render_method = 'BLENDED'
	except AttributeError:
		m.blend_method = 'BLEND'
	cloth.data.materials.append(m)
	alpha = b.inputs['Alpha']

	# gas mesh wireframe (all tetrahedra) and the failing tetrahedron
	tri = [(0, 1, 2), (0, 1, 3), (0, 2, 3), (1, 2, 3)]
	tf = [tuple(int(t[i]) for i in tr) for t in tets for tr in tri]
	gm = bpy.data.meshes.new('gas'); gm.from_pydata(nodes.tolist(), [], tf); gm.update()
	gas = bpy.data.objects.new('gas', gm); scene.collection.objects.link(gas)
	wf = gas.modifiers.new('wire', 'WIREFRAME'); wf.thickness = 0.0016; wf.use_replace = True
	gmat = rd.plain_material('gas_m', rd.hex_rgb('#3fd6ff'), 0.4, emission=1.6)
	gas.data.materials.append(gmat)
	bt = tets[bad]
	cen = nodes[bt].mean(axis=0)
	bm = bpy.data.meshes.new('bad'); bm.from_pydata((cen + 1.6*(nodes[bt] - cen)).tolist(), [], tri); bm.update()
	badobj = bpy.data.objects.new('bad', bm); scene.collection.objects.link(badobj)
	badobj.data.materials.append(rd.plain_material('bad_m', rd.hex_rgb('#ff1010'), 0.3, emission=1.5))

	# stage
	rd.set_world(rd.hex_rgb('#0b0f1a'), 1.0)
	H = float(cloth_frames[0][:, 2].max())
	rd.add_area_light('key', (-1.6*H, -2.0*H, 1.6*H), (0, 0, 0.5*H), 260*H*H, 1.2*H, (1.0, 0.92, 0.82))
	rd.add_area_light('rim', (0.6*H, 2.0*H, 1.8*H), (0, 0, 0.5*H), 420*H*H, 0.8*H, (0.7, 0.8, 1.0))
	bpy.ops.mesh.primitive_plane_add(size=20*H, location=(0, 0, 0))
	bpy.context.active_object.data.materials.append(rd.plain_material('ground', rd.hex_rgb('#1a1f2b'), 0.35))

	# render settings
	rx, ry = (int(v) for v in a.res.lower().split('x'))
	scene.render.resolution_x, scene.render.resolution_y, scene.render.resolution_percentage = rx, ry, 100
	scene.render.fps = a.fps
	for eid in ('BLENDER_EEVEE', 'BLENDER_EEVEE_NEXT'):
		try:
			scene.render.engine = eid; break
		except TypeError:
			continue
	try:
		scene.eevee.taa_render_samples = a.samples
	except AttributeError:
		pass
	try:
		scene.view_settings.view_transform = 'AgX'; scene.view_settings.look = 'AgX - Punchy'
	except TypeError:
		pass
	scene.render.image_settings.file_format = 'PNG'
	if a.motion_blur:
		scene.render.use_motion_blur = True

	# timing and camera: wide on the whole tube, then close on the bad tetrahedron while orbiting
	f_play = int(a.play_s*a.fps); f_total = f_play + int(a.reveal_s*a.fps)
	scene.frame_start, scene.frame_end = 1, f_total
	cam_data = bpy.data.cameras.new('camera'); cam_data.lens = 40
	cam = bpy.data.objects.new('camera', cam_data); scene.collection.objects.link(cam); scene.camera = cam
	target = bpy.data.objects.new('target', None); scene.collection.objects.link(target)
	track = cam.constraints.new('TRACK_TO'); track.target = target
	track.track_axis = 'TRACK_NEGATIVE_Z'; track.up_axis = 'UP_Y'
	d_wide = 0.62*H/(18.0/40*ry/rx)
	wide_c = Vector((0.35*d_wide, -0.94*d_wide, 0.4*H)); wide_t = Vector((0, 0, 0.5*H))
	cv = Vector(tuple(cen))
	close_c = cv + Vector((-0.3*H, -0.48*H, 0.14*H)); close_t = cv
	rd._ease_keys(target, 'location', [(1, wide_t), (f_play, wide_t), (f_total, close_t)])
	rd._ease_keys(cam, 'location', [(1, wide_c), (f_play, wide_c), (f_total, close_c)])
	# fade: cloth goes see-through and the gas mesh appears during the second phase
	gas.hide_render = True; gas.keyframe_insert('hide_render', frame=1)
	gas.hide_render = False; gas.keyframe_insert('hide_render', frame=f_play + int(0.3*a.fps))
	badobj.hide_render = True; badobj.keyframe_insert('hide_render', frame=1)
	badobj.hide_render = False; badobj.keyframe_insert('hide_render', frame=f_play + int(1.0*a.fps))
	alpha.default_value = 1.0; alpha.keyframe_insert('default_value', frame=f_play)
	alpha.default_value = 0.18; alpha.keyframe_insert('default_value', frame=f_play + int(0.8*a.fps))

	n_cf = len(cloth_frames)

	def on_frame(sc, depsgraph=None):
		f = sc.frame_current + sc.frame_subframe
		u = min(1.0, max(0.0, (f - 1)/max(1, f_play - 1)))
		x = u*(n_cf - 1); i0 = int(x); i1 = min(i0 + 1, n_cf - 1); w = x - i0
		p = (1 - w)*cloth_frames[i0] + w*cloth_frames[i1]
		mesh.vertices.foreach_set('co', p.astype(np.float32).ravel()); mesh.update()

	bpy.app.handlers.frame_change_pre.clear(); bpy.app.handlers.frame_change_pre.append(on_frame)
	scene.frame_set(1)
	print(f'[packet_failure] {n_cf} cloth frames, {len(tets)} tetrahedra, failing #{bad}; {f_total} frames')
	if a.frame is not None:
		scene.frame_set(a.frame)
		scene.render.filepath = os.path.abspath(a.out or 'packet.png')
		bpy.ops.render.render(write_still=True)
	elif a.out:
		out = os.path.abspath(a.out); os.makedirs(os.path.dirname(out), exist_ok=True)
		scene.render.filepath = out
		bpy.ops.render.render(animation=True)
	# drop the frame handler before Blender shuts down (it holds a reference to the cloth mesh)
	bpy.app.handlers.frame_change_pre.clear()
	print('[packet_failure] done')


main()
