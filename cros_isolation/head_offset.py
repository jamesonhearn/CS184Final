"""Head position over time for 10 ft runs.

usage: python3 cros_isolation/head_offset.py out/airchain/<run> [more runs...] [--every 6]
Prints, every N frames (default 6 = 0.2 s at 30 fps), the lean of the head: the offset (cm)
of the centroid of the top 15 cm of the torso from the base axis, and the lean angle (deg) of
the line from the base ring to that centroid. ~0 = upright.

2026-12-02: replaces the earlier version, which used the single highest vertex. That reads
~12 cm (the head-cap rim) when upright, but badly understates a lean: a 9.7 deg lean read as
21 cm, an 18.5 deg lean as ~33 cm."""
import glob, json, math, os, re, sys

argv = sys.argv[1:]
every = 6
if '--every' in argv:
	i = argv.index('--every')
	every = int(argv[i+1])
	del argv[i:i+2]
for run in argv:
	run = run.rstrip('/')
	files = sorted(glob.glob(os.path.join(run, 'shell*.obj')), key=lambda s: int(re.findall(r'\d+', os.path.basename(s))[0]))
	torso = None
	try:
		meta = json.load(open(os.path.join(run, 'metadata.json')))
		torso = meta['geometry'].get('arms', {}).get('torso_vertex_count') if meta.get('geometry') else None
	except (OSError, ValueError, KeyError):
		pass
	offsets, leans = [], []
	for f in files[::every]:
		pts = [tuple(map(float, l.split()[1:4])) for l in open(f) if l.startswith('v ')]
		if torso:
			pts = pts[:torso]
		ys = [p[1] for p in pts]
		ytop, ybase = max(ys), min(ys)
		top = [p for p in pts if p[1] > ytop-0.15]
		cx = sum(p[0] for p in top)/len(top); cy = sum(p[1] for p in top)/len(top); cz = sum(p[2] for p in top)/len(top)
		off = math.hypot(cx, cz)
		offsets.append(round(100*off))
		leans.append(round(math.degrees(math.atan2(off, max(cy-ybase, 1e-6))), 1))
	print(f'{os.path.basename(run)}: {len(files)-1} frames; every {every} frames:')
	print('   head offset (cm):', offsets)
	print('   lean (deg):      ', leans)
