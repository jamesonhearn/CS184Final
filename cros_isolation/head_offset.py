"""Head position over time for 10 ft runs: how far the highest point sits off the base axis.

usage: python3 cros_isolation/head_offset.py out/airchain/<run> [more runs...] [--every 6]
Prints the offset in cm every N frames (default 6 = 0.2 s at 30 fps). A steady ~12 cm is the
head-cap rim of an upright, still figure; swings of 50-160 cm are folds/sways."""
import glob, math, os, re, sys

args = [a for a in sys.argv[1:] if not a.startswith('--')]
every = int(sys.argv[sys.argv.index('--every')+1]) if '--every' in sys.argv else 6
if '--every' in sys.argv:
	args.remove(str(every))
for run in args:
	files = sorted(glob.glob(os.path.join(run, 'shell*.obj')), key=lambda s: int(re.findall(r'\d+', os.path.basename(s))[0]))
	out = []
	for f in files[::every]:
		top = None
		for line in open(f):
			if line.startswith('v '):
				x, y, z = map(float, line.split()[1:4])
				if top is None or y > top[1]:
					top = (x, y, z)
		out.append(round(100*math.hypot(top[0], top[2])))
	print(f'{os.path.basename(run.rstrip("/"))}: {len(files)-1} frames; head offset (cm) every {every} frames:')
	print('  ', out)
