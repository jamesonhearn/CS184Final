"""Stop a Cros isolation run a few air steps after its first collapsed band.

After the collapse the solver slows to minutes per frame (crushed elements, fold
contact) and the threshold information is already in the records.
usage: watch.py <run_dir> <pid> [records_after_collapse=3]"""
import json, os, signal, sys, time
out, pid = sys.argv[1], int(sys.argv[2])
after = int(sys.argv[3]) if len(sys.argv) > 3 else 3
path = os.path.join(out, 'coupling.jsonl')
def alive():
	try:
		os.kill(pid, 0)
		return True
	except OSError:
		return False
while alive():
	time.sleep(10)
	try:
		with open(path) as f:
			lines = f.readlines()
		first = next((i for i, l in enumerate(lines) if json.loads(l).get('collapsed_bands')), None)
	except (OSError, ValueError):
		continue
	if first is not None and len(lines)-first > after:
		os.kill(pid, signal.SIGTERM)
		open(os.path.join(out, 'STOPPED_AFTER_COLLAPSE'), 'w').write(f'first collapsed band at record {first}\n')
		break
