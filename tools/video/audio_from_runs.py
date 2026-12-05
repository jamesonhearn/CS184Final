"""Fabric sound for a render_dancer.py shot, driven by the simulated fabric motion.

Give it the same arguments as the render (caches, --offset, --start/--end/--speed, --style/--layout, --camera,
--focus, --res ...) plus --wav. It follows the same dancer layout and camera path, and for each dancer:
  - flutter: band-passed noise whose loudness follows the fabric's mean speed (frame to frame), so folds and
    snap-backs get louder;
  - flaps: short low thumps when the fabric decelerates sharply (a fold landing or the tube snapping taut);
  - hum: a quiet blower drone;
mixed in stereo by where the dancer sits relative to the camera (pan and distance follow camera moves).
Optional --wind adds a synthetic wind bed. Traffic and other ambience: add a recorded track in the editor.

The sound is synthetic (no recorded samples); only its timing and loudness come from the simulation.
Needs numpy only: run it with plain Python / WSL, or through Blender's bundled Python. Example (shot 09):

  python3 tools/video/audio_from_runs.py <same caches and flags as the render> --wav out/video/shots/09_lot_pandown.wav
  blender -b --python tools/video/audio_from_runs.py -- <same caches and flags> --wav out/video/shots/09_lot_pandown.wav
"""
import math
import sys
import wave
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import render_dancer as rd  # noqa: E402  (works without Blender: only the data and camera helpers are used)

SR = 48000


def band_noise(n, lo, hi, rng):
	x = rng.standard_normal(n)
	X = np.fft.rfft(x)
	f = np.fft.rfftfreq(n, 1/SR)
	X[(f < lo) | (f > hi)] = 0
	y = np.fft.irfft(X, n)
	return y/(np.std(y) + 1e-12)


def fabric_envelopes(run):
	"""Per saved frame: mean fabric speed (m/s) and deceleration events, on the run's own time base."""
	p = run.positions.astype(np.float64)
	dt = run.frame_dt
	v = np.linalg.norm(np.diff(p, axis=0), axis=2).mean(axis=1)/dt  # (F-1,)
	v = np.concatenate([[v[0]], v])
	acc = np.gradient(v, dt)
	decel = np.clip(-acc, 0, None)
	return run.times.astype(np.float64) - run.t_offset, v, decel


def main():
	argv = sys.argv[sys.argv.index('--') + 1:] if '--' in sys.argv else sys.argv[1:]  # plain Python or blender -b --python
	if '--wav' not in argv:
		raise SystemExit('usage: audio_from_runs.py <render_dancer args> --wav out.wav [--wind 0.3] [--gain 1.0]')
	i = argv.index('--wav'); wav_path = Path(argv[i + 1]); del argv[i:i + 2]
	wind = 0.0
	if '--wind' in argv:
		i = argv.index('--wind'); wind = float(argv[i + 1]); del argv[i:i + 2]
	gain = 1.0
	if '--gain' in argv:
		i = argv.index('--gain'); gain = float(argv[i + 1]); del argv[i:i + 2]
	args = rd.parse_args(argv)
	runs, xs, ys, H = rd.make_runs(args)
	cam_mode, lens, rx, ry, span, half_w_tan, half_h_tan, dist = rd.camera_setup(args, runs, xs, H)
	end = args.end if args.end is not None else max(r.duration - r.t_offset for r in runs)
	frames = max(1, int(round((end - args.start)/args.speed*args.fps)) + 1)
	n = int(round(frames/args.fps*SR))
	t_audio = np.arange(n)/SR
	t_sim = args.start + t_audio*args.speed
	frame_f = 1 + t_audio*args.fps  # Blender frame number (float)

	# listener = camera, looking at the target (static for non-moving cameras)
	if cam_mode in ('pandown', 'pushin', 'pullout'):
		ck, tk = rd.camera_path(cam_mode, runs, xs, ys, H, dist, frames, args, half_h_tan)
	else:
		cx = float(np.mean(xs))
		ck = [(1, np.array([cx, -dist, 0.3*H]))]; tk = [(1, np.array([cx, 0.0, 0.5*H]))]
	fr_s = np.linspace(1, frames, max(2, frames))  # camera sampled per frame, interpolated per sample
	cam = np.array([rd.ease_eval(ck, f) for f in fr_s]); tgt = np.array([rd.ease_eval(tk, f) for f in fr_s])

	rng = np.random.default_rng(7)
	left = np.zeros(n); right = np.zeros(n)
	ref_d = 0.66*(H/half_h_tan)  # distance at which a dancer is heard at full level
	for k, run in enumerate(runs):
		ts, v, decel = fabric_envelopes(run)
		vs = np.interp(t_sim, ts, v); ds = np.interp(t_sim, ts, decel)
		# slow motion: keep the envelope's shape in shot time, lower the flutter pitch a little
		pitch = max(0.5, min(1.0, args.speed**0.3))
		flutter = band_noise(n, 180*pitch, 2200*pitch, rng)*(0.6 + 0.4*band_noise(n, 8, 30, rng))
		amp = (vs/0.5)**1.3
		sig = 0.22*amp*flutter
		# flaps: thumps at deceleration peaks
		thresh = np.percentile(decel, 92)
		hits = np.nonzero((ds[1:] > thresh) & (ds[1:] >= ds[:-1]))[0]
		last = -10**9
		thump_len = int(0.12*SR/args.speed**0.5)
		tt = np.arange(thump_len)/SR
		body = np.sin(2*np.pi*(95*pitch)*tt)*np.exp(-tt/0.035) + 0.5*band_noise(thump_len, 200, 1500, rng)*np.exp(-tt/0.015)
		for h in hits:
			if h - last < int(0.18*SR/args.speed):
				continue
			last = h
			a = 0.35*min(2.0, ds[h]/(thresh + 1e-9))**0.7
			seg = slice(h, min(n, h + thump_len))
			sig[seg] += a*body[:seg.stop - seg.start]
		sig += 0.03*band_noise(n, 90, 400, rng)  # blower drone
		# position relative to the camera
		pos = np.array([run.x, run.y, 0.5*(run.height + run.inlet)])
		rel = pos[None, :] - cam
		fwd = tgt - cam; fwd /= np.linalg.norm(fwd, axis=1, keepdims=True)
		right_v = np.cross(fwd, [0, 0, 1]); right_v /= (np.linalg.norm(right_v, axis=1, keepdims=True) + 1e-9)
		d = np.linalg.norm(rel, axis=1)
		pan = np.clip(np.sum(rel*right_v, axis=1)/(d + 1e-9), -1, 1)
		att = np.clip(ref_d/np.maximum(d, 0.3), 0, 2.0)
		pan_s = np.interp(frame_f, fr_s, pan); att_s = np.interp(frame_f, fr_s, att)
		theta = (pan_s + 1)*np.pi/4
		left += sig*att_s*np.cos(theta); right += sig*att_s*np.sin(theta)

	if wind > 0:
		gust = 0.6 + 0.4*np.interp(t_audio, np.linspace(0, t_audio[-1] + 1e-9, 12), rng.uniform(0, 1, 12))
		w = band_noise(n, 30, 600, rng)*gust*wind*0.25
		left += w; right += np.roll(w, int(0.013*SR))

	mix = np.stack([left, right], axis=1)*gain
	peak = np.max(np.abs(mix)) + 1e-9
	if peak > 0.89:
		mix *= 0.89/peak  # leave headroom; set the final level in the editor
	# 20 ms fades at the ends to avoid clicks
	fade = int(0.02*SR); ramp = np.linspace(0, 1, fade)[:, None]
	mix[:fade] *= ramp; mix[-fade:] *= ramp[::-1]
	wav_path.parent.mkdir(parents=True, exist_ok=True)
	with wave.open(str(wav_path), 'wb') as w:
		w.setnchannels(2); w.setsampwidth(2); w.setframerate(SR)
		w.writeframes((mix*32767).astype('<i2').tobytes())
	print(f'[audio_from_runs] {len(runs)} dancer(s), {n/SR:.2f} s ({frames} frames at {args.fps} fps), '
		f'camera {cam_mode} -> {wav_path}')


if __name__ == '__main__':
	main()
