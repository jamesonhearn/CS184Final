"""Fold timing of a real air dancer from video (blue dancer on a plain background), and of model runs.

Video: every frame is segmented (blue > red + 40 and blue > green + 30, at 540 px); the blower is the dark region in
the bottom fifth. Top height = highest dancer pixel above the blower, divided by its 95th percentile, smoothed over
3 frames. Model runs: torso height (highest minus lowest torso vertex) / its 95th percentile after the start
transient. Fold = top height below 0.85; recovered = back above 0.95.

Run from the repo root:
    python3 paper_data/video_folds.py demo.mp4                      # real clip (needs ffmpeg on PATH)
    python3 paper_data/video_folds.py out/airchain/<run> [...]      # model runs
Writes paper_data/results/demo_fold_cycles.csv for a video.
"""
import csv
import glob
import json
import os
import re
import subprocess
import sys
import numpy as np


def video_series(path, size=540):
    p = subprocess.Popen(['ffmpeg', '-loglevel', 'error', '-i', path, '-vf', f'scale={size}:{size}', '-f', 'rawvideo',
                          '-pix_fmt', 'rgb24', '-'], stdout=subprocess.PIPE)
    fps = 30000 / 1001
    tops, base = [], None
    while True:
        buf = p.stdout.read(size * size * 3)
        if len(buf) < size * size * 3:
            break
        f = np.frombuffer(buf, np.uint8).reshape(size, size, 3).astype(np.int16)
        blue = (f[..., 2] > f[..., 0] + 40) & (f[..., 2] > f[..., 1] + 30)
        if base is None:
            dy = np.nonzero(f.sum(axis=2) < 150)[0]
            base = dy[dy > size * 0.8].min()
        tops.append(base - np.nonzero(blue)[0].min())
    p.wait()
    t = np.arange(len(tops)) / fps
    h = np.array(tops, dtype=float)
    h = np.convolve(h / np.percentile(h[15:], 95), np.ones(3) / 3, mode='same')
    return t, h


def model_series(run, every=3):
    m = json.load(open(os.path.join(run, 'metadata.json')))
    torso = (m.get('geometry') or {}).get('arms', {}).get('torso_vertex_count')
    fs = sorted(glob.glob(os.path.join(run, 'shell*.obj')), key=lambda s: int(re.findall(r'\d+', os.path.basename(s))[0]))
    t, h = [], []
    for f in fs[::every]:
        v = np.array([[float(a) for a in l.split()[1:4]] for l in open(f) if l.startswith('v ')])
        v = v[:torso] if torso else v
        t.append(int(re.findall(r'\d+', os.path.basename(f))[0]) * m.get('frame_dt_s', 1 / 30))
        h.append(v[:, 1].max() - v[:, 1].min())
    return np.array(t), np.array(h)


def folds(t, h, start):
    hn = h / np.percentile(h[t > start], 95)
    ev, i = [], int(np.searchsorted(t, start))
    while i < len(t):
        if hn[i] < 0.85:
            j = i
            while j < len(t) and hn[j] < 0.95:
                j += 1
            k = i + int(np.argmin(hn[i:j]))
            ev.append({'drop_s': round(float(t[i]), 2), 'lowest_s': round(float(t[k]), 2), 'lowest_top': round(float(hn[k]), 2),
                       'recovered_s': round(float(t[j]), 2) if j < len(t) else None,
                       'lowest_to_upright_s': round(float(t[j] - t[k]), 2) if j < len(t) else None})
            i = j
        i += 1
    return ev


if __name__ == '__main__':
    for arg in sys.argv[1:]:
        if os.path.isdir(arg):
            t, h = model_series(arg)
            ev = folds(t, h, 3.5)
        else:
            t, h = video_series(arg)
            ev = folds(t, h, 1.5)
            os.makedirs('paper_data/results', exist_ok=True)
            with open('paper_data/results/demo_fold_cycles.csv', 'w', newline='') as f:
                w = csv.DictWriter(f, fieldnames=list(ev[0]))
                w.writeheader()
                w.writerows(ev)
        on = [e['drop_s'] for e in ev]
        rec = [e['lowest_to_upright_s'] for e in ev if e['lowest_to_upright_s'] is not None]
        print(f'{arg}: {len(ev)} folds at {on}; interval median {np.median(np.diff(on)) if len(on) > 1 else None}; '
              f'lowest median {np.median([e["lowest_top"] for e in ev]) if ev else None}; recovery median {np.median(rec) if rec else None}')
