# Video renders (Blender)

Two steps: pack a run into a small cache with plain Python, then render it in Blender.

```bash
# 1. Cache (numpy only; ~5 s per run). Reads shell<N>.obj, metadata.json (face_bands), coupling.jsonl.
python3 tools/video/bake_run.py out/airchain/5p5ft-85pa-sd052-dthalf-12s        out/video/full.npz
python3 tools/video/bake_run.py out/airchain/5p5ft-85pa-sd052-dthalf-sealed-12s out/video/sealed.npz

# 2. Render (Blender 4.2+; on Windows use the full path to blender.exe)
blender -b --python tools/video/render_dancer.py -- out/video/full.npz --style pressure --still 5.4 --out out/video/test.png
```

`render_dancer.py -- --help` style flags (all after `--`):

| Flag | Meaning |
|---|---|
| `a.npz b.npz ...` | one dancer per cache, left to right |
| `--style pressure / studio / match` | fabric colored by slice pressure on a dark stage / solid color on a light backdrop / flat background, square, front view |
| `--start --end` | simulated time window (s) |
| `--speed 0.33` | slow motion (positions are interpolated between saved frames) |
| `--offset 0.4 --offset 0` | per-run time shift, to line up folds between runs or with demo.mp4 |
| `--camera low / front / orbit`, `--orbit-deg`, `--zoom` | camera |
| `--motion-blur`, `--transparent`, `--samples`, `--res 1920x1080`, `--engine eevee/cycles` | render options |
| `--pmin --pmax` | pressure range of the color ramp (default 1st-99th percentile; printed, put it on the legend) |
| `--fabric-color --bg-color` | hex colors (match style: pick them from demo.mp4) |
| `--still T --out file.png` | one frame at simulated time T |
| `--out dir/frame_` | PNG frame sequence; assemble with `ffmpeg -framerate 30 -i dir/frame_%04d.png -pix_fmt yuv420p clip.mp4` |
| `--save scene.blend` | save the scene too |
| `--mirror`, `--azimuth DEG`, `--no-orient` | each dancer is turned so its main sway in the shot runs across the screen (the setup is axisymmetric, so only the viewpoint changes); mirror or add a turn on top |

To frame a shot by hand, open it in the UI (the animation plays because the script installs a frame handler):
`blender --python tools/video/render_dancer.py -- out/video/full.npz --style studio`.
A saved .blend alone does not animate; re-run the script to get the handler back.

## Car lot, peel back, bloopers, sound (added 12-04 evening)

- `--style carlot`: generic car lot (sky, asphalt, parking stripes, simple cars, pennants, "BIG SALE" banner,
  showroom), one fabric color per dancer (`--colors` to override), dancers along the frontage (`--layout lot`).
- `--camera pandown` (sky down to the row), `pushin` (wide to a close-up of `--focus k`), `pullout` (close-up out to a
  high wide view); `--move` sets the fraction of the shot the move takes; `--frame N` renders one frame of the shot.
- Lot to stage: render the same push-in twice, `--style carlot` and `--style pressure --layout lot --solo k` (same
  caches, offsets, focus and window), then crossfade (render_shots.ps1 makes `10_11_lot_to_stage.mp4`). The lot,
  sky and other dancers dissolve while the demo dancer stays solid. (`--transition A,B` does the fade inside Blender
  instead, but Eevee's dithered transparency is grainy mid-fade.)
- Pressure colors: light = low, dark = high (reversed inferno), on the dark stage. Legends: `out/video/legend_0-75Pa.png`
  (white text) and `legend_0-75Pa_dark.png` (dark text).
- `--camera reveal --focus k`: starts close on dancer k and pulls back to the low view of the whole row (shot 02).
- `pressure_panel.py`: transparent data-panel frames (pressure map over time with a cursor, plus the current pressure
  profile, base to head) timed to a shot; same --start/--end/--speed as the render. Overlay with ffmpeg
  (`overlay=40:(H-h)/2`); render_shots.ps1 does it for 03 and 04 when the panel folders exist (`<shot>_data.mp4`).
- Sound generation (`audio_from_runs.py`) is no longer used.
- Air overlays (shots 18-20; need a cache baked with the current bake_run.py, which adds flows, throat areas, outlet
  flows, turning/Coriolis forces, dynamic pressure, band volumes and the ring geometry):
  `--color-by speed` (air speed from the dynamic pressure), `--rings N` (every Nth torso throat, colored by open area),
  `--jets` (cones at the head and arm openings, length from exit speed), `--forces [--force-every N]` (turning force
  orange, Coriolis cyan, common scale printed), `--cutaway` (camera-facing fabric hidden, follows the tube),
  `--discs [--disc-every N]` (cross-section of torso slices, pressure colored), `--cam-height F` (orbit/low camera
  height as a fraction of the dancer). Keys: `out/video/legend_speed.png`, `key_rings_jets.png`, `key_forces.png`.
- Progression lineup (shot 17): `--style gallery --camera track`, runs in order; per run `--clip-start T` (run time it
  starts from) and `--label 'Nov 14\nfirst textile tube'` (placard; `\n` = new line). The camera passes one dancer
  every `--track-dt` s (default 1.6); each starts playing `--track-lead` s (1.2) before the camera is centred on it and
  holds its first/last frame before/after. `--track-hold S` adds S seconds at the end, stopped on the last dancer and
  slowly moving in on it. `--track-step F` makes the camera stop-and-go: it stands still on each dancer for F x
  track-dt (shot 17: 0.6 x 2.1 = 1.26 s) and eases to the next one in between (0 = constant glide). `--labels
  placard|screen|both`: placards in the scene, a caption fixed in the lower left of the frame (no box, thin dark
  outline) that fades out and the next one in as the camera passes between dancers (`--caption-fade S`, default
  0.35 s each way), or both. Shot 17: steady glide + screen captions. render_shots.ps1 renders it without motion blur.
  Caches in `out/video/prog/`.
- `pressure_panel.py` filters one-frame spikes out of the profile (median over 5 frames x 3 slices, then a 3-frame
  average); the pressure map stays raw. `--raw-profile` turns the filter off.
- `render_packet_failure.py`: blooper scene of the original packet solver (CS184Final/out/cipc/
  elastic-geometry-comparison-1s-v1): the tube plays its 0.19 s, then the interior gas mesh fades in and the camera
  closes on the tetrahedron that would have inverted (red).
- `bake_run.py` now also reads older runs (grid tubes without face_bands, packet-solver runs; no band pressures there,
  so use `--style studio`). `--no-ground` hides the floor for Cros tubes that hang below their base.

## Render all shots at once

```powershell
.\tools\video\render_shots.ps1 -Blender "C:\Program Files\Blender Foundation\Blender 5.0\blender.exe"          # all 8 shots
.\tools\video\render_shots.ps1 -Blender ... -Draft -Only 01,02                                                   # quick check
```

Frames go to `out\video\shots\<shot>\`; with ffmpeg on PATH each shot also becomes `out\video\shots\<shot>.mp4`, plus
`01_split_real_vs_sim.mp4` (demo.mp4 13.9-19.6 s next to the render; model folds at 5.53 / 7.57 / 9.60 s land within
~0.1 s of demo folds at 14.91 / 16.82 / 18.92 s). Pressure legend for shots 02-04: `out/video/legend_0-75Pa.png`
(transparent PNG; the render's color ramp is applied in Blender's color space, so shades differ slightly).
Render one shot at a time: two Blender processes at once crashed in testing on a CPU-only machine.

## Shots for the video (older notes) (storyboard: Claude project "AirDancer", `claude/video-storyboard-2026-12-04.md`)

| Shot | Command sketch |
|---|---|
| Real vs sim split screen | `full.npz --style match --start <fold-0.5s> --offset ...` next to demo.mp4 in the editor |
| Sealed vs full network | `full.npz sealed.npz --style pressure --start 4.2 --end 6.4 --speed 0.5` |
| Hero fold (slow motion) | `full.npz --style pressure --camera orbit --start 4.3 --end 6.0 --speed 0.33 --motion-blur` |
| Beauty / end card | `full.npz --style studio --camera orbit --start 3 --end 9` |

Fold times in `5p5ft-85pa-sd052-dthalf-12s` (paper_data/results/ablation.csv): 3.5, 4.43, 6.57, 8.7, 10.73 s.

Notes
- Coordinates: OBJ y-up -> Blender z-up ((x, y, z) -> (x, -z, y)); floor z = 0. The blower box is a stand-in sized to
  the inlet ring and the solver's 0.45 m inlet height (a real unit is ~0.15 m).
- Colors are per band (64 torso slices + arm slices), so the slices show as stripes; that is intentional.
- Collapsed bands can show artefact pressures (findings F-13); the percentile ramp keeps them from dominating.
- Render speed: Eevee on a desktop GPU is typically well under a second per 1080p frame [Unverified on this machine];
  CPU-only software rendering took ~5 s per 960x540 frame in testing.

## Separate shot scripts (not in render_shots.ps1)

- `render_bullet_long.ps1`: `21_bullet_time_long`, 10 s bullet time of one fold (5.2-6.2 s at 0.1x) + data panel.
- `render_energy_lineup.ps1`: `22_energy_lineup`, static shot of the energy-bug set (fixed, each bug undone, all
  undone; F-66) with placards; also writes `out/video/gifs/22_energy_lineup.gif`. Uses two options added for it:
  `--front-height F` (front camera lens height as a fraction of the dancer height) and `--placard-scale S`; gallery
  style is now lit when the camera is not `track`.
- GIFs for slides: `out/video/gifs/` (15 fps, 960 px wide; 01 at 1200 px; `09_lot_pandown_small.gif` 12 fps 720 px).
- `render_extra_lineups.ps1`: `23_coupling_ladder` (Cros 2.9 cm tube at 18 m/s, four air models), `24_seed_lineup`
  (5.5 ft, 115 Pa, three seeds), `25_cros_speed` (Cros tube at 12 / 14 / 18 m/s); `-Only` picks shots. The Cros
  shots use `--exaggerate 5` (sideways motion x5, said in the `--note` text). Other options added for these:
  `--note TEXT` (fixed top-left text), `--placard-gap M` (placard distance in front of each dancer).
  Cros caches: `out/video/cros/` (bake_run.py of the runs in out/cros_isolation and out/paper_data). Charts: `out/video/charts/`.
