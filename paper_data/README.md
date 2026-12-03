# Paper-data runs (2026-12-03)

Data for the priorities in `history/06-positioning.md` (Claude project "AirDancer"). Each block below says what
is measured, how, and what the result table reports. Run from the repo root; outputs go to `out/paper_data/`.

```bash
bash paper_data/run.sh configs      # writes paper_data/configs/*.json
nohup bash paper_data/run.sh small     > out/paper_data-small.log 2>&1 &     # 15 Cros runs, 2 threads each
nohup bash paper_data/run.sh control10 > out/paper_data-control10.log 2>&1 & # 3 x 10 ft, 8 s, 4 threads each
nohup bash paper_data/run.sh energy    > out/paper_data-energy.log 2>&1 &    # 5 x 10 ft, 3 s, 4 threads each
bash paper_data/run.sh perf         # timing: 5 runs one after another, nothing else running
out/cipc/venv/bin/python paper_data/analyze.py   # all tables + out/paper_data/summary.json
```

## 1. Coupling ladder (uniform-pressure control)

Question: what does the through-flow network buy over a uniform-pressure inflatable, with everything else equal?

Rungs (same fabric, contact, fan curve, outlets, outside air, wall shear, pre-flow):
- full: 64 torso bands (+10 per arm), network volume response implicit in the cloth step (the model).
- sealed: same bands, each band's air sealed during the cloth step, network replayed after the step.
- lumped: one torso band (+1 per arm), network, momentum loads on (turning only at inlet, shoulders, outlets).
- uniform: one torso band (+1 per arm), momentum loads off: the uniform-pressure baseline.

The native single-chamber adapter (`--air-config`) is not used: it has no arms and no outside air, so it would not
be a matched control.

Measures:
- Cros 2.9 cm, blower held at ~14 and ~18 m/s, 1 s: growth rate of the tip oscillation (/s), collapse time.
  "full" = the existing `out/cros_isolation/c029-hold{14,18}-film` runs.
- 10 ft, head 60 %, 210 Pa, no collar, 40 deg start, 8 s: maximum lean, number of excursions past 15 deg, time it
  settles (lean < 3 deg for good), late base pressure. "full" = `12in-lw-210pa-head60-b40-k20000-nocol-shear-10s`.

## 2. Energy-consistency before/after (contribution 1)

Question: what does each correction prevent? Case: 10 ft, head 85 %, 210 Pa, wall shear, pre-flow, 3 s from a 40 deg
start (head 85 % is where the energy problems were found).

| Variant | Switch | Correction undone |
|---|---|---|
| corrected | none | - |
| jetspeed | `momentum_flux.face_speed = "jet"` | F-20: turning load on throat jet speed |
| nofeedback | `momentum_flux.energy_feedback = false` | F-21: momentum work not charged to the blower |
| velocitycarry | `outside_air.added_mass_carry = "velocity"` | F-22: added-mass restart |
| allold | all three | - |

Table: summed momentum work, Coriolis work, pressure work, gravity work, fan input, added-mass injection, drag loss
(J); peak fabric kinetic energy; maximum lean.

## 3. Cros diameters

Question: does the model follow the paper's trend across diameters (Fig. 3; text values 20.9 / 27.7 / 32.8 m/s at
L = 0.95 m for 1.5 / 2.2 / 2.9 cm)?

Runs: 1.5 and 2.2 cm, blower held at 0.6, 0.8, 1.0 x the measured onset, 1 s; film membrane (default for these
profiles), wall shear, pre-flow. Table: exit speed, growth rate, collapse, and whether the tube stood.

Caveat found while setting this up [Inference]: if the model's onset is ~0.35 x measured, as at 2.9 cm, the 1.5 and
2.2 cm tubes would be unstable from the lowest speed at which they stand at all (base pressure must exceed the tube's
weight pressure: ~206 Pa at 1.5 cm, ~12.3 m/s; ~141 Pa at 2.2 cm, ~11.2 m/s). So the comparable quantity is the growth
rate at fixed fractions of the measured onset, not an onset speed; an onset can only be bracketed where the tube
stands below it. The 0.6 x runs sit close to the stand-up limit (1.5 cm: 229 Pa base vs 206 Pa weight pressure).

## 4. Stand-up threshold (second validation number)

Cros et al. (APS DFD 2012) report that the tube stands once the base pressure reaches the tube's weight pressure.
Runs: 2.9 cm (weight pressure ~107 Pa), blower held at ~9, 10, 11 m/s. Table: base pressure, whether the tube stood
(top kept within 10 % of its starting height), drop of the top.

## 5. Performance

Cros 2.9 cm at 14 m/s, 1 s, run one at a time (timings are meaningless with other jobs running): 12 / 16 / 20 columns
at 64 bands, and 32 / 96 bands at 12 columns. Table: vertices, bands, wall time, wall time per simulated second,
Newton iterations per step. The 10 ft cost (minutes per frame upright vs folding) can be read from existing run folders
(shell file times, `counter.txt`).

## Not set up here (not yet well defined)

- Fixed-resistance control (from the proposal): needs a definition (throat conductances frozen at rest areas?) and a
  code switch; not available.
- Video-timing comparison (cycle 2.5-3 s; kink 0.4H -> 0.8H in ~0.5 s): needs a crease tracker on both the video
  and the meshes.
- Controlled pinch/reopen test with pressure and flow traces; low-rank vs full-solve agreement test.
