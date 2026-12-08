# Air dancer: results so far (snapshot 2026-12-03, updated late 12-03)

Summary of the data collected for the final report. Small result files are copied into `paper_data/results/`
(the full run folders stay in `out/`, which is not committed). Run definitions: `paper_data/README.md`, `run.sh`,
`run_extra.sh`, `run_gaps.sh`. Single runs unless stated; settling times near the regime boundary are sensitive to
small changes. Labels: [Inference] = reasoned from the results, not isolated by a dedicated test.

Result files (all in `paper_data/results/`):

| File | Holds | Made by |
|---|---|---|
| `fold-stats.csv` | Fold timing for 49 runs and the real clip (same detector everywhere) | Claude Science analysis, method in `video_folds.py` |
| `demo_fold_cycles.csv` | Each fold of the real 5.5 ft dancer in `demo.mp4` | `video_folds.py demo.mp4` |
| `cros-theory.csv` | Rigid-pipe theory for the three Cros tubes | `theory_onset.py` |
| `dt-check.csv` | dt vs dt/2 energy ledger and solver effort (10 ft, 210 Pa) | Claude Science analysis of `coupling.jsonl`, `counter.txt`; wall times from file times |
| `paper-data-summary.json`, `extra-summary.json` | Coupling ladder, energy, diameters, stand-up, perf, buckling, solver agreement, matched ladder | `analyze.py`, `analyze_extra.py` |
| `stiffness-summary.json`, `structural-report.json` | Static stiffness and strip checks of the film tube | `stiffness_check.py` |
| `regime_map_10ft.csv/.png` | 27 existing 10 ft runs classified | Claude Science analysis |
| `real_vs_5p5ft_model.png`, `real_vs_model_top_height.png`, `lam_runs_lean_height.png` | Figures (methods in each figure's cell) | Claude Science analysis |
| `cros-isolation-summary.csv`, `cros-isolation-tips.png` | Cros held-speed isolation sets | `cros_isolation/analyze.py` |

## 1. Real dancer vs model (main result)

Real: `demo.mp4`, LookOurWay Original 5.5 ft dancer on a 5.5 in blower, one 19.9 s clip, every frame segmented
(`results/demo_fold_cycles.csv`). Model: 10 ft profile scaled x0.55, head vent 60 %, wall shear, 3 % blower noise;
blower curve ESTIMATED by Froude scaling (not published). Fold = top height < 0.85 of upright, recovered > 0.95.
All model runs below at dt 1/330 s (the Froude-scaled equivalent of the 10 ft default).

| | Folds after 3.5 s | Fold interval (median) | Lowest top | Lowest to upright | Upright between folds |
|---|---|---|---|---|---|
| Real 5.5 ft | 7 | 2.54 s | 0.65 | 0.53 s | 0.67 s |
| Model 85 Pa, seed 1 | 4 (to 12 s) | 2.3 s | 0.45 | 0.55 s | 1.8 s |
| Model 85 Pa, seed 2 | 4 (to 12 s) | 2.2 s | 0.46 | 0.50 s | 0.8 s |
| Model 115 Pa, seed 1 (stopped at 9.9 s) | 4 | 1.8 s | 0.56 | 0.40 s | 0.70 s |
| Model 115 Pa, seed 3 | 6 (to 12 s) | 1.8 s | 0.56 | 0.50 s | 0.50 s |
| Model 115 Pa, seed 2 | 2, then upright for the last 9 s of 15 s | | | | |
| Model 160 Pa | 0 (stands) | | | | |
| Model 115 Pa, fabric x0.55 (Froude-similar) | 0 (stands) | | | | |

Figures: `results/real_vs_5p5ft_model.png`, `results/real_vs_model_top_height.png`. [Inference] Fabric weight
relative to blower pressure is the control parameter. The clip is one realisation of a chaotic motion in a calm
studio, not the only valid behaviour: real dancers also fold many times without pause or stand for seconds after a
single fold (team observation of other footage, not measured). Compare kinds of behaviour and time scales, not
individual runs; the seed spread at 115 Pa (steady folding vs one long upright spell) is consistent with that
variability rather than a mismatch. 85 Pa folds steadily with both seeds tried; 115 Pa with two of
three. Confirmed at dt/2 (1/660 s): 85 Pa and 115 Pa keep folding with the same cadence; see section 8.

## 2. Coupling ladder (what the air network buys)

Same model, simpler air: full (60 torso + 2 x 10 arm bands, implicit) / sealed (bands sealed in the cloth step) / lumped (one
band, momentum loads on) / uniform (one band, momentum off).

Cros 2.9 cm tube, growth rate of the tip oscillation (> 0 grows):

| Rung | ~14 m/s | ~18 m/s |
|---|---|---|
| full | 2.43 /s | 5.48 /s |
| sealed | 2.22 /s | 5.26 /s |
| lumped, same blower (exit 16.2 / 20.8 m/s) | 0.75 /s | 1.92 /s |
| lumped, matched exit speed (14.0 / 18.0 m/s) | -0.08 /s (stable) | 1.26 /s |
| uniform | no oscillation | no oscillation |

10 ft (head 60 %, 210 Pa, no collar, 40 deg start), at dt 1/240: only the full coupling gives repeated folds (max lean 41 deg,
5-6 excursions > 15 deg); sealed, lumped and uniform all recover from the start and stand.
**Correction (2026-12-04):** this 10 ft difference is time-step error. At dt 1/480 and 1/960 the full network also recovers
and stands (max lean after 1 s: 24 and 17 deg; one excursion, the start; section 8). The sealed 10 ft config also dropped
blower noise and step control. So the 10 ft rung does not show an effect of in-step coupling; `run_ablation.sh` tests it
one factor at a time at dt/2.

## 3. Energy-consistent momentum coupling (before/after)

10 ft, head 85 %, 210 Pa, 3 s from 40 deg:

| Variant | Added-mass injection | Peak fabric KE | Max lean |
|---|---|---|---|
| corrected | -5.8 J | 1.69 J | 28.6 deg |
| turning on jet speed (old) | -6.9 J | 2.26 J | 35.4 deg |
| no blower feedback (old) | -5.6 J | 1.85 J | 31.2 deg |
| added-mass velocity restart (old) | +29.7 J | 2.65 J | 37.1 deg |
| all old | +48.8 J | 3.61 J | 47.7 deg |

## 4. Verification

- Unit tests: 83 in `test_air_chain.py` (all pass, 2026-12-04). Structural checks on the Cros film (`results/structural-report.json`):
  strip stretch matches E t = 450 N/m (strain 0.0005-0.002, error < 0.2 %), Poisson 0.300; bending energy error
  10 / 5 / 2.5 % at 10 / 20 / 40 intervals (first order).
- Low-rank (Woodbury) vs dense gas solve, sealed bands, 18 m/s, 0.33 s: identical vertices (0.0 m difference),
  band pressures within 6e-11 Pa (`results/extra-summary.json`, `solve_agreement`).
- Performance (Cros 2.9 cm, 14 m/s, upright, 4 threads): 76 / 79 / 85 s per simulated second at 12 columns with
  32 / 64 / 96 bands; 130 s at 16 and 196 s at 20 columns; 4.3-4.8 Newton iterations per step. After a collapse,
  steps are 100-200x slower. 10 ft at dt 1/240 s: median 15 Newton iterations per step; at 1/480 s: 6 (wall time
  101 vs 106 min for 12 s). 5.5 ft at 1/660 s: ~17 per step, ~50 s per frame.

## 5. Cros et al. 2012 tubes (stress test)

- Onset: model 2.9 cm ~11.6 m/s = 0.35x measured (32.8 m/s); 2.2 cm below 0.6x; 1.5 cm between 0.6 and 0.8x. In
  the paper's dimensionless speed the model gives ~4.8 / < 7.4 / 7-9.5 against measured 13.5 / 12.3 / 11.8: closest
  for the thinnest tube; the measured near-constant value is not reproduced.
- Sequence matches the paper: smooth growing oscillation, then a kink. Ablations: turning load drives it (x0.5:
  stable), Coriolis stabilizes, wall suction is a consequence, wall shear halves early growth.
- Theory (`results/cros-theory.csv`, `theory_onset.py`; 8-mode Galerkin, Paidoussis vertical cantilever, checked
  against the exact self-weight buckling value, converged at 6/8/10 modes): flutter boundary u = 4.14 / 4.24 / 4.33
  at gamma 0 for the three tubes, and no upright state at all at their gravity parameter for L = 0.95 m
  (gamma -57.8 / -24.8 / -16.7).
- Stiffness check (`results/stiffness-summary.json`): the bare film tube, no air, no gravity, tip load, has
  bending stiffness 1.03-1.05x the paper's EI (42e-4 N m^2) and 1.01-1.02x pi r^3 E t, at 12, 16 and 20 columns,
  linear over 0.2-1 % tip deflection, beam-shaped (mid/tip within 0.003 of theory), no ovalization. The shell is not
  too stiff; the earlier "4-8.5x stiffer" inference from the buckling runs is withdrawn.
- Buckling, 2 s (gravity, ~3 m/s flow): x2 film stands with 72-76 mm tip drift at 12, 16 and 20 columns alike; x4
  falls at all three. No air, gravity only: x1 stands (top drop 1.2 mm, tip 47 mm), x2 sags 68 mm (tip 278 mm), x4
  collapses. Beam theory with this EI buckles at 1x already (gamma 16.7 vs 7.84). [Inference] Either buckling grows
  too slowly to show in 2 s from a 0.3 mm start (theory e-folding ~0.34 s at u = 0, so the 47 mm drift may be that
  growth), or the shell resists self-weight better than a beam. Test: `run_gaps.sh buckle10` (10 s, and a 5 deg
  start).
- Model tube stands below the weight pressure (paper: stands at the weight pressure).

## 6. 10 ft figure

- Regime map, 27 runs (`results/regime_map_10ft.csv`, `.png`): low pressure / weak base sways continuously; higher
  pressure or a base collar recovers and stands; transient bursts near the boundary (head vent 62 % bursts then
  stands, 63 % sways).
- Sustained sway folds every 1.9-2.8 s (run medians), against 3.4 s for the real clip scaled to 10 ft.
- Heavier fabric (0.13-0.149 kg/m2) gives occasional lean-fold-snap cycles 4-7 s apart after an upright spell,
  seed-dependent, surviving the full turning load (`results/lam_runs_lean_height.png`).
- Noise (to 6 %), lateral jet wander (to 8 deg) do not keep a settled figure folding.

## 7. Known limitations

Throat areas and momentum loads are staggered per step (only the volume-pressure response is implicit); band
volumes go negative in deep folds (min -0.29 of rest); ~40 % of dissipation is numerical; the 5.5 ft blower curve
is estimated; one real clip (a single realisation of a chaotic motion, so it bounds time scales, not the range of
behaviour); single runs or few seeds; runs slow sharply after a collapse; results depend on the time
step at the default dt (section 8).

## 8. Time-step convergence (`results/dt-check.csv`)

10 ft, 210 Pa, no collar (same case at three steps):

| dt | Folds after the start transient | Momentum work 0-8 s | Newton iterations (median / max) | Rejected steps | Wall time |
|---|---|---|---|---|---|
| 1/240 s | 1 (top 0.63), settles at ~8.6 s by lean | +21.3 J | 15 / 246 | 24 | 101 min |
| 1/480 s | 0 | +2.2 J | 6 / 37 | 0 | 106 min |
| 1/960 s (8 s) | 0 | | | | |

dt/2 and dt/4 agree, so dt/2 is converged for this case; the default dt adds motion. [Inference] The turning and
Coriolis loads are applied explicitly (one step late), which can feed energy at folds in proportion to dt.
Half step on the folding cases (fold detector as in section 1):

| Run | dt | Folds after 3.5 s | Interval | Lowest top | Lowest to upright | Upright between folds |
|---|---|---|---|---|---|---|
| 5.5 ft 85 Pa | 1/330 s | 4 (to 12 s) | 2.3 s | 0.45 | 0.55 s | 1.8 s |
| 5.5 ft 85 Pa | 1/660 s | 4 (to 10.6 s) | 2.1 s | 0.47 | 0.55 s | 0.6 s |
| 5.5 ft 115 Pa | 1/330 s | 4 (to 9.9 s) | 1.8 s | 0.56 | 0.40 s | 0.70 s |
| 5.5 ft 115 Pa | 1/660 s | 4 (to 9.7 s) | 1.8 s | 0.58 | 0.40 s | 0.50 s |
| 10 ft head 63 % | 1/240 s | 3 (to 12 s) | 2.3 s | 0.76 | 0.4 s | 1.7 s |
| 10 ft head 63 % | 1/480 s | 3 (to 12 s) | 2.2 s | 0.81 | 0.3 s | 1.65 s |

The repeated folding of the 5.5 ft dancer and the 10 ft sustained sway survive the half step with the same cadence
(folds slightly shallower at 10 ft), so the real-dancer comparison holds at a converged step. The 210 Pa case above,
which sits near the regime boundary, is the one where the default step adds motion.

Cros 2.9 cm film tube at half step (2026-12-04; `out/cros_isolation/c029-hold{14,18}-film-dthalf`, 1 s each):

| Held speed | Growth at 1/240 s | Growth at 1/480 s | Peak tip offset |
|---|---|---|---|
| 14 m/s | 2.62 /s | 2.70 /s | 3.2 vs 3.4 mm |
| 18 m/s | 5.59 /s | 5.57 /s | 27.2 vs 34.7 mm (last frame, kink starting) |

The tip traces agree frame by frame until the kink. The flutter growth, and so the 0.35x onset, does not come from
step error. The default step is adequate for the Cros results.

## 9. Data sufficiency for the report (2026-12-03)

| Report element | Data | Status |
|---|---|---|
| Method + verification | Unit tests, strip and stiffness checks, solver agreement, perf table | Complete |
| Energy consistency (C2) | Before/after table; argument drafted (framework doc) | Complete for the course |
| Coupling necessity (C3) | Ladder at both scales, matched speed | Complete |
| Cros validation (C4) | Onset, sequence, ablations, convergence, diameters, theory table, stiffness | Complete; stand-up and buckling-length questions open (`buckle10`) |
| Real-dancer comparison (C5) | Clip timing, 5.5 ft runs, seeds, dt/2 check | Complete; confirmed at dt/2 |
| Regime map | 27 runs | Complete at default dt (dt caveat applies) |
| Time-step convergence | 10 ft 210 Pa at dt, dt/2, dt/4; 5.5 ft 85/115 Pa and 10 ft head 63 % at dt/2 | Complete for the cases reported |
| Repeatability | Seeds for 5.5 ft (85 x2, 115 x3), 10 ft weight (x2) | Adequate for the course; single runs elsewhere |

## 10. Fold climb speed (`results/fold-rise.csv`, `fold_rise.py`; 2026-12-04, no new runs)

Comparison target: Castillo Flores & Cros 2009 (doi:10.1088/1742-6596/166/1/012017). On a 39 cm, 4 cm film tube after a collapse, the fold climbed at a roughly constant 1.5 m/s with 18.8 m/s air. They estimated the speed from 0.5 rho v^2 = weight per area of the membrane that shuts the tube, which gives 1.2 m/s for their tube.

Model: the crease is the torso throat whose area ratio is smallest, when that ratio is below 0.5; the climb speed is the slope of rest height against time.

| Runs | Climbs | Climb speed | / base air speed | Weight-pressure estimate |
|---|---|---|---|---|
| 5.5 ft 85 Pa (seed 1, seed 2, dt/2) | 4 + 7 + 4 | 1.56-1.81 m/s (medians 1.64-1.69) | 0.34-0.36 | 0.92 m/s |
| 5.5 ft 115 Pa (4 seeds/runs, dt/2) | 4+2+1+8+3 | 1.86-2.11 m/s (medians 1.97-2.06) | 0.34-0.36 | 0.92 m/s |
| 10 ft lam08 30 s | 1 | 2.21 m/s | 0.27 | 1.46 m/s |
| 10 ft head63 (dt, dt/2) | 0 (no crease below 0.5 area) | - | - | - |

- The crease climbs at a near-constant speed from about 0.3-0.6 to 0.85 of the height. The speed is the same across seeds and at dt/2, and rises with blower pressure.
- Same order as the experiment (1.5 m/s). The model is about 2x the weight-pressure estimate; the experiment was 1.25x its estimate. The two tubes differ greatly in size and in the ratio of air speed to weight pressure (0.35 vs 0.08 of air speed), so this is an order-of-magnitude consistency check, not a match.
- The ablation's sealed arm (`run_ablation.sh`) should show whether the climb speed depends on the in-step cross-band response.

## 11. Single-factor coupling ablation (`results/ablation.csv`, `run_ablation.sh`; 2026-12-04)

Half step. Each arm changes one setting from A: A full network; B step control off; C bands sealed during the step,
blower noise kept. Step control is inactive for sealed bands, so B vs C isolates the in-step cross-band response.
Fold detector as in section 1 (top below 0.85 of upright after 3.5 s).

| Case | A: full | B: step control off | C: sealed |
|---|---|---|---|
| 5.5 ft, 85 Pa | 5 folds to 10.8 s, every 2.1 s, lowest 0.44-0.52, back up in 0.53 s, crease climbs 1.69 m/s | 5 folds to 12 s, every 2.1 s, lowest 0.42-0.52, 0.52 s, 1.71 m/s | never folds; top stays at 1.00; no crease |
| 10 ft, head 63 % | 3 folds (4.8, 6.9, 9.2 s), lowest 0.81, 0.33 s | 4 folds (4.8, 7.2, 9.4, 11.7 s), lowest 0.83-0.85, 0.30 s | never folds; top stays at 1.00 |

- **B vs A.** Step control has no meaningful effect: the top-height traces differ by 0.035-0.039 rms (max 0.11-0.12) after 3.5 s. In A, step control rejected only 4 steps (5.5 ft) and 23 steps (10 ft) in 12 s.
- **C vs B.** Sealing the bands removes the folding entirely in both cases. With the network, a band's resistance to a volume change within the step is 0.2-4 % of its sealed value (`gas_network.self_stiffness_vs_sealed`). [Inference] A crease must push air out of the bands it collapses, which sealed bands resist at nearly atmospheric stiffness. This fits sealing barely changing the Cros flutter growth (section 2), which bends the tube without collapsing its section.
- **Cost.** Sealed runs used about a quarter of the Newton iterations (23.7k vs 98.8k at 10 ft; 28.1k vs 125.8k at 5.5 ft). Wall time was about a third, measured with four runs sharing the machine.

## 12. Cros swing frequency before the kink (`results/cros_frequency.csv`, `run_cros_freq.sh`; 2026-12-04)

Comparison target: De La Rosa Zambrano & Cros 2013 (doi:10.1007/978-3-642-27723-8_47). Same film, 2.3 and 3 cm tubes. They measured the growing swing just above onset as Omega = sqrt((m_f+m_t)/EI) * omega * L^2: of the order of Paidoussis's 14-16 (beta < 0.3), rising with air speed and falling as |gamma| = (m_f+m_t) L^3 g / EI grows.

Model: 2.9 cm film tube, 3 s at the default step (it matches half step, section 8).
- Frequency: from the zero crossings of the signed tip swing after 0.3 s (FFT peak as a check).
- Growth: from the swing peaks.

| Tube | Speed | gamma | Swing | Frequency | Omega | Growth |
|---|---|---|---|---|---|---|
| 0.95 m | 12 m/s | 16.7 | grows | 1.37 Hz | 11.0 | +0.49 /s |
| 0.95 m | 13 m/s | 16.7 | grows | 1.47 Hz | 11.8 | +1.30 /s |
| 0.95 m | 14 m/s | 16.7 | grows (to 250 mm) | 1.45 Hz | 11.6 | +3.05 /s |
| 0.80 m | 14 m/s | 10.0 | decays | 2.13 Hz | 12.1 | -0.34 /s |
| 0.65 m | 14 m/s | 5.4 | decays fast, 0.4 mm | - | - | -2.14 /s |

- Omega 11-12 is the same order as the 14-16 that theory gives and the experiment matched, about 20 % lower.
- Omega rises with speed (12 to 13 m/s) and as the tube shortens (|gamma| 16.7 to 10.0), the trends De La Rosa Zambrano & Cros report.
- Caveats:
  - The 0.80 m point is a decaying swing below its own onset, while they measured above onset.
  - Only two lengths give a frequency; the 0.65 m swing dies before one full period.
  - The 14 m/s FFT peak (1.11 Hz) is pulled low by the large late swing; the zero-crossing value is used.
- Shorter tubes are more stable at the same speed (0.80 m and 0.65 m decay at 14 m/s while 0.95 m grows), as beam theory predicts for smaller |gamma|.

## 13. Regime-map boundary at half step (`results/regime_dt_check.csv`, `run_regime_dt.sh`; 2026-12-05)

10 ft dancer, 12 s, dt 1/480 s against the default 1/240 s. Same recipe otherwise.
- Classification: sustained if the lean in the last 2 s exceeds 15 deg; else "bursts, then stands" if there were 2 or more excursions past 15 deg; else "recovers and stands".

| Case | 1/240 s | 1/480 s |
|---|---|---|
| 210 Pa, head 60 %, 3 % noise (section 8) | bursts, then stands | recovers and stands |
| 210 Pa, head 60 %, 6 % noise | bursts, then stands (settled 5.3 s) | recovers and stands (settled 2.9 s) |
| 210 Pa, head 62 %, 6 % noise | bursts, then stands (settled 7.0 s) | **sustained folding** (10 excursions, 5 folds, lean 37 deg in the last 2 s) |
| 210 Pa, head 64 %, 3 % noise | sustained folding | sustained folding |
| 158 Pa, head 60 %, 3 % noise, current model | (older 158 Pa runs lacked shear and noise) | sustained folding |

- At the converged step no run bursts and then stands. That outcome was step error, and it resolves either way: to standing at a 60 % vent, to sustained folding at 62 %.
- So the stand/fold boundary in head vent at 210 Pa sits between 60 and 62 % at half step, against "62-63 %" at the default step.
- Low pressure (158 Pa) keeps the current model folding.
- Each case is one noise realisation, and the boundary is where seed-to-seed variation is largest (compare the 5.5 ft seeds in section 1). Treat the 60-62 % placement as one sample, not a sharp threshold.
- The regime-map figure (`results/regime_map_10ft.png`) is still drawn from default-step runs. Its "bursts, then stands" points should be read as boundary cases.
