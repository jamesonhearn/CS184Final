# Air dancer: results so far (snapshot 2026-12-03)

Summary of the data collected for the final report. Small result files are copied into `paper_data/results/`
(the full run folders stay in `out/`, which is not committed). Run definitions: `paper_data/README.md`, `run.sh`,
`run_extra.sh`, `run_gaps.sh`. Single runs unless stated; settling times near the regime boundary are sensitive to
small changes. Labels: [Inference] = reasoned from the results, not isolated by a dedicated test.

## 1. Real dancer vs model (main result)

Real: `demo.mp4`, LookOurWay Original 5.5 ft dancer on a 5.5 in blower, one 19.9 s clip, every frame segmented
(`results/demo_fold_cycles.csv`). Model: 10 ft profile scaled x0.55, head vent 60 %, wall shear, 3 % blower noise;
blower curve ESTIMATED by Froude scaling (not published). Fold = top height < 0.85 of upright, recovered > 0.95.

| | Folds after 3.5 s | Fold interval (median) | Lowest top | Lowest to upright | Upright between folds |
|---|---|---|---|---|---|
| Real 5.5 ft | 7 | 2.54 s | 0.65 | 0.53 s | 0.67 s |
| Model 115 Pa (run stopped at 9.9 s) | 4 | 1.8 s | 0.56 | 0.40 s | 0.70 s |
| Model 85 Pa | 4 | 2.3 s | 0.45 | 0.55 s | 1.8 s |
| Model 160 Pa | 0 (stands) | | | | |
| Model 115 Pa, fabric x0.55 (Froude-similar) | 0 (stands) | | | | |

Figures: `results/real_vs_5p5ft_model.png`, `results/real_vs_model_top_height.png`. [Inference] Fabric weight
relative to blower pressure is the control parameter. Seeds 2 and 3 and a full-length seed-1 run are in progress
(`run_gaps.sh seeds55`).

## 2. Coupling ladder (what the air network buys)

Same model, simpler air: full (64-band network, implicit) / sealed (bands sealed in the cloth step) / lumped (one
band, momentum loads on) / uniform (one band, momentum off).

Cros 2.9 cm tube, growth rate of the tip oscillation (> 0 grows):

| Rung | ~14 m/s | ~18 m/s |
|---|---|---|
| full | 2.43 /s | 5.48 /s |
| sealed | 2.22 /s | 5.26 /s |
| lumped, same blower (exit 16.2 / 20.8 m/s) | 0.75 /s | 1.92 /s |
| lumped, matched exit speed (14.0 / 18.0 m/s) | -0.08 /s (stable) | 1.26 /s |
| uniform | no oscillation | no oscillation |

10 ft (head 60 %, 210 Pa, no collar, 40 deg start): only the full coupling gives repeated folds (max lean 40 deg,
6 excursions > 15 deg); sealed, lumped and uniform all recover from the start and stand.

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

- Unit tests: 82 in `test_air_chain.py`. Structural checks on the Cros film (`results/structural-report.json`):
  strip stretch matches E t = 450 N/m (strain 0.0005-0.002, error < 0.2 %), Poisson 0.300; bending energy error
  10 / 5 / 2.5 % at 10 / 20 / 40 intervals (first order).
- Low-rank (Woodbury) vs dense gas solve, sealed bands, 18 m/s, 0.33 s: identical vertices (0.0 m difference),
  band pressures within 6e-11 Pa (`results/extra-summary.json`, `solve_agreement`).
- Performance (Cros 2.9 cm, 14 m/s, upright, 4 threads): 76 / 79 / 85 s per simulated second at 12 columns with
  32 / 64 / 96 bands; 130 s at 16 and 196 s at 20 columns; 4.3-4.8 Newton iterations per step. After a collapse,
  steps are 100-200x slower.

## 5. Cros et al. 2012 tubes (stress test)

- Onset: model 2.9 cm ~11.6 m/s = 0.35x measured (32.8 m/s); 2.2 cm below 0.6x; 1.5 cm between 0.6 and 0.8x. In
  the paper's dimensionless speed the model gives ~4.8 / < 7.4 / 7-9.5 against measured 13.5 / 12.3 / 11.8: closest
  for the thinnest tube; the measured near-constant value is not reproduced.
- Sequence matches the paper: smooth growing oscillation, then a kink. Ablations: turning load drives it (x0.5:
  stable), Coriolis stabilizes, wall suction is a consequence, wall shear halves early growth.
- Theory (8-mode Galerkin, Paidoussis vertical cantilever): at these tubes' gravity parameter beam theory has no
  upright state at all.
- NEW (stiffness check, `results/stiffness-summary.json`): the bare film tube, no air, no gravity, tip load, has
  bending stiffness 1.03-1.05x the paper's EI (42e-4 N m^2) and 1.01-1.02x pi r^3 E t, at 12, 16 and 20 columns,
  linear over 0.2-1 % tip deflection, beam-shaped (mid/tip within 0.003 of theory), no ovalization. The shell is not
  too stiff; the earlier "4-8.5x stiffer" inference from the buckling runs is withdrawn.
- NEW (no air, gravity only, 2 s): film x1 stands (top drop 1.2 mm), x2 sags 68 mm, x4 collapses: the same pattern as
  with ~3 m/s flow, so the air is not what holds it up. Beam theory with this EI buckles at 1x already
  (gamma 16.7 vs 7.84). [Inference] Either buckling grows too slowly to show in 2 s from a 0.3 mm start, or the shell
  resists self-weight better than a beam. Test: `run_gaps.sh buckle10` (10 s, and a 5 deg start).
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
is estimated; one real clip; single runs; runs slow sharply after a collapse.
