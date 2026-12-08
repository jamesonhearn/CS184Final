# Air dancer simulation: status (2026-12-02)

Coupled C-IPC cloth + 1D air network ("air chain") model of a 10 ft LookOurWay-style air
dancer with arms on a 12 in blower, plus a recreation of the Cros et al. (2012) small-tube
experiment used to check the model against measurements. Details of every change are in
`AIR-CHAIN.md`; this file summarises what was investigated, what changed, what is still open,
and how to look at the results.

Labels: [Inference] = reasoned from results but not isolated by a dedicated test;
[Unverified] = value or claim not checked against a source.

## 1. Changes in this round (all Python; no C++ rebuild)

| Area | Change | Where |
|---|---|---|
| Base mounting | `--base-collar-height H`: rigid band of torso rings above the inlet (rounded to mesh rows); initial bend starts above it | `tube.py` |
| Blower start | `fan_ramp_s`, `fan_speed_start`, `fan_ramp_shape`: speed ramp with fan affinity laws Q(p; n) = n Q(p/n^2) | `air_chain.py` |
| Blower start | `preflow_s`: air runs through the held figure until steady before t = 0 (removes the start-up surge) | `air_chain_adapter.py` |
| Wall loads | `wall_flow_loads.wall_shear`: Darcy friction traction on the walls (missing before; in pipe theory it supplies the wall tension that offsets the internal pressure's push on a bent wall) | `air_chain_adapter.py` |
| Wall loads | `wall_flow_loads.static_pressure`: walls feel p - 1/2 rho U^2 instead of the band (plenum) pressure. EXPERIMENTAL, not usable yet (collapses the small tube) | `air_chain_adapter.py` |
| Diagnostics | `momentum_flux.centrifugal_scale`: multiplier on the turning load, for sensitivity tests only | `air_chain.py`, adapter |
| Material | Default membrane Neo-Hookean for polymer-film (Cros) profiles; tension field stays for woven fabric | `tube.py` |
| Blower | `fan_noise_rms`, `fan_noise_time_s`, `fan_noise_seed`: seeded blower flow fluctuation (pure function of time) | `air_chain.py` |
| Tests | fan ramp, pre-flow, wall shear, fan noise (82 tests) | `test_air_chain.py` |
| Harness | `cros_isolation/`: held-speed Cros tests, `run.sh set1..set6`, `analyze.py` (growth rate, threshold estimate), `watch.py` (stops a run after a collapse), `head_offset.py` (10 ft head position) | repo root |
| Configs | `air-chain-cros-*.json`, `air-chain-12in-lookourway-arms-2100cfm-{158,210,280}pa-shear*.json` (+ `-fan3`, `-fan6`); profiles `...-head25-mu010.json`, `...-head60-mu030.json` | `tools/cipc-validation/` |

## 2. Cros et al. 2012 recreation (2.9 cm x 0.95 m film tube)

Paper: plastic film 0.1 mm, 0.083 kg/m2, E = 4.5 MPa; open top; onset of oscillation measured
at 32.8 m/s for this tube. Blower curve not reported (assumed quadratic, 2500 Pa shutoff).

Investigation (held blower speeds; growth rate of the tip oscillation):

| Test | Result |
|---|---|
| Wall suction off | identical onset and collapse: suction is a consequence, not the cause |
| Turning (momentum) load off / x0.5 / x0.25 | stable: the turning load drives the instability |
| Coriolis term off | collapses sooner: a real stabiliser, as in theory |
| Base collar 2-4 cm, 16 columns | little change (mesh converged for growth) |
| Fabric damping (friction-like) | freezes tiny disturbances but not a 10 deg bend: not a real stabiliser |
| Viscous film damping | little effect |
| Wall shear | halves growth at 14 m/s; threshold ~5 -> ~11 m/s |
| Membrane able to carry compression (film) | removes premature creasing of bent tubes; smooth swings |

Final model (film membrane + wall shear + pre-flow): threshold ~11.6 m/s = 0.35 x measured;
period ~0.7-0.8 s; smooth growing oscillation that ends in a kink at higher speeds, the sequence
the paper describes. In the paper's nondimensional speed: model ~4.8, rigid-pipe theory <= 4
(per the paper), experiment ~13.5 (calculated from the paper's Table 1) [Inference]. The model
sits at classical theory and shares its ~3x gap to the experiment, which the paper leaves
unexplained. Part may be the speed definition (pitot at the exit centreline reads 15-25 % above
the mean speed in turbulent pipe flow) [Unverified].

## 3. 10 ft dancer

| Finding | Evidence |
|---|---|
| Without a collar the figure pivots about the inlet ring; 158/210 Pa sway for the whole run | head offset swings 1.4-1.6 m for 8-10 s |
| A 4-6 in rigid collar (or 280 Pa) gives recovery through one or two folds, then upright and still | from ~2-3 s to the end of the run |
| 210 Pa, no collar, with wall shear: bursts (folds ~1.8, 3.2, 4.2, 6.0 s), then settles upright at ~9.4 s | closest to real behaviour so far |
| Blower fluctuation 3 % / 6 % does not re-trigger a settled figure | settles at ~9.6 s / ~6 s and stays |
| Fabric damping 0.30 and contact friction 0.3 settle sooner; head opening 64 % sways for the whole run | 12 s runs |

Regime map: the model has two end states, still upright or perpetual sway. Pressure, base
stiffness, head size, damping and friction choose between them; transient bursts appear only
near the boundary. Real dancers keep bursting.

Buckling margin check (settled 210 Pa run): fabric ~0.19 kg (1.9 N); torso pressure 126-132 Pa,
~5x the 26 Pa needed to hold the fabric up. Inflated-tube estimates [Inference]: the base starts
to wrinkle at ~14 deg of lean and collapses at ~29 deg, consistent with the observed 10-15 deg
lean before real folds. So the figure's resistance to buckling looks right; what is missing is
something that keeps tipping the settled figure to ~14 deg.

## 4. Known limitations of the coupling

- Throat areas and flow coefficients are lagged one step (forecast from the previous step);
  only the band-volume response of the air network is implicit in the cloth solve, and it is
  symmetrised. Step control rejects steps whose air/cloth pressure mismatch exceeds 250 Pa.
  Inactive in the threshold and settled-upright runs (mismatch ~0); active in ~15-20 % of
  steps during folds.
- Band air volumes are closed with flat ring caps; in deep folds a band's volume can go to
  zero or negative and is floored. Fold-level detail (crease timing, pressure spikes) is
  qualitative.
- After a collapse the solver slows sharply (folded layers in contact, trapped-air spikes),
  most at the small Cros scale.

## 5. Open items

1. What re-triggers folds in a settled figure. Running (2026-12-02), 12 s at 210 Pa, no
   collar, wall shear, 3 % blower fluctuation, one change each:
   - fabric damping 0 (the friction-like damping may lock small motions);
   - open arm ends (the model's arms stand still; real arms flail);
   - fabric 78 g/m2 (coating, seams, hems);
   - half time step (numerical damping);
   - patent proportions (head 25 %, open arms 0.56 D).
2. Real-product proportions: head opening, arm size and end opening, true fan curve.
3. Asymmetries the model lacks: seams, curved rest shape, blower swirl [Speculation].
4. Static wall pressure correction (experimental).
5. Fully consistent fold-time coupling: iterate each step until throats match (Python only,
   ~half a day) [Inference].

## 6. How to view results

Run folders are in `out/airchain/` (10 ft) and `out/cros_isolation/` (Cros); each holds
`shell<N>.obj` frames, `coupling.jsonl` (per-step air records), `metadata.json`, and a `.log`.

```bash
# GIF of a run
out/cipc/venv/bin/python tools/cipc-validation/render_air_chain.py out/airchain/<run> out/airchain/<run>.gif --fps 15

# 10 ft head position over time (cm off axis every 0.2 s; ~12 = upright, 50-160 = folds)
python3 cros_isolation/head_offset.py out/airchain/12in-lw-210pa-nocol-shear-*-12s

# Cros table: onset, collapse, growth rate, threshold estimates; writes summary.csv, tips.png
out/cipc/venv/bin/python cros_isolation/analyze.py

# Frames written per run (a finished 12 s run has 360)
for d in out/airchain/*-12s; do echo "$d $(( $(ls $d/shell*.obj | wc -l) - 1 ))"; done
```

Key runs:
- Cros final model: `out/cros_isolation/c029-hold{12,14,18,22}-film`, `c029-hold12-film-bend10`.
- 10 ft regimes: `12in-lw-210pa-head60-b40-k20000-8s` (no collar, sways),
  `...-col6in-8s` (collar, stands), `12in-lw-210pa-head60-b40-k20000-nocol-shear-10s` (bursts,
  then settles), `12in-lw-210pa-nocol-shear-fan3-*-12s` (fluctuation and variable tests).

Full findings register: Claude project "AirDancer", `history/03-findings.md`;
Cros details: `claude/cros-2012-recreation-spec.md`.
