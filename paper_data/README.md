# Paper data

Configurations, run scripts and analysis for the results in the paper. Run everything from the
repository root after `bash tools/cipc-validation/build.sh`. Runs write to `out/` (not committed);
small result tables and figures are in `paper_data/results/`. Run scripts skip any run whose output
folder already exists, and most take a set name as their first argument (see each script's header
for the sets, thread counts and expected run times).

## Configurations

`paper_data/configs/` holds the air configurations used by the runs. They are generated, and can be
regenerated, by:

```bash
python3 paper_data/make_configs.py            # coupling ladder, energy, Cros, performance
python3 paper_data/make_extra_configs.py      # 5.5 ft dancer, matched ladder, stand-up (also writes the 5.5 ft profile)
python3 paper_data/make_ablation_configs.py   # single-factor ablation
python3 paper_data/make_gap_configs.py        # extra blower-noise seeds
```

## Paper results and the scripts behind them

| Result | Runs | Analysis | Output in `results/` |
|---|---|---|---|
| Coupling ladder (full, sealed, lumped, uniform) | `run.sh small`, `run.sh control10`, `run_extra.sh ladder` | `analyze.py`, `analyze_extra.py` | |
| Single-factor ablation (sealed bands, step control) | `run_ablation.sh all` | `analyze_extra.py` | `ablation.csv` |
| Energy corrections | `run.sh energy` | `analyze.py` | |
| Time-step checks | `run_extra.sh dtcheck`, `run_regime_dt.sh` | `analyze_extra.py` | `dt-check.csv`, `regime_dt_check.csv` |
| Fold or stand regimes, 10 ft dancer | 10 ft runs in `out/airchain/` | | `regime_map_10ft.csv`, `regime_map_10ft.png` |
| Comparison with a real dancer (fold timing) | `run_extra.sh small55`, `run_gaps.sh seeds55` | `video_folds.py` | `fold-stats.csv`, `demo_fold_cycles.csv`, `real_vs_5p5ft_model.png` |
| Crease climb speed | (existing runs) | `fold_rise.py` | `fold-rise.csv` |
| Cros film tube: growth rates | `cros_isolation/run.sh` | `make_cros_growth_figure.py` | `cros_growth.png` |
| Cros film tube: stand-up and diameters | `run.sh small`, `run_extra.sh standup` | `analyze.py` | |
| Cros film tube: swing frequency | `run_cros_freq.sh` | | `cros_frequency.csv` |
| Rigid-pipe theory for the Cros tubes | | `theory_onset.py` | `cros-theory.csv` |
| Film-tube bending stiffness | `run_gaps.sh stiffness` | `stiffness_check.py` | |
| Low-rank vs dense gas solve | `run_extra.sh lowrank` | `analyze_extra.py` | |
| Performance | `run.sh perf` (one run at a time on an idle machine) | `analyze.py` | |

The real-dancer clip used by `video_folds.py` is not included. Some figures (the regime map, the
real-vs-model comparison, the method overview) were drawn from these tables in separate analysis
notebooks that are not part of this repository.
