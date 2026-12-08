# Simulating Air Dancers

Source code for **Simulating Air Dancers: Through-Flow Fabric Tubes in Barrier-Based Contact**
(CS184/284A final project, UC Berkeley, Fall 2026).

Jameson Hearn, Arian Namazi, Gregoire Serres, Weishu Zhang

[Webpage](https://jamesonhearn.github.io/cal-air-dancer/) ·
[Paper](paper/main.pdf) ·
[Video](https://drive.google.com/file/d/1jfBB4tB7-5eY0bX4pyngL_HTiLbDODri/view?usp=sharing) ·
[Slides](https://docs.google.com/presentation/d/1PfySML9kk-xfcD4JztbBGLIsn-lBCDaL/edit?usp=sharing)

The fabric tube is simulated with [C-IPC](https://github.com/ipc-sim/Codim-IPC) (barrier contact,
implicit Euler). The air inside is a network of 80 bands (60 in the torso, 10 per arm) joined by
throats measured from the deformed fabric. Each band's pressure enters C-IPC's Newton solve as a gas
energy, with flow between bands linearized into the same step. The method is described in
[docs/MODEL.md](docs/MODEL.md) and in the paper.

## Installation (Ubuntu or WSL)

```bash
sudo apt-get update
sudo apt-get install build-essential cmake ninja-build python3-dev python3-venv python3-pip \
    zlib1g-dev libboost-dev libeigen3-dev freeglut3-dev libgmp-dev
bash tools/cipc-validation/build.sh
```

`build.sh` clones Codim-IPC at a fixed commit into `out/cipc/upstream`, applies this project's
patches (gas bands, fabric membrane, build fixes for Python 3.12 and GCC 13), and builds the C-IPC
Python module and the `cipc_air` geometry module into the virtual environment `out/cipc/venv`.
The first build fetches dependencies and takes several minutes. Upstream flags require a CPU with
AVX2/FMA. For a faster linear solver, install `libsuitesparse-dev` and run
`CIPC_LINEAR_SOLVER=CHOLMOD bash tools/cipc-validation/build.sh`.

Check the build:

```bash
out/cipc/venv/bin/python -c "import sys; sys.path.insert(0, 'out/cipc/upstream/build'); import JGSL; print('ok')"
```

## Run an example

The 5.5 ft dancer from the paper and video (85 Pa blower, 12 s simulated; several hours on 4 threads):

```bash
python3 paper_data/make_extra_configs.py      # writes paper_data/configs/extra-*.json
OMP_NUM_THREADS=4 out/cipc/venv/bin/python tools/cipc-validation/tube.py \
    --upstream out/cipc/upstream \
    --profile tools/cipc-validation/profiles/air-dancer-5p5ft-coated-nylon-arms-head60-mu010.json \
    --air-chain-config paper_data/configs/extra-5p5ft-85pa-shear-fan3.json \
    --output out/airchain/example --columns 20 --frames 360 --arms \
    --initial-bend-degrees 40 --membrane-stiffness 20000 --dt 0.00151515151515 --surface-density 0.052
```

Use a new output folder for each run. To view a run:

- `python3 tools/cipc-validation/visualize.py out/airchain/example` writes `playback.html`, a
  standalone mesh player.
- `out/cipc/venv/bin/python tools/cipc-validation/render_air_chain.py out/airchain/example out.gif`
  renders the tube colored by band pressure, with time series.
- `tools/video/` renders runs in Blender (see its README).

## Reproduce the paper's results

The scripts in [paper_data/](paper_data/README.md) write the run configurations, launch the runs
and summarize them. The Cros et al. (2012) film-tube comparison is in `cros_isolation/`.

## Tests

```bash
python3 tools/cipc-validation/test_air_chain.py            # air network, no C-IPC needed
python3 tools/cipc-validation/test_reference.py            # profiles and command line, no C-IPC needed
(cd air_model && cmake -S . -B build && cmake --build build && ctest --test-dir build)
```

## Repository layout

| Path | Contents |
|---|---|
| `tools/cipc-validation/` | Simulation driver (`tube.py`), air network (`air_chain.py`, `air_chain_adapter.py`), outside-air loads, arm geometry, C-IPC patches (`patch_cipc_gas.py`, `cipc_gas_bands/`), profiles and air configurations, tests |
| `air_model/` | C++ single-chamber air model and tube-geometry library, with Python bindings (`cipc_air`) |
| `paper_data/` | Configurations, run scripts, analysis scripts and result tables for the paper |
| `cros_isolation/` | Cros film-tube runs and analysis |
| `tools/video/` | Blender rendering of recorded runs |
| `paper/` | LaTeX source of the report (`main.tex`) and SIGGRAPH-format variants |
| `docs/` | Model description |

## Acknowledgments

Built on [Codim-IPC](https://github.com/ipc-sim/Codim-IPC) (Li, Kaufman and Jiang, *Codimensional
Incremental Potential Contact*, ACM Transactions on Graphics, SIGGRAPH 2021). Codim-IPC is
not included in this repository; `build.sh` downloads it.
