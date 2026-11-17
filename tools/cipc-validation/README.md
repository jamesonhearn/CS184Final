# C-IPC team setup and validation guide

C-IPC provides fabric mechanics and contact through a WSL/Python driver.
This guide covers building, generating tube geometry, running simulations,
and viewing recorded results. See the [design guide](../../docs/CIPC-DESIGN.md)
for planned airflow/coupling modules, ownership, and integration checks.

## Product-scale geometry

Profiles `profiles/ten-foot-open.json` and `profiles/ten-foot-restricted.json`
use documented nominal 3.048 m height and 0.3048 m diameter (10 ft by 12 in).
The restricted tube uses a 0.25 outlet-area ratio (0.1524 m outlet diameter)
and a horizontal fabric annulus, 0.0762 m wide radially. The annulus is a
deformable fabric surface. Its junction has no added seam
reinforcement or prescribed rest crease.

Generate geometry without C-IPC execution:
`wsl -d Ubuntu -- python3 tools/cipc-validation/tube.py --upstream out/cipc/upstream --output out/cipc/geometry-open --profile tools/cipc-validation/profiles/ten-foot-open.json --geometry-only`
Use the restricted profile and a fresh output directory to generate that geometry.
Then run `wsl -d Ubuntu -- python3 tools/cipc-validation/visualize.py out/cipc/geometry-open`.
Open the resulting `playback.html`.

To run physics, pass the same `--profile` to the existing simulation command
without `--geometry-only`.
At 20 by 60, each profile has 1200 vertices, 2360 outward-wound triangles and
exactly two open boundary loops. The nominal circumference is 0.957557 m;
polygon circumference is 0.953624 m. Restricted
outlet polygon area is exactly one quarter of base polygon area.

## Build (WSL Ubuntu)

Prerequisites: build-essential, cmake, ninja-build, python3-dev, python3-venv,
python3-pip, zlib1g-dev, libboost-dev, libeigen3-dev, freeglut3-dev, libgmp-dev.
Install prerequisites in Ubuntu using `sudo apt-get update` followed by
`sudo apt-get install build-essential cmake ninja-build python3-dev python3-venv python3-pip zlib1g-dev libboost-dev libeigen3-dev freeglut3-dev libgmp-dev`.
Run the following in an Ubuntu/WSL terminal, after `cd` to your own checkout:

```bash
bash tools/cipc-validation/build.sh
ROOT="$PWD"
PY="$ROOT/out/cipc/venv/bin/python"
UPSTREAM="$ROOT/out/cipc/upstream"
"$PY" -c "import sys; sys.path.insert(0, 'out/cipc/upstream/build'); import JGSL; print('C-IPC import OK')"
```

Use a supported CMake 3.x installation for the upstream project (Ubuntu
24.04's CMake was used locally). First builds fetch dependencies and may take minutes.

The upstream CMake hardcodes Linux compiler paths. This workflow uses the Eigen
linear solver instead of the optional CHOLMOD dependency. Python 3.12 requires
pybind11 2.13.6 instead of the upstream bundled 2.4 development version. The
property-tree Python binding also needs a compatibility trait/ownership patch.
The build script applies these patches to the ignored checkout.
The bundled meta library also needs a qualified alias reference for GCC 13.
Kokkos and other upstream transitive dependencies are fetched during configure.
AVX2/FMA CPU support is required by upstream flags. Record resolved package and
dependency revisions for shared releases, including `numpy`, `meshio`, and
`taichi`. Keep upstream patches in the build workflow.

## Run

### Cloth configuration

The default mode is `--mode strain-limited`:

- Surface density: 0.083 kg/m^2.
- Effective thickness: 0.2 mm.
- Membrane Young's modulus: 30 kPa.
- Bending multiplier: 10, applied to the 3 MPa reference material.
- Extension barrier coefficient: 1e3.
- Upper stretch limit: 1.06, configurable with `--extension-limit`.
- Compression: unrestricted by the strain barrier.

Material calibration is part of the [measurement plan](../../docs/CIPC-DESIGN.md#7-material-setup-and-measurements).
The configuration follows upstream `Projects/FEMShell/11_membrane_locking.py`.
See the [C-IPC paper](https://ipc-sim.github.io/C-IPC/file/paper_small.pdf)
and [supplement, Section 2](https://ipc-sim.github.io/C-IPC/file/supp.pdf).

The default geometry is 20 by 60, with zero hinge rest curvature, a
fixed base cuff and fixed floor. A smooth centerline bend is applied after
reference initialization. Use a fresh output directory for each run.

### Run a simulation

In the same WSL terminal, with `ROOT`, `PY` and `UPSTREAM` set as above:

```bash
RUN="$ROOT/out/cipc/team-cloth-run"
OMP_NUM_THREADS=2 OMP_PROC_BIND=false "$PY" tools/cipc-validation/tube.py \
  --upstream "$UPSTREAM" --output "$RUN" --frames 2 --mode strain-limited
"$PY" tools/cipc-validation/visualize.py "$RUN"
```

The command above runs a two-frame setup check. Use `--frames 60` with a fresh
output directory for two simulated seconds.

For product-scale geometry, append
`--profile tools/cipc-validation/profiles/ten-foot-open.json` or the restricted
profile to the simulation command.

For geometry-only generation (no JGSL import required):

```bash
python3 tools/cipc-validation/tube.py --upstream out/cipc/upstream \
  --output out/cipc/team-open-geometry --geometry-only \
  --profile tools/cipc-validation/profiles/ten-foot-open.json
python3 tools/cipc-validation/visualize.py out/cipc/team-open-geometry
```

Supply `--upstream` for geometry-only commands; building the backend is optional
for this operation.

## Visualize

Run `python3 tools/cipc-validation/visualize.py <output-directory>` from the
checkout in WSL. Open `<output-directory>/playback.html` in a Windows browser.

The generated HTML is standalone and works offline. Use play/pause and the
timeline slider to navigate recorded simulated time; drag to orbit.

## Validation and run records

- Geometry checks cover outward winding, nondegenerate triangles, seam manifold
  connectivity and exactly two open boundary loops for profiled meshes.
- Check finite coordinates, fixed cuff/floor positions, extension, contact
  separation, and solver convergence.
- Record timestep, geometry, material parameters, backend revision, and
  compatibility patches in run metadata. Retain frames
  and logs locally; commit small configurations and result summaries, not builds.
- Check mesh and timestep refinement for reported results.
- Before pressure coupling, verify axial-force assembly, pressure derivatives,
  stretch distributions, and extension-barrier sensitivity.
- Before air coupling, establish a blower operating point, momentum budget,
  mass conservation, and air-update convergence.

## Troubleshooting

- `No module named JGSL`: check successful build, Python version, and the import
  command above. Windows Python cannot load the Linux `.so` module.
- Existing `shell*.obj`: choose a fresh output directory for each experiment.
- Prolonged zero-step DBC backtracking: check initialization for extension/contact
  feasibility.
- Slow computation: use recorded playback for interactive inspection.
