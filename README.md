# C-IPC team setup and validation guide

C-IPC provides fabric mechanics and contact through a WSL/Python driver.
This guide covers building, generating tube geometry, running simulations,
and viewing recorded results. See the [design guide](docs/CIPC-DESIGN.md)
for planned airflow/coupling modules, ownership, and integration checks.

## Repository layout

- `tools/cipc-validation/` - C-IPC build script, gas patch, air-chain driver, run profiles, tests
- `air_model/` - C++ air chamber and tube-geometry library with Python bindings (`cipc_air`)
- `paper_data/` - result harness and figures for the paper
- `cros_isolation/` - Cros film-tube comparison runs
- `tools/video/` - rendering scripts for clips
- `paper/` - LaTeX sources (`main.tex` is the submitted report)
- `docs/` - design notes and literature review

The CS184 HW4 cloth simulator this repo started from has been removed; see git history.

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

For the intended commercial-scale fabric surrogate and Cros 2012 plastic-film
benchmark, see [the reference model specifications](docs/AIR-DANCER-REFERENCE-MODELS.md).
The executable reference profiles define independent material mapping, sensitivity
cases, and acceptance checks without requiring new laboratory data. The fabric
v1 profiles are stiff elastic controls, not validated falling cloth. Use the
explicit v2 cloth model below for the woven-surrogate investigation.
The non-reference defaults below remain a legacy numerical baseline.

The default mode is `--mode strain-limited`:

- Surface density: 0.083 kg/m^2.
- Effective thickness: 0.2 mm.
- Membrane Young's modulus: 30 kPa.
- Bending multiplier: 10, applied to the initialized 30 kPa membrane material
  (equivalent to 0.1 times the 3 MPa reference modulus).
- Extension barrier coefficient: 1e3.
- Upper stretch limit: 1.06, configurable with `--extension-limit`.
- Compression: unrestricted by the strain barrier.

Material calibration is part of the [measurement plan](docs/CIPC-DESIGN.md#7-material-setup-and-measurements).
The configuration follows upstream `Projects/FEMShell/11_membrane_locking.py`.
See the [C-IPC paper](https://ipc-sim.github.io/C-IPC/file/paper_small.pdf)
and [supplement, Section 2](https://ipc-sim.github.io/C-IPC/file/supp.pdf).

The default geometry is 20 by 60, with zero hinge rest curvature, a
fixed base cuff and fixed floor. A smooth centerline bend is applied after
reference initialization. Use a fresh output directory for each run.

### Run a reference specimen

Named profiles are `fabric-10-open-v1.json`, `fabric-20-open-v1.json`, and
`cros-095-015-v1.json`, `cros-095-022-v1.json`, `cros-095-029-v1.json`,
`cros-095-040-v1.json`, all under `tools/cipc-validation/profiles`.
They select `--mode reference` automatically; using a legacy material mode with
one of these profiles is an error.

### Woven cloth surrogate (v2)

`fabric-10-woven-v2.json` and `fabric-20-woven-v2.json` select native,
fully coupled isotropic strain limiting, not a replacement solver or a
post-step projection. The C-IPC paper explains why large membrane stiffness
can lock a practical triangle mesh and why compliant elasticity plus
constitutive limiting is its cloth strategy.

The tensile template is the native **cotton** recipe, not measured nylon:
`C_base = 821000 * 0.000318 * 0.1 = 26.1078 N/m`, `nu = 0.243`,
upper principal stretch `1.0608`, activation `1.0`, and initial surface
barrier coefficient `0.318 N/m`. Mass `0.083 kg/m^2`, bending `1e-6 N m`,
and contact thickness `0.0001 m` remain separate surrogate assumptions.
The full response includes both base elasticity and barrier energy; the
base coefficient alone is not the material's tensile stiffness.

Native barrier energy is volume-weighted: `kappa_s * A * t_native`.
Near its bound, native adaptation changes `kappa_s`. Keeping only
`kappa_s * t_ref` initially constant did **not** preserve the adaptive
surface response. Cloth now uses the fixed source volume normalization
`t_native = 0.000318 m`; density, modulus and hinge multiplier are remapped
to preserve surface mass, base elasticity and bending. Contact thickness is
still independent. Metadata records actual native values and observed
accepted-step barrier adaptation.

Start with a bounded coarse demonstration, not a convergence claim:

```bash
OMP_NUM_THREADS=2 OMP_PROC_BIND=false timeout 480s out/cipc/venv/bin/python \
  tools/cipc-validation/tube.py --upstream out/cipc/upstream \
  --profile tools/cipc-validation/profiles/fabric-10-woven-v2.json \
  --output out/cipc/my-woven-drop --columns 8 --rows 25 \
  --dt 0.008333333333333333 --frames 60
out/cipc/venv/bin/python tools/cipc-validation/visualize.py out/cipc/my-woven-drop
```

Cloth v2 defaults to a floor at y=0, a fixed inlet at 0.45 m, and a smooth
one-degree initial bend. `--initial-bend-degrees 0` supplies an undisturbed
control. The bend changes initial position, not rest geometry, so it includes
elastic prestress. `--perturbation-amplitude` and the bend option are mutually
exclusive; elastic v1/film defaults retain their sinusoidal offset.

The source-like contact activation window is **1 mm**, not the physical
0.1 mm separation. It can add artificial standoff and must be refined for
contact-sensitive conclusions. The smaller initial window caused a bounded
full-tube solve to time out; it was not accepted as convergence evidence.

Predeclared sensitivities vary base compliance, barrier coefficient, upper
bound and bending separately. `--extension-limit` and
`--strain-barrier-surface-stiffness` apply only to declared cloth profiles.
The 0.01 membrane-factor control fell but lost about 25% of mesh area on an
8x25 grid. The source 0.1-factor case retained about 95% area and 98% mean
axial path length. This is a numerical-resolution comparison, not a fit
selected solely for attractive motion or proof of calibrated nylon.

Native anisotropic coupons were also audited. Rotating a coupon within the
native XZ plane exchanged directional responses; cyclic face ordering did
not. Explicit wrapped material coordinates have not been verified, so the
anisotropic model is not silently enabled for the tube.

### Elastic comparison specimens

In a WSL terminal at the repository root:

```bash
OMP_NUM_THREADS=2 OMP_PROC_BIND=false out/cipc/venv/bin/python \
  tools/cipc-validation/tube.py --upstream out/cipc/upstream \
  --profile tools/cipc-validation/profiles/fabric-10-open-v1.json \
  --output out/cipc/my-fabric-reference --frames 3 --floor
out/cipc/venv/bin/python tools/cipc-validation/visualize.py out/cipc/my-fabric-reference
```

Use a fresh output directory. Substitute a Cros profile for the film fixture.
Elastic v1/film cases default to no floor; `--floor` adds a fixed obstacle at y=0 and
raises the inlet loop to an assumed 0.45 m. The physical fabric mask excludes
the floor. Upstream needs an auxiliary positive obstacle mass diagonal for
factorization; this is not counted as physical fabric mass or given gravity.

Reference defaults are `dt=1/240 s`, 20 circumference vertices, and approximately
square wall elements. `--rows` counts vertex rings, so the automatic value is
`ceil(L * columns / (pi * D)) + 1`. Change resolution with `--columns`, `--rows`,
and `--dt`; accepted substep durations are passed to the native backend in
all modes, including legacy controls. Older legacy playback clocks did not
always equal native integrated time; regenerated comparisons correct that bug.
`--pn-tolerance` explicitly sets the native solver stopping tolerance, recorded
in metadata. The driver default remains `1e-4`; the upstream driver uses `1e-3`.
Changing it is a numerical accuracy/performance ablation, not a material change
or a proven displacement/velocity error bound. Compare contact timing and
dimensions before accepting a faster run.

Sensitivity overrides are `--surface-density` (kg/m^2), `--membrane-stiffness`
(N/m), `--bending-rigidity` (N m), `--poisson`, and `--contact-thickness` (m).
The film Poisson-ratio ablation recalculates homogeneous-plate bending unless an
explicit bending rigidity is supplied. Other parameters stay independent.
`--contact-activation` changes the numerical activation distance, not physical
thickness. Its reference default is one quarter of physical contact thickness;
the legacy default remains 0.001 m. Refine activation distance when reporting
contact-sensitive outcomes. `--perturbation-amplitude` is the centerline offset amplitude in tube
diameters, default 0.01; use zero for an undisturbed fixture.

`metadata.json` records the actual material mapping and geometry;
`diagnostics.json` records assembled physical fabric mass, frame stretches,
fixed-cuff errors, accepted time, and iteration count. Pin checks compare decoded
backend frames, whose OBJ precision limits detection. These are gravity-only
fixtures, not airflow, oscillation, or long-time collapse validation.

### Structural verification

Run the canonical reference suite with the built WSL interpreter:

```bash
OMP_NUM_THREADS=2 OMP_PROC_BIND=false \
CIPC_CHECK_REPORT=out/cipc/reference-structural-checks.json \
timeout 180s out/cipc/venv/bin/python -m unittest discover \
  -s tools/cipc-validation -p 'test_*.py' -v
```

A timeout is a failure, not a passing numerical result. No SciPy or new test
framework is required. For geometry/material parsing only, Windows Python can
run `python -m unittest discover -s tools/cipc-validation -p test_reference.py -v`.
The backend tests explicitly skip on Windows or when the Linux build is missing;
a skipped backend suite is not structural verification.

The backend suite checks both materials: actual assembled mass/gravity,
directional coupon extension and lateral contraction with no limiter, shear
energy, cylindrical bending energy/refinement, short-time gravity drape with
mesh/timestep refinement, and floor contact with fixed-obstacle exclusion.
Energy fixtures use a small accepted dynamic step and assert that the recorded
shape remains effectively fixed. They test actual solver energy rather than
merely restating the material conversion formula.

The structured-mesh bending check exposed a factor of three in the hinge
geometry weights relative to the naive plate mapping. The reference adapter
normalizes it and reaches less than 5% cylindrical energy error at 40 axial
intervals. Other triangulations and bend directions need separate validation.
These numerical checks do not calibrate nylon, prove long-time folded-tube
behavior, or validate flutter. Prescribed-pressure checks belong to the next
load-adapter step.

Local WSL verification passed 28 unittest tests, including active-barrier
energy/force checks, near-bound adaptive thickness independence, native frame
audits, free-bending compression, folded self-contact release with activation
refinement, and legacy/reference clock regressions. At 40 axial
intervals, cylindrical bending energy error is approximately 2.5% for both
materials. The finest gravity-drape timestep comparison is within 5%.
Contact activation refinement brings the final gap within 5% of the prescribed
physical midsurface separation; a large activation distance can add artificial
standoff even when nonpenetration passes.
Full-resolution 0.1 s tube runs are setup/early-gravity checks, not proof of
collapse/reopening or experimental agreement.

For recorded full-tube assessment:

```bash
out/cipc/venv/bin/python tools/cipc-validation/test_gravity.py \
  --run out/cipc/my-woven-drop --report out/cipc/my-woven-assessment.json
```

The checker measures fixed vertices, true duration, reference-area mass,
sampled triangle separation, principal stretches, area, axial/hoop paths,
grid shear and centerline turns. It distinguishes folding from straight
mesh shortening. A single falling clip remains `NEEDS_WORK` until separate
mesh and timestep comparisons pass. Add comparable `--run` entries for
refinement; contact-onset differences are normalized by total simulated duration
and included in the 5% screening, not ignored because final shapes agree.
Solver-tolerance changes are recorded as a separate comparison axis; a mesh or
timestep change combined with a tolerance change is not independent refinement.
`--control-run` records different constitutive controls without
pretending they are convergence comparisons. `--timed-out-run` records
incomplete duration explicitly. Nonzero exit status means unresolved work.
All these cases remain uncalibrated, gravity-only specimens.

The repaired 8x25 woven surrogate completed a true two-second gravity drop:
it folded and contacted the floor while retaining about 95% of surface area
and 98% of mean axial material-path length. Matched legacy-style and stiff
elastic controls also completed; the stiff control remained nearly upright.
This is a numerical cloth demonstration, not calibrated commercial nylon.
Coarse mesh/timestep endpoint differences were below 5%, but first-contact
timing differed by 0.13--0.23 s across meshes and 0.20 s across timesteps.
The aggregate assessment therefore remains `NEEDS_WORK`.

At 8x25 and `dt=1/240`, the upstream `1e-3` solver-tolerance ablation passed
recorded-frame integrity checks and matched first floor/self-contact times.
Selected descent/area/path differences from `1e-4` were below 3.5%.
This supports further bounded numerical tests, not changing the default
tolerance or claiming full mesh/timestep convergence. The standard 20x65
`1e-4` run timed out after recording 0.867 s; it is explicitly incomplete.

### Run a legacy simulation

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

## Links

- Project website: https://github.com/jamesonhearn/cal-air-dancer
- Project tracker: https://docs.google.com/spreadsheets/d/16swOlqnLD3CM8tx9wEIL4Tu8f_JfTMYe/edit?usp=sharing
