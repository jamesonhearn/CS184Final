# Material-only fabric checks

These scenes exercise fabric mechanics without a blower or pressure model.
Passing them demonstrates the stated numerical checks, not experimental
matching or blower-driven dancing.

## Build and run

## Buckling diagnostics

`compressed_strip_diagnostic` runs a flat 0.1 m by 0.5 m strip with 1% prescribed
endpoint shortening over one second, followed by one second of relaxation.
The initial transverse imperfection is 0.1 mm. Contact and gravity are disabled
to isolate mechanics. Material parameters match groundedTube; numerical checks
cover finite geometry, mass and prescribed endpoints, not measured buckling loads.

`highResolutionTube.json` uses wrappedTube's 20 by 60 resolution with groundedTube
material, ground and attachment settings. `observation_only: true` retains
numerical checks but does not require a prescribed collapse amount or calibrated
strain limits for acceptance. Both diagnostic CTests carry the
`mechanics_diagnostic` label.

Initial Release observations: strip deflection grew to 23.29 mm at two seconds.
The high-resolution tube's mean height fell 0.3191 m and maximum height was
1.0858 m after two seconds (coarse groundedTube previously fell only 0.229 mm).
The final high-resolution update was 0.503 mm against a 0.001 mm tolerance at
the 20-iteration cap: the motion is not a converged physical result. These
diagnostics completed with exit code 0; tube reset/replay error was zero, but
186 of 200 steps exceeded the update tolerance (maximum update 3.824 mm). These
observations contradict a general inability to buckle, but expose substantial
resolution/solver sensitivity. Material calibration and iteration/timestep
convergence are still required.

Launch the tube visually with
`.\out\build\x64-Release\clothsim.exe -f scene\verification\highResolutionTube.json -r .`.
Run diagnostics with `ctest --test-dir out/build/x64-Release -L mechanics_diagnostic --output-on-failure`.

## Standard regression suite

In a compiler-enabled shell, configure and run the canonical headless suite:

```powershell
cmake -S . -B out\build\headless -G Ninja -DBUILD_VIEWER=OFF -DCMAKE_BUILD_TYPE=Release
cmake --build out\build\headless
ctest --test-dir out\build\headless --output-on-failure
```

The suite contains six tests: three original tube regressions, grounded collapse,
surface contact, and fabric drape/worker verification. All six passed with exit
code 0; Debug and Release viewer builds also passed.

For the dimension-preserving grounded experiment:

```powershell
.\out\build\x64-Release\clothsim.exe -f scene\groundedTube.json -r .
.\out\build\headless\src\tube_verify.exe scene\groundedTube.json
```

The viewer starts paused:

- **P** starts or pauses playback. An in-flight physics step may finish after
  pausing; further steps in that update are cancelled.
- **N** queues one configured update while paused. Repeated presses queue
  additional updates. Starting continuous playback clears that queue.
- **R** immediately resets displayed geometry and velocities, reapplies the
  initial perturbation, clears queued updates, and invalidates older snapshots.
  It does not restore edited material/gravity parameters.
- Drag to orbit; scroll to zoom. Choose the Appearance shader to inspect the
  surface. Fabric wireframe draws actual triangle edges, not the old two-hop
  bending springs through the tube interior.

Physics runs on a worker-owned mesh; rendering uses completed snapshots of a
separate mesh. Parameters are copied at update submission. **steps/update**
controls the number of fixed physics steps requested per update, not the
timestep. Fabric mode defaults to one step/update. The grounded timestep is
0.01 s; the original regression scenes use 0.001 s. The viewer continues beyond
the headless test window.

Nonblocking submission, isolated display state, reset/replay, and asynchronous
failure propagation are tested. Worker exceptions pause playback and appear as
`[SimulationFailure]` messages; **R** resets the state. Desktop visual/control
testing has not been completed. Asynchronous scheduling prevents synchronous
physics from blocking the render loop; it does **not** make physics real-time.
Shutdown waits for the current complete physics step.

## Grounded validation rig

[groundedTube.json](../groundedTube.json) describes a 2 m tall open tube with
1 m reference material circumference and a fixed base at y=0.

**The reference cross-section is deliberately flattened**, with
`tube.cross_section_ratio = 0.05`. Both the free tube and its pinned base are
ellipse-like polygons, renormalized to a 1 m perimeter. This is an unpowered
folding validation rig with an oval attachment, **not** a circular blower mount
or a round inflated tube deflating. Other scenes default to ratio 1. Restoring
a round base and validating round-tube buckling remain separate work.

The initial centerline has a constant-curvature bend giving approximately 4 cm
lateral top displacement. It breaks symmetry without a recurring force or
prescribed collapse trajectory. Reset reapplies it with zero initial velocity.
Reference triangle area determines mass, so deformed geometry cannot make mass
disappear. Polygon perimeter and material UV lengths agree, avoiding the previous
arc/chord prestress.

A shared one-sided floor is drawn in the viewer and solved with fabric contact.
It remains active when self-contact is disabled. Unpinned vertices retain a
half-gap floor safety clearance; fixed base vertices lie on the floor. A linear
triangle cannot cross a flat floor if all its vertices remain above it.

There is no blower, pressure, wind, arm geometry, seam allowance, end cap, or
experimentally calibrated textile in this scene.

### Parameters and provenance

| Runtime value | Scene setting | Interpretation |
|---|---:|---|
| Surface mass | 0.083 kg/m2 | [EMMA KITES 70D PU3000 nylon](https://www.emmakites.com/products/70d-ripstop-nylon-pu3000-waterproof) specifies 83 g/m2 coated versus 64 g/m2 uncoated. A supplier example, not identification of commercial dancer fabric. |
| Total reference mass | 0.166 kg | 2 m2 reference fabric times surface mass; excludes fittings and accessories. |
| Circumferential/axial stiffness | 3000 N/m each | Unmeasured assumptions. Near zero strain, 1% extension gives about 30 N/m tension, or 3 N in a 10 cm strip. Equal directions are a simplification. |
| Shear stiffness | 100 N/m | Unmeasured shear assumption, independent of tensile breaking strength. |
| Bending rigidity | 1e-5 N m | Unmeasured sheet-flexibility assumption; flat bending reference. |
| Velocity decay | 0.5 /s | Unmeasured dissipation. Isolated velocity retains exp(-0.5), about 61%, after one second; not a percentage per substep. |
| Principal strain limit | 0.04 | Declared near-inextensible approximation, not measured nylon failure strain. Both principal stretches must stay between 0.96 and 1.04. |
| Self-contact gap / friction | 0.0005 m / 0.3 | Effective numerical gap and unmeasured friction; not measured fabric thickness. |
| Ground friction | 0.4 | Unmeasured, lagged smooth Coulomb approximation; no bounce. |
| Timestep / solver iterations | 0.01 s / 20 | Numerical controls, not material properties. |
| Solver update tolerance | 1e-6 m | Requested displacement convergence tolerance; iteration exhaustion is reported. |
| Contact tolerance / iterations | 1e-8 m / 15 | Geometric tolerance and legacy resolution budget; not material coefficients or the implicit solver iteration budget. |

Only surface mass has sourced material data. Measure strip extension, bias/shear
response, cantilever bending, and friction on the actual sample before claiming
material matching. The principal-strain bound also restricts in-plane shear; it
is a near-isometric cloth surrogate, not a fully calibrated woven-fabric law.

### Dimension-preserving mechanics

The old tension-only relaxation permitted shortening to stand in for unresolved
wrinkles. That was unsuitable for visible folds and future pressure-volume
coupling. `material.tension_only_stretch: true` is now explicitly rejected;
use false. The solver is no longer the sequential XPBD projection scheme.

The current backward-Euler objective couples:

- Bilateral directional Green-strain and shear energies.
- Dihedral bending against the chosen flat or initial reference.
- Spectral strain-limit barriers when `strain_limit > 0`.
- Ground/self-contact barriers and lagged smooth friction.
- Mass-weighted distance from the unconstrained inertial prediction.

A sparse Gauss-Newton solve updates free vertices together; pins are eliminated
from the system. Energy backtracking and material/contact feasibility bound
each update. Linear-solve failures and invalid/nonfinite states throw explicitly.
The solve begins at the previous feasible geometry, not a possibly penetrating
prediction. Solver iteration limits can still prevent requested convergence.

The strain barrier is inactive in the central half of the allowed strain range
and diverges at its bounds. Its numerical stiffness is derived from the membrane
stiffness, not measured compliance. Existing scenes default to `strain_limit=0`
(disabled). Disabling structural constraints also disables directional stretch
and strain limiting: those experiments no longer preserve the intended cloth
metric. Mass is still based on reference area.

### Checked results

The grounded test runs 200 steps (2 s), then repeats from reset. At **every step**
it checks finite geometry/velocity/energy, pins, floor safety, nondegenerate
triangles, directional length change no greater than 5%, global area change no
greater than 5%, and local triangle area at least 90% of reference. The configured
4% principal-stretch bound is stricter than the directional acceptance ceiling.
It also checks reference mass, topology, deterministic replay, a mean-height drop
of at least 0.5 m, and final maximum height at most 1.5 m.

Observed with 12 x 20 vertices, 0.01 s timestep, and 20 solver iterations:

| Quantity after 2 s | Result |
|---|---:|
| Mass-weighted mean-height drop | 0.787870 m |
| Maximum height | 0.456864 m |
| Maximum directional length change | 2.16344% |
| Total area / reference area | 0.999981701 (about 0.00183% loss) |
| Minimum local area / reference area | 0.981072 |
| Pin error / replay error | 0 / 0 |

Unlike the discarded shortening model, this run collapses while retaining its
material dimensions. It is not proof of settled equilibrium or correct
pressure-driven kinking. **88 of 200 steps exceeded the requested update
tolerance**; maximum reported solver update was 0.001474 m. The final update was
0.00003435 m after 20 iterations. Do not describe this as fully converged.

`fabric_drape_worker` adds focused checks:

- A pinned sheet drops 0.498281 m in 0.5 s, with maximum directional strain
  0.0856% and area ratio 1.0004.
- Ground sliding over 0.5 s travels 0.5 m without friction versus 0.124923 m
  with coefficient 0.4.
- Worker submission took about 0.0000503 s in the measured run; reset,
  deterministic replay, independent display state, and failure propagation pass.

These are numerical regression results, not experimentally measured outputs.
The grounded run plus replay took roughly 67-69 wall seconds on the tested
machine, so it is substantially slower than real-time.

### Independent refinement checks

Both retries completed all dimensional/contact/collapse checks and deterministic
replay with exit code 0. Material parameters and the 20-iteration budget were
unchanged; each experiment changed only the indicated numerical resolution.
All results below are at 2 simulated seconds.

| Mesh / timestep | Mean-height drop | Maximum height | Maximum directional strain | Area ratio | Steps above update tolerance |
|---|---:|---:|---:|---:|---:|
| 12 x 20 / 0.01 s (baseline) | 0.787870 m | 0.456864 m | 2.16344% | 0.999981701 | 88/200 |
| 12 x 20 / 0.005 s | 0.868891 m | 0.374270 m | 1.23788% | 1.000024748 | 42/400 |
| 16 x 24 / 0.01 s | 0.866080 m | 0.483014 m | 1.85556% | 1.000475630 | 121/200 |

The original mesh-refinement attempt reached its final first-pass geometry but
timed out during replay at 300 wall seconds. A longer-budget retry completed.
The smaller timestep improved the reported update-tolerance count; the finer
mesh worsened it, with maximum reported update 0.008620 m.

Passing the dimensional checks does not establish mesh/timestep convergence.
Final kinetic energy differed substantially (0.136934, 0.062206, and approximately
6.1e-11 J respectively), as did stored elastic energy. A nearly motionless final
frame does not by itself prove equilibrium or exclude numerical contact locking.
Motion, convergence, contact behavior, and runtime still require investigation.

## Contact guarantees and limits

Fabric contact considers vertex-triangle and edge-edge pairs with swept bounds
and Tight Inclusion CCD. Coupled logarithmic barriers target the full requested
gap; final clearance validation enforces half that gap. Full-gap shortfall is
reported, not mislabelled as exact thickness enforcement. The grounded final
full-gap shortfall was approximately 0.000114 m, within the half-gap safety rule.

Fixed separating-plane and relative-motion certificates skip CCD only when the
whole linear motion is provably separated. If the CCD work budget is exhausted,
a conservative distance/relative-motion bound supplies a certified positive
step where possible, rather than freezing all movement unconditionally.
Uncertain paths still use CCD and can limit the complete proposed update.

Friction is solved with elasticity using contact normals and reaction estimates
lagged from the beginning of the step. It is not exact general friction
certification, especially for newly formed contacts. Local one-ring topology,
including seam neighbors, is excluded from self-contact; this is not a guarantee
against arbitrary local inversions or every possible self-intersection.
Initially intersecting/too-close nonlocal surfaces are rejected, not repaired.
External legacy planes/spheres retain point response rather than the shared
ground's fully coupled treatment.

`surface_contact` tests tunneling, edge crossings, friction, pins, mass weighting,
unsafe input, bilateral stretch restoration, rejection of shortening mode,
barrier gradients, coherent/tangential motion, and an initially bent tube.
Dense-fold convergence, sticking, refinement sensitivity, and long-run contact
remain areas for investigation.

Contact builds require CMake 3.18+ and C++17. Configure fetches pinned MIT
Tight Inclusion and spdlog sources; bundled Eigen is reused. Worker threading
uses the existing Threads dependency. Dependency licenses remain in downloaded
source trees under the build directory.

## Original short tube regressions

- [gravity_collapse.json](gravity_collapse.json): fixed base, gravity.
- [hanging_drape.json](hanging_drape.json): fixed top, gravity.
- [zero_gravity_relaxation.json](zero_gravity_relaxation.json): unattached,
  zero gravity, 3% radial perturbation.

These retain the original 2 m x 1 m, 0.18 kg reference setup and run 0.3 s with
reset/replay. They check finite/nondegenerate geometry, mass, topology, pins, and
determinism, but do not establish realistic collapse or equilibrium. They have
no shared floor, airflow, or explicit strain limit.

The separate [wrappedTube.json](../wrappedTube.json) uses legacy mass-spring
mechanics and is not a physically equivalent fabric baseline. Thin fabric is
represented by a zero-thickness triangle surface; areal mass, bending rigidity,
and numerical contact clearance are separate quantities.

`SimulationCore` supplies shared stepping/reset/metrics. `SimulationWorker` owns
the viewer's physics mesh and publishes completed snapshots; UI callbacks must
not access or mutate its live simulation state. Collision objects are shared
read-only and outlive the worker.

Do not claim experimental calibration, mesh independence, real-time performance,
round-tube deflation, or verified blower-driven dancing from these tests.
