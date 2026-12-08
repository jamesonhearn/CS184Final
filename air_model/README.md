# Air model (single chamber) and tube geometry

Standalone C++ model of the air inside the tube, seen as one chamber with a uniform
pressure (Task 2). In the air tests the tube volume is prescribed. The tube geometry
(Task 3) computes that volume from the cloth mesh and turns the pressure into forces
on the fabric vertices.

## Files

```
include/air_chamber.h   interface (AirParams, AirOutput, AirChamber)
src/air_chamber.cpp     physics
src/main.cpp            test scenarios, writes output/<scenario>.csv
tests/air_checks.cpp     solver, boundary, and physical acceptance checks
include/tube_geometry.h   tubeVolume, addPressureForces (Task 3)
src/tube_geometry.cpp     geometry
src/geometry_test.cpp     geometry tests on a meshed cylinder
```

## Build and run

```
cmake -S . -B build
cmake --build build
ctest --test-dir build --output-on-failure
./bin/air_test          # Windows: bin\air_test.exe
```

## Model

The state is the air mass `m` in the tube. Isothermal ideal gas, SI units.

- Pressure: `p = m R T / V`, gauge pressure `p_gauge = p - p_atm`.
- Fan: `mdot_in = rho_atm * Q_fan_max * sqrt(1 - p_gauge / p_fan_max)`, zero above `p_fan_max`, capped at `Q_fan_max` when `p_gauge < 0`.
- Outlet: `mdot_out = Cd * A_out * sqrt(2 * rho * p_gauge)` for outward flow,
  using chamber density `rho = m / V`. For negative gauge pressure it is
  `-Cd * A_out * sqrt(2 * rho_atm * (-p_gauge))`: ambient air enters the outlet.
- The opening approximation is restricted to `abs(p_gauge) <= 0.1 * p_atm`.
  Larger pressure differences at an active opening throw a domain error rather
  than extrapolate an incompressible law into compressible/choked flow. Sealed
  gas compression is not subject to this opening-law limit.
- Time integration: `dm/dt = mdot_in - mdot_out`, backward-Euler substeps with
  a bracketed positive-mass solve. A failed step throws without changing state.
- Returned pressure and mass-flow rates all describe the end state. `mass_in`
  and `mass_out` are integrated port transfers over the step, not end flow times
  the outer timestep. Cumulative transfers use the same substep quadrature.
  Outlet rates and integrated outlet transfers are signed; negative means
  incoming ambient air. `totalMassOut()` is therefore a net port transfer, not
  a cumulative positive-only exhaust counter.
- Volumes, parameters, and timesteps are checked at runtime in release builds.

## Reference operating points (placeholder parameters)

- `constant_volume`: pressure settles at 387 Pa, `mdot_in = mdot_out = 1.30 kg/s`.
- `oscillating_volume` (V +/-5% at 2 Hz): prescribed-volume response; transient
  accuracy is checked separately by timestep refinement, not inferred from a plot.
- `blocked_outlet` (outlet area × 0.1 at t = 1.5 s): pressure rises to 792 Pa, below `p_fan_max = 800 Pa`.
- Scenario CSVs include signed interval transfers, full double precision, and
  volume/area sampled at the reported end time. File-write failures and invalid
  states return a nonzero exit code.

## Acceptance criteria

CTest runs four entries: solver checks, boundary checks, physical acceptance
checks, and the original CSV scenarios. Assertions remain enabled through
explicit checks in release builds.

- Positive finite mass in stiff small-volume runs even at 10 ms air substeps.
- End-state flow rates agree with the returned pressure; signed integrated
  transfers agree with the mass change.
- Invalid inputs, invalid fan tables, out-of-regime openings, and numerical
  failures are explicit errors and leave the chamber state unchanged.
- Fixed-volume steady pressures agree within 1e-6 Pa with an independent
  quadratic solution for the synthetic fan/orifice pair.
- Sealed compression/expansion obeys the isothermal `pV` invariant.
- Complete blockage reaches shutoff at fixed volume; reopening recovers the
  previous operating point. Compression itself may exceed shutoff.
- Reverse opening flow refills an expanded sub-atmospheric chamber.
- Halving the timestep reduces fixed- and varying-volume pressure error by at
  least 25% per refinement against a much finer numerical reference. This tests
  convergence of the chosen model, not agreement with experimental data.

These are air-only tests. Multiple chambers, internal constrictions, fluid
momentum loads, and the coupled cloth timestep are not implemented here.

Validated with GCC 15.2 on Windows in Release and Debug: 12 focused checks plus
the three original CSV scenarios (four CTest entries). Synthetic equilibrium
pressures are 387.216624 Pa and 791.528551 Pa at full and 10% outlet area.
In the convergence fixture, successive halving reduces fixed-volume endpoint
errors from 44.15 to 24.52 to 13.05 Pa, and varying-volume errors from 3.10 to
1.54 to 0.77 Pa against the fine reference. Select production timesteps for the
required error tolerance; these fixtures are not a universal timestep bound.

## Use in Task 3

```cpp
AirParams params;               // real tube and blower values
AirChamber air(params, V0);     // V0: initial tube volume (m^3)

// every cloth step
air.setOutletArea(A);           // optional
AirOutput o = air.step(V, dt);  // V: current volume (m^3, > 0), dt in s
// force on each fabric triangle: F = o.p_gauge * area * normal
```

The triangle formula is only the pressure contribution, distributed across its
vertices. It is not a complete flutter/momentum coupling. Exceptions must be
reported to the timestep coordinator; rejected trial steps must not be hidden.

`step(V, dt)` holds the supplied volume fixed over the interval. Use end-of-step
prescribed volume in transient tests; coupled integration must define its own
geometry sampling/iteration policy. `dt == 0` queries pressure and flows without
transferring mass. Smaller substeps are still needed for transient accuracy:
implicit stability is not a timestep-convergence result.

Run the solver checks after building:

```
ctest --test-dir build --output-on-failure -R "air_solver|air_boundaries"
```

### Fan data and boundary assumptions

The fan port assumes an ideal check valve: it cannot exhaust through the fan
above shutoff pressure. Below ambient chamber pressure, forward flow is capped
at the zero-pressure flow. These are explicit boundary assumptions, not a
prediction of reverse/stalled operation of a real unvalved blower. Compression
can exceed the fan shutoff pressure; pressure is never clamped to that rating.

To supply a measured fan curve, set `AirParams::fan_curve` to pressure/flow
pairs, e.g. `{{0.0, 0.4}, {200.0, 0.3}, {800.0, 0.0}}` (synthetic example).
Pressure is chamber-side static gauge Pa; flow is m3/s referenced to ambient
inlet density, not standard liters/minute or pressurized local volume flow.
The table must increase pressure strictly, have nonincreasing nonnegative flow,
start at zero pressure and finish at zero flow. It overrides the two analytic
fan maxima and is interpolated linearly. Nonmonotone/stall branches need a
different source model and are rejected, not silently sorted.

## Tube geometry (Task 3)

The mesh is given by vertex positions `x` and triangles `tris` (3 vertex indices each,
ordered so that the normal points out of the tube). `bottomRing` and `topRing` list the
indices of the boundary vertices, in either traversal direction. Only `x`
changes over time. Geometry code uses the small `air::Vec3` type in `include/vec3.h`.

- **Volume.** The open tube is closed by two virtual caps, each a fan of triangles around
	the ring center. Cap winding reverses the fabric's directed boundary edges, independent
  of coordinate axis or ring ordering. Signed tetrahedra use a local reference origin.
	Nonplanar rims use a centroid-fan closure. Their average-plane projection must
  be strictly star shaped with a single winding; consistent manifold edges, finite data and
  positive oriented volume are required. Self-intersection is a backend precondition:
  a signed-volume sum alone does not certify a valid collapsed fluid domain.
- **Forces.** Each fabric triangle receives `F = p_gauge * area * normal
  = p_gauge / 2 * (x1 - x0) x (x2 - x0)`, split equally between its 3 vertices.
  Caps are virtual and receive no force. At interior vertices `f_i = p_gauge * dV/dx_i`.

```cpp
// every cloth step (forces reset to zero before)
double V = tubeVolume(x, tris, bottomRing, topRing);
AirOutput o = air.step(V, dt);
addPressureForces(x, tris, o.p_gauge, forces);
```

Test results (cylinder, 20 rings of 32 vertices, r = 0.15 m, h = 5 m):

- Volume equals the 32-sided prism volume, unchanged by a rigid motion, halved by a
  0.5 scaling along x.
- Interior forces are radial and outward; their axial resultant is zero, and with the caps
  added the total force is zero.
- `sum |f| / (p_gauge * lateral area) = cos(pi / 32) = 0.995` (faceted cylinder).
- Finite-difference check of `f_i = p_gauge * dV/dx_i` with 1e-9 acceptance tolerance.
- Y-up C-IPC coordinates, reversed ring lists, translated meshes, invalid inputs,
  transactional force assembly and real flat-annulus axial force are checked.

## C-IPC pressure coupling adapter

`tube_geometry` is a reusable C++ library. Enable `BUILD_CIPC_PYTHON=ON` with
`pybind11_DIR` to build `cipc_air`, exposing AirChamber, opening area, volume and
pressure traction. `tools/cipc-validation/build.sh` builds it using the C-IPC
Python environment and adds a read-only `JGSL.surface_positions(X)` binding.
No solver mechanics or pressure Hessian is changed by that binding.

`pressure_adapter.py` reads live positions, uses fabric-only faces and labeled
boundary rings, advances the chamber with current volume/opening, and replaces
nodal forces with gravity plus gauge-pressure traction. Upstream computes
acceleration from `M*a=bodyForce`; bodyForce therefore contains nodal Newtons,
not accelerations. Floor loads are zero. Loads are frozen during each native
implicit solve: this is staggered lagged traction, not a conservative pressure
potential or fully implicit fluid-structure coupling.

The tube driver accepts `--prescribed-pressure-pa <Pa>` or `--air-config <json>`
and `--air-module-dir <module-build-directory>`. They are mutually exclusive.
Air JSON accepts p_atm, T, R, Cd, p_fan_max, Q_fan_max, substeps and optional
fan_curve pairs [gauge pressure, ambient volume flow]; outlet area comes from
current geometry. Use the same Python interpreter that built both modules.

Each requested native substep passes its actual dt into C-IPC and the adapter.
`coupling.json` records applied pressure, pre/post mechanics volume, opening area,
force magnitude, integrated mass transfers and conservation residual. Air output
uses the pre-mechanics volume held fixed over that air step; it is not a pressure
recomputed from the resulting geometry until the next update. Reset restores
mechanics first, then recreates ambient air and clears adapter history. A failed
step restores loads and marks the run failed; no mechanical rollback is promised.

`openingArea` is the norm of the boundary area vector: projected area, not curved
fan area or a certified flow aperture. Overlapping/non-star-shaped projections
produce an explicit geometry failure;
there is no silent minimum-volume or area clamp. This adapter is therefore not
yet robust to arbitrary collapsed outlet geometry. Multiple cells, constriction
measurement, momentum/shear loads and Cros flutter-onset physics remain pending.
Uniform pressure on an open straight cylinder has zero axial resultant; flat
fabric annuli are real loaded surfaces, but virtual closure caps are not.

From the checkout root in WSL, build with
`bash tools/cipc-validation/build.sh`. Then run:

```bash
ROOT="$PWD"
PY="$ROOT/out/cipc/venv/bin/python"
"$PY" tools/cipc-validation/tube.py --upstream "$ROOT/out/cipc/upstream" \
  --air-module-dir "$ROOT/out/cipc/air-build" --output "$ROOT/out/pressure-run" \
  --columns 8 --rows 12 --frames 2 --prescribed-pressure-pa 10
```

For chamber coupling replace `--prescribed-pressure-pa 10` with
`--air-config "$ROOT/tools/cipc-validation/air-example.json"`. The supplied fan
values are example settings. Use a fresh directory per run. The two-frame runs
validate the live integration path, not sustained inflation or reopening.
The existing recorded-frame exporter can visualize output without changing physics.

Local validation: original air checks and expanded geometry tests passed; Python
adapter accounting passed. Live prescribed and chamber runs completed eight native
substeps covering 0.066667 s. Chamber mass residual was 4.21e-14 kg. Final-design
pressure-ramp/reopening, moving-volume convergence and momentum loads remain open.

## Placeholders

Tube radius and height (`main.cpp`), outlet area and fan curve (`air_chamber.h`).
Real values will come from Task 1 and from a blower spec sheet.
No measured blower curve or calibrated discharge coefficient has been supplied.
The defaults and test curves remain synthetic: passing these checks validates
the equations/integration, not agreement with a physical experiment.
