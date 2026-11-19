# Task 2: air model (single chamber)

Standalone C++ model of the air inside the tube, seen as one chamber with a uniform
pressure. In the tests the tube volume is prescribed. Later, Task 3 will compute it
from the cloth mesh and call `AirChamber::step()` at every cloth step.

## Files

```
include/air_chamber.h   interface (AirParams, AirOutput, AirChamber)
src/air_chamber.cpp     physics
src/main.cpp            test scenarios, writes output/<scenario>.csv
tests/air_checks.cpp     solver, boundary, and physical acceptance checks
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

## Placeholders

Tube radius and height (`main.cpp`), outlet area and fan curve (`air_chamber.h`).
Real values will come from Task 1 and from a blower spec sheet.
No measured blower curve or calibrated discharge coefficient has been supplied.
The defaults and test curves remain synthetic: passing these checks validates
the equations/integration, not agreement with a physical experiment.
