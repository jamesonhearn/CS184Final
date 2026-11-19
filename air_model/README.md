# Task 2: air model (single chamber)

Standalone C++ model of the air inside the tube, seen as one chamber with a uniform
pressure. In the tests the tube volume is prescribed. Later, Task 3 will compute it
from the cloth mesh and call `AirChamber::step()` at every cloth step.

## Files

```
include/air_chamber.h   interface (AirParams, AirOutput, AirChamber)
src/air_chamber.cpp     physics
src/main.cpp            test scenarios, writes output/<scenario>.csv
```

## Build and run

```
cmake -S . -B build
cmake --build build
./bin/air_test          # Windows: bin\air_test.exe
```

## Model

The state is the air mass `m` in the tube. Isothermal ideal gas, SI units.

- Pressure: `p = m R T / V`, gauge pressure `p_gauge = p - p_atm`.
- Fan: `mdot_in = rho_atm * Q_fan_max * sqrt(1 - p_gauge / p_fan_max)`, zero above `p_fan_max`, capped at `Q_fan_max` when `p_gauge < 0`.
- Outlet: `mdot_out = Cd * A_out * sqrt(2 * rho * p_gauge)` with `rho = m / V`, zero when `p_gauge <= 0`.
- Time integration: `dm/dt = mdot_in - mdot_out`, explicit Euler sub-steps.

## Test results (placeholder parameters)

- `constant_volume`: pressure settles at 387 Pa, `mdot_in = mdot_out = 1.30 kg/s`.
- `oscillating_volume` (V ± 5 % at 2 Hz): pressure oscillates around 387 Pa (± 50 Pa).
- `blocked_outlet` (outlet area × 0.1 at t = 1.5 s): pressure rises to 792 Pa, below `p_fan_max = 800 Pa`.
- Mass balance error stays around 1e-13 kg.

## Use in Task 3

```cpp
AirParams params;               // real tube and blower values
AirChamber air(params, V0);     // V0: initial tube volume (m^3)

// every cloth step
air.setOutletArea(A);           // optional
AirOutput o = air.step(V, dt);  // V: current volume (m^3, > 0), dt in s
// force on each fabric triangle: F = o.p_gauge * area * normal
```

Keep `dt / substeps` below about 0.7 ms. With larger sub-steps the explicit scheme
becomes unstable and can create a fake pressure oscillation.

## Placeholders

Tube radius and height (`main.cpp`), outlet area and fan curve (`air_chamber.h`).
Real values will come from Task 1 and from a blower spec sheet.
