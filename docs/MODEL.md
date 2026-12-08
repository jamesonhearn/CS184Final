# Model

A short description of the simulation and where each part lives in the code. The paper
(`paper/main.tex`, Method section) has the equations and the reasoning behind each choice.

## Fabric and contact

The tube is a triangle mesh simulated by C-IPC with barrier contact and implicit Euler steps
(20 columns for the dancer, 12 for the Cros film tubes).

- Woven nylon uses a tension-field membrane, which carries no compressive stress and so wrinkles,
  with a lagged hysteresis term (mu = 0.18). Polymer film uses C-IPC's Neo-Hookean membrane.
  Code: `tools/cipc-validation/cipc_gas_bands/FABRIC.h`, checked by `cipc_gas_bands/test_fabric.cpp`.
- Arms are side tubes joined to the torso through slots; the head is a flat cap with a vent.
  Code: `armed_geometry.py` (dancer with arms), `geometry.py` (plain tube).
- Materials and specimen geometry come from JSON profiles in `tools/cipc-validation/profiles/`,
  read by `material.py`.

## Air network

Air is stored in bands along the tube: 60 in the torso and 10 per arm. Bands follow rows of the
fabric; air crosses them as fluxes. Each band has a gas mass and the volume enclosed by its rings
(capped flat). Neighbouring bands exchange mass through throats whose areas are measured from the
deformed fabric each step, with a contraction coefficient, wall friction and a bend loss, so a
crease restricts the flow where it forms. A quadratic fan curve feeds the base band, and outlets
vent the head and arm ends. Blower fluctuation is a seeded random signal.

Code: `air_chain.py`. Settings (bands, fan curve, outlets, loads) are JSON air configurations,
for example `tools/cipc-validation/air-chain-example.json`.

## Coupling to the contact solve

Each band enters C-IPC's Newton solve as an isothermal gas energy whose volume is the band's closed
surface, so its pressure responds to the fabric's motion within the step. Flow between bands during
the step is included by linearizing one backward-Euler air step, p = g + S dV, and adding the
symmetric part of -S to the Hessian with a Woodbury (low-rank) update. Throat areas, the
antisymmetric part of S and the momentum loads are updated once per step. A step whose air and
cloth pressures disagree by more than 250 Pa is redone as two half steps.

Code: `patch_cipc_gas.py` adds `cipc_gas_bands/GAS_BANDS.h` to the C-IPC checkout (run by
`build.sh`); `air_chain_adapter.py` registers the bands each step and handles step control.

## Momentum and outside-air loads

- Turning and Coriolis loads from flow along a bending, rotating tube, with three corrections
  that keep them from injecting energy: turning at the conveyed section speed, charging the work
  done on the fabric to the blower, and carrying the outside air's own momentum between steps.
  Code: `air_chain.py`, `air_chain_adapter.py`.
- Added mass and quadratic drag of the surrounding and enclosed air on the wall, and a wall-shear
  traction from the internal flow. Code: `normal_air.py`, with the per-vertex terms solved in
  `GAS_BANDS.h`; wall shear in `air_chain_adapter.py`.
- The blower runs for 0.5 s before t = 0, so runs start from steady flow.

## Driver

`tube.py` builds the mesh from a profile, sets up C-IPC, attaches the air network
(`--air-chain-config`) and writes one OBJ per frame plus `coupling.jsonl` (per-step air state)
and `metadata.json`. `run_air_chain.py` is a smaller standalone driver for a plain tube.

## Single-chamber model

`air_model/` is a C++ model of the tube as one chamber with uniform pressure, plus the tube-volume
and pressure-force geometry exposed to Python as `cipc_air`. It is the uniform-pressure baseline
used by `pressure_adapter.py` (`tube.py --air-config`).
