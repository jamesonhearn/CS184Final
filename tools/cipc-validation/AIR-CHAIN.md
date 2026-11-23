# Axial air chain (test branch `airchain-demo`)

A minimal step up from the single uniform-pressure chamber: the tube is split
into N axial bands, and air flows between bands through the tube's own rings.
A kinked ring chokes the flow, so pressure can build below a fold and drop
above it, which a single chamber cannot represent.

Built on the last pushed commit (`0f2280d`). The packet/vector-momentum work in
the main working tree is not used here.

## Model (tools/cipc-validation/air_chain.py)

| Quantity | Where | Equation |
|---|---|---|
| Band air mass `m_k` | each band | `dm_k/dt = Q_in - Q_out` |
| Band pressure `p_k` | each band | `p_k = m_k R T / V_k`, `V_k` measured from the mesh |
| Ring mass flow `Q_j` | each interior ring | `I_j dQ_j/dt = p_{j-1} - p_j - K_j Q_j abs(Q_j)` |
| Inertance `I_j` | ring | `spacing / mean tube section` |
| Loss `K_j` | ring | Borda-Carnot jet loss `(1/(Cd A_j) - 1/A_tube)^2 / (2 rho)` plus Darcy friction |
| Fan, outlet | band 0, top band | Same laws as `AirChamber` (fan curve, orifice outlet) |

* Pressure in bands and flow on rings (staggered): an alternating band-pressure
  pattern drives ring flow, so the checkerboard mode cannot hide.
* Throat area `A_j` is the magnitude of the ring loop's vector area; it never
  throws on folded rings (the C++ `openingArea` rejects non-star-shaped rings).
* Band volumes close each band with planar fans on its two rings.
* End bands use backward Euler with bisection (as `AirChamber`); interior flows
  use semi-implicit stepping with acoustic substeps. Mass balance is exact to
  roundoff.
* Band volumes interpolate between successive geometries within each step, so
  wall motion compresses air smoothly.

Loads: each band's gauge pressure on its own fabric triangles (same quadrature
as `addPressureForces`). No separate jet/turning forces are added, which avoids
double counting the pressure force.

## Limits (state these in any write-up)

1D plug flow; isothermal; ring vector area is a rough throat measure once a
ring folds (a fold between rings is only seen by the band volume); loads lag
one structural step; parameters are demonstration values, not calibrated.

## Use

    # checks (no C-IPC needed)
    python3 tools/cipc-validation/test_air_chain.py

    # one-way replay against a recorded C-IPC run
    python3 tools/cipc-validation/air_chain_replay.py out/cipc/<run> \
        --config tools/cipc-validation/air-chain-example.json --output out/airchain/replay

    # two-way coupled run (same flags as the single-chamber path)
    python3 tools/cipc-validation/tube.py --upstream out/cipc/upstream \
        --profile tools/cipc-validation/profiles/<profile>.json \
        --air-chain-config tools/cipc-validation/air-chain-example.json \
        --frames 60 --output out/cipc/airchain-run

## Two-way coupling: use implicit gas bands

Explicit (lagged) band loads are unstable once the tube is split into bands.
Two-way C-IPC runs (legacy 2 m strain-limited tube, 12x25 mesh, default fan):
2 and 8 bands diverge within ~0.1 s at dt = 10 ms, and 8 bands still diverge
at 0.5 ms and 0.1 ms. A single band (the existing chamber) oscillates hard at
startup (peaks ~17 kPa) before settling near 250-300 Pa. Small sealed bands make
the air a stiff spring on very light fabric, which a lagged load cannot follow.

Fix (implemented): `patch_cipc_gas.py` adds `GAS_BANDS.h` to C-IPC. Each band k
contributes to the incremental potential

    E_k = p_atm Vt - m_k R T ln Vt,   Vt = V0 + sum_j n_j . (x_j - x0_j)

with n_j the band's pressure-load vectors at step start. Gradient = the band
pressure load; Hessian = (m_k R T / Vt^2) n n^T (rank one, PSD, band-local).
Gas stiffness is implicit; only load directions lag. With no bands registered
C-IPC is unchanged. Python: set `"implicit_pressure": true` in the air-chain
config (see `air-chain-implicit.json`).

Result, same setup, 8 bands, dt = 10 ms, 3 s simulated (C-IPC built at -O1):
stable for all 360 steps; pressures settle near 300-450 Pa, peak 2.3 kPa (low
Mach valid throughout); mass balance error <= 4e-15 kg; 267 s wall time. Two
emergent collapse-and-recover cycles: tip height 2.0 -> 0.36 m (0.6 s) -> 1.36 m
(1.2 s) -> 0.07 m (1.8 s) -> 0.67 m (3.0 s), each with a ring choking to 12-18%
of its area and pressure building below it. Demonstration values only.

Notes: the Hessian block per band is dense (bands x (3 x band vertices)^2
entries); for large meshes use more bands. Mass flow between bands is updated
between structural steps (explicit in flow, implicit in gas stiffness).

## Setup for implicit mode

    python3 tools/cipc-validation/patch_cipc_gas.py out/cipc/upstream
    cmake --build out/cipc/build --target JGSL --parallel 2
    python3 tools/cipc-validation/run_air_chain.py --upstream out/cipc/upstream \
        --output out/airchain/implicit-3s --frames 90 --implicit
    python3 tools/cipc-validation/render_air_chain.py out/airchain/implicit-3s out/airchain/implicit-3s.gif

`run_air_chain.py --implicit` first checks the compiled gas energy and gradient
against the Python formulas and stops if they disagree. `tube.py` accepts the
same config via `--air-chain-config tools/cipc-validation/air-chain-implicit.json`.

## Air integrator: use "implicit" with implicit gas bands (found 2026-11-23)

A 10 ft coated-nylon run at half fan speed (p_fan_max 200 Pa) developed a
growing alternating band-to-band pressure oscillation after ~1 s (+/-3 kPa by
1.8 s) while total volume stayed steady. Cause: the explicit integrator
resolves band-to-band acoustic ringing (period ~2-3 ms) almost undamped, while
the walls answer only once per structural step (4.2 ms); the two exchange
energy out of phase. Acoustic ringing at these frequencies is irrelevant to
the fold dynamics.

Fix: `"integrator": "implicit"` takes one backward-Euler step of band masses
and ring flows per structural step (Newton, numpy only). It reproduces the
single-chamber steady pressure and pinched-ring choking, conserves mass to
roundoff, and damps the alternating mode to <1% within 10 steps (the explicit
integrator rings at 1.5x). Fan and outlet laws get a linear core below ~1 Pa
/ near shutoff only inside this solve so Newton converges. On the 2 m tube at
p_fan_max 200 Pa the coupled step-to-step pressure jitter fell from max
2.3 kPa to 0.14 kPa and peak pressure from 2.5 kPa to 0.32 kPa.
`air-chain-implicit.json` now selects it.
