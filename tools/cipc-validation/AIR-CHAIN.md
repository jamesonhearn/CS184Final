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
* Throat area `A_j` is the smallest ring vector area among the rings between
  the two neighbouring bands' mid rings (every ring the flow must pass). It
  never throws on folded rings (the C++ `openingArea` rejects non-star-shaped
  rings). Records name the controlling ring (`throat_rows`) and its
  out-of-plane spread (`throat_nonplanarity`).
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

1D plug flow; isothermal; a ring's vector area is its exact open area only
while the ring stays planar (a ring folded out of its own plane is
approximate; check `throat_nonplanarity`); band air mass is fixed during each
structural step; parameters are demonstration values, not calibrated. With
`outside_air`, see the limits in that section.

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

## Accuracy update (2026-11-24): kink resolution and outside air

Goal: add missing physics, not tune toward folding. Nothing here has a fitted
coefficient; the remaining inputs are a literature drag coefficient and the
estimated fan values.

**Kink resolution.** A kink only builds pressure upstream if it separates two
pressure regions. With 8 bands on the 10 ft tube each band (38 cm) is longer
than the 0.30 m diameter, so a mid-band kink had equal pressure on both sides.
`air-chain-accuracy.json` uses 20 bands (~15 cm, half a diameter). The throat
measure now takes the narrowest ring between pressure nodes, so a pinch
anywhere along the flow path chokes it (previously only the one ring at the
band cut counted). Keep `min_area_fraction` near zero: a near-seal at a kink
is physical; vary it only as a sensitivity check.

**Outside air** (`"outside_air"`, implicit mode, needs the current
`patch_cipc_gas.py` and a JGSL rebuild; physics in `normal_air.py`):

| Term | Per vertex, along the wall normal | Basis |
|---|---|---|
| Internal added mass | `rho_band * sqrt(section/pi) * A` | air inside moves with a sideways-moving tube; section = band volume / rest band length |
| External added mass | `rho_atm * r_rest * A` | 2D potential flow, cylinder translation (`rho pi r^2` per length) |
| Drag | `f = -1/2 rho_atm (0.75 C_d) abs(v_n) v_n A` | gives cylinder drag `1/2 rho C_d v^2 2r` for translation; `C_d = 1.2` |

For the 10 ft tube the fabric is ~0.039 kg/m, the internal and external air
add ~0.088 kg/m each (sideways). C-IPC gets `1/2 k (n.x - t)^2` per vertex
(`k = m_a + h b`), the backward-Euler form of `(m + m_a) a_n = F_n - b v_n`,
with a constant PSD Hessian. Checks: a free-falling sheet in C-IPC with
`m_a = m` falls at exactly g/2 and with drag matches the backward-Euler
recursion to 1e-12; the unit tests recover the cylinder's translational added
mass and drag within 2% on a 64-column mesh.

Limits of the outside-air terms: the normal-only lumping is exact for
sideways translation and overestimates higher circumferential (ovalling,
kinking) modes by their mode number n; external added mass uses the rest
radius even when the tube flattens; drag is local and quasi-steady (no wake,
vortex shedding, wind, ground effect or skin friction); drag magnitude is
frozen at the start of each step.

Setup (rerun the patch script; it upgrades an already-patched checkout):

    python3 tools/cipc-validation/patch_cipc_gas.py out/cipc/upstream
    cmake --build out/cipc/build --target JGSL --parallel 2
    python3 tools/cipc-validation/test_air_chain.py
    python3 tools/cipc-validation/check_normal_air.py --upstream out/cipc/upstream

`check_normal_air.py` runs the compiled term on a free-falling sheet and
compares against the exact backward-Euler answers (fails loudly if JGSL was
not rebuilt). `tube.py` now streams each step's air record to `coupling.jsonl`;
`render_air_chain.py` falls back to it, so a cancelled run can be rendered up
to its last completed step.

## Momentum flux (pipe-flow forces), 2026-11-25

Motivation: in the 220 Pa 12 in run the fan sits at shutoff once a kink
forms (flow ~10-20% of free flow), the open top then holds only a few Pa,
and the kink climbs slowly. The band pressure loads omit the force of the
moving air itself; rough sizes from that run are ~5 N of momentum flux in
the straight phase against ~7 N of pressure force on the section, and ~4 N
for the jet through a 10%-open kink.

The 1D chain already carries the momentum balance along the flow path
(inertance, throat and friction losses, pressure differences), so in a
straight tube the walls take no momentum force whatever the speed changes,
and a collinear jet out of a narrow throat is the Borda-Carnot expansion
already in the throat law. `"momentum_flux": true` adds the two terms of
fluid-conveying-pipe theory (Paidoussis) that the chain cannot carry:

* Centrifugal (turning) term, `M U^2 w''`. The flow direction at each face is
  the discrete centerline (base centre, band mid-ring centres, outlet
  centre); band k turns the flow from `s_k` to `s_{k+1}`:
  `F_k = |Pi_k| (s_k - a) + |Pi_{k+1}| (a - s_{k+1})`, `a` the bisector,
  `|Pi| = mdot^2 / (rho Cc A)` at the face (at a kink, the fast jet through
  the throat). For steady flow this is `|Pi| (s_k - s_{k+1})`, pointing away
  from the centre of curvature. It acts like an axial compression: it is
  the term behind fire-hose divergence and garden-hose flutter, so it
  amplifies bends rather than straightening them.
* Coriolis term, `2 M U w_dot'`: `F_k = -2 mdot_k L_k da_k/dt`, flow along a
  band whose axis is rotating (rate from the last two steps). Together with
  the centrifugal term it sets whether a flexible pipe with through-flow
  diverges or flutters.

`Cc = Cd + (1 - Cd) sigma^3` is a Weisbach-type contraction coefficient
(sigma = opening / open tube section; an open ring has no vena contracta).
Each band's force is spread over its vertices by lumped area and added to
bodyForce for the next step (lagged one structural step). The remaining
unsteady term, sideways air acceleration `M w_ddot`, is the internal added
mass. Jet speed is capped at Mach 0.3 (`{"max_jet_speed_m_s": ...}`
overrides), the chain's low-Mach limit.

Earlier versions, rejected: (1) applying the along-path flux difference
`Pi_in - Pi_out` to the walls double-counts the 1D pressure differences and
put ~10 N axial forces around a closing throat in a 220 Pa test; (2) taking
face directions from ring-plane normals turned ring tilt and shear into
spurious alternating lateral forces of 0.1-0.7 N per band in an almost
straight tube.

Limits: one force per band (15 cm), spread uniformly, not concentrated on
the outer wall of a bend; the Coriolis rate is lagged by one step; Bernoulli
suction on the throat walls is still omitted; the outlet flow law uses
Cd_out = 0.6, an orifice value (a plain open pipe end is closer to 1).

## Solver speed: low-rank gas bands (2026-11-25)

Each band's gas stiffness is the rank-one term `w mRT/Vt^2 n n^T`. Adding it
as a dense block put ~(3 x band vertices)^2 entries per band into C-IPC's
sparse matrix every Newton iteration (about 1.3 million for 20 bands on the
10 ft mesh), which then had to be assembled and factorized. The patch now
stores `u_k = sqrt(w mRT/Vt^2) n_k` instead and solves `(K + U U^T) x = b` by
the Sherman-Morrison-Woodbury identity: factor only the sparse cloth matrix K,
solve `K [z Y] = [b U]` with one factorization, then
`x = z - Y (I + U^T Y)^-1 U^T z` (a 20 x 20 dense solve). The Newton direction
is the same up to round-off; `"gas_hessian": "dense"` restores the old blocks
for comparison. Works with both the Eigen and the CHOLMOD builds.

Container check (CHOLMOD, -O1, 2 threads, 10 ft open tube, 20 bands, outside
air and momentum, 6 frames): identical Newton iteration count (218), final
positions equal to the 7 digits the .obj files store, matrix assembly 36 -> 11
ms and linear solve 37 -> 15 ms per iteration, whole run 46.3 s -> 31.5 s
(1.47x).

Python side: the implicit air step builds its finite-difference Jacobian by
column groups (3 residual evaluations instead of 2N-1; bitwise-identical
result), the adapter reuses the end-of-step geometry measurement at the start
of the next step, and skips restoring bodyForce when nothing was written.

## Throat loss fix and folded-band volumes (2026-11-25)

Bug: the throat law charged a sharp-orifice (Cd = 0.8) Borda-Carnot loss at
every ring, including unconstricted ones, so a straight open tube lost a
fictitious (0.25/A)^2 Q^2/(2 rho) per ring. Measured in the 220 Pa runs: 36 Pa
of the 48 Pa drop along the tube at 20 bands and 77 Pa of 97 Pa at 64 bands
were this term (real Darcy friction: ~5-7 Pa). It grew with band count, left
the upper tube under-pressured, and made a uniformly flattened passage pay an
orifice loss at every ring. Now Cc = Cd + (1 - Cd) sigma^3 (sigma = A_j /
A_tube): no vena contracta for an open ring, sharp-orifice Borda for a small
opening, the same coefficient the momentum term uses. Friction uses the
hydraulic diameter 4 A / P with the controlling ring's fabric perimeter, so a
flattened slot pays slot friction. Container check (64 bands, straight phase):
pressure drop along the tube ~12 Pa (was ~97 Pa), top pressure ~100-125 Pa
(was ~67 Pa) at ~0.64 m^3/s.

A band folded back through its own end plane can give a negative closed
volume; measure() now falls back to the frustum of its end rings there and
records `volume_fallbacks`.
