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

## Arms: branching air network (2026-11-25)

`tube.py --arms` adds two arms to a profile's torso (`armed_geometry.py`).
Each arm leaves through a near-square side slot (m rows x k columns with the
arm's cross-section area; slot-interior torso vertices are removed and
the torso is re-indexed, base ring first as before), follows a quadratic Bezier
centreline (outward first, then the arm direction), blends from the slot shape
to a circle over two arm diameters, and ends open. Defaults: diameter 0.45 D
and root centred at 0.75 H (from visual samples of armed dancers: 0.40-0.50 D,
0.70-0.80 H, arm tops just below the torso top; 0.98 H here), length 0.31 H and
35 degrees from vertical (measured from the reference product photo); `--arm-angle`,
`--arm-height-fraction`, `--arm-length-fraction`, `--arm-diameter-fraction`
override them. US 6,186,857 reports arm angles of about 5-30 degrees from
vertical as good performance and slower motion with longer arms.

Use a flat-cap head vent (profile `outlet_shape: flat_cap`,
`outlet_area_ratio: 0.5` for a half-open head). Outlet area total with the
defaults is about 0.89 of the torso cross-section (head 0.50 + arms 2 x 0.20,
measured on the 32-column mesh); the patent puts the combined outlet close to
the torso area.

Air model: `AirChain` takes the topology from the layout (`edges`,
`outlet_bands`, `outlet_areas`): torso chain, the shoulder band (the one
holding the slots) connected to each arm's first band, and three outlets.
The arm's first throat window starts at ring 1 (the slot loop is a cut in the
torso wall, not a passage section). Band volumes are closed surfaces (fabric
plus fan caps, the shoulder band including the slot caps) and partition the
enclosed volume exactly. Momentum flux, outside air and gas bands use the same
per-band interfaces. The junction is a throat like the others (contraction
coefficient plus friction); there is no separate tee loss coefficient
(an approximation). Config key: `arm_bands` (default 8 per arm).

## Frame-boundary pressure spikes, air-step retry, arm root, arm collapse (2026-11-25)

Coupling bug (all runs since the staggered coupling): each step's air update
replays the previous native step's wall motion (previous volumes -> current
volumes) but integrated it over the coming step's dt. C-IPC halves one step per
frame to land on the frame time, so a full step's volume change was squeezed
into a half step (spike) and a half step's spread over the next full step
(rebound) at every frame, 30 times a second. In the user's loss-fix run the
median band-pressure change was 47 Pa on half steps against 3.3 Pa on full
steps; in the armed run up to 2445 Pa. The air step now spans the duration of
the motion it replays (`air_dt_s` in the records). Unit test: a steadily
shrinking tube with frame-style half steps (old code: +122 / -91 Pa swings;
now < 0.2 Pa).

Half steps at frame boundaries were themselves a round-off artifact: frame_dt /
dt = 8 exactly in theory, but upstream's frame loop found the remainder a hair
above dt after the full steps and split the last step into two halves every
frame. tube.py now runs the same loop with a round-off tolerance, so every step
is dt. Container check (20 columns, 0.2 s single tube / 0.43 s armed): largest
step-to-step band pressure change after start-up 66-73 Pa -> 3.2 Pa (tube) and
61 Pa -> 3.5 Pa (arms).

Remaining step-size dependence: during the native step each band's air mass is
fixed (sealed bands), so the fabric feels the compression of its band's air
over the step (about 66 Pa per 0.06 % volume change in the container check)
and the air step releases it afterwards. Real air redistributes along the tube
within the step (acoustic time across a band ~0.2 ms). This is the open option
"network-consistent gas compliance".

Air-step retry: with very small throats the implicit air Newton can fail (it
did in the armed run at 0.63 s). A failed step is now retried as two half
steps, down to h/64 (`air_retries` in the records); the equations are unchanged.

Arm root: the slot now has the arm's cross-section area (side sqrt(pi)/2 d).
The earlier perimeter-matched slot was a 65 % constriction at 20 columns
(about 40 Pa lost at the root).

Arm collapse: in 20-column container runs to 0.43 s with the fixes above,
momentum flux on creased both arms at about 0.3 s (arm band pressures to
~500 Pa, above the fan shutoff, then collapse to ~2 % throat area; 2.3x the
run time); momentum flux off kept both arms inflated (throats >= 0.83 of
initial, ~0.12 kg/s per arm). The armed config now has momentum off, matching
the loss-fix reference. The turning force is applied where the band axis
turns, so it concentrates at a fold; spreading it over about one diameter is
the open option for re-enabling it.

## Network gas coupling (option C, 2026-11-26)

Problem: during each native step the band air masses were fixed (sealed
bands), so the fabric felt each band's air as a closed spring: local stiffness
mRT/V^2 per band. Real air moves between bands and out of the outlets within
the step (acoustic time across a band ~0.2 ms against a 4.2 ms step). In the
armed run the felt pressure differed from the air model's by -660 to +2400 Pa
in folded arm bands, resisting both folding and reopening.

`"gas_coupling": "network"` (opt-in; default "sealed"): before each native
step `AirChain.predict_response(geometry, h)` takes the backward-Euler air step
with the walls held (gauge pressures p0) and linearizes it in the end-of-step
band volumes, S = dp/dV (same residual, finite-difference Jacobian with column
colouring; dz/dV = -J^-1 dr/dV; ~4 ms at 76 bands). C-IPC then uses
E = -p0 . dV + 1/2 dV^T C dV with C the PSD projection of -sym(S); its Hessian
goes through the existing Woodbury solve via an eigen-factor C = L L^T. The
next air update replays the same interval nonlinearly, so the linearization
only affects the fabric's force within the step.

Checks: compiled energy and gradient against the analytic form and finite
differences (1e-9); S against finite differences of the nonlinear air step
(< 0.4 %); S symmetric to 0.2-0.4 % (symmetrized). Network self-stiffness is
0.2-2.6 % of the sealed value in open bands and tends to the sealed value for
a band cut off from its neighbours (unit tests). Single tube, 0.2 s: the gap
between the pressure the fabric felt and the air model's pressure fell from a
median 153 Pa to 3.2 Pa; Newton iterations +25 %. Requires rebuilding JGSL
after patch_cipc_gas.py (bindings Set_Gas_Network, Gas_Network_Active).

Armed check (20 columns, momentum off, 1.5 s, container): with network
coupling both arms folded (from ~0.3 s; the sealed bands had been holding
them up artificially) and both reopened by themselves (arm 1 at ~1.15 s, arm 0
at ~1.25 s, throats back to ~1.05 of initial, ~0.14 kg/s per arm), after which
arm 1 began folding again; torso pressure fell from ~170 to ~131 Pa on
recovery. With sealed bands (the user's 4 s run) the folds never reopened.
Cost: about 14 Newton iterations per step through the folds (contact).

## Where the coupled step's time goes (2026-11-26)

Container, CHOLMOD build, armed 20 columns, network coupling, first 0.2 s
(48 steps, 7 Newton iterations per step): linear solve 20 % of the native
time (multi right-hand-side solves for the Woodbury terms 60 % of that,
factorization 30 %, symbolic analysis 14 %); bending Hessian 13 %, energy
evaluations 10 %, sparse matrix assembly 10 %, continuous collision detection
9 %, contact constraint set 9 %. The Python side (measure, air step,
network response, loads) is ~25 ms per step (< 1 %). The extra cost of the
network coupling is mostly more Newton iterations (softer system, more motion
and contact: 9.5 vs 6.1 per step before the folds, 15-23 during folds), not
the coupling's own work.

Change: CHOLMOD's symbolic analysis is kept and reused while the sparsity
pattern is unchanged (it changes when the contact set does); results are
bitwise identical; saves the analysis share (~3 % of the step before folds).
CIPC_REUSE_ANALYSIS=0 disables it; CIPC_GAS_TIMING=1 prints the split per solve.

Newton tolerance study (tube.py --pn-tolerance; C-IPC's PNTol is the RMS Newton
step / dt in m/s): armed, network coupling, 0.5 s, against 5e-5. 1e-4 (the
default) matched 5e-5 to the precision of the .obj frames, so it is converged.
3e-4: <= 2 mm up to 0.4 s, 1.9 cm max (0.3 mm mean) at 0.5 s, 13 % fewer
iterations. 1e-3: 5-18 cm by 0.27-0.5 s and different fold timing, 26 % fewer
iterations; not recommended. Runs are deterministic (1 and 2 threads gave
bitwise-identical frames), so these differences come from the tolerance.

## Accuracy pass on the armed model (2026-11-26)

From the review of the user's armed network run (closest to real so far):

- Stretch limit 1.02 in the armed profile (was C-IPC's cotton recipe, 1.0608,
  which let the envelope stretch ~5.6 % at ~150 Pa: openings +9 % area, head
  vent +11 %). Low-stretch nylon; not a measured value. Fewer Newton
  iterations (6.4 vs 8.5 per step in a 0.3 s test).
- Flow-normal throat and outlet areas (option B, default; "vector" keeps the
  old measure via layout.throat_area_mode): the ring's vector area projected on
  the chord between the two pressure nodes (outlet: on the outlet direction).
  Identical for straight tubes; for a leaning or bent tube (mesh rows oblique to
  the flow) it gives the cross-section instead of the oblique cut, and a ring
  warped through a fold is measured as the passage seen along the flow.
- Momentum flux back on in the armed config, with the turning force spread
  over one local diameter along the flow path (triangular kernel, total force
  conserved; spread_band_forces). Peak band force 1.68 N -> 0.41 N at 160 Pa.
- Arm air resolution: arm_bands 10 (the most a 20-column arm allows; was 8).
- In-step linearization about predicted volumes ("gas_network_predictor"):
  implemented, default off. With the low-stretch fabric the in-step error was
  already small (max 7 Pa, 95th 1.4 Pa at 160 Pa over 1.5 s) and the predictor
  did not reduce it (max 17 Pa).

Container checks (20 columns, 1 thread each, 1.2-1.5 s): 220 Pa, all changes,
momentum off: arms stay inflated (throats >= 0.98); 160 Pa, momentum off: one
arm slowly narrows to 0.41 by 1.5 s; 160 Pa, momentum on (spread or not): both
arms stay open (>= 0.97) and 5.4 vs 7.0 Newton iterations per step. No air
retries, no clamps. Behaviour at lower pressure is the user's next test.

## Why the momentum-flux runs barely move (2026-11-26)

User runs with the accuracy pass (220 and 160 Pa) were almost static. Isolation
in the container (160 Pa, 1.5 s, all else equal; torso top position):
momentum off sways to ~0.19 m; momentum on (spread or not) stays within
0.01 m; centrifugal term only moves; Coriolis term only (max 0.09 N per band)
stays within 0.01 m. The damping comes from the Coriolis term
-2 mdot L da/dt: the air flowing along a rotating tube, the 2MU w_dot' term
of a fluid-conveying pipe (Paidoussis). For a cantilever discharging at its
free end it removes energy MU w_dot(L)^2 per unit time, which below the flutter
threshold makes the tube stable; with ~0.4-0.5 kg/s through a 3 m tube it
damps a sway in well under a second. Its sign and magnitude follow from the
derivation (force on the pipe -2 M U Omega x t per length); the earlier sway
had neither term. `momentum_flux: {"coriolis": false}` / `{"centrifugal":
false}` switch the parts off for diagnosis only.

Pressure scan with momentum on (container, 20 columns): 130 Pa static to 2 s
(torso top pressure ~96 Pa); 100 Pa both arms fold by ~0.6 s (throats
0.16-0.4), one reopens by 1.2 s and the torso top starts to move (~0.07 m). New air-chain-12in-p100-arms.json.

## Real product context and ambient wind (2026-11-26)

LookOurWay product specs (user): the 10 ft dancer fits the 12 in blower;
12 in blower 3280 rpm, 2800 CFM, 280 Pa (the owner's manual lists 2100 CFM).
The 12 in geometry was right; the fan was weak (2100 CFM, assumed 220 Pa)
and later lowered further (160, 100 Pa) to get motion, which is outside the
product's range. 190T polyester taffeta listings: 47-57 g/m2 (model had
41 g/m2 silnylon).

Changes: air-chain-12in-lookourway-arms.json (Q_fan_max 1.3215 m3/s,
p_fan_max 280 Pa, quadratic curve shape assumed); armed profile surface
density 52 g/m2. Optional outside_air.ambient_wind: uniform horizontal wind
(mean + Ornstein-Uhlenbeck gusts, seeded) in the normal drag; default off.

Container check with the product settings (20 columns, momentum on, 1.4 s):
body pressure ~200-240 Pa; arms fold and recover within ~0.3 s cycles
(throats 0.01 -> 1.0); the body swings (top up to 0.76 m) and starts to bend
locally by 1.3-1.4 s (17 deg over 0.19 m, torso throat 0.92); no full body
fold yet in 1.4 s. With the Coriolis term off the body moved less (top 0.09 m
at 0.6 s, 0.06 m at 1.0 s), so the damping is not what prevents folds here.

## Arm-fold pressure spikes; porous fabric (2026-11-27)

User's 5 s run at product settings: 42 steps above 600 Pa (max 4770 Pa), all
in folded arm bands, while the fabric felt at most ~770 Pa. An arm fold closes
a throat within one or two 4 ms steps; the air column behind it surges
(inertia and compressibility). The in-step network response was linearized at
the start-of-step throat openings, so the fabric only met the surge at the
next step, as an impulse.

- Throat predictor (`gas_throat_predictor`, default on): the in-step response
  is computed with throat areas extrapolated over the step from the previous
  step's rate (clipped to 0.25-1.5x the current area and the area floor).
  Container, 2 s at product settings: max |p| 1018 -> 605 Pa, steps > 600 Pa
  8 -> 2, max felt-vs-replay error 1183 -> 760 Pa (median similar, 95th 277
  -> 354 Pa).
- Trapped-air term (`gas_trapped_threshold`, default 0.5): a band whose network
  self-stiffness is mostly its own sealed compressibility gets the nonlinear
  gas law in C-IPC for that share (w (-ln V/V0 + dV/V0), w = s m R T) instead
  of its tangent; the remaining quadratic is re-projected to PSD.
  Set_Gas_Network_Trapped, needs a JGSL rebuild. Energy and gradient checked
  against the analytic form and finite differences (7e-7). It did not trigger
  in the container tests (no band that isolated at the start of a step).
- Porous fabric (optional, `wall_permeability_m_s` at
  `wall_permeability_ref_pa`, default 0 = airtight): Darcy leak through each
  band's fabric area, band density out / ambient in, in the implicit air
  residual and the network response; records `wall_leak_kg_s`. Example: a
  polyester taffeta (LD-100) is specified at 32.2 cfm/ft2 (0.16 m/s at 125 Pa).
  Sensitivity configs: ...-leak02 (0.02 m/s) and ...-leak08 (0.08 m/s).

Body: ~220 Pa (5-95 %: 191-250 Pa) at ~1230 CFM through-flow. The wrinkling
moment pi p r^3 / 2 is ~1.2 N m; the gravity moment of the upper body
(fabric, arms and the air moving with it, ~0.2 kg) at the observed 0.76 m sway
is ~1.1 N m, so the body sits at the wrinkling threshold and only bends
locally. Anything that lowers the body pressure (leakage through the fabric,
a softer fan curve) moves it past the threshold.

## Sway plane and initial bend direction (2026-11-27)

All earlier runs bent the tube initially toward +x, the plane of the arms,
which keeps the model mirror-symmetric front-to-back. tube.py now takes
`--initial-bend-azimuth` (degrees from +x toward +z; profile key
`initial_bend_azimuth_degrees`, default 0 as before). Container check
(product settings, bend 1 deg toward 45 deg, 1.25 s): the motion still goes
into the arm plane (top x 0.88 m, z -0.04 m), so the left-right preference
comes from the model's dynamics (asymmetric arm folds and their jets), not
only from the seed. Real armed dancers fold mainly front-to-back.
[Inference] A candidate missing feature is construction: dancers are commonly
sewn from front and back panels joined by seams down the sides, where the
arms attach; doubled fabric and stitching there stiffen side-to-side bending
(the seams are at the extreme fibres for that plane and on the neutral axis
for front-to-back bending).

Large initial bends: the centreline arc bend stretches the outer fibre by
r*theta/L (2.2 % at 25 deg for the 12 in, 10 ft tube), past the 1.02 stretch
limit, so C-IPC had no feasible start and looped on "backtracking DBCAlpha for
inextensibility". The bend now keeps the outer fibre's length and shortens the
inside (radius = tube radius for profile runs; 0 reproduces the old bend),
and the arms are carried with the torso's local frame at their slots (rotation
plus the shortening factor there) instead of being bent, which stretched the
arm lying outside the bend. Largest edge stretch of the armed mesh: < 0.2 %
at 25 deg toward an arm, 0.9 % toward the front, 1.3 % at 35 deg.

## Pressure spikes: exact band volumes and a consistent air replay (2026-11-27)

Symptom (all 4 s armed runs): band pressures of 1-7 kPa, sign alternating
step to step, almost only in the arm bands and the top torso band.
Diagnosis (p100 bend 40 run, 960 steps): the pressure the fabric felt at the
end of each native step (p0 + S dV, the network response) and the pressure the
next air step computed for the same instant differed by up to 2.7 kPa, often
with opposite signs (felt +440 Pa, replayed -2291 Pa). Torso median 0.3 Pa;
arm 99th percentile 750 Pa. Every large case was an arm section cut off from
the torso (root throat 0.1-2.5 % open, tip outlet 6-18 % open) whose bands
changed volume by 5-20 % per step. Cut-off air has a stiffness of ~p_atm / V
(1 % volume = 1 kPa), so two small inconsistencies were enough:

1. Volume. The C-IPC gas term used V0 + sum n . dx with the load vectors n
   frozen at the start of the step and fabric triangles only. The air model
   measures the band's closed volume (fabric plus the planar fans over its
   end rings). In a folding band the two disagree by a few percent.
   Fix: Set_Gas_Band_Surface hands C-IPC each band's closed surface (the same
   triangles and ring fans); the energy uses V0 + Vs(x) - Vs(x0) and the exact
   gradient at every Newton iterate (Gauss-Newton Hessian, as before). Config
   "gas_volume": "exact" (default; needs the JGSL rebuild) or "linear".
2. Coefficients. The fabric was coupled to the air response computed with
   predicted throat and outlet areas, but the air step that followed re-solved
   the step with the end-of-step areas (an arm throat can go from 0.1 % to
   2.5 % open in one step). The air then had a different history from the one
   the fabric felt. Fix: AirChain.step(..., use_pending=True) (network
   coupling) advances with the coefficients the native step was coupled to,
   starting Newton from the linear prediction, to the measured end volumes.
   Records carry `coupling_mismatch_pa` (replayed minus felt, max over bands).

## Wall suction at narrowings (2026-11-27)

The band model gives every fabric face its band's static pressure. At a
narrowing the air speeds up and the wall there sees a lower static pressure
(Bernoulli); that suction pulls a narrowing further shut and is the
flow-limitation / collapse mechanism of collapsible tubes (Shapiro 1977;
Grotberg & Jensen 2004) and the "shift between static and dynamic pressure"
of the air-dancer patent (US 6,186,857). In earlier runs, where a torso ring
reached 10-15 % of its open area, the suction was 300-330 Pa against band
pressures of 60-180 Pa: the wall should have been under net suction, but the
model pushed it open.

Model (GAS_BANDS.h, implicit C-IPC energy; config "wall_suction": true by
default, needs the JGSL rebuild). Every mesh ring in a throat window (torso
rows at the arm slots excluded) carries
  A(x)  = open area along the local flow direction (centroids of the
          neighbouring rings), sign fixed at the start of the step
  s(A)  = K(A) (1/A^2 - 1/A_ref^2) for A < A_ref (A_ref: the owning band's
          mean section V/L), else 0
  K(A)  = K0 L(A0)/L(A), K0 = Q^2/(2 rho_up), L = the chain's throat loss
          (Weisbach contraction + friction)
  E(A)  = -ell * integral_A^A_ref s, ell = the ring's tributary length
so the ring is pulled inward by s acting on its tributary wall. K(A) lets the
flow follow the throat law at the held pressure drop as the ring closes, so
the suction stays near Cc^2 times that drop instead of growing like 1/A^2 at
frozen flow. No Hessian contribution (negative / indefinite); the line search
sees the energy. Records: `wall_suction` {rings, max_suction_pa, throat,
area ratio} at the start of each step.

Checks: C++ suction matches air_chain.wall_suction_pressure to 2e-12 Pa on a
pinched, perturbed armed mesh; energy gradient vs finite differences 1e-7.
Suction only amplifies an existing narrowing: in the p100 container case
(fan near shutoff, tube dynamic pressure ~20 Pa, no ring below 98 % open)
it stayed below 0.2 Pa.

Fine-mesh comparison config: air-chain-12in-lookourway-arms-fine.json with
tube.py --columns 32 (4366 vertices, 96 torso + 2 x 17 arm bands).

Outlet contraction (same date). The outlet law used a fixed Cd_out = 0.6,
right for a sharp vent (the half-closed flat head cap: Weisbach gives 0.65)
but not for an open tube end such as the arm tips (no vena contracta, Cc ~ 1),
which it throttled by ~40 %. Outlets now use the throats' Weisbach law,
Cc = Cd_out + (1 - Cd_out) sigma^3 with sigma = outlet area / the outlet
band's mean section ("outlet_contraction": "weisbach" default, "fixed" for the
old law; records carry `outlet_contraction`). Container, product settings
(head50, 40 deg start): body ~175-190 Pa (was ~200), arm static pressure
falling toward the open tips (e.g. 86 -> 48 Pa along one arm).

Product settings with exact volumes, suction and Weisbach outlets still stand
up (17 -> 8 deg lean in 0.7 s; suction acting only at the neck below the head
vent: ring 63 % open, 120 Pa). Fully open head (head100): body 143 Pa, also
straightens. By the hand estimate (collapse moment pi p r^3 against
~3 sin(theta) N m of fabric weight) the body creases from a 10-15 deg lean
only below ~100 Pa; the head-vent size (patent: smaller -> leans forward,
larger -> no cycling) and the true fan curve set where the real dancer sits.

Initial bend on finer meshes: at 32 columns the arm slot spans 4 torso rows,
bends with the torso, and departs from the rigidly carried arm by under a
millimetre, which stretched the 2.7 cm root strip by 3.6 % at 40 deg (past the
1.02 limit). carry_arms_rigidly now fades that offset into the arm over about
one arm diameter: largest stretch at 40 deg 0.67 % (32 columns), 0.49 % (20).

## Suction bound and step control (2026-11-27, after the first suction runs)

First 4 s suction runs (head50/head75/head100, 20 columns; head50 fine):
recorded suction reached 0.8-0.9 MPa; most pressure spikes (15/20, 17/23,
49/59) came within 3 steps of a suction over 2 kPa; head100 stalled at frame
50 (Newton iteration 12736, step ~1e-11, gradient-descent fallback). Median
suction was physical (65-87 Pa).

Cause: K(A) was referenced to each ring's own start area (along the local
ring-to-ring direction), while Q is the chain's flow through the throat's
area. A ring folded nearly shut inside a still-open throat got Q^2/(2 rho A^2)
with A -> 0. Fix: K(A) = K0 L(A_t)/L(min(A, A_t)) with A_t the chain's throat
area (and K0 capped by the low-Mach jet speed), so the suction is bounded by
about max(throat dynamic pressure, Cc^2 x the drop across it). The energy
integral is split at A_t (kink in K): Simpson below, closed form above; FD
gradient check 1e-9 (was 1.7 % with a single Simpson range).

Remaining spikes (container head100 after the bound) were all arm bands
changing volume 2-4x within one 4 ms step (collapsing flat with the open tips
at near-ambient pressure, then re-opening): the in-step air response is linear
in dV, so the fabric felt +41 kPa where the air was at -57 Pa. Step control
(tube.py + AirChainAdapter.check_step, Save/Restore_Mechanics_State in
GAS_BANDS.h): after each native step a trial air step (on a copy) gives the
pressure for that motion; if it differs from what the fabric felt by more
than max_mismatch_pa (100), the shell state (positions, x0, v, g, m, barrier
stiffnesses) and the adapter state are restored and the step is redone as two
halves, up to max_halvings (3, i.e. dt/8). Config "step_control":
{"max_mismatch_pa": 100, "max_halvings": 3} (default) or false. Metadata:
step_control_rejections and the rejected steps.

## Collapsed bands and an absolute suction bound (2026-11-28)

Review of the step-control runs (head50 strict, head100 relaxed/strict) and
container ablations (open head, to ~0.85 s): with the air momentum loads off
the open-head body does not move (17 -> 10 deg, round, peak 266 Pa); with
suction off it whips as with everything on (to 61 deg), crease to 4 %, peak
1615 Pa (2967 Pa with suction). The open-head motion is fire-hose flutter:
no head cap, so no pressure tension, against rho A u^2 = 15.6 N (fabric
weight ~2 N); the half-closed head (9.7 N, cap tension) stays below onset.
Remaining spike types: (a) torso below a choking crease at 400-480 Pa at full
volume, about the inertial rise of the moving air column (rho L du/dt);
(b) flattened arm-tip pockets (1-16 % volume) at -0.4..-1.6 kPa; (c) suction
amplification.

Collapsed bands (ChainParams collapse_volume_fraction = 0.1, implicit only):
the air's state uses V_eff = sqrt(max(V, 0)^2 + V_c^2), V_c = 0.1 V_rest.
Open bands are unchanged (V_eff/V - 1 = 0.5 % at rest volume); a flattening
band's pressure stops responding to squeezing (dV_eff/dV 0.98 at half
volume, 0.71 at V_c, 0 when flat) and follows the flow through it. The
in-step response is converted to measured volumes (S x dV_eff/dV) and checked
against the following air step (finite differences, 0.2 %, open and flattened
band). Geometry (sections, inertances, suction reference) keeps the measured
volume. The trapped-air term is kept off collapsing bands (slope < 0.9). The
felt pressure now uses the exact closed-volume change C-IPC used. Records:
`collapsed_bands`.

Suction cap: in addition to (p_up - p_dn)+ + q_up, the suction peak is capped
at the blower's shutoff pressure (config suction_cap_pa, default p_fan_max):
in steady flow the dynamic pressure anywhere cannot exceed the total pressure
the blower delivers, and unlike the band pressures this bound cannot feed on
a spike.

## Energy audit of the momentum loads (2026-11-28)

User: the fold/recover behaviour appears (head84-90 sweep) but the figure
whips far more violently than its pressure and flow should allow. Per-step
energy ledger added to the records (`energy_j`: work on the fabric by
pressure, momentum (and its Coriolis part), suction, gravity; fabric kinetic
energy; blower input p0 Q). Container, head90, relaxed step control:

- Jet face speeds: the turning force used the throat jet speed (median
  24-27 m/s in the VM sweep runs, up to the 103 m/s low-Mach cap) instead of
  the conveyed flow speed (~13 m/s). Momentum work on the fabric reached
  150 W against a blower input of 139 W (0.62-0.72 s); fabric KE 10.9 J.
  Fix: face_speed 'section' (interior faces at the mean section of their two
  bands, pipe-theory U; a jet's excess momentum is the Borda-Carnot loss
  already in the throat law); outlets keep their jet, capped at
  sqrt(2 p_fan_max / rho) (21.6 m/s at 280 Pa).
- Missing energy reaction: with section speeds the turning term still did up
  to 199 W and the Coriolis term -119 W: ~80 W net into the fabric, in line
  with pipe-flow theory for rho A U^2 ~ 15 N, but the air never paid for it
  (same flow and outlet energy): energy created. Fix (momentum_flux
  energy_feedback, default on): the net momentum power on the fabric
  (smoothed ~20 ms) is charged to the blower as an extra pressure P/Q
  (chain.fan_extra_pa, clipped to [-0.25, 1] p_fan_max), so a whipping figure
  lowers its own flow. Global (at the fan) rather than where the work is
  done: an approximation.

## Added-mass carry: the hidden energy source (2026-11-28)

User: head85@210, head90@210 and head85@158 (2100 CFM) cycle repeatedly but
3-4x faster and far more violently than the video; asked for a review of the
remaining pressure/physics issues and a second look at the flattened-band
fix.

Energy balance of the VM runs (4 s, work on the fabric from the records;
gas work as the backward-Euler end pressure times the band volume change,
which matches the air side's own p dV within 1-2 W; `momentum` already
includes its Coriolis part):

| run | gas | suction | momentum | gravity | drag | sum |
|---|---|---|---|---|---|---|
| 158pa-head80 | 10 | 2 | 9 | 0 | -39 | -18 J |
| 210pa-head85 | 23 | 8 | 45 | 1 | -127 | -50 J |
| 210pa-head90 | 32 | 9 | 34 | 1 | -149 | -73 J |
| 158pa-head85 | 20 | 6 | 32 | 2 | -100 | -40 J |
| 210pa-head50 | 4 | 0 | 0 | 0 | -1 | +2 J |

Every load that the ledger knows about takes energy out on balance, yet the
oscillating figures keep 3-6 J of fabric kinetic energy and spin up from
0.2 J to 6 J within 0.8 s while those loads net ~1 J. Something outside
the ledger was supplying 15-40 W.

Cause: the outside-air term (normal_air.py). The fabric's own mass is
0.19 kg (52 g/m2 x 3.66 m2); the added mass of the inside and outside air
is about 3x that, so this term dominates the inertia. It started each step
with the air moving at the wall velocity along the *new* vertex normal
(n_new . v). Two ways this creates kinetic energy from nothing:
  * normals turn (travelling crease, whip): the fabric's tangential velocity
    becomes air normal velocity;
  * a band refills (internal added mass grows ~sqrt(V)): the new air starts at
    the wall speed instead of being accelerated by it.
Diagnostic `outside_air.added_mass_injection_j` (air kinetic energy at the
start of a step minus at the end of the last). Container A/B, head85@210,
40 deg start, relaxed step control, first 1.2 s:

| | velocity carry (old) | momentum carry (new) |
|---|---|---|
| added-mass injection | +33 J (from 0.7 s, during the first fold) | -3 J |
| momentum / gas / suction work | 16 / 5 / 3 J | 20 / 4 / 2 J |
| drag | -30 J | -8 J |
| peak fabric KE / air KE | 4.9 / 4.5 J | 3.3 / 1.2 J |
| first-fold lean peak, head speed | 86 deg, 9-10 m/s | 66 deg, 6-7 m/s |

No step in either run went above 400 Pa (largest 370 / 208 Pa).

The injection balanced the drag almost exactly: that was the hidden source.

Fix (outside_air `added_mass_carry`, default 'momentum'): the air keeps its
own momentum P = m_old (n_old . v) n_old across the step boundary; its
velocity along the new normal is P . n_new / max(m_old, m_new). Air that
enters a refilling band (axially, with no normal momentum) is accelerated by
the wall; air that leaves a collapsing band takes its momentum with it (the
rest keeps its speed). This never creates energy; for a smooth motion it
differs from the exact added-mass Lagrangian by O(dt) (slightly
dissipative). 'velocity' restores the old behaviour. The previous normals
are part of the step-control snapshot. Python only, no rebuild.

Flattened-band "transparency" (second review): not implemented. The kPa
readings sit in bands with V ~ 0, where the air acts on the fabric only
through dV_eff/dV = V/V_eff ~ 0 (VM runs: largest raw |p| 0.8-2.4 kPa, but
the force-carrying p dV_eff/dV peaks at 0.4-0.9 kPa, and steps above 400 Pa
halve). Making the band follow its neighbour would either break mass
conservation or move mass between bands, changing the flow through the
pinched throats that drives the kink, to clean up a number that hardly
acts on the fabric. Records and peak statistics should quote the
force-carrying value for flattened bands instead.

## Direction-change (bend) loss (2026-11-29)

User: real dancers re-stand through a completed fold (the crease travels up
and leaves through the head, leaving the figure upright). In the -amc runs
the crease forms at ~0.55-0.6 of the torso, travels to ~0.9 in 0.4-0.5 s
(video speed) but fades out below the head with the body still leaning
20-40 deg, and a new crease forms at once. The crease leaks: 12-45 % open,
it still passes 50-70 % of the blower flow with 3-60 Pa across it (body
80-110 Pa), so the air below never re-pressurizes and straightens the tube.

Missing term: the throat law charged narrowing (Borda-Carnot from the vena
contracta) and wall friction only. Air turning a corner separates and
contracts even at full section; Weisbach's elbow coefficient
zeta = 0.9457 sin^2(phi/2) + 2.047 sin^4(phi/2) (~1 at 90 deg, ~3 at
180 deg). Added as `bend_loss` ('weisbach' default, 'none' = old law):
  * phi_j = angle between the band axes at the two ends of a window of
    `bend_window_diameters` (1) rest tube diameters centred on throat j,
    walking upstream and downstream along the throat's own branch (BendWindows);
  * the throat's share is its spacing over the window's total spacing, so a
    sharp 90 deg kink costs 0.985 in total on 32, 64 or 128 bands, and smooth
    90 deg bends cost 0.45 / 0.22 / 0.11 at R/D = 1 / 2 / 4 (textbook
    smooth-bend values are of this order);
  * added beside the friction term, i.e. referenced to the throat's local
    section: a flattened crease turns fast air, so the loss there is large.
  * Arm roots: the junction turn (~60 deg between band axes) gives K ~0.27
    total at rest, a small permanent branch loss.
Not added to the wall-suction law (suction is the Bernoulli drop at a
narrowing; separation at a bend is a loss, not a suction).
Records: `bend_turn_deg`, `bend_loss_k` per throat.

## Fabric mechanics: tension-field membrane and hysteresis (2026-11-30)

Review finding: after a fold the inflated torso held smooth 50-65 deg arcs
(R 1.9-4.9 m) with the inside of the bend compressed 12-22 % in plane.
C-IPC's Neo-Hookean membrane (E t = 26 N/m) pushed back with ~5-7 N/m there,
more than the pressure-induced axial wall tension (estimated 1-3 N/m). Real
woven fabric wrinkles at almost no stress (B ~ 1e-6 N m, wrinkles far finer
than the 5 cm mesh). The compression stiffness acted as a hardening spring:
long smooth arcs instead of a localized kink, and ~0.3 J stored per arc that
flung the body past vertical on re-erection. Nothing in C-IPC dissipated
energy in the fabric either (~40 % of the model's dissipation was numerical).

C++ (cipc_gas_bands/FABRIC.h, installed by patch_cipc_gas.py; rebuild JGSL):
  * Tension-field (relaxed) membrane: principal stretches s_a >= s_b of the
    mesh deformation; natural width w(s) of a strip in uniaxial tension
    (d psi/d s_b = 0). Taut (s_a > 1, s_b >= w(s_a)): C-IPC's Neo-Hookean;
    wrinkled (s_b < w(s_a)): U(s_a) = psi(s_a, w(s_a)); slack (s_a <= 1): 0.
    C1 across regions, rigid-motion invariant, identical to C-IPC's NH when
    taut (relative difference 6e-13). Hessian by the analytic eigensystem of
    isotropic energies (stretch, twist, flip, out-of-plane modes), exact at
    repeated stretches. The 2 % upper barrier is unchanged.
    Smoothed (default width d = 1e-3 in stretch): A = 1 + sp_d(a - 1),
    B = b + sp_d(w(A) - b), psi(A, B), sp_d = softplus. The sharp form is
    only C1; its Hessian jumps when elements switch taut/wrinkled/slack, and
    in a moving tube Newton needed 20-30 iterations per step (Neo-Hookean
    ~9). The smoothed form is C-infinity, matches the sharp one to 1e-5 when
    taut and leaves <= ~0.01 N/m stress at the boundaries (operating
    tensions 1-15 N/m). Profile key fabric.tension_field_smoothing (0 =
    sharp).
  * Hysteresis (default damping): internal friction proportional to the
    lagged principal tension, dissipation mu_h sum_i tau_i^n |de_i/dt|.
    Rate independent like yarn friction. Load-unload recovers
    RT = (1 - mu_h)/(1 + mu_h); woven polyester filament fabrics RT = 63-74 %
    (Singha & Behera, IJFTR 43 (2018) 53-58, Table 3) -> mu_h = 0.18
    (RT 0.69). No dissipation in rigid motion or in the wrinkled direction.
    All damping acts on the strain increment along the step-start principal
    directions, de_i = N_i^T (C - C_n) N_i / 2: smooth, rigid-motion
    invariant, no ordering of singular values. (A first version used sorted
    principal stretches; in a pressurized tube hoop and axial stretch are
    nearly equal and swap order constantly, which put kinks in the energy and
    stalled Newton.) Default form 'lagged': friction viscosity lagged on the
    previous step's strain rate, c_i = mu_h tau_i / max(|de_i/dt|, 1e-4/s), a
    positive quadratic (never adds energy; Newton converges as before). On
    smooth load-unload cycles of 0.5-3 s and 0.1-0.5 % amplitude it
    dissipates within ~1 % of exact rate-independent friction. 'implicit'
    form: IPC-style mollified |de| inside the step (exact within the step,
    linear Newton convergence, ~2.5x more iterations).
  * Optional viscous (Rayleigh, stiffness-proportional in stretch space)
    damping, beta in s (off by default: a viscous model's loss grows with
    frequency and would over-damp the arms' flapping).
  * cipc_gas_bands/test_fabric.cpp: standalone FD gradient/Hessian checks in
    taut, wrinkled, slack and equal-stretch states, rigid-motion invariance,
    region continuity, and the model's RT (0.695 for mu_h = 0.18).
tube.py: profile key "fabric" {membrane, hysteresis, hysteresis_stretch_eps,
viscous_beta_s}; defaults tension-field and mu_h = 0.18 for woven fabrics;
--membrane-model, --fabric-hysteresis, --fabric-viscous-beta;
Set_Fabric_Step_Start before every native step (step control included);
metadata "fabric_mechanics". A JGSL without the patch stops with a message
unless --membrane-model neo-hookean --fabric-hysteresis 0.

Throat loss at pinched, turning creases (reviewed, unchanged): the bend
loss is added to the contraction (Borda-Carnot) term with both referenced to
the local section. Weisbach treats the elbow loss as a contraction of the
stream; compounding the two contractions (Cc_area x Cc_turn) gives a larger
loss than the sum, so the sum is not a double count but the lower of the two
standard combinations. Kept.

Contact friction (not changed): the profiles use 0.1; published fabric-on-
fabric values for woven fabrics are mostly 0.2-0.5 and coated faces can be
higher. No measured value for this fabric; a sensitivity run is suggested.

## Head and arm openings from the product (2026-11-30)

User's visual samples of a 10 ft variant: both the head and the arm openings
carry a small rounded ring that narrows them by about 20-25 % in radius at
most. Midpoint 22.5 % -> opening radius 0.775 of the tube radius, area
0.775^2 = 0.60 of the section.
  * Head: profiles ...-arms-head60-mu010.json (outlet_area_ratio 0.60, flat
    annular cap); head56 (radius 0.75) and head64 (radius 0.80) bracket it.
  * Arms: armed_geometry adds a flat annular lip at each arm end in the plane
    of the last ring (arm['lip']; one ring at 20 columns), arm setting
    outlet_radius_fraction (default 0.775; 1.0 = open end as before),
    tube.py --arm-outlet-radius-fraction. The lip belongs to the arm's last
    band; the outlet loop (layout.arm_outlet_ring) is the inner lip ring, so
    the band volume, outlet area and momentum outlet face use it. Lip vertices
    take the arm's air-column radius for the added mass and move with the arm
    in the initial bend.
  * Check (head60, 20 columns): head outlet 0.0434 m^2 (0.60 x 0.0730),
    arm outlets 0.0082 m^2 each (0.60 of the 9-gon arm section). Outlets total
    ~82 % of the torso section (Gazit patent: slightly smaller than the
    torso). Before: head85 + open arms ~116 %.
  * Ring stiffness/mass not modelled (the ring is fabric like the rest).

## Rigid base collar (2026-12-01)

Commercial dancers are sleeved over the blower outlet in various ways, often
over a short rigid band. The model's base was a single fixed ring (the inlet),
which acts as a hinge: in the k20000 runs the re-inflated column tilted
16-28 deg about a hinge just above that ring. tube.py --base-collar-height H
(m) fixes every torso ring up to H above the inlet (a rigid 3-6 in band,
0.076-0.152 m), rounded to whole mesh rows (5.08 cm at 20 columns: 3 in -> 2
rows = 4 in, 6 in -> 3 rows); the initial bend starts at the collar top, so the
collar stays vertical; the fixed vertices are checked like the inlet ring
(geometry.base_vertex_indices, metadata geometry.base_collar). Default 0 (the
inlet ring only, as before).

## Blower speed ramp (2026-12-01)

Cros et al. (2012) raise the blower speed quasi-statically and report the onset
speed; the coupled runs started impulsively (air at rest, blower at full
setting: 2370 Pa at the base of the 2.9 cm tube in the first step, against a
1070 Pa operating point). ChainParams fan_ramp_s, fan_speed_start and
fan_ramp_shape ('smooth' = smoothstep, or 'linear') give the blower a relative
speed n(t) from fan_speed_start to 1 over fan_ramp_s, then held. The fan curve
follows the affinity laws, Q(p; n) = n Q(p/n^2) (shutoff n^2 p_fan_max, free
flow n Q_fan_max), for the quadratic law and for a tabulated fan_curve. The
speed is evaluated at the end of each air interval (the implicit state), the
same in predict_response and in the step it predicts; AirChain.time is part of
the chain state, so step-control retries restore it. Records carry fan_speed.
Default fan_ramp_s = 0: full speed from the start (unchanged behaviour).

## Air pre-flow and wall flow loads (2026-12-01, experimental)

preflow_s (config, s): before the first coupled step the air runs through the
held initial figure at the blower's t = 0 speed (fan ramp start) until steady;
the mass ledger and air time restart at 0. Removes the start-up surge (Cros
2.9 cm tube: first-step base gauge 576 Pa, steady, against 865-2370 Pa).

wall_flow_loads (config: true or {static_pressure, wall_shear}; default off).
The band pressure is a plenum (total) pressure: the open outlet discharges the
last band as from rest, so that band sits at ~1/2 rho U^2 (Cros tube at 24 m/s:
372 Pa against 349 Pa dynamic pressure) where a pipe's wall static pressure is
ambient, and no wall shear reaches the fabric. In pipe theory the friction
shear builds the wall tension T = pA that cancels the internal pressure's
p A w'' on a bent wall (leaving M U^2 w'').
- wall_shear: Darcy traction (f/4) q perimeter length along each band's flow
  direction (explicit, spread by area). Cros 2.9 cm, 1 s ramp: onset 29.2 m/s
  against 27.2 m/s without it.
- static_pressure: wall pressure p - q in the native step (q = 1/2 rho U^2 at the
  band's rest section, capped at max(p, 0); handed over with the network
  response; the narrowing's extra suction stays the wall-suction model's). As a
  lagged body force it drove a kPa oscillation of the film's breathing mode at
  the Cros scale (1 ms period vs 4 ms step); implicit it runs, but the upper Cros
  tube (wall pressure ~10-20 Pa) crumpled at 12 columns. Not validated.

momentum_flux.centrifugal_scale (diagnostic, default 1): multiplies the turning
(centrifugal) band loads, outlet thrust included, before the Coriolis term is
added. For threshold sensitivity studies only (Cros isolation set 2).

Held-speed Cros checks (2.9 cm, 12 col, preflow; oscillation growth rate from the
tip's peak offsets): baseline 4.9 /s at 14 m/s, 6.9 /s at 18 m/s; wall_shear 2.5,
5.4 and 9.2 /s at 14, 18, 22 m/s (zero crossing ~10.6 m/s by extrapolation, against
~4.7 m/s baseline and 32.8 m/s measured; near the rigid-pipe theory the paper
quotes, about 1/3). static_pressure + wall_shear at 14 m/s: collapsed at 0.5 s
(wall pressure near the top ~6 Pa). neo-Hookean membrane instead of the tension
field: 4.2 and 7.7 /s (little change).

## Film membrane for the Cros profiles (2026-12-01)

tube.py: the default membrane is now Neo-Hookean for reference_family
cros-film-v1 (polymer film), tension field for woven fabric (unchanged). Set 5
(2.9 cm, 18 m/s, 10 deg start): tension field creased at mid-height in 0.18-0.20 s
also with 16 columns or 10x film bending stiffness; Neo-Hookean swung as a smooth
beam (tip to -0.47 m) before creasing at 0.48 s; Neo-Hookean + wall shear at 14 m/s
oscillated with growing amplitude and a continuous bent shape (period ~0.8 s, no
crease in 1 s), the onset behaviour Cros et al. describe. --membrane-model
overrides either default.

## Blower flow fluctuation (2026-12-02)

ChainParams fan_noise_rms, fan_noise_time_s, fan_noise_seed: the blower's
relative speed is n(t) = n_ramp(t) (1 + xi(t)), xi a seeded random signal with
rms fan_noise_rms and a Lorentzian spectrum of correlation time
fan_noise_time_s (64 random-phase sinusoids, 0.02/tau-20/tau Hz), a pure
function of time so retried steps see the same blower. By the fan laws the flow
fluctuates by ~xi and the pressure by ~2 xi. No published fluctuation level for
these blowers: 3 % and 6 % rms, tau 0.5 s are assumed values for sensitivity
runs. Motivation: with a steady blower the 10 ft model settles upright and stays
(F-47); real dancers keep bursting. Default 0 (steady blower).

## Outlet jet wander (2026-12-02)

momentum_flux.jet_wander_deg / jet_wander_time_s / jet_wander_seed: each outlet
jet leaves at a small, seeded random angle to the outlet axis (rms per lateral
axis, correlation time; same generator as fan_noise, a pure function of air
time). The jet reaction then has a fluctuating side component ~ mdot v theta:
at 210 Pa the head jet carries ~6 N of thrust, so 2-5 deg gives ~0.2-0.5 N at
the head. Motivation: blower fluctuation (fan_noise) only modulates pressure,
which is axisymmetric and cannot push an upright figure sideways; turbulent
jets, flapping outlet lips and separated flow give lateral loads the 1D model
lacks. No measured wander angle for these outlets: values are assumptions for
sensitivity runs. Default 0.
