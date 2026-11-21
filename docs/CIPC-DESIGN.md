# Air Dancer design on C-IPC

Team guide for the reduced-order airflow design, module ownership, and integration
checks. C-IPC handles fabric mechanics and contact; project modules handle tube
geometry, airflow, pressure loading, coupling, and visualization.

## 1. Application architecture

```mermaid
flowchart TD
    ConfigA["Experiment configuration"]
    subgraph ProjectA["Project-owned simulation"]
        GeometryA["Tube mesh and material regions"]
        GeometryStateA["Deformed air-channel geometry"]
        AirA["Reduced-order air and blower model"]
        LoadsA["Pressure and aerodynamic load assembly"]
        StepA["Coupling coordinator"]
    end
    subgraph SolverA["Existing foundation"]
        CipcA["C-IPC shell and contact solver"]
    end
    subgraph OutputA["Project-owned evaluation"]
        MetricsA["Physical and numerical diagnostics"]
        RecordsA[("Mesh frames and experiment records")]
        ViewerA["Playback and optional HW4 renderer"]
    end
    ConfigA --> GeometryA
    ConfigA --> AirA
    GeometryA -->|"Initialize mesh and boundaries"| CipcA
    CipcA -->|"Positions and velocities"| GeometryStateA
    GeometryStateA -->|"Volumes and restrictions"| AirA
    AirA -->|"Pressure and flow"| LoadsA
    CipcA -->|"Face normals and areas"| LoadsA
    LoadsA -->|"Nodal loads"| StepA
    StepA -->|"Advance one coupled step"| CipcA
    AirA --> MetricsA
    CipcA --> MetricsA
    MetricsA --> RecordsA
    CipcA --> RecordsA
    RecordsA --> ViewerA
```

### Implementation status

| Component | Current status | What remains |
|---|---|---|
| C-IPC mechanics/contact | Working WSL driver; coupon and short-time gravity/contact checks | Longer folded-tube behavior and contact-rich tube refinement |
| Tube mesh and cuff/floor boundaries | Profiled tubes with inlet/outlet indices and reference physical masks | Validation of deformed air-channel geometry |
| Material configuration | Executable fabric/Cros elastic references plus legacy modes | Broader sensitivity studies; optional specimen calibration |
| Air-channel geometry | Planned | Cell volumes, passages, outlet area, and handling of collapsed folds |
| Air and blower model | Standalone single chamber implemented and tested | Mesh/WSL integration, intercell restrictions, momentum, physical source inputs |
| Pressure/load assembly | Not implemented | Convert pressure and any separately modeled aerodynamic loads into consistent nodal forces |
| Coupling coordinator | Existing driver advances cloth only | Air-state update, force replacement, solver advance, failure handling, and coupling sensitivity |
| Recorded playback | Implemented | Add pressure/flow overlays, plots, comparison runs, and metadata |
| HW4 renderer integration | Optional | Frame playback |

Current entry points: [tube.py](../tools/cipc-validation/tube.py),
[geometry.py](../tools/cipc-validation/geometry.py), and
[visualize.py](../tools/cipc-validation/visualize.py). See the
[C-IPC workflow](../README.md) for setup and run commands.

## 2. Detailed coupling components

```mermaid
flowchart LR
    subgraph GeometryB["Geometry"]
        MeshB["Mesh positions and velocities"]
        ChannelB["Channel cells and passage geometry"]
    end
    subgraph AirB["Air state"]
        BlowerB["Blower pressure-flow boundary"]
        FlowB["Intercell and outlet flow"]
        MassB["Cell mass and pressure update"]
    end
    subgraph CouplingB["Loads and stepping"]
        ForceB["Triangle pressure traction"]
        AssembleB["Nodal force assembly"]
        CoordinatorB["Coupled step controller"]
        ShellB["C-IPC advance"]
    end
    subgraph EvidenceB["Evidence"]
        ChecksB["Mass balance and solver diagnostics"]
        ReplayB["Frames and pressure-flow histories"]
    end
    MeshB --> ChannelB
    ChannelB -->|"Volume and open passages"| FlowB
    BlowerB --> FlowB
    MassB -->|"Current pressures"| FlowB
    FlowB -->|"Mass fluxes"| MassB
    ChannelB -->|"Cell volumes"| MassB
    MassB -->|"Gauge pressures"| ForceB
    MeshB -->|"Normals and face areas"| ForceB
    ForceB --> AssembleB
    AssembleB --> CoordinatorB
    CoordinatorB --> ShellB
    ShellB -->|"New geometry"| MeshB
    MassB --> ChecksB
    ShellB --> ChecksB
    ChecksB --> ReplayB
```

### A. Air-channel geometry

Begin with a single open tube without arms. Assign material-coordinate axial
bands to fluid cells and wall triangles. Preserve these IDs as the tube folds.

Each step computes fluid-cell volumes, open passage areas, and outlet geometry.
Use a construction that handles nonplanar sections, collapsed folds, and
self-contact, with explicit errors for invalid geometry.

Start with one chamber, then add cells and connecting passages. Virtual surfaces
can close control volumes for bookkeeping; apply cloth forces only to physical
fabric surfaces.

### B. Reduced-order air model

Use a lumped, isothermal air network. For cell i:

```text
dm_i/dt = sum(incoming mass flux) - sum(outgoing mass flux)
p_i V_i = m_i R T
```

Here p is absolute pressure; wall loading uses gauge pressure relative to
ambient. Pressure responds to both mass flow and changing volume. Record the
temperature and operating pressure range.

Start with a specified inlet flow. Add a blower pressure-flow curve to relate
inlet flow to pressure as the tube deforms.

For multiple cells, select a resistance/flow law for the operating regime,
account for flow direction, and use mass flux consistently. Evaluate flow
inertance as part of model comparison.

### Operating point and air-update stability

Record tube geometry, ambient density/temperature, fan pressure-flow data,
attached-tube flow, and gauge-pressure range. Measure motion frequency from
the coupled results.

For a fixed-volume isothermal chamber, linearize net mass inflow F(p) around
equilibrium: `tau = V / (R T (-dF/dp))` when `dF/dp < 0`. Evaluate this timescale
from the fan/outlet law. Choose fluid substeps, implicit integration, or a
quasi-steady solve based on this timescale, and check conservation and timestep
convergence.

Derive throat-pressure corrections from a consistent flow/momentum/loss model.
Check local Reynolds numbers when selecting flow losses.

Start with impermeable fabric. To add leakage, fit a pressure-dependent mass
flux relation from permeability data with recorded test pressure, area, and units.

Geometry feedback links folding, passage restriction, pressure changes, and
fabric reopening. Evaluate its effect through matched comparisons.

### C. Surface loading

For uniform pressure on a triangle with outward unit normal n and area A:

```text
triangle resultant = (p_inside - p_ambient) A n
each vertex receives one third of the resultant
```

Keep pressure mapping consistent across cell boundaries and maintain outward
normals. Apply pressure to tube fabric, excluding the floor and virtual closure
surfaces. Account for inlet/outlet momentum and cuff reaction separately.

Stage 1 must include analytic outlet statics: a straight open cylinder under
uniform sidewall pressure has zero axial pressure resultant; a conical shoulder
has `F_z = p_g (A_torso - A_outlet)` for uniform pressure and the defined geometry.
Use these as load-assembly checks and an early open/restricted comparison.

Derive a control-volume momentum budget before assigning flow-induced loads.
Account for inlet/outlet momentum, boundary pressure, wall shear, blower reaction
and cuff reaction. Map flow-induced forces consistently with pressure traction
to avoid double counting.

Rebuild the load vector each step from gravity, current pressure, and any
separately derived aerodynamic terms.

Implement the load adapter through the upstream driver's `bodyForce` argument.
Check storage conventions, units, constrained vertices, and load replacement.
Validate timestep sensitivity for lagged pressure loads.

For a prescribed-pressure, physically capped test fixture, a conservative option
is pressure potential `E_p = -p_g V`. Implement matching gradient/Hessian and the
upstream incremental objective's timestep scaling; verify derivatives numerically.
Use this potential for uniform pressure on a physically closed fixture.
For open tubes or spatially varying pressure, use a corresponding surface-load
formulation. Record the selected formulation for each experiment.

Enclosed-volume Hessians can be indefinite. Document whether pressure curvature
is projected, approximated/dropped in a quasi-Newton method, or loads are lagged.
Use the selected strategy consistently with C-IPC's `projectSPD` path and line
search; verify gradients, solver residuals, and timestep sensitivity.

### D. Step coordinator

First implementation:

1. Obtain the current shell state and a valid fluid-channel geometry.
2. Advance the air state with conservation and positivity checks.
3. Assemble gravity plus pressure and any justified aerodynamic loads.
4. Advance C-IPC with those loads.
5. Record new geometry, pressure, fluxes, and physical/numerical diagnostics.

This is staggered coupling: loads are based on known geometry. Test smaller
timesteps and fluid substeps. If strong feedback causes coupling instability,
use coupling subiterations with rollback of trial air and shell states, or
implicit coupling. Commit simulation time once per accepted coupled step.

## 3. Implementation order

| Stage | Add | Required evidence |
|---|---|---|
| 0. Cloth setup | Reproducible configuration and quantitative diagnostics | Collapse, extension, bending, contact, pins; refinement of fold radius/location and solver residuals |
| 1. Prescribed loads | Pressure mapping and force/energy adapter | Open/shoulder axial resultants; derivatives/Hessian strategy; inflation/reopening; stretch and barrier-force distributions/sensitivity; no floor or virtual-cap loading |
| 2. One air chamber | Mass/volume pressure state and inlet/outlet flux | Conservation, venting, blocked outlet, changing-volume response; operating-point timescale and air-update convergence |
| 3. Coupled inflation | Chamber state drives C-IPC each step | Support/inflation under documented conditions; pressure and timestep histories; emergent motion |
| 4. Geometry feedback | Multiple cells and folding-dependent restrictions | Compare fixed versus dynamic restriction with matched inlet/material settings |
| 5. Research evaluation | Sweeps, ablations, video comparison | Pressure-flow-motion correlation, sensitivity, runtime, and failure cases |

Minimum useful deliverable: coupled inflation/deflation, reliable diagnostics,
and a clear comparison against prescribed or uncoupled loading.
Stretch goal: repeated emergent bending and reopening with evidence for the
chosen feedback mechanism.

Defer arms, seam mechanics, a full volumetric fluid solver, live native viewer
integration, and custom contact rewrites until the simple tube is understood.

Include collapse-to-reopening tests and pressure-work/volume checks before
fan coupling.

## 4. Research contribution and novelty

### What is inherited

[C-IPC](https://ipc-sim.github.io/C-IPC/) supplies shell/contact mechanics,
strain barriers, thickness handling, CCD, and nonlinear stepping. Material setup
uses the compliant-membrane and extension-limiting strategy in upstream examples.

### Proposed contribution

> Develop and evaluate a geometry-dependent reduced-order airflow coupling for
> a contact-rich inflatable fabric tube, using C-IPC as the structural backend.
> Test whether dynamic flow restriction changes inflation, bending, and
> reopening relative to matched prescribed-load and fixed-restriction baselines.

Useful matched comparisons:

- Prescribed pressure versus dynamic air state.
- Fixed restriction versus geometry-dependent restriction.
- One chamber versus multiple chambers.
- Open versus restricted outlet.
- Membrane stiffness and extension limiting varied separately.
- Mesh and timestep refinements with identical physical assumptions.

Record tip motion, height, inflation/volume, bottleneck geometry, pressure,
flow, mass-balance residual, extension, contact separation, and solver cost.
Analyze phase relationships between pressure, flow, and motion. For physical
comparison, record specimen dimensions, operating conditions, video, and
available flow or pressure measurements.


## 5. Engineering boundaries

- Keep project-specific code outside the upstream solver where possible.
- Pin C-IPC and document compatibility patches and transitive dependencies.
- Maintain explicit units, rest geometry, pressure conventions, and run metadata.

## 6. Work distribution and integration contracts

| Owner | Owns | Deliverable before integration |
| --- | --- | --- |
| Material/geometry | `geometry.py`, profiles, material initialization | Versioned specimen, mass/extension/bending/contact checks, mesh/timestep evidence |
| Air/fan | New standalone air module and tests | Conserved mass, fan/outlet equilibrium, restriction and prescribed-volume tests |
| Coupling | Driver step/state interface and load adapter | Prescribed inflation/reopening; stable section IDs, geometry validity, synchronized reset |
| Validation/visualization | Run harness, `visualize.py`, results | Matched comparisons, metadata, numerical failures and simulated-time playback |

The coupling owner coordinates changes to `tube.py`; other owners provide small
modules or configurations rather than editing that script simultaneously.
Agree these interfaces before coding the air adapter:

- Surface state: immutable topology, SI positions/velocities, tube versus floor
  masks, attachment vertices, simulated time and backend revision.
- Air geometry: persistent cell IDs, volume in m^3, passage area in m^2,
  outlet description, and explicit validity/failure status.
- Air state: mass in kg, absolute pressure in Pa, temperature in K, directed
  mass flux in kg/s; ambient pressure is specified separately.
- Load adapter: pressure reference, total per-vertex forces in N, force/energy
  formulation, gravity preservation and constrained-vertex treatment.
- Coordinator: accepted timestep, air substeps, rollback/reset ownership,
  diagnostics and failure record. Arrays must use one agreed vertex order.

Sequence: material and rigid-air work in parallel; prescribed-load gate; coupled
reset/conservation/fan-off checks; geometry feedback; matched experiments.
Use prescribed pressure for mechanics checks. Match boundary conditions and
operating points for airflow comparisons.

Definition of done: reproducible command and configuration, documented units and
assumptions, automated checks for the stated invariant, recorded failures,
and review by the adjacent module owner.

## 7. Material setup and measurements

The [reference models](AIR-DANCER-REFERENCE-MODELS.md) define the commercial-scale
fabric surrogate and Cros 2012 plastic-film reconstruction, including independent
material quantities, uncertainty cases, and numerical acceptance checks.
They allow implementation to proceed without new laboratory measurements.
Named reference profiles and independent material initialization are executable
through the tube driver. The [setup guide](../README.md#structural-verification)
provides the backend structural verification command. These are numerical
verification cases, not physically calibrated material results.

Existing driver defaults are 0.083 kg/m^2 surface density, 0.2 mm effective
thickness, 30 kPa membrane modulus, and an upper stretch limit of 1.06.
Keep these as a named legacy numerical baseline, not calibrated nylon or the
Cros specimen. A deliberately strain-limited approximation is permissible, but
must not silently replace either elastic reference.

The explicit v2 woven profiles use C-IPC's coupled isotropic cloth strategy.
Their base membrane scale is the native cotton template reduced by its
documented 0.1 factor, with a coupled upper singular-value barrier. This is a
cotton-shaped light-fabric surrogate, not a commercial-nylon calibration.
The stiff fabric v1 model remains an elastic control; its nearly upright
gravity response is not usable-cloth verification.

Do not equate numerical base compliance with the physical tensile curve.
Report the combined elastic/barrier response, its activation and upper bound,
and native stiffness adaptation. Barrier stiffness is volumetric (Pa):
surface stiffness is `kappa_s * t_native` in N/m. Near-bound probes showed that
varying native thickness also varied the adaptive surface cap despite equal
initial surface coefficients. The cloth adapter therefore fixes native
volume normalization to the source 0.318 mm, remapping mass, base elasticity
and bending. The input reference thickness and physical contact separation
remain distinct; film elastic initialization is unchanged.

The isotropic approximation has no lower strain barrier. Compressed triangles
may represent unresolved wrinkles, but extensive mesh shortening is not proof
of realistic cloth. Track rest-area ratio, axial/hoop material paths, grid
shear and folds alongside principal stretches. The predeclared weaker
0.01-factor case lost approximately 25% area on the coarse tube; the native
0.1-factor case retained approximately 95%. Require refinement, not just
descent or a visually plausible clip.

Native anisotropy is not a tension-only compression fix. Directional/frame
probes are recorded, but wrapped material-coordinate mapping is not verified.
Do not enable the native anisotropic preset for this tube as if it were
calibrated nylon or independent of its material-plane convention.

All compared modes now forward the actual accepted substep duration to the
native integrator. Use matched rest/initial geometry and record native time;
do not compare old legacy playback labels directly with new physical time.

Measure stretch distributions, extension-limiter contributions, and
barrier-coefficient sensitivity during inflation. Vary membrane stiffness and
extension limiting separately while holding geometry, bending, mass, timestep,
and contact settings fixed.

In the pinned hinge implementation, initialization stores
`k = E t^3 / (24 (1 - nu^2))`; bending energy applies its multiplier and geometric
weights. Use this implementation convention when setting bending stiffness.
The reference adapter includes the structured-mesh factor-of-three normalization
identified by its cylindrical bending energy/refinement check; do not infer
physical bending rigidity from the raw hinge coefficient alone.
`initialize_OIPC` sets contact activation and offset. Track mass, membrane,
bending, and contact parameters independently when changing thickness.

If physical specimens become available, obtain measurements using appropriate
procedures: ASTM D3776 (surface mass), D1777 (thickness), D5035 (directional/bias
tensile testing as applicable), D1388 (bending, with a method suitable for limp
fabric), and D737 (permeability with test pressure). Record coating, weave,
specimen orientation, cuff/seam mass and measurement uncertainty.
Until then, retain the reference assumptions and report sensitivity rather than
claiming product-specific material calibration.

### Upstream implementation references

- Revision: `9c6cbe3a5bef09a967ca8d420056adfafdf1fc9a`.
- Material strategy: `Projects/FEMShell/11_membrane_locking.py`.
- Load input: the shell driver's `bodyForce` stepping argument.
- Solver integration: hinge initialization and `projectSPD` Hessian handling.
