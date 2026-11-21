# Air Dancer oscillation: literature and comparison targets

Research date: November 18, 2026.

## 1. Main findings

The strongest project direction is a controlled investigation of **when a
flow-conveying soft tube becomes unstable, which kind of instability develops,
and which modeling assumptions change those predictions**. An animation alone
cannot establish those findings.

The literature contains several related but different phenomena:

| Phenomenon | What changes | Most useful references |
|---|---|---|
| Open-tube flutter | Small lateral disturbances grow into oscillation while the passage is initially open | [R1](#r1-sky-dancer-onset-2012); classical pipe references below |
| Collapse and reopening | A localized constriction separates inflated and deflated portions; subsequent pressurization moves or reopens it | [R2](#r2-upright-collapse-and-intermittency-2009) |
| Intermittency and multistability | Motion switches between relatively stationary and fluctuating states | [R3](#r3-pressure-time-series-and-multistability-2020) |
| Folded static equilibria | Flowing tubes settle into nonvertical, sharply folded configurations | [R4](#r4-hanging-tube-zig-zag-equilibria-2022) |
| Constrained pneumatic self-oscillation | A prescribed kink and pneumatic circuit generate repeated switching | Related-mechanism references below |

These are not interchangeable benchmarks. In particular, a hanging tube is not
an upright tube, and static divergence is not oscillatory flutter. Observing
irregular motion is also not, by itself, a demonstration of mathematical chaos.

**Full-text findings that materially change the comparison plan:**

- The 2020 pressure dataset is for a **hanging**, 1.10 m tube, not an upright
  dancer. Its model explains switching statistics using competing stochastic
  processes; it is not a predictive fluid-shell simulation.
- The 2022 hanging-tube paper already measures inflated fold torque. Its
  fixed-joint model predicts oscillation regimes that the authors explicitly
  did **not** observe experimentally, attributing the difference to movable
  folds. This is a more specific comparison opportunity than claiming that
  reduced models or pressure-kink feedback are new.
- The 1970 paper contains **both theory and experiments**, including upright
  air-conveying tubes. The supplied 1969 report is its extended predecessor,
  not an independent experiment: it adds a numerical standing-tube threshold
  table and specimen details. These provide a stronger first quantitative
  benchmark than a digitized figure alone.
- Classical theory does not simply ignore internal pressure: its uniform,
  open-ended model combines pressure and axial tension in a particular way.
  Cross-section deformation, nonuniform prestress, damping representation, and
  source response must be separated before explaining a discrepancy.
- The 2025 study demonstrates **both silicone tubes and heat-sealed TPU-film
  pouches**, with extensive component measurements and public data/code. Its
  numerical mechanism model prescribes pressure-like stiffening rather than
  solving airflow. It supplies component tests, not a free-tube stability
  boundary or a quantitatively validated pressure-shell solver.

For a short reading route, start with [R8](#r8-vertical-standing-versus-hanging-tubes-1970),
[R1](#r1-sky-dancer-onset-2012),
[R4](#r4-hanging-tube-zig-zag-equilibria-2022), and
[R13-R14](#r13-constrained-kink-driven-pneumatic-oscillation-2025), then use the
[data shortlist](#9-data-and-reading-shortlist) to choose a comparison target.

## 2. Scope and evidence quality

This is a targeted literature search and full-text review, not an exhaustive
systematic review.
Searches covered air/sky dancers, air-conveying soft tubes, pipe-conveying-flow
instability, collapsible-tube oscillation, pneumatic kink oscillators, and
inflated-beam mechanics. Citation following emphasized the Cros experimental
series and the theoretical works it compares against. Recent-paper searches
extended through the research date; failure to locate a paper is not evidence
that it does not exist.

The supplied local PDFs now cover R2-R4, both R7 papers, R8 and its 1969 report,
R9, both R10 papers, the R13 article and supplement, R15-R16, and the Bertram
and Kounanis papers in R17. The scanned 1969 report was read through local OCR;
its threshold and air-specimen tables were additionally checked against page
images. OCR equations and graph coordinates are not treated as exact numerical
transcriptions. R1 was read in full from the previously supplied chapter.

Evidence labels used below:

- **Full/selected primary text:** the relevant paper text was read, with the
  extent specified.
- **Primary abstract:** conclusions are limited to the authors' abstract or
  repository description.
- **Metadata:** title, date, authors, or identifier verified; not verification of
  the paper's technical claims.

Page citations identify printed/article pages, with PDF pages where they differ.
Full-text access does not mean the equations have been rederived, every plotted
curve digitized, or the authors' programs reproduced. The lower-priority works
not supplied retain their earlier limited evidence labels. Public data
availability is distinguished from downloading, executing, or reproducing it.

## 3. Highest-priority direct experiments and data

### R1. Sky Dancer onset (2012)

**Anne Cros, Jesse Alexander Rodriguez Romero, Fernando Castillo Flores.
"Sky Dancer: A Complex Fluid-Structure Interaction."** In *Experimental and
Theoretical Advances in Fluid Dynamics*, pp. 15-24.
[DOI: 10.1007/978-3-642-17958-7_2](https://doi.org/10.1007/978-3-642-17958-7_2).

**Evidence:** complete user-supplied ten-page PDF read during the preceding
review; bibliographic metadata checked again. The book year is 2012; online
publication was September 2011.

**Apparatus and measurements**

- Upright tube, fixed at the blower below, free at its upper outlet.
- Plastic membrane, not woven nylon: measured thickness 0.1 mm, surface density
  0.083 kg/m2, Young's modulus 4.5 MPa.
- Lengths 0.35-1.0 m; diameters 1.5, 2.2, 2.9, and 4.0 cm.
- Blower power increased slowly. Critical velocity was estimated using a
  pressure difference measured at the free end.
- At length 0.95 m, reported onset speeds are 20.9, 27.7, and 32.8 m/s for
  diameters 1.5, 2.2, and 2.9 cm, respectively (printed p. 20).
- Small oscillations grow before the large localized kink appears (printed
  p. 19 and Figure 2). The 230 ms interval between Figure 2 frames is not an
  oscillation-period measurement.

**What it can test:** onset versus length and diameter; disturbance growth;
whether the first instability precedes major passage collapse; initial mode
shape and subsequent kink formation.

**Important assumptions and unresolved issues**

- Classical beam/flow theory gives thresholds roughly three times lower than
  the measured values; the authors do not resolve that discrepancy.
- Effective tube flexural rigidity is estimated from modulus and circular
  geometry, not directly measured. A shell's local bending coefficient is not
  interchangeable with this whole-tube EI.
- The authors propose improved velocity measurement, base-pressure measurement,
  direct rigidity measurement, and frequency characterization as follow-ups.
- Their 0-40 m/s blower range is an unloaded rating, not the attached-tube
  operating velocity.
- Failure to destabilize the 4 cm tube within available blower capability is a
  censored observation, not proof of stability at every flow.
- R1 attributes differences from earlier work partly to glued seams and initial
  curvature. R2's own methods say heat-sealed, however; the construction history
  is unresolved, and neither paper supplies a controlled seam-isolation test.

**Data availability:** onset examples and curves in the chapter; no raw onset
table or original video archive verified. Additional curve points would need
digitization with figure-resolution uncertainty.

**Priority:** first benchmark for an upright simulation.

### R2. Upright collapse and intermittency (2009)

**Fernando Castillo Flores and Anne Cros. "Transition to chaos of a vertical
collapsible tube conveying air flow."** *Journal of Physics: Conference Series*
166, 012017.
[DOI: 10.1088/1742-6596/166/1/012017](https://doi.org/10.1088/1742-6596/166/1/012017).
[Publisher PDF](https://iopscience.iop.org/article/10.1088/1742-6596/166/1/012017/pdf).

**Evidence:** complete supplied ten-page PDF read; article pages 1-9 follow a
publisher cover sheet.

**Apparatus and protocol** (article pp. 2-4; PDF pp. 3-5):

- Upright white plastic membrane tube, diameter 4 cm, thickness 0.1 mm, surface
  density 0.083 kg/m2, reported Young's modulus 2.5 MPa.
- The methods specify length 39 cm; the Figure 3 caption specifies 35 cm.
  This inconsistency is in the full paper, not just an indexing artifact.
- The methods explicitly say heat-sealed. R1 describes earlier glued seams;
  that cross-paper inconsistency prevents confidently assigning the change in
  dynamics to seam technique without author clarification.
- Pump-exit Reynolds number exceeds 51,000; reported air-speed stability is 3%.
  Video is 29.97 Hz, with at least two minutes per operating point.
- Motion is classified from a top-view silhouette: fraction of white pixels
  inside a 4.7 cm-radius circle, then a 0.96 threshold and short-event cleanup.
  This is a geometric state classifier, not a pressure measurement.

**Measured behavior** (article pp. 4-7):

- At 18.8 m/s an upright state persisted more than four minutes without
  disturbance, but approaching an object to the outlet could initiate motion.
- In Figure 3, at that air speed, the constriction travels upward at about
  1.5 m/s, substantially slower than the conveyed air.
- At 22.5 m/s the reported stationary fraction is 0.503; at 26 m/s it is 0.002.
  These are finite-record, classifier-dependent fractions, not exact universal
  transition thresholds.
- Fluctuating-phase characteristic durations vary around 1.94 s; stationary
  intervals shorten with increasing flow. This is not a nearly 2 s periodic
  oscillation.

**Mechanism versus evidence:** the pressure-supported reopening explanation is
an order-of-magnitude argument involving a membrane disk and a speed near
1.2 m/s, not a measured transient pressure law or a coupled predictive model
(article p. 8). The paper suggests subcritical behavior but does not establish a
clean hysteresis loop: on reducing flow the tube eventually falls rather than
recovering a stationary upright state.

**What it can test**

- Inflation-front position and speed, distinct from mean air speed.
- Kink location and propagation direction.
- Fraction of time upright and distribution of stationary/fluctuating durations.
- Whether a model reproduces a sequence of states rather than only one visually
  plausible cycle.

**Limitations:** no raw trajectory archive verified. Persistent folds near the
exit are reported to affect later dynamics (article p. 7), so material memory
and run history are possible confounders. The paper's historical description
of earlier flows as laminar should not be generalized: R8 explicitly describes
turbulent internal flow in its experiments. Do not copy R2's modulus or
construction into R1, and resolve the length discrepancy before exact matching.

**Priority:** second benchmark, after onset and reopening work independently.

### R3. Pressure time series and multistability (2020)

**A. Orozco Estrada, R. Morales Hernandez, R. Lima, and A. Cros.
"Multistability intermittency in an air-conveying soft tube."**
*Communications in Nonlinear Science and Numerical Simulation* 82, 105057.
[DOI: 10.1016/j.cnsns.2019.105057](https://doi.org/10.1016/j.cnsns.2019.105057).

**Evidence:** complete supplied 13-page article, including its stochastic-model
appendix, read; public dataset inventory and two MATLAB scripts also inspected.
The journal issue is March 2020; online publication was October 2019.

**Apparatus and protocol** (pp. 2-4, Tables 1-2):

- **Hanging tube**, pump at its upper end and free outlet below: length 1.10 m,
  diameter 1.6 cm, thickness 0.1 mm, Young's modulus 15 MPa.
- Recorded differential pressure is between the pump exit and the tube's free
  extreme. The source is a centrifugal pump, not an ideal constant-flow source.
  Simultaneous pressure/velocity measurements support an inverse relationship.
- Main records use electrical powers 54.5, 55.5, 56.6, and 57.7 W, each for
  2 h 15 min at 60 Hz. At or below 53.5 W the tube remains straight/static;
  above 58 W it keeps fluctuating under the reported conditions.
- Reported nondimensional ranges are `U = 3.4-5.5`, `beta = 0.046`, and
  `gamma = 27`; these are hanging-tube values with the authors' definitions.
- The authors associate an approximately 1.8-2 Hz feature with the classical
  instability scale. The paper also discusses spectra toward 100 Hz and a
  100 Hz acquisition rate elsewhere. These statements do not establish an
  adequate high-frequency sampling protocol: the main 60 Hz records cannot
  resolve content above 30 Hz without aliasing.

**What was modeled:** two competing stochastic variables represent fluctuating
flow and a geometry-dependent instability threshold. Their relative update
times generate exponential or algebraic event-duration distributions. This is
a statistical interpretation, not integration of measured pressure loads and
fabric dynamics.

**What was observed:** different static zig-zag shapes at a fixed pump setting,
alternating with fluctuating motion. Global fluctuating-duration fits give
18, 27, 46, and 78 s for the four increasing powers (Table 3), unlike R2's
roughly constant fluctuating duration in its different upright apparatus.
Static-pressure group boundaries are approximately 550 +/-25 and 800 +/-25 Pa.
The paper hypothesizes connections between fitted statistics and critical
velocities; it does not measure a separate onset velocity for each group.

**Public data:** Anne Cros, *Data for: Multistability intermittency in an
air-conveying soft tube*, version 1.
[Dataset DOI: 10.17632/5mvz3w655n.1](https://doi.org/10.17632/5mvz3w655n.1).
[Dataset and downloads](https://data.mendeley.com/datasets/5mvz3w655n/1).
The repository displays CC BY 4.0.

The dataset page describes pressure recordings at different pump powers.
The actual inventory contains:

| Files | Verified contents or purpose |
|---|---|
| `datoseneroh.mat`, approximately 9.34 MB | Listed binary MATLAB data file; arrays not analyzed in this review |
| `analisis360_3estados.m`, `analisis365_3estados.m`, `analisis370_3estados.m`, `analisis375_3estados.m` | State-analysis scripts; the first was inspected |
| `distribuciones_presion.m` | Inspected pressure-distribution plotting script |
| `zoom365sonority.m` | Listed script; not inspected |

The landing-page description calls the raw file `datoseneroh.m`, but the actual
file listing and script `load` statements identify `datoseneroh.mat`.

The inspected scripts use a 60 Hz time axis, load pressure channels including
`h36`, `h365`, `h37`, and `h375`, and plot pressure in Pa after multiplication by
1000. Their plot titles identify pump settings of 36, 36.5, 37, and 37.5 V.
These are **electrical settings, not measured air velocities**. The article now
supplies the powers and pressure reference above, but a numerical blower curve,
sensor calibration, and explicit voltage-to-power file correspondence still
need checking. The difference between the manuscript's rounded powers and the
script voltage labels should not be silently converted into an air speed.

The article classifies motion using a 21-point pressure-standard-deviation
window. The inspected script additionally uses minimum
interval lengths, and pressure thresholds. Thus state fractions and residence
times depend on the analysis protocol; reproduce or explicitly vary that
protocol rather than compare arbitrarily thresholded signals.

**Useful targets:** pressure distributions, switching signatures, state
occupancy, and residence-time distributions at documented operating conditions.
No synchronized spatial tube trajectories were verified in the download list.
Pressure fluctuations alone do not prove a particular fluid-turbulence state.

**Priority:** best public time-series lead found in the direct experimental
lineage, but it is a separate hanging-tube benchmark rather than validation of
upright dancing. Dataset arrays and published fit coefficients were not
numerically reproduced.

### R4. Hanging-tube zig-zag equilibria (2022)

**O.D. Donato Angulo, Christophe Eloy, and A. Cros. "Divergence instability in an
air-conveying soft tube: Analysis of static zig-zag shapes."**
*Journal of Fluids and Structures* 115, 103765.
[DOI: 10.1016/j.jfluidstructs.2022.103765](https://doi.org/10.1016/j.jfluidstructs.2022.103765).
[Author manuscript and abstract](https://hal.science/hal-03941175).

**Evidence:** complete supplied ten-page journal paper read. The journal year
is 2022; the HAL deposit is January 2023.

**Setup:** the tube hangs from the pump at its upper end with the lower end free.
The observed stable shapes contain approximately three straight segments joined
by sharp folds. This is the opposite gravity/support orientation from R1.
The specimen is 136.0 +/-0.2 cm long, 1.6 +/-0.1 cm in diameter, and
4.2 +/-0.1 g/m in linear mass (Table 1, p. 4). It is heat-sealed plastic
material. A Pasco SF-9216 centrifugal pump supplies air; Figure 2 contains its
characteristic curve at the chosen setting, and inlet differential pressure is
used to infer flow (pp. 2-3).

Many states are reached by manually placing and releasing the tube in different
configurations, moving the candidate fold locations in 10 cm steps. Thus the
observed shape map is not simply a set of states reached spontaneously from one
straight initial condition.

**Existing model:** three rigid articulated tubes conveying air, with nonlinear
torsional springs representing pressure-dependent fold torque. The authors
report qualitatively similar stable zig-zag states. The model includes fluid
and solid inertia/gravity and an outlet momentum-flux generalized force
(Eq. 1), with a prescribed uniform flow speed; it is not a pressure-network
transient solve.

**Measured fold mechanics** (pp. 5-6, Figures 8-9):

```text
tau(theta) = kappa pi^2 theta / (pi^2 - theta^2)
kappa = 1.7e-4 N m, pressurized
kappa = 3.5e-6 N m, without airflow
```

The functional form is selected by the authors and its coefficient fitted in
a dedicated hanging-fold experiment, measured over about 90-150 degrees.
It is not a constitutive law measured for all angles and pressures. The
pressurized setup partially seals the free end to control pressure; its fitted
coefficient should not be treated as a calibrated universal open-outlet value.

**Agreement and explicit limitation** (pp. 7-9): predicted stable states cover
a smaller segment-length region than the experiments, and model speeds near
10 m/s exceed inferred nominal experimental speeds of about 5-8 m/s. The
authors suggest fold-area narrowing as part of the explanation; they do not
resolve it quantitatively. Most importantly, the model's oscillations about
the vertical and about zig-zag shapes were **not observed in the laboratory**;
the authors point to the fact that real fold positions are not fixed.

**Why it matters**

- Reduced flow plus sharply folded tube mechanics is already prior art.
- Folded does not necessarily mean dynamically oscillating or completely blocked.
- Gravity torque and pressure-dependent fold response can select stable shapes.
- The locations of the model's joints/segment lengths are prescribed model
  parameters, whereas a continuous shell can form folds at emergent locations.
  Comparing those descriptions is a potential investigation, not an automatic
  novelty claim.

**Data availability:** shape photographs, state/angle diagrams, fold-torque
measurements, and a blower curve in the paper. These can be digitized with
uncertainty; no separate raw archive was verified.

**Priority:** essential prior art; optional hanging-tube benchmark.

### Keep the experimental families separate

| Family | Structure/support | Drive | Suitable comparison |
|---|---|---|---|
| R1-R2 upright dancers | Plastic membrane, lower clamp, free upper outlet | Bottom blower | Open-passage onset, subsequent collapse and reopening |
| R3-R4 hanging soft tubes | Plastic membrane, upper clamp, free lower outlet | Top centrifugal pump | Static folded states, switching statistics, movable-fold effects |
| R7 horizontal pipe flutter | Rubber/metal beam supported by long threads | Through-flow, sometimes an outlet nozzle | Beam/momentum implementation and disturbance protocol |
| R8 standing-air baseline | Thick rubber cantilever, lower clamp | Through-flow with measured rate | Buckling cessation and flutter threshold |
| R13 constrained kink actuators | Silicone tube or TPU-film pouch; both endpoints positioned | Regulated lab supply or small pumps | Fold torque, leakage, kink timing, pressure-flow hysteresis |
| R15-R17 collapsible-conduit rigs | Elastomer tube attached between rigid pipes | Suction/head-controlled circuit, usually liquid | Local collapse, flow limitation, circuit effects |

The Cros-lineage terms "laminar" and "turbulent" phases name relatively static
and fluctuating **tube states** in an intermittency analysis. They should not be
read as direct measurements of internal-flow laminarity or proof of chaos.

## 4. Structural assumptions that need independent checks

### R5. Inflated-beam theory (1966)

**W. B. Fichter. "A theory for inflated thin-wall cylindrical beams."**
NASA TN D-3466.
[NASA record and public PDF](https://ntrs.nasa.gov/citations/19660019922).

**Evidence:** primary PDF summary, introduction, and conclusion read.

The theory addresses bending, twisting, and stretching of pressurized
thin-walled cylinders. Its reduced equations include pressure effects on
transverse shear response. Crucially, the stated validity excludes local
buckling/wrinkling; membrane cylinders must remain in tension.

**Use:** a pre-kink structural check showing why inflated tube response should
not be represented by an arbitrary pressure-independent bending number.
It is not a post-collapse model or oscillation experiment. Its load and end
conditions must be matched; a capped beam can carry an axial pressure load that
is absent from the sidewall resultant of a straight open cylinder.

### R6. Prestressed inflatable-beam analysis (2005; erratum available)

**Anh Le Van and Christian Wielgosz. "Bending and buckling of inflatable beams:
some new theoretical results."** *Thin-Walled Structures* 43(8), 1166-1187.
[DOI: 10.1016/j.tws.2005.03.005](https://doi.org/10.1016/j.tws.2005.03.005).
[Author archive, paper, and erratum](https://hal.science/hal-01005290).

**Evidence:** primary repository abstract and file inventory read.

The analysis distinguishes the inflated, prestressed reference configuration
from the natural material state, uses Timoshenko kinematics, and compares
analytical bending/buckling solutions with three-dimensional finite elements.
The archive also supplies a 2006 erratum: consult it before implementing formulas.

**Use:** isolate pressure/prestress, shear, and reference-state assumptions
before attributing an onset discrepancy to the air solver.
This is theoretical/numerical structural support, not measured Air Dancer data.

## 5. Comparisons that could make a defensible contribution

The following are proposed experiments for this project, not findings already
established by the sources above.

| Question | Controlled comparison | Primary observable | Literature anchor |
|---|---|---|---|
| Does assuming a permanently circular section change onset? | Circular-section flow geometry versus deforming sections on the same calibrated structure | Onset bracket, disturbance growth rate, area change before onset | R1, R5-R6, R8 |
| Does a pressure-only coupling miss the first instability? | A deliberately pressure-only ablation versus consistent momentum-aware coupling, without double-counting momentum flux | Growth/decay while passage remains open; fluid-to-wall work | R1, R7-R10 |
| Does a fixed EI adequately describe the inflated tube? | Measured/simulated pressure-dependent moment-curvature response versus constant effective EI | Static compliance, free-decay frequency, onset shift | R1, R5-R6 |
| Does source modeling change the stability boundary? | Constant-flow, constant-pressure, and measured blower-curve boundaries, with comparable starting operating points | Onset, pressure-flow trajectory, reopening time | R1-R3; pneumatic models |
| Does contact-dependent restriction change only the large motion? | Hold pre-contact behavior fixed; compare calibrated restriction laws after narrowing | First kink, pressure pulse, reopening, state occupancy | R2-R4 |
| Do seams and imperfections select different regimes? | Documented seam/curvature variations and repeated perturbation trials | Onset spread, preferred bending direction, fold location | R1 |
| Do fixed folds produce oscillation modes absent in experiments? | R4-style fixed joints versus emergent/moving shell folds under matched hanging boundaries | Stable-shape region, fold trajectories, whether model-only oscillations persist | R4, especially its explicit pp. 8-9 limitation |

A new shell model need not reproduce the assumptions of a beam model everywhere.
First reproduce a regime where the baseline assumptions apply; then relax one
assumption at a time. A discrepancy after many simultaneous changes cannot
identify which omission mattered.

Source-boundary ablations cannot generally hold both pressure and flow fixed
throughout a deforming run. Match and report the initial operating point, then
allow each boundary model's response to differ.

The pressure-only ablation is not a physically complete competing theory.
Likewise, replacing constant EI with cloth is not a one-variable experiment
unless mass, initial compliance, damping, geometry, and boundaries are matched.
R4 reports pressurized and unpressurized fold coefficients, but not a measured
continuous stiffness-versus-pressure function; intermediate values require
independent calibration rather than interpolation presented as established data.

### Minimum records for each benchmark

- Geometry: length, inner/outer diameter conventions, wall thickness, seam,
  outlet geometry, cuff/clamp length, initial curvature, and orientation.
- Structure: areal mass, measured/calibrated constitutive response, bending and
  shear behavior, damping, pressure-dependent compliance, contact thickness.
- Air: density, temperature, pressure reference, attached-tube flow measurement
  location, inlet/outlet boundary conditions, losses, leakage, blower curve.
- Protocol: flow ramp, settling window, perturbation amplitude/direction,
  repeated trials, observation duration, onset definition, sensor bandwidth.
- Output: pressure and flow, centerline/tip motion, passage area, fold locations,
  onset bracket, frequency/growth rate where meaningful, and conservation checks.
- Numerics: mesh/timestep refinement, air-cell/particle resolution as relevant,
  coupling convergence, and artificial damping sensitivity.

Define onset as reproducible disturbance growth or sustained motion under a
specified protocol, not simply a tip moving once. Distinguish oscillatory growth
from monotonic buckling, imposed startup transients, and numerical instability.
Use upward/downward parameter sweeps to test hysteresis without assuming it.

### Quantitative comparison and uncertainty

For comparison with the classical circular-tube literature, common parameters
include:

```text
u = L U sqrt(m_f / EI)
beta = m_f / (m_f + m_t)
|gamma| = (m_f + m_t) g L^3 / EI
```

Here `m_f` and `m_t` are fluid and tube mass per unit length. The sign convention
for the gravity parameter must be copied from the particular source. For a
deforming, pressure-stiffened tube, the choice of reference area and effective
EI is itself an assumption to report, not a way to hide differences.

Also record aspect ratio, thickness ratio, Reynolds number, gauge pressure, and
the blower operating point. Dimensionless agreement in `u`, `beta`, and `gamma`
alone does not ensure the same wall-collapse or pneumatic dynamics.

Bracket onset between tested operating points and propagate uncertainty in
velocity and effective stiffness. For the expression above, logarithmic
sensitivity is `du/u = dL/L + dU/U + 0.5 dm_f/m_f - 0.5 dEI/EI` to first order;
combine actual uncertainties with their correlations rather than interpreting
this signed expression as a universal error bar.

Calibrate structure and flow losses independently where possible, then reserve
lengths/flows for prediction. Re-fitting damping or resistance at each threshold
would weaken the claim that a modeling ingredient explains the difference.

## 6. Recommended project framing

> We simulate flow-induced instability in very flexible tubes and compare
> predicted stability boundaries and deformation regimes with published
> experiments. Through controlled model comparisons, we evaluate how
> cross-section deformation, pressure-dependent structural response, airflow
> momentum, and source boundary conditions affect those predictions.

This is a proposed scope, not a result or a claim that every listed effect can
be evaluated in the course schedule. A staged route is:

1. **Verify an open-tube baseline:** reproduce an R8 standing-air stability
   case using its measured effective properties and numerical thresholds.
   This checks gravity signs, momentum transfer, damping, and onset detection;
   it does not validate limp-fabric mechanics.
2. **Choose one soft-tube research target:** either R1 upright onset versus
   length/diameter, or R4's hanging fixed-versus-movable fold discrepancy.
   The former is closer to an advertising dancer; the latter has a more
   explicit published model limitation.
3. **Add one complementary component test:** inflated bending/fold mechanics
   or the R13 pneumatic oscillator, selected to constrain the ingredient being
   changed. For the upright route, R2 supplies subsequent reopening metrics.
4. Use R3's hanging pressure recordings for state statistics only after
   reproducing the classifier and matching source/support conditions. Do not
   compare its pressure-state durations directly with R2's visual durations as
   if only the airflow model differed.

The contribution would be the verified comparison and explanation of its
limits, not the already-known existence of flutter or pneumatic oscillation.
Do not claim that a disagreement disproves existing theory when the simulation
violates that theory's assumptions.

## 7. Classical baselines and modern reduced-flow formulations

These references provide both equations and physical experiments. Their
constant-section, small-motion assumptions differ from limp fabric, but they
are useful verification targets before introducing collapse and contact.

### R7. Continuous cantilever theory and experiments (1966)

**R. W. Gregory and M. P. Paidoussis. "Unstable oscillation of tubular
cantilevers conveying fluid."**

- Part I, Theory: *Proceedings of the Royal Society A* 293, 512-527.
  [DOI: 10.1098/rspa.1966.0187](https://doi.org/10.1098/rspa.1966.0187).
- Part II, Experiments: same volume, 528-542.
  [DOI: 10.1098/rspa.1966.0188](https://doi.org/10.1098/rspa.1966.0188).

**Evidence:** complete text of both supplied PDFs reviewed. Photographic plates
were reviewed through captions, not visual inspection; degraded fractional
specimen dimensions were not transcribed.

**Theory** (Part I, pp. 513-516): a uniform Euler beam with small lateral motion,
steady incompressible flow, and negligible gravity in the motion plane.
Pressure and wall tension are included before their combined effect cancels for
the plain free outlet. Fluid inertia, flow-curvature loading, and Coriolis terms
remain. A converging outlet changes the equation; an inserted nozzle is not
equivalent to changing an arbitrary tip-force constant.

**Experiments** (Part II, pp. 529-533): rubber tubes carrying air/water and metal
tubes carrying oil were supported on long ceiling threads to approximate
horizontal-plane motion. There was a rigid horizontal inlet and mobile outlet,
with additional nozzle experiments. The threads carry gravity loads; the tubes
are neither freely upright nor initially limp textile shells.

**Findings and limitations** (Part II, pp. 531-540):

- Incremental-flow spontaneous onset, tap-triggered growth, and persistence on
  decreasing flow give different boundaries. Finite-amplitude hysteresis is
  already observed here; it is not unique to folded modern soft tubes.
- Quantitative agreement is not uniform: metal onset speeds are reported 9%
  and 12% below predictions. Rubber hysteresis improves some onset comparisons,
  while frequency and nozzle agreement remain less satisfactory.
- Damping is obtained from free decay and represented with a complex modulus,
  not transferred from a generic fabric coefficient. Internal and external
  damping are not experimentally separated.
- Pressure-induced taper, section distortion, and kinking are acknowledged
  practical limitations of thin specimens.

Part I's second-mode discussion is not a universal modal prediction: the
expanded parameter study in R8/its report finds other eigenbranches unstable.

**Use:** establish a conventional open-section flutter baseline and a controlled
perturbation protocol. Do not transplant its thresholds into fabric or describe
the experimental tubes as gravity-free upright Air Dancers.

### R8. Vertical standing versus hanging tubes (1970)

**M. P. Paidoussis. "Dynamics of tubular cantilevers conveying fluid."**
*Journal of Mechanical Engineering Science* 12(2), 85-103.
[DOI: 10.1243/JMES_JOUR_1970_012_017_02](https://doi.org/10.1243/JMES_JOUR_1970_012_017_02).

**Evidence:** complete supplied 19-page journal paper read. Also reviewed:
**M. P. Paidoussis, "Dynamics of vertical tubular cantilevers conveying fluid,"
McGill Report 69-3, February 1969**, the supplied 88-page scan. Its main text and
appendices were read through OCR, and the key numerical tables visually checked.
The journal explicitly cites this report for experimental details: do not count
the two documents as independent validation.

**Theory** (journal pp. 86-88): small lateral motions of a uniform Euler beam,
steady mean axial velocity, fixed circular flow area, and a free atmospheric
outlet. With `x` measured downward from a hanging clamp:

```text
EI y_xxxx + [M U^2 - (M+m) g (L-x)] y_xx
          + (M+m) g y_x + 2 M U y_xt + (M+m) y_tt = 0
y(0) = y_x(0) = y_xx(L) = y_xxx(L) = 0
```

`M` and `m` are fluid and tube mass per length. Reverse the sign of `g` for the
standing case; the signed gravity parameter is positive hanging, negative
standing. This is the gravity-aware equation underlying the R1 comparison.

**Pressure is not simply omitted:** the force balance gives
`T - p A = (M+m) g (L-x)` under those assumptions. Frictional pressure and
axial-tension contributions combine in the transverse equation. The treatment
also discusses independently imposed pressure/tension for other supports.
This cancellation does not establish that pressure is irrelevant to a
deformable fabric section, restricted outlet, or pressure-dependent rigidity.
Likewise, an extra arbitrary jet force should not be added on top of a load
formulation already accounting for the same momentum transfer.

**Actual experiments** (journal pp. 97-101):

- Specially cast, initially straight Silastic tubes: outer diameter 0.61 in;
  inner diameters 0.25-0.50 in. Both air and water were used hanging; **only air
  was used standing**.
- Upstream flow straighteners, rigid inlet support, free atmospheric discharge.
  Air flow was measured upstream; mean speed was computed from flow/area.
  The paper explicitly allows turbulent internal pipe flow.
- Effective EI and damping were obtained from empty-tube free decay, not simply
  copied from a nominal material modulus.
- Flow was incremented in small steps with time for spontaneous instability.
  Smaller triggering disturbances could produce motion below spontaneous onset.
- Short standing tubes: stable then flutter. Intermediate tubes: gravitational
  buckling, then a stable interval, then flutter. Long tubes: no stable interval
  in the explored range.
- The authors report mostly less than 5% discrepancy in standing critical flow
  speeds, but acknowledge worse agreement for some hanging rubber/damping
  combinations. Frequency was measured after finite-amplitude motion developed,
  so it is a weaker test of a linear onset calculation.

**Numerical benchmark recovered from the 1969 report.** Table 4, printed p. 42
(scan PDF p. 45), gives the following standing-air results. The table uses
`beta approximately 1.1e-3` and hysteretic damping coefficient `mu = 0.02`.
All velocities below are **dimensionless**, not m/s:

| Signed gamma | Buckling ceases: theory | Experiment | Flutter onset: theory | Experiment |
|---|---|---|---|---|
| -22.8 | 3.11 | 3.18 | 3.49 | 3.30 |
| -19.6 | 3.03 | 3.02 | 3.67 | 3.68 |
| -16.1 | 2.83 | 2.66 | 3.83 | 3.68 |
| -13.0 | 2.48 | 2.33 | 3.97 | 4.01 |
| -10.3 | 1.90 | 1.86 | 4.08 | 4.16 |
| -8.02 | 0.55 | 0.77 | 4.17 | 4.24 |
| -6.03 | No zero-flow buckling | No zero-flow buckling | 4.25 | 4.34 |

Appendix V(b), printed p. xv (scan PDF p. 86), identifies this as tube III:
outer diameter 0.61 in, inner diameter 0.437 in, tested lengths
16.12-10.34 in, tube mass/length `5.76e-3 lb/in`, fluid mass/length
`6.60e-6 lb/in`, and effective `EI = 408 lb in^3/s^2` in the report's
mass-based units. These are thick rubber tubes, not membrane specimens.
The material's assumed hysteretic damping is distinct from a generic
per-step velocity damping setting.

**Already identified limitations** (journal pp. 100-102): damping can stabilize
or destabilize depending on parameters, and the chosen hysteretic law is
unsuitable for some rubber grades. Flow slightly expands the upstream tube,
making it nonuniform and altering area/EI; the author already proposes this as
one explanation of residual error. Thus investigating deforming sections is a
test of a recognized approximation, not discovery of an unmentioned effect.

**Use:** first reproduce a well-defined stability/cessation-of-buckling case and
its numerical table, then investigate why the membrane-tube comparison in R1
differs. The absence of divergence for the ideal continuous hanging beam is not
a universal prohibition on folded equilibria in soft tubes or articulated models.

### R9. Stability terminology and support dependence (1974)

**M. P. Paidoussis and N. T. Issid. "Dynamic stability of pipes conveying
fluid."** *Journal of Sound and Vibration* 33(3), 267-294.
[DOI: 10.1016/S0022-460X(74)80002-7](https://doi.org/10.1016/S0022-460X(74)80002-7).

**Evidence:** complete 28-page supplied paper reviewed. Some equation glyphs and
the coefficient table on printed p. 283 are degraded in extraction; those
coefficients are not transcribed here.

The uniform, nearly unchanged-section beam model includes effective axial force
`T-pA`, gravity, imposed downstream pressure/tension, axial restraint,
Kelvin-Voigt material damping, surrounding-medium damping, and unsteady flow
(pp. 270-273). It does not supply cross-section opening or collapse mechanics.

**Important distinctions:**

- Finite hanging articulated systems and continuous cantilevers need not have
  the same divergence boundary (p. 268).
- Both-end-supported pipes first diverge, but can subsequently show
  coupled-mode flutter in the linear analysis (pp. 274-278).
  "Supported pipes can never flutter" is too broad.
- Replacing constant `U` by `U(t)` in a steady-flow beam equation is
  insufficient. Longitudinal fluid acceleration contributes additional terms;
  the corrected transverse equation contains
  `M dU/dt (L-x) y_xx` in the paper's convention (p. 272 and Appendix,
  pp. 293-294). A time-varying chamber/network flow should be coupled through a
  consistent unsteady derivation, not an unexplained substitution.
- The new parametric/coupled-mode predictions are theoretical. The conclusion
  says experimental testing remained necessary (p. 291); preliminary qualitative
  observations are not quantitative validation of all instability maps.

**Bibliographic correction:** the 33:267-294 paper is this 1974 paper with Issid,
not the 1970 vertical-cantilever paper. R1's discussion spans both works.

### R10. Articulated-pipe lineage

**T. B. Benjamin. "Dynamics of a system of articulated pipes conveying fluid."**
*Proceedings of the Royal Society A* 261:

- Part I, Theory, 457-486:
  [DOI: 10.1098/rspa.1961.0090](https://doi.org/10.1098/rspa.1961.0090).
- Part II, Experiments, 487-499:
  [DOI: 10.1098/rspa.1961.0091](https://doi.org/10.1098/rspa.1961.0091).

**Evidence:** complete text of both supplied papers reviewed. The papers identify
the publication year as **1961**; 1960 is the received date, not the publication
year.

Part I derives an open-system variational formulation with outlet momentum
flux, rather than only adding a constant tangent thrust (pp. 464-470).
The outlet force analogy is useful quasistatically; dynamic motion also needs
fluid inertia and velocity-dependent effects. Over a cycle, fluid-to-pipe work
depends on the phase between outlet direction and velocity.

Part II's apparatus has one fixed upstream pipe and two active rigid pipes,
usually brass, connected by rubber sleeves. The pipes either hang downward or
are suspended horizontally by threads; some tests constrain outlet motion
(pp. 487-491). Joint stiffness is measured from pendulum periods, and sleeve
bulging/slipping is an acknowledged source of error. Approximate constant flow
is justified by upstream plumbing resistance and small-motion arguments, not
by an ideal pump assumption valid through a severe blockage.

**Observed** (Part II, pp. 492-499): hanging free-outlet articulated systems can
buckle with water and compliant joints; the authors do not observe that mode
with air. Constraining the outlet changes the possibilities. Otherwise,
spontaneously growing oscillations occur, and developed motion can persist
below its onset. Flutter speeds/periods are generally above prediction;
agreement is not uniformly within experimental error.

**Use:** a small number of links can already display flow-driven flutter,
divergence, and hysteresis. It is not a validated model of continuous folded
fabric. R4 adds directly relevant pressure-dependent fold measurements.

### R11. A deliberately minimal nonlinear tube model (2001)

**Shima and Mizuguchi. "Dynamics of a Tube Conveying Fluid."**
[arXiv:nlin/0105038](https://arxiv.org/abs/nlin/0105038).

**Evidence:** full primary HTML text read.

This planar, fixed-length model includes bending elasticity, flow-momentum
loading, and external resistance; the main analysis is strongly dissipative and
neglects inertia. Gravity and radius dependence are omitted. Changing the inlet
from clamped to hinged changes the resulting bifurcation and motion.

The reported agreement is between a discrete articulated model and its
continuum limit, not between simulation and a physical tube experiment.

**Use:** an accessible mathematical demonstration of support sensitivity and
momentum-driven motion. Its nondimensional thresholds are not speeds in m/s,
and its no-gravity setting is not an upright Air Dancer benchmark.

### R12. Expandable tubes with one-dimensional internal flow (2018 preprint)

**F. Gay-Balmaz and V. Putkaradze. "Geometric theory of flexible and expandable
tubes conveying fluid."**
[arXiv:1805.11026](https://arxiv.org/abs/1805.11026).
[Associated journal DOI: 10.1007/s00332-018-9491-9](https://doi.org/10.1007/s00332-018-9491-9).

**Evidence:** primary abstract, introduction, and most of sections 2-4 read;
closing sections not reviewed.

The formulation combines three-dimensional tube motion and expandable walls
with compressible or incompressible one-dimensional plug flow. It derives
coupled equations variationally and examines special limits and traveling-wave
solutions. The reviewed sections compare with earlier equations, not with a
standing fabric-tube onset dataset.

**Use:** an important middle ground between a scalar pressure network and
spatial particle fluids. Cross-section change and flow momentum are not novel
ingredients by themselves. A rod/section model still needs additional treatment
for strongly noncircular collapse, self-contact, and the actual fabric mechanics.

### Consolidated reference

**M. P. Paidoussis. *Fluid-Structure Interactions: Slender Structures and Axial
Flow*, Volume 1, second edition (2014).** Academic Press,
ISBN 9780123973122.
[Publisher catalog](https://www.sciencedirect.com/book/9780123973122/fluid-structure-interactions).

Edition and scope were verified; chapters were not read in this search.
Use library access for a consolidated treatment and the original papers for
specific reproducible benchmark conditions.

## 8. Kink oscillators, collapsible tubes, and supporting methods

### R13. Constrained kink-driven pneumatic oscillation (2025)

**Alberto Comoretto, H. A. H. Schomaker, and J. T. B. Overvelde.
"Physical synchronization of soft self-oscillating limbs for fast and autonomous
locomotion."** *Science* 388(6747).
[DOI: 10.1126/science.adr3661](https://doi.org/10.1126/science.adr3661).
[Author manuscript, arXiv:2409.07011](https://arxiv.org/abs/2409.07011).

**Evidence:** previously read 19-page author manuscript plus all six supplied
Science article pages (printed pp. 610-615) and the supplied 81-page supplement.
Image-only article pages were recovered locally. Supplement citations below
use printed pages; add one for the PDF page number.

**Setup and result**

- A commercial silicone tube is bent through about 180 degrees and held at both
  ends, exhausting to atmosphere.
- Its unpressurized geometry has one-kink and two-kink stable states.
- Steady air inflow produces autonomous oscillation through coupling between
  kink mechanics, flow resistance, and pressure.
- The authors identify nonlinear torque-angle response, kink-dependent
  resistance, and pressure-dependent kinking/unkinking torque as important
  model ingredients.
- For the reference silicone actuator, activation is near 3.8 SLPM;
  approximately 3.8-11.4 SLPM gives 13-45 Hz, followed by a jump above 90 Hz.
  These are specimen-specific experimental ranges, not model-predicted
  meter-scale dancer frequencies (main pp. 610-612).
- More kinks do not simply imply more resistance: the paper describes a
  two-kink state with lower resistance than the one-kink state.

**Geometry, material, and boundaries** (supplement M1, pp. 1-2, S2-S3,
pp. 26-35, and Figure S2):

| Specimen | Reported reference geometry | Boundary/material details |
|---|---|---|
| Silicone tube | Free length 36 mm, ID 2.5 mm, wall 0.4 mm, holder separation usually 10 mm | Commercial Rubbermagazijn tubing, described as Shore 60A; both ends constrained |
| Pouch | Free length 80 mm, seam spacing 10 mm, two 0.15 mm sheets | Rivertex Ecoseal Film T150 85A TPU; inlet at 55 degrees to base, outlet fixed in position but free to rotate |

The manufacturing-cost example uses 12 mm silicone holder separation instead.
Neither Shore hardness nor the product label is a measured Young's modulus.
The pouch is an experimentally tested heat-sealed **film**, not merely a future
concept and not woven nylon. Its resting behavior also differs from the
silicone tube's multistability. The pouch activates near 0.1 SLPM and reaches
about 3.5 Hz in the reported standard configuration (supplement pp. 28-29).

**Measurements available for ingredient tests:**

- Torque-angle curves at 20, 40, 60, and 80 kPa, including nonmonotone response
  and pressure-dependent kinking torque (Figure S8).
- Resistance, defined as `(p1-p2)/Q`, mapped against pressure and bend angle,
  with loading-order effects and leakage (Figures S20-S21; pp. 33-35).
  At 20 kPa the tested silicone tube develops a leaky kink near 100 degrees and
  closes above about 130 degrees; the tested pouch snaps more directly closed.
- Physical pressure-flow hysteresis (Figure S14), high-speed kink/pressure
  timing, geometry sweeps, and measured small-pump curves.

These are substantial existing measurements; pressure-dependent folds and
leakage-controlled activation are not unexplored mechanisms.

**What the numerical model establishes** (supplement S1, pp. 13-21):
a dimensionless planar mass-spring chain with a selected nonmonotone torque
curve interpolated by PCHIP. The sharpest kink determines which upstream
region receives a prescribed stiffness multiplier. Kinks are treated as
infinitely resistive; timed sigmoid transitions mimic pressure buildup/release.
**Airflow and chamber pressure are not directly solved.**

The model qualitatively produces kink formation, travel, replacement, and
resetting. Its torque law is not a fitted torque-angle-pressure surface, and
its stiffness multiplier is not a calibrated pressure variable. The authors
acknowledge a mismatched two-kink duration and omitted orifice dynamics.
This is not quantitative validation of dimensional frequency, pressure
waveforms, or a numerical hysteresis loop. The physical hysteresis experiment
and the model's single-valued torque curve should not be conflated.

**Source and volume conventions** (supplement M2, pp. 5-6; pp. 28-30):

- Laboratory supply uses pressure/flow regulators; "constant airflow" does not
  mean constant internal pressure during the oscillation.
- The paper converts standard flow using 273.15 K and 14.504 psi, assuming
  actual gas at 295.65 K and atmospheric 14.696 psi:
  `Q_LPM = 1.068 Q_SLPM`. Table S1 (printed p. 70/PDF p. 71) is a **flow-unit
  conversion table**, not a specimen-material table. Its values are
  atmospheric-volume equivalents, not local volume flow in a pressurized kink.
- Quoted volumes 0.039 mL for silicone and 2.546 mL for the pouch estimate
  **kink-travel swept volume**; they are not total gas volume, upstream dead
  volume, or measured pneumatic capacitance.
- The untethered pouch uses a 3-V YYPN20-3M pump through an 80 mm-long,
  2 mm-ID tube. Quasi-static measured pump curves infer flow from operating
  pressure; they do not establish a transient pump/plenum model.

**Use:** component-level pressure/kink timing, resistance, hysteresis, structural
resonance, and pressure-dependent fold mechanics. It is also important prior art
against claiming the generic pressure-kink feedback loop as new.

**Replication limitations:** select the exact specimen and its associated
records, preserve the two-ended constraints and source plumbing, and calibrate
quantities the mechanism model prescribes. The supplement provides the methods
but does not make the silicone/pouch rig a freely standing tube benchmark.

### R14. Comoretto replication package

[Version 2, DOI: 10.5281/zenodo.15399470](https://zenodo.org/records/15399470).
[Version 1, DOI: 10.5281/zenodo.14055942](https://doi.org/10.5281/zenodo.14055942).

**Evidence:** archive directory and selected README/processing-code contents
inspected using partial downloads. The full approximately 4.5 GB archive was
not downloaded, and experimental arrays and simulations were not reproduced.
The record specifies CC BY 4.0.

The package is organized by paper figure and includes:

| Resource | Potential comparison |
|---|---|
| Figure 2 pressure/flow records and high-speed video | Pressure phase relative to kink motion |
| Figure 2 flow-sweep experiment | Frequency versus referenced inlet flow |
| Figure S14 quasi-static pressure up/down recordings | Hysteresis and state switching |
| Instron CSV files associated with S19-S21 and bending analyses | Torque-angle response and its pressure dependence |
| S6/S7/S9 model notebooks and helper code | Reproduce the authors' reduced-model baseline |
| Manufacturing tools and pouch-limb records | Apparatus reconstruction and another actuator geometry |

This is the strongest verified data/code lead for **isolating ingredients**,
rather than matching a free-standing dancer as a whole. The supplement has now
been reviewed; file-specific calibration and reproduction of the authors'
processing remain necessary before using numerical values.
The existence of a folder is not verification of the quality or completeness of
every file it contains.

### R15. An air-flow collapse/flutter experiment with different boundaries (1989)

**N. Gavriely, T. R. Shee, D. W. Cugell, and J. B. Grotberg.
"Flutter in flow-limited collapsible tubes: a mechanism for generation of
wheezes."** *Journal of Applied Physiology* 66(5), 2251-2261.
[DOI: 10.1152/jappl.1989.66.5.2251](https://doi.org/10.1152/jappl.1989.66.5.2251).

**Evidence:** complete supplied 11-page paper reviewed; consequential Table 1
exponents were checked visually.

Principal experiments use air through thick latex tubes, with rigid end
fittings 60 cm apart and a high-impedance downstream vacuum pump. The
unstretched latex specimen has OD 10.3 mm, wall 1.90 mm, and reported modulus
1.0 MPa. Additional Silastic/water and biological-airway tests should not be
mixed into the same specimen definition (pp. 2252-2255).

Observed wall oscillations are approximately 260-750 Hz, in a subset of buckled,
flow-limited conditions. Flow limitation is necessary **in these experiments**,
not sufficient and not a universal prerequisite for free-end flutter. The paper
distinguishes relatively stationary-throat acoustic flutter from lower-frequency
moving-constriction relaxation motion (pp. 2256-2259).

The viscid-flutter calculation has limited quantitative agreement: one high-flow
comparison is 720 Hz measured versus 522 Hz predicted. The authors acknowledge
that a fixed-mean-gap calculation does not reproduce the experiment's flow
limitation itself (pp. 2259-2260).

**Use:** evidence that not every air-tube oscillation is free-end pipe flutter.
It may supply an additional pressure/geometry mechanism benchmark if that
apparatus is implemented. Its reported acoustic-frequency oscillations are not
a frequency prediction for a fabric dancer.

### R16. Flow limitation and onset are different events (2006)

**C. D. Bertram and J. Tscherry. "The onset of flow-rate limitation and
flow-induced oscillations in collapsible tubes."** *Journal of Fluids and
Structures* 22(8), 1029-1045.
[DOI: 10.1016/j.jfluidstructs.2006.07.005](https://doi.org/10.1016/j.jfluidstructs.2006.07.005).

**Evidence:** complete supplied 17-page paper reviewed.

The fluid is **70:30 glycerine:water**, not air. The silicone tube is 12 mm ID,
1 mm wall, and 228 mm unsupported length, supported horizontally in air.
Upstream reservoir and external pressure are held equal and constant, while
downstream reservoir pressure is reduced; tube-end pressures differ from
reservoir settings because of circuit losses (pp. 1030-1032).

Flow reaches a maximum before any self-excitation, and flow limitation can
occur without oscillation. Where oscillations appear, they begin after the
flow maximum, near a subsequent minimum (pp. 1032-1034). A Reynolds-number
threshold near 290-295 is specific to one tested tube/protocol, not a universal
instability criterion.

Frequency depends strongly on downstream length/inertance even when peak/onset
flow coordinates change little. Mounting, ageing, twist, viscosity, and uncertain
throat geometry affect comparisons. The proposed local wave-speed/choking
interpretation is supported but not established as an exact onset predictor
(pp. 1034-1044).

**Use:** motivate measuring flow restriction and dynamic instability separately.
Do not assume that reaching a particular constriction area must immediately
produce oscillation.

### R17. Collapsible-tube nonlinear dynamics and synthesis

- **C. D. Bertram, C. J. Raymond, and T. J. Pedley (1991). "Application of
  nonlinear dynamics concepts to the analysis of self-excited oscillations of a
  collapsible tube conveying a fluid."** *Journal of Fluids and Structures*
  5(4), 391-426.
  [DOI: 10.1016/0889-9746(91)90421-K](https://doi.org/10.1016/0889-9746(91)90421-K).
  Complete supplied 36-page paper reviewed. Aqueous liquid flows from a
  constant-head circuit through a silicone tube in an external air-pressure
  chamber. Tested lengths are 4.0-34.2 diameters, with all recorded cases
  `Re > 4400`; neither is a universal onset boundary. Absolute diameter/wall
  dimensions are not restated here and require the cited earlier apparatus
  papers (pp. 393-394). Multiple frequency regimes, overlapping state regions,
  approach-direction dependence, and mounting sensitivity are observed.
  Despite nonlinear-dynamics analyses, the authors explicitly do **not**
  unequivocally establish deterministic chaos (pp. 420-422).
- **M. Heil and A. L. Hazel (2011). "Fluid-Structure Interaction in Internal
  Physiological Flows."** *Annual Review of Fluid Mechanics* 43, 141-162.
  [DOI: 10.1146/annurev-fluid-122109-160703](https://doi.org/10.1146/annurev-fluid-122109-160703).
  Bibliographic lead, not read in this search.
- **K. Kounanis and D. S. Mathioulakis (1999). "Experimental flow study within a
  self oscillating collapsible tube."** *Journal of Fluids and Structures*
  13(1), 61-73.
  [DOI: 10.1006/jfls.1998.0191](https://doi.org/10.1006/jfls.1998.0191).
  Complete supplied 16-page PDF reviewed. Water flows through an 8 mm-ID,
  0.2 mm-wall, 80 mm silicone tube submerged in stationary water and attached
  to rigid inlet/outlet pipes (pp. 63-64). Oscillation begins with small positive
  **inlet** transmural pressure, around 50 mm water, not that pressure everywhere
  in the tube. Observed asymmetric separation precedes moving-neck collapse
  in this setup; local reversal occurs on reopening (pp. 65-70).
  Inserting a catheter near the neck can change or stop motion, limiting pressure
  interpretation (p. 66). This is a measurement study, not a validated forward
  model or a verified public raw-data archive.

These are secondary reading priorities unless the project chooses a
Starling-resistor-style fixture. Many studies concern liquid-filled tubes,
external compression, and two supported ends. Negative transmural-pressure
collapse and bending-induced kinking under positive internal pressure must not
be treated as the same loading condition.

### R18. Gas-control-volume deployment, not cyclic dancing (2002)

**John T. Wang and Arthur R. Johnson. "Deployment Simulation of
Ultra-Lightweight Inflatable Structures."** AIAA Paper 2002-1261.
[NASA record and paper](https://ntrs.nasa.gov/citations/20030000995).

**Evidence:** primary NASA abstract and full-text transcription read.

The simulations use LS-DYNA control volumes and an ideal-gas law for folded
inflatable tubes. Inflation rate, residual air, and gravity affect deployment;
kinks can delay deployment and release as pressure rises.

**Use:** gas-volume coupling, startup conditions, and gravity/residual-air
sensitivity. This is not a continuously vented flow-driven oscillation benchmark
or validation that a chamber model produces dancing. No experimental validation
was established from the reviewed text.

### R19. Fluidic-network implementation framework (2023)

**Arne Baeyens, Bert Van Raemdonck, Edoardo Milana, Dominiek Reynaerts, and
Benjamin Gorissen. "FONS: a Python framework for simulating nonlinear inflatable
actuator networks."** IEEE RoboSoft, pp. 1-6.
[DOI: 10.1109/RoboSoft55895.2023.10122049](https://doi.org/10.1109/RoboSoft55895.2023.10122049).
[FONSim documentation and paper link](https://fonsim.readthedocs.io/en/dev/introduction.html).

**Evidence:** primary project documentation read; conference paper not read in
this search.

Supports gas/liquid networks, nonlinear pressure-volume components,
compressible-flow approximations, and flow losses. Components can use measured
characteristics.

**Use:** implementation patterns or an independently checked pneumatic
subsystem. A network framework does not supply the missing fabric mechanics,
flow-turning forces, or a calibrated kink resistance law automatically.

### How the previously discussed particle-fluid references fit

The SPH tutorial, Harada's cloth-fluid work, and the 2026 SPHinXsys shell
formulation remain numerical-method references, not published Air Dancer
stability datasets. They are useful if selecting a spatial fluid solver:

- [Koschier et al., SPH tutorial](https://sph-tutorial.physics-simulation.org/).
- [Harada et al., 2007 cloth/fluid paper](https://diglib.eg.org/items/f67138bc-ae86-4d12-b5be-b9938127bdb1).
- [Wu et al., 2026 shell-related SPH framework](https://arxiv.org/abs/2602.19429).

These links are retained from the earlier method investigation; this search
did not re-audit their implementations. Choosing SPH instead of a reduced model
does not remove the need to match the experimental structure, boundaries,
resolution, and onset protocol.

## 9. Data and reading shortlist

| Priority | Start here | Available evidence | Best project role |
|---|---|---|---|
| 1 | R1, Cros et al. 2012 | Complete paper; onset examples and curves | Primary upright stability target |
| 2 | R4, Donato Angulo et al. 2022 | Full paper; measured fold torque, source curve, shape maps | Closest sharp-fold reduced-model prior art and model-only oscillation test |
| 3 | R13-R14, Comoretto et al. 2025 | Main article and supplementary methods; public experimental/model package | Calibrate/test kink mechanics and pneumatic coupling |
| 4 | R3, Orozco Estrada et al. 2020 | Full article, public pressure data, MATLAB analysis | Hanging-tube pressure/intermittency comparison |
| 5 | R8, Paidoussis 1970 and 1969 report, then R7/R9 | Full texts; standing-air numerical thresholds and specimen table | Verify the baseline behind R1 before deforming-section comparisons |
| 6 | R2, Castillo Flores and Cros 2009 | Full paper; classifier and finite-record measurements | Reopening front and upright/fluctuating time fractions |
| 7 | R5-R6, Fichter and Le Van/Wielgosz | Structural theory with stated validity limits | Independent inflated-bending validation |
| 8 | R12, Gay-Balmaz and Putkaradze | Open theoretical framework | Momentum-aware expandable-flow formulation |

For an initial course-scale investigation, select **one direct experiment and
one structural or pneumatic component benchmark**, rather than trying to
reproduce all these apparatuses. The direct study and ingredient benchmark
should constrain complementary quantities, not be tuned independently until
both merely look plausible.

### What is already established versus what remains a project question

| Already established in relevant prior work | Potential project question |
|---|---|
| Flow can destabilize a tube with an initially open passage | Does the implemented model recover the published onset trend under matched conditions? |
| Pressure, kink mechanics, and resistance can create self-oscillation | Which measured ingredient is needed for this tube and operating range? |
| Reduced articulated models reproduce folded equilibria qualitatively, but R4 also predicts unobserved oscillation regimes | Do moving shell folds remove those modes and improve held-out shape predictions? |
| Inflation/prestress changes structural response | Does assuming constant effective EI explain a measurable part of the onset error? |
| Boundary conditions and supports affect instability | How much does a realistic blower curve or cuff change the predicted stability region? |

None of the right-hand questions is guaranteed to be new merely because it can
be asked. Establish the exact comparison against the full papers and confirm
the intended scope with course staff.

## 10. Remaining gaps and reproduction prerequisites

The previously missing classical papers and Science supplement have now been
supplied. Remaining gaps are chiefly calibration, raw observations, and
selection of a matched apparatus, rather than access to those papers.

1. Request original R1 onset points, uncertainty estimates, blower
   characterization, effective-rigidity measurements, and videos if available.
   Its proposed follow-up measurements are not results already supplied.
2. Resolve R2's 39 cm methods/35 cm caption inconsistency, and its seam
   description relative to R1, before claiming an exact specimen reconstruction.
3. For R3, associate dataset voltage filenames with manuscript operating powers
   from documentation rather than assumption; reproduce trimming, classifier
   windows/thresholds, and uncertainty. Recover source/sensor calibration if
   absolute pressure-flow matching is required.
4. For R4, digitize the source curve and fold-torque/shape data with uncertainty;
   distinguish partially sealed torque calibration from open-outlet dynamics,
   and manually reached shapes from spontaneous states.
5. For R13, select the exact specimen/protocol and associated raw files before
   fitting the component model; standard flow units and source volume are part
   of that boundary condition.
6. Lower-priority references still not fully reviewed include R6 and its
   erratum, the Heil/Hazel review in R17, and the complete R19 methods. The
   broader Paidoussis textbook is not replaced by the supplied 1969 report.

No full replication package, simulation, or experimental dataset was executed
as part of this literature review. The report identifies verified resources and
testable comparisons; it does not certify replication or establish a new
physical mechanism.

### Supplied-source coverage

The 16 supplied PDFs consist of the following groups. This ledger distinguishes
reading a complete document from reproducing its data or resolving every scanned
equation:

| Reference | Supplied documents | Review scope |
|---|---|---|
| R2 | 2009 article, ten PDF pages including cover | Complete text; apparatus, image classifier, durations, front-speed estimate |
| R3 | 2020 article, 13 pages | Complete text and appendix; apparatus, pressure classes, stochastic model |
| R4 | 2022 article, ten pages | Complete text; torque/source calibration, shape map, unobserved model regimes |
| R7 | 1966 theory and experimental papers | Full-text classical baseline review |
| R8 | 1970 journal paper, 19 pages; 1969 report, 88 scanned pages | Journal text and report OCR; report Table 4 and Appendix V(b) visually checked; graph curves not digitized |
| R9 | 1974 review/analysis, 28 PDF pages | Full-text support/stability review |
| R10 | Both 1961 papers | Full-text articulated-system theory/experiment review |
| R13 | Science main article and supplementary materials | Main study and supplementary methods/model review |
| R15 | Gavriely et al. 1989, 11 PDF pages | Full-text collapsible-airway experiment review |
| R16 | Bertram/Tscherry 2006, 17 PDF pages | Full-text flow-limitation/onset experiment review |
| R17 | Bertram et al. 1991 and Kounanis/Mathioulakis 1999 | Full-text collapsible-tube dynamics/measurement review; does not include Heil/Hazel |

R1 and the other previously accessible sources retain the specific evidence
levels stated in their entries. No supplied PDF has been added to the repository.
