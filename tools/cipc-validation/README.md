# C-IPC tube evaluation (local branch)

This prototype evaluates the Apache-2.0 C-IPC implementation at revision
`9c6cbe3a5bef09a967ca8d420056adfafdf1fc9a`. It does not replace the native viewer
or certify a calibrated fabric. All generated/dependency files live under ignored
`out/cipc/`. No pressure or fan systems are used.

## Product-scale geometry

Profiles `profiles/ten-foot-open.json` and `profiles/ten-foot-restricted.json`
use documented nominal 3.048 m height and 0.3048 m diameter (10 ft by 12 in).
The open tube is a simplified Vertitube comparison. The restricted tube has an
assumed 0.25 outlet-area ratio (0.1524 m outlet diameter) and an assumed 0.1524 m
conical shoulder height. Neither outlet construction is a measured specification
of the cited commercial product. No arms, cuff reinforcement, seams or blower
housing are added; the base ring represents the cuff attachment.

Generate geometry without C-IPC execution:
`wsl -d Ubuntu -- python3 tools/cipc-validation/tube.py --upstream out/cipc/upstream --output out/cipc/geometry-open --profile tools/cipc-validation/profiles/ten-foot-open.json --geometry-only`
Use the restricted profile and a fresh output directory for the other variant.
Then run `wsl -d Ubuntu -- python3 tools/cipc-validation/visualize.py out/cipc/geometry-open`.
Open the resulting `playback.html`; this is a static geometry preview, not a
simulation. Both previews have been generated locally.

To run physics, pass the same `--profile` to the existing simulation command
without `--geometry-only`. Existing material assumptions are unchanged.
At 20 by 60, each profile has 1200 vertices, 2360 outward-wound triangles and
exactly two open boundary loops. The nominal circumference is 0.957557 m;
polygon circumference is 0.953624 m (reported, not silently rescaled). Restricted
outlet polygon area is exactly one quarter of base polygon area. OBJ files and
metadata are in ignored output folders; versioned profiles reproduce them.

## Build (WSL Ubuntu)

Prerequisites: build-essential, cmake, ninja-build, python3-dev, python3-venv,
python3-pip, zlib1g-dev, libboost-dev, libeigen3-dev, freeglut3-dev, libgmp-dev.
The installed WSL environment was approved separately. Run from repository root:

`wsl -d Ubuntu -- bash /mnt/c/Users/Jameson/source/repos/CS184Final/tools/cipc-validation/build.sh`

The upstream CMake hardcodes Linux compiler paths. This workflow uses the Eigen
linear solver instead of the optional CHOLMOD dependency. Python 3.12 requires
pybind11 2.13.6 instead of the upstream bundled 2.4 development version. The
property-tree Python binding also needs a compatibility trait/ownership patch;
these patches are applied only to the ignored checkout, not its shell mechanics.
The bundled meta library also needs a qualified alias reference for GCC 13.
Kokkos and other upstream transitive dependencies are fetched during configure;
their revisions are not all pinned upstream, so this is not yet a fully locked
reproducible distribution. AVX2/FMA CPU support is required by upstream flags.

## Run

### Current cloth comparison

The default mode is now `--mode strain-limited`: membrane Young's modulus is
0.01 times the 3 MPa reference value (30 kPa), while the bending multiplier is
counter-scaled from 0.1 to 10 to keep bending rigidity unchanged. An
extension-only barrier uses coefficient 1e3 and an assumed upper stretch 1.06;
there is no compression lower bound. This follows the strategy and multiplier
pattern in upstream `Projects/FEMShell/11_membrane_locking.py`, not a measured
nylon dataset. See the C-IPC paper introduction and supplement Section 2:
https://ipc-sim.github.io/C-IPC/file/paper_small.pdf and
https://ipc-sim.github.io/C-IPC/file/supp.pdf.

The current default geometry is 20 by 60, with zero hinge rest curvature, a
fixed base cuff and fixed floor. A smooth centerline bend is applied after
reference initialization. The previous abrupt free-vertex rotation was not
feasible under extension limiting and has been removed. Use a fresh output
directory for each run; existing recorded frames are rejected to prevent mixing.

Matched two-second runs completed with 61 frames each:

| Mode | Mean vertex height drop | Final maximum tube height |
| --- | --- | --- |
| baseline (no strain limit) | 0.012715 m | 1.935924 m |
| strain-limited (reduced membrane) | 0.936167 m | 0.222517 m |

Both final frames were finite and the cuff/floor displacement was zero at OBJ
precision. Bending, mass, geometry, timestep, initial bend and contact settings
were matched. Membrane stiffness and extension limiting differ intentionally;
these results support the locking-treatment approach but do not establish an
equivalent calibrated material or mesh/timestep convergence.

Open `out/cipc/strain-limited-smooth/playback.html` for the falling cloth variant
and `out/cipc/baseline-smooth/playback.html` for the matched baseline. To reproduce,
use the command below with a fresh output path and `--mode strain-limited` or
`--mode baseline`. `--extension-limit` exposes the assumed stretch limit.

### Historical prototype

`wsl -d Ubuntu -- /mnt/c/Users/Jameson/source/repos/CS184Final/out/cipc/venv/bin/python /mnt/c/Users/Jameson/source/repos/CS184Final/tools/cipc-validation/tube.py --upstream /mnt/c/Users/Jameson/source/repos/CS184Final/out/cipc/upstream --output /mnt/c/Users/Jameson/source/repos/CS184Final/out/cipc/tube --frames 60`

The original prototype specimen was a 2 m high, 1 m circumference, 12-by-20 open tube with the base
ring fixed. It starts leaning 1 degree, has no floor, and uses earth gravity.
Surface density is assumed 0.083 kg/m². The volumetric density is derived from
an assumed 0.2 mm thickness; Young's modulus 3 MPa, Poisson ratio 0.3 and bending
multiplier 0.1 are uncalibrated. The bending reference is upstream's initial
shell configuration; this differs from the native flat-sheet reference and must
be accounted for when comparing behavior. It is not a matched constitutive-model
comparison. The upstream isotropic corotated model is not measured woven nylon.

The integration timestep is 0.01 s, with output at 30 simulated frames/s.
Computation may be substantially slower than real time. Use `--frames 2` first
for a smoke test. A two-second run requires 60 frames and is not guaranteed to
show complete collapse or calibrated motion.

## Visualize

`wsl -d Ubuntu -- python3 /mnt/c/Users/Jameson/source/repos/CS184Final/tools/cipc-validation/visualize.py /mnt/c/Users/Jameson/source/repos/CS184Final/out/cipc/tube`

Open `out/cipc/tube/playback.html` in a Windows browser. It is standalone and
requires no network. Play/pause and scrub the slider; drag to orbit. Playback
shows recorded simulated time, not solver wall time. This simple orthographic
mesh display is not a contact/intersection verifier.

## Suitability

C-IPC provides an integrated discrete-shell/contact nonlinear solver and
Python driver with pinned boundaries and OBJ output. It is a promising reference
backend, but its current build needs compatibility work on Ubuntu 24.04/Python
3.12. Native MSVC integration and interactive real-time operation are not
established. Assess actual behavior, material conventions, accuracy and cost
before replacing the project backend.

## Validated local result

The complete WSL build, two-frame smoke test, and 60-frame run completed with
exit code 0. The run selected exactly the 12 base-ring vertices. Output contains
61 frames (including the initial state) and 240 vertices per frame. Final vertex
coordinates are finite and base-ring displacement was zero at OBJ precision.
At two simulated seconds, maximum height changed from 2.002505 m to 1.999874 m;
unweighted mean vertex height fell only 0.00178728 m. Thus this prototype does
not demonstrate lightweight-cloth collapse. An established solver does not by
itself fix constitutive assumptions, reference bending, resolution or mounting.

`out/cipc/tube/playback.html` contains actual recorded C-IPC frames, not a
procedural animation. The source snapshot is on the local
`experiment/cipc-tube-validation` branch. No remote push was performed.
Before adopting C-IPC, compare its material/rest-angle conventions with a
physical specimen and run refinement/parameter studies without tuning solely
to manufacture collapse.
