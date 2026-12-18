<p align="center">
  <img src="docs/hero.svg" alt="beamlab: a cantilever beam solver checked against the closed form" width="880">
</p>

<p align="center">
  <a href="#the-solver-against-the-closed-form">Verified</a> &nbsp;·&nbsp;
  <a href="#the-same-mass-spent-deeper">The bracket trade</a> &nbsp;·&nbsp;
  <a href="#limits">Limits</a> &nbsp;·&nbsp;
  <a href="#reproduce-it">Reproduce it</a>
</p>

<p align="center">
  <img alt="python" src="https://img.shields.io/badge/python-3.10%2B-0b7285?style=flat-square">
  <img alt="deps" src="https://img.shields.io/badge/deps-numpy%20%C2%B7%20matplotlib-0b7285?style=flat-square">
  <img alt="element" src="https://img.shields.io/badge/element-cubic%20Hermite-1f6f43?style=flat-square">
  <img alt="code licence" src="https://img.shields.io/badge/code%20licence-not%20chosen-6b7280?style=flat-square">
</p>

**A beam solver that is checked against the closed form, and a bracket trade that comes out of the check.**

beamlab does two things. It solves a uniform Euler-Bernoulli beam with two-node cubic Hermite
elements - deflection, rotation, reactions and natural frequencies - and it reports, next to every
number, the closed-form answer it is supposed to reproduce. Then it uses the solver on the question a
bracket actually asks: given a mass budget, where should the material go.

The distinction the whole repository turns on: **the static answer is exact** for a uniform beam with
a nodal load, because the exact solution is a cubic and the element contains every cubic; **the
frequencies are not**, because the mode shapes are still cubics, and the mesh convergence is measured
rather than assumed.

## The solver against the closed form

```bash
python3 -m beamlab verify
```

```
| mode | finite element | closed form | difference |
| --- | --- | --- | --- |
| tip deflection, 50 N | 2.358847e-02 m | 2.358847e-02 m | -3.8e-13 |
| mode 1 | 52.26 Hz | 52.26 Hz | +0.000% |
| mode 2 | 327.53 Hz | 327.53 Hz | +0.000% |
| mode 3 | 917.10 Hz | 917.10 Hz | +0.000% |

| elements | first mode | closed form | error | observed order |
| --- | --- | --- | --- | --- |
| 2 | 52.2893 Hz | 52.2640 Hz | 4.83e-02% | - |
| 4 | 52.2657 Hz | 52.2640 Hz | 3.27e-03% | 3.89 |
| 8 | 52.2641 Hz | 52.2640 Hz | 2.08e-04% | 3.97 |
| 16 | 52.2640 Hz | 52.2640 Hz | 1.31e-05% | 3.99 |
| 32 | 52.2640 Hz | 52.2640 Hz | 7.53e-07% | 4.12 |
| 64 | 52.2640 Hz | 52.2640 Hz | 1.15e-06% | -0.61 |

The tip deflection is the closed form to round-off on every mesh, because the exact solution
of a uniform beam under a nodal load is a cubic and a cubic Hermite element contains every
cubic. The frequencies are not exact - the mode shapes are still cubics - and they close at
fourth order until round-off takes over, which is the row where the observed order stops
meaning anything.
```

Two things to read there. The tip deflection row is the closed form to round-off on every mesh from
one element up, and that is a property of the element, not a coincidence: the interpolation contains
every cubic, the exact solution of a uniform beam under a nodal load is a cubic, so the discrete
answer is the continuous one. The frequency rows are the other kind of claim. The first mode closes at
fourth order on the 4 to 16 element rows - 3.89, 3.97, 3.99 - and then stops, because at 64 elements
the error is round-off and the observed order there is noise, not convergence. Reporting that row
rather than trimming the table is the point.

<p align="center">
  <img src="results/verify.png" alt="left: deflection along the beam against the closed-form tip value; right: first-mode error against mesh size with a fourth-order reference line" width="880">
</p>

## The same mass spent deeper

A bracket is a mass budget and a stiffness requirement. The first sweep varies the section thickness
at a fixed width, which shows the exponent - four times the thickness is four times the mass and a
sixty-fourth of the tip deflection - and it is the wrong question, because it lets the mass change
too. The second table holds the mass at 81 g and spends it differently:

```bash
python3 -m beamlab bracket
```

```
| thickness | mass | second moment | tip deflection | first mode | stiffness per kg |
| --- | --- | --- | --- | --- | --- |
| 2.0 mm | 40.5 g | 2.000e-11 m4 | 188.708 mm | 26.1 Hz | 131 1/(m kg) |
| 3.0 mm | 60.7 g | 6.750e-11 m4 | 55.913 mm | 39.2 Hz | 294 1/(m kg) |
| 4.0 mm | 81.0 g | 1.600e-10 m4 | 23.588 mm | 52.3 Hz | 523 1/(m kg) |
| 6.0 mm | 121.5 g | 5.400e-10 m4 | 6.989 mm | 78.4 Hz | 1.18e+03 1/(m kg) |
| 8.0 mm | 162.0 g | 1.280e-09 m4 | 2.949 mm | 104.5 Hz | 2.09e+03 1/(m kg) |

Four times the thickness is four times the mass, sixty-four times the second moment and a
sixty-fourth of the tip deflection: 188.71 mm at 2.0 mm of section, 2.949 mm at 8.0 mm, for
40 g against 162 g. At a fixed width, thickness is simply bought with mass and stiffness per
kilogram rises 16.0x across the sweep - which is why the interesting question is the other
one, the same mass spent differently.

| depth | width for 81 g | second moment | tip deflection | first mode |
| --- | --- | --- | --- | --- |
| 2.0 mm | 60.0 mm | 4.000e-11 m4 | 94.354 mm | 26.1 Hz |
| 3.0 mm | 40.0 mm | 9.000e-11 m4 | 41.935 mm | 39.2 Hz |
| 4.0 mm | 30.0 mm | 1.600e-10 m4 | 23.588 mm | 52.3 Hz |
| 6.0 mm | 20.0 mm | 3.600e-10 m4 | 10.484 mm | 78.4 Hz |
| 8.0 mm | 15.0 mm | 6.400e-10 m4 | 5.897 mm | 104.5 Hz |
| 12.0 mm | 10.0 mm | 1.440e-09 m4 | 2.621 mm | 156.8 Hz |

Same 81 g, six times the depth and a sixth of the width: the second moment rises 36x, the
tip deflection falls from 94.35 mm to 2.621 mm and the first mode goes from 26.1 Hz to 156.8
Hz. At equal mass the material wants to be as far from the neutral axis as the section
allows, which is the sentence this table exists to earn.
```

Same 81 g, six times the depth and a sixth of the width: the second moment rises 36x, the tip
deflection falls from 94.35 mm to 2.62 mm and the first mode goes from 26.1 Hz to 156.8 Hz. With the
mass fixed, rho w t is fixed, so the width falls as the depth rises and the second moment rises as the
square of the depth - the material wants to be as far from the neutral axis as the section allows.
That is the sentence the table exists to earn, and it is the opposite of what the fixed-width sweep
suggests if you read only its last column.

<p align="center">
  <img src="results/equal_mass.png" alt="tip deflection against section depth at a fixed 81 g mass: a straight line on log axes, falling as the square of the depth" width="620">
</p>

## A mass on the end

A bracket that carries something is the case the frequency problem was missing: the Limits used to
say the model has the section's own mass and nothing else. `tip_mass` adds a point mass to the
transverse degree of freedom of the free end, which is what a motor or a payload bolted there looks
like to a first mode, and `python3 -m beamlab tipmass` puts it beside the closed form.

The closed form is the transcendental equation for a cantilever with an end mass,

```text
1 + cos(lam) cosh(lam) + lam mu (cos(lam) sinh(lam) - sin(lam) cosh(lam)) = 0,   mu = M / (rho A L)
f = (lam^2 / 2 pi) sqrt(EI / (rho A L^4))
```

solved here by bisection, so it is an independent answer rather than the element model checked
against itself. The section is the same 30 by 12 mm aluminium bracket, 250 mm long, 243 g of it.

| tip mass / beam mass | tip mass | first mode, 32 elements | first mode, 4 elements | closed form | error, 32 elements | error, 4 elements |
| --- | --- | --- | --- | --- | --- | --- |
| 0.00 | 0.0 g | 156.79 Hz | 156.80 Hz | 156.79 Hz | +7.86e-07% | +3.27e-03% |
| 0.10 | 24.3 g | 132.35 Hz | 132.35 Hz | 132.35 Hz | +5.08e-07% | +1.65e-03% |
| 0.25 | 60.7 g | 110.44 Hz | 110.45 Hz | 110.44 Hz | +1.49e-07% | +7.98e-04% |
| 0.50 | 121.5 g | 89.91 Hz | 89.91 Hz | 89.91 Hz | +2.58e-07% | +3.48e-04% |
| 1.00 | 243.0 g | 69.45 Hz | 69.45 Hz | 69.45 Hz | -1.83e-08% | +1.23e-04% |
| 2.00 | 486.0 g | 51.65 Hz | 51.65 Hz | 51.65 Hz | +9.93e-08% | +3.75e-05% |
| 5.00 | 1215.0 g | 33.75 Hz | 33.75 Hz | 33.75 Hz | -3.52e-08% | +6.82e-06% |

Two things are worth reading off it. The first is the size of the effect: a mass equal to the
bracket's own takes the first mode from 156.8 Hz to 69.4 Hz, a 56% cut, and five times the bracket's
mass takes it to 33.8 Hz. A bracket designed on the empty beam's mode is not the bracket that gets
built. The second is that the tip mass makes the model easier rather than harder: four elements are
3.3e-03% high on the empty beam and 1.2e-04% high at equal mass, because a heavy tip pulls the mode
towards the linear shape a cubic element can hold exactly. The mesh converges from above in every
row, at the fourth order the empty beam already showed.

## A mass somewhere in the span

The tip is the case with a closed form, and it is also the expensive one. `payload` puts the same mass
on a node anywhere along the span and moves it outwards, and the two ends of the sweep are the check:
at the root the mass must change nothing, and at the free end the element model must land on the
tip-mass transcendental.

```bash
python3 -m beamlab payload --payload-mass 0.5
```
```
| payload position | first mode, 20 elements | first mode, 40 elements | bare beam | drop | mesh gap | closed form |
| --- | --- | --- | --- | --- | --- | --- |
| 0.00 L | 156.79 Hz | 156.79 Hz | 156.79 Hz | -0.0% | -4.59e-06% | - |
| 0.10 L | 156.61 Hz | 156.61 Hz | 156.79 Hz | 0.1% | -5.03e-06% | - |
| 0.20 L | 154.14 Hz | 154.14 Hz | 156.79 Hz | 1.7% | -5.13e-06% | - |
| 0.30 L | 145.32 Hz | 145.32 Hz | 156.79 Hz | 7.3% | -4.57e-06% | - |
| 0.40 L | 129.32 Hz | 129.32 Hz | 156.79 Hz | 17.5% | -3.90e-06% | - |
| 0.50 L | 110.73 Hz | 110.73 Hz | 156.79 Hz | 29.4% | -2.02e-06% | - |
| 0.60 L | 93.65 Hz | 93.65 Hz | 156.79 Hz | 40.3% | 2.16e-07% | - |
| 0.70 L | 79.40 Hz | 79.40 Hz | 156.79 Hz | 49.4% | -1.25e-06% | - |
| 0.80 L | 67.85 Hz | 67.85 Hz | 156.79 Hz | 56.7% | 4.60e-07% | - |
| 0.90 L | 58.54 Hz | 58.54 Hz | 156.79 Hz | 62.7% | 6.47e-08% | - |
| 1.00 L | 51.00 Hz | 51.00 Hz | 156.79 Hz | 67.5% | 8.06e-08% | 51.00 Hz |
```

A 0.5 kg payload is 28% of this bracket's own mass and costs 0.1% of the first mode at a tenth of the
span, 29% at mid-span and 67% at the free end. That is the mode shape, not the mass: a cantilever's
first mode barely moves near the root, so a payload bolted there is almost free and the same payload
on the end is the most expensive place it can go. A bracket designed with the payload assumed at the
tip is conservative against one that puts it at the root, and the table is the size of that
difference rather than an argument about it.

The middle rows have no closed form - a mass at an interior point splits the beam into two segments
and the transcendental becomes an eight-by-eight determinant - so the mesh is what carries them, and
the two end rows are what validate the mesh: the tip row reproduces the transcendental at 51.00
against 51.00 Hz, and the root row reproduces the bare beam. Twenty and forty elements agree to a
part in ten million in every row, so the discretisation is not what is being read in the middle.

## A distributed load, and where the exactness really stops

The Limits said a distributed load makes the static answer approximate. That is not what happens: a
uniform beam with the load assembled consistently - `wL/2` at each end plus `wL^2/12` in each end's
rotation - gives the *exact* nodal deflections at every element count, one element included, because
the cubic element is exact at its nodes for this load. What is approximate is the answer between the
nodes, where the cubic shape function cannot follow the quartic curve:

```bash
python3 -m beamlab udl
```
```
| elements | tip deflection | closed form | tip error | mid-element error |
| ---: | ---: | ---: | ---: | ---: |
| 1 | 8.190440e-05 m | 8.190440e-05 m | -1.7e-14% | -5.88% |
| 2 | 8.190440e-05 m | 8.190440e-05 m | -3.3e-14% | -1.23% |
| 4 | 8.190440e-05 m | 8.190440e-05 m | +1.5e-12% | -0.28% |
| 8 | 8.190440e-05 m | 8.190440e-05 m | +4.8e-11% | -0.07% |
```

So the tip is exact to machine precision at any mesh, and the field between the nodes converges at
second order: 5.9% at one element, 1.2% at two, 0.28% at four, halving four times per refinement. The
practical reading is the one a user needs: if the question is where the end of the bracket goes, the
mesh does not matter; if it is the shape of the bracket in the middle - a clearance check against
something underneath - one element is 6% out and four is a third of a percent.

The Limits entry is corrected to say this, and to keep the part that was right: a taper, a support in
the middle or a load that is not a polynomial in the element still make the answer approximate
everywhere, not just between nodes.

## Compression, and the load at which the first mode reaches zero

The Limits say the model is linear and static with no buckling. A compressive axial load softens a beam
- the geometric stiffness subtracts from the elastic one - so the frequency falls with the load and
reaches zero at the load that buckles it. `element_geometric_stiffness` adds the standard consistent
matrix and `buckling_load` bisects on the load where the first frequency reaches zero:

```bash
python3 -m beamlab buckling
```
```
| compression | first mode | against unloaded |
| ---: | ---: | ---: |
| 0.00 Pcr | 154.58 Hz | 1.000 |
| 0.25 Pcr | 135.13 Hz | 0.874 |
| 0.50 Pcr | 111.43 Hz | 0.721 |
| 0.75 Pcr | 79.63 Hz | 0.515 |
| 0.90 Pcr | 50.70 Hz | 0.328 |
| 0.99 Pcr | 16.10 Hz | 0.104 |
```

The element model gives 11767.7 N for this bracket as a cantilever, against Euler's `pi^2 EI / (4 L^2)`
of the same 11767.7 - a ratio of 1.00000 - and four times that as a pinned column, which the test also
pins. That agreement is the check that the geometric matrix and its sign are right; the sign is the only
thing that decides whether a load stiffens the beam or buckles it. A tensile load stiffens
the same beam by the same rule, and the sign is the only thing that decides which of the two happens.

What this does not do is follow the post-buckled shape: at the critical load the linear model says the
frequency is zero and beyond it says nothing at all, because the assumption that deflections are small
has already failed. So the number here is a limit to design against, not a behaviour to simulate.

## A tapered bracket, and the uniform section it is usually checked as

The Limits say every element in a run has the same section. Nothing in the element formulation needs
that - each element's stiffness is its own EI over its own length - so `assemble_stepped` takes a list.
It is checked against the closed form for a stepped cantilever, which Castigliano gives as
`P/(3EI)` of `((L-a)^3 - (L-a-l)^3)` per segment: on a two-segment beam with the step on a node the two
agree to 3e-12 relative, so the assembly is right and what follows is about the taper rather than the
code.

A 250 mm bracket 30 mm wide, 40 N at the tip, tapering from 12 mm at the root:

```bash
python3 -m beamlab taper
```
```
| root depth | tip depth | tapered | uniform at the root depth | same mass, uniform | tapered / root | tapered / same mass |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 12 mm | 12 mm | 0.699 mm | 0.699 mm | 0.699 mm | 1.00 | 1.00 |
| 12 mm | 10 mm | 0.800 mm | 0.699 mm | 0.907 mm | 1.14 | 0.88 |
| 12 mm | 8 mm | 0.939 mm | 0.699 mm | 1.208 mm | 1.34 | 0.78 |
| 12 mm | 5 mm | 1.289 mm | 0.699 mm | 1.967 mm | 1.84 | 0.66 |
```

Two comparisons are in that table because they answer different questions. Against the uniform beam at
the root depth - what a uniform-section package reports for the same outline - the taper is 1.84 times
more flexible at the sharpest tip, so ignoring the taper is optimistic exactly where a designer would
trust it. Against the uniform beam of the *same mass* the taper is better by a third, 0.66 of its
deflection, which is the reason to taper at all: the material moved out of the tip is doing nothing,
and the same weight arranged as a taper is stiffer.

## What a bolted root costs the first mode

The Limits say the supports are ideal, that a clamped root is perfectly rigid, and that real bolt
joints are the softest part of most brackets. `frequencies(..., root_spring_nm_per_rad=...)` puts the
softness in: the root's deflection stays zero and its slope becomes a spring to ground. On the same
12 mm bracket, against the 3EI/L the root's own bending would give it:

```bash
python3 -m beamlab rootspring
```
```
| root stiffness | against 3EI/L | first mode | of the clamped mode | closed form |
| ---: | ---: | ---: | ---: | ---: |
| 1000000 N m/rad | 279.57x | 156.4 Hz | 1.00 | 1.00 |
| 357 N m/rad | 0.10x | 40.8 Hz | 0.26 | 0.30 |
| 178 N m/rad | 0.05x | 29.3 Hz | 0.19 | 0.22 |
| 89 N m/rad | 0.02x | 20.9 Hz | 0.13 | 0.16 |
| 36 N m/rad | 0.01x | 13.4 Hz | 0.09 | 0.10 |

```

A root as stiff as the beam itself - 3EI/L, here 3.6 kN m/rad - is not a soft joint, and it still
takes the first mode to 0.26 of the clamped value. That is the number the "supports are ideal" line
was hiding: the clamp is not a small assumption, it is most of the stiffness of a short bracket.

The last two columns are the model beside the estimate a designer would reach for, `f = f_clamped /
sqrt(1 + 3EI/(kL))`. They agree to two figures at a rigid root and the estimate is optimistic by about
15% once the root is soft - 0.30 against the model's 0.26 at 0.1 of the pivot - so a design that leans
on the formula is on the unsafe side of it. The model is the element one; the estimate is a
Dunkerley-style bound, and this is where it stops being a good one.

## What shear deformation costs, at the depth this bracket actually is

The Limits say Euler-Bernoulli is wrong for a stubby beam, that the rule of thumb is a depth under a
tenth of the length, and that at 12 mm on a 250 mm beam this repository is at that edge. The edge is
worth pricing. `timoshenko_frequency` holds the Euler-Bernoulli mode shape and adds the shear energy
to the Rayleigh quotient, `w_T^2 = w_EB^2 / (1 + (EI / k G A) S)` with `S = int w''^2 / int w^2` taken
from the element model's own first mode, `k = 5/6` and `G = E / 2(1 + nu)`:

```bash
python3 -m beamlab shear
```
```
| depth | depth / length | Euler-Bernoulli | with shear | drop |
| ---: | ---: | ---: | ---: | ---: |
| 8.0 mm | 0.032 | 104.53 Hz | 101.95 Hz | 2.46% |
| 12.0 mm | 0.048 | 156.79 Hz | 148.48 Hz | 5.30% |
| 20.0 mm | 0.080 | 261.32 Hz | 227.47 Hz | 12.95% |
| 30.0 mm | 0.120 | 391.98 Hz | 298.92 Hz | 23.74% |
| 40.0 mm | 0.160 | 522.64 Hz | 346.19 Hz | 33.76% |
| 60.0 mm | 0.240 | 783.96 Hz | 398.09 Hz | 49.22% |
```

So the rule of thumb is conservative rather than tight: at 12 mm of depth the first mode is 5.3% lower
than Euler-Bernoulli says, at the tenth-of-the-length line (25 mm) it is 18%, and by 40 mm a
third of the frequency is shear. A bracket designed on the Euler-Bernoulli number is on the stiff side
of the truth, which is the safe direction for a first mode and the wrong direction for anyone who
cares about the mass the mode implies.

Two honest caveats. The estimate holds the Euler-Bernoulli shape fixed, which makes the correction an
upper bound: a mode that is genuinely shear-flexible leans towards a straighter shape and the true
Timoshenko frequency is a little higher than this. And it is a correction to the first mode only -
rotary inertia, which is the other half of Timoshenko, is still absent and matters more at higher
modes.

## Method

Each element has two nodes and two degrees of freedom per node, deflection and slope, with the cubic
Hermite shape functions. The stiffness matrix is the standard EI/L^3 matrix and the mass matrix is the
consistent one, rho A L / 420 times its own coefficient matrix. Supports are applied by removing rows
and columns: a cantilever clamps deflection and slope at the root, a simply supported beam pins
deflection at both ends and leaves the slopes free. Natural frequencies come from the generalised
eigenproblem, reduced to a symmetric standard one through the Cholesky factor of the mass matrix.

The closed forms are the two the element is measured against: PL^3/3EI for the tip deflection, and
f_i = (beta_i^2 / 2 pi) sqrt(EI / (rho A L^4)) with the roots of the support's own characteristic
equation - 1.8751, 4.6941, 7.8548 for the cantilever and pi, 2pi, 3pi for the simply supported beam.

## Limits

- **Euler-Bernoulli only, and the shear cost is now measured.** Rotary inertia is absent and shear
  deformation is absent from the element model; the section above adds shear back as a Rayleigh
  correction and prices it: 5.3% of the first mode at 12 mm of depth on a 250 mm beam, 18% at the
  tenth-of-the-length line, a third at 40 mm. That correction holds the Euler-Bernoulli shape fixed,
  so it is an upper bound, and rotary inertia - the other half of Timoshenko, and the half that
  matters more at higher modes - is still not modelled.
- **Sections can change element by element, materials cannot.** `assemble_stepped` takes an EI and a
  mass per metre for each element, checked against the closed form for a stepped cantilever to 3e-12,
  and the section above prices a taper: at the sharpest tip it is 1.8 times more flexible than the
  uniform beam of the root depth, and a third stiffer than a uniform beam of the same mass. A beam of
  two materials still needs the modulus threaded through as well, which it is not.
- **Linear, static, undamped.** Small deflection, no plasticity, no damping in the frequency
  problem. Buckling is priced rather than modelled: `axial_load_n` adds the geometric stiffness, and the
  section above shows the element model reaching Euler's load to five figures - 11767.7 N for this
  bracket as a cantilever - but past that load the linear assumption has already failed, so there is
  nothing to say about the post-buckled shape. A bracket loaded past its yield is outside this model entirely, and so is one
  whose deflection is large enough to change its own geometry.
- **The supports are ideal, unless you make the root soft.** A pinned end is frictionless, and a
  clamped root is rigid by default; `root_spring_nm_per_rad` replaces that clamp with a rotational
  spring, and the section above prices it - a root as stiff as the beam's own 3EI/L takes the first
  mode to 0.26 of the clamped one. The joint's stiffness is yours to supply: nothing here measures a
  bolt pattern, and the estimate `f/sqrt(1 + 3EI/(kL))` is optimistic by 15% once the root is soft.
- **The tip mass is a point mass with no rotary inertia.** `tip_mass` adds a mass at the free end and
  nothing else: no offset of the payload's centre of mass above or below the neutral axis, no
  rotational inertia about its own centre, no bolt compliance between it and the beam. A real motor
  hangs off the end with all three, and each of them moves the mode again. A payload can also sit on any
  node along the span (`payload`), and it is still one lumped mass: no rotary inertia, no offset of
  its centre of mass above the neutral axis, no bolt compliance. The closed form covers only the tip,
  so an interior payload is an element-model answer validated by the two ends of that sweep rather
  than by a transcendental of its own, and a payload between two nodes is carried by the nearer one -
  the mesh has to put a node under it.
- **The exactness claim is narrower than it looks, but not where it was said to be.** It holds for a
  uniform beam at the nodes, and that includes a distributed load: assembled consistently, a uniform
  load gives exact nodal deflections at any element count, and the section above measures it. What is
  approximate for that case is the deflection between nodes - 5.9% at one element, 0.28% at four - and
  a taper, a support in the middle or a load that is not polynomial within an element make the answer
  approximate everywhere. The frequencies are approximate in every case.

## Reproduce it

```bash
# 1. the solver against the closed form, and the convergence table
python3 -m beamlab verify --json

# 2. the bracket trade, fixed width and equal mass
python3 -m beamlab bracket --json

# 3. a mass on the free end, against the transcendental equation
python3 -m beamlab tipmass --json

# 4. rebuild every figure in this README from the committed result files
python3 tools/make_figures.py

# 5. tests, no pytest needed
python3 tests/test_beamlab.py     # 60 checks
```

Requires Python 3.10+, numpy and matplotlib. Steps 1 to 3 write `results/verify.json`,
`results/bracket.json` and `results/tipmass.json`; step 4 reads only those files.

## Layout

```
beamlab/beam.py         element matrices, assembly, static solve, frequencies, convergence
beamlab/section.py      rectangular and round sections, and the mass that comes with them
beamlab/__main__.py     CLI: verify, bracket
tests/test_beamlab.py   runs without pytest
tools/make_figures.py   rebuilds every figure from the committed result files
results/                the two result files and the two figures
docs/hero.svg           the diagram at the top
```
