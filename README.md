<p align="center">
  <img src="docs/hero.svg" alt="beamlab: a cantilever beam solver checked against the closed form" width="880">
</p>

<p align="center">
  <a href="docs/index.html"><b>Demo page</b></a> &nbsp;·&nbsp;
  <a href="#the-solver-against-the-closed-form">Verified</a> &nbsp;·&nbsp;
  <a href="#the-same-mass-spent-deeper">The bracket trade</a> &nbsp;·&nbsp;
  <a href="#limits">Limits</a> &nbsp;·&nbsp;
  <a href="#reproduce-it">Reproduce it</a>
</p>

<p align="center">
  <img alt="python" src="https://img.shields.io/badge/python-3.10%2B-0b7285?style=flat-square">
  <img alt="deps" src="https://img.shields.io/badge/deps-numpy%20%C2%B7%20matplotlib-0b7285?style=flat-square">
  <img alt="element" src="https://img.shields.io/badge/element-cubic%20Hermite-1f6f43?style=flat-square">
  <img alt="code licence" src="https://img.shields.io/badge/code%20licence-MIT-1f6f43?style=flat-square">
  <img alt="ci" src="https://github.com/youssef-volt/beamlab/actions/workflows/ci.yml/badge.svg">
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

## Run it

```bash
pip install -r requirements.txt
python3 -m beamlab verify      # the solver against the closed form, and the convergence table
python3 tests/test_beamlab.py
```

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

## A payload between two nodes, and what the snap costs

The paragraph above says twenty and forty elements agree to a part in ten million in every row. That
is true of every row in that table, and it is true for a reason the table cannot show: every position
in it is `k/n` of both meshes, so the payload lands on a node of both and the "mesh gap" column is
measuring round-off rather than the discretisation. A payload at a position that is not a node is
carried by the nearer one - `assemble` takes the node index, and the mesh has to put a node under the
payload.

`snap` prices what happens when it does not. For each mesh the payload goes at the midpoint of an
element, half an element from either node and the worst a snap can be, and is carried by the node at
its inner end; the comparison is the same payload on twice the mesh, where that midpoint is a node and
nothing is snapped. The first column is the control: the same comparison with the payload on a node of
both meshes, which is the mesh's own convergence.

```bash
python3 -m beamlab snap
```
```
| mesh | worst gap, payload on a node | worst gap, payload at an element midpoint |
| ---: | ---: | ---: |
| 4 | -0.0026% | -18.88% |
| 8 | -0.0002% | -9.92% |
| 16 | -0.0000% | -5.12% |
| 20 | -0.0000% | -4.12% |
| 32 | -0.0000% | -2.59% |
| 64 | -0.0001% | -1.31% |
```

A payload on a node is converged to four figures at every mesh here, so when the node is under it the
mesh is not the problem. Half an element off, it is: 18.9% at four elements, 4.1% at twenty, 1.3%
at sixty-four. The error is first order in the element size - it halves when the mesh doubles, 18.88
to 9.92 to 5.12 - which is the signature of a geometric error rather than a discretisation one: the
payload is in the wrong place, not the beam. And it always raises the frequency, because the nearer
node is towards the root, where the first mode moves less, so a snapped model is a stiffer bracket
than the real one. That is the unconservative direction for a payload whose position is known and the
conservative one for a payload whose position is not.

At the payload table's own twenty elements the worst position costs 4.1% of the first mode, against
the 0.1% that table shows the payload costing at a tenth of the span. A mesh that wanted a tenth of a
percent would have to be about 824 elements. Putting the node under the payload is what the model
asks for, and this is what it costs to ignore.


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
| root stiffness | against 3EI/L | first mode | of the clamped mode | closed form | exact | closed form error |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 1000000 N m/rad | 279.57x | 156.4 Hz | 1.00 | 1.00 | 1.00 | +0.1% |
| 357 N m/rad | 0.10x | 40.8 Hz | 0.26 | 0.30 | 0.26 | +15.6% |
| 178 N m/rad | 0.05x | 29.3 Hz | 0.19 | 0.22 | 0.19 | +16.4% |
| 89 N m/rad | 0.02x | 20.9 Hz | 0.13 | 0.16 | 0.13 | +16.8% |
| 36 N m/rad | 0.01x | 13.4 Hz | 0.09 | 0.10 | 0.09 | +17.0% |

```

A root as stiff as the beam itself - 3EI/L, here 3.6 kN m/rad - is not a soft joint, and it still
takes the first mode to 0.26 of the clamped value. That is the number the "supports are ideal" line
was hiding: the clamp is not a small assumption, it is most of the stiffness of a short bracket.

The model column is the element model. Beside it are two ways of getting the same number without one:
the closed form a designer would reach for, `f = f_clamped / sqrt(1 + 3EI/(kL))`, and the exact
solution of the cantilever on a rotational spring, which `root_spring_exact_hz` solves from the four
boundary conditions - no deflection at the root, the root's moment equal to the spring's, zero moment
and shear at the tip - by finding the first root of that determinant below the clamped value of
1.8751.

The exact column is the element model to the two figures printed, at every stiffness here, which is
what makes the third column's error readable: the closed form agrees at a rigid root (+0.1%) and then
does not, +15.6% at a tenth of the pivot and +17.0% at the softest root in the table. So the estimate
is not optimistic by about fifteen percent once the root is soft - it is optimistic by fifteen and
creeping towards seventeen as the root gets softer, and a design that leans on it is on the unsafe
side of it by that much. The model is the element one and the exact form is the closed one; the
Dunkerley-style estimate is the only one of the three that is wrong, and it is wrong in the direction
that makes a bracket look stiffer than it is.

## What shear deformation costs, at the depth this bracket actually is

The Limits say Euler-Bernoulli is wrong for a stubby beam, that the rule of thumb is a depth under a
tenth of the length, and that at 12 mm on a 250 mm beam this repository is at that edge. The edge is
worth pricing. `timoshenko_frequency` holds the Euler-Bernoulli mode shape and adds the shear energy
to the Rayleigh quotient, `w_T^2 = w_EB^2 / (1 + (EI / k G A) S)` with `S = int (w''')^2 / int (w'')^2`
taken from the element model's own first mode, `k = 5/6` and `G = E / 2(1 + nu)`.

That quotient is the shear one, and this section used the curvature quotient `int (w'')^2 / int w^2`
until 19 December. The two differ by (beta/L)^2 - 6.3 times on this bracket's first mode, 158 on a
simply supported one - because the shear force is `V = -EI w'''` and the energy it carries is
`int (EI w''')^2 / (k G A) dx`, not `int (EI w'')^2 / (k G A) dx`. The curvature quotient has units of
1/m^4 where the term it multiplies needs 1/m^2, so every shear drop this section printed was that far
too large, and the paragraph below it claimed a third of the first mode was shear at 40 mm when it is
under a tenth. The table is regenerated from the corrected quotient:

```bash
python3 -m beamlab shear
```
```
| depth | depth / length | Euler-Bernoulli | with shear | drop |
| ---: | ---: | ---: | ---: | ---: |
| 8.0 mm | 0.032 | 104.53 Hz | 104.10 Hz | 0.40% |
| 12.0 mm | 0.048 | 156.79 Hz | 155.37 Hz | 0.90% |
| 20.0 mm | 0.080 | 261.32 Hz | 254.91 Hz | 2.45% |
| 30.0 mm | 0.120 | 391.98 Hz | 371.28 Hz | 5.28% |
| 40.0 mm | 0.160 | 522.64 Hz | 476.36 Hz | 8.85% |
| 60.0 mm | 0.240 | 783.96 Hz | 649.17 Hz | 17.19% |
```

So the rule of thumb is conservative, and more so than this section used to claim: at 12 mm of depth
the first mode is 0.90% lower than Euler-Bernoulli says, at the tenth-of-the-length line (25 mm) it is
3.76%, at 40 mm it is 8.85%, and only by 60 mm does a sixth of the frequency go to shear. A bracket
designed on the Euler-Bernoulli number is on the stiff side of the truth, which is the safe direction
for a first mode and the wrong direction for anyone who cares about the mass the mode implies - but on
this bracket's proportions that margin is a fraction of a percent, not a third.

Two caveats, one of them now closed. The estimate holds the Euler-Bernoulli shape fixed, which makes
the correction an upper bound: a mode that is genuinely shear-flexible leans towards a straighter
shape and the true Timoshenko frequency is a little higher. That bound is measured rather than
asserted in the next section, against a closed form. And rotary inertia, which was the other half of
Timoshenko and was absent here, is in the eigenproblem now.

## The other half of Timoshenko: rotary inertia, mode by mode

A rotating cross-section carries kinetic energy in its own spin, and the consistent mass matrix in
`assemble` left that out: it had `rho A` and not `rho I`. `element_mass_rotary` adds the second term
on the same Hermite interpolation, so the slope degrees of freedom now carry mass of their own, and
`assemble(..., rotary_per_m=...)` and `frequencies(..., rotary_per_m=...)` thread it through.

The check is a closed form, not another model. A simply supported beam has an exact Timoshenko series,
`w_n = (n pi/L)^2 sqrt(EI/(rho A)) / sqrt(1 + (n pi/L)^2 (I/A)(1 + E/(k G)))`, and dropping the
`E/(k G)` term from it leaves the rotary-inertia-only answer, which is exact for the same support:

```bash
python3 -m beamlab rotary          # writes results/rotary.json
```

Against the rotary-only form the element model is exact - the worst of the eighteen runs is 0.000%,
at every depth from 8 to 60 mm and every mode from 1 to 3 - so the mass matrix is the right one and
not merely a plausible one. The tables below put it beside the Euler-Bernoulli answer, the shear
correction, and the full Timoshenko series:

<!-- rotary:start -->
Mode 1, simply supported, first three columns from the element model and the last from the
closed form:

| Depth (mm) | d/L | Euler-Bernoulli (Hz) | + rotary inertia (Hz) | + shear (Hz) | Exact Timoshenko (Hz) | Rotary cost | Shear cost | Hybrid error |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 8 | 0.032 | 293.4 | 293.3 | 292.9 | 292.9 | 0.0% | 0.1% | +0.0% |
| 12 | 0.048 | 440.1 | 439.7 | 438.4 | 438.4 | 0.1% | 0.3% | +0.0% |
| 20 | 0.080 | 733.5 | 731.6 | 725.9 | 725.6 | 0.3% | 0.8% | +0.0% |
| 30 | 0.120 | 1100.3 | 1093.8 | 1074.7 | 1074.0 | 0.6% | 1.7% | +0.1% |
| 40 | 0.160 | 1467.1 | 1451.9 | 1407.7 | 1406.3 | 1.0% | 3.0% | +0.1% |
| 60 | 0.240 | 2200.6 | 2150.3 | 2010.9 | 2010.1 | 2.3% | 6.5% | +0.0% |

Mode 3:

| Depth (mm) | d/L | Euler-Bernoulli (Hz) | + rotary inertia (Hz) | + shear (Hz) | Exact Timoshenko (Hz) | Rotary cost | Shear cost | Hybrid error |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 8 | 0.032 | 2640.7 | 2630.8 | 2601.3 | 2599.8 | 0.4% | 1.1% | +0.1% |
| 12 | 0.048 | 3961.1 | 3927.7 | 3830.7 | 3826.7 | 0.8% | 2.5% | +0.1% |
| 20 | 0.080 | 6601.8 | 6450.8 | 6035.1 | 6030.2 | 2.3% | 6.4% | +0.1% |
| 30 | 0.120 | 9902.7 | 9413.7 | 8191.7 | 8232.8 | 4.9% | 13.0% | -0.5% |
| 40 | 0.160 | 13203.7 | 12106.3 | 9661.9 | 9856.9 | 8.3% | 20.2% | -2.0% |
| 60 | 0.240 | 19805.5 | 16583.3 | 10976.5 | 11862.9 | 16.3% | 33.8% | -7.5% |
<!-- rotary:end -->

Three things come out of that. Rotary inertia is the smaller half at low modes - 0.3% against the
shear correction's 0.8% at 20 mm on the first mode - and the larger half at high ones: at 60 mm on
mode 3 it is 16.3% where shear is 33.8%, and the two are not additive because they compete. And the
hybrid - rotary inertia in the eigenproblem, the corrected shear correction on top - tracks the exact
Timoshenko series to 0.1% up to 20 mm of depth at every mode, and then falls behind as the section gets
deeper and the mode sharper: -0.26% at 40 mm on mode 2, -2.0% at 40 mm on mode 3, -7.5% at 60 mm on
mode 3. That is the fixed-shape upper bound turning into an error, and past it the honest answer is a
shear-flexible element rather than a correction to a shape that is no longer close.

What it means for a bracket: at 12 mm of depth, which is where this one sits, rotary inertia and shear
together take 0.4% off the first mode and 3.3% off the third. The Euler-Bernoulli number is fine at
this section and the reason to move off it is mass, not shear.

## A shear-flexible element, and why the obvious fix is worse

The Limits have said since the shear section that the correction on a held Euler-Bernoulli shape is
what the higher modes need past 40 mm of depth, where it is 2% low at mode 3, and that a real
Timoshenko element is what would close that. So here is one. `element_stiffness_timoshenko` gives
the two-node element a shear rigidity `kGA`, which leaves one parameter, `Phi = 12 EI / (kGA L^2)`,
scaling the bending terms and shifting the slope terms. For a uniform element with a nodal load it
is exact for the static deflection of a Timoshenko beam, so it is an element and not another
correction on a borrowed shape.

Against the exact Timoshenko series for the same simply supported beam, at mode 3, with the element
paired with the Euler-Bernoulli mass matrix and then with the one that belongs to it:

```bash
python3 -m beamlab shear-element
```
```
| Depth (mm) | d/L | correction (Hz) | element, Euler mass (Hz) | element, its own mass (Hz) | exact Timoshenko (Hz) | correction error | element error | consistent error |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 12 | 0.048 | 3824.9 | 3819.3 | 3822.6 | 3820.8 | +0.11% | -0.04% | +0.05% |
| 20 | 0.080 | 6025.9 | 6003.0 | 6036.8 | 6021.0 | +0.08% | -0.30% | +0.26% |
| 40 | 0.160 | 9647.2 | 9521.9 | 10032.0 | 9841.8 | -1.98% | -3.25% | +1.93% |
| 60 | 0.240 | 10959.8 | 10671.8 | 12363.4 | 11844.8 | -7.47% | -9.90% | +4.38% |
```

The first version of this section shipped the element with the Euler-Bernoulli mass matrix and the
element was worse than the correction it was meant to replace: -3.25% at 40 mm of depth against the
correction's -1.98%, and -9.90% against -7.47% at 60 mm. The mechanism was in the pairing rather than
in the stiffness - the stiffness is consistent with a shear field the mass matrix did not contain, so
the element carried too little inertia for the shear it now allows and went soft as the depth grew.

`element_mass_timoshenko` is that mass, built the way Davis, Henshell and Warburton build it: their
static solution gives the transverse displacement and the cross-section rotation as functions of the
four end displacements, and the mass matrix is `rho A N_w^T N_w + rho I N_theta^T N_theta` integrated
along the element. The paper prints the result as `rho A [X]^-T [H] [X]^-1` rather than in closed
form, so this takes their `[X]^-1` once and integrates the shape functions by Gauss quadrature. The
suite checks the interpolation condition on those shapes - each returns one at its own end
displacement and zero at the other three - because a wrong `[X]` is exactly what would break.

With it, the element is the better of the three models past 40 mm: +1.93% at 40 mm and +4.38% at 60 mm
against the correction's -1.98% and -7.47%, and against -3.25% and -9.90% for the same element with the
wrong mass. It converges from above, which is the ordinary finite-element behaviour, and the residual
at 60 mm is not the mesh: at sixteen elements the same model is 5.09% high, at sixty-four 4.38%,
and at two hundred and fifty-six 4.33%, which is where it stops. The section below measures that
plateau at three depths and three modes; a residual that survives refinement is a property of the
formulation, and this one is the mass matrix's static shear shape. Below 40 mm all three models are
within a third of a percent of each other and the Euler mass happens to be the closest of them, which
is the honest way to say that the pairing only matters where the beam is stubby.

What the correction still does: it costs one line and no element, and on this bracket at 12 mm of depth
it is 0.11% out against the element's 0.05%. What the element buys is a model that keeps working as the
section gets deeper, which the correction does not.

## Where the element's residual stops falling, which is not zero

The section above quoted the consistent-mass element's error at sixty-four elements and called what was
left the mesh, because it fell from 5.09% to 4.38% between sixteen and sixty-four. Refined further, it
stops falling at +4.33%: a residual that survives refinement is a property of the formulation, and no
mesh removes it. `python3 -m beamlab mesh-timo` measures where it stops, at three depths and three
modes, against the exact simply-supported Timoshenko series, which is the support the closed form
covers.

<!-- meshtimo:start -->
| depth (mm) | mode | 16 el | 32 el | 64 el | 128 el | 256 el | where it stops |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 20 | 1 | +0.01% | +0.00% | +0.00% | +0.00% | +0.00% | +0.00% |
| 20 | 2 | +0.10% | +0.07% | +0.06% | +0.06% | +0.06% | +0.06% |
| 20 | 3 | +0.44% | +0.30% | +0.26% | +0.25% | +0.25% | +0.25% |
| 40 | 1 | +0.07% | +0.06% | +0.06% | +0.06% | +0.06% | +0.06% |
| 40 | 2 | +0.76% | +0.66% | +0.64% | +0.63% | +0.63% | +0.63% |
| 40 | 3 | +2.39% | +2.02% | +1.93% | +1.91% | +1.90% | +1.90% |
| 60 | 1 | +0.27% | +0.26% | +0.25% | +0.25% | +0.25% | +0.25% |
| 60 | 2 | +2.12% | +1.96% | +1.91% | +1.90% | +1.90% | +1.90% |
| 60 | 3 | +5.09% | +4.52% | +4.38% | +4.34% | +4.33% | +4.33% |
<!-- meshtimo:end -->

The element is high everywhere and the bias grows with the depth and with the mode: 0.25% at mode 3 and
20 mm of depth, 1.90% at 40 mm, 4.33% at 60 mm, and at every depth mode 1 is under a third of a percent
while mode 3 carries the most. The mechanism is in the mass matrix. It is built from the static shear
solution of Davis, Henshell and Warburton - the shape a static shear field has - and a vibrating beam's
shear field is not that shape, so the element is dynamically too stiff by an amount that grows with the
shear it has to carry. Refining the mesh converges to the static-shape answer rather than to the exact
one.

That also settles the numbers the section above quotes: 1.93% at 40 mm and 4.38% at 60 mm are what the
element gives at sixty-four elements, and they are within a hundredth of a percent of the plateau, so
nothing in that table is a mesh artefact. What was wrong was the sentence, and it was wrong in the
direction that matters: it made a formulation bias look like something a finer mesh would fix.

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

## A steel root on an aluminium tip, and what one modulus cannot say

The Limits say sections can change element by element but materials cannot: a beam of two materials
needs the modulus threaded through the assembly as well, and it was not. `material_elements` does
that - segments of (fraction, section, material) become an EI and a mass per metre per element, with
a boundary that falls inside an element raising rather than being rounded, because an element
straddling the joint would need a layered element to be right.

The two-material answer is checked the way the taper was, against Castigliano's closed form for a
stepped cantilever. On this 250 mm bracket, 30 mm wide, 8 mm deep, 40 N at the tip, the element model
and the closed form agree to 4e-10 relative at every steel fraction, so the modulus is threaded
through and what follows is about the beam rather than the code.

```bash
python3 -m beamlab materials
```
```
| steel at the root | first mode | all-aluminium model | same mass in aluminium | tip deflection | same mass in aluminium |
| ---: | ---: | ---: | ---: | ---: | ---: |
|   0% | 104.53 Hz | +0.0% | 104.53 Hz (1.00x) | 2.359 mm | 2.359 mm (1.00x) |
|  25% | 141.20 Hz | -26.0% | 154.37 Hz (0.91x) | 1.466 mm | 0.732 mm (2.00x) |
|  50% | 163.25 Hz | -36.0% | 204.22 Hz (0.80x) | 1.007 mm | 0.316 mm (3.18x) |
|  75% | 141.08 Hz | -25.9% | 254.06 Hz (0.56x) | 0.838 mm | 0.164 mm (5.10x) |
| 100% | 104.37 Hz | +0.2% | 303.91 Hz (0.34x) | 0.814 mm | 0.096 mm (8.48x) |
```

Two things in that table are worth more than the numbers. The first is that a homogeneous beam's
first mode is set by `sqrt(E/rho)`, and steel and aluminium have nearly the same specific stiffness -
25.5 against 25.6 GPa cm3/g - so the all-steel and all-aluminium models of this bracket agree on the
mode to 0.15% while differing by 2.9 times on mass. Checking a two-material beam against either
material is therefore not a bound in either direction: both homogeneous models read the half-and-half
beam 36% low, and the composite at 163.25 Hz is 56% above either of them.

The second is that the composite loses the comparison that matters. Against the same mass spent on
thicker aluminium - the fair comparison for a bracket that has to weigh the same, and the one the
taper section already makes - half steel is 163.25 Hz against 204.22 Hz, and 3.2 times the tip
deflection. Steel buys stiffness linearly in E and pays 2.9 times the density for it, while thickness
buys stiffness with its cube; a steel root on an aluminium tip is a way to spend mass badly on this
bracket, with this load, at this section. What it does buy is the mode: a two-material beam is the
only row here that beats both homogeneous ones, and the reason is that it puts the stiff material
where the curvature is and the light one where the mode amplitude is.

What the sweep also says, and the reason there is no shortcut, is that no single equivalent EI can
stand in for the pair: the EI that reproduces the first mode is 1.13 times the EI that reproduces the
tip deflection at a quarter steel, and 0.34 times it at all-steel, so an equivalent-modulus model is
right for one answer and wrong for the other. `material_elements` is the honest way to say it.

The offset a payload's centre of mass can sit off the neutral axis is a coupled translation and
rotation - a mass m at height h moving with `w_dot + h theta_dot` - and the element model takes the
whole 2x2 block of that on the tip's own degrees of freedom. On this bracket with a 0.1 kg payload:

```
| payload centre of mass | first mode | against on-axis |
| ---: | ---: | ---: |
| 0 mm | 95.82 Hz | +0.0% |
| 10 mm | 92.36 Hz | -3.6% |
| 20 mm | 89.03 Hz | -7.1% |
| 50 mm | 79.85 Hz | -16.7% |
| 100 mm | 67.24 Hz | -29.8% |

Ten millimetres is 3.6% of the first mode and a hundred is 30%, which is the difference between a
payload bolted flat to the face and one standing on a bracket. Those numbers are larger than the ones
this table carried until 25 December, and the reason is in the model rather than in the beam: a mass m
whose centre of mass sits h off the axis has the kinetic energy `1/2 m (w_dot + h theta_dot)^2`, which
is the mass, the coupling `m h` and the rotary inertia `m h^2` together. The element carried the rotary
term alone, which drops the coupling - the larger of the two wherever the slope is comparable to the
deflection over h, and at the tip it is three times the size. The corrected block is the whole 2x2.

## Which model to use, instead of being told to ask

The Limits end with a sentence a reader has to act on: past 40 mm of depth at mode 3 the fixed-shape
correction is 2% low and at 60 mm 7.5% low, "so a reader who needs mode 3 on a deep section has to
know to ask". That is a documentation problem disguised as a numerical one. `model_choice` runs the
same three models the section above runs and reports which of them is closest to the exact Timoshenko
series at each depth, and how far the default is from it.

```bash
python3 -c "from beamlab import beam; print(beam.model_choice_markdown(beam.model_choice()))"
```
```
| depth | depth / length | correction, the default | element | element with its own mass | closest to the series |
| ---: | ---: | ---: | ---: | ---: | :--- |
| 12 mm | 0.048 | +0.11% | -0.04% | +0.05% | element |
| 20 mm | 0.080 | +0.08% | -0.30% | +0.26% | correction |
| 40 mm | 0.160 | -1.98% | -3.25% | +1.93% | consistent |
| 60 mm | 0.240 | -7.47% | -9.90% | +4.38% | consistent |
```

The answer is a depth, not a rule of thumb. Up to 20 mm of depth on a 250 mm beam the default is
inside a tenth of a percent and nothing needs asking. At 40 mm it is 2% low where the element
carrying its own consistent mass is 1.9% high, and at 60 mm it is 7.5% low where that element is
4.4% high - so past roughly a tenth of the length the model to ask for is the consistent-mass
element, and below it the default is the closer of the three.

Worth noting what this table also shows: the shear-flexible element on its own, with the
Euler-Bernoulli consistent mass the old stiffness wanted, is worse than the correction at both deep
points, -3.25% and -9.90%. It is only the *pairing* that wins. That is the mechanism the section
above describes, and the advice is about the pairing rather than about the element.

## The joint the payload hangs on, and how soft it has to be to matter

The Limits say the tip mass has "no bolt compliance between it and the beam". That is the last of the
three omissions the payload section names, and it is the one with a degree of freedom in it: the
payload can turn on the bolt, the beam's tip can turn under it, and a spring between the two is what a
real joint is. The model puts the payload's centre of mass on a degree of freedom of its own and ties
it to the beam's tip slope through that spring, so a rigid spring has to give the offset table's own
number - 67.24 Hz - or the model is wrong.

<!-- bolt:start -->
| bolt-joint stiffness | over the beam's own 4EI/L | first mode | against a rigid joint | second mode |
| ---: | ---: | ---: | ---: | ---: |
| 10 N m/rad | 0.002 | 15.55 Hz | -76.9% | 160.0 Hz |
| 30 N m/rad | 0.006 | 25.77 Hz | -61.7% | 166.2 Hz |
| 100 N m/rad | 0.021 | 41.11 Hz | -38.8% | 186.3 Hz |
| 300 N m/rad | 0.063 | 54.35 Hz | -19.2% | 231.0 Hz |
| 1000 N m/rad | 0.210 | 62.63 Hz | -6.9% | 311.3 Hz |
| 3000 N m/rad | 0.629 | 65.61 Hz | -2.4% | 381.1 Hz |
| 10000 N m/rad | 2.097 | 66.74 Hz | -0.7% | 423.1 Hz |
| 100000 N m/rad | 20.968 | 67.19 Hz | -0.1% | 443.5 Hz |

A rigid joint gives 67.24 Hz, which is the offset table's own number.
<!-- bolt:end -->

The answer is that the assumption holds for a joint that is bolted and fails for one that is merely
screwed down. A joint at 10 kN m/rad is twice the beam's own rotational stiffness and costs 0.3% of the
first mode; at 1 kN m/rad, a fifth of the beam's, it costs 3.6%; at 300 N m/rad, a sixteenth, 17%.
Below that the payload's rotation stops riding on the beam and becomes the first mode of its own,
which is why the first column of the table falls away and the second climbs: the two modes cross over
and the 96 Hz bending mode is no longer the lowest one. A joint an order of magnitude softer than the
beam it holds does not hold it.

So the Limits' omission is worth 0.3% for a bolted payload and worth the whole answer for a soft one,
and the number that decides which is the joint's rotational stiffness divided by the beam's own
4EI/L - 0.002 at the soft end of this table and 21 at the hard end. Nothing here measures a bolt
pattern, and a single M4 through a plastic boss is not in this table's stiff half.

## A point load that is not on a node

The exactness claim above is about polynomial loads assembled consistently, and it holds at the nodes.
A point load inside an element is not polynomial there: the exact solution has a kink under the load
and the cubic shape function does not. This is where the claim stops, and what the stop costs.

```bash
python3 -m beamlab pointload
```
```
| elements | load on a node | tip error | error under the load |
| ---: | :---: | ---: | ---: |
| 1 | no | 0.000% | -34.300% |
| 2 | no | 0.000% | 0.000% |
| 4 | no | 0.000% | -0.237% |
| 5 | no | 0.000% | -0.463% |
| 8 | no | 0.000% | -0.100% |
| 10 | yes | 0.000% | 0.000% |
| 16 | no | 0.000% | 0.000% |
| 20 | yes | 0.000% | 0.000% |
| 32 | no | 0.000% | 0.000% |
| 64 | no | 0.000% | 0.000% |
```

The tip is exact at every mesh in that table, and so is every node, because the consistent load
reproduces the nodal answer of a point force exactly: the largest tip error here is 1e-8% at sixty-four
elements, which is the solver's own round-off and not the model. The error lives between the nodes, and
only in the one element that carries the load: everywhere else the interpolant matches the closed form
to round-off, since the exact solution is a single cubic on each side of the load. Inside the
carrying element it does not, and the number does not fall monotonically with the mesh - 34.3% low at
one element, 0.24% at four, 0.46% at five, 0.10% at eight. The reason is the second table below: at a
fixed station the load lands at a different place inside its element for each mesh, and that position
is what the error tracks. The meshes that put the load on a node have no carrying element at all,
which is the control, and both of them here are exact.

```bash
python3 -m beamlab pointload --position-mesh 8
```
```
| load at, of the span | on a node | error under the load | tip error |
| ---: | :---: | ---: | ---: |
| 0.2000 | no | 0.000% | 0.000% |
| 0.2125 | no | 0.000% | 0.000% |
| 0.2250 | no | 0.000% | 0.000% |
| 0.2375 | no | 0.000% | 0.000% |
| 0.2500 | yes | 0.000% | 0.000% |
| 0.2625 | no | -0.008% | 0.000% |
| 0.2750 | no | -0.038% | 0.000% |
| 0.2875 | no | -0.076% | 0.000% |
| 0.3000 | no | -0.100% | 0.000% |
```

So a table indexed by element count alone reads as convergence and hides the real dependence. The
practical rule this leaves is the same one the payload section reaches from the other direction: put
the node where the thing is. A load or a payload between two nodes is not wrong, it is approximate in
its own element only, and the error is a fraction of a percent once the mesh is fine enough that the
station is a small part of an element away from the node.

## A load over part of the span, which the package could not take at all

A point load between two nodes was in, and a uniform load over the whole span was in; a distributed
load over part of the span was not, and it is the commonest of the three on a real bracket - a motor
bolted over 40% of the beam, a tray resting on the middle of it. The consistent vector for it is the
integral of the cubic shape functions over the loaded length rather than the load's value at a node,
which is exact arithmetic on these cubics (three-point Gauss integrates them exactly), so the nodes get
the answer the load really gives them. This is the same argument the point-load section makes, and the
table says how far it carries.

```bash
python3 -m beamlab patch
```
```
| elements | a node at each end of the load | tip error | root moment error | the field at 0.150 m |
| ---: | :---: | ---: | ---: | ---: |
| 1 | no | 0.000% | -15.556% | -5.552% |
| 2 | no | 0.000% | -0.236% | -0.181% |
| 4 | no | 0.000% | 0.000% | -0.032% |
| 5 | yes | 0.000% | 0.000% | 0.000% |
| 8 | no | 0.000% | 0.000% | -0.001% |
| 10 | yes | 0.000% | 0.000% | 0.000% |
| 16 | no | 0.000% | 0.000% | 0.000% |
| 20 | yes | 0.000% | 0.000% | 0.000% |
| 32 | no | 0.000% | 0.000% | 0.000% |
```

The load is 100 N/m over 0.10 m to 0.20 m of a 0.25 m cantilever, which is 10 N whose centroid sits
0.15 m from the root, so the root moment is 1.500 N m and the tip deflection 7.688e-5 m by virtual
work. The tip is exact at every mesh, one element included. The root moment is exact from four elements
on and 15.6% low at one, which is not a convergence failure but the one element being unable to hold
the load's edge and its root at once. The field at the middle of the patch is the only column that is
wrong at a fine mesh at all: 5.55% low at one element, 0.18% at two, 0.032% at four, and zero to every digit printed
whenever a node sits at each end of the load, which is the 5, 10 and 20 rows - those come back at
2e-9%, which is the quadrature the reference is integrated with rather than the element.

So the rule from the point-load section holds for a patch as well, and the patch makes it sharper:
put nodes at the ends of the load and every column is exact at any mesh; leave them out and the nodes
are still exact, but the deflection under the load and the moment inside it are not, and their error is
what the mesh buys back.

## A support in the middle, which the mesh has to be able to hold

The Limits say a support in the middle makes the answer approximate everywhere. It is worse than
that: a pin is a node, so a mesh with no node under the support cannot represent it at all, and the
pin lands on the nearest node and the model answers a different structure. `frequencies(...,
pin_nodes=(i,))` pins deflection at node `i` and leaves the slope free.

```bash
python3 -m beamlab midpin --elements 4 5 8 16 32
```

<!-- midpin:start -->
| elements | pin node | pin at | at mid-span | pinned-pinned control | exact, 4x the SS series | control error | clamped root, pinned mid-span |
| ---: | ---: | ---: | --- | ---: | ---: | ---: | ---: |
| 4 | 2 | 125.0 mm | yes | 1767.44 Hz | 1760.49 Hz | +0.395% | 440.23 Hz |
| 5 | 2 | 100.0 mm | no | 1492.94 Hz | 1760.49 Hz | -15.198% | 336.32 Hz |
| 8 | 4 | 125.0 mm | yes | 1760.95 Hz | 1760.49 Hz | +0.026% | 440.13 Hz |
| 16 | 8 | 125.0 mm | yes | 1760.52 Hz | 1760.49 Hz | +0.002% | 440.12 Hz |
| 32 | 16 | 125.0 mm | yes | 1760.49 Hz | 1760.49 Hz | +0.000% | 440.12 Hz |
<!-- midpin:end -->

Two things are measured. The control says the pin is a pin: a simply supported beam with an extra pin
at mid-span has every mode exactly four times the simply supported series, because each span between
two supports is a half-wave of the same beam, and the model lands on it - 0.395% high at four
elements, 0.026% at eight and 0.000% at thirty-two, which is 1760.49 Hz against 1760.49. The case the
Limits name has no closed form here: a clamped root with a pin at mid-span converges to 440.12 Hz from
eight elements up, against 156.79 Hz for the cantilever it came from, so the support nearly triples
the first mode. That mode is not a half-span mode - the second frequency is 2750.23 Hz, which is the
pinned-free half span - it is a flap about the pin, the outer half rotating almost rigidly while the
clamped inner half does the bending. Its value lands within 0.01% of the simply supported series'
first frequency, which is a coincidence of this bracket and not a mechanism: the mode shape says so,
the inner half's largest displacement being a tenth of the outer's.

The five-element row is the point. That mesh has no node at 125 mm, so the pin sits at 100 mm and the
first mode comes out 336.32 Hz against 440.12, 24% low. It is not a mesh error that shrinks with
refinement - it is a different structure, and no element count that has no node at the support will
recover the one that was asked for.

## Past small deflection, where the element model stops

The Limits say a bracket whose deflection is large enough to change its own geometry is outside this
model. That is true of the element model and it is not true of the beam: a uniform cantilever under a
vertical tip load has an exact solution without the small-deflection assumption, and it is cheap to
compute. `elastica_tip` integrates `EI theta'' = -P cos theta` along the arc with no moment at the free
end, shooting the root curvature until `theta'(L) = 0`, and `python3 -m beamlab elastica` sweeps it.

```bash
python3 -m beamlab elastica
```
```
| P L^2 / EI | tip load | vertical drop | linear answer | the linear answer is | horizontal reach left | tip angle |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 0.00 | 0 N | 0.00 mm | 0.00 mm | +0.0% | 250.0 mm | 0.0 deg |
| 0.10 | 112 N | 8.32 mm | 8.33 mm | +0.1% | 249.8 mm | 2.9 deg |
| 0.50 | 560 N | 40.54 mm | 41.67 mm | +2.8% | 246.0 mm | 14.0 deg |
| 1.00 | 1120 N | 75.43 mm | 83.33 mm | +10.5% | 235.9 mm | 26.4 deg |
| 2.00 | 2240 N | 123.36 mm | 166.67 mm | +35.1% | 209.8 mm | 44.8 deg |
| 4.00 | 4480 N | 167.49 mm | 333.33 mm | +99.0% | 167.8 mm | 64.2 deg |
| 8.00 | 8960 N | 196.25 mm | 666.67 mm | +239.7% | 123.8 mm | 78.7 deg |
```

The load is swept as `P L^2 / EI` because that is the only quantity the elastica depends on - the same
value bends every uniform cantilever into the same shape - and the first row is the control: at a load
small enough to be linear the integration returns `P L^3 / 3 EI` to the printed figures, which is the
only reason to trust the rows between it and the last.

What the table says is that the linear answer is optimistic about the deflection, not conservative:
the load stays vertical while the beam bends away from it, so the moment arm shortens and the real
drop is smaller. It is 2.8% out at `P L^2 / EI` of 0.5, 10.5% at 1, and 99% at 4, where the tip has
swung 64 degrees and the horizontal reach has lost 82 mm of its 250. A design that uses the linear
deflection as a bound on clearance is therefore conservative; one that uses it to size a load is not.

The tip angle is the number to read as the limit of the whole method: it approaches 90 degrees and
stops, at 78.7 degrees for `P L^2 / EI` of 8, because a cantilever under a dead vertical load can
never bend past vertical. Beyond that the beam is being dragged, which is a different problem and one
this repository does not have.

## What yields, which is long before what buckles

The Limits say a bracket loaded past its yield is outside this model entirely. That is true, and it
leaves an obvious question unanswered: how far outside? The package carries a stiffness and no
strength, so nothing in it says at what load the strength it does not model would be reached. The
answer is closed form - `sigma = M c / I = M / Z` at the root, with `M = P L` for a tip load on a
cantilever - so the load that yields is `sigma_y Z / L`, and the buckling section's Euler load can be
put beside it. The three materials now carry a yield strength for this and nothing else: 276 MPa for
6061-T6 and 830 MPa for annealed Ti-6Al-4V, both ASM MatWeb's typical tensile yield, and 275 MPa for
S275 plate to EN 10025-2, which is the grade's own name.

```bash
python3 -m beamlab yield
```
```
| depth (mm) | material | yield load (N) | Euler load (N) | Euler / yield | tip at yield (mm) | tip / length |
| ---: | --- | ---: | ---: | ---: | ---: | ---: |
| 12 | aluminium | 794.9 | 11768 | 14.8 | 13.9 | 1/18 |
| 12 | steel | 792.0 | 34109 | 43.1 | 4.8 | 1/52 |
| 12 | titanium | 2390.4 | 18760 | 7.8 | 26.2 | 1/10 |
| 20 | aluminium | 2208.0 | 54480 | 24.7 | 8.3 | 1/30 |
| 20 | steel | 2200.0 | 157914 | 71.8 | 2.9 | 1/87 |
| 20 | titanium | 6640.0 | 86853 | 13.1 | 15.7 | 1/16 |
| 40 | aluminium | 8832.0 | 435842 | 49.3 | 4.2 | 1/60 |
| 40 | steel | 8800.0 | 1263309 | 143.6 | 1.4 | 1/175 |
| 40 | titanium | 26560.0 | 694820 | 26.2 | 7.9 | 1/32 |
| 60 | aluminium | 19872.0 | 1470966 | 74.0 | 2.8 | 1/90 |
| 60 | steel | 19800.0 | 4263669 | 215.3 | 1.0 | 1/262 |
| 60 | titanium | 59760.0 | 2345018 | 39.2 | 5.2 | 1/48 |
```

Yield comes first everywhere, by a factor of 7.8 to 215. The tightest row is titanium at 12 mm, where
Euler's load is 7.8 times the load that yields the root; the loosest is steel at 60 mm at 215 times.
That is not a small correction to the buckling section: it says the loads in that table are loads this
bracket could never carry, and that the failure mode which ends it is strength, not stability. The
element model reaching Euler's load to five figures is still the right check of the element - it is
just a check of something the bracket does not do.

The last two columns say whether the linear model was still telling the truth when it got there. The
tip has moved between a tenth of the length and a two-hundred-and-sixtieth of it at yield, and the
section above prices that range: at `P L^2 / EI` of 0.5, which is past every one of these rows, the
linear answer is 2.8% out. So the model reaches yield while it is still linear, and the thing that
ends it is the assumption this section adds, not the small-deflection one it already had.


### Past first yield, which is the half the model can still answer

First yield is not failure, and the Limits stop there. A rectangular section carries more after its
extreme fibre yields, until the whole depth is at yield and the root becomes a hinge: the plastic
section modulus is 1.5 times the elastic one, so the collapse load is 1.5 times the yield load, and
the shape factor is a property of the shape rather than a supplied number. The limit-load answer is
the hinge moment over the lever arm and nothing else - rigid-perfectly-plastic, no strain hardening,
no mechanism but the one hinge.

```bash
python3 -c "from beamlab import beam; print(beam.collapse_markdown(beam.collapse_rows()))"
```
```
| depth (mm) | material | first yield (N) | plastic collapse (N) | reserve | Euler / collapse | tip at collapse (mm) | P L^2 / EI there |
| ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 12 | aluminium | 794.9 | 1192.3 | 1.50 | 9.9 | 20.8 | 0.25 |
| 12 | steel | 792.0 | 1188.0 | 1.50 | 28.7 | 7.2 | 0.09 |
| 12 | titanium | 2390.4 | 3585.6 | 1.50 | 5.2 | 39.3 | 0.47 |
| 20 | aluminium | 2208.0 | 3312.0 | 1.50 | 16.4 | 12.5 | 0.15 |
| 20 | steel | 2200.0 | 3300.0 | 1.50 | 47.9 | 4.3 | 0.05 |
| 20 | titanium | 6640.0 | 9960.0 | 1.50 | 8.7 | 23.6 | 0.28 |
| 40 | aluminium | 8832.0 | 13248.0 | 1.50 | 32.9 | 6.2 | 0.08 |
| 40 | steel | 8800.0 | 13200.0 | 1.50 | 95.7 | 2.1 | 0.03 |
| 40 | titanium | 26560.0 | 39840.0 | 1.50 | 17.4 | 11.8 | 0.14 |
| 60 | aluminium | 19872.0 | 29808.0 | 1.50 | 49.3 | 4.2 | 0.05 |
| 60 | steel | 19800.0 | 29700.0 | 1.50 | 143.6 | 1.4 | 0.02 |
| 60 | titanium | 59760.0 | 89640.0 | 1.50 | 26.2 | 7.9 | 0.09 |
```

The reserve is the same 1.50 in every row because it is the shape factor, and what changes across the
table is what ends the bracket: Euler's load is 5.2 times the collapse load on the 12 mm titanium
bracket and 143.6 times on the 60 mm steel one, so strength ends every bracket here and stability is
never the answer - which is the yield table's conclusion, now with the number it was missing.

The last two columns are the honest limit. At collapse the tip has moved 20.8 mm on the 12 mm
aluminium bracket, where `P L^2 / EI` is 0.25 and the elastica section above says the linear answer is
2.8% out at 0.5 - so that row is inside the range where the small-deflection model still tells the
truth. The 12 mm titanium row is at 0.47, at the edge of it. Everything past the hinge is outside this
model: the mechanism, the deflection that goes with it, and the strain hardening that would carry the
section further.

### Past the hinge, which the model can still answer for the deflection

The Limits stop at the hinge and say that everything after it is outside the model: the mechanism,
the deflection, the strain hardening. The deflection is not, up to the collapse load. A cantilever's
moment field is statically determinate, `M(x) = P (L - x)`, so past first yield there is nothing left
to solve: the section is plastic over the length where that moment exceeds `M_y`, the curvature there
follows the rectangular section's exact elastic-plastic relation, and the tip is that curvature
integrated against its own lever arm, `int kappa(x) (L - x) dx` - the unit-load weight for a tip
deflection. `beam.post_hinge_tip_deflection` is that integral. It supplies no plastic hinge length and
assumes no hardening. Until 24 December it weighted every plastic fibre by the full span instead, the
plastic rotation times `L`, which is the answer for a hinge at the root and an overstatement for a
plastic zone spread along it - 1.3% on the 0.999 row of this table, which read 43% rather than 41%.
The check below holds the tip to a second route to the same integral, the curvature integrated to a
slope and the slope to the tip, so the weight is pinned rather than assumed.

```bash
python3 -m beamlab posthinge
```
```
| load / collapse load | load (N) | tip, elastic model (mm) | tip with the plastic zone (mm) | the elastic model understates it by | plastic zone / length |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 0.500 | 596.2 | 10.417 | 10.417 | 0% | 0.00 |
| 0.800 | 953.9 | 16.667 | 16.847 | 1% | 0.17 |
| 0.900 | 1073.1 | 18.750 | 19.947 | 6% | 0.26 |
| 0.950 | 1132.7 | 19.792 | 22.477 | 14% | 0.30 |
| 0.990 | 1180.4 | 20.625 | 26.598 | 29% | 0.33 |
| 0.999 | 1191.1 | 20.812 | 29.402 | 41% | 0.33 |

first yield 794.9 N, plastic collapse 1192.3 N
```

Three things are worth reading off it. The 0.5 row is the control: at half the collapse load the root
moment is 0.75 of first yield, nothing has yielded, the plastic zone is zero and the elastic answer is
exact. From there the elastic model stops being the answer without anything in it looking wrong - it
is 1% low at 0.8 of collapse, 6% at 0.9, 29% at 0.99 and 41% at 0.999, with the plastic zone grown to
a third of the span. And the whole table is a function of that one fraction: the section, the length
and the modulus cancel out of the ratio, so a 60 mm bracket and a 12 mm one at the same fraction of
their own collapse loads deflect by the same relative amount, which a check holds to 1e-12.

What it does not do. It is a small-deflection model, and at 0.99 of collapse the tip is at a ninth of
the span, which is where the elastica section above measures the linear model to be optimistic by a
few percent - so 30% is a lower bound on the error rather than the error. There is no strain
hardening, so the table stops at the collapse load: at that load the plastic zone has grown to where
the curvature is unbounded, the deflection is not determined by equilibrium, and that is the
mechanism rather than a number. The mechanism is what the section below prices,
and so is the hardening that would carry the section past it.


## Where the reserve is the shape factor, and where it is the mechanism

The post-hinge section ends by naming what the Limits still leave out: the mechanism, and the
hardening that would carry the section past it. The hardening needs a measured curve. The mechanism
does not, and it is a different question from the one the shape factor answers. The shape factor is a
statement about a *section* - how much more moment it carries after its extreme fibre yields - while
the collapse load is a statement about a *structure*: where the hinges are, and whether the first one
leaves it standing.

```bash
python3 -m beamlab mechanism
```
```
<!-- mechanism:start -->
| support | the load at the first hinge, of Mp/L^2 | the load at collapse | the first hinge is the mechanism | the reserve over first yield | what the shape factor alone gives | its error |
| --- | ---: | ---: | --- | ---: | ---: | ---: |
| cantilever | 2.00 | 2.00 | yes | 1.500x | 1.500x | +0.0% |
| simply supported | 8.00 | 8.00 | yes | 1.500x | 1.500x | +0.0% |
| propped | 8.00 | 11.66 | no | 2.186x | 1.500x | -31.4% |
| fixed fixed | 12.00 | 16.00 | no | 2.000x | 1.500x | -25.0% |

The two determinate supports are the control: the first hinge is the mechanism, the reserve
over first yield is the shape factor exactly - 1.500 on both - and the package's own
`plastic_collapse_load_n` is the right answer there. The indeterminate ones are where it is
not: a propped cantilever carries 1.46 times the first-hinge load before the second hinge
opens, so its reserve is 2.186x rather than 1.500x, and a beam fixed at both ends gets
2.00x. So the shape factor is a statement about a section and the collapse load is a
statement about a structure, and for anything but a determinate support the package's number
is the first hinge with the section's reserve bolted on - -31% and -25% against the
mechanism the beam actually has.

The strain hardening the Limits also name is still outside this: a rigid-perfectly-plastic
mechanism is a load, and a real section carries past it by however much its hardening curve
says. What is closed here is the other half - the mechanism, which needs no material data at
all.
<!-- mechanism:end -->
```

## Strain hardening, which removes the mechanism and breaks the geometry

The Limits say strain hardening is outside the model, and the section before this one stops at the
collapse load because without it the deflection is not a number there. With a bilinear
moment-curvature law there is no collapse load at all for a determinate beam: the moment field is
`P (L - x)` whatever the section does, so every section can carry more, and the curvature past yield
is `My / EI + (M - My) / (H EI)`. Integrating that against its own lever arm is exact, and it comes
out as one bracket:

    d_plastic = (1/H - 1) / EI * (P L^3 / 3 - My L^2 / 2 + My^3 / (6 P^2))

Two controls and neither is fitted: at `H = 1` the bracket is multiplied by zero and the answer is
the elastic one at every load, and at `P = My / L` the bracket itself vanishes, so first yield joins
the elastic line exactly.

```bash
python3 -m beamlab hardening
```
```
<!-- hardening:start -->
| load / collapse load | hardening, H | load (N) | tip, elastic model (mm) | tip with hardening (mm) | over the elastic model | tip / span |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 0.90 | 0.005 | 1073.1 | 18.750 | 362.435 | 1833.0% | 1.45 |
| 1.00 | 0.005 | 1192.3 | 20.833 | 635.031 | 2948.1% | 2.54 |
| 1.10 | 0.005 | 1311.6 | 22.917 | 945.101 | 4024.1% | 3.78 |
| 1.20 | 0.005 | 1430.8 | 25.000 | 1280.693 | 5022.8% | 5.12 |
| 0.90 | 0.010 | 1073.1 | 18.750 | 189.729 | 911.9% | 0.76 |
| 1.00 | 0.010 | 1192.3 | 20.833 | 326.389 | 1466.7% | 1.31 |
| 1.10 | 0.010 | 1311.6 | 22.917 | 481.692 | 2001.9% | 1.93 |
| 1.20 | 0.010 | 1430.8 | 25.000 | 649.691 | 2498.8% | 2.60 |
| 0.90 | 0.050 | 1073.1 | 18.750 | 51.564 | 175.0% | 0.21 |
| 1.00 | 0.050 | 1192.3 | 20.833 | 79.475 | 281.5% | 0.32 |
| 1.10 | 0.050 | 1311.6 | 22.917 | 110.964 | 384.2% | 0.44 |
| 1.20 | 0.050 | 1430.8 | 25.000 | 144.890 | 479.6% | 0.58 |
| 0.90 | 0.100 | 1073.1 | 18.750 | 34.294 | 82.9% | 0.14 |
| 1.00 | 0.100 | 1192.3 | 20.833 | 48.611 | 133.3% | 0.19 |
| 1.10 | 0.100 | 1311.6 | 22.917 | 64.624 | 182.0% | 0.26 |
| 1.20 | 0.100 | 1430.8 | 25.000 | 81.790 | 227.2% | 0.33 |

first yield 794.9 N, perfectly plastic collapse 1192.3 N

Two things follow, and the second is the one that matters. The first is that hardening
removes the mechanism rather than postponing it: for a determinate cantilever the moment
field is `P (L - x)` whatever the section does, so a section with any slope past yield can
always carry more, and there is no collapse load at all - the load-deflection curve simply
continues, with a tangent `H` times the elastic stiffness once the plastic term dominates.
The second is that this does not extend the useful range of the model by a single row. At
the collapse load the tip is 635 mm at H = 0.005 and 49 mm at H = 0.100, on a 250 mm
cantilever: 2.5 and 0.2 spans, where the small-deflection assumption the whole table rests
on has been gone for a long time. Even at 0.9 of the collapse load the softest row is 1.4
spans.

So the honest reading is that the model ends at the hinge not because the mechanism is the
next thing that happens but because the geometry changes first: a bracket that has yielded
that far has swung, and `elastica_tip` is the tool past that point rather than this table.
What the table is good for is the other direction - it shows that the load fraction, not the
hardening ratio, is what decides whether the answer is inside the assumptions, since the
same H = 0.100 row runs from 0.14 to 0.33 spans across a 30% change in load.
<!-- hardening:end -->
```

## Limits

- **Both halves of Timoshenko are in, and so is the shear-flexible element, with its own mass.** The
  element (`element_stiffness_timoshenko`) and the consistent mass that belongs to it
  (`element_mass_timoshenko`, built from the static solution in Davis, Henshell and Warburton 1972)
  are both in the package, and the section above measures them against the exact series: at mode 3
  the paired element is 1.93% high at 40 mm of depth and 4.38% high at 60 mm, where the fixed-shape
  correction is 1.98% and 7.47% low. The residual is not the mesh: it falls from 5.09% to 4.33%
  between sixteen and two hundred and fifty-six elements at 60 mm and stops there, and the section
  after this one measures where it stops at three depths and three modes - so most of what a coarse
  mesh shows is the mesh and what is left is the mass matrix's static shear shape. Below 40 mm the
  correction is still the closer of the three. The element is only used where it is asked for; every other table
  here is Euler-Bernoulli plus the correction. Shear deformation in the element model is otherwise as
  it was: the section above adds it back as a Rayleigh correction on the Euler-Bernoulli shape
  and prices it, and that correction used the curvature quotient instead of the shear one until 19
  December, which made every drop it printed 6.3 times too large on this bracket. Corrected, shear
  costs 0.90% of the first mode at 12 mm of depth on a 250 mm beam, 3.76% at the tenth-of-the-length
  line and 17% at 60 mm. Rotary inertia is in the element mass matrix (`rotary_per_m`), exact against
  the closed form for a simply supported beam, and the two together track the full Timoshenko series
  to 0.1% at modes 1 and 2. That element is the answer to the correction's own limit - past 40 mm of
  depth at mode 3 the fixed-shape correction is 2% low and at 60 mm 7.5% low - but it is only used
  where it is asked for (`element_stiffness_timoshenko`), so the default path still carries the
  correction and its error. A reader who needs mode 3 on a deep section has to know to ask - and the
  section above now answers it: `model_choice` reports, per depth, which of the three models is
  closest to the exact Timoshenko series. Up to 20 mm of depth on a 250 mm beam the default is
  inside a tenth of a percent; at 40 mm it is 2% low against the consistent-mass element's 1.9% high,
  and at 60 mm 7.5% low against 4.4% high. So the rule is a depth rather than a judgement call.
- **Sections and materials can both change element by element, and the material table is three
  entries long.** `assemble_stepped` takes an EI and a mass per metre for each element, checked
  against the closed form for a stepped cantilever to 3e-12, and the section above prices a taper: at
  the sharpest tip it is 1.8 times more flexible than the uniform beam of the root depth, and a third
  stiffer than a uniform beam of the same mass. `material_elements` threads a modulus and a density
  through as well, checked against the same closed form to 4e-10, so a steel root on an aluminium tip
  is a beam this package can solve - and it shows that the composite loses to the same mass spent on
  thicker aluminium, 163.25 Hz against 204.22 Hz at half steel. The layered element is in
  (`section.layered`, any number of layers about their own neutral axis), so a beam bonded along
  its length is a section this package takes; what is still missing is a joint that does not fall
  on a node, since the element is assembled node by node. The section
  above prices where the steel sits in it: the same steel split across two faces instead of one is
  1.33 to 1.66 times the bending stiffness at the same mass. Aluminium, steel and titanium are the three materials carried; anything else is a dict
  with `E_pa` and `density_kg_m3`.
- **Linear, static, undamped.** Small deflection, no plasticity, no damping in the frequency
  problem - and the section above prices what that leaves out rather than leaving it as an
  absence: a Rayleigh pair fitted to 1% at modes 1 and 2 gives mode 3 2.46% and mode 4 4.76%,
  while the damped frequency moves by 0.005% at 1% and 0.11% at the worst ratio here. So the
  damping is a per-mode statement this model cannot make, and the frequencies are safe. Buckling is priced rather than modelled: `axial_load_n` adds the geometric stiffness, and the
  section above shows the element model reaching Euler's load to five figures - 11767.7 N for this
  bracket as a cantilever - but past that load the linear assumption has already failed, so there is
  nothing to say about the post-buckled shape. A bracket loaded past its yield is outside this model entirely, and the section on yield says how far
  that is: the root yields at 795 N on the 12 mm aluminium bracket, where Euler's load is 11768 N, and
  across the three materials and four depths the yield load comes 7.8 to 215 times before the buckling
  load, so strength is what ends every bracket in that table rather than stability. Past first yield
  the root becomes a hinge at the shape factor times that load - 1.5 for a rectangle, so 1192 N on
  that bracket, still 9.9 times under Euler (`plastic_collapse_load_n`, the subsection above) - and
  the deflection up to the hinge load is in now (`posthinge_rows`, the subsection above): the moment
  field is determinate, so the plastic zone and its exact curvature give the tip without a hinge
  length or a hardening slope, and the elastic model is 1% low at 0.8 of the collapse load, 7% at
  0.9, 29% at 0.99 and 41% at 0.999 - a function of that fraction alone, since the section, the
  length and the modulus cancel out of the ratio. The mechanism is in now
  (`mechanism_rows`, the section below): the shape factor gives the collapse load only where the
  first hinge is the mechanism, which is the cantilever and the simply supported beam, and for a
  propped or a fixed-ended beam the collapse load is 2.19 or 2.00 times first yield rather than
  1.50 - so `plastic_collapse_load_n` understates those by 31% and 25%, which is the safe side and
  still not the collapse load. Strain hardening is in now (`hardening_tip_deflection`, the section below): with a bilinear
  moment-curvature law a determinate cantilever has no collapse load at all, because the moment
  field is `P (L - x)` and every section can carry more, and the deflection past yield is one
  closed-form bracket that vanishes exactly at first yield. What the table shows is that it does
  not extend the useful range by a row: at the plastic collapse load the tip is 2.5 spans at
  0.5% hardening and 0.2 spans at 10%, so the geometry has failed long before the hardening
  matters, and `elastica_tip` is the tool past that point rather than this.  One whose deflection is large
  enough to change its own geometry is outside the element model but not the beam: `elastica_tip`
  solves it without the small-deflection assumption (the section above), and the linear answer is
  optimistic about the drop rather than conservative - 2.8% out at `P L^2 / EI` of 0.5, 10.5% at 1,
  99% at 4, where the tip has swung 64 degrees. The tip angle approaches 90 degrees and stops, which
  is the edge of the whole method.
- **The supports are ideal, unless you make the root soft.** A pinned end is frictionless, and a
  clamped root is rigid by default; `root_spring_nm_per_rad` replaces that clamp with a rotational
  spring, and the section above prices it - a root as stiff as the beam's own 3EI/L takes the first
  mode to 0.26 of the clamped one. The joint's stiffness is yours to supply: nothing here measures a
  bolt pattern, and the estimate `f/sqrt(1 + 3EI/(kL))` is optimistic by 15.6% at a tenth of the
  pivot and 17.0% at the softest root in the table, growing as the root softens. The exact solution
  of the cantilever on a rotational spring (`root_spring_exact_hz`) is in the package beside it and
  reproduces the element model to the figures printed, so the estimate is a convenience rather than
  a necessity.
- **The tip mass is a point mass with no rotary inertia.** The offset that would give it rotary inertia is in the element model now
  (`tip_offset_m`), and the section above prices it: a 0.1 kg payload whose centre of mass
  sits 100 mm off the axis takes the first mode from 95.82 Hz to 67.24 Hz, 29.8%, while at
  10 mm it is worth 3.6%. Those are larger than the 9.9% and 0.1% this list carried before
  25 December, because the element block dropped the translation-rotation coupling and kept
  only the rotary inertia; with the whole 2x2 in, the coupling is three times the rotary term
  at the tip, and the bolt table's rigid limit moved with it, 86.37 Hz to 67.24. So the assumption is fine for a payload bolted to the face and
  wrong for one standing on a bracket.
`tip_mass` adds a mass at the free end and
  nothing else: no offset of the payload's centre of mass above or below the neutral axis, no
  rotational inertia about its own centre. The bolt compliance is priced in the section above: a
  rotational spring between the payload's centre of mass and the beam's tip slope, which reproduces
  67.24 Hz at a rigid spring and costs 0.7% at 10 kN m/rad, 6.9% at 1 kN m/rad and 38.8% at
  100 N m/rad. The payload's rotation becomes the first mode below that, so the model is
  for a bolted joint and not for a soft one. A real motor
  hangs off the end with all three, and each of them moves the mode again. A payload can also sit on any
  node along the span (`payload`), and it is still one lumped mass: no rotary inertia, no offset of
  its centre of mass above the neutral axis, no bolt compliance. The closed form covers only the tip,
  so an interior payload is an element-model answer validated by the two ends of that sweep rather
  than by a transcendental of its own, and a payload between two nodes is carried by the nearer one -
  the mesh has to put a node under it, and the section above prices the snap: a payload half an
  element off its node costs 4.1% of the first mode at 20 elements, first order in the element size
  and always in the stiffening direction.
- **The exactness claim is narrower than it looks, but not where it was said to be.** It holds for a
  uniform beam at the nodes, and that includes a distributed load: assembled consistently, a uniform
  load gives exact nodal deflections at any element count, and the section above measures it. What is
  approximate for that case is the deflection between nodes - 5.9% at one element, 0.28% at four - and
  a taper or a support in the middle make the answer approximate everywhere - but a load that is not
  polynomial within an element does not, and this file used to say it did. A point load between two
  nodes leaves every nodal answer exact at every mesh (the section above measures 0.000% at the tip and
  at every node, and 34.3% only at the point under the load at one element), because the consistent
  vector is the integral of the shape functions against the real load, not the load's value at the
  node. What a non-polynomial load costs is the field between the nodes, not the nodes. The section above measures the support: a pin at mid-span needs a
  node there, the pinned-pinned control lands on four times the simply supported series to 0.000% at
  thirty-two elements, a clamped root with a pin at mid-span converges to 440.12 Hz against the
  cantilever's 156.79, and a five-element mesh, which has no node at the middle, puts the pin at
  100 mm and comes out 24% low - a different structure rather than a coarse mesh. The frequencies are approximate in every case.

## Bonded through the thickness, which is not the same beam as welded end to end

The Limits say a layered element is missing: the joint has to fall on a node, so a beam bonded along
its length rather than in segments is not modelled. The section above welds a steel root to an
aluminium tip, which puts the two materials in series along the span. A bonded beam puts them in
parallel through the thickness, and the transformed-section rule answers it in closed form: scale the
second material's width by its modular ratio, take the second moment about the composite centroid, and
multiply by the reference modulus. The mass per metre is the real one, from the two densities.

```bash
python3 -c "from beamlab import beam; print(beam.bonded_vs_segmented())"
```
```
| steel fraction | bonded, first mode | welded end to end | bonded / segmented |
| ---: | ---: | ---: | ---: |
| 0.00 | 104.5 Hz | 104.5 Hz | 1.000 |
| 0.25 | 107.9 Hz | 68.5 Hz | 1.575 |
| 0.50 | 94.7 Hz | 63.5 Hz | 1.491 |
| 0.75 | 92.7 Hz | 68.5 Hz | 1.353 |
| 1.00 | 104.4 Hz | 104.4 Hz | 1.000 |
```

Two things to take from it. The bonded beam is 1.35 to 1.58 times the frequency of the welded one at
the same steel fraction, so the two are not interchangeable and the segmented model is the softer of
them at every mixture - which is what parallel versus series means for a bending stiffness. And the
bonded column is not monotone: 0.25 of steel is the stiffest mixture here, because past that the
steel's density costs more than its modulus buys, which is the same trade the equal-mass bracket
section makes from the other direction. Both ends of the sweep agree to the last digit, which is the
control: a single material is the same beam however it is described.

### The same steel on one face or on two

The bonded column above puts the steel on one face, because a transformed section of two layers is
what it was built for. A real bonded bracket can put the same steel on both, and the section law says
what that buys without changing the mass or the outline: the same material further from the neutral
axis. `section.layered` takes any number of layers about their own composite neutral axis, so this is
a table rather than an argument.

```bash
python3 -c "from beamlab import beam; print(beam.skin_placement_markdown(beam.skin_placement_rows()))"
```
```
<!-- skins:start -->
| steel fraction | EI, one face | EI, two faces | ratio | first mode, one face | two faces |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 0.25 | 39.1 N m2 | 52.1 N m2 | 1.334x | 80.90 Hz | 93.43 Hz |
| 0.50 | 39.8 N m2 | 66.1 N m2 | 1.661x | 71.00 Hz | 91.50 Hz |
| 0.75 | 47.5 N m2 | 71.3 N m2 | 1.501x | 69.52 Hz | 85.17 Hz |
<!-- skins:end -->
```

Splitting the skin is worth 33 to 66 percent of the bending stiffness at the same steel mass, and the
first mode moves with it: 71.00 Hz to 91.50 Hz at half the depth in steel. The gain peaks at the
half-steel mixture and comes back down at three quarters, where the skins are thick enough that the
aluminium core is doing little and the composite is close to a solid steel beam of that depth. So the
one-face number in the table above is the conservative one for a bonded bracket, and the amount it
understates depends on where the steel is.

The check that this is the ordinary section law and not a new one: at a single layer `layered`
reproduces the rectangle it describes, at two equal layers it reproduces the thick rectangle of the
same depth, and at one face it agrees with `bonded_vs_segmented`'s transformed section to the last
digit.

## Reproduce it

```bash
# 1. the solver against the closed form, and the convergence table
python3 -m beamlab verify --json

# 2. the bracket trade, fixed width and equal mass
python3 -m beamlab bracket --json

# 3. a support in the middle of the span, which needs a node there
python3 -m beamlab midpin --elements 4 5 8 16 32

# 3b. a mass on the free end, against the transcendental equation
python3 -m beamlab tipmass --json

# 3b. the offset a payload's centre of mass really costs, and its results file
python3 -m beamlab tipmass --tip-offset 0.02

# 3b. rotary inertia, mode by mode, against the Timoshenko closed forms
python3 -m beamlab rotary

# 3d. the bolt joint the payload hangs on, from rigid to soft
python3 -m beamlab bolt

# 3c. a steel root on an aluminium tip, against the one-modulus model of the same beam
python3 -m beamlab materials

# 3e. a payload between two nodes, and what the snap costs the first mode
python3 -m beamlab snap --json

# 3f. a point load between two nodes, and where the exactness claim stops
python3 -m beamlab pointload --json

# 3g. where the Timoshenko element's residual stops falling as the mesh refines
python3 -m beamlab mesh-timo

# 3h. where the plastic reserve is the shape factor and where the mechanism decides it
python3 -m beamlab mechanism

# 4. rebuild every figure in this README from the committed result files
python3 tools/make_figures.py

# 4b. rebuild the demo page from the same commands this README quotes
python3 tools/make_page.py

# 5. tests, no pytest needed
python3 tests/test_beamlab.py     # 178 checks
```

The check that these are the numbers the current code produces: clone the repository, run the
generator above, and require `git status` empty.

The workflow in `.github/workflows/ci.yml` runs that list and the 178 checks on every push, in two
halves. First it rebuilds the figures and the page from the committed results files - they are
functions of those files and nothing else - and nothing may move. Then it runs the list above and
requires this README back byte for byte, which is the claim: every number in it is what the model
produces now. The results files are floating point and a runner is not the machine they were written
on, so the job prints any last-digit difference there instead of failing on it; a real change moves
the README and fails. The badge above is that run. Nothing here is cached, so that re-simulates
every number rather than replaying a saved file. The `--json` flag is what writes a results file for the sections that take it, and the tip-offset
table needs its own invocation: without those three lines this list left `results/pointload.json`,
`results/snap.json` and `results/tip_offset.json` behind, which is how they were found.


Requires Python 3.10+, numpy and matplotlib. Steps 1 to 3 write the `results/*.json` files and the
PNG the solver draws; steps 4 and 4b read only those files.

## Layout

```
beamlab/beam.py         element matrices, assembly, static solve, frequencies, convergence,
                        and the per-element material path
beamlab/section.py      rectangular and round sections, and the mass that comes with them
beamlab/__main__.py     CLI: verify, bracket
tests/test_beamlab.py   runs without pytest
tools/make_figures.py   rebuilds every figure from the committed result files
results/                the two result files and the two figures
docs/hero.svg           the diagram at the top
```

## Damping, which the frequency problem does not have

The Limits say the frequency problem is undamped, and that is a choice with a price worth printing.
Rayleigh damping is the smallest model that damps both a low and a high mode - `C = alpha M + beta K`,
giving a ratio `z = alpha / (2 w) + beta w / 2` - and two conditions fix its two constants. Two
conditions, two constants: a pair fitted at two modes is a line in `1/w` and `w`, not a constant, so
the mode you did not fit is the one that pays.

```bash
python3 -m beamlab rayleigh
```
```
<!-- rayleigh:start -->
| fitted at | mode | undamped | damping ratio | damped | shift |
| --- | ---: | ---: | ---: | ---: | ---: |
| modes 1 and 2 | 1 | 156.79 Hz | 1.00% | 156.78 Hz | -0.0050% |
| modes 1 and 2 | 2 | 982.60 Hz | 1.00% | 982.55 Hz | -0.0050% |
| modes 1 and 2 | 3 | 2751.31 Hz | 2.46% | 2750.48 Hz | -0.0304% |
| modes 1 and 2 | 4 | 5391.51 Hz | 4.76% | 5385.41 Hz | -0.1132% |
| modes 1 and 4 | 1 | 156.79 Hz | 1.00% | 156.78 Hz | -0.0050% |
| modes 1 and 4 | 2 | 982.60 Hz | 0.33% | 982.59 Hz | -0.0006% |
| modes 1 and 4 | 3 | 2751.31 Hz | 0.55% | 2751.27 Hz | -0.0015% |
| modes 1 and 4 | 4 | 5391.51 Hz | 1.00% | 5391.24 Hz | -0.0050% |
<!-- rayleigh:end -->
```

Fit 1% of critical at modes 1 and 2 and mode 3 comes back at 2.46% and mode 4 at 4.76% - a factor of
five on the number a fatigue or settling estimate would be using. Fit at modes 1 and 4 instead and the
middle modes sit *below* the fit, at 0.33% and 0.55%, which is the same line seen from the other side.
Neither is wrong: a Rayleigh pair is a two-point interpolation and there is no pair that gives a
constant ratio across four modes. What the table says is that "1% damping" is a statement about a
mode, not about a structure, and the mode has to be named.

The second thing it says is how little damping costs the frequency. A percent of critical damping
moves a mode by 0.005%, and the worst ratio in the table, 4.76%, moves mode 4 by 0.11%. So the
undamped eigenproblem is the cheap assumption of the two: the damping is what the tables cannot say,
and the frequencies the tables do report are safe to a hundredth of a percent at any damping a
structure would actually have.

