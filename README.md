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

The tip deflection is the closed form to round-off on every mesh, because the exact solution of a uniform beam under a nodal load is a cubic and a cubic Hermite element contains every cubic. The frequencies are not exact - the mode shapes are still cubics - and they close at fourth order until round-off takes over, which is the row where the observed order stops meaning anything.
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

Four times the thickness is four times the mass, sixty-four times the second moment and a sixty-fourth of the tip deflection: 188.71 mm at 2.0 mm of section, 2.949 mm at 8.0 mm, for 40 g against 162 g. At a fixed width, thickness is simply bought with mass and stiffness per kilogram rises 16.0x across the sweep - which is why the interesting question is the other one, the same mass spent differently.

| depth | width for 81 g | second moment | tip deflection | first mode |
| --- | --- | --- | --- | --- |
| 2.0 mm | 60.0 mm | 4.000e-11 m4 | 94.354 mm | 26.1 Hz |
| 3.0 mm | 40.0 mm | 9.000e-11 m4 | 41.935 mm | 39.2 Hz |
| 4.0 mm | 30.0 mm | 1.600e-10 m4 | 23.588 mm | 52.3 Hz |
| 6.0 mm | 20.0 mm | 3.600e-10 m4 | 10.484 mm | 78.4 Hz |
| 8.0 mm | 15.0 mm | 6.400e-10 m4 | 5.897 mm | 104.5 Hz |
| 12.0 mm | 10.0 mm | 1.440e-09 m4 | 2.621 mm | 156.8 Hz |

Same 81 g, six times the depth and a sixth of the width: the second moment rises 36x, the tip deflection falls from 94.35 mm to 2.621 mm and the first mode goes from 26.1 Hz to 156.8 Hz. At equal mass the material wants to be as far from the neutral axis as the section allows, which is the sentence this table exists to earn.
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

- **Euler-Bernoulli only.** Shear deformation and rotary inertia are absent, which is fine for a
  slender bracket and wrong for a stubby one: the rule of thumb is that the depth has to stay under
  about a tenth of the length, and at 12 mm of depth on a 250 mm beam this repository is at that edge.
- **Uniform sections, one material.** Every element in a run has the same section and the same
  modulus. A tapered bracket, a bolted joint or two materials in one beam all need element-level
  properties this package does not thread through.
- **Linear, static, undamped.** Small deflection, no buckling, no plasticity, no damping in the
  frequency problem. A bracket loaded past its yield is outside this model entirely, and so is one
  whose deflection is large enough to change its own geometry.
- **The supports are ideal.** A clamped root is perfectly rigid and a pinned end is frictionless. Real
  bolt joints are the softest part of most brackets and nothing here models one.
- **The masses are the section's, not the part's.** The frequency problem uses the beam's own mass per
  length and nothing else - no bolt, no payload, no motor on the end. Adding a tip mass would move the
  first mode down and is the obvious next thing to add.
- **The exactness claim is narrow on purpose.** It holds for a uniform beam with a nodal load. A
  distributed load, a taper or a support in the middle all make the static answer approximate, and the
  frequencies are approximate in every case.

## Reproduce it

```bash
# 1. the solver against the closed form, and the convergence table
python3 -m beamlab verify --json

# 2. the bracket trade, fixed width and equal mass
python3 -m beamlab bracket --json

# 3. rebuild every figure in this README from the committed result files
python3 tools/make_figures.py

# 4. tests, no pytest needed
python3 tests/test_beamlab.py     # 28 checks
```

Requires Python 3.10+, numpy and matplotlib. Steps 1 and 2 write `results/verify.json` and
`results/bracket.json`; step 3 reads only those two files.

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
