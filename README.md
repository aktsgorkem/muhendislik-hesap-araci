# Engineering Calculator

*[Türkçe](README.tr.md)*

A menu-driven Python program for the calculations from my second-year courses: statics and strength of
materials, differential equations, probability and statistics, and electronics. I mostly use it to check
answers I worked out on paper, since a wrong sign in a beam problem is easy to miss. It can also be imported
as a small library.

## What's in it

- **Beams** (`beam.py`): simple, cantilever and overhanging beams with point, distributed and moment loads.
  It gives the support reactions, shear force and bending moment diagrams, bending stress and safety factor for
  rectangle, circle, tube and I-sections, and the deflection curve.
- **Differential equations** (`ode.py`): analytical solutions for first-order linear and second-order
  constant-coefficient equations, including whether a system is over, critically or underdamped (with ωn and ζ),
  plus Euler and RK4 side by side and forced vibration.
- **Statistics** (`stats.py`): descriptive statistics, binomial, Poisson, geometric, hypergeometric, normal and
  exponential distributions, a built-in t table, confidence intervals, a z test and linear regression.
- **Circuits** (`circuit.py`): series/parallel resistors, loaded voltage dividers, designing a divider from
  standard resistor values, LED resistors, RC/RL, RLC resonance, op-amp gain, and resistor colour codes both ways.

Everything is calculated with Python's `math` module; `matplotlib` is only needed for plots.

## Running it

```bash
pip install -r requirements.txt
python -m engcalc
```

Pick a topic from the menu and enter the values. A simply supported 4 m beam with 10 kN at 1.5 m and a
100×200 mm rectangular steel section gives:

```
R_A = 6250.00 N   (x = 0.0)
R_B = 3750.00 N   (x = 4.0)
Largest |M| = 9375.00 N·m  (x = 1.500 m)
σ_max = M·c/I = 14.06 MPa
Safety factor n = 16.71
Largest deflection = -0.920 mm
```

As a library:

```python
from engcalc import beam as B, ode as DE, circuit as C

b = B.Beam(L=6, distributed=[B.DistributedLoad(0, 6, 5000)], point=[B.PointLoad(2, 8000)])
print(b.reactions())                # (R_A, R_B)
A, I, c = B.i_section(0.1, 0.2, 0.0085, 0.0056)
B.plot_diagrams(b, E=200e9, I=I)    # shear, moment and deflection plots

r = DE.second_order(1, 0.5, 4, y0=1, v0=0)
print(r.kind, r.wn, r.zeta)         # Underdamped oscillation (complex roots) 2.0 0.125

C.from_color_code("yellow", "violet", "red", "gold")   # {'ohm': 4700, 'tolerance_%': 5}
```

The formulas and sign conventions are in [docs/formulas.md](docs/formulas.md).

## The tricky parts

- **Sign conventions.** Getting the moment from a couple load and the overhang of a beam to come out with the
  right sign took more care than the maths itself. The convention is written at the top of `beam.py` and in the docs.
- **Deflection without a formula table.** Instead of hard-coding the textbook cases, the program integrates
  `EI·y'' = M(x)` numerically and applies the boundary conditions, so it works for any combination of loads.
  The textbook cases are used as tests.
- **Not using `eval` blindly.** In the differential equation menu you type `f(t, y)` yourself. The expression is
  parsed first and only numbers, operators and functions like `sin`, `exp` and `sqrt` are allowed through
  (`engcalc/expr.py`).

## Tests

```bash
pip install pytest
python -m pytest -v
```

27 tests compare the results with textbook formulas, for example PL³/48EI for a midspan load on a simple beam,
5qL⁴/384EI for a distributed load and PL³/3EI for a cantilever, and check that the analytical and RK4
solutions agree.

## What's next

Statically indeterminate beams, a truss solver, and exporting a worked solution as a PDF.

---
*This is a study project. I wrote it together with Claude, an AI assistant, and I'm using it to learn how
each part works.*
