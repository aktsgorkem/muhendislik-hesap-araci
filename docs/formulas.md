# Formulas and Sign Conventions

## Beams

**Sign convention:** x runs left to right. Loads are entered positive downward. Shear force V is the sum of
the upward forces to the left of the section. A positive bending moment M means the beam sags (bottom fibre in
tension). Moment loads are counter-clockwise positive.

**Support reactions (simple beam):**
```
ΣM_A = 0  →  R_B = Σ(P_i · (x_i − a)) / (b − a)
ΣF_y = 0  →  R_A = ΣP − R_B
```
A distributed load is treated as its resultant (q·length) acting at its midpoint.

**Method of sections:** at section x, add up every force to the left:
```
V(x) = Σ R − Σ P − q·(loaded length)
M(x) = Σ R·(x − x_R) − Σ P·(x − x_P) − q·l·(x − midpoint of l) − Σ M0
```

**Bending stress:** `σ = M·c / I`, `W = I / c`

| Section | I | c |
|---|---|---|
| Rectangle b×h | b·h³/12 | h/2 |
| Circle d | π·d⁴/64 | d/2 |
| Tube D, d | π·(D⁴ − d⁴)/64 | D/2 |
| I-section | b·h³/12 − (b − t_w)(h − 2t_f)³/12 | h/2 |

**Deflection:** `E·I·y'' = M(x)` is integrated twice numerically (trapezoidal rule).
The constants come from the boundary conditions: y(a) = y(b) = 0 for a simple beam, y(0) = 0 and y'(0) = 0
for a cantilever.

| Case | Maximum deflection |
|---|---|
| Simple beam, P at midspan | PL³ / 48EI |
| Simple beam, distributed q | 5qL⁴ / 384EI |
| Cantilever, P at the tip | PL³ / 3EI |
| Cantilever, distributed q | qL⁴ / 8EI |

## Differential equations

**1st order:** `y' + a·y = b` → `y(t) = b/a + (y0 − b/a)·e^(−a·t)`, time constant τ = 1/a

**2nd order:** `a·y'' + b·y' + c·y = 0` → characteristic equation `a·r² + b·r + c = 0`, Δ = b² − 4ac

| Δ | Roots | Solution | Type |
|---|---|---|---|
| > 0 | r1 ≠ r2 real | C1·e^(r1 t) + C2·e^(r2 t) | Overdamped |
| = 0 | r1 = r2 = r | (C1 + C2·t)·e^(r t) | Critically damped |
| < 0 | α ± βi | e^(αt)·(C1 cos βt + C2 sin βt) | Underdamped (α=0: undamped) |

ωn = √(c/a), ζ = b / (2√(ac)). ζ < 1 oscillates, ζ = 1 is critical, ζ > 1 is overdamped.

**Euler:** `y_{n+1} = y_n + h·f(t_n, y_n)` (error ∝ h)

**RK4:**
```
k1 = f(t, y)
k2 = f(t + h/2, y + h·k1/2)
k3 = f(t + h/2, y + h·k2/2)
k4 = f(t + h, y + h·k3)
y_{n+1} = y_n + h·(k1 + 2k2 + 2k3 + k4)/6        (error ∝ h⁴)
```
A 2nd-order equation is turned into two 1st-order equations with y1 = y and y2 = y', then solved with RK4.

## Statistics

- Sample variance: `s² = Σ(x − x̄)² / (n − 1)`
- Binomial: `P(X = k) = C(n, k)·p^k·(1 − p)^(n − k)`, E = np, Var = np(1 − p)
- Poisson: `P(X = k) = e^(−λ)·λ^k / k!`
- Normal: `Φ(z) = ½·(1 + erf(z/√2))`, z = (x − μ)/σ
- Confidence interval: `x̄ ± z·σ/√n` if σ is known, otherwise `x̄ ± t(α/2, n−1)·s/√n`
- z test: `z = (x̄ − μ0) / (σ/√n)`, reject H0 if the p-value < α
- Regression: `b = Sxy / Sxx`, `a = ȳ − b·x̄`, `r = Sxy / √(Sxx·Syy)`

## Electronics

- Voltage divider: `Vout = Vin·R2 / (R1 + R2)` (with a load, use R2 ∥ R_load instead of R2)
- LED resistor: `R = (Vs − V_LED) / I`, then the next standard value up (the current drops a little, which protects the LED)
- RC: τ = RC, cutoff frequency `fc = 1 / (2πRC)`, ≈ 99% charged after 5τ
- RL: τ = L/R
- RLC resonance: `f0 = 1 / (2π√(LC))`, series circuit `Q = (1/R)·√(L/C)`
- Op-amp: inverting `−Rf/Rin`, non-inverting `1 + Rf/Rg`
