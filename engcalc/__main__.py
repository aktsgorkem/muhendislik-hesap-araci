"""Menu-driven engineering calculator.  Run:  python -m engcalc"""
import sys

from . import beam as B
from . import ode as DE
from . import stats as ST
from . import circuit as C


def number(prompt, default=None):
    while True:
        hint = f" [{default}]" if default is not None else ""
        answer = input(f"{prompt}{hint}: ").strip().replace(",", ".")
        if answer == "" and default is not None:
            return float(default)
        try:
            return float(answer)
        except ValueError:
            print("  Enter a number (a dot or a comma for decimals).")


def choose(title, options):
    print(f"\n== {title} ==")
    for i, o in enumerate(options, 1):
        print(f"  {i}) {o}")
    print("  0) Back")
    while True:
        c = input("Choice: ").strip()
        if c.isdigit() and 0 <= int(c) <= len(options):
            return int(c)


def number_list(prompt):
    text = input(f"{prompt} (separated by spaces): ").replace(",", " ").replace(";", " ")
    return [float(x) for x in text.split()]


def ask_plot():
    return input("Draw a plot? (y/n) [n]: ").strip().lower().startswith("y")


# ======================================================================== BEAM
def beam_menu():
    print("\nUnits: length m, force N, distributed load N/m, moment N·m. Downward loads are positive.")
    L = number("Beam length L (m)")
    kind = choose("Supports", ["Simply supported (at both ends)", "Simply supported (I'll give the support positions)",
                               "Cantilever (fixed at the left end)"])
    if kind == 0:
        return
    b = B.Beam(L=L, support="cantilever" if kind == 3 else "simple")
    if kind == 2:
        b.a = number("Left support x", 0); b.b = number("Right support x", L)
    while True:
        ld = choose("Add a load", ["Point load", "Uniformly distributed load", "Moment (couple)", "Done, calculate"])
        if ld == 1:
            b.point.append(B.PointLoad(number("  x (m)"), number("  P (N)")))
        elif ld == 2:
            b.distributed.append(B.DistributedLoad(number("  start x1 (m)", 0), number("  end x2 (m)", L), number("  q (N/m)")))
        elif ld == 3:
            b.moment.append(B.MomentLoad(number("  x (m)"), number("  M0 (N·m, counter-clockwise +)")))
        else:
            break
    r = b.reactions()
    print()
    if b.support == "simple":
        print(f"R_A = {r[0]:.2f} N   (x = {b.a})")
        print(f"R_B = {r[1]:.2f} N   (x = {b.b})")
    else:
        print(f"Fixed-end reaction: R = {r[0]:.2f} N,  M = {r[1]:.2f} N·m (counter-clockwise)")
    x, M = b.max_moment()
    xs, V, _ = b.diagram()
    print(f"Largest |V| = {max(abs(v) for v in V):.2f} N")
    print(f"Largest |M| = {abs(M):.2f} N·m  (x = {x:.3f} m)")

    E = I = None
    if input("\nEnter a cross-section and material to get stress/deflection? (y/n) [y]: ").strip().lower() != "n":
        cs = choose("Cross-section", ["Rectangle", "Solid circle", "Tube", "I-section"])
        if cs == 1:
            A, I, c = B.rectangle(number("  width b (mm)") / 1000, number("  height h (mm)") / 1000)
        elif cs == 2:
            A, I, c = B.circle(number("  diameter d (mm)") / 1000)
        elif cs == 3:
            A, I, c = B.tube(number("  outer diameter D (mm)") / 1000, number("  inner diameter d (mm)") / 1000)
        elif cs == 4:
            A, I, c = B.i_section(*(number(f"  {n} (mm)") / 1000 for n in
                                    ("flange width b", "height h", "flange thickness tf", "web thickness tw")))
        else:
            cs = 0
        if cs:
            E = number("  Elastic modulus E (GPa, steel 200, aluminium 70)", 200) * 1e9
            sigma = B.bending_stress(abs(M), I, c)
            _, y = b.deflection(E, I)
            print(f"\nI = {I:.4e} m⁴,  W = I/c = {I / c:.4e} m³")
            print(f"σ_max = M·c/I = {sigma / 1e6:.2f} MPa")
            yield_ = number("  Material yield strength (MPa, 235 for S235)", 235)
            print(f"Safety factor n = {yield_ * 1e6 / sigma:.2f}")
            print(f"Largest deflection = {max(y, key=abs) * 1000:.3f} mm")
    if ask_plot():
        B.plot_diagrams(b, E, I)


# ======================================================================== DIFFERENTIAL EQUATIONS
def ode_menu():
    s = choose("Differential equations", [
        "y' + a·y = b  (1st order, analytical)",
        "a·y'' + b·y' + c·y = 0  (2nd order, analytical + damping type)",
        "dy/dt = f(t, y)  (numerical: Euler vs RK4)",
        "a·y'' + b·y' + c·y = F(t)  (forced vibration, numerical)",
    ])
    if s == 1:
        a, b, y0 = number("a"), number("b"), number("y(0)")
        f, formula = DE.first_order(a, b, y0)
        print("Solution:", formula)
        if a > 0:
            print(f"Time constant τ = 1/a = {1 / a:.4g},  steady-state value = {b / a:.4g}")
        t = number("Value at t =", 1)
        print(f"y({t:g}) = {f(t):.6g}")
    elif s == 2:
        a, b, c = number("a", 1), number("b"), number("c")
        y0, v0 = number("y(0)", 1), number("y'(0)", 0)
        r = DE.second_order(a, b, c, y0, v0)
        print(f"Characteristic equation: {a:g}r² + {b:g}r + {c:g} = 0")
        print("Roots:", ", ".join(f"{k:.4g}" for k in r.roots))
        print("Type:", r.kind)
        if r.wn:
            print(f"Natural frequency ωn = {r.wn:.4g} rad/s,  damping ratio ζ = {r.zeta:.4g}")
        print("Solution:", r.formula)
        if ask_plot():
            import matplotlib.pyplot as plt
            ts = [i * 0.01 for i in range(int(number("End time", 10) * 100))]
            plt.plot(ts, [r.function(t) for t in ts]); plt.grid(True); plt.title(r.kind); plt.show()
    elif s == 3:
        text = input("f(t, y) = ").strip() or "-2*y + sin(t)"
        t0, y0, t_end, h = number("t0", 0), number("y(t0)", 1), number("end t", 5), number("step h", 0.1)
        te, ye = DE.solve_expression(text, t0, y0, t_end, h, "euler")
        tr, yr = DE.solve_expression(text, t0, y0, t_end, h, "rk4")
        print(f"\n{'t':>8} {'Euler':>14} {'RK4':>14}")
        step = max(1, len(tr) // 10)
        for i in range(0, len(tr), step):
            print(f"{tr[i]:8.3f} {ye[i]:14.6f} {yr[i]:14.6f}")
        if ask_plot():
            import matplotlib.pyplot as plt
            plt.plot(te, ye, "--", label="Euler"); plt.plot(tr, yr, label="RK4")
            plt.legend(); plt.grid(True); plt.title(f"y' = {text}"); plt.show()
    elif s == 4:
        a, b, c = number("a (mass)", 1), number("b (damping)", 0.5), number("c (spring)", 4)
        F = input("F(t) [e.g. 2*cos(2*t)]: ").strip() or "0"
        ts, ys = DE.second_order_numeric(a, b, c, number("y(0)", 0), number("y'(0)", 0), number("end t", 20), 0.005, F)
        print(f"Final position y({ts[-1]:.2f}) = {ys[-1][0]:.5g},  largest |y| = {max(abs(v[0]) for v in ys):.5g}")
        if ask_plot():
            import matplotlib.pyplot as plt
            plt.plot(ts, [v[0] for v in ys]); plt.grid(True); plt.title(f"F(t) = {F}"); plt.show()


# ======================================================================== STATISTICS
def stats_menu():
    s = choose("Statistics", ["Descriptive statistics", "Binomial", "Poisson", "Normal distribution",
                              "Confidence interval for the mean", "z test", "Linear regression"])
    if s == 1:
        d = ST.describe(number_list("Data"))
        for k, v in d.items():
            print(f"  {k:<22}: {v:.4f}" if isinstance(v, float) else f"  {k:<22}: {v}")
    elif s == 2:
        n, p, k = int(number("n")), number("p"), int(number("k"))
        print(f"P(X = {k}) = {ST.binom_pmf(n, p, k):.5f}")
        print(f"P(X ≤ {k}) = {ST.binom_cdf(n, p, k):.5f}")
        print(f"P(X ≥ {k}) = {1 - ST.binom_cdf(n, p, k - 1) if k > 0 else 1:.5f}")
        print(f"E[X] = np = {n * p:.4g},  Var = np(1-p) = {n * p * (1 - p):.4g}")
    elif s == 3:
        lam, k = number("λ"), int(number("k"))
        print(f"P(X = {k}) = {ST.poisson_pmf(lam, k):.5f},  P(X ≤ {k}) = {ST.poisson_cdf(lam, k):.5f}")
    elif s == 4:
        mu, sg = number("μ", 0), number("σ", 1)
        a, b = number("lower bound a (none: -1e9)", -1e9), number("upper bound b (none: 1e9)", 1e9)
        za, zb = (a - mu) / sg, (b - mu) / sg
        print(f"z1 = {za:.3f}, z2 = {zb:.3f}")
        print(f"P(a < X < b) = Φ(z2) − Φ(z1) = {ST.normal_cdf(b, mu, sg) - ST.normal_cdf(a, mu, sg):.5f}")
    elif s == 5:
        data = number_list("Data")
        conf = number("Confidence level (0.90 / 0.95 / 0.99)", 0.95)
        sig = input("Is σ known? Enter it, or leave empty if not: ").strip()
        r = ST.mean_confidence_interval(data, conf, float(sig) if sig else None)
        print(f"x̄ = {r['mean']:.4f},  {r['method']} critical = {r['critical']:.3f},  margin = {r['margin']:.4f}")
        print(f"{conf * 100:.0f}% confidence interval: ({r['lower']:.4f}, {r['upper']:.4f})")
    elif s == 6:
        r = ST.z_test(number("sample mean"), number("μ0"), number("σ"), int(number("n")), number("α", 0.05),
                      input("Side (two/greater/less) [two]: ").strip() or "two")
        print(f"z = {r['z']:.4f},  p = {r['p_value']:.5f}  ->  {r['conclusion']}")
    elif s == 7:
        x, y = number_list("x values"), number_list("y values")
        r = ST.linear_regression(x, y)
        print(f"y = {r['a']:.4f} + {r['b']:.4f}·x,   r = {r['r']:.4f},   r² = {r['r2']:.4f}")


# ======================================================================== CIRCUITS
def circuit_menu():
    s = choose("Electronics", ["Series / parallel resistors", "Voltage divider", "Design a voltage divider",
                               "LED resistor", "RC / RL time constant", "RLC resonance", "Op-amp gain",
                               "Decode a resistor colour code", "Find a resistor colour code"])
    if s == 1:
        R = number_list("Resistors (Ω)")
        print(f"Series: {C.readable(C.series(*R))},  Parallel: {C.readable(C.parallel(*R))}")
    elif s == 2:
        Vin, R1, R2 = number("Vin (V)"), number("R1 top (Ω)"), number("R2 bottom (Ω)")
        load = number("Load resistor (Ω, none: 0)", 0)
        print(f"Vout = {C.voltage_divider(Vin, R1, R2, load or None):.4f} V")
    elif s == 3:
        r = C.design_divider(number("Vin (V)"), number("Wanted Vout (V)"))
        print(f"R1 = {C.readable(r['R1'])}, R2 = {C.readable(r['R2'])} -> Vout = {r['Vout']:.4f} V (error {r['error_%']:.2f}%)")
    elif s == 4:
        r = C.led_resistor(number("Supply (V)", 5), number("LED voltage (V)", 2), number("Current (mA)", 15) / 1000)
        print(f"Calculated {r['R_calc']:.1f} Ω -> standard {C.readable(r['R_standard'])}, "
              f"current {r['I_actual_mA']:.1f} mA, power {r['power_mW']:.1f} mW")
    elif s == 5:
        if input("RC or RL? [rc]: ").strip().lower() == "rl":
            r = C.rl(number("R (Ω)"), number("L (mH)") / 1000)
        else:
            r = C.rc(number("R (Ω)"), number("C (µF)") / 1e6)
        print(f"τ = {r['tau']:.4g} s, 5τ = {r['5tau']:.4g} s, cutoff frequency = {r['fc_Hz']:.4g} Hz")
    elif s == 6:
        r = C.rlc_resonance(number("L (mH)") / 1000, number("C (µF)") / 1e6, number("R (Ω, none: 0)", 0) or None)
        print(", ".join(f"{k} = {v:.4g}" for k, v in r.items()))
    elif s == 7:
        Rf, R = number("Rf (Ω)"), number("Rin or Rg (Ω)")
        print(f"Inverting: {C.opamp_inverting(Rf, R):.4g},  Non-inverting: {C.opamp_noninverting(Rf, R):.4g}")
    elif s == 8:
        bands = input("Colours (e.g. yellow violet red gold): ").split()
        r = C.from_color_code(*bands)
        print(f"{C.readable(r['ohm'])} ±{r['tolerance_%']}%")
    elif s == 9:
        print(" ".join(C.to_color_code(number("Resistance (Ω)"))))


def main():
    print("ENGINEERING CALCULATOR  (0 to quit)")
    menus = [("Beam analysis (statics / strength of materials)", beam_menu), ("Differential equations", ode_menu),
             ("Probability and statistics", stats_menu), ("Electronic circuit calculations", circuit_menu)]
    while True:
        s = choose("Main menu", [m[0] for m in menus])
        if s == 0:
            return 0
        try:
            menus[s - 1][1]()
        except (ValueError, ZeroDivisionError) as e:
            print("Error:", e)
        except KeyboardInterrupt:
            print()


if __name__ == "__main__":
    sys.exit(main())
