"""Electronics: resistor networks, dividers, RC/RL, LED resistor, op-amps, colour code."""
import math

E12 = [1.0, 1.2, 1.5, 1.8, 2.2, 2.7, 3.3, 3.9, 4.7, 5.6, 6.8, 8.2]
E24 = [1.0, 1.1, 1.2, 1.3, 1.5, 1.6, 1.8, 2.0, 2.2, 2.4, 2.7, 3.0,
       3.3, 3.6, 3.9, 4.3, 4.7, 5.1, 5.6, 6.2, 6.8, 7.5, 8.2, 9.1]
COLORS = ["black", "brown", "red", "orange", "yellow", "green", "blue", "violet", "grey", "white"]
TOLERANCE = {"brown": 1, "red": 2, "green": 0.5, "blue": 0.25, "violet": 0.1, "gold": 5, "silver": 10}


def series(*R):
    return sum(R)


def parallel(*R):
    return 1 / sum(1 / r for r in R)


def voltage_divider(Vin, R1, R2, load=None):
    """Vout = Vin·R2/(R1+R2). If load is given, a load resistor in parallel with R2 is taken into account."""
    R2e = parallel(R2, load) if load else R2
    return Vin * R2e / (R1 + R2e)


def design_divider(Vin, Vout, R_total=10e3, series_name="E24"):
    """Finds the closest standard R1, R2 pair that gives Vout from Vin."""
    values = E24 if series_name == "E24" else E12
    candidates = [d * 10 ** u for u in range(1, 7) for d in values]
    best = None
    for R2 in candidates:
        R1_ideal = R2 * (Vin / Vout - 1)
        if R1_ideal <= 0:
            continue
        R1 = min(candidates, key=lambda r: abs(r - R1_ideal))
        out = voltage_divider(Vin, R1, R2)
        score = abs(out - Vout) + 1e-6 * abs((R1 + R2) - R_total) / R_total
        if best is None or score < best[0]:
            best = (score, R1, R2, out)
    _, R1, R2, out = best
    return {"R1": R1, "R2": R2, "Vout": out, "error_%": 100 * (out - Vout) / Vout}


def standard_value(R, series_name="E12", round_up=True):
    """Standard value for a calculated resistance (round_up=True: next value up, which limits the current)."""
    values = (E24 if series_name == "E24" else E12) + [10.0]
    exp = 10 ** math.floor(math.log10(R))
    if round_up:
        for d in values:
            if d * exp >= R * (1 - 1e-9):
                return round(d * exp, 6)
    return round(min((d * exp for d in values), key=lambda v: abs(v - R)), 6)


def led_resistor(Vs, V_led, I, series_name="E12"):
    R = (Vs - V_led) / I
    Rs = standard_value(R, series_name)
    I_actual = (Vs - V_led) / Rs
    return {"R_calc": R, "R_standard": Rs, "I_actual_mA": I_actual * 1000, "power_mW": I_actual ** 2 * Rs * 1000}


def rc(R, C):
    tau = R * C
    return {"tau": tau, "5tau": 5 * tau, "fc_Hz": 1 / (2 * math.pi * tau)}


def rc_charge(Vs, R, C, t):
    return Vs * (1 - math.exp(-t / (R * C)))


def rc_discharge(V0, R, C, t):
    return V0 * math.exp(-t / (R * C))


def rl(R, L):
    tau = L / R
    return {"tau": tau, "5tau": 5 * tau, "fc_Hz": R / (2 * math.pi * L)}


def rlc_resonance(L, C, R=None):
    f0 = 1 / (2 * math.pi * math.sqrt(L * C))
    result = {"f0_Hz": f0, "w0": 2 * math.pi * f0}
    if R:
        result["Q_series"] = (1 / R) * math.sqrt(L / C)
    return result


def opamp_inverting(Rf, Rin):
    return -Rf / Rin


def opamp_noninverting(Rf, Rg):
    return 1 + Rf / Rg


def from_color_code(*bands):
    """4 or 5 bands: ('brown','black','red','gold') -> 1000 Ω ±5%"""
    b = [x.lower() for x in bands]
    digits = 2 if len(b) == 4 else 3
    value = 0
    for color in b[:digits]:
        value = value * 10 + COLORS.index(color)
    mult_color = b[digits]
    mult = {"gold": 0.1, "silver": 0.01}.get(mult_color, None)
    if mult is None:
        mult = 10 ** COLORS.index(mult_color)
    tol = TOLERANCE.get(b[digits + 1], None) if len(b) > digits + 1 else 20
    return {"ohm": value * mult, "tolerance_%": tol}


def to_color_code(R, tolerance="gold"):
    """Produces a 4-band colour code. 4700 -> yellow violet red gold"""
    exp = int(math.floor(math.log10(R))) - 1
    digits = round(R / 10 ** exp)
    if digits >= 100:
        digits //= 10; exp += 1
    mult = {-1: "gold", -2: "silver"}.get(exp, COLORS[exp] if 0 <= exp <= 9 else None)
    return [COLORS[digits // 10], COLORS[digits % 10], mult, tolerance]


def readable(R):
    for b, suffix in ((1e6, "MΩ"), (1e3, "kΩ")):
        if R >= b:
            return f"{R / b:g} {suffix}"
    return f"{R:g} Ω"
