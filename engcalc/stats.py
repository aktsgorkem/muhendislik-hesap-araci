"""Probability and statistics: descriptive statistics, distributions, confidence intervals, hypothesis tests.

Only Python's math module is used (no scipy needed). For the t distribution, the textbook
table values are built in.
"""
import math
from collections import Counter

# ---------------------------------------------------------------- descriptive
def describe(data):
    x = sorted(float(v) for v in data)
    n = len(x)
    if n < 2:
        raise ValueError("At least 2 values are needed")
    mean = sum(x) / n
    var = sum((v - mean) ** 2 for v in x) / (n - 1)
    median = (x[n // 2] if n % 2 else (x[n // 2 - 1] + x[n // 2]) / 2)
    counts = Counter(x)
    top = max(counts.values())
    modes = [k for k, c in counts.items() if c == top] if top > 1 else []
    return {
        "n": n, "mean": mean, "median": median, "mode": modes,
        "variance": var, "std_dev": math.sqrt(var),
        "min": x[0], "max": x[-1], "range": x[-1] - x[0],
        "Q1": quantile(x, 0.25), "Q3": quantile(x, 0.75),
        "coeff_of_variation_%": 100 * math.sqrt(var) / mean if mean else float("nan"),
    }


def quantile(sorted_data, p):
    """Percentile with linear interpolation (same as Excel's QUARTILE.INC)."""
    k = (len(sorted_data) - 1) * p
    a, b = math.floor(k), math.ceil(k)
    return sorted_data[a] + (sorted_data[b] - sorted_data[a]) * (k - a)


# ---------------------------------------------------------------- discrete distributions
def binom_pmf(n, p, k):
    return math.comb(n, k) * p ** k * (1 - p) ** (n - k)


def binom_cdf(n, p, k):
    return sum(binom_pmf(n, p, i) for i in range(0, k + 1))


def poisson_pmf(lam, k):
    return math.exp(-lam) * lam ** k / math.factorial(k)


def poisson_cdf(lam, k):
    return sum(poisson_pmf(lam, i) for i in range(0, k + 1))


def geometric_pmf(p, k):
    """Probability that the first success comes on trial k."""
    return (1 - p) ** (k - 1) * p


def hypergeometric_pmf(N, K, n, k):
    """A batch of N parts has K defective ones and n are drawn: probability of exactly k defective."""
    return math.comb(K, k) * math.comb(N - K, n - k) / math.comb(N, n)


# ---------------------------------------------------------------- continuous distributions
def normal_cdf(x, mu=0.0, sigma=1.0):
    return 0.5 * (1 + math.erf((x - mu) / (sigma * math.sqrt(2))))


def normal_inv(p, mu=0.0, sigma=1.0):
    """Φ⁻¹(p) by bisection (the reverse of reading the table)."""
    if not 0 < p < 1:
        raise ValueError("p must be between 0 and 1")
    lo, hi = -10.0, 10.0
    for _ in range(100):
        mid = (lo + hi) / 2
        if normal_cdf(mid) < p:
            lo = mid
        else:
            hi = mid
    return mu + sigma * (lo + hi) / 2


def exponential_cdf(x, lam):
    return 1 - math.exp(-lam * x) if x > 0 else 0.0


# ---------------------------------------------------------------- t table (two-sided critical values)
_T_TABLE = {   # df: (90%, 95%, 99%)
    1: (6.314, 12.706, 63.657), 2: (2.920, 4.303, 9.925), 3: (2.353, 3.182, 5.841),
    4: (2.132, 2.776, 4.604), 5: (2.015, 2.571, 4.032), 6: (1.943, 2.447, 3.707),
    7: (1.895, 2.365, 3.499), 8: (1.860, 2.306, 3.355), 9: (1.833, 2.262, 3.250),
    10: (1.812, 2.228, 3.169), 11: (1.796, 2.201, 3.106), 12: (1.782, 2.179, 3.055),
    13: (1.771, 2.160, 3.012), 14: (1.761, 2.145, 2.977), 15: (1.753, 2.131, 2.947),
    16: (1.746, 2.120, 2.921), 17: (1.740, 2.110, 2.898), 18: (1.734, 2.101, 2.878),
    19: (1.729, 2.093, 2.861), 20: (1.725, 2.086, 2.845), 21: (1.721, 2.080, 2.831),
    22: (1.717, 2.074, 2.819), 23: (1.714, 2.069, 2.807), 24: (1.711, 2.064, 2.797),
    25: (1.708, 2.060, 2.787), 26: (1.706, 2.056, 2.779), 27: (1.703, 2.052, 2.771),
    28: (1.701, 2.048, 2.763), 29: (1.699, 2.045, 2.756), 30: (1.697, 2.042, 2.750),
    40: (1.684, 2.021, 2.704), 60: (1.671, 2.000, 2.660), 120: (1.658, 1.980, 2.617),
}
_CONFIDENCE_INDEX = {0.90: 0, 0.95: 1, 0.99: 2}


def t_critical(df, confidence=0.95):
    if confidence not in _CONFIDENCE_INDEX:
        raise ValueError("Confidence level must be 0.90, 0.95 or 0.99")
    i = _CONFIDENCE_INDEX[confidence]
    if df in _T_TABLE:
        return _T_TABLE[df][i]
    if df > 120:
        return normal_inv(1 - (1 - confidence) / 2)
    lo = max(k for k in _T_TABLE if k < df)        # df not in the table: linear interpolation
    hi = min(k for k in _T_TABLE if k > df)
    a, b = _T_TABLE[lo][i], _T_TABLE[hi][i]
    return a + (b - a) * (df - lo) / (hi - lo)


# ---------------------------------------------------------------- estimation and tests
def mean_confidence_interval(data, confidence=0.95, sigma=None):
    """Uses z if sigma is known, otherwise the t distribution."""
    d = describe(data)
    n = d["n"]
    if sigma is not None:
        crit = normal_inv(1 - (1 - confidence) / 2)
        margin = crit * sigma / math.sqrt(n)
        method = "z"
    else:
        crit = t_critical(n - 1, confidence)
        margin = crit * d["std_dev"] / math.sqrt(n)
        method = f"t (df={n - 1})"
    return {"lower": d["mean"] - margin, "upper": d["mean"] + margin, "margin": margin,
            "critical": crit, "method": method, "mean": d["mean"]}


def proportion_confidence_interval(successes, n, confidence=0.95):
    p = successes / n
    z = normal_inv(1 - (1 - confidence) / 2)
    margin = z * math.sqrt(p * (1 - p) / n)
    return {"p": p, "lower": p - margin, "upper": p + margin, "margin": margin}


def z_test(sample_mean, mu0, sigma, n, alpha=0.05, side="two"):
    """H0: μ = μ0. side: 'two', 'greater' (H1: μ > μ0) or 'less' (H1: μ < μ0)."""
    z = (sample_mean - mu0) / (sigma / math.sqrt(n))
    if side == "two":
        p = 2 * (1 - normal_cdf(abs(z)))
    elif side == "greater":
        p = 1 - normal_cdf(z)
    else:
        p = normal_cdf(z)
    return {"z": z, "p_value": p, "reject_H0": p < alpha,
            "conclusion": ("Reject H0: the difference is significant" if p < alpha
                           else "Fail to reject H0: the difference is not significant")}


def linear_regression(x, y):
    """Least squares: y = a + b·x, r is the correlation coefficient."""
    n = len(x)
    mx, my = sum(x) / n, sum(y) / n
    sxy = sum((a - mx) * (b - my) for a, b in zip(x, y))
    sxx = sum((a - mx) ** 2 for a in x)
    syy = sum((b - my) ** 2 for b in y)
    b = sxy / sxx
    a = my - b * mx
    r = sxy / math.sqrt(sxx * syy)
    return {"a": a, "b": b, "r": r, "r2": r * r}
