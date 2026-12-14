"""Frozen gamma controls. Intervals are conditional on an external drift bound."""

import math
from decimal import Decimal, ROUND_CEILING
from numbers import Integral


def calibrate(column, leak):
    """Freeze C1 order statistic. Boundary scores never pass."""
    rank = int(((1 - Decimal(str(leak))) * len(column)).to_integral_value(rounding=ROUND_CEILING))
    return sorted(column)[rank-1]


def decisions(a, b, cuts):
    a_only = b_only = both = 0
    for x, y in zip(a, b):
        ac, bc = x > cuts[0], y > cuts[1]
        if ac and bc:
            both += 1
        elif ac:
            a_only += 1
        elif bc:
            b_only += 1
    return dict(n=len(a), b_only=b_only, a_only=a_only, both=both,
                rate_a=(both+a_only)/len(a), rate_b=(both+b_only)/len(a))


def counts(triple):
    n, b, a = triple
    if any(not isinstance(x, Integral) or isinstance(x, bool) for x in triple):
        raise ValueError("Use integer counts in order (N, B-only, A-only)")
    if n < 1 or min(b, a) < 0 or int(b) + int(a) > n:
        raise ValueError("Invalid discordances. Require N > 0, counts >= 0 and B-only + A-only <= N")
    return dict(n=int(n), b_only=int(b), a_only=int(a))


def _interval(data, tail):
    try:
        from scipy.stats import beta
    except ImportError as exc:
        raise ValueError("Gamma analysis requires SciPy. Run python -m pip install scipy") from exc
    n = data["n"]

    def cp(x):
        lo = float(beta.ppf(tail, x, n-x+1)) if x else 0.
        hi = float(beta.isf(tail, x+1, n-x)) if x < n else 1.
        return lo, hi

    plus, minus = cp(data["b_only"]), cp(data["a_only"])
    return [plus[0] - minus[1], plus[1] - minus[0]], plus[1], minus[1]


def _lower(z, upper):
    """Solve G >= z - h(1 - |G|), with h in [0, 1]."""
    h = min(1., max(0., upper))
    return (z-h)/(1.-h if z > h else 1.+h)


def infer(target, control, settings):
    """Bonferroni over 4J directional probabilities. Prevalence is unrestricted."""
    tail = settings["alpha"] / (8 * settings["family_size"])
    (u0, u1), b_cap, a_cap = _interval(target, tail)
    (g0, g1), _, _ = _interval(control, tail)
    margin = 0.
    if u0 > 0:
        margin = max(0., u0-g1)
    elif u1 < 0:
        margin = max(0., g0-u1)
    cases = []
    for eta in settings["drift"]:
        # The two discordant target cells cap the possible losses and gains.
        lo = max(-a_cap, _lower(u0, g1+eta))
        hi = min(b_cap, -_lower(-u1, -g0+eta))
        # Enforce the closed boundary even if the endpoint rounds away from zero.
        if eta >= margin:
            lo, hi = min(lo, 0.), max(hi, 0.)
        sign = "B" if lo > 0 else "A" if hi < 0 else "unresolved"
        cases.append(dict(drift=eta, gain_per_10000=[10000*lo, 10000*hi], favors=sign))
    return dict(target=target, control=control, target_interval=[u0, u1],
                control_interval=[g0, g1], dtm=margin, scenarios=cases)


def settings(drift, family_size, alpha, minimum):
    if family_size is None:
        family_size = minimum
    if isinstance(family_size, bool) or not isinstance(family_size, Integral) or family_size < minimum:
        raise ValueError(f"Family size must be an integer of at least {minimum}")
    if not math.isfinite(alpha) or not 0 < alpha < 1:
        raise ValueError("alpha must be between 0 and 1")
    if any(not 0 <= x <= 2 for x in drift):
        raise ValueError("Differential gamma drift must be a fraction from 0 to 2")
    return dict(drift=drift, family_size=int(family_size), alpha=float(alpha), prevalence=[0., 1.])
