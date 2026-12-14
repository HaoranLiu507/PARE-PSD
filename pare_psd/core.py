"""Finite-pool PARE calculations. All signed differences are B minus A."""

import math
from decimal import Decimal, ROUND_HALF_UP
from numbers import Integral


def numbers(values, name):
    if isinstance(values, (str, bytes, dict)) or getattr(values, "ndim", 1) != 1:
        raise ValueError(f"{name} must be a one-dimensional numeric sequence")
    try:
        result = [float(x) for x in values]
    except (TypeError, ValueError, OverflowError) as exc:
        raise ValueError(f"Expected numeric values for {name}") from exc
    if not result or not all(map(math.isfinite, result)):
        raise ValueError(f"Supply nonempty finite values for {name}")
    return result


def paired(a, b):
    """Reject misaligned indexed Series rather than silently zipping them."""
    for x in (a, b):
        index = getattr(x, "index", None)
        if hasattr(index, "equals"):
            if not index.is_unique or not index.equals(getattr(b if x is a else a, "index", None)):
                raise ValueError("Paired Series need identical, unique indices in the same order")
    a, b = numbers(a, "A"), numbers(b, "B")
    if len(a) != len(b) or len(a) < 2:
        raise ValueError("Supply at least two pulses and equal lengths for A and B")
    return a, b


def quota(q, n):
    if not 0 < q < 1:
        raise ValueError("Retention must be a fraction strictly between 0 and 1")
    m = int((Decimal(str(q)) * n).to_integral_value(rounding=ROUND_HALF_UP))
    if not 0 < m < n:
        raise ValueError(f"Retention {q:g} rounds to {m} of {n}. Choose a gate retaining 1 to {n-1}.")
    return m


class _Ranking:
    """Sort once per column. Boundaries and midranks use the same tie blocks."""

    def __init__(self, values):
        self.values = values
        self.order = sorted(range(len(values)), key=values.__getitem__)
        self.ranks = [0.] * len(values)
        i = 0
        while i < len(values):
            j = i + 1
            while j < len(values) and values[self.order[i]] == values[self.order[j]]:
                j += 1
            rank = (i + 1 + j) / 2
            for pos in range(i, j):
                self.ranks[self.order[pos]] = rank
            i = j

    def gate(self, m):
        cut = self.values[self.order[-m]]
        ties = self.values.count(cut)
        fraction = (m - sum(x > cut for x in self.values)) / ties
        weights = [fraction if x == cut else float(x > cut) for x in self.values]
        return weights, {"cut": cut, "ties": ties, "tie_weight": fraction}


def exchange_weights(a, b, retention=0.5):
    """Return (w_A, w_B) in input order for two already oriented score vectors."""
    a, b = paired(a, b)
    m = quota(float(retention), len(a))
    return _Ranking(a).gate(m)[0], _Ranking(b).gate(m)[0]


def _bounds(delta, k):
    ordered = sorted(delta)
    return [math.fsum(ordered[:k]), math.fsum(ordered[-k:])]


def _scale(bounds, divisor):
    return [x / divisor for x in bounds]


def _pearson(a, b):
    def centered(x):
        scale = max(map(abs, x)) or 1.
        mean = math.fsum(t / scale for t in x) / len(x)
        return [t / scale - mean for t in x]

    a, b = centered(a), centered(b)
    denom = math.sqrt(math.fsum(t*t for t in a) * math.fsum(t*t for t in b))
    if not denom:
        return None
    return min(1., max(-1., math.fsum(x*y for x, y in zip(a, b)) / denom))


def finite_pair(left, right, retention, k, contrast):
    """Evaluate one pair within a stratum, retaining only aggregate outputs."""
    a, b = left.values, right.values
    n = len(a)
    if k is not None:
        if isinstance(k, bool) or not isinstance(k, Integral) or not 1 <= k < n:
            raise ValueError(f"k must be an external integer between 1 and {n-1}")
        k = int(k)
    quotas = [quota(q, n) for q in retention]
    if len(set(quotas)) < len(quotas):
        raise ValueError(f"Two retention gates give the same quota in a group of {n} events")
    result = dict(n=n, k=k, pearson=_pearson(a, b), spearman=_pearson(left.ranks, right.ranks),
                  delta_auc=None, gates=[], joint=None)
    if k is not None:
        d = [y-x for x, y in zip(left.ranks, right.ranks)]
        result["delta_auc"] = _scale(_bounds(d, k), k*(n-k))

    total = [0.] * n
    separate = 0.
    for j, (q, m) in enumerate(zip(retention, quotas)):
        wa, ca = left.gate(m)
        wb, cb = right.gate(m)
        diff = [y-x for x, y in zip(wa, wb)]
        mass = math.fsum(map(abs, diff)) / 2
        row = dict(retention=q, m=m, realized_retention=m/n, exchange=mass, shared=m-mass,
                   pef=mass/m, pef_ceiling=min(1., (n-m)/m), reb=[-mass, mass],
                   reb_per_10000=[-10000*mass/n, 10000*mass/n], a=ca, b=cb,
                   reb_k=None, delta_efficiency=None, delta_gamma_leakage=None)
        if k is not None:
            bounds = _bounds(diff, k)
            row.update(reb_k=bounds, delta_efficiency=_scale(bounds, k),
                       delta_gamma_leakage=_scale(bounds[::-1], k-n))
        result["gates"].append(row)
        if contrast is not None:
            separate += abs(contrast[j]) * mass
            for i, x in enumerate(diff):
                total[i] += contrast[j] * x
    if contrast is not None:
        half = math.fsum(map(abs, total)) / 2
        if not math.isfinite(separate):
            raise ValueError("Contrast coefficients overflow. Rescale them.")
        result["joint"] = dict(coefficients=contrast, reb=[-half, half],
                               separate=[-separate, separate], cancellation=max(0., separate-half),
                               reb_k=_bounds(total, k) if k is not None else None)
    return result
