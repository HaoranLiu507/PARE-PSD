"""Public PARE workflows. None of these functions fits a PSD classifier."""

from itertools import combinations
from numbers import Real

from . import gamma
from .core import _Ranking, finite_pair, numbers, paired
from .inputs import methods_and_signs, read_table
from .report import Report


def _grid(values, name):
    if isinstance(values, Real):
        values = [values]
    grid = numbers(values, name)
    if len(set(grid)) < len(grid):
        raise ValueError(f"Duplicate values for {name}")
    return grid


def _compare(groups, signs, retention, k, contrast, shape, **metadata):
    retention = _grid(retention, "retention")
    if contrast is not None:
        contrast = numbers(contrast, "contrast")
        if len(contrast) != len(retention) or not any(contrast):
            raise ValueError("Provide one coefficient per retention gate with at least one nonzero")
    if k is not None and len(groups) > 1 and not isinstance(k, dict):
        raise ValueError('Supply one k per group, for example {"low": 20, "high": 40}')
    if isinstance(k, dict) and set(k) != set(groups):
        raise ValueError("The k map must name every group exactly once")
    diagnostics = {}
    if shape:
        try:
            from .shape import describe_shape
        except ImportError as exc:
            raise ValueError("Shape diagnostics require NumPy and SciPy. Run python -m pip install scipy") from exc
    rows = []
    for group, columns in groups.items():
        if shape:
            diagnostics[group] = {name: describe_shape(x) for name, x in columns.items()}
        # All pairs within this group use exactly the same events and ordering.
        rankings = {name: _Ranking(x) for name, x in columns.items()}
        for a, b in combinations(signs, 2):
            try:
                row = finite_pair(rankings[a], rankings[b], retention,
                                  k[group] if isinstance(k, dict) else k, contrast)
            except ValueError as exc:
                raise ValueError(f"Group {group!r}: {exc}") from exc
            rows.append(dict(group=group, a=a, b=b, **row))
    return Report("retention", rows, dict(signs=signs, retention=retention,
                                          contrast=contrast, **metadata), diagnostics)


def compare(a, b, *, retention=0.5, k=None, contrast=None, names=("A", "B"),
            reverse=(), shape=False):
    """Compare aligned score arrays. Use reverse=['name'] for a low-neutron score.

    k is an externally specified neutron total. contrast gives the coefficients
    of a linear combination of the changes at the requested retention gates.
    """
    a, b = paired(a, b)
    names, signs = methods_and_signs(names, reverse)
    if len(names) != 2:
        raise ValueError("Supply two method names for two arrays")
    columns = {name: [signs[name]*x for x in v] for name, v in zip(names, (a, b))}
    return _compare({"all": columns}, signs, retention, k, contrast, shape)


def compare_csv(path, methods, *, retention=0.5, k=None, contrast=None, by=None,
                reverse=(), id_col="event_id", shape=False):
    """Compare every ordered-by-input pair on each group of a wide CSV."""
    _, signs = methods_and_signs(methods, reverse, by, id_col)
    groups, digest = read_table(path, signs, by, id_col, set())
    return _compare(groups, signs, retention, k, contrast, shape, by=by,
                    id_col=id_col, sha256={"target": digest})


def gamma_counts(target, control, *, drift, family_size=1, alpha=0.05):
    """Analyze (N, B-only, A-only) counts at an already frozen threshold pair."""
    config = gamma.settings(_grid(drift, "drift"), family_size, alpha, 1)
    row = gamma.infer(gamma.counts(target), gamma.counts(control), config)
    return Report("gamma", [dict(group="all", a="A", b="B", leakage=None, **row)], config)


def gamma_csv(target, methods, *, c1, c2, leakage, drift, by=None, id_col="event_id",
              reverse=(), family_size=None, alpha=0.05):
    """Freeze C1 thresholds and compare on disjoint C2 and mixed target CSVs.

    The family includes every pair x group x nominal leakage. Drift scenarios
    use the same simultaneous intervals. Direction refers to B minus A.
    """
    methods, signs = methods_and_signs(methods, reverse, by, id_col)
    leaks = _grid(leakage, "leakage")
    if not all(0 <= x < 1 for x in leaks):
        raise ValueError("Nominal leakage must be in [0, 1)")
    seen, pools, hashes = set(), {}, {}
    for role, path in (("c1", c1), ("c2", c2), ("target", target)):
        pools[role], hashes[role] = read_table(path, signs, by, id_col, seen)
        if set(pools[role]) != set(pools["c1"]):
            raise ValueError("All three files must contain the same groups")
    pairs = list(combinations(methods, 2))
    minimum = len(pairs)*len(leaks)*len(pools["target"])
    config = gamma.settings(_grid(drift, "drift"), family_size, alpha, minimum)
    config.update(signs=signs, leakage=leaks, by=by, id_col=id_col, sha256=hashes)
    rows = []
    for group, calibration in pools["c1"].items():
        cuts = {(name, leak): gamma.calibrate(col, leak)
                for name, col in calibration.items() for leak in leaks}
        for a, b in pairs:
            for leak in leaks:
                thresholds = [cuts[a, leak], cuts[b, leak]]
                decisions = {role: gamma.decisions(pool[group][a], pool[group][b], thresholds)
                             for role, pool in pools.items()}
                row = gamma.infer(decisions["target"], decisions["c2"], config)
                rows.append(dict(group=group, a=a, b=b, leakage=leak,
                                 oriented_cuts=thresholds, calibration=decisions["c1"], **row))
    return Report("gamma", rows, config)


def demo():
    """A small, hand-checkable example. Cubing the scores preserves every gate."""
    a = list(range(10, 0, -1))
    b = [10, 9, 7, 6, 3, 5, 4, 8, 2, 1]
    columns = {"Original": a, "Candidate": b, "Cubed": [x**3 for x in a]}
    return _compare({"all": columns}, dict.fromkeys(columns, 1),
                    [.3, .5, .7], None, [0, -1, 1], False, synthetic=True)
