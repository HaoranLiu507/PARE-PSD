"""Descriptive two-peak summaries for one PSD score. Requires NumPy and SciPy."""

import numpy as np
from scipy.ndimage import gaussian_filter1d
from scipy.signal import find_peaks
from scipy.special import logsumexp


def _component_fit(x):
    """Two-component normal mixture on unit range; deterministic quantile starts."""
    best = None
    for qs in ((0.2, 0.8), (0.1, 0.6), (0.4, 0.9)):
        mu = np.quantile(x, qs)
        sd = np.full(2, max(np.std(x) / 2, 0.01))
        mix = np.full(2, 0.5)
        previous = -np.inf
        for _ in range(500):
            log_density = np.log(mix / sd) - 0.5 * ((x[:, None] - mu) / sd) ** 2
            normalizer = logsumexp(log_density, axis=1)
            likelihood = normalizer.mean()
            if abs(likelihood - previous) < 1e-7:
                if np.min(mix) >= 0.02 and np.min(sd) > 0.00101:
                    if best is None or likelihood > best[0]:
                        best = likelihood, mu.copy(), sd.copy(), mix.copy()
                break
            weights = np.exp(log_density - normalizer[:, None])
            mass = weights.sum(axis=0)
            if mass.min() < 1e-8:
                break
            mix = mass / x.size
            mu = (weights * x[:, None]).sum(axis=0) / mass
            sd = np.sqrt(np.maximum((weights * (x[:, None] - mu) ** 2).sum(axis=0) / mass, 1e-6))
            previous = likelihood
    if best is None:
        return {"value": None, "status": "unresolved_fit"}
    _, mu, sd, mix = best
    return {"value": float(np.ptp(mu) / (2 * np.sqrt(2 * np.log(2)) * sd.sum())),
            "status": "two_component_fit", "normalized_means": mu.tolist(),
            "normalized_sd": sd.tolist(), "weights": mix.tolist()}


def _valley(x, bins, smooth):
    """Valley height relative to mean of two peaks in a declared histogram."""
    hist = np.histogram(x, bins=bins, range=(0.0, 1.0))[0].astype(float)
    h = gaussian_filter1d(hist, sigma=smooth, mode="nearest")
    modes = find_peaks(np.r_[0, h, 0], prominence=0.05 * h.max())[0] - 1
    if modes.size != 2 or modes[1] - modes[0] < 2:
        return {"value": None, "status": "two_modes_unresolved", "peaks": int(modes.size)}
    left, right = modes
    ratio = 2 * np.min(h[left:right + 1]) / (h[left] + h[right])
    return {"value": float(ratio), "status": "two_resolved_peaks",
            "boundary_mode": bool(left == 0 or right == bins - 1)}


def describe_shape(scores):
    """FOM and RHM are descriptive; the two fitted components have no particle labels.

    RHM is a ratio (0–1), computed on empirical histograms. Report two prespecified
    binnings to expose sensitivity. The modal selection is an implementation choice.
    """
    x = np.asarray(scores, dtype=float)
    if x.ndim != 1 or not x.size or not np.isfinite(x).all():
        raise ValueError("shape metrics require a finite nonempty one-dimensional score")
    if x.size < 40 or np.unique(x).size < 8:
        return {"fom": None, "rhm": None, "status": "insufficient_continuous_support"}
    lo, hi = float(x.min()), float(x.max())
    if not np.isfinite(hi - lo):
        # Opposite extreme finite scores can overflow their range. A common
        # positive scale leaves normalized locations and component widths intact.
        scale = max(abs(lo), abs(hi))
        x = x / scale
        x = (x - lo / scale) / (hi / scale - lo / scale)
    else:
        x = (x - lo) / (hi - lo)
    return {"status": "descriptive", "range": [lo, hi], "n": int(x.size),
            "fom": _component_fit(x),
            "rhm": {str(b): _valley(x, b, 1.5) for b in (64, 96)},
            "rhm_unit": "fraction", "smoothing_sd_bins": 1.5}
