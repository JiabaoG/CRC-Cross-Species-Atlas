"""Production B-cell mid-percentile rule and the audited pilot's finite-range guard.

The matching factor defaults to the original 1.25. The same audited rule
is applied when only the matching factor changes to 1.40.
"""
from math import isfinite
from statistics import median


def conditional(depth, value, patients, factor=1.25):
    """Return the conditional percentile and matching evidence.

    patients is an ordered sequence of (PID, score, detection_complexity)
    tuples for the eligible patient reference, with finite score/depth.
    """
    if not patients or not all(isfinite(score) and isfinite(d) for _, score, d in patients):
        raise ValueError("The reference must have finite patient scores and depths")
    if not isfinite(depth) or not isfinite(value) or not isfinite(factor) or factor < 1:
        raise ValueError("Invalid conditional-calibration input")
    low, high = depth / factor, depth * factor
    subset = [(pid, score) for pid, score, observed in patients if low <= observed <= high]
    depths = [observed for _, _, observed in patients]
    result = dict(window_low=low, window_high=high, n=len(subset),
                  pids=";".join(pid for pid, _ in subset), center=None, delta=None,
                  smaller=None, tied=None, percentile=None)
    if not min(depths) <= depth <= max(depths):
        return result | {"status": "OUTSIDE_FINITE_HUMAN_COMPLEXITY_RANGE"}
    if len(subset) < 5:
        return result | {"status": "INSUFFICIENT_MATCHED_PATIENTS"}
    values = [score for _, score in subset]
    center = median(values)
    delta = value - center
    loo = [score - median(values[:i] + values[i + 1:]) for i, score in enumerate(values)]
    smaller = sum(residual < delta for residual in loo)
    tied = sum(residual == delta for residual in loo)
    return result | dict(status="AVAILABLE", center=center, delta=delta, smaller=smaller,
                         tied=tied, percentile=(smaller + 0.5 * tied) / len(values))


def bcell_fixed_reference(values):
    """The release pilot uses k=1.4826 and no zero-scale fallback."""
    if not values or not all(isfinite(value) for value in values):
        raise ValueError("B-cell fixed reference requires finite patient scores")
    center = median(values)
    mad = median(abs(value - center) for value in values)
    scale = 1.4826 * mad
    status = "AVAILABLE" if mad > 0 and isfinite(scale) and scale > 0 else "INVALID_FIXED_REFERENCE_MAD"
    return center, mad, scale, status

