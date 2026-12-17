"""Optional fixed-candidate BB calculation. Not imported by Stage 16.

Inputs describe normalized within/outside Dirichlet weights; their parameters
are observation multiplicities, not one per distinct value. This module does
not generate weights, search intervals, or certify an adaptive decision.
"""
import numpy as np
from scipy.stats import beta


def group_moments(values, weights):
    """Centered population moments for one or a bank of positive weight rows."""
    x = np.asarray(values, dtype=np.longdouble)
    w = np.asarray(weights, dtype=np.longdouble)
    if (x.ndim != 1 or not x.size or w.ndim not in (1, 2)
            or w.shape[-1] != x.size or not np.isfinite(x).all()
            or not np.isfinite(w).all() or (w <= 0).any()):
        raise ValueError('finite values and positive compatible weights required')
    w = w / w.sum(axis=-1, keepdims=True)
    offsets = x - x[0]
    center = np.sum(w * offsets, axis=-1)
    variance = np.sum(w * (offsets - center[..., None])**2, axis=-1)
    return center + x[0], variance


def minimum_mass(mean_in, mean_out, var_in, var_out, eta):
    """Mean-feasibility threshold for 0<p<1; zero total variance is undefined."""
    if not np.isfinite(eta) or eta < 0:
        raise ValueError('eta must be finite and nonnegative')
    mi, mo, vi, vo = np.broadcast_arrays(*[
        np.asarray(v, dtype=np.longdouble)
        for v in (mean_in, mean_out, var_in, var_out)])
    if (not all(np.isfinite(v).all() for v in (mi, mo, vi, vo))
            or (vi < 0).any() or (vo < 0).any()):
        raise ValueError('finite means and nonnegative variances required')
    d = (mi - mo)**2
    scale = np.maximum(d, np.maximum(vi, vo))
    if not np.isfinite(scale).all() or (scale == 0).any():
        raise ValueError('positive total variance required')
    d, vi, vo = d / scale, vi / scale, vo / scale
    # Scale coefficients before forming the discriminant. Dividing by eta^2
    # when eta>1 also avoids overflow for very large finite allowances.
    if eta > 1:
        a, b, cc = (d / eta) / eta - vo, vi + vo + d, vi
    else:
        e2 = np.longdouble(eta)**2
        a, b, cc = d - e2 * vo, e2 * (vi + vo + d), e2 * vi
    positive = np.maximum(a, 0)
    disc = np.hypot(b, 2 * np.sqrt(positive) * np.sqrt(cc))
    denom = 2 * positive + b + disc
    out = np.zeros_like(a)
    np.divide(2 * positive, denom, out=out, where=a > 0)
    return np.asarray(out, dtype=float)


def conditional_success(k, n, mean_in, mean_out, var_in, var_out,
                        c=.90, eta=.10):
    """Beta-integrated success values for a fixed interval's conditional bank.

    k,n count original observations, including multiplicities. For k=n,
    var_in must be positive. An all-identical dataset is outside the positive
    variance target. For k=0, empty retention fails without computing means.
    """
    if (not isinstance(k, (int, np.integer))
            or not isinstance(n, (int, np.integer)) or n < 1 or not 0 <= k <= n
            or not np.isfinite(c) or not 0 < c < 1
            or not np.isfinite(eta) or eta < 0):
        raise ValueError('valid integer counts, content and allowance required')
    if k == 0:
        return np.zeros(np.shape(mean_in))
    if k == n:
        vi = np.asarray(var_in)
        if not np.isfinite(vi).all() or (vi <= 0).any():
            raise ValueError('positive total variance required')
        return np.ones(np.broadcast_shapes(np.shape(mean_in), vi.shape))
    threshold = np.maximum(c, minimum_mass(
        mean_in, mean_out, var_in, var_out, eta))
    return beta.sf(threshold, k, n - k)
