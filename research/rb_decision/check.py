"""Deterministic engineering checks, not a stochastic or production study."""
from itertools import product
from time import perf_counter
import json
import tracemalloc
import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq
from scipy.stats import beta, binom
from rb_probability import conditional_success, group_moments, minimum_mass


def direct(p, mi, mo, vi, vo, eta):
    # Original displacement condition, without the quadratic in odds.
    variance = p * vi + (1 - p) * vo + p * (1 - p) * (mi - mo)**2
    return eta**2 * variance - ((1 - p) * (mi - mo))**2


comparisons = integrations = 0
for mi, mo, vi, vo, eta in product([0., 2.], [-1., 0.], [0., .5],
                                  [0., 3.], [0., .1, .7, 2.]):
    if mi == mo and vi == vo == 0:
        continue
    p = np.linspace(.0001, .9999, 401)
    margin = direct(p, mi, mo, vi, vo, eta)
    threshold = minimum_mass(mi, mo, vi, vo, eta)
    safe = np.abs(margin) > 1e-12
    assert np.array_equal((p >= threshold)[safe], (margin >= 0)[safe])
    comparisons += int(safe.sum())
    # Independent p-coordinate root and numerical Beta-density integration.
    c = .60
    if direct(c, mi, mo, vi, vo, eta) >= 0:
        root = c
    elif eta == 0:
        # Unequal group means require p=1, a zero-probability Beta endpoint.
        root = 1.
    else:
        root = brentq(lambda z: direct(z, mi, mo, vi, vo, eta), c, 1 - 1e-15)
    expected = quad(lambda z: beta.pdf(z, 3, 2), root, 1,
                    epsabs=2e-12, epsrel=2e-12)[0]
    actual = conditional_success(3, 5, mi, mo, vi, vo, c=c, eta=eta)
    np.testing.assert_allclose(actual, expected, atol=3e-11, rtol=1e-10)
    integrations += 1

# Cases at equality A=0, eta=0, D=0 and degenerate individual groups.
assert minimum_mass(1, 0, 0, 1, 1) == 0
assert minimum_mass(1, 0, 0, 0, 0) == 1
assert minimum_mass(0, 0, 1, 0, 0) == 0
np.testing.assert_allclose(minimum_mass(1, 0, 0, 0, .1), 1 / 1.01)
assert np.isfinite(minimum_mass(1, 0, 0, 0, 1e200))
assert conditional_success(0, 5, 0, 0, 0, 0) == 0
assert conditional_success(5, 5, 0, 0, 1, 0) == 1
for fun in [lambda: minimum_mass(1, 1, 0, 0, .1),
            lambda: conditional_success(5, 5, 1, 0, 0, 0),
            lambda: conditional_success(2.5, 5, 0, 1, 1, 1),
            lambda: group_moments([0, 1], [1, 0])]:
    try:
        fun()
    except ValueError:
        pass
    else:
        raise AssertionError('invalid/zero-variance input was accepted')

# Ties: aggregate two units at -1 and one at 0, keeping their actual weights.
individual = np.array([[1., 3., 2.], [5., 1., 4.]])
mi, vi = group_moments([-1, -1, 0], individual)
mg, vg = group_moments([-1, 0], np.c_[individual[:, :2].sum(axis=1), individual[:, 2]])
np.testing.assert_allclose(mi, mg)
np.testing.assert_allclose(vi, vg)
np.testing.assert_allclose(conditional_success(3, 5, mi, 2, vi, 1, c=.6),
                           beta.sf(np.maximum(.6, minimum_mass(mi, 2, vi, 1, .1)), 3, 2))
# Centered moments with a large common offset preserve the small variance.
m0, v0 = group_moments([0, .25, .5], [1, 2, 1])
m1, v1 = group_moments([1e12, 1e12 + .25, 1e12 + .5], [1, 2, 1])
np.testing.assert_allclose(m1 - np.longdouble(1e12), m0, atol=1e-8)
np.testing.assert_allclose(v0, v1, atol=1e-15)

# Non-random arithmetic bank: fixed n=500 values, four fixed closed candidates.
# These inputs are not claimed to be Dirichlet draws or estimates of q_x.
x = (np.arange(500) - 249.5) / 100
bank = 1 + ((np.arange(768)[:, None] * 17 + np.arange(500) * 31) % 997) / 997
moments = []
for lo, hi in [(-2., 2.), (-2.2, 2.3), (-2.3, 2.2), (-2.49, 2.49)]:
    inside = (x >= lo) & (x <= hi)
    mi, vi = group_moments(x[inside], bank[:, inside])
    mo, vo = group_moments(x[~inside], bank[:, ~inside])
    moments.append((int(inside.sum()), mi, mo, vi, vo))
tracemalloc.start()
start = perf_counter()
for _ in range(10):
    values = [conditional_success(k, 500, mi, mo, vi, vo)
              for k, mi, mo, vi, vo in moments]
seconds = (perf_counter() - start) / 10
_, peak = tracemalloc.get_traced_memory()
tracemalloc.stop()

def kl(a, b):
    return a * np.log(a / b) + (1 - a) * np.log((1 - a) / (1 - b))

bounds = {'binary_744': 2 * binom.sf(743, 768, .95),
          'bounded_744': 2 * np.exp(-768 * kl(744 / 768, .95)),
          'bounded_747': 2 * np.exp(-768 * kl(747 / 768, .95))}
np.testing.assert_allclose(list(bounds.values()), [.01504, .07669, .01443], atol=6e-6)
for v in values:
    # Total-variance decomposition on this fixed finite mixture of Bernoulli
    # experiments. It makes no claim about fixture-bank posterior accuracy.
    q = v.mean()
    np.testing.assert_allclose(v.var() + np.mean(v * (1 - v)), q * (1 - q), atol=1e-15)
print(json.dumps({'direct_grid_comparisons': comparisons, 'independent_beta_integrals': integrations,
                  'ties_centered_moments_degeneracies': 'PASS',
                  'fixed_fixture_seconds_four_candidates_768_rows': seconds,
                  'tracemalloc_peak_bytes_probability_calls': peak,
                  'input_bank_bytes': bank.nbytes, 'analytical_union_bounds': bounds,
                  'status': 'PASS; engineering only, no production or RNG'}, indent=2))
