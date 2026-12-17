"""Deterministic finite-support checks of the secant proof; no fitting or RNG."""
import numpy as np
from scipy.optimize import linprog

x = np.array([-4., -2., -1., 0., 1., 3., 7.])
f = np.array([1., 2., 1., 4., 3., 2., 1.]) / 14
eq = np.vstack((f, f * x))
thresholds = np.sort(np.r_[x, (x[:-1] + x[1:]) / 2, -6., 9.])
cases = 0
for left, right in [(0, 2), (1, 3), (1, 5), (2, 4), (3, 6)]:
    for ends in [(1., 1.), (.25, .75), (0., .5)]:
        a = np.zeros_like(x)
        a[left + 1:right] = 1
        a[left], a[right] = ends
        target = eq @ a
        assert 0 < target[0] < 1
        # Stop-loss functions suffice for convex order at equal mass/mean.
        # Compare against all fractional selections, not just other intervals.
        for phi in [np.maximum(x - t, 0) for t in thresholds] + [x**2]:
            sol = linprog(f * phi, A_eq=eq, b_eq=target,
                          bounds=(0, 1), method='highs')
            assert sol.success, sol.message
            np.testing.assert_allclose(sol.fun, (f * phi) @ a, atol=2e-10)
            cases += 1

# MPI contraction, rejection expansion and variance minimum at the same mean.
x = np.array([-4., -1., 0., 1., 4.])
f = np.array([1., 2., 3., 2., 1.]) / 9
a = np.array([0., .5, 1., .5, 0.])
c = f @ a
retained, rejected = f * a / c, f * (1 - a) / (1 - c)
assert abs(retained @ x) < 1e-15 and abs(rejected @ x) < 1e-15
for t in np.r_[x, (x[:-1] + x[1:]) / 2]:
    phi = np.maximum(x - t, 0)
    assert retained @ phi <= f @ phi + 1e-14
    assert f @ phi <= rejected @ phi + 1e-14
assert retained @ x**2 <= f @ x**2 <= rejected @ x**2
print(f'PASS: {cases} independent LP comparisons; fractional boundary atoms, '
      'gaps, nonzero shifts and MPI retained/full/rejected convex order. '
      'Numerical fixtures support, rather than replace, the proof.')
