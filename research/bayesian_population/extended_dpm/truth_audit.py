"""Independent PDF quadrature of registered scoring laws; no observations or fitting."""
import json
import math
import time
from pathlib import Path
import numpy as np
from scipy.integrate import quad
from .worker import OUT
from .controller import charge
from .comparison_truth import oracle
from ..populations import truth
from ..storage import write_json, sha


def integrate(law, x, order):
    def normal(m, s):
        z = (x - m) / s
        f = lambda t: (m + s*t)**order * math.exp(-t*t/2) / math.sqrt(2*math.pi)
        a = quad(f, -np.inf, min(0., z), epsabs=2e-12, epsrel=2e-12)[0]
        return a + (quad(f, 0., z, epsabs=2e-12, epsrel=2e-12)[0] if z > 0 else 0.)
    def lognormal(m, s):
        if x <= 0:
            return 0.
        z = (math.log(x) - m) / s if np.isfinite(x) else np.inf
        f = lambda t: math.exp(order*(m+s*t)-t*t/2) / math.sqrt(2*math.pi)
        a = quad(f, -np.inf, min(0., z), epsabs=2e-12, epsrel=2e-12)[0]
        return a + (quad(f, 0., z, epsabs=2e-12, epsrel=2e-12)[0] if z > 0 else 0.)
    if law == 'normal':
        return normal(0., 1.)
    if law == 'heavy':
        return lognormal(-1.25**2/2, 1.25)
    if law == 'Mixture':
        return .85*lognormal(-.125-math.log(1.45), .5) + .15*lognormal(math.log(4/1.45)-.245, .7)
    if law == 'split':
        a = quad(lambda t: t**order, 0., min(1., max(0., x)))[0]
        b = quad(lambda t: t**order, 3., min(4., max(3., x)))[0]
        return .94*a + .06*b
    if law == 'Exp':
        return quad(lambda t: t**order*math.exp(-t), 0., max(0., x), epsabs=2e-12, epsrel=2e-12)[0]
    if law == 'Below':
        a = quad(lambda t: t**order*math.exp(-t), 0., min(10., max(0., x)), epsabs=2e-12, epsrel=2e-12)[0]
        b = quad(lambda t: (100+t)**order*math.exp(-t), 0., max(0., x-100), epsabs=2e-12, epsrel=2e-12)[0]
        return .99*a/(-math.expm1(-10)) + .01*b
    raise ValueError(law)


def run():
    start = time.process_time()
    rows = []
    points = np.array([-4., -1., 0., .1, 1., 3., 5., 9.999, 10., 50., 99.9, 100., 100.1, 105., 110.])
    for law in ['normal', 'heavy', 'split', 'Exp', 'Below', 'Mixture']:
        cdf, first, mu, sd = truth(law, points)
        actual = np.array([[integrate(law, x, k) for k in [0, 1]] for x in points])
        mean = integrate(law, np.inf, 1)
        variance = integrate(law, np.inf, 2) - mean*mean
        o = oracle(law)
        mass = integrate(law, o['U'], 0) - integrate(law, o['L'], 0)
        displacement = ((integrate(law, o['U'], 1)-integrate(law, o['L'], 1))/mass-mean)/math.sqrt(variance)
        cdf_error = float(np.max(abs(cdf-actual[:, 0])))
        first_error = float(np.max(abs(first-actual[:, 1])))
        mean_error = abs(mean-float(mu))
        variance_error = abs(variance-float(sd)**2)
        target = float(o['displacement']/o['sd'])
        passed = bool(cdf_error < 1e-10 and first_error < 1e-10 and mean_error < 1e-10 and variance_error < 1e-9 and abs(mass-.9) < 1e-10 and abs(displacement-target) < 1e-10)
        rows.append(dict(law=law,points=len(points),CDF_max_absolute_error=cdf_error,first_moment_max_absolute_error=first_error,mean_absolute_error=mean_error,variance_absolute_error=variance_error,oracle_mass=mass,oracle_standardized_displacement=displacement,registered_oracle_standardized_displacement=target,oracle_width=o['W'],passed=passed))
    record = dict(passed=all(r['passed'] for r in rows),rows=rows,
                  scope='independent density quadrature validates CDF, partial/population moments and stated oracle feasibility; it is not by itself a proof of global optimizer uniqueness or a new scientific dataset',
                  scoring_sources={p.name:sha(p) for p in [Path(__file__).with_name('comparison_truth.py'),Path(__file__).parents[1]/'populations.py']},
                  audit_source_sha256=sha(Path(__file__)),CPU_seconds=time.process_time()-start)
    write_json(OUT/'fixed-truth-quadrature-audit.json',record)
    charge(dict(key='fixed-truth-quadrature-audit',exit_code=0 if record['passed'] else 1,CPU_seconds=record['CPU_seconds']+1))
    print(json.dumps(record,indent=2))
    return record


if __name__ == '__main__':
    if not run()['passed']:
        raise SystemExit(1)
