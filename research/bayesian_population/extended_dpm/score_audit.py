"""Read-only policy-score verification by independent density quadrature.

No sampler, optimizer or analytic truth/scoring function is called here.
The fixed-law density integrator is separately checked in truth_audit.py.
"""
from fractions import Fraction
from functools import lru_cache
from pathlib import Path
import json
import math
import time

from .worker import OUT
from .truth_audit import integrate
from ..storage import sha, write_json


def run(registrations=None, rows=None, label='policy-score-quadrature-audit'):
    start = time.process_time()
    study = OUT / 'scientific'
    if registrations is None:
        registrations = json.loads((study / 'completed-registration.json').read_text())
    if rows is None:
        rows = json.loads((study / 'rows.json').read_text())
    scores = {(r['case'], r['model']): r for r in rows}
    errors = []
    checks = []

    @lru_cache(None)
    def moment(law, endpoint, order):
        return integrate(law, endpoint, order)

    @lru_cache(None)
    def population(law):
        mean = moment(law, math.inf, 1)
        return mean, math.sqrt(moment(law, math.inf, 2) - mean * mean)

    for item in registrations:
        case, law = item['case'], item['law']
        directory = study / 'cases' / case
        multiplier = float(item['metadata']['multiplier'])
        prediction = json.loads((directory / 'prediction/prediction.json').read_text())
        references = json.loads((directory / 'reference-prediction.json').read_text())
        actions = {m['model']: [(m['interval'][0], m['interval'][1], Fraction(1))]
                   for m in prediction['models'] if m.get('interval') is not None}
        for reference in references['actions']:
            name, lower, upper, weight = reference[:4]
            actions.setdefault(name, []).append((lower, upper, Fraction(float(weight))))
        mean, sd = population(law)
        for model, choices in actions.items():
            expected = dict(normalized_width=0., content_success=Fraction(0),
                            mean_success=Fraction(0), joint_success=Fraction(0))
            total = sum(weight for lower, upper, weight in choices)
            if total <= 0 or any(weight < 0 for lower, upper, weight in choices):
                raise ArithmeticError('nonpositive policy weight or normalization')
            for lower, upper, weight in choices:
                left, right = float(lower) / multiplier, float(upper) / multiplier
                mass = moment(law, right, 0) - moment(law, left, 0)
                first = moment(law, right, 1) - moment(law, left, 1)
                displacement = (first / mass - mean) / sd if mass > 0 else math.inf
                good_content = mass >= .9
                good_mean = mass > 0 and abs(displacement) <= .1
                expected['normalized_width'] += float(weight / total) * (right - left) / sd
                expected['content_success'] += weight * int(good_content)
                expected['mean_success'] += weight * int(good_mean)
                expected['joint_success'] += weight * int(good_content and good_mean)
                if model in {'DPM', 'BB', 'DP'}:
                    expected.update(true_content=mass, true_standardized_displacement=displacement)
            for field in ['content_success', 'mean_success', 'joint_success']:
                expected[field] = float(expected[field] / total)
            score = scores[(case, model)]
            differences = {field: abs(float(score[field]) - value) for field, value in expected.items()}
            # Probability classifications must agree exactly. Numerical moments
            # and standardized widths have an independent 1e-9 tolerance.
            passed = all(difference <= (0. if field.endswith('success') else 1e-9)
                         for field, difference in differences.items())
            record = dict(case=case, law=law, n=item['n'], model=model,
                          represented_actions=len(choices), differences=differences, passed=passed)
            checks.append(record)
            if not passed:
                errors.append(dict(record, stored={field: score[field] for field in expected},
                                   independently_integrated=expected))
        expected_available = {r['model'] for r in rows if r['case'] == case and r['available']}
        if set(actions) != expected_available:
            errors.append(dict(case=case, error='available score/action sets differ'))
    record = dict(passed=not errors, cases=len(registrations), policy_scores=len(checks),
                  represented_actions=sum(r['represented_actions'] for r in checks),
                  maximum_numerical_difference=max((d for r in checks for d in r['differences'].values()), default=0.),
                  errors=errors, checks=checks,
                  quadrature_source_sha256=sha(Path(__file__).with_name('truth_audit.py')),
                  audit_source_sha256=sha(Path(__file__)), CPU_seconds=time.process_time()-start,
                  scope='independent fixed-law density quadrature at actual sealed policy endpoints; exact represented randomization weights; no new observations, fits, gates, optimization or calibration claim')
    write_json(OUT / (label + '.json'), record)
    return {k: v for k, v in record.items() if k != 'checks'} | dict(receipt_sha256=sha(OUT / (label + '.json')))


if __name__ == '__main__':
    from .controller import charge
    result = run()
    charge(dict(key='policy-score-quadrature-audit', exit_code=0 if result['passed'] else 1,
                CPU_seconds=result['CPU_seconds']+1))
    print(json.dumps(result, indent=2))
    if not result['passed']:
        raise SystemExit(1)
