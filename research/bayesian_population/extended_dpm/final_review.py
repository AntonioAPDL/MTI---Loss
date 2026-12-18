"""Descriptive review of the sealed v1 panel; no fitting or new observations."""
import csv
import json
import statistics
import time
from collections import Counter
from datetime import datetime
from zoneinfo import ZoneInfo

from .worker import OUT
from .controller import charge
from ..storage import sha, write_json


def number(value):
    return 1.0 if value == 'True' else 0.0 if value == 'False' else float(value)


def run():
    start = time.process_time()
    report = OUT / 'report'
    cases = list(csv.DictReader((report / 'scientific_cases.csv').open()))
    cells = list(csv.DictReader((report / 'scientific_cells.csv').open()))
    assert len(cases) == 192 * 7
    assert len({r['case'] for r in cases}) == 192
    assert len({(r['case'], r['model']) for r in cases}) == 192 * 7
    summaries = []
    failures = []
    strata = []
    for law in ['normal', 'heavy', 'split', 'Exp', 'Below', 'Mixture']:
        for n in [500, 100]:
            group = [r for r in cases if r['law'] == law and int(r['n']) == n]
            by_model = {}
            for model in ['DPM', 'BB', 'DP', 'Strict', 'Dense', 'Range', 'Trim1']:
                rows = [r for r in group if r['model'] == model]
                assert len(rows) == 16
                available = [r for r in rows if number(r['available'])]
                by_model[model] = dict(
                    cases=16, available=len(available),
                    joint_successes=sum(number(r['joint_success']) for r in available),
                    mean_width=statistics.mean(number(r['normalized_width']) for r in available) if available else None)
                if model != 'DPM':
                    continue
                approved = [r for r in rows if number(r['posterior_approved'])]
                backup = [r for r in rows if not number(r['posterior_approved'])]
                by_model[model].update(
                    approvals=len(approved), backups=len(backup),
                    approved_joint_successes=sum(number(r['joint_success']) for r in approved),
                    backup_joint_successes=sum(number(r['joint_success']) for r in backup),
                    functional_available=sum(number(r['functional_available']) for r in rows),
                    full_functional_qualified=sum(number(r['functional_qualified']) for r in rows),
                    status_counts=dict(Counter(r['status'] for r in rows)))
                for row in rows:
                    if number(row['joint_success']) != 1:
                        failures.append({k: row[k] for k in [
                            'case', 'law', 'n', 'index', 'latent_count', 'status',
                            'posterior_approved', 'true_content',
                            'true_standardized_displacement', 'normalized_width']})
            for model, summary in by_model.items():
                source = next(r for r in cells if r['law'] == law and int(r['n']) == n and r['model'] == model)
                assert int(source['available']) == summary['available']
                if summary['available']:
                    assert abs(number(source['joint_success']) - summary['joint_successes'] / summary['available']) < 1e-12
                    assert abs(number(source['normalized_width_mean']) - summary['mean_width']) < 1e-12
            summaries.append(dict(law=law, n=n, models=by_model))
    for count in sorted({int(r['latent_count']) for r in cases if r['law'] == 'Below' and r['n'] == '100'}):
        for model in ['DPM', 'BB', 'DP', 'Range', 'Trim1']:
            group = [r for r in cases if r['law'] == 'Below' and r['n'] == '100' and r['model'] == model and int(r['latent_count']) == count]
            strata.append(dict(remote_count=count, model=model, cases=len(group),
                               joint_successes=sum(number(r['joint_success']) for r in group)))
    costs = list(csv.DictReader((report / 'scientific_case_full_costs.csv').open()))
    values = [number(r['whole_case_charged_CPU_seconds']) for r in costs]
    receipt = dict(
        schema='mti-edpm-final-descriptive-review/1',
        cases=192, cells=12, replications_per_cell=16, simulation_runs_remaining=0,
        scope='All cases and backups; exploratory, pointwise, marginal over registered random scale and sampling. No tuning, new observations, fits, stochastic experiments or causal attribution.',
        report_sources={p.name: sha(p) for p in [report / 'scientific_cases.csv', report / 'scientific_cells.csv', report / 'scientific_case_full_costs.csv']},
        table_consistency_passed=True, cells_reviewed=summaries,
        DPM_joint_failures=failures,
        Below100_exact_count_strata_post_hoc=strata,
        whole_research_case_cost=dict(cases=len(values), CPU_hours=sum(values) / 3600,
                                     median_CPU_seconds=statistics.median(values),
                                     minimum_CPU_seconds=min(values), maximum_CPU_seconds=max(values),
                                     scope='Includes attempted functional extraction, common overhead and conservative interruption charges; not decision-only deployment latency.'),
        study_seal_Boston=datetime.fromtimestamp((OUT / 'scientific/manifest.json').stat().st_mtime, ZoneInfo('America/New_York')).isoformat(),
        CPU_seconds=time.process_time() - start)
    write_json(OUT / 'final-descriptive-review.json', receipt)
    charge(dict(key='final-descriptive-review', exit_code=0, CPU_seconds=receipt['CPU_seconds'] + 1))
    print(json.dumps({k: v for k, v in receipt.items() if k not in ['cells_reviewed', 'DPM_joint_failures', 'Below100_exact_count_strata_post_hoc']}, indent=2))
    return receipt


if __name__ == '__main__':
    run()
