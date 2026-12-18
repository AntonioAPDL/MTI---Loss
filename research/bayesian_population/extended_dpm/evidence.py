"""Copy only reviewed compact evidence; raw arrays and host process logs stay external."""
import json
import shutil
import subprocess
from .worker import OUT, ROOT
from .comparison import validate_sources
from .comparison_fit import sources
from ..storage import sha, verify, write_json


def run():
    verify(OUT / 'scientific')
    verify(OUT / 'report')
    lock = json.loads((OUT / 'scientific/comparison-lock.json').read_text())
    validate_sources(lock)
    software = json.loads((OUT / 'software-validation-verdict.json').read_text())
    protection = json.loads((OUT / 'release-checks.json').read_text())
    if not software['software_checks_passed'] or software['fitter_sources'] != sources():
        raise RuntimeError('required software gate failed or its fitter sources changed')
    if not protection['passed']:
        raise RuntimeError('protection/artifact verification has not passed')
    if not json.loads((OUT / 'fixed-truth-quadrature-audit.json').read_text())['passed']:
        raise RuntimeError('independent fixed-law scoring audit failed')
    dest = ROOT / 'research/bayesian_population/evidence/extended_dpm_v1'
    if dest.exists():
        raise RuntimeError('compact evidence already exists; inspect rather than overwrite')
    selected = {}
    for p in sorted((OUT / 'report').rglob('*')):
        if p.is_file() and p.suffix in {'.csv', '.json', '.pdf', '.png'}:
            selected['report/' + str(p.relative_to(OUT / 'report'))] = p
    for name in [
        'software-validation-verdict.json', 'runtime-lock.json',
        'historical_archive_check.json', 'attempt1-accounting.json',
        'attempt2-prefix-parity.json', 'engineering-transition-count-audit.json',
        'fixed-population-numerical-audit.json', 'functional-boundary-audit.json',
        'fixed-truth-quadrature-audit.json',
        'policy-score-quadrature-audit.json',
        'fixed-truth-quadrature-audit.log', 'fixed-truth-quadrature-audit-rechecked.log',
        'allocation-failure-audit.json', 'confirmation-feasibility.json',
        'final-descriptive-review.json', 'final-descriptive-review.log',
        'planning-paired-variances.csv', 'release-checks.json',
        'final-complete-tests.log', 'guarded-build/summary.json',
        'verification/summary.json', 'verification/ubsan-build.log',
        'scientific/comparison-lock.json', 'scientific/resource-forecast.json',
        'scientific/summary.json', 'scientific/completed-registration.json',
        'scientific-figure-inspection.json', 'engineering-figure-inspection.json',
    ]:
        p = OUT / name
        if not p.is_file():
            raise RuntimeError('required reviewed evidence is missing: ' + name)
        selected[name] = p
    for p in sorted((OUT / 'scientific').glob('*STOP.json')):
        selected['scientific/' + p.name] = p
    if (OUT / 'controller-scan-recovery/plan.json').exists():
        for name in ['plan.json','prepared.json','operational-tests.json','resume-receipt.json','resume-invocations.json']:
            selected['controller-scan-recovery/' + name] = OUT / 'controller-scan-recovery' / name
        selected['controller-operational-recovery-tests.log'] = OUT / 'controller-operational-recovery-tests.log'
    for name in ['original', 'cv1', 'pv2', 'oracles']:
        selected['verification/' + name + '.log'] = OUT / 'verification' / (name + '.log')
    dest.mkdir(parents=True)
    records = {}
    for name, p in selected.items():
        q = dest / name
        q.parent.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(p, q)
        digest = sha(p)
        if sha(q) != digest:
            raise RuntimeError('evidence copy differs: ' + name)
        records[name] = dict(sha256=digest, bytes=q.stat().st_size,
                             raw_relative_path=str(p.relative_to(OUT)))
    readme = """# Extended DPM v1: compact evidence

Read ../../EXTENDED_DPM_EXECUTIVE_REPORT.md and the technical report for the verdict.
All registered cases and backups remain in the decision-policy denominator.
Original functional flags are preserved; the boundary-noise sidecar gives zero
interpreted full-functional engineering passes. Functional summaries are descriptive.
Pointwise R16 reliability intervals do not establish calibration or superiority.

report/resources.csv and report/decision.json are pre-packaging snapshots.
delivery/ contains the later verified archive and final-resource receipts; it is
necessarily outside the archive whose hash it reports. Its source commit and the
later public release commit are different, intentionally recorded identities.
The initial manifest below covers copied evidence, not its own hash or later
delivery receipts. Full raw evidence, failed attempts and reproducible source
history are in the external archive identified by delivery/archive-receipt.json.
Raw parameter arrays, binaries, host process listings and unrelated files are
excluded from this public compact export.
The monitoring-race interruption and same-seed checkpoint recovery are recorded
in controller-scan-recovery/. Final resource accounting retains conservative
interrupted-prefix charges. The original study summary reports continuation wall
time; final-resource.json also records total elapsed time including recovery.
"""
    (dest / 'README.md').write_text(readme)
    records['README.md'] = dict(sha256=sha(dest / 'README.md'),
                                bytes=(dest / 'README.md').stat().st_size)
    record = dict(schema='mti-edpm-compact-evidence/1', files=records,
                  scientific_source_commit=lock['source_commit'],
                  copying_source_commit=subprocess.check_output(
                      ['git', 'rev-parse', 'HEAD'], cwd=ROOT, text=True).strip(),
                  scope='reviewed compact evidence; full arrays/failed working files remain in the verified external archive')
    write_json(dest / 'MANIFEST.json', record)
    print(json.dumps(dict(files=len(records), bytes=sum(r['bytes'] for r in records.values()),
                          destination=str(dest)), indent=2))
    return dest


if __name__ == '__main__':
    run()
