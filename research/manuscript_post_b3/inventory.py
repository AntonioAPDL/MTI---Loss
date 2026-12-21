"""Reuse exact whole-grain checks against freshly verified original CSV bytes."""
import csv, json, os, shutil, subprocess, sys
from pathlib import Path
import numpy as np
import pandas as pd
from .common import ROOT, OUT, accounting, read, write, sha

def main():
    retrieved = read(OUT / 'SOURCE_RETRIEVAL.json')
    check = OUT / 'inventory_recheck'
    check.mkdir()
    for name in ['recheck.py', 'grain_sensitivity.csv']:
        shutil.copy2(ROOT / 'paper/inventory' / name, check / name)
    for row in retrieved['verified_raw']:
        assert sha(row['raw_path']) == row['SHA256']
        shutil.copy2(row['raw_path'], check / row['name'])
    shutil.copy2(ROOT / 'paper/inventory/log', check / 'log')
    commands = [
        ('whole-grain-grid', [sys.executable, str(check / 'recheck.py')]),
        ('raw-display-crosswalk', [sys.executable, str(ROOT / 'paper/revision/verify_and_build.py'),
                                   '--raw-dir', str(OUT / 'raw'), '--output', str(OUT / 'raw-displays')])]
    receipts = []
    for name, command in commands:
        log = OUT / (name + '.log')
        with log.open('x') as stream:
            subprocess.run(command, cwd=ROOT, stdout=stream, stderr=subprocess.STDOUT,
                           check=True, timeout=1200)
        receipts.append(dict(name=name, command=command, log=str(log), log_SHA256=sha(log), status='PASS'))
    equal = []
    for path in sorted((OUT / 'raw-displays').glob('*.tex')):
        assert path.read_bytes() == (ROOT / 'paper/revision' / path.name).read_bytes(), path.name
        equal.append(path.name)
    with (OUT / 'raw-displays/claims.csv').open(newline='') as stream:
        claims = list(csv.DictReader(stream))
    with (ROOT / 'paper/revision/claims.csv').open(newline='') as stream:
        baseline = list(csv.DictReader(stream))
    assert len(claims) == len(baseline) == 1304
    for a, b in zip(claims, baseline):
        assert a['claim'] == b['claim'] and a['source'] == b['source']
        assert np.isclose(float(a['value']), float(b['value']), atol=1e-8, rtol=1e-10)
        assert a['display'] == b['display'], a['claim']
    table = pd.read_csv(OUT / 'raw-displays/inventory_audit.csv')
    grid = pd.read_csv(check / 'results.csv')
    assert len(table) == 4 and len(grid) == 24
    metrics = []
    for row in retrieved['verified_raw']:
        frame = pd.read_csv(row['raw_path'])
        v = frame.iloc[:, 1].to_numpy(dtype=np.longdouble)
        x = frame.iloc[:, 2].to_numpy(dtype=np.longdouble)
        assert np.all(v > 0) and np.all(x > 0)
        for measure, weights in [('number', np.ones_like(v)), ('volume', v)]:
            weights = weights / weights.sum()
            mean = x @ weights
            sd = np.sqrt(((x - mean)**2) @ weights)
            metrics.append(dict(lot=Path(row['name']).stem, measure=measure, grains=len(x),
                                distinct_diameters=len(np.unique(x)), mean=float(mean), SD=float(sd),
                                total_volume_mm3=float(v.sum() / 1e9),
                                maximum_diameter_formula_error_um=float(np.max(np.abs(np.cbrt(6*v/np.pi)-x)))))
    for lot in ['hamburg-0000004', 'ottawa-0000009']:
        q = grid[(grid.lot == lot) & (grid.measure == 'volume')]
        free = table[(table.lot == lot) & (table.measure == 'volume')].iloc[0].free_width
        assert abs(q[q.allowance == 25].iloc[0].width - free) < 1e-8
    write(OUT / 'INVENTORY_REPRODUCTION.json', dict(status='PASS', commands=receipts,
          original_byte_hashes_verified=retrieved['verified_raw'], exact_primary_rows=table.to_dict(orient='records'),
          existing_allowance_grid_rows=24, existing_grid_allowances=[1,5,10,25,50,2000],
          primary_content=.8, five_TeX_tables_bytes_equal=equal, numerical_claim_rows=1304,
          claim_displays_and_sources_unchanged=True, full_inventory_metrics=metrics,
          Hamburg_and_Ottawa_volume_penalty_zero_at_25=True,
          scope='Fresh original bytes and deterministic existing solver/reference; entire144-row historical grid not rerun. New claim is24 c=.8 rows plus four free/constrained primary comparisons. Raw data stay private.'))
    print('PASS: original bytes,24 whole-grain grid rows,4 primary rows,1304 claim displays,5 table bytes', flush=True)

if __name__ == '__main__':
    with accounting('Raw inventory whole-grain and display reproduction'):
        main()
