"""Separate deterministic-review accounting; historical studies stay read only."""
import contextlib, datetime, fcntl, hashlib, json, os, resource, subprocess, time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
OUT = Path(os.environ.get('MTI_POST_B3_WORK', '/data/muscat_data/jaguir26/mti_bayesian_population_runs/manuscript_post_b3_20261221'))
CAP = 8 * 3600
RESERVE = 3600

def sha(path):
    h = hashlib.sha256()
    with Path(path).open('rb') as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b''):
            h.update(block)
    return h.hexdigest()

def read(path):
    return json.loads(Path(path).read_text())

def write(path, value):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open('x') as stream:
        json.dump(value, stream, indent=2, sort_keys=True, allow_nan=False)
        stream.write('\n')

def git(*args, cwd=ROOT):
    return subprocess.check_output(['git', *args], cwd=cwd, text=True).strip()

def ledger():
    path = OUT / 'usage.jsonl'
    return [json.loads(line) for line in path.read_text().splitlines()] if path.exists() else []

def charged():
    return sum(row['CPU_seconds'] for row in ledger())

def charge(label, seconds, **details):
    with (OUT / 'ledger.lock').open('a') as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        assert 0 <= seconds and charged() + seconds < CAP
        with (OUT / 'usage.jsonl').open('a') as stream:
            stream.write(json.dumps(dict(label=label, CPU_seconds=seconds,
                UTC=datetime.datetime.now(datetime.timezone.utc).isoformat(), **details)) + '\n')

@contextlib.contextmanager
def accounting(label, delivery=False):
    for key in ['OPENBLAS_NUM_THREADS', 'OMP_NUM_THREADS', 'MKL_NUM_THREADS', 'NUMEXPR_NUM_THREADS']:
        assert os.environ.get(key) == '1', key
    OUT.mkdir(parents=True, exist_ok=True, mode=0o700)
    assert charged() < CAP - (0 if delivery else RESERVE)
    before = resource.getrusage(resource.RUSAGE_CHILDREN)
    start, wall, failed = time.process_time(), time.monotonic(), False
    try:
        yield
    except BaseException:
        failed = True
        raise
    finally:
        after = resource.getrusage(resource.RUSAGE_CHILDREN)
        seconds = time.process_time() - start + after.ru_utime + after.ru_stime - before.ru_utime - before.ru_stime
        charge(label + '-' + str(time.time_ns()), seconds, failed=failed,
               wall_seconds=time.monotonic() - wall,
               peak_RSS_KiB=max(after.ru_maxrss, resource.getrusage(resource.RUSAGE_SELF).ru_maxrss))

def preservation():
    import stat
    baseline = read(OUT / 'baseline.json')
    allowed = set(baseline['allowed_current_paper'])
    modes = {line.split(None, 3)[3]: line.split()[0]
             for line in git('ls-tree', '-r', 'HEAD').splitlines()}
    kept, changed = [], []
    for row in baseline['files']:
        path = ROOT / row['path']
        equal = sha(path) == row['SHA256'] and stat.S_IMODE(path.stat().st_mode) == row['mode'] and modes[row['path']] == row['git_mode']
        if row['path'] not in allowed:
            assert equal, row['path']
            kept.append(row['path'])
        elif not equal:
            changed.append(row['path'])
    for path, digest in read(OUT / 'FROZEN_B3_RECEIPTS.json').items():
        assert sha(path) == digest, path
    companions = read(OUT / 'COMPANION_BASELINE.json')
    for row in companions.values():
        assert git('rev-parse', 'HEAD', cwd=row['path']) == row['HEAD']
        assert git('status', '--porcelain', cwd=row['path']) == row['status']
    changes = git('diff', '--name-only', baseline['commit']).splitlines()
    changes += git('ls-files', '--others', '--exclude-standard').splitlines()
    assert all(path in allowed or path.startswith('research/manuscript_post_b3/') for path in changes), changes
    return dict(status='PASS', baseline_paths=len(baseline['files']),
                immutable_paths=len(kept), changed_allowed_paper=changed,
                frozen_B3_receipts_unchanged=True, companions_unchanged=True)
