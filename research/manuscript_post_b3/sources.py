"""Bounded public-source retrieval; raw data and full texts remain private."""
import concurrent.futures, datetime, hashlib, json, shutil, time, urllib.request
from pathlib import Path
from .common import ROOT, OUT, accounting, read, write, sha

URLS = {
    'hamburg-0000004.csv': 'https://sand-atlas.scigem.com/assets/sands/hamburg-0000004.csv',
    'ottawa-0000009.csv': 'https://sand-atlas.scigem.com/assets/sands/ottawa-0000009.csv',
    'hamburg-metadata.html': 'https://sand-atlas.scigem.com/sands/hamburg-0000004/',
    'ottawa-metadata.html': 'https://sand-atlas.scigem.com/sands/ottawa-0000009/',
    'sand-about.html': 'https://sand-atlas.scigem.com/about.html',
    'sand-paper.html': 'https://arxiv.org/html/2502.07235v1',
    'wang-main.html': 'https://pmc.ncbi.nlm.nih.gov/articles/PMC12944294/',
    'wang-supplement.zip': 'https://mdpi-res.com/d_attachment/pharmaceutics/pharmaceutics-18-00180/article_deploy/pharmaceutics-18-00180-s001.zip',
    'grubel-original.pdf': 'https://projecteuclid.org/journals/annals-of-statistics/volume-16/issue-2/The-Length-of-the-Shorth/10.1214/aos/1176350823.pdf',
    'bahadur-original.pdf': 'https://projecteuclid.org/journals/annals-of-mathematical-statistics/volume-27/issue-4/The-Nonexistence-of-Certain-Statistical-Procedures-in-Nonparametric-Problems/10.1214/aoms/1177728077.pdf',
    'wilks-original.pdf': 'https://projecteuclid.org/journals/annals-of-mathematical-statistics/volume-12/issue-1/Determination-of-Sample-Sizes-for-Setting-Tolerance-Limits/10.1214/aoms/1177731788.pdf',
    'robbins-original.pdf': 'https://projecteuclid.org/journals/annals-of-mathematical-statistics/volume-15/issue-2/On-Distribution-Free-Tolerance-Limits-in-Random-Sampling/10.1214/aoms/1177731286.pdf',
}

def main():
    attempt = OUT / 'sources' / str(time.time_ns())
    attempt.mkdir(parents=True)
    def fetch(item):
        name, url = item
        start = time.monotonic()
        row = dict(name=name, URL=url, UTC=datetime.datetime.now(datetime.timezone.utc).isoformat())
        try:
            req = urllib.request.Request(url, headers={'User-Agent': 'MTI academic manuscript source verification'})
            with urllib.request.urlopen(req, timeout=25) as response:
                data = response.read(30 * 1024 * 1024 + 1)
                assert len(data) <= 30 * 1024 * 1024
                row.update(HTTP_status=response.status, final_URL=response.url,
                           content_type=response.headers.get('Content-Type'))
            (attempt / name).write_bytes(data)
            row.update(status='RETRIEVED', bytes=len(data), SHA256=sha(attempt / name),
                       path=str(attempt / name), actual_PDF=data.startswith(b'%PDF'))
            if name.endswith('.pdf') and not data.startswith(b'%PDF'):
                row['status'] = 'NOT_A_PDF_NO_FULL_TEXT_CLAIM'
        except Exception as exc:
            row.update(status='UNAVAILABLE', error=type(exc).__name__ + ': ' + str(exc))
        row['wall_seconds'] = time.monotonic() - start
        return row
    with concurrent.futures.ThreadPoolExecutor(max_workers=2) as pool:
        rows = list(pool.map(fetch, URLS.items()))
    expected = {}
    for line in (ROOT / 'paper/inventory/log').read_text().splitlines():
        parts = line.split()
        if len(parts) == 2:
            expected[parts[0] + '.csv'] = parts[1]
    raw = OUT / 'raw'
    raw.mkdir(mode=0o700)
    selected = []
    for name, digest in expected.items():
        remote = next(row for row in rows if row['name'] == name)
        fresh = attempt / name
        cached = Path('/home/jaguir26/projects/interval-coverage/MTI-Jerez/scratch/inventory-recheck') / name
        if fresh.exists() and sha(fresh) == digest:
            source, mode = fresh, 'FRESH_PUBLIC_BYTES_MATCH_HISTORICAL_DIGEST'
        else:
            assert cached.is_file() and sha(cached) == digest, name
            source, mode = cached, 'VERIFIED_CACHE_FRESH_RETRIEVAL_UNAVAILABLE_OR_DIFFERENT'
        target = raw / name
        assert not target.exists()
        shutil.copyfile(source, target)
        target.chmod(0o600)
        selected.append(dict(name=name, SHA256=digest, raw_path=str(target),
                             source_path=str(source), selection=mode,
                             fresh_retrieval_status=remote['status']))
    result = dict(status='PASS', attempted_sources=rows, verified_raw=selected,
                  source_review_pending=True, private_attempt=str(attempt),
                  no_raw_or_full_text_in_Git=True)
    write(OUT / 'SOURCE_RETRIEVAL.json', result)
    print(json.dumps(result), flush=True)

if __name__ == '__main__':
    with accounting('Bounded public originals and inventory retrieval'):
        main()
