"""Portable read-only verification of the final focused payload and history."""
import subprocess
from pathlib import Path
from .common import ROOT, read, sha, git

SCOPE = 'research/manuscript_post_b3/'

def verify():
    source = read(ROOT/SCOPE/'evidence/source-inputs.json')
    baseline = source['baseline']
    subprocess.run(['git','merge-base','--is-ancestor',baseline,'HEAD'],
                   cwd=ROOT,check=True)
    modes = {line.split(None,3)[3]:line.split()[0]
             for line in git('ls-tree','-r','HEAD').splitlines()}
    protected = source['protected_files']
    for row in protected:
        assert sha(ROOT/row['path']) == row['SHA256'], row['path']
        assert modes[row['path']] == row['git_mode'], row['path']
    allowed = set(source['allowed_current_paper'])
    diff = git('diff','--name-only',baseline,'HEAD').splitlines()
    assert all(name in allowed or name.startswith(SCOPE) for name in diff), diff
    build = read(ROOT/SCOPE/'evidence/build.json')
    for name,digest in build['source_files'].items():
        assert sha(ROOT/'paper'/name) == digest, name
    for doc in build['documents']:
        assert sha(ROOT/SCOPE/'artifacts'/(doc['name']+'.pdf')) == doc['sha256']
    manifest = read(ROOT/SCOPE/'evidence/payload-manifest.json')
    for row in manifest['files']:
        assert sha(ROOT/row['path']) == row['SHA256'], row['path']
        assert modes[row['path']] == row['git_mode'], row['path']
    required = {p for p in git('ls-files',SCOPE).splitlines()
                if p != SCOPE+'evidence/payload-manifest.json'}
    required |= {p for p in diff if not p.startswith(SCOPE)}
    assert required == {r['path'] for r in manifest['files']}
    assert git('status','--porcelain') == '', 'Worktree is not clean'
    unchanged_allowed = 0
    for name in allowed:
        before = subprocess.check_output(['git','show',baseline+':'+name],cwd=ROOT)
        unchanged_allowed += before == (ROOT/name).read_bytes()
    return dict(status='PASS',commit=git('rev-parse','HEAD'),baseline=baseline,
                protected_paths=len(protected),unchanged_allowed_paths=unchanged_allowed,
                unchanged_baseline_paths=len(protected)+unchanged_allowed,
                build_source_hashes_match=True,PDF_hashes_match=True,
                payload_manifest_files=len(manifest['files']),clean=True,
                scope='Portable bytes and Git modes; original filesystem modes and external companion/seal checks in private final preservation receipt.')

if __name__ == '__main__':
    import json
    print(json.dumps(verify(),indent=2,sort_keys=True))
