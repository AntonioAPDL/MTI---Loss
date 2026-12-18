"""Read-only protection, completed-artifact and gate-provenance audit."""
import json,resource,stat,subprocess,time
from pathlib import Path
from .worker import ROOT,OUT
from .controller import charge
from ..storage import sha,verify,write_json


def run(label='release-checks'):
    start=time.process_time();before=resource.getrusage(resource.RUSAGE_CHILDREN)
    baseline=json.loads((OUT/'baseline_files.json').read_text());bad=[]
    for r in baseline:
        p=ROOT/r['path']
        if not p.exists() or sha(p)!=r['sha256'] or stat.S_IMODE(p.stat().st_mode)!=r['mode']:bad.append(r['path'])
    frozen=subprocess.run(['sha256sum','-c','frozen.sha'],cwd=ROOT/'run16',capture_output=True,text=True)
    companions=[]
    for name,expected in [('RQR-GIBBS','150a7b7d8da2ebba61fed66674c8a044e550c33d'),('MTI-EXTENSIONS','488d072507f977362ba6c2890e02692e81df9d72')]:
        path=ROOT.parent/name;head=subprocess.check_output(['git','rev-parse','HEAD'],cwd=path,text=True).strip();status=subprocess.check_output(['git','status','--porcelain'],cwd=path,text=True)
        companions.append(dict(repository=name,head=head,expected=expected,clean=not status.strip(),passed=head==expected and not status.strip()))
    seals=[];errors=[]
    for p in sorted(OUT.rglob('manifest.json')):
        if 'isolated-build' in p.parts:continue
        try:verify(p.parent);seals.append(str(p.parent.relative_to(OUT)))
        except (RuntimeError,KeyError,ValueError) as exc:errors.append(dict(path=str(p.parent.relative_to(OUT)),error=repr(exc)))
    provenance=[]
    for p in sorted((OUT/'targets').glob('*/summary.json')):
        r=json.loads(p.read_text());j=r['job'];actual=OUT/j.get('state_directory','diagnostics')/j['state_key']/'summary.json';s=json.loads(actual.read_text())
        provenance.append(dict(target=j['key'],directory_used=j.get('state_directory','diagnostics'),actual_gate_sha256=sha(actual),actual_gate_passed=s['passed'],recorded_raw_gate_sha256=r.get('state_gate_sha256'),note='original summary field hashes raw diagnostics; job explicitly selects corrected gate directory; both preserved'))
    after=resource.getrusage(resource.RUSAGE_CHILDREN);used=time.process_time()-start+after.ru_utime+after.ru_stime-before.ru_utime-before.ru_stime
    rec=dict(protected_files=len(baseline),protected_failures=bad,frozen_manifest_passed=frozen.returncode==0,frozen_log=frozen.stdout+frozen.stderr,companions=companions,completed_manifests_verified=len(seals),manifest_errors=errors,manifest_directories=seals,target_gate_provenance=provenance,passed=not bad and frozen.returncode==0 and all(r['passed'] for r in companions) and not errors and all(r['actual_gate_passed'] for r in provenance),CPU_seconds=used)
    write_json(OUT/(label+'.json'),rec);charge(dict(key=label,exit_code=0 if rec['passed'] else 1,CPU_seconds=used+1));print(json.dumps({k:v for k,v in rec.items() if k not in ['manifest_directories','target_gate_provenance','frozen_log']},indent=2));return rec


if __name__=='__main__':
    import sys
    if not run(sys.argv[1] if len(sys.argv)>1 else 'release-checks')['passed']:raise SystemExit(1)
