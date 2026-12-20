"""Fresh protected-file, bank-object and historical-count verification."""
import gzip,json,os,platform,stat,subprocess
from pathlib import Path
from .common import OUT,OLD,ROOT,SOURCE,CONFIG,sha,write,git
from .bank_reader import Reader

def preservation():
 base=json.loads((OUT/'baseline.json').read_text())
 modes={line.split()[3]:line.split()[0] for line in git('ls-tree','-r','HEAD').splitlines()}
 for r in base['files']:
  p=ROOT/r['path']
  if sha(p)!=r['sha256'] or stat.S_IMODE(p.stat().st_mode)!=r['mode'] or modes[r['path']]!=r['git_mode']:raise AssertionError(r['path'])
 changes=git('diff','--name-only',CONFIG['baseline']).splitlines()+git('ls-files','--others','--exclude-standard').splitlines()
 assert all(p.startswith(('research/bayesian_population/stage_b1r_prior_refinement/','research/bayesian_population/evidence/stage_b1r_prior_refinement_v1/')) for p in changes)
 refs={}
 for name,expected in [('research/mti-stage-a-manuscript','48edff70b50637a82ff73f46a68a5a8d531d950f'),('research/mti-stage-b1-prior-qualification',CONFIG['baseline']),('research/mti-dpm-target-qualification','483f1618509105e35fdb3b92d514c3f7f52d9b3b')]:
  refs[name]=git('rev-parse','refs/heads/'+name);assert refs[name]==expected
 repos=Path('/home/jaguir26/projects/interval-coverage/MTI-Jerez/repos')
 companions={}
 for name,expected in [('RQR-GIBBS','150a7b7d8da2ebba61fed66674c8a044e550c33d'),('MTI-EXTENSIONS','488d072507f977362ba6c2890e02692e81df9d72')]:
  p=repos/name;assert git('rev-parse','HEAD',cwd=p)==expected and not git('status','--porcelain',cwd=p)
  companions[name]=expected
 for p in [repos/'MTI-STAGE16',OLD/'worktree',OLD/'final-main']:
  assert not git('status','--porcelain',cwd=p)
 return dict(status='PASS',protected_files=len(base['files']),all_bytes_filesystem_and_Git_modes=True,protected_refs=refs,companions=companions,
   inherited='Historical archive/raw/member-mode checks are inherited explicitly; no 16-GiB bulk archive rehash here')

def main():
 import numpy,scipy,mpmath
 intact=preservation();reader=Reader();ks={};unresolved=[]
 for row in reader.rows:
  c,w,t,v=reader.original(row['id']);ks[str(c['K'])]=ks.get(str(c['K']),0)+1
  if row['functional_selected'] and row['functional_status']!='REFINED_APPROXIMATION':unresolved.append(row['id'])
 ev=ROOT/'research/bayesian_population/evidence/stage_b1_prior_qualification_v1'
 for rel,h in json.loads((ev/'manifest.json').read_text())['files'].items():assert sha(ev/rel)==h
 banks=json.loads(gzip.decompress((ev/'banks.json.gz').read_bytes()))
 historical=dict(N_prior=banks['N_prior'],N_timing=banks['N_prior_timing'],N_functional=banks['N_functionals'],
  approximate=sum(b['N_functional_approximate'] for b in banks['banks']),width_gap=sum(b['N_functional_value_precision_met'] for b in banks['banks']),
  formal_certificates=sum(b['N_formal_certificates'] for b in banks['banks']),
  unresolved_mean_precision=sum(not x['precision_met'] for b in banks['banks'] for x in b['mean_checks']),
  unresolved_IDs=unresolved,original_CPU_seconds=json.loads((OLD/'FINAL_REMOTE_READBACK.json').read_text())['resources']['charged_CPU_seconds'])
 assert historical['N_prior']==6144 and historical['N_functional']==768 and historical['approximate']==764 and historical['width_gap']==14 and historical['unresolved_mean_precision']==60
 records=dict(status='PASS',historical=historical,K_counts=ks,actual_original_record_checkpoint_array_hashes_verified=6144,
  old_config_sha256=sha(OLD/'worktree/research/bayesian_population/stage_b1_prior_qualification/config.json'),preservation=intact,
  source_commit=git('rev-parse','HEAD'),registration_sha256=sha(SOURCE/'config.json'))
 write('INPUT_AUDIT.json',records)
 env=dict(host=platform.node(),platform=platform.platform(),Python=platform.python_version(),numpy=numpy.__version__,scipy=scipy.__version__,mpmath=mpmath.__version__,
  interpreter=__import__('sys').executable,threads={k:os.environ.get(k) for k in ['OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS']},
  scheduler_tools={c:__import__('shutil').which(c) for c in ['squeue','qstat']},system_changes=False)
 write('ENVIRONMENT.json',env);print(json.dumps(records),flush=True)
