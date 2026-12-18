"""Recompute a registered prior prefix by ID; no new independent population."""
import argparse,json,time
from pathlib import Path
import numpy as np
from .common import OUT,write,sha,require_allocation,accounting
from .population import Prefix
from .study import record_path

def main(argv=None):
 ap=argparse.ArgumentParser(description=__doc__);ap.add_argument('--domain',choices=['real','positive'],required=True)
 ap.add_argument('--prior',choices=['analytical-A','original','fixed'],required=True);ap.add_argument('--bank',type=int,choices=[0,1],required=True);ap.add_argument('--replicate',type=int,required=True)
 a=ap.parse_args(argv)
 if a.replicate not in range(512):ap.error('replicate must be 0..511')
 require_allocation();r=json.loads(record_path(a.domain,a.prior,a.bank,a.replicate).read_text())
 if not r.get('prefix_checkpoint'):raise RuntimeError('failed case has no complete prefix; use retained seed/failure record')
 cp=Path(r['prefix_checkpoint']);checkpoint=json.loads(cp.read_text())
 p=Prefix(a.domain,a.prior,a.bank,a.replicate).extend(checkpoint['K'])
 if sha(cp)!=r['prefix_checkpoint_sha256'] or sha(checkpoint['arrays'])!=checkpoint['array_sha256']:raise RuntimeError('corrupt registered checkpoint')
 with np.load(checkpoint['arrays'],allow_pickle=False) as old:
  assert np.array_equal(p.w,old['w']) and np.array_equal(p.theta,old['theta']) and np.array_equal(p.v,old['v'])
 assert p.g==checkpoint['g'] and p.log_residual==checkpoint['log_residual']
 result=dict(status='PASS',id=r['id'],K=len(p.w),bitwise_prefix_replay=True,N_new_independent_prior_populations=0,registered_record_sha256=sha(record_path(a.domain,a.prior,a.bank,a.replicate)))
 write('replay/'+str(time.time_ns())+'.json',result);print(json.dumps(result),flush=True)

if __name__=='__main__':
 with accounting('B1-exact-prefix-replay'):main()
