"""Reconstruct independent centered location streams without generating new IDs."""
import math,json
import numpy as np
from .common import OUT,write,accounting,git,sha
from .bank_reader import Reader
from ..stage_b1_prior_qualification.common import seed_words
from ..stage_b1_prior_qualification.prior import specification

def main():
 reader=Reader();worst=0.;normalized=0.;records=[]
 for row in reader.rows:
  ident=row['id'];pop=reader.load(ident,32);p=specification(ident[1],ident[0])
  rng=np.random.Generator(np.random.PCG64(np.random.SeedSequence(seed_words(*ident,'location'))))
  independent=np.sqrt(pop.v/p.mean_precision)*rng.normal(size=32)
  if not np.array_equal(pop.theta,pop.g+independent):raise ArithmeticError(('independent centered-stream replay mismatch',ident))
  error=float(np.max(abs((pop.theta-pop.g)-independent)))
  d=pop.centered()
  w2=error if ident[0]=='real' else math.expm1(error)*math.sqrt(d.sigma*d.sigma+d.mu*d.mu)
  normalized_error=w2/d.sigma
  records.append(dict(id=ident,max_centering_roundoff=error,relative_W2_coupling_bound=normalized_error))
  worst=max(worst,error);normalized=max(normalized,normalized_error)
 if normalized>1e-8:raise ArithmeticError('centered replay arithmetic exceeds registered ordinary oracle tolerance')
 write('CENTERING_AUDIT.json',dict(status='PASS',N_existing_population_streams_replayed=6144,N_new_independent_populations=0,
  original_theta_arrays_bitwise_reproduced=True,max_centering_roundoff=worst,max_relative_W2_roundoff_bound=normalized,
  source_commit=git('rev-parse','HEAD'),source_sha256=sha(__file__),method='Reconstruct separate frozen location RNG at deterministic K32, without global center; compare stored theta exactly before subtracting g',
  scope='Exact factorization is mathematical; stored subtraction is L1 floating approximation. Roundoff bounds do not supply formal transcendental certification.',
  records=records))
 print(json.dumps(dict(status='PASS',N=6144,max_centering_roundoff=worst,max_relative_W2_roundoff_bound=normalized)),flush=True)
if __name__=='__main__':
 with accounting('B1R-independent-centered-stream-rounding-audit'):main()
