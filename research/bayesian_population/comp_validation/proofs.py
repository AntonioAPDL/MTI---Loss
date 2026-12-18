"""Exact structural predicates, never inferred from a finite draw histogram."""
from fractions import Fraction
import math


def universal_zero_price(c,eta):
    if not 0<c<1 or math.isnan(eta) or eta<0:raise ValueError('valid content and standardized allowance required')
    if math.isinf(eta):return True
    cc=Fraction(float(c));ee=Fraction(float(eta))
    return ee*ee*cc>=1-cc


def deterministic_target(name,c=.9):
    if '_eta' not in name:return None
    target,value=name.rsplit('_eta',1)
    try:eta=float(value)
    except ValueError:return None
    if target in ('delta','tilt') and eta==0:return 'exact_zero_allowance_definition'
    if target=='Price' and universal_zero_price(c,eta):return 'Cauchy_covariance_content_bound'
    return None


def assess_targets(values,names,output,c=.9,**kwargs):
    from ..diagnostics import assess
    import numpy as np
    proof={name:deterministic_target(name,c) for name in names}
    ids=[i for i,name in enumerate(names) if proof[name] is None]
    result=assess(np.asarray(values)[...,ids],[names[i] for i in ids],output,**kwargs)
    failures=[]
    if 'sigma' not in names and any(proof.values()):raise ValueError('sigma trace required to audit deterministic identities')
    sigma=np.asarray(values)[...,names.index('sigma')] if 'sigma' in names else None
    for i,name in enumerate(names):
        if proof[name] is None:continue
        tol=2.1e-6*sigma if name.startswith('Price') else (1e-8 if name.startswith('tilt') else 1e-8*sigma)
        if np.any(abs(np.asarray(values)[...,i])>tol):failures.append(name)
    result['constant_numeric_failures']=failures
    result['passed']=bool(result['passed'] and not failures)
    exceptions=[dict(variable=name,mean=None,sd=None,rhat=None,ess_bulk=None,ess_tail=None,mcse_mean=None,diagnostic_status='N/A mathematically deterministic',proof_id=proof[name]) for name in names if proof[name]]
    result['variables']+=exceptions;result['deterministic_exceptions']=exceptions
    return result
