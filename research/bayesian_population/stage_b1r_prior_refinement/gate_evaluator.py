"""Fail-closed separation of integrity, generic science and application scope."""
def recommendation(gates):
 by={}
 for row in gates:by.setdefault(row['gate'],[]).append(row)
 if any(r['status']!='PASS' for key in ['R0','R1'] for r in by.get(key,[dict(status='NOT RUN')])):
  return dict(decision='STOP_AFFECTED_WORK',practical_prior=False,generic_B2=False,reason='Integrity/mathematical prerequisite absent or failed')
 application=bool(by.get('R2b')) and all(r['status']=='PASS' for r in by['R2b'])
 generic=bool(by.get('R2a')) and all(r['status']=='PASS' for r in by['R2a'])
 qualified_fixed=[r['target'] for r in by.get('R4a',[]) if r['status']=='PASS']
 analytical=sorted({r['target'] for r in by.get('R3',[]) if r['status']=='PASS' and r.get('method')=='analytic' and not r['target'].endswith('moment 4')})
 possible=generic and bool(qualified_fixed) and bool(analytical)
 return dict(decision='PROPOSE_RESTRICTED_GENERIC_B2_ONLY' if possible else 'DEFER_DPM',
  practical_prior=application,generic_B2=possible,qualified_fixed_targets=qualified_fixed,qualified_analytical_targets=analytical,
  optimized_posterior_comparison=False,optimizer_UQ=False,automatic_jobs=False,posterior_fits_this_stage=0,
  reason='Generic prior/analytic moments/fixed-action numerics can motivate a separate targeted inference diagnosis; application evidence and posterior qualification remain separate' if possible else 'No qualified useful subset yet')
