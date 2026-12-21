"""Count verified outputs and conservative all-attempt residual-risk exposure."""
import sys,json
from pathlib import Path
HERE=Path(__file__).resolve().parent
if __package__:
 from .common import OUT,ROOT as WT
else:OUT=HERE;WT=OUT/'worktree';sys.path.insert(0,str(WT))
from research.bayesian_population.stage_b3_target_oriented_evaluation.common import read,write,sha,configuration,accounting

def main():
 cfg=configuration();replay=read(OUT/'RUN_SOURCE_AND_REPLAY.json');assert replay['status']=='PASS';jobs=[];upper=0
 for p in sorted((OUT/'jobs').glob('*/*/launch.json')):
  identity=read(p);ident=p.parent.name;phase=p.parent.parent.name
  # Each normal launch can generate at most3072 stored outer states/chain;
  # exact T/selected continuations generate only1024 new states/chain.
  n=1024 if phase=='T' or phase=='sensitivity' else 3072
  count=4*n*4;upper+=count;jobs.append(dict(id=ident,phase=phase,maximum_new_population_outputs=count,launch_SHA256=sha(p)))
 assert jobs
 receipts=sorted(set(list(OUT.glob('TESTS-*.json'))+list(OUT.glob('FOCUSED*.json'))+list(OUT.glob('DERIVED_CORRECTION*TESTS*.json'))))
 # Static audit of executed 99+15+6 entry points: old Monte Carlo moment
 # reference contributes2048 full_population calls; B2R/B3 tiny checkpoint,
 # inner-stream and serial/parallel fixtures each add fewer than256. Other
 # large synthetic arrays, atom draws, conjugate rank toys and quadratures
 # are not new DP residual-risk population evaluations.65536 per recorded
 # software receipt deliberately overcounts duplicate99/114 and focused
 # receipts, while bounding each audited fixed test schedule generously.
 software_upper=65536*len(receipts)
 # Every16-state mechanism replay and first/successor recovery reuse the
 # exact same designated population coordinates (not new probability events).
 # Count them again conservatively, including T plots and repeated oracles.
 replay_upper=200000
 truth=64
 whole=upper+software_upper+replay_upper+truth
 ceiling=cfg['numerical']['output_ceiling'];risk=cfg['numerical']['family_risk'];per_order_checkpoint=risk/(ceiling*2*len(cfg['numerical']['checkpoints']))
 assert whole<ceiling and replay['stored_full_population_outputs']<=upper
 write('NUMERICAL_RISK_READBACK.json',dict(status='PASS',verified_stored_population_outputs=replay['stored_full_population_outputs'],all_launched_attempts_schedule_upper=upper,launches=jobs,software_receipts_upper_count=len(receipts),software_population_output_upper=software_upper,software_receipt_SHA256={p.name:sha(p) for p in receipts},conservative_replay_output_allowance=replay_upper,independent_scientific_truth_populations=truth,whole_exposure_upper=whole,registered_output_ceiling=ceiling,family_risk=risk,risk_per_order_checkpoint=per_order_checkpoint,union_bound_at_whole_exposure=whole*2*len(cfg['numerical']['checkpoints'])*per_order_checkpoint,scope='Conservative evaluation bound includes failures/retries, truth, repeated software receipts and exact population replays. One population moment-residual bound controls all actions/derived targets jointly; no extra risk per scalar coordinate. BB/empirical/quadrature/serial Gaussian rank references have no DP truncation event. Floating padding remains separate; no formal L2 or exact frequentist certificate.'))
 print(json.dumps(dict(status='PASS',conservative_exposure=whole,ceiling=ceiling,stored=replay['stored_full_population_outputs'])),flush=True)
if __name__=='__main__':
 with accounting('B3-all-attempts-numerical-residual-risk-readback'):main()
