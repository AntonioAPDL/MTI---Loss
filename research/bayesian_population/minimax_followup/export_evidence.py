"""Compact public evidence; no raw-bank duplication or literature redistribution."""
import json,shutil,time,subprocess,stat
from pathlib import Path
from .common import OUT,ROOT,accounting,write_json,sha,ledger

def main():
 dest=ROOT/'research/bayesian_population/evidence/minimax_followup_v1';dest.mkdir(parents=True,exist_ok=False)
 names=['baseline.json','exact-calculations.json','below-oracle.json','prior-moment-oracles.json','kernel-profile.json','retrospective-audit.json','retrospective-density-quadrature.json','below10-allocation-summary.json','below10-actual-allocation-checkpoints.csv','case-review.csv','approved-n100-failures.csv','preservation.json','visual-inspection.json','legacy-verdict.json','legacy-verdict-prerequisite-recheck.json','retrospective-complete.json','scientific-summary.png','scientific-summary.pdf']
 for name in names:shutil.copy2(OUT/name,dest/name)
 latest=sorted((OUT/'validation').glob('*/new-test-verdict.json'))[-1];verdict=json.loads(latest.read_text());assert verdict['passed'] and verdict['tests']==13
 shutil.copytree(latest.parent,dest/'validation')
 selected=OUT/'retrospective/27601905f976855dae2f';shutil.copy2(selected/'summary.json',dest/'below10-population-summary.json')
 shutil.copy2(sorted(OUT.glob('document-build-*.json'))[-1],dest/'document-build.json')
 attempts=dest/'attempt-logs';attempts.mkdir()
 for pattern in ['new-tests*.log','summary*.log','legacy*.log','calculations.log','figures.log','build-final.log']:
  for p in OUT.glob(pattern):shutil.copy2(p,attempts/p.name)
 index=[]
 for p in sorted((OUT/'retrospective').glob('*/manifest.json')):
  m=json.loads(p.read_text());index.append(dict(case=p.parent.name,manifest_sha256=sha(p),files=m['files'],metadata=m['metadata']))
 write_json(dest/'derived-bank-index.json',index)
 sources={str(p.relative_to(ROOT)):dict(sha256=sha(p),mode=stat.S_IMODE(p.stat().st_mode)) for p in sorted((ROOT/'research/bayesian_population/minimax_followup').rglob('*')) if p.is_file() and '__pycache__' not in p.parts}
 protocol=ROOT/'research/bayesian_population/MINIMAX_FOLLOWUP_PROTOCOL.md';sources[str(protocol.relative_to(ROOT))]=dict(sha256=sha(protocol),mode=stat.S_IMODE(protocol.stat().st_mode))
 write_json(dest/'source-lock.json',sources)
 r=ledger();used=sum(x['CPU_seconds'] for x in r)
 write_json(dest/'resource-prepackage.json',dict(CPU_seconds=used,CPU_hours=used/3600,cap_hours=32,includes_failed_attempts=True,administrative_reserve_seconds=600,peak_recorded_RSS_KiB=max(x.get('peak_RSS_KiB',0) for x in r),memory_note='Earlier entries measure self RSS; later entries also include child peak. This is recorded maximum, not an assertion of complete subprocess memory telemetry.',ledger_sha256=sha(OUT/'usage.jsonl'),scope='Snapshot before evidence export/package accounting; final delivery resource receipt includes the remaining work.'))
 shutil.copy2(OUT/'usage.jsonl',dest/'usage-prepackage.jsonl')
 (dest/'README.md').write_text('Compact evidence for the opt-in sharp-minimax follow-up. Raw inputs and all derived per-draw arrays stay on the server. Derived-bank-index hashes identify those arrays; below10 summary preserves its complete original-input manifest links. All case summaries/input links and historical manifest index are in the incremental private archive. Attempt logs retain initial setup/reference failures. Source-lock covers only the extension and protocol; baseline records all483 protected old tracked files. Final delivery/resource receipts are added after packaging; they are excluded from the prepackage evidence manifest to avoid self-reference.\n')
 # Public text copies use LF and trim nonsemantic line-end whitespace;
 # the original raw logs/CSV bytes remain untouched in OUT.
 for text in dest.rglob('*'):
  if text.is_file() and text.suffix in ['.csv','.log']:text.write_text('\n'.join(line.rstrip() for line in text.read_text().splitlines())+'\n')
 manifest={str(p.relative_to(dest)):dict(sha256=sha(p),mode=stat.S_IMODE(p.stat().st_mode)) for p in sorted(dest.rglob('*')) if p.is_file()}
 write_json(dest/'evidence-manifest.json',manifest)
 print(json.dumps(dict(files=len(manifest),bytes=sum(p.stat().st_size for p in dest.rglob('*') if p.is_file()),resource_hours=used/3600)),flush=True)
if __name__=='__main__':
 with accounting('compact-evidence-export-'+str(time.time_ns())):main()
