"""New baseline and complete historical seals; stream large archive hashes."""
import json,hashlib
from .common import OUT,ROOT,WORK,accounting,write_json,sha

def stream_sha(path):
 h=hashlib.sha256()
 with path.open('rb') as f:
  for b in iter(lambda:f.read(8*1024*1024),b''):h.update(b)
 return h.hexdigest()
if __name__=='__main__':
 with accounting('complete-integrity-and-prior-archive-check'):
  # Reuse the completed checker, redirecting only its new receipt destination.
  # It verifies every protected byte/mode and all 62,920 old manifests/payloads.
  from ..minimax_followup import preservation as old
  old.OUT=OUT;old.main()
  previous=WORK/'minimax_followup_v1'
  orig=json.loads((previous/'baseline.json').read_text());now=json.loads((OUT/'baseline.json').read_text())
  oldmap={r['path']:r for r in orig['files']};newmap={r['path']:r for r in now['files']}
  assert len(oldmap)==483 and all(newmap[k]==v for k,v in oldmap.items())
  receipts=[]
  for path,expected in [(WORK/'archives/mti-extended-dpm-v1-20261217.tar.gz','6bc3c858dfa8fd2aa0cb0d4adfa589a098a9c7310872af38f2cfbb5da529439f'),(previous/'mti-sharp-minimax-v1-20261218.tar.gz','dbf54c60925695f581b8c3a9677b8205e272c5e9c06686fe038281cfb20ccb14')]:
   actual=stream_sha(path);assert actual==expected
   receipts.append(dict(path=str(path),bytes=path.stat().st_size,sha256=actual,verified=True))
  prior=json.loads((previous/'preservation.json').read_text());current=json.loads((OUT/'preservation.json').read_text())
  assert prior['historical_manifest_index_sha256']==current['historical_manifest_index_sha256']
  write_json(OUT/'prior-archive-check.json',dict(status='PASS',historical483_subset_passed=True,archives=receipts,incremental_receipt_sha256=sha(previous/'delivery-receipt.json'),historical_index_equal=True,scope='Archive bytes rehashed against previously verified member/hash/mode/offline-recovery receipts; old archives are not recopied. Current 62,920 historical manifests and 210,834 payloads separately fully rechecked.'))
