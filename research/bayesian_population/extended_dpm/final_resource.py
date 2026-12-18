"""Completion accounting, after reports, checks and verified packaging."""
import json
from datetime import datetime,timezone
from .worker import OUT,config
from .controller import records
from ..storage import write_json,sha


def run():
    rows=records();total=sum(float(r['CPU_seconds']) for r in rows);archive=json.loads((OUT/'archive-receipt.json').read_text());times=[r['time_UTC'] for r in rows if r.get('time_UTC')]
    rec=dict(charged_CPU_seconds=total,charged_CPU_hours=total/3600,ceiling_CPU_hours=256,within_budget=total<=config()['cpu_cap_seconds'],receipt_entries=len(rows),failed_job_receipts=[dict(key=r['key'],exit_code=r['exit_code'],CPU_seconds=r['CPU_seconds']) for r in rows if r.get('exit_code')],conservative_administrative_CPU_seconds=sum(float(r['CPU_seconds']) for r in rows if r.get('conservative_allowance') or r['key']=='setup-tests-profile-build'),reservation_reconciliation_CPU_seconds=sum(float(r['CPU_seconds']) for r in rows if 'reconciliation' in r['key'] or r.get('reservation_reconciliation')),peak_worker_process_tree_KiB=max((r.get('sampled_peak_tree_KiB',0) or 0 for r in rows),default=0),peak_aggregate_worker_tree_KiB=max((r.get('sampled_peak_total_tree_KiB',0) or 0 for r in rows),default=0),worker_concurrency=16,threads_per_worker=1,receipt_UTC_range=[min(times),max(times)] if times else None,archive=archive,scope='measured governed jobs including failures, conservative standalone/setup allowances, report/check/archive CPU; implementation wall time is not charged as CPU; original reservation correction is retained',final_metadata_cost='covered by the conservative administrative allowance')
    rec.update(usage_ledger_sha256=sha(OUT/'usage.jsonl'),archive_receipt_sha256=sha(OUT/'archive-receipt.json'))
    study=OUT/'scientific'
    if (study/'manifest.json').exists():
        first=(study/'cell-0-0-registered.json').stat().st_mtime;last=(study/'manifest.json').stat().st_mtime
        rec.update(scientific_elapsed_seconds=last-first,scientific_elapsed_UTC=[datetime.fromtimestamp(t,timezone.utc).isoformat() for t in [first,last]],scientific_elapsed_scope='first cell registration to final study seal, including operational recovery downtime',scientific_continuation_reported_wall_seconds=json.loads((study/'summary.json').read_text())['wall_seconds'])
    write_json(OUT/'final-resource.json',rec);print(json.dumps(rec,indent=2));return rec


if __name__=='__main__':
    if not run()['within_budget']:raise SystemExit(1)
