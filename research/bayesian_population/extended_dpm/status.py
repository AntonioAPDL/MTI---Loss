"""Read-only progress; completed ledger CPU excludes currently active jobs."""
import json,os,subprocess,sys
from .worker import OUT,config
from .controller import records
from .comparison import validate_sources


def run():
    study=OUT/'scientific';cells=[];case_keys=set();record=json.loads((study/'comparison-lock.json').read_text()) if (study/'comparison-lock.json').exists() else None
    last_chunk=f'chunk-{2000+record["controls"]["retained"]:06d}' if record else None
    for p in sorted(study.glob('cell-*-registered.json')):
        rows=json.loads(p.read_text());case_keys.update('scientific-'+r['case'] for r in rows);search=[];checks=0;functional=0;completed=0;search_chains=0;check_chains=0
        for r in rows:
            d=study/'cases'/r['case']/'prediction';g=d/'DPM/search/gate.json'
            if g.exists():search.append(json.loads(g.read_text())['passed'])
            checks+=int((d/'DPM/check/chain0/identity.json').exists());functional+=int((d/'DPM/functional/summary.json').exists());completed+=int((d/'manifest.json').exists())
            if last_chunk:
                search_chains+=len(list((d/'DPM/search').glob('chain*/'+last_chunk+'/manifest.json')));check_chains+=len(list((d/'DPM/check').glob('chain*/'+last_chunk+'/manifest.json')))
        cells.append(dict(law=rows[0]['law'],n=rows[0]['n'],registered=len(rows),search_chains_saved=search_chains,search_gates=len(search),search_pass=sum(search),functional_extractions_finished=functional,independent_checks_started=checks,check_chains_saved=check_chains,predictions_sealed=completed,cell_scored=p.with_name(p.name.replace('registered','scored')).exists()))
    processes=[];prefix=sys.executable+' -m research.bayesian_population.extended_dpm.worker '
    for line in subprocess.check_output(['ps','-u',str(os.getuid()),'-o','pid=,rss=,args='],text=True).splitlines():
        fields=line.split(None,2)
        if len(fields)==3 and fields[2].startswith(prefix):processes.append(dict(pid=int(fields[0]),worker_RSS_KiB=int(fields[1])))
    locked=None
    if (study/'comparison-lock.json').exists():validate_sources(json.loads((study/'comparison-lock.json').read_text()));locked=True
    ledger=records();used=sum(r['CPU_seconds'] for r in ledger)
    completed_keys={r['key'] for r in ledger if r['key'] in case_keys and r.get('exit_code')==0 and r.get('measured_worker_CPU') is not None and not r.get('reservation_reconciliation')}
    casecost=[sum(r['CPU_seconds'] for r in ledger if r['key']==key) for key in completed_keys]
    forecast_path=study/'resource-forecast.json';projection=None
    if forecast_path.exists():
        forecast=json.loads(forecast_path.read_text());case_upper=1.5*max([forecast['case_measured_upper_forecast']]+casecost);remaining=max(0,forecast['planned_cases']-len(casecost))
        projection=dict(completed_case_receipts=len(casecost),observed_case_CPU_max=max(casecost) if casecost else None,remaining_registered_panel_cases=remaining,case_CPU_upper_with_headroom=case_upper,projected_total_CPU_hours_including_report_reserve=(used+remaining*case_upper+config()['report_reserve_seconds'])/3600,scope='resource forecast only, not an allocation increase; active cases included among remaining; measured maximum/headroom is not a guaranteed upper bound; hard reservations enforce the ceiling')
    result=dict(cells=cells,source_lock_matches=locked,active_workers=len(processes),worker_RSS_without_children_GiB=sum(r['worker_RSS_KiB'] for r in processes)/1024**2,charged_completed_CPU_hours=used/3600,active_CPU_charged_on_completion=True,resource_projection=projection,completed_study_summary=(study/'summary.json').exists(),completed_study_seal=(study/'manifest.json').exists())
    print(json.dumps(result,indent=2));return result


if __name__=='__main__':run()
