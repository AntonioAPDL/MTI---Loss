"""Read-only progress; completed ledger CPU excludes currently active jobs."""
import json,os,subprocess,sys
from .worker import OUT
from .controller import records
from .comparison import validate_sources


def run():
    study=OUT/'scientific';cells=[]
    for p in sorted(study.glob('cell-*-registered.json')):
        rows=json.loads(p.read_text());search=[];checks=0;functional=0;completed=0
        for r in rows:
            d=study/'cases'/r['case']/'prediction';g=d/'DPM/search/gate.json'
            if g.exists():search.append(json.loads(g.read_text())['passed'])
            checks+=int((d/'DPM/check/chain0/identity.json').exists());functional+=int((d/'DPM/functional/summary.json').exists());completed+=int((d/'manifest.json').exists())
        cells.append(dict(law=rows[0]['law'],n=rows[0]['n'],registered=len(rows),search_gates=len(search),search_pass=sum(search),functional_extractions_finished=functional,independent_checks_started=checks,predictions_sealed=completed,cell_scored=p.with_name(p.name.replace('registered','scored')).exists()))
    processes=[];prefix=sys.executable+' -m research.bayesian_population.extended_dpm.worker '
    for line in subprocess.check_output(['ps','-u',str(os.getuid()),'-o','pid=,rss=,args='],text=True).splitlines():
        fields=line.split(None,2)
        if len(fields)==3 and fields[2].startswith(prefix):processes.append(dict(pid=int(fields[0]),worker_RSS_KiB=int(fields[1])))
    locked=None
    if (study/'comparison-lock.json').exists():validate_sources(json.loads((study/'comparison-lock.json').read_text()));locked=True
    result=dict(cells=cells,source_lock_matches=locked,active_workers=len(processes),worker_RSS_without_children_GiB=sum(r['worker_RSS_KiB'] for r in processes)/1024**2,charged_completed_CPU_hours=sum(r['CPU_seconds'] for r in records())/3600,active_CPU_charged_on_completion=True,completed_study_summary=(study/'summary.json').exists(),completed_study_seal=(study/'manifest.json').exists())
    print(json.dumps(result,indent=2));return result


if __name__=='__main__':run()
