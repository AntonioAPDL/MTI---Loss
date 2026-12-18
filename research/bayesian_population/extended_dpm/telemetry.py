"""Read-only monitor of this project's controllers, never signals a process."""
import json,os,resource,subprocess,time
from pathlib import Path
from .worker import OUT
from .controller import charge
from ..comp_validation.resources import process_tree_usage


def run():
    path=OUT/'telemetry.jsonl';start=time.process_time();before=resource.getrusage(resource.RUSAGE_CHILDREN);empty=0;peak=0
    with path.open('x') as f:
        while empty<6:
            listing=subprocess.check_output(['ps','-u',str(os.getuid()),'-o','pid=,args='],text=True)
            pids=[int(line.split()[0]) for line in listing.splitlines() if '-m research.bayesian_population.extended_dpm.controller ' in line and 'bash ' not in line]
            rss=0;cpu=0
            for pid in pids:
                r,c=process_tree_usage(pid);rss+=r;cpu+=c
            peak=max(peak,rss);empty=0 if pids else empty+1
            f.write(json.dumps(dict(UTC=time.strftime('%Y-%m-%dT%H:%M:%SZ',time.gmtime()),controllers=pids,sampled_RSS_KiB=rss,controller_tree_CPU_seconds=cpu,load=os.getloadavg()))+'\n');f.flush()
            time.sleep(10)
    after=resource.getrusage(resource.RUSAGE_CHILDREN)
    charge(dict(key='read-only-telemetry',exit_code=0,CPU_seconds=time.process_time()-start+after.ru_utime+after.ru_stime-before.ru_utime-before.ru_stime,sampled_peak_total_tree_KiB=peak))


if __name__=='__main__':run()
