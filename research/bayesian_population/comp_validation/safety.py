"""Debug, address/undefined sanitizers and warnings; tiny deterministic harness."""
import json,os,subprocess
from .native import SOURCE
from .resources import directory
from ..storage import write_json

def run(mode="combined"):
    out=directory()/('sanitizers' if mode=='combined' else 'ubsan');out.mkdir();rows=[]
    checks=[('debug',['-O0','-g','-D_GLIBCXX_ASSERTIONS'])]
    checks += [('asan-ubsan',['-O1','-g','-fsanitize=address,undefined','-fno-sanitize-recover=all'])] if mode=='combined' else [('ubsan',['-O1','-g','-fsanitize=undefined','-fno-sanitize-recover=all'])]
    for name,flags in checks:
        executable=out/name
        command=['g++','-std=c++17','-Wall','-Wextra','-Wpedantic','-DMTI_SELF_TEST',*flags,str(SOURCE),'-o',str(executable)]
        with (out/(name+'-build.log')).open('w') as log:compiled=subprocess.run(command,stdout=log,stderr=subprocess.STDOUT)
        env=os.environ.copy();env['ASAN_OPTIONS']='detect_leaks=1:halt_on_error=1'
        with (out/(name+'-run.log')).open('w') as log:rc=subprocess.run([str(executable)],env=env,stdout=log,stderr=subprocess.STDOUT).returncode if compiled.returncode==0 else None
        rows.append(dict(name=name,compiler_exit=compiled.returncode,run_exit=rc,flags=flags,passed=compiled.returncode==0 and rc==0))
    write_json(out/'results.json',rows)
    if not all(r['passed'] for r in rows):raise RuntimeError('native sanitizer check failed; inspect logs')


def debug_current():
    out=directory()/'debug-current';out.mkdir();exe=out/'debug'
    flags=['-O0','-g','-D_GLIBCXX_ASSERTIONS']
    with (out/'build.log').open('w') as log:
        compiled=subprocess.run(['g++','-std=c++17','-Wall','-Wextra','-Wpedantic','-DMTI_SELF_TEST',*flags,str(SOURCE),'-o',str(exe)],stdout=log,stderr=subprocess.STDOUT)
    with (out/'run.log').open('w') as log:rc=subprocess.run([str(exe)],stdout=log,stderr=subprocess.STDOUT).returncode if compiled.returncode==0 else None
    row=dict(name='current-source-debug',compiler_exit=compiled.returncode,run_exit=rc,flags=flags,passed=compiled.returncode==0 and rc==0)
    write_json(out/'results.json',[row])
    if not row['passed']:raise RuntimeError('current debug harness failed')
