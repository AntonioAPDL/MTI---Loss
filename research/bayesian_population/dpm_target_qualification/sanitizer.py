"""ASan/UBSan fixture for the unchanged weighted kernel, in private scratch."""
import subprocess,shutil,os,time
from .common import OUT,ROOT,accounting,write_json,sha
if __name__=='__main__':
 with accounting('native-sanitizer-fixture'):
  d=OUT/'sanitizer'/str(time.time_ns());d.mkdir(parents=True)
  src=ROOT/'run16/engine.cpp'
  harness='#include "'+str(src)+'"\n#include <cassert>\nint main(){double x[]={0,.1,.3,.7,1},w[]={.1,.2,.3,.2,.2},o[13];int D[5]={};for(double c:{.5,.9})for(double e:{0.,.1,.5}){profile(0,5,x,w,c,e,o,D);for(int j=0;j<13;j++)assert(std::isfinite(o[j]));}return 0;}\n'
  (d/'fixture.cpp').write_text(harness);rows=[]
  for variant,flag in [('address-undefined','address,undefined'),('undefined','undefined')]:
   cmd=['g++','-std=c++11','-O1','-g','-fno-omit-frame-pointer','-fsanitize='+flag,str(d/'fixture.cpp'),'-o',str(d/variant)]
   with (d/(variant+'.log')).open('x') as f:
    compiled=subprocess.run(cmd,stdout=f,stderr=subprocess.STDOUT,timeout=120)
    result=subprocess.run([str(d/variant)],stdout=f,stderr=subprocess.STDOUT,env=dict(os.environ,ASAN_OPTIONS='detect_leaks=1:halt_on_error=1',UBSAN_OPTIONS='halt_on_error=1'),timeout=30) if compiled.returncode==0 else None
   rows.append(dict(status='PASS' if result is not None and result.returncode==0 else 'UNRESOLVED',variant=variant,compile_exit=compiled.returncode,run_exit=None if result is None else result.returncode,command=cmd))
  write_json(d/'receipt.json',dict(variants=rows,source=str(src),source_sha256=sha(src),scope='Six deterministic weighted-kernel profile queries; unavailable runtime is not a kernel pass; no claim for all C++ allocation code or all inputs'))
  print(d,flush=True)
