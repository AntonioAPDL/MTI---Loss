"""Independent adjudication of every unresolved saved heavy-mixture draw."""
import json,subprocess,time
import numpy as np
from .resources import directory,config
from .runner import banks,draw
from .native import SOURCE
from .optimized import CachedSolver
from ..functional import path as reference
from ..storage import write_json


def run():
    out=directory()/'native-failures';out.mkdir();c=config()
    errors=[]
    for p in sorted((directory()/'fullpaths/heavy-500').glob('*/errors.json')):
        errors+=json.loads(p.read_text())
    _,_,domain,z,_=next(b for b in banks() if b[0]=='heavy' and b[1]==500)
    # Standalone direct calls retain the exact C++ exception text obscured by ABI.
    harness=out/'diagnose.cpp'
    harness.write_text('#include "'+str(SOURCE)+'"\n#include <iostream>\nint main(){double w[20],m[20],v[20];while(std::cin>>w[0]){for(int i=1;i<20;i++)std::cin>>w[i];for(double &x:m)std::cin>>x;for(double &x:v)std::cin>>x;double sigma;std::cin>>sigma;double eta[]={INFINITY,0,.03,.05,.08,.1,.12,.15,.2,.25,.3,.4,1};for(double e:eta){try{Solver s(20,w,m,v,1,.9,sigma,1e-6,65536);double o[14];s.solve(e,o);std::cout<<e<<":ok ";}catch(const std::exception& ex){std::cout<<e<<":"<<ex.what()<<" ";}}std::cout<<"\\n";}}\n')
    with (out/'compiler.log').open('w') as log:subprocess.run(['g++','-std=c++17','-O0',str(harness),'-o',str(out/'diagnose')],stdout=log,stderr=subprocess.STDOUT,check=True)
    rows=[]
    for e in errors:
        i=e['draw_id'];d=draw(z,i,domain);params=np.r_[d.weights,d.loc,d.variance,d.sigma/d.scale]
        debug=subprocess.check_output([str(out/'diagnose')],input=' '.join(format(x,'.17g') for x in params)+'\n',text=True).strip()
        rec=dict(draw_id=i,native_original_error=e['error'],native_diagnostic=debug,reference=[],cached_python=[])
        for name,call in [('reference',lambda:reference([d],c['etas'])),('cached_python',lambda:CachedSolver(d).path(c['etas']))]:
            start=time.perf_counter()
            try:
                rr=call();write_json(out/f'{i}-{name}.json',rr)
                rec[name]=dict(statuses=[a['status'] for a in rr],finite_rows=len(rr),wall_seconds=time.perf_counter()-start)
            except Exception as exc:rec[name]=dict(error=repr(exc),wall_seconds=time.perf_counter()-start)
        rows.append(rec);print(rec,flush=True)
    write_json(out/'results.json',rows)


def detail():
    out=directory()/'root-detail';out.mkdir()
    source=SOURCE.read_text().replace('throw std::runtime_error("shift unresolved");', 'std::cerr<<"target="<<double(target)<<" sigma="<<double(sd)<<" bracket="<<std::setprecision(18)<<a<<","<<b<<" u="<<u<<" residual="<<double(displacement(u)-target)<<" tolerance="<<double(2e-13L*sd)<<" localwidth="<<double(node(std::min(1-c,u+1e-13)).upper-node(std::max(0.,u-1e-13)).lower)<<"\\n"; throw std::runtime_error("shift unresolved");')
    (out/'mixture-trace.cpp').write_text('#include <iostream>\n#include <iomanip>\n'+source)
    harness=(directory()/'native-failures/diagnose.cpp').read_text().replace(str(SOURCE),str(out/'mixture-trace.cpp'))
    (out/'diagnose.cpp').write_text(harness)
    with (out/'compiler.log').open('w') as log:subprocess.run(['g++','-std=c++17','-O0',str(out/'diagnose.cpp'),'-o',str(out/'diagnose')],stdout=log,stderr=subprocess.STDOUT,check=True)
    _,_,domain,z,_=next(b for b in banks() if b[0]=='heavy' and b[1]==500)
    for i in [1412,1625,1656,2003,2075,3140,3784,3895]:
        d=draw(z,i,domain);params=np.r_[d.weights,d.loc,d.variance,d.sigma/d.scale]
        with (out/f'{i}.log').open('w') as log:subprocess.run([str(out/'diagnose')],input=' '.join(format(x,'.17g') for x in params)+'\n',text=True,stdout=log,stderr=subprocess.STDOUT,check=True)


def recheck(label="failure-recheck"):
    from .native import build,path
    build();out=directory()/label;out.mkdir();rows=[];c=config()
    _,_,domain,z,_=next(b for b in banks() if b[0]=='heavy' and b[1]==500)
    for i in [1412,1625,1656,2003,2075,3140,3784,3895]:
        d=draw(z,i,domain);r=path(d,c['etas']);ref=json.loads((directory()/f'native-failures/{i}-reference.json').read_text())
        passed=all(a['status']=='numerical_gap_met' and abs(a['width']-b['width'])<=a['numerical_gap']+b['numerical_gap']+1e-9*d.sigma for a,b in zip(r,ref))
        row=dict(draw_id=i,passed=passed,max_scaled_width_error=max(abs(a['width']-b['width']) for a,b in zip(r,ref))/d.sigma)
        try:
            fine=path(d,c['etas'],relative_gap=1e-8)
            row['tightening_max_scaled']=max(abs(a['width']-f['width']) for a,f in zip(r,fine))/d.sigma
            row['tightening_passed']=all(f['status']=='numerical_gap_met' and abs(a['width']-f['width'])<=a['numerical_gap']+f['numerical_gap']+1e-9*d.sigma for a,f in zip(r,fine))
        except ArithmeticError as exc:row.update(tightening_passed=False,tightening_error=repr(exc))
        write_json(out/f'{i}.json',r);rows.append(row);print(row,flush=True)
    write_json(out/'results.json',rows)
    if not all(r['passed'] for r in rows):raise RuntimeError('root correction failed independent parity')
