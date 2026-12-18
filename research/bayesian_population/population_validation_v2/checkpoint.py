"""Read-only historical evidence and protected-tree verification."""
import hashlib,json,os,subprocess,tarfile
from pathlib import Path
from .resources import directory,inputs,ROOT
from ..storage import sha,write_json

ARCHIVES=[('mti-bp-engineering-20261217.tar.gz','8214007b3a4465de0a2a2bce3daf80910de557643513a67f4f98dc6b501f7f8f',90526072),('mti-bp-validation-cv1-20261217.tar.gz','5ad562fb0c7bd854a8e5be1eb107b65c20f088fe1dde69e6ec367d73e0efefb0',126317420)]

def protection():
    initial=json.loads((inputs()/'cv1/initial.json').read_text());rows=[]
    for name,record in initial['protected'].items():
        p=ROOT/name;mode='100755' if p.stat().st_mode&0o111 else '100644'
        rows.append(dict(path=name,sha256=sha(p),mode=mode,passed=sha(p)==record['sha256'] and mode==record['mode']))
    assert len(rows)==105 and all(r['passed'] for r in rows)
    frozen=subprocess.run(['sha256sum','-c','frozen.sha'],cwd=ROOT/'run16',capture_output=True,text=True,check=True)
    companions=[]
    for name,expected in [('RQR-GIBBS','150a7b7d8da2ebba61fed66674c8a044e550c33d'),('MTI-EXTENSIONS','488d072507f977362ba6c2890e02692e81df9d72')]:
        p=ROOT.parent/name;head=subprocess.check_output(['git','rev-parse','HEAD'],cwd=p,text=True).strip();clean=not subprocess.check_output(['git','status','--porcelain'],cwd=p,text=True).strip();assert head==expected and clean
        companions.append(dict(repository=name,head=head,clean=clean))
    return dict(protected=rows,frozen_passed=True,companions=companions)

def run():
    result=protection();archives=[]
    for name,expected,size in ARCHIVES:
        p=inputs()/'archives'/name;assert p.stat().st_size==size and sha(p)==expected
        with tarfile.open(p,'r:gz') as tar:
            members=tar.getmembers();ms=[m for m in members if m.name.endswith('raw-file-manifest.json')];assert len(ms)==1
            manifest=json.load(tar.extractfile(ms[0]));files=manifest.get('files',manifest);prefix=ms[0].name.rsplit('/',1)[0]
            checked=0
            for rel,rec in files.items():
                if not isinstance(rec,dict):raise RuntimeError('unknown historical manifest schema')
                payload=tar.extractfile(prefix+'/'+rel).read();assert hashlib.sha256(payload).hexdigest()==rec['sha256'] and len(payload)==rec['bytes'];checked+=1
        archives.append(dict(filename=name,sha256=expected,bytes=size,members_verified=checked))
    result.update(archives=archives,initial_commit=subprocess.check_output(['git','rev-parse','HEAD'],cwd=ROOT,text=True).strip(),hostname=os.uname().nodename,affinity=len(os.sched_getaffinity(0)),parallel_authorized=False)
    write_json(directory()/'checkpoint.json',result);print(dict(protected=105,archives=archives),flush=True)
