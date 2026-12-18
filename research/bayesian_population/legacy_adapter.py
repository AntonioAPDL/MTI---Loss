"""Frozen interfaces executed only in a disposable pinned source export."""
import io,json,subprocess,tarfile,sys
from pathlib import Path
import numpy as np
from .native import ROOT,workdir


def build_reference():
    baseline=json.loads((Path(__file__).parent/'provenance.json').read_text())['successor_base']
    dest=workdir()/'reference'/baseline
    if dest.exists():
        if not all((dest/'run16'/name).exists() for name in ['engine.so','sim.so','fast.so']):
            raise RuntimeError('incomplete reference build; reconcile before replay')
        return dest/'run16'
    dest.mkdir(parents=True)
    data=subprocess.check_output(['git','-C',str(ROOT),'archive',baseline,'run16'])
    with tarfile.open(fileobj=io.BytesIO(data)) as archive:
        for member in archive.getmembers():
            if member.name.startswith('/') or '..' in Path(member.name).parts or member.issym():
                raise RuntimeError('unsafe source archive member')
        archive.extractall(dest)
    subprocess.run(['bash','build.sh'],cwd=dest/'run16',check=True,capture_output=True,text=True)
    return dest/'run16'


def frozen_prediction(data,seed,directory,B=8,operational=False):
    """Return path replay or exact original action probabilities; no truth input."""
    src=build_reference();d=Path(directory).resolve();d.mkdir(parents=True,exist_ok=True)
    np.save(d/'input.npy',np.asarray(data,float))
    if operational:
        script='''import numpy as np,json,sys
from design import protect
x=np.load(sys.argv[1]); rows=protect(x,int(sys.argv[3]))
rows=[r for r in rows if r[0] in ['Strict','Dense','Trim1','Range']]
json.dump(rows,open(sys.argv[2],'w'),default=lambda v:v.item())
'''
        dest=d/'legacy-actions.json'
    else:
        script='''import numpy as np,sys
from release import path
x=np.load(sys.argv[1]);r=path(x,int(sys.argv[3]),int(sys.argv[4]),[0,.1,1])
np.savez(sys.argv[2],empirical=r['empirical'],draws=r['draws'])
'''
        dest=d/'legacy-path.npz'
    subprocess.run([sys.executable,'-c',script,str(d/'input.npy'),str(dest),str(seed),str(B)],cwd=src,
                    check=True,capture_output=True,text=True)
    return dest
