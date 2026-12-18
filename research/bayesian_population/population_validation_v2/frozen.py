"""Frozen comparator on NEW pilot observations in a disposable Git export."""
import io,json,subprocess,tarfile,sys
from pathlib import Path
import numpy as np
from .resources import ROOT,directory
from ..storage import write_json,sha,seal,verify

BASELINE='00abac6d46cbd809d3f3a461167c74785f5d095d'


def build():
    dest=directory()/'frozen-reference'
    if dest.exists():raise RuntimeError('reference export exists; do not overwrite')
    dest.mkdir();data=subprocess.check_output(['git','archive',BASELINE,'run16'],cwd=ROOT)
    with tarfile.open(fileobj=io.BytesIO(data)) as archive:
        for m in archive.getmembers():
            if m.name.startswith('/') or '..' in Path(m.name).parts or not (m.isfile() or m.isdir()):raise RuntimeError('unsafe Git archive member')
        archive.extractall(dest)
    source={str(p.relative_to(dest)):sha(p) for p in (dest/'run16').rglob('*') if p.is_file()}
    subprocess.run(['bash','build.sh'],cwd=dest/'run16',check=True,capture_output=True,text=True)
    binary={p.name:sha(p) for p in (dest/'run16').glob('*.so')}
    write_json(dest/'build.json',dict(baseline=BASELINE,source_hashes=source,binary_hashes=binary,build_script='unchanged frozen build.sh: g++ -O3 -shared -fPIC; disposable export only'))


def predict(data,seed,dest):
    dest=Path(dest);dest.mkdir();np.save(dest/'data.npy',data,allow_pickle=False)
    ref=directory()/'frozen-reference';meta=json.loads((ref/'build.json').read_text())
    for name,h in meta['source_hashes'].items():
        if sha(ref/name)!=h:raise RuntimeError('frozen comparator source changed')
    for name,h in meta['binary_hashes'].items():
        if sha(ref/'run16'/name)!=h:raise RuntimeError('frozen comparator binary changed')
    script="import json,numpy as np,sys; from design import protect; rows=protect(np.load(sys.argv[1]),int(sys.argv[3])); json.dump([r for r in rows if r[0] in ['Strict','Dense','Trim1','Range']],open(sys.argv[2],'w'),default=lambda v:v.item())"
    subprocess.run([sys.executable,'-c',script,str((dest/'data.npy').resolve()),str((dest/'actions.json').resolve()),str(int(seed))],cwd=ref/'run16',capture_output=True,text=True,check=True)
    rows=json.loads((dest/'actions.json').read_text());seal(dest,dict(baseline=BASELINE,data_sha256=sha(dest/'data.npy'),seed=int(seed),predictions_sealed_before_score=True));verify(dest);return rows
