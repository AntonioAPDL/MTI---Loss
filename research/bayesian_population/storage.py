"""Immutable, hash-verified shards; missing data never trigger fitting."""
from pathlib import Path
import hashlib,json,os


def sha(path):return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def canonical(value):return json.dumps(value,sort_keys=True,separators=(',',':'),allow_nan=False).encode()


def write_json(path,value):
    path=Path(path);path.parent.mkdir(parents=True,exist_ok=True)
    data=canonical(value)+b'\n'
    if path.exists():
        if path.read_bytes()!=data:raise RuntimeError('refusing to overwrite different immutable record: '+str(path))
        return
    part=path.with_suffix(path.suffix+'.part')
    if part.exists():raise RuntimeError('interrupted write requires explicit reconciliation: '+str(part))
    with part.open('xb') as f:
        f.write(data);f.flush();os.fsync(f.fileno())
    os.replace(part,path)


def seal(directory,metadata):
    d=Path(directory)
    if list(d.glob('*.part')):raise RuntimeError('partial artifact cannot be sealed')
    files={str(p.relative_to(d)):sha(p) for p in sorted(d.rglob('*'))
           if p.is_file() and p.name!='manifest.json'}
    write_json(d/'manifest.json',dict(metadata=metadata,files=files))
    return sha(d/'manifest.json')


def verify(directory):
    d=Path(directory);m=json.loads((d/'manifest.json').read_text())
    if list(d.rglob('*.part')):raise RuntimeError('partial artifact present')
    actual={str(p.relative_to(d)) for p in d.rglob('*') if p.is_file() and p.name!='manifest.json'}
    if actual!=set(m['files']):raise RuntimeError('missing/extra artifact keys')
    for name,expected in m['files'].items():
        if sha(d/name)!=expected:raise RuntimeError('corrupt artifact: '+name)
    return m


def source_hashes():
    root=Path(__file__).parent
    return {p.name:sha(p) for p in sorted(root.iterdir())
            if p.is_file() and p.suffix in ('.py','.R')}


def require_confirmation_lock(directory,config):
    lock=json.loads((Path(directory)/'confirmation.lock.json').read_text())
    if lock['source_hashes']!=source_hashes() or lock['config_sha256']!=hashlib.sha256(canonical(config)).hexdigest():
        raise RuntimeError('stale confirmation source/config lock')
    if not lock.get('engineering_passed') or not lock.get('development_complete') or not lock.get('resource_authorized'):
        raise RuntimeError('confirmation gates not satisfied')
    return lock
