"""Immutable portable raw evidence archive with full member readback."""
import io,json,tarfile,hashlib
from pathlib import Path
from .resources import directory
from ..storage import sha,write_json


def run():
    root=directory();dest=root.parent/'archives/mti-bp-validation-cv1-20261217.tar.gz'
    dest.parent.mkdir(exist_ok=True)
    if dest.exists():raise RuntimeError('archive exists; never overwrite delivered evidence')
    files=[]
    for p in sorted(root.rglob('*')):
        if not p.is_file() or '__pycache__' in p.parts or p.suffix in ('.so','.pyc','.part') or p.name in ('raw-file-manifest.json','archive-receipt.json','archive.log'):continue
        with p.open('rb') as f:magic=f.read(4)
        if magic==b'\x7fELF':continue
        files.append(p)
    manifest={str(p.relative_to(root)):dict(sha256=sha(p),bytes=p.stat().st_size) for p in files}
    envelope=dict(schema='mti-cv1-raw/1',root='mti-bp-validation/cv1',files=manifest,
      original_input_archive_sha256='8214007b3a4465de0a2a2bce3daf80910de557643513a67f4f98dc6b501f7f8f',
      note='usage ledger ends before this packaging invocation; final packaging usage is a separate delivery record; compiled binaries excluded')
    data=(json.dumps(envelope,indent=2)+'\n').encode()
    with tarfile.open(dest,'w:gz') as tar:
        for p in files:tar.add(p,arcname='mti-bp-validation/cv1/'+str(p.relative_to(root)),recursive=False)
        item=tarfile.TarInfo('mti-bp-validation/cv1/raw-file-manifest.json');item.size=len(data);tar.addfile(item,io.BytesIO(data))
    with tarfile.open(dest,'r:gz') as tar:
        for name,m in manifest.items():
            h=hashlib.sha256();count=0
            with tar.extractfile('mti-bp-validation/cv1/'+name) as f:
                for chunk in iter(lambda:f.read(1024*1024),b''):h.update(chunk);count+=len(chunk)
            if h.hexdigest()!=m['sha256'] or count!=m['bytes']:raise RuntimeError('archive member mismatch: '+name)
    receipt=dict(filename=dest.name,bytes=dest.stat().st_size,sha256=sha(dest),payload_files=len(files),all_members_readback_verified=True,
                 original_input_archive_sha256=envelope['original_input_archive_sha256'],tar_root='mti-bp-validation',compiled_binaries_included=False)
    write_json(root/'archive-receipt.json',receipt);print(receipt,flush=True)
