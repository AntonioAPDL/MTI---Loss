"""Immutable external replication archive; only after all project jobs finish."""
import fcntl,hashlib,io,json,os,resource,shutil,subprocess,tarfile,tempfile,time
from pathlib import Path
from .worker import OUT,ROOT,WORK,CONFIG
from .controller import charge
from ..storage import sha,write_json,canonical


def streaming_sha(path):
    h=hashlib.sha256()
    with Path(path).open('rb') as f:
        for block in iter(lambda:f.read(1024**2),b''):h.update(block)
    return h.hexdigest()


def run():
    lock=(OUT/'controller.lock').open('a');fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
    listing=subprocess.check_output(['ps','-u',str(os.getuid()),'-o','args='],text=True)
    for line in listing.splitlines():
        if any('-m research.bayesian_population.extended_dpm.'+name in line for name in ['worker ','telemetry']):raise RuntimeError('project jobs or telemetry still active')
    if subprocess.check_output(['git','status','--porcelain'],cwd=ROOT,text=True).strip():raise RuntimeError('commit validated source/evidence before packaging')
    start=time.process_time();before=resource.getrusage(resource.RUSAGE_CHILDREN);commit=subprocess.check_output(['git','rev-parse','HEAD'],cwd=ROOT,text=True).strip();epoch=int(subprocess.check_output(['git','show','-s','--format=%ct','HEAD'],cwd=ROOT,text=True))
    dest=WORK/'archives/mti-extended-dpm-v1-20261217.tar.gz';dest.parent.mkdir(exist_ok=True)
    if dest.exists() or dest.with_suffix('.gz.part').exists():raise RuntimeError('archive already exists; never overwrite')
    bundle=OUT/'source-history.bundle'
    if bundle.exists():raise RuntimeError('history bundle already exists; inspect earlier packaging attempt')
    subprocess.run(['git','bundle','create',str(bundle),'HEAD'],cwd=ROOT,check=True,capture_output=True,text=True)
    subprocess.run(['git','bundle','verify',str(bundle)],cwd=ROOT,check=True,capture_output=True,text=True)
    with tempfile.TemporaryDirectory(prefix='mti-bundle-restore-',dir=WORK) as temporary:
        subprocess.run(['git','init','-q',temporary],check=True,capture_output=True,text=True)
        subprocess.run(['git','fetch','-q',str(bundle),'HEAD'],cwd=temporary,check=True,capture_output=True,text=True)
        restored=subprocess.check_output(['git','rev-parse','FETCH_HEAD'],cwd=temporary,text=True).strip()
        if restored!=commit:raise RuntimeError('offline history restore HEAD differs')
        subprocess.run(['git','update-ref','refs/heads/replay',restored],cwd=temporary,check=True,capture_output=True,text=True)
        subprocess.run(['git','checkout','--detach','-q',restored],cwd=temporary,check=True,capture_output=True,text=True)
        if subprocess.check_output(['git','status','--porcelain'],cwd=temporary,text=True).strip():raise RuntimeError('restored offline checkout is not clean')
        checked=subprocess.run(['git','fsck','--full','--strict'],cwd=temporary,check=True,capture_output=True,text=True)
        from ..population_validation_v2.frozen import BASELINE as frozen_baseline
        subprocess.run(['git','merge-base','--is-ancestor',frozen_baseline,restored],cwd=temporary,check=True,capture_output=True,text=True)
        frozen_tree=subprocess.check_output(['git','rev-parse',frozen_baseline+':run16'],cwd=temporary,text=True).strip()
        original_tree=subprocess.check_output(['git','rev-parse',frozen_baseline+':run16'],cwd=ROOT,text=True).strip()
        if frozen_tree!=original_tree:raise RuntimeError('offline frozen comparator tree differs')
        write_json(OUT/'offline-history-restore.json',dict(restored_commit=restored,bundle_sha256=streaming_sha(bundle),fsck_passed=True,fsck_stdout=checked.stdout,fsck_stderr=checked.stderr,frozen_reference_ancestor=frozen_baseline,frozen_reference_tree=frozen_tree,frozen_reference_tree_verified=True,scope='fresh local repository; no network or existing checkout modification; historical comparator source available offline'))
    files={}
    for p in sorted(OUT.rglob('*')):
        if p.is_file() and '__pycache__' not in p.parts and p.suffix not in ['.so','.pyc'] and not p.name.endswith('.so.part'):
            files['work/'+str(p.relative_to(OUT))]=p
    for fixture in ['normal100','normal500','heavy100','heavy500']:
        p=WORK/f'pv2/dpm-{fixture}/parameters.npz';files[f'inputs/pv2/dpm-{fixture}/parameters.npz']=p
        p=WORK/f'pv2/dpm-{fixture}/summary.json';files[f'inputs/pv2/dpm-{fixture}/summary.json']=p
    for relative in ['cv1/posterior/repeat-normal-100-K20/parameters.npz','cv1/posterior/repeat-normal-100-K20-result.json']:
        files['inputs/'+relative]=WORK/relative
    # Include source for both old validated numerical engines and the new stage,
    # avoiding a dependency on binary caches or an unrecorded local checkout.
    for base in [ROOT/'research/bayesian_population',ROOT/'run16']:
        for p in sorted(base.rglob('*')):
            if p.is_file() and p.suffix in ['.py','.R','.cpp','.hpp','.h','.json','.md','.txt','.lock','.sh','.csv','.tex','.sha'] and '__pycache__' not in p.parts:
                files['source/'+str(p.relative_to(ROOT))]=p
    raw_bytes=sum(p.stat().st_size for p in OUT.rglob('*') if p.is_file());payload_bytes=sum(p.stat().st_size for p in files.values());free_bytes=shutil.disk_usage(dest.parent).free
    if raw_bytes+payload_bytes>64*1024**3 or payload_bytes+1024**3>free_bytes:raise RuntimeError('conservative raw+archive storage forecast exceeds allowance/free space')
    manifest=dict(schema='mti-extended-dpm-archive/1',source_commit=commit,config_sha256=sha(CONFIG),files={name:dict(sha256=streaming_sha(p),bytes=p.stat().st_size,mode=p.stat().st_mode&511) for name,p in files.items()},incomplete_artifacts='Preserved .working/.part files and failed attempts are evidence; never treat them as completed chains.',excluded='compiled shared objects and Python bytecode; explicit reproducible builds required')
    root='mti-extended-dpm-v1/';part=dest.with_suffix('.gz.part')
    with tarfile.open(part,'w:gz',compresslevel=3) as tar:
        for name,p in files.items():
            info=tarfile.TarInfo(root+name);info.size=p.stat().st_size;info.mode=p.stat().st_mode&511;info.mtime=epoch
            with p.open('rb') as f:tar.addfile(info,f)
        content=canonical(manifest)+b'\n';info=tarfile.TarInfo(root+'manifest.json');info.size=len(content);info.mode=0o644;info.mtime=epoch;tar.addfile(info,io.BytesIO(content))
    with tarfile.open(part,'r:gz') as tar:
        members={m.name:m for m in tar.getmembers() if m.isfile()};actual=[m.name for m in tar.getmembers() if m.isfile()]
        if len(actual)!=len(set(actual)) or set(actual)!={root+n for n in files}|{root+'manifest.json'}:raise RuntimeError('archive member keys differ')
        for name,record in manifest['files'].items():
            member=members[root+name]
            if member.size!=record['bytes'] or member.mode!=record['mode']:raise RuntimeError('archive member size/mode differs: '+name)
            h=hashlib.sha256();f=tar.extractfile(members[root+name])
            for block in iter(lambda:f.read(1024**2),b''):h.update(block)
            if h.hexdigest()!=record['sha256']:raise RuntimeError('archive member readback differs: '+name)
        if tar.extractfile(members[root+'manifest.json']).read()!=canonical(manifest)+b'\n':raise RuntimeError('embedded archive manifest differs')
    os.rename(part,dest);digest=streaming_sha(dest);after=resource.getrusage(resource.RUSAGE_CHILDREN);used=time.process_time()-start+after.ru_utime+after.ru_stime-before.ru_utime-before.ru_stime
    rec=dict(archive=dest.name,bytes=dest.stat().st_size,sha256=digest,payload_members=len(files),uncompressed_payload_bytes=payload_bytes,raw_work_bytes=raw_bytes,raw_plus_uncompressed_archive_forecast_bytes=raw_bytes+payload_bytes,all_members_verified=True,member_modes_verified=True,embedded_manifest_verified=True,offline_history_restore_verified=True,offline_frozen_reference_tree_verified=True,source_commit=commit,CPU_seconds=used,peak_RSS_KiB=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
    write_json(OUT/'archive-receipt.json',rec);charge(dict(key='replication-archive-and-readback',exit_code=0,CPU_seconds=used+1));print(json.dumps(rec,indent=2));return rec


if __name__=='__main__':run()
