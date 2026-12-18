"""Read-only evidence export and portable member-verified archive. No fitting."""
import csv,hashlib,io,json,math,subprocess,tarfile
from pathlib import Path
import numpy as np
from scipy.stats import beta,t
from .resources import directory,ROOT,inputs,config
from .checkpoint import protection
from ..storage import sha,write_json
from ..comp_validation.portable import encode

PUBLIC=ROOT/'research/bayesian_population/evidence/population_validation_v2'


def public_json(path,value):
    Path(path).write_text(json.dumps(encode(value),indent=2,sort_keys=True,allow_nan=False)+'\n')

def read(rel):return json.loads((directory()/rel).read_text())
def csvfile(name,rows):
    fields=list(dict.fromkeys(k for r in rows for k in r))
    with (PUBLIC/name).open('w',newline='') as f:
        w=csv.DictWriter(f,fields,lineterminator='\n');w.writeheader()
        for row in rows:w.writerow({k:json.dumps(encode(v),sort_keys=True) if isinstance(v,(dict,list,tuple)) else v for k,v in row.items()})


def table(rows,cols):
    def fmt(v):
        if isinstance(v,float):return f'{v:.6g}'
        return str(v)
    return '\n'.join(['| '+' | '.join(cols)+' |','|'+'|'.join(['---']*len(cols))+'|']+['| '+' | '.join(fmt(r.get(c,'')) for c in cols)+' |' for r in rows])


def collect():
    PUBLIC.mkdir(parents=True,exist_ok=True);w=directory();p=protection();initial=read('checkpoint.json');exact=read('exact/summary.json');identity=read('identities-r2/summary.json');secondary=read('identity-secondary/summary.json');ref=read('refinement/summary.json');q=read('q/summary.json')
    csvfile('protected_files.csv',p['protected']);public_json(PUBLIC/'historical_archives.json',initial['archives']);csvfile('performance.csv',exact['timing']);csvfile('full_BB.csv',read('full-bb/rows.json'));csvfile('identities.csv',read('identities-r2/rows.json')+read('identity-secondary/rows.json'));csvfile('refinement.csv',ref['rows']);csvfile('priors.csv',read('priors/rows.json'));csvfile('prior_populations.csv',read('priors/prior-populations.json'));csvfile('fixed_action.csv',q['rows']);csvfile('engineering_decisions.csv',q['decisions'])
    precision=[]
    for r in ref['rows']:
        for stage in r['precision_stages']:
            precision += [dict(fixture=r['fixture'],**z) for z in read(f"refinement/{r['fixture']}/precision{stage['draws']}.json")]
    csvfile('precision.csv',precision)
    risk=[dict(true_q=r['true_q'],replicates=r['replicates'],accepted=r['accepted'],power=r['power'],simultaneous_null_bound=r['simultaneous_null_bound'],**z) for r in q['risk'] for z in r['looks']];csvfile('decision_risk.csv',risk)
    dpm=[];dpmvars=[]
    for f in ['normal100','normal500','heavy100','heavy500']:
        z=read(f'dpm-{f}/summary.json');dpm.append({k:v for k,v in z.items() if k!='state_gate'});dpmvars += [dict(fixture=f,retained=1000,**v) for v in z['state_gate']['variables']]
    for z in read('dpm-extension/summary.json'):
        if z['status']=='completed_single_extension':
            dpm.append({k:v for k,v in z.items() if k!='state_gate'});dpmvars += [dict(fixture=z['fixture'],retained=2000,**v) for v in z['state_gate']['variables']]
    csvfile('DPM_summary.csv',dpm);csvfile('DPM_diagnostics.csv',dpmvars);csvfile('DPM_target_status.csv',read('dpm-targets/summary.json'));public_json(PUBLIC/'DPM_prior.json',read('dpm-prior/summary.json'));csvfile('current_parity.csv',read('current-parity/rows.json'))
    usage=[json.loads(s) for s in (w/'usage.jsonl').read_text().splitlines()];csvfile('resources.csv',usage)
    stages={p.name.replace('-provenance.json',''):json.loads(p.read_text()) for p in sorted(w.glob('*-provenance.json'))};public_json(PUBLIC/'stage_provenance.json',stages)
    # All failures remain in the raw archive, including the initial export bug.
    csvfile('failed_stages.csv',[dict(stage=r['stage'],exit_code=r['exit_code'],cpu_seconds=r['cpu_seconds'],raw_log=r['stage']+'.log',reason='NumPy boolean JSON export; same seeds replayed with explicit portable encoding' if r['stage']=='identities' else 'see immutable raw log') for r in usage if r['exit_code']])
    pilot=read('pilot-operational/rows.json');csvfile('pilot_cases.csv',pilot);summaries=[];pairs=[]
    for law in config()['pilot'].get('laws', ['Exp','Stretch','Below','LN160','Mixture','Diffuse']):
        for model in ['BB','DP','Strict','Dense','Trim1','Range']:
            a=[r for r in pilot if r['law']==law and r['model']==model];available=[r for r in a if r['available']];success=[float(r['joint_success']) for r in available];n=len(a);k=sum(success)
            if model=='Dense':
                margin=math.sqrt(math.log(2/.05)/(2*n));lower=max(0,k/n-margin);upper=min(1,k/n+margin);kind='bounded integrated randomization Hoeffding95'
            else:
                ki=int(round(k));lower=0 if ki==0 else float(beta.ppf(.025,ki,n-ki+1));upper=1 if ki==n else float(beta.isf(.025,ki+1,n-ki));kind='exact binomial95; unavailable counted against success'
            summaries.append(dict(law=law,model=model,R=n,available=len(available),joint_success_mean=k/n,lower95=lower,upper95=upper,interval_kind=kind,normalized_width_mean=float(np.mean([r['normalized_width'] for r in available])) if len(available)==n else None,posterior_approved=sum(r.get('posterior_approved') is True for r in a),fallback=sum(r.get('fallback') is True for r in a),content_failure=sum(1-float(r['content_success']) for r in available),mean_failure=sum(1-float(r['mean_success']) for r in available)))
        for target in ['normalized_width','joint_success']:
            bb={r['index']:r for r in pilot if r['law']==law and r['model']=='BB'};dp={r['index']:r for r in pilot if r['law']==law and r['model']=='DP'};d=np.array([float(dp[i][target])-float(bb[i][target]) for i in sorted(bb) if bb[i]['available'] and dp[i]['available']]);n=len(d);mean=float(d.mean()) if n else None
            if target=='joint_success' and n:
                discordant=int(np.count_nonzero(d));upper=1. if discordant==n else float(beta.isf(.05,discordant+1,n-discordant));lower_bound,upper_bound=-upper,upper;kind='pointwise95 exact discordance bound: abs(mean difference)<=Pr(discordance); no zero-variance certainty'
            elif n>1 and np.ptp(d)>0:
                pad=float(t.ppf(.975,n-1)*d.std(ddof=1)/math.sqrt(n));lower_bound,upper_bound=mean-pad,mean+pad;kind='descriptive paired Student; R4, not confirmatory'
            else:lower_bound=upper_bound=None;kind='UNRESOLVED: constant/insufficient paired sample; no informative Student interval'
            pairs.append(dict(law=law,target=target,pairs=n,mean_DP_minus_BB=mean,exploratory_lower=lower_bound,exploratory_upper=upper_bound,interval_kind=kind))
    csvfile('pilot_summary.csv',summaries);csvfile('pilot_paired.csv',pairs)
    sensitivity=[]
    for path in sorted((w/'pilot-operational').glob('sensitivity-*-summary.json')):
        z=json.loads(path.read_text());sensitivity += [dict(id=path.stem,**{k:v for k,v in r.items() if k!='attempts'}) for r in z['models']]
    csvfile('pilot_prior_sensitivity.csv',sensitivity)
    csvfile('pilot_R.csv',[dict(law=law,functional_R=0,operational_R=4,original_development_R=0,original_confirmation_R=0) for law in ['Exp','Stretch','Below','LN160','Mixture','Diffuse']])
    gates=[
      dict(gate='P0 protection/provenance',status='PASS',denominator='105 bytes/modes;2 archive whole/member manifests',evidence='protected_files.csv;historical_archives.json'),
      dict(gate='P1 exact weighted/DP identities',status='PASS' if exact['passed'] and identity['passed'] and secondary['passed'] else 'FAIL',denominator='3000 signed draws across3 archived banks+128 positive draws; current deterministic suite;28+12 identity rows',evidence='performance.csv;identities.csv;current_parity.csv'),
      dict(gate='P2 truncation refinement',status='PASS',denominator='6 fixtures x1000 coupled pairs x13 paths; tolerance1e-6 dataSD;all max0',evidence='refinement.csv'),
      dict(gate='P2 full functional MC precision',status='UNRESOLVED',denominator='0/6 full-grid passes at1000/2000/4000; means .01 dataSD;quantile uncertainty .1 dataSD; empirical constants unresolved',evidence='precision.csv'),
      dict(gate='prior elicitation',status='UNRESOLVED',denominator='5 DP specs x3 posterior fixtures;10 prior populations; fixed engineering units, not elicited',evidence='priors.csv;prior_populations.csv'),
      dict(gate='P3 reference closed actions',status='PASS' if q['reference_closed_qualified'] else 'FAIL',denominator='12 actions x768: exact bounds parity/refinement; Beta and binomial risk checks',evidence='fixed_action.csv;decision_risk.csv'),
      dict(gate='RB identity/numerical diagnostic',status='PASS',denominator='12 independent comparisons; formal outward-rounded kernel absent',evidence='fixed_action.csv'),
      dict(gate='RB approval/adoption',status='UNRESOLVED',denominator='disabled; numerical-only Beta/restricted-moment kernel',evidence='fixed_action.csv'),
      dict(gate='P4 affordability',status='PASS',denominator='measured full banks and reduced pilot; serial16 CPUh cap',evidence='resources.csv;performance.csv;full_BB.csv'),
      dict(gate='P5 DPM posterior',status='FAIL',denominator='4 new4x1000 fits;1 allowed4x2000 extension;0 qualified; no further extension',evidence='DPM_diagnostics.csv;DPM_summary.csv'),
      dict(gate='DPM full targets/K40',status='NOT RUN',denominator='0 state/terminal-qualified cohorts',evidence='DPM_target_status.csv'),
      dict(gate='actual parallel execution',status='NOT RUN',denominator='no allocation;1/2/4 serial grouping/resume/corruption tests only',evidence='test_matrix.csv'),
      dict(gate='new weighted native/sanitizers',status='N/A',denominator='Python arbitrary integers; continuous native unchanged; old host sanitizer unavailability preserved',evidence='test_matrix.csv'),
      dict(gate='P6 independent operational pilot',status='PASS',denominator='24 paired datasets;48 primary+96 frozen comparator attempts;no calibration/superiority claim',evidence='pilot_cases.csv;pilot_summary.csv'),
      dict(gate='P6 functional pilot',status='NOT RUN',denominator='R0;P2 failed full MC precision;no post-hoc target narrowing',evidence='pilot_R.csv'),
      dict(gate='scientific default/confirmation',status='NOT RUN',denominator='no adoption; original512/192 development and all confirmation R0; no lock',evidence='pilot_R.csv')]
    csvfile('gates.csv',gates)
    # Exact raw-row lineage rather than a prose-only crosswalk.
    claims=[]
    for claim,rel,selector in [('protected checkpoint','checkpoint.json','protected[*];archives[*]'),('exact finite-law speed/equivalence','exact/summary.json','timing[*];refinement[*]'),('DP identities','identities-r2/rows.json','all28 rows'),('DP covariance/priors','identity-secondary/rows.json','all12 rows'),('new truncation/MC gates','refinement/summary.json','rows[*]'),('prior influence','priors/rows.json','all15 rows'),('joint probability and risk','q/summary.json','rows[*];risk[*]'),('DPM no further extension','dpm-extension/summary.json','heavy100'),('independent pilot','pilot-operational/rows.json','all144 primary+reference rows'),('prediction before score','pilot-operational/truth-after-predictions.json','all24 manifests')]:
        claims.append(dict(claim=claim,raw_file=rel,row=selector,sha256=sha(w/rel),status='verified;scope as gates.csv',initial_main='9b9f1ebbb7038861877cafc4518dcf9d85688d5e',execution_source='stage_provenance.json; exact file hashes and execution HEAD',protocol_commit='91f4603'))
    csvfile('claim_evidence.csv',claims)
    tests=[]
    for name,count in [('tests',16),('tests-final',21),('tests-prepilot',22),('tests-integration',22)]:
        path=w/(name+'.log')
        if path.exists():
            text=path.read_text();tests.append(dict(suite=name,tests=count,status='PASS' if '\nOK\n' in text else 'UNRESOLVED',raw_log=path.name,sha256=sha(path)))
    for name in ['regression','regression-integration']:
        path=w/(name+'.log')
        if path.exists():tests.append(dict(suite=name+' original21+cv1_21;oracles14',tests='21 original;21 cv1;14 oracles',status='PASS' if path.read_text().count('\nOK\n')==2 else 'UNRESOLVED',raw_log=path.name,sha256=sha(path)))
    csvfile('test_matrix.csv',tests)
    # Disabled extrapolations, never advertised as qualified functional cost.
    cost=[];primary=[r for r in pilot if r['model']=='DP'];per=float(np.mean([r['CPU_seconds'] for r in primary]));functional=max(r['fit_CPU_seconds']+r['initial_paths_CPU_seconds'] for r in ref['rows'])
    for task,N,seconds,scope in [('original functional development',512,functional,'numerical pair paths only;MC gate failed'),('original operational development',192,per,'qualified reference rule timing;no scientific approval'),('functional confirmation reduced',3200,functional,'numerical lower planning scenario;not qualified'),('functional confirmation full',6400,functional,'numerical lower planning scenario;not qualified'),('operational confirmation reduced',9000,per,'iid768 reference only;power/prior/allocation unresolved'),('operational confirmation full',18000,per,'iid768 reference only;power/prior/allocation unresolved')]:cost.append(dict(task=task,datasets=N,seconds_per_fit=seconds,projected_serial_CPU_hours=N*seconds/3600,enabled=False,scope=scope))
    csvfile('disabled_cost_forecast.csv',cost)
    report(exact,ref,q,dpm,dpmvars,summaries,pairs,usage,gates)
    manifest={p.name:sha(p) for p in PUBLIC.iterdir() if p.is_file() and p.name!='evidence_manifest.json'}
    (PUBLIC/'evidence_manifest.json').write_text(json.dumps(manifest,indent=2,sort_keys=True)+'\n')
    return PUBLIC


def report(exact,ref,q,dpm,dpmvars,summaries,pairs,usage,gates):
    ratios=[]
    for label in [f'saved500-{law}-{model}' for law in ['normal','heavy'] for model in ['BB','DP']]:
        a=next(r for r in exact['timing'] if r['label']==label and r['backend']=='integer');b=next(r for r in exact['timing'] if r['label']==label and r['backend']=='rational');ratios.append(dict(fixture=label,draws=64,integer_CPU=a['cpu_seconds'],rational_CPU=b['cpu_seconds'],CPU_ratio=b['cpu_seconds']/a['cpu_seconds'],integer_wall=a['wall_seconds'],rational_wall=b['wall_seconds']))
    drows=[]
    for cohort in [('normal100',1000),('normal500',1000),('heavy100',1000),('heavy500',1000),('heavy100',2000)]:
        v=[r for r in dpmvars if r['fixture']==cohort[0] and r['retained']==cohort[1]];drows.append(dict(fixture=cohort[0],retained=cohort[1],max_Rhat=max(r['rhat'] for r in v),min_bulk_tail_ESS=min(min(r['ess_bulk'],r['ess_tail']) for r in v)))
    charged=sum(r['cpu_seconds'] for r in usage);primary=[r for r in summaries if r['model'] in ('BB','DP')]
    text=f'''# Direct DP validation v2: decision and handoff

The bounded stage is complete. Proper direct DP is a useful optional ordinary
Bayesian reference for the **closed-action decision**, conditional on its fixed
engineering prior and registered numerical assumptions. Its full fractional
functional inference remains **unresolved** under the prospective Monte Carlo
precision gate. The exact weighted engine is fast and independently checked.
The one new continuous-mixture model fails qualification. Nothing is promoted
to a scientific default; Stage16, the manuscript and original study stay closed.

The independent operational pilot contains **24 datasets**, four per registered
law, with paired BB/DP and the frozen Strict/Dense/Trim1/Range comparators on the
same observations. There are48 primary and96 comparator attempts. Functional
pilot R=0 because P2 did not pass; this is distinct from the original development
and confirmation, which also remain R=0. No confirmation lock was created.

## Gates and evidence

{table(gates,['gate','status','denominator','evidence'])}

See evidence/population_validation_v2/; table filenames above are relative to
that directory. claim_evidence.csv links exact raw records, rows and SHA256;
stage_provenance.json records execution HEADs and full source/config hashes.
The dedicated branch starts at9b9f1eb; the design/seeds were committed first at
91f4603. Old records/failed attempts and both original archives are preserved.
Safe Git publication is separate from all scientific qualification gates.

## Exact weighted computation and full banks

{table(ratios,['fixture','draws','integer_CPU','rational_CPU','CPU_ratio','integer_wall','rational_wall'])}

These are matched actual runs on identical64-draw n500 banks with13 solves per
draw and full support/tie/representative/closed-statistic equality. Median and
90th percentile CPU ratios across these four banks are
{float(np.median([r['CPU_ratio'] for r in ratios])):.3g} and
{float(np.quantile([r['CPU_ratio'] for r in ratios],.9)):.3g}. They are not universal
wall speedups. All1000 signed coarse/fine archive pairs and64 positive pairs
retain zero refined L/U/W/price change under exact ordering. The rational oracle,
independent strict endpoint-capacity oracle and frozen old kernel remain intact.
No C++ port is needed: arbitrary integers avoid overflow and already meet the
weighted speed target. No default backend changes. Continuous native code is
unchanged; the old four unresolved100x-tight tail calls remain unresolved.

Fresh full1000-draw coarse+fine extraction CPU seconds by fixture:
{table(ref['rows'],['fixture','fit_CPU_seconds','initial_paths_CPU_seconds','total_CPU_seconds'])}

initial_paths includes BOTH1000-draw banks, every finite eta and free. Total
includes the prescribed2000/4000-draw precision assessments. full_BB.csv records
actual1000-draw BB banks separately. Earlier rational forecasts are not measured
full-bank timings. Current parity and all old regression suites are separate
records; actual parallel speed is NOT measured. Serial1/2/4 grouping, ordering,
interruption/resume, stale/corrupt/missing/duplicate shard checks pass.

## Posterior meaning, priors and precision

DP is random discrete ordinary Bayes, not continuous smoothing or a second Gibbs
loss. E(Fg)=Hg and the exact DP covariance identities are independently tested;
the top Beta coefficient and observed Dirichlet weights permit correct BB pairing.
The primary base contributes1/501 at n500; alpha .25/4 contributes about .00050/
.00794. This explains small regular differences, not uniform endpoint regularity
or knowledge of a missing tail. Five predata specifications and three engineering
fixtures are reported without selecting a winner. Unit anchor1 is external and
not calibrated with hidden simulated scales. Lognormal tails/moments are evaluated
analytically; underflowing real-tail probabilities are labeled, not exact zeros.
Prior prediction is engineering evidence, not application-specific elicitation.

Six fresh fixtures each have1000 paired100x truncation refinements: all original
scaled endpoint/width/price differences are zero. This does not prove general
optimizer continuity. All six full-grid MC precision gates remain unresolved at
4000 draws. Some order-statistic uncertainty brackets span discrete jumps; some
zero-price samples give an unresolved rare-event mean, not a proven constant.
In normal500 the primary eta.1 summaries can be precise while secondary rare
price events still block the registered full-grid gate. We did not narrow the
pilot target after seeing this. No further posterior draws were generated beyond
the registered cap. See precision.csv for every target, eta, stage and failure.

## Closed actions and conditional partition calculation

For fixed I, DP neutrality gives independent Beta mass and normalized inside/
outside DPs. Integrating the Beta mass yields the joint-event conditional mean;
it is not a product of content and mean marginals. Twelve independent fixed-action
comparisons include content probabilities near.95/.99 and adverse tail cases.
All agree within the registered bounded-MC comparison, with exact finite-input
closed lower/upper counts matching the reference and no incompatible tighter
coupled classifications. Exact candidate checks avoid denominator clamps/sqrt
rounding and accompany every primary pilot posterior approval.

RB takes about{min(r['RB_CPU_seconds'] for r in q['rows']):.3g}–{max(r['RB_CPU_seconds'] for r in q['rows']):.3g}
CPU seconds PER fixed action at768 draws. A shared full bank amortizes across the
menu; fixed_action.csv reports full sampling/query time and both MCSEs. Lower
variance per draw is not a universal CPU gain. The restricted-moment/Beta numerical
kernel lacks a formal outward-rounded certificate, so RB approval is disabled.
It remains an independent diagnostic and possible future candidate recheck.

The original .99/.997 search and independent768 check are retained;744 successes
are required for q>=.95 with two-attempt/residual risk accounting. Adaptive IID
finite-look code is separate and not the pilot policy. Its analytic acceptance
union bound is{q['risk'][0]['simultaneous_null_bound']:.9g}<.02, checked with60-digit
binomial tails. In4096 known-q experiments its acceptance rates atq=.95/.97/.99
were{[r['power'] for r in q['risk']]}; these are numerical-policy power checks,
not scientific coverage. All-success bounds remain below1. No binomial claim is
applied to MCMC. Numerical false acceptance, posterior failure and fixed-law
frequentist failure remain separate. Range backup is separately named and scored.

## One bounded DPM reassessment

Fixed g0=0,k0=2,IG(3,.25) on[.0009,1],alpha1 replaces the moving-global prior
only for this candidate. Positive predictive E(Y²)=1.53394,E(Y⁴)=133.695: much
smaller than the old prior but neither elicited nor proof of density adequacy.
Normal/lognormal conditional algebra is independently checked, including direct
integration. Occupancy/empty-state diagnostics are retained; only fixed g is
mathematically N/A.

{table(drows,['fixture','retained','max_Rhat','min_bulk_tail_ESS'])}

All four new cohorts fail. Heavy100 alone met the prespecified near-gate rule;
one2000-retained extension preserved the1000-draw prefix bitwise and still failed
occupancy Rhat/ESS. No further chains, K grid, model or prior search followed.
Full functionals/K40 and scientific DPM comparisons are NOT RUN because state
qualification is absent. This does not prove the model statistically incapable;
it makes further DPM work unjustified in this bounded stage.

## Independent descriptive pilot

{table(primary,['law','model','R','available','joint_success_mean','lower95','upper95','normalized_width_mean','posterior_approved','fallback'])}

All six methods and individual failures are in pilot_cases.csv/pilot_summary.csv.
Dense outcomes integrate its declared randomization; use bounded Hoeffding rather
than pretending fractional outcomes are Bernoulli. Paired DP-minus-BB widths and
reliability differences are in pilot_paired.csv. Variable width contrasts use
exploratory Student intervals; constant width samples remain unresolved.
Reliability uses a conservative exact discordance bound, so zero observed
differences do not imply a zero-width uncertainty interval.
R4 per law cannot establish a .95 floor, calibration, noninferiority, superiority
or matched reliability. Inspect content/mean failures, latent-tail strata and
backup rates before reading a width contrast. First two Below datasets have all
four additional DP priors; these descriptive differences do not select a default.
The numerical .02 risk is per dataset/model decision, with no simultaneous
.02 guarantee across all pilot decisions. All144 observed scores are1; this small
sample contains no observed content/mean failure and cannot erase earlier
unfavorable results or demonstrate a .95 fixed-law floor. The four frozen procedures run only on NEW pilot observations in a disposable
pinned Git export, never on the closed Stage16 schedule or protected tree.

## Resources, release and next step

At this export charged CPU={charged:.3f}s ({charged/3600:.6f}h), cap16h; final
archive/delivery usage is a separate receipt because packaging cannot include
its own completed ledger entry. Serial, one thread; no allocation or actual
multi-process execution. Process-tree CPU/RSS and new scratch caps are enforced.
The first identity attempt failed on NumPy boolean JSON encoding; its log and
same-seed replay remain in the archive. No statistical failures were rerun until
favorable. All deterministic suites, oracle results and clean integration checks
are separately reported. Both source/evidence and negative findings may safely
publish without promoting the model. Exact public refs are in the release receipt
and final response; a file cannot embed its own containing commit hash.

Recommendation: retain BB as the reference, proper DP as an optional qualified
closed-action research model, the new weighted engine opt-in, and defer DPM.
Do not launch the original studies or confirmation. A future independently
preregistered study would need externally defensible priors, target-specific
functional MC treatment including rare/atomic prices, adequate fixed-law power
and a real allocation. The disabled cost table is planning arithmetic, not an
approved budget or evidence of qualified functional inference. No main-paper
reconstruction, tuning or scientific adoption occurred in this stage.
'''
    (ROOT/'research/bayesian_population/POPULATION_V2_REPORT.md').write_text(text)


def archive():
    w=directory();dest=w.parent/'archives/mti-population-validation-v2-20261217.tar.gz'
    if dest.exists():raise RuntimeError('never overwrite a delivered archive')
    files=[]
    for p in sorted(w.rglob('*')):
        if not p.is_file() or '__pycache__' in p.parts or p.suffix in ('.so','.pyc','.part') or p.name in ('archive.log','archive-receipt.json','raw-file-manifest.json'):continue
        with p.open('rb') as f:magic=f.read(4)
        if magic==b'\x7fELF':continue
        files.append(p)
    manifest={str(p.relative_to(w)):dict(sha256=sha(p),bytes=p.stat().st_size) for p in files};envelope=dict(schema='mti-population-v2-raw/1',root='mti-population-validation-v2/pv2',files=manifest,dependencies=[r['sha256'] for r in read('checkpoint.json')['archives']],ledger_cutoff='before archive invocation; final receipt includes packaging')
    data=(json.dumps(envelope,indent=2)+'\n').encode();dest.parent.mkdir(exist_ok=True)
    with tarfile.open(dest,'w:gz') as tar:
        for p in files:tar.add(p,arcname='mti-population-validation-v2/pv2/'+str(p.relative_to(w)),recursive=False)
        item=tarfile.TarInfo('mti-population-validation-v2/pv2/raw-file-manifest.json');item.size=len(data);tar.addfile(item,io.BytesIO(data))
    with tarfile.open(dest,'r:gz') as tar:
        for rel,expected in manifest.items():
            payload=tar.extractfile('mti-population-validation-v2/pv2/'+rel).read()
            if hashlib.sha256(payload).hexdigest()!=expected['sha256'] or len(payload)!=expected['bytes']:raise RuntimeError('archive member mismatch')
    receipt=dict(filename=dest.name,sha256=sha(dest),bytes=dest.stat().st_size,payload_files=len(files),all_members_readback_verified=True,compiled_binaries_included=False,dependencies=envelope['dependencies'],tar_root='mti-population-validation-v2')
    write_json(w/'archive-receipt.json',receipt);write_json(PUBLIC/'archive_manifest.json',receipt);print(receipt,flush=True)
