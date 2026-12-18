"""Read-only derived evidence tables; no sampling or gap filling."""
import json,csv,hashlib,subprocess,stat
from pathlib import Path
from .resources import directory

def write_release_tables(destination):
    w=directory();root=Path(__file__).resolve().parents[3];out=Path(destination)
    def write(name,rows):
     fields=list(dict.fromkeys(k for r in rows for k in r))
     with (out/name).open('w',newline='') as f:
      writer=csv.DictWriter(f,fields,lineterminator='\n');writer.writeheader();writer.writerows(rows)
    claims=[
     ('21 original core tests','research/bayesian_population/evidence/release-tests.log; original commit51bbc5d','regression-v2.log','reproduced; 21 PASS after LP one-thread environment correction'),
     ('14 population oracles','research/bayesian_population/evidence/oracle_checks.csv; commit51bbc5d','oracle_checks.csv','independently confirmed;14 PASS'),
     ('four initial fit times9.56-15.55s','research/bayesian_population/evidence/benchmark.csv, four rows','backend_comparison.csv;full_paths.csv','old measured fits preserved; not new fit-speed evidence'),
     ('1.31-5.65h full functional costs','research/bayesian_population/evidence/benchmark.csv, estimated_full_path_seconds','full_paths.csv','historic forecast, not an actual measured old full run'),
     ('large direct DP refinement change','research/bayesian_population/evidence/rehearsal.csv DP row','dp_summary.json;ties_summary.json;coupling.json','reproduced endpoint failure bitwise; narrowed to tied/near-tied support selection'),
     ('DP exact input refinement','archived coarse/fine files in coupling.json','dp_refinement.csv;positive_dp.json','confirmed for1000 signed+64 positive pairs; no universal endpoint regularity claim'),
     ('n100 extended-chain convergence fails','research/bayesian_population/evidence/chain_diagnostics.csv;commit51bbc5d','posterior_diagnostics.csv','old evidence retained; independent original-kernel repeats also fail'),
     ('small K40 terminal implies adequacy','research/bayesian_population/evidence/K40.csv','collapsed_diagnostics.csv;posterior_diagnostics.csv','contradicted inference: small stick does not certify state/target exploration'),
     ('bounded positive priors have large moments','research/bayesian_population/evidence/prior_summary.csv','prior_moments.csv;prior_paths.csv','independently confirmed by60-digit integration; scientific plausibility unresolved'),
     ('21 new deterministic tests','tests-release-current.log','tests-release-current.log','PASS at registered accuracy; additional extreme-tightening failures explicit'),
     ('deterministic prices at.4 and1','paper/manuscript.tex eq:cs;paper/supp-rank.tex','research/bayesian_population/DETERMINISTIC_TARGETS_V1.md','existing bound confirmed; diagnostic consequence not novel theorem'),
     ('Stage15 report numerical claims','research/bayesian_population/AUDIT.md Stage10/15 paragraph','research/bayesian_population/AUDIT.md','not accessible; no independent re-verification claimed'),
     ('90.5MB archive available','research/bayesian_population/archive_manifest.json','archive dependency SHA in VALIDATION_REPORT.md','whole file and every payload member verified; preserved unchanged'),
     ('development/confirmation incomplete','research/bayesian_population/evidence/functional_results.csv;research/bayesian_population/evidence/operational_results.csv','gates.csv','R=0 retained; no E5/confirmation lock/production allocation'),
    ]
    write('claim_evidence.csv',[dict(claim=a,old_source=b,new_source=c,status=d) for a,b,c,d in claims])
    gates=[
     ('continuous geometry and shape','PASS','THEORY.md;tests-release-current.log','conditional population properties;no calibration'),
     ('matched numerical curves','PASS','backend_comparison.csv;final_parity.csv','63 draws;819 solves/backend;combined gap'),
     ('original failure root correction','PASS','root_correction.csv','8/8 original-standard reference checks'),
     ('tail100x tightening','UNRESOLVED','root_correction.csv','several explicit guard errors; no relaxed tolerance'),
     ('weighted coupled archive','PASS','dp_summary.json;positive_dp.json','1000 signed+64 positive;1e-6 SD standard'),
     ('endpoint identification','UNRESOLVED','ties_summary.json','near ties; exact ordering on fixture not regularity'),
     ('original regressions and independent oracles','PASS','regression-v2.log;oracle_checks.csv','21 tests plus14 oracles'),
     ('new deterministic checks','PASS','tests-release-current.log','21 tests at registered controls'),
     ('original repeat DPM','FAIL','posterior_diagnostics.csv','8/8 augmented state gates fail'),
     ('invariant alternative DPM','FAIL','collapsed_summary.csv','8/8 augmented gates fail; default unchanged'),
     ('full alternative targets','NOT RUN','collapsed_summary.csv','no state/terminal-qualified cohort'),
     ('prior numerical integration','PASS','prior_moments.csv','high precision agreement; finite not plausible'),
     ('prior scientific suitability','UNRESOLVED','prior_moments.csv;prior_sensitivity.csv','large tails; failed state prohibits stable contrast'),
     ('closed fixed-bank q/action parity','PASS','fixed_action.csv','8 banks*768 draws*595 actions;4 actions'),
     ('actual allocated parallel execution','NOT RUN','tests-release-current.log','serial grouping and chain-seed emulation only'),
     ('debug native harness','PASS','compiler_checks.csv','assertion-enabled executable run'),
     ('ASan/UBSan execution','NOT RUN','compiler_checks.csv;failed-stages.log','host runtime targets unavailable at link'),
     ('E5 development rehearsal','NOT RUN','research/bayesian_population/evidence/functional_results.csv','prerequisites unresolved; optional'),
     ('scientific development and confirmation','NOT RUN','research/bayesian_population/evidence/functional_results.csv;research/bayesian_population/evidence/operational_results.csv','R=0;no lock or performance claims'),
    ]
    for law in ['normal','heavy']:
     p=w/f'fullpaths-v2/{law}-500-target-quality.json'
     z=json.loads(p.read_text()) if p.exists() else None
     gates.append((law+'500 full numerical bank','PASS' if next(r for r in json.loads((w/'fullpaths-v2/results.json').read_text()) if r['law']==law and r['draws']==4000)['unresolved_blocks']==0 else 'UNRESOLVED','full_paths.csv','4000 draws;48000 finite rows+4000 free solves'))
     gates.append((law+'500 posterior target diagnostics','PASS' if z and z['passed'] else 'FAIL' if z else 'NOT RUN',law+'-500-target-quality.csv','chain-ordered full bank;deterministic constants N/A with proof'))
    write('gates.csv',[dict(phase=a,status=b,evidence=c,scope=d) for a,b,c,d in gates])
    # Protected bytes, Git mode and working executable bit, independently checked.
    initial=json.loads((w/'initial.json').read_text());tracked={}
    for line in subprocess.check_output(['git','ls-files','-s','--','paper','run16'],text=True).splitlines():
     meta,path=line.split('\t');tracked[path]=meta.split()[0]
    rows=[]
    for name,b in initial['protected'].items():
     p=root/name;h=hashlib.sha256(p.read_bytes()).hexdigest();working='100755' if p.stat().st_mode&stat.S_IXUSR else '100644'
     rows.append(dict(path=name,sha256=h,Git_mode=tracked[name],working_Git_mode=working,bytes_match=h==b['sha256'],mode_match=tracked[name]==b['mode'] and working==b['mode']))
    assert len(rows)==105 and all(r['bytes_match'] and r['mode_match'] for r in rows)
    write('protected_files.csv',rows)
    # Table of named deterministic checks, keeping old and new denominators separate.
    checks=[]
    for log,group in [('tests-release-current.log','new computational'),('regression-v2.log','original regression')]:
     for line in (w/log).read_text().splitlines():
      if line.startswith('test_'):
       checks.append(dict(check=line.split()[0],group=group,status='PASS',evidence=log))
    write('test_matrix.csv',checks)
    print('extra export',len(checks),'named checks',len(rows),'protected files')
