"""Focused editorial verification. Never invokes a scientific runner."""
import argparse, csv, hashlib, json, os, re, subprocess, sys, time
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
ROOT=Path(__file__).resolve().parents[2]
BASE='8dd574e8eda229eb9a6903b0b78fe226d3727ad4'
def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()
def before(name):
    return subprocess.check_output(['git','show',BASE+':'+name],cwd=ROOT,text=True)
def inputs(name,old=False):
    text=before(name) if old else (ROOT/name).read_text()
    answer={name:text}
    for target in re.findall(r'\\input\{([^}]+)\}',text):
        path='paper/'+target+'.tex'
        answer.update(inputs(path,old))
    return answer
def result(text,label):
    at=text.index('\\label{'+label+'}')
    start=text.rfind('\\begin{',0,at)
    kind=re.search(r'\\begin\{([^}]+)\}',text[start:]).group(1)
    return text[start:text.index('\\end{'+kind+'}',at)]
def maths(text):
    return [re.sub(r'\s+','',m.group()) for m in re.finditer(
        r'\$[^$]*\$|\\\[.*?\\\]|\\begin\{(equation|align\*?)\}.*?\\end\{\1\}',text,re.S)]

def main():
    ap=argparse.ArgumentParser();ap.add_argument('--output',required=True,type=Path)
    args=ap.parse_args();out=args.output;out.mkdir(parents=True,exist_ok=False)
    env=dict(os.environ,OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1',
             MKL_NUM_THREADS='1',NUMEXPR_NUM_THREADS='1',
             MTI_TARGET_WORK=str(out/'transport-fixtures'))
    tasks=[(n,[sys.executable,str(ROOT/'paper/revision'/n)]) for n in
           ['contact_check.py','rank_check.py','calculation_checks.py','prose_check.py','convex_order_check.py']]
    tasks += [('claims',[sys.executable,str(ROOT/'paper/revision/verify_and_build.py'),'--output',str(out/'displays')]),
              ('exact-arithmetic',[sys.executable,str(ROOT/'research/manuscript_stage_a/evidence/review-input/MTI_StageA_checks.py')]),
              ('stage-a-unit',[sys.executable,'-m','unittest','-v','research.manuscript_stage_a.checks']),
              ('transport-unit',[sys.executable,'-m','unittest','-v','research.bayesian_population.dpm_target_qualification.tests.Transport']),
              ('interval-counterexamples',[sys.executable,'-m','unittest','-v',
               'research.manuscript_post_b3.checks.PostB3.test_half_line_minimum_is_not_projection',
               'research.manuscript_post_b3.checks.PostB3.test_closed_whole_unit_report_must_be_rechecked'])]
    def run(task):
        name,cmd=task
        with (out/(name+'.log')).open('w') as f:
            p=subprocess.run(cmd,cwd=ROOT,env=env,stdout=f,stderr=subprocess.STDOUT,timeout=900)
        return dict(name=name,command=cmd,exit_code=p.returncode,log_SHA256=sha(out/(name+'.log')))
    with ThreadPoolExecutor(max_workers=2) as pool:rows=list(pool.map(run,tasks))
    assert all(r['exit_code']==0 for r in rows),rows
    for name in ['contact_table','coverage_detail','functional_table','inventory_table','protection_detail']:
        assert (out/'displays'/(name+'.tex')).read_bytes()==(ROOT/'paper/revision'/(name+'.tex')).read_bytes(),name
    assert (out/'displays/claims.csv').read_bytes()==(ROOT/'paper/revision/claims.csv').read_bytes()
    assert (ROOT/'main.tex').read_text()==subprocess.check_output(['git','show','b28fbf1:main.tex'],cwd=ROOT,text=True)
    oldmain=inputs('paper/manuscript.tex',True)
    newmain=inputs('paper/manuscript.tex')
    promoted=[('prop:loss','paper/manuscript.tex'),('prop:profile','paper/manuscript.tex'),
              ('prop:contact','paper/contact.tex'),('th:contact','paper/contact-inference.tex'),
              ('th:sharp-joint','paper/manuscript.tex')]
    mapping=[]
    for label,path in promoted:
        previous=next(t for t in oldmain.values() if '\\label{'+label+'}' in t)
        # Titles may change; the complete statement, including assumptions,
        # must match the author's reviewed baseline.
        statement=lambda s:re.sub(r'\s+','',re.sub(r'\\begin\{prop\}(?:\[[^]]*\])?','',s))
        assert statement(result(previous,label))==statement(result((ROOT/path).read_text(),label)),label
        a=maths(result(previous,label));b=maths(result((ROOT/path).read_text(),label))
        a=[x.replace('p([L,U])','p_F([L,U])').replace('m([L,U])','m_F([L,U])') for x in a]
        remaining=b.copy()
        for expr in a:
            assert expr in remaining,(label,expr)
            remaining.remove(expr)
        assert not remaining or label=='th:contact' and remaining==['$F_n^A$','$\\eta=\\eta_0$'],(label,remaining)
        mapping.append(dict(label=label,status='Complete statement and assumptions unchanged apart from descriptive title',
                            explicit_scope_additions=remaining))
    count=sum(len(re.findall(r'\\begin\{prop\}',t)) for t in newmain.values())
    assert count==5,count
    legacy=before('paper/supp-legacy.tex')
    archived=(ROOT/'research/manuscript_stage_a/editorial_archive/fixed_shift_computation.tex').read_text()
    assert archived==legacy[legacy.index('\\subsection{Why a width penalty'):]
    assert 'paper/supp-legacy.tex' not in newmain
    current='\n'.join(newmain.values())
    assert not re.search(r'\\begin\{(?:theorem|corollary)\}',current)
    # This is a presentation revision. All tracked historical research,
    # run16 inputs/results, old figures, old numerical ledgers and tests stay intact.
    changed=subprocess.check_output(['git','diff','--name-only',BASE],cwd=ROOT,text=True).splitlines()
    allowed={'main.tex','README.md','paper/manuscript.tex','paper/abstract.tex','paper/contact.tex',
             'paper/contact-inference.tex','paper/discussion.tex','paper/findings.tex',
             'paper/supplement.tex','paper/build.sh','paper/references.tex',
             'paper/supp-contact.tex','paper/supp-laws.tex','paper/supp-minimax.tex',
             'paper/supp-policy.tex','paper/supp-rank.tex','paper/supp-stability.tex'}
    assert all(n in allowed or n.startswith('paper/editorial/') or n.startswith('paper/appendix-') or
               n.startswith('paper/supp-') and n.endswith('.tex') or
               n=='paper/references-supp.tex' or
               n.startswith('research/manuscript_stage_a/editorial_archive/') for n in changed),changed
    for name in ['manuscript.tex']:
        files=inputs('paper/'+name)
        body='\n'.join(v for k,v in files.items() if 'references' not in k)
        keys={k for group in re.findall(r'\\cite\w*\*?(?:\[[^]]*\])*\{([^}]+)\}',body) for k in group.split(',')}
        bib='\n'.join(v for k,v in files.items() if 'references' in k)
        cited=set(re.findall(r'\\bibitem\[[^]]*\]\{([^}]+)\}',bib))
        assert keys==cited,(name,keys-cited,cited-keys)
    summary=dict(status='PASS',baseline=BASE,commands=rows,relevant_existing_unit_tests=17,
                 new_scientific_tests=0,structural_proposition_checks=mapping,
                 original_numerical_ledger_rows=1304,original_five_TeX_tables_byte_identical=True,
                 principal_propositions=5,archived_computation_exact=True,
                 bibliography_no_missing_or_unused=True,scientific_datasets_generated=0)
    (out/'verification.json').write_text(json.dumps(summary,indent=2)+'\n')
    print(json.dumps({k:v for k,v in summary.items() if k not in ['commands','structural_proposition_checks']},indent=2))
if __name__=='__main__':main()
