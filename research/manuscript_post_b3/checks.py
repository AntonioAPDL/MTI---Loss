"""Four focused deterministic checks for the new interpretation and scope."""
import collections, csv, gzip, json, re, subprocess, unittest
from fractions import Fraction as F
from pathlib import Path
from .common import ROOT, read

class PostB3(unittest.TestCase):
    def test_half_line_minimum_is_not_projection(self):
        # A continuous piecewise-linear criterion on [-3,3], extended
        # coercively outside, has distinct free/half-line minima. This
        # checks the logical distinction, not a Brownian limit theorem.
        knots = [(-3,9), (-2,-4), (0,0), (1,-1), (3,9)]
        free = min(knots, key=lambda pair: pair[1])[0]
        constrained = min((p for p in knots if p[0] >= 0), key=lambda p: p[1])[0]
        self.assertEqual((free, constrained, max(0,free)), (-2,1,0))
        self.assertNotEqual(constrained, max(0,free))

    def test_closed_whole_unit_report_must_be_rechecked(self):
        x = [F(-10), F(0), F(2), F(4)]
        weights = [F(1,10), F(7,10), F(1,10), F(1,10)]
        retained = [F(3,100), F(7,10), F(7,100), F(0)]
        mu = sum(a*b for a,b in zip(x,weights))
        mass = sum(retained)
        mean = sum(a*b for a,b in zip(x,retained))/mass
        self.assertEqual(mass,F(4,5))
        self.assertLessEqual(abs(mean-mu),F(1,4))
        closed_mass = sum(weights[:3])
        closed_mean = sum(a*b for a,b in zip(x[:3],weights[:3]))/closed_mass
        self.assertGreaterEqual(closed_mass,F(4,5))
        self.assertGreater(abs(closed_mean-mu),F(1,4))

    def test_frozen_B3_denominators_and_qualifications(self):
        ev = ROOT/'research/bayesian_population/evidence/stage_b3_target_oriented_evaluation_v2'
        with (ev/'PRIMARY_ENDPOINTS.csv').open(newline='') as stream:
            means = [r for r in csv.DictReader(stream) if r['target']=='M2' and r['oracle']=='False']
        self.assertEqual(len(means),32)
        self.assertEqual(collections.Counter(r['mean_status'] for r in means),
            {'QUALIFIED':27,'QUALIFIED_TARGET_WITH_STATE_WARNING':4,'MIXING_UNRESOLVED':1})
        with (ev/'FIXED_ACTIONS.csv').open(newline='') as stream:
            actions = list(csv.DictReader(stream))
        ok = lambda r: r['q_status'] in ['QUALIFIED','QUALIFIED_TARGET_WITH_STATE_WARNING']
        ordinary = [r for r in actions if r['oracle']=='False']
        infeasible = [r for r in ordinary if r['truth_feasible']=='False']
        self.assertEqual((len(ordinary),sum(map(ok,ordinary)),len(infeasible),sum(map(ok,infeasible))), (64,42,36,23))
        self.assertEqual(sum(r['qualified_confidently_wrong']=='True' for r in infeasible if ok(r)),0)
        self.assertEqual(sum(r['BB_q_status']=='QUALIFIED' for r in ordinary),64)
        positive = sorted((r for r in means if r['domain']=='positive' and r['cell']=='tail1'),
                          key=lambda r:int(r['replicate']))
        self.assertEqual([round(float(r['posterior_mean']),4) for r in positive],
                         [5.9382,8.4013,8.8190,6.2626])
        self.assertEqual([round(float(r['BB_mean']),4) for r in positive],
                         [6.5902,9.5284,10.3271,6.2380])
        self.assertTrue(all(round(float(r['truth']),4)==9.7621 for r in positive))
        self.assertEqual(sum(r['contrast_direction']=='CLEAR_UNDERESTIMATION' for r in positive),3)
        boundary = next(r for r in ordinary if r['id']=='B3-M-positive-tail1-0' and r['action']=='1')
        self.assertAlmostEqual(float(boundary['q_definite_frequency']),.951019287109375)
        self.assertLess(json.loads(boundary['q_working_bounds'])[0],.95)
        self.assertEqual(boundary['qualified_confidently_wrong'],'False')
        oracle = [r for r in actions if r['oracle']=='True' and r['truth_feasible']=='False']
        self.assertEqual((len(oracle),sum(map(ok,oracle)),sum(r['qualified_confidently_wrong']=='True' for r in oracle if ok(r))), (9,8,2))
        sbc = json.loads(gzip.decompress((ev/'SBC_VALIDATED_COMPACT.json.gz').read_bytes()))
        self.assertEqual(collections.Counter(r['verdict'] for r in sbc['families']),
            {'NO_DETECTED_DEPARTURE_AT_RESOLUTION':14,'INCONCLUSIVE':2})
        self.assertEqual(sum(r['N_ambiguous_eligible'] for r in sbc['families']),22)
        self.assertEqual(sum(r['N_rank_eligible'] for r in sbc['families']),512)
        self.assertTrue(all(r['N_generated']==32 for r in sbc['families']))

    def test_theorems_equations_title_and_authorship_preserved(self):
        base = read(ROOT/'research/manuscript_post_b3/evidence/source-inputs.json')
        patterns = [r'\$[^$]*\$', r'\\\[.*?\\\]',
                    r'\\begin\{(theorem|prop|proposition|equation|align\*?)\}.*?\\end\{\1\}']
        checked = 0
        names = [r['path'] for r in base['protected_files']] + base['allowed_current_paper']
        for name in names:
            if not (name.startswith('paper/') and name.endswith('.tex')):
                continue
            before = subprocess.check_output(['git','show',base['baseline']+':'+name],cwd=ROOT,text=True)
            after = (ROOT/name).read_text()
            for pattern in patterns:
                self.assertEqual([m.group() for m in re.finditer(pattern,before,re.S)],
                                 [m.group() for m in re.finditer(pattern,after,re.S)],name)
            for pattern in [r'\\title\{[^\n]+',r'\\author\{[^}]*\}']:
                self.assertEqual(re.findall(pattern,before),re.findall(pattern,after),name)
            checked += 1
        self.assertGreaterEqual(checked,15)

if __name__ == '__main__':
    unittest.main()
