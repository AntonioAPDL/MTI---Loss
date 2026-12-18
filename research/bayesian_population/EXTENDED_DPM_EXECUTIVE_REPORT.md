# Extended DPM v1: advisor report

Complete panel reviewed 18 December 2026. Scientific seal: 10:00:14 AM Boston
(EST); automatic reports and verification ready: 10:08:32 AM. All 192 independent
paired datasets and all12 law/sample-size cells are complete. No simulations
remain and no MTI workers are active. Archive/delivery identities are recorded
in the handoff and compact evidence's delivery receipts.

The investigation achieved useful computational progress and a reproducible
exploratory comparison. It did not qualify full optimizer-functional inference,
establish a common .95 reliability floor, or justify DPM as a new default.
Preserve the existing article and Stage16; treat this extension as research
evidence, including its negative findings.

## Complete policy results

Every cell contains 16 independent datasets. Joint success requires both true
content>=.9 and absolute standardized retained-mean displacement<=.1. Width is
in true population SD units. Results include all numerical failures, rejected
checks and Range backups. Reliability is marginal over sampling AND the
registered random multiplier exp(Uniform(-2,2)), not conditional on one scale.

| Law | n | Joint successes DPM / BB / DP | Mean width DPM / BB / DP | DPM approved / backup |
|---|---:|---|---|---|
| normal | 500 | 16 / 16 / 16 | 4.804 / 3.651 / 3.662 | 9 / 7 |
| normal | 100 | 14 / 16 / 16 | 4.298 / 4.697 / 4.779 | 12 / 4 |
| heavy | 500 | 16 / 16 / 16 | 3.830 / 5.726 / 5.924 | 15 / 1 |
| heavy | 100 | 13 / 14 / 14 | 4.906 / 5.026 / 5.029 | 13 / 3 |
| split | 500 | 16 / 16 / 16 | 5.096 / 4.734 / 4.734 | 6 / 10 |
| split | 100 | 12 / 15 / 15 | 4.801 / 4.929 / 4.951 | 4 / 12 |
| Exp | 500 | 16 / 16 / 16 | 4.353 / 3.749 / 3.785 | 15 / 1 |
| Exp | 100 | 16 / 15 / 16 | 5.151 / 5.124 / 5.136 | 4 / 12 |
| Below | 500 | 16 / 16 / 16 | 5.313 / 10.062 / 10.060 | 13 / 3 |
| Below | 100 | 10 / 11 / 11 | 5.876 / 5.909 / 5.910 | 8 / 8 |
| Mixture | 500 | 16 / 16 / 16 | 4.601 / 4.999 / 5.111 | 16 / 0 |
| Mixture | 100 | 14 / 15 / 15 | 5.827 / 5.907 / 5.941 | 8 / 8 |

Strict/Dense are available only on the five positive n500 laws; their unavailable
records remain in the export. They are not silently extended to n100 or normal.
Full comparator results and paired pointwise uncertainty are in
[evidence/report](evidence/extended_dpm_v1/report/scientific_cells.csv).
BB and direct DP are reference procedures with unqualified full-functional UQ,
not gold standards.

## What the results mean

1. **Computational improvement is real but target-specific.** Fixed-global
   collapsed Gibbs and reversible sequential split/merge passed population/state
   and independent fixed-action checks on all four archived engineering fixtures.
   Eligible split/merge attained median minimum population ESS/fit CPU second
   19.1730 versus 8.65384 for collapsed Gibbs. It was selected before generating
   these192 datasets. This is a within-DPM efficiency comparison on four
   datasets, not superiority over all samplers or BB/DP.
2. **Large-sample width gains are scenario-dependent.** All three Bayesian
   policies succeeded16/16 in each n500 cell. DPM was narrower than BB for heavy,
   Below and Mixture, and wider for normal, split and Exp. Even16/16 gives an
   exact pointwise 95% reliability interval [.79409,1]. Equal observed success
   counts do not establish matched reliability or a .95 floor.
3. **Small-sample results argue against promotion.** Every n100 DPM joint rate
   is no higher than direct DP's, and five are lower. Both normal failures and
   all four split failures were posterior-approved actions. All 12 split backups
   succeeded. Exp's16/16 relied on12 backups. Approval is not a frequentist
   guarantee; successful fallback is not evidence that the posterior solved
   the problem. These are exploratory observations, not simultaneous proof of
   one method's universal inferiority.
4. **The rare-tail result changes materially at n100.** Below has seven samples
   with no remote-component observations. DPM succeeds2/7 there, BB/DP3/7 and
   Range2/7. When at least one remote observation occurs, DPM/BB/DP succeed8/9,
   Range9/9. The unconditional counts10/16,11/16,11/16 remain primary.
   The exact-count strata are post hoc descriptions, never routing inputs.
   At n500 every sample has 3–8 remote observations; the apparent width gain
   there did not test missing-tail robustness.
5. **Full functional inference remains unresolved.** Six raw engineering
   functional flags are preserved, but their active-boundary tilt variation is
   solver noise; interpreted full passes are zero. Flat endpoint objectives
   and rare zero/positive-price events also need target-specific treatment.
   DPM functional summaries were available in84/192 cases but qualified in
   zero; errors and credible coverage are descriptive and availability-selected.
6. **There is a demonstrated arithmetic defect, not a proven universal cure.**
   Six normal cases failed at initialization through restricted-Gamma mass
   underflow; independent110-digit log masses are finite, as low as-2745.0.
   A future repair must handle log normalizers, ratios AND conditional tail
   sampling. It cannot by itself explain or cure approved split/tail failures.

## Verification and cost

Required software suites, mathematical/small-posterior oracles, detailed balance,
serial/parallel parity and checkpoint recovery passed. The optional UBSan build
is UNAVAILABLE because the host runtime is missing; it is not called a pass.
The final release gate verifies325 protected files including modes, Stage16,
both unchanged companion checkouts,62,920 completed manifests,192 data/control/
source identities,1,152 distinct actual BB/DP purpose seeds and1,344 score links.
Independent density quadrature reproduces1,120 available policy scores at 1,135
represented actions, with zero success-flag mismatches and maximum numerical
difference7.11e-15.

Charged CPU before final packaging was78.4223 hours out of 256 authorized.
The192 whole research cases used65.9377 hours; median case cost 1225.09 CPU seconds,
maximum 1902.07. These include attempted functional extraction, common overhead
and conservative interruption charges; they are not decision-only deployment
latencies. See final-resource.json for the later total including packaging.
All failed evidence and the verified same-seed recovery are retained.

## Saved-output diagnostic follow-up

The supplemental19-case review includes every approved n100 failure. Saved
posterior median SD is below both truth and sample SD in all ten. In Below
replicate 10, sample SD is 99.5% of truth but posterior median is 16.4%, despite
an observed remote value. Its selected action's estimated joint feasibility
is 99.87%, while actual content is 86.81%. This makes observed-tail representation
and prior/partition moment behavior a priority. Successful reference cases can
also underestimate spread; these post-selected findings do not isolate a cause
or establish calibration. See the supplemental saved-bank report in delivery/.

## Recommended next step

Finish immutable v1 delivery, then use the
[next-stage plan](EXTENDED_DPM_NEXT_STAGE_PLAN.md). The worthwhile parallel tasks
are a narrow numerical-kernel investigation, boundary/argmin mathematics and a
read-only adequacy analysis of saved posterior banks. They address different
questions. Do not start larger panels, prior grids, new sampler families or more
chains on unresolved solver noise.

A new comparison needs a defensible inferential target, independently qualified
implementation, an application benefit, a prospectively committed design and
an affordable allocation. Illustrative .95-floor tests against assumed .98
success need234/cell pointwise or578/cell for a36-test Bonferroni example, roughly
2225 or5497 CPU-hours at the present conservative whole-case forecast. These
are planning examples, not a registered design or permission to run them.

The completed negative findings are a useful research outcome. The evidence is
ready to discuss with coauthors; a calibrated DPM superiority claim is not.

## Final delivery verification

Verified archive source: 7d5f231707d3dc55da56fc9382e88a3b35db0e60.
Archive SHA256: 6bc3c858dfa8fd2aa0cb0d4adfa589a098a9c7310872af38f2cfbb5da529439f.
Compressed size: 16.2315 GiB; payload members:
277,918. Full member/mode/manifest readback and offline
source/frozen-reference restore pass. Final charged CPU:
79.032465 hours, within 256. Final resource and replay
receipts are in evidence/extended_dpm_v1/delivery/. Publication identities are
recorded after the authorized push in the external receipt named in the handoff.
