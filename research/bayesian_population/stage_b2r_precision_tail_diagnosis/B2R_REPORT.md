# Stage B.2R — estimator-specific posterior and tail investigation

Report generated 2026-12-20T23:02:32.990291-05:00. Actual sampling source `1707e9dcc3ba8028cf7eceaf04508cfc42a2a547`; frozen config SHA256 `16d7d1a31fc5141414ff680f02fbf5c198ee8f0c6eed468d319e4d178c7783c8`.

The analytical-A prior and B2 transition are unchanged. Historical B2 remains UNRESOLVED with its original zero scientific counts. This is a separate prospectively registered estimator-specific study. All971 starting tracked paths, Stage16, main manuscript/supplement and companion work are preserved.

| Gate | Actual status |
|---|---|
| R0 | PASS |
| R1 | PASS |
| R2 | UNRESOLVED |
| R3 | NOT RUN |
| R4 | NOT RUN |
| R5 | NOT ESTABLISHED |
| R6 | Final external acceptance receipt (HANDOFF.md) |

## What caused the prior stop and what changed

B2 positive-central n8 full tail-M2 arithmetic-mean MCSE .027592 exceeded .020; old RB .007142 agreed in expectation. Largest1% of squared deviations contributed94.9% of raw variance. Fresh B2R integrates occupied theta conditional on v/partition/actual g, and uses that RB as primary for linear posterior means. Four full populations per outer state improve grouped nonlinear/event/CDF summaries; they do not multiply outer ESS. Genuine first-inner populations alone supply ranks. No raw-mean criterion was relaxed retrospectively; old B2 is untouched.

Independent physical density checks, nested stationary variance toys, conditional-mean/draw distinctions, seeds/continuation and65 inherited tests pass. The known correct data-dependent conjugate toy has p=.7389; known wrong prior-only toy p<1e-100. These are software checks, not DPM scientific SBC.

The release suite has 99 distinct tests, zero failures/errors/skips in the passing version. A prior97-test attempt had one reused-directory fixture error; the attempt/log/cost are retained and only the fixture path was corrected. The actual45-column R wrapper smoke check and compact input reconstruction pass. No sanitizer/native port was introduced or claimed.

## Fresh posterior qualification

| ID | Domain | Status | Stored states/chain | CPU seconds | Unresolved required targets |
|---|---|---|---:|---:|---|
| B2R-Q-1-positive | positive | PASS | 1024 | 199.7 |  |
| B2R-Q-2-positive | positive | PASS | 1024 | 232.7 |  |
| B2R-Q-0-real | real | PASS | 2048 | 388.3 |  |
| B2R-Q-5-positive | positive | PASS | 2048 | 1115.2 |  |
| B2R-Q-3-real | real | PASS | 3072 | 1052.5 |  |
| B2R-Q-4-real | real | UNRESOLVED | 3072 | 1574.1 | state_g |
| B2R-Q-7-positive | positive | PASS | 2048 | 1862.2 |  |
| B2R-Q-6-real | real | UNRESOLVED | 3072 | 2658.6 | state_g |

Expectation precision and CDF/rank precision are different gates. CDF MCSE<=.01 at .05/.5/.95 is a probability-scale diagnostic; reported value bands may remain wide, especially in tails. Optional constant/unresolved q cannot support an approval claim. Tiny partition/g and predictive references are independent practical numerical oracles, not proofs of global chain exploration.

### Same saved-bank estimator comparison

| ID | Tail M2 raw1 MCSE | Nested2 MCSE | Nested4 MCSE | RB atoms MCSE | Primary RB theta MCSE |
|---|---:|---:|---:|---:|---:|
| B2R-Q-0-real | 0.00374795 | 0.00302706 | 0.00264553 | 0.00220128 | 0.00153266 |
| B2R-Q-1-positive | 0.0699078 | 0.149698 | 0.0827761 | 0.0315253 | 0.027312 |
| B2R-Q-2-positive | 0.0360032 | 0.0340063 | 0.0277915 | 0.0172709 | 0.0133956 |
| B2R-Q-3-real | 0.00508347 | 0.00409447 | 0.00344936 | 0.00300942 | 0.00249386 |
| B2R-Q-4-real | 0.0010247 | 0.000956816 | 0.000909904 | 0.000908348 | 0.000740672 |
| B2R-Q-5-positive | 0.0252565 | 0.0243224 | 0.0231966 | 0.0218336 | 0.0170535 |
| B2R-Q-6-real | 0.00385368 | 0.00363343 | 0.00331711 | 0.00326224 | 0.00320207 |
| B2R-Q-7-positive | 0.0233131 | 0.0206558 | 0.0192965 | 0.01841 | 0.0143682 |

These estimates use the same saved qualification banks and their common actual generation cost. They do not claim a measured standalone RB-only speedup or that raw arithmetic-mean precision qualifies a full distribution. Matched timing fixtures give separate actual sweep/emission costs. A/B projections condition on shared occupied atoms; theta-integrated RB removes additional noise and has different conditioning. Full block/stability results and extreme values remain in ESTIMATOR_COMPARISON.json; small-sample MCSE estimates are uncertain. More inner draws reduce conditional variance in expectation, but estimated MCSE need not decrease monotonically in one heavy-tailed finite bank: the positive n4 bank is an explicit counterexample. No extreme is clipped.

### Audit of the nuisance-state precision gate

The .02 MCSE requirement for the posterior mean of shared g is a conservative inherited registration choice, additional to direct population-functional precision. Where g Rhat/ESS pass, missing that mean-precision cutoff alone does not establish poor precision of mu/M2/C/D or an incorrect posterior target. The direct functional criteria and the nuisance criterion are reported separately. The locked gate remains in force; no outcome-informed relaxation or success-only scope change opens SBC. Its scientific necessity should be reviewed before any future protocol, rather than treating a nuisance-precision miss as evidence of tail suppression. The real n100 case also misses the independently registered state Rhat screen (1.010548 versus1.01), with g MCSE .047183 versus .020000. Reviewing the extra mean-precision criterion alone would therefore not qualify this completed panel. The real n50 case has Rhat1.005106/ESS1789.6 but g MCSE .021704. All direct required population-functional checks pass in both cases; the missing shared-state qualification remains explicit.

## Scientific own-model SBC

NOT RUN: 0/64 scientific datasets. R2 did not pass its complete locked scope; generators, engineering and synthetic power are not scientific calibration. All planned IDs/reasons retained.

Complete-rank gross-defect sensitivities over2048 experiments each are .8452,.9629,1,1 (finite experiments, not perfect detection), Bonferroni alpha .003125. The prospective0/1/2 unknown-rank menu supported0 only at min power.8. Missing/ambiguous results cannot be filtered out; their full-denominator worst-case rank bounds are reported and affected calibration unresolved. Nonsignificance never proves correctness, application adequacy or frequentist MTI reliability.

## Consequential-tail mechanisms and fixed-action usefulness

NOT RUN: 0/32 independent datasets and0/6 nonredundant oracle fits. No observed-tail recovery/suppression, mechanism attribution, confidently wrong fixed-action assessment or BB advantage is established.

Truth-only action design is informative: real[-2.5,1.7], positive exp[-2.35,2.10], body feasible versus mixture mean-infeasible; exact margins .01939/.01466, independent of fit outcomes. Main actions remain[-2,2] and exp[-2,2]. Real mixture mean .06/M2 1.3525; positive M2 9.76208486. Actual threshold probabilities .0113364/.1145312 include body tails, not epsilon=.01. Raw second-moment and centered variance shares differ. Conditional count0/1/3 strata are not unconditional iid reliability.

## Decision, limitations and next step

(a) Computationally unqualified at registered full scope; cannot judge A. Stop scientific expansion.

Practical A remains NOT ESTABLISHED without independent population, physical scale, measurement/recovery, tail and decision-cost inputs. Finite fixed integer prior moments and .8 singleton location retention do not imply practical tail adequacy; the prior cannot exactly represent infinite-fourth-moment truths. No W2 consistency, formal L2, full optimizer/contact UQ, selected-action policy, matched reliability or superiority claim. Main-paper coauthor work proceeds independently.

CPU snapshot 2.739501/64 aggregate hours, includes failed software attempts and worker/R costs; final delivery adds actual recovery and conservative administrative charges. Initial profile/refinement cap6h, delivery reserve6.4h. At most8 one-thread/nice5 workers with1 GiB AS/worker; R children inherit the limit. Largest-process RSS is not aggregate RAM. Final actual wall/disk/CPU, zero active/queued state and remote acceptance are external receipts.

No indefinite background job or automatic B3. If the relevant scientific gates fail, unused allowance is not an instruction to run more. First review the estimator/distribution distinction and the exact unresolved evidence; any new stochastic study needs its own prospective worthwhile question.
