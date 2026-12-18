# Complete MTI extended-DPM health check

Reviewed 18 December 2026, 12:14 PM EST (Boston).
The registered investigation is complete. No MTI simulation workers or queued
simulation runs remain. Publication verification is recorded after the final
commit in the external receipt linked in the handoff.

| Component | Completed | Left | Status |
|---|---:|---:|---|
| Independent paired datasets |192/192, 100%|0|Sealed and scored|
| Law/sample-size cells |12/12|0|Six laws, n=100/500, 16 replicates each|
| Method records |1,344/1,344|0|1,120 applicable; 224 unavailable by design|
| Required software/oracle/replay checks |PASS|0 required|Optional UBSan unavailable|
| Protected files |325/325|0|Bytes and modes unchanged; Stage 16 and companions preserved|
| Independent policy-score audit |1,120/1,120|0|No success-flag mismatch; max difference 7.11e-15|
| Full optimizer-functional qualification |0 interpreted passes|Unresolved|Six raw flags preserved|
| Archive/readback/offline history |PASS|0|277,918 payload files verified|
| Charged CPU |79.032465 / 256 hours|176.967535 hours unused|Within ceiling; no new scope authorized|
| Sampled peak aggregate worker memory |6.396 GiB|—|16 workers maximum; one thread each|

Scientific study seal: **10:00:14 AM EST**, 18 December 2026.
Automatic reports and checks ready: **10:08:32 AM EST**.
Scientific elapsed time including recovery: **8 h 19 min 35.84 s**.
Archive verification and final resource accounting: complete by **12:13 PM EST**.
There is no remaining simulation ETA or reason to wait for another batch.

## Complete-result interpretation

All n=500 DPM/BB/direct-DP cells achieved 16/16 joint success. DPM mean widths
improved relative to BB on heavy, Below and Mixture, and worsened on normal,
split and Exp. Sixteen successes give an exact pointwise 95% reliability lower
bound of .79409; no common .95 floor or matched-reliability advantage follows.

| n=100 law | DPM joint /16 | BB /16 | Direct DP /16 | DPM approved / backup |
|---|---:|---:|---:|---|
| Normal |14|16|16|12 / 4|
| Heavy |13|14|14|13 / 3|
| Split |12|15|15|4 / 12|
| Exponential |16|15|16|4 / 12|
| Below |10|11|11|8 / 8|
| Mixture |14|15|15|8 / 8|

All four approved split actions failed the true mean criterion; all 12 backups
succeeded. Below has seven samples with no remote observations, with DPM joint
success 2/7 versus BB/DP 3/7. Preserve the unconditional denominators.

A post hoc saved-output review covers all ten approved n=100 failures and nine
reference successes/backups. All ten failed cases have saved posterior median
SD below both sample and true SD. In Below replicate 10, sample SD is 99.5% of
truth but posterior median SD is 16.4%, despite an observed remote value. Some
successes also underestimate spread; the finding motivates a discriminating
moment/partition analysis, not a proven causal cure. The review adds no fits.

## What to do next

Review the advisor report and detailed plan now. DPM remains a research option;
full functional inference and a calibrated policy advantage remain unresolved.
No default or manuscript was changed. BB/direct DP also retain their stated
full-functional UQ limitations.

The worthwhile parallel tasks are:
1. Numerical log-mass/ratio and conditional tail-draw repair.
2. Boundary-event, zero-price and optimizer-location/set mathematics.
3. Read-only posterior-moment and allocation diagnosis using archived banks.

Keep future versions separate. Do not launch larger panels, new prior grids,
sampler families or more chains on solver noise. A new comparison needs target
qualification, an application benefit, a prospective independent design and an
affordable allocation. Illustrative confirmation examples cost 2,225 or 5,497
CPU-hours at the current conservative whole-case forecast, well beyond the
remaining ceiling. Those examples assume .98 success and are not registered.

## Evidence

- [Advisor report](EXTENDED_DPM_EXECUTIVE_REPORT.md).
- [Detailed next-stage plan](EXTENDED_DPM_NEXT_STAGE_PLAN.md).
- [Technical evidence](EXTENDED_DPM_TECHNICAL_REPORT.md).
- [Saved-bank review](evidence/extended_dpm_v1/delivery/SAVED_BANK_REVIEW.md).
- [Archive/resource receipts](evidence/extended_dpm_v1/delivery/README.md).
- [Reproduction and exact paths](EXTENDED_DPM_HANDOFF.md).

Raw archive source: 7d5f231707d3dc55da56fc9382e88a3b35db0e60.
Archive SHA256: 6bc3c858dfa8fd2aa0cb0d4adfa589a098a9c7310872af38f2cfbb5da529439f.
Compressed size: 16.2315 GiB.
The later Git release adds final receipts and deterministic saved-bank analysis;
the packaging and final release commits are intentionally distinct.
