# Saved-population investigation

All192 registered cases were inspected without refitting. Available evidence comprises186 search banks,133 check banks,1,276 nonempty chain-banks and10,208,000 retained DPM populations. All have their original chain/draw IDs. Six cases have no retained populations because of the preserved allocation failures. Warmup and quarantined duplicate prefixes are excluded. Failed qualification does not exclude a completed saved bank from descriptive analysis.

For every retained population, the actual selected interval (including Range backups) was used to compute22 fields: content, retained first moment/mean, global mean/SD, signed standardized displacement, within/between variance, sample95th-percentile tail moments, designated gap/remote-region moments and occupied/residual-component contributions. The normalized represented finite mixture is the object queried; the omitted residual certificate is not silently discarded when asserting a qualified posterior probability. Here these are represented-population descriptions. Sample-tail and DGP gap thresholds are declared post hoc explanatory choices, not fitted cutoffs or tests.

The complete per-draw derived arrays are at the stage work root `retrospective/<case>/{search,check}.npz`; `case-review.csv` provides192 rows, including absent banks, truth, sample and posterior moments. Each case summary includes joint correlations of p,m,mu,sigma,d; these are not ratios of posterior expectations. Input manifest hashes are retained. Native endpoint-query checks cover1,276 first chain-bank draws. Independent physical-density quadrature covers one population from each of186 cases, splitting at component modes to resolve narrow peaks. All checks passed.

## The ten approved n100 failures

The table uses posterior medians from the original check bank. q is the fraction of represented populations satisfying both constraints for the selected interval; it matches the stored selected candidate q on every approved case. These are posterior probabilities under the model, not repeated-sampling reliability.

| Law / replicate | True content | True signed d | Sample SD / truth | Posterior median SD / truth | Represented q |
|---|---:|---:|---:|---:|---:|
| Below / 10 | 0.868100 | -0.062408 | 0.9954 | 0.1642 | 0.998719 |
| Mixture / 8 | 0.943443 | -0.130233 | 0.6269 | 0.4463 | 0.991094 |
| heavy / 1 | 0.946075 | -0.105273 | 0.5535 | 0.5022 | 0.992750 |
| heavy / 2 | 0.934714 | -0.103945 | 0.5459 | 0.5205 | 0.991062 |
| normal / 2 | 0.902424 | +0.104043 | 1.0049 | 0.9054 | 0.999812 |
| normal / 13 | 0.896105 | +0.004422 | 0.9221 | 0.8334 | 0.999094 |
| split / 1 | 0.884786 | -0.178953 | 0.7839 | 0.6603 | 0.992219 |
| split / 2 | 0.924820 | -0.125910 | 0.8612 | 0.6982 | 0.998031 |
| split / 8 | 0.912786 | -0.210147 | 0.6148 | 0.5347 | 0.998156 |
| split / 12 | 0.910486 | -0.160955 | 0.8830 | 0.7272 | 0.990563 |

## Evidence-based mechanism assessment

| Pattern | Direct evidence | Interpretation and what is not demonstrated |
|---|---|---|
| Below10, tail observed | Tail28.8263; sample SD/truth.99536; posterior median SD/truth.16419; posterior content median.96173 vs truth.86810; q.998719 | Demonstrated model/population mismatch despite a tail observation. Intrinsic missing-tail impossibility cannot explain this observed-tail example by itself. |
| Below10 actual allocations |256 saved checkpoints: singleton61, all100 together50, remaining sizes2–99; exact matched last-draw component parameters/weights retained | Conditional location shrinkage and broad-cluster absorption are present. Correlated checkpoints cannot estimate independent allocation frequencies or isolate causal prior effects. |
| Split approved failures4/4 | All mean failures, one also content failure; posterior median SD/truth.535–.727; positive posterior gap mass | Tail/gap/variance representation and sample variation are plausible contributors. No intervened prior or isolated kernel comparison was run. All12 n100 Split backups succeed; selecting an approved interval was not automatically beneficial. |
| Heavy approved failures2; Mixture1 | Adequate true content, mean displacement outside allowance; sample and posterior SD below truth | Observed samples already underspread, with model/decision effects superimposed. Neither sampling variation nor prior shrinkage alone is identified as the full cause. |
| Normal approved failures2 | One content failure and one mean failure; second sample SD/truth1.00485 but posterior median ratio.90545 | Finite-data uncertainty and model-dependent approval remain visible even in a simpler population. No claim all failures share the Below mechanism. |
| Below n100 zero tail observations |7 cases:2 joint successes,5 failures, including backups; with one tail6/7 succeed, with three2/2 | Missing remote information explains a structural vulnerability, not a deterministic failure theorem for the finite Below law. The minimax result quantifies an unrestricted class, not these16 cases' success rate. |
| Six absent banks | Finite exact log normalizers but old binary64 allocation underflow | Demonstrated arithmetic defect, distinct from a model-adequacy failure. New arithmetic does not change the historical outcomes. |
| n500 references | All16/16 DPM joint successes in every law, preserved | Exploratory R16 evidence; it does not qualify the old functional outputs or establish DPM superiority. |

Below10 check-bank median remote-region mass beyond100 times its measurement multiplier is4.55e-7 versus actual remote weight.01. Its median remote first and second contributions are1.61e-5 and.0005963. True remote raw contributions are about.29045 and8.4371 on that case's physical scale (computed as e*(101*s) and e*((101*s)^2+s^2)). The median gap mass between10*s and100*s is.004347, where the true Below law has no mass. Occupied components dominate first and second moments; residual atoms do not restore the lost remote contribution. Medians of component contributions need not sum to median totals.

The highlighted check-bank correlation of retained and global means is.9813, of mu and sigma.7384, and of sigma and signed d is-.7100. These joint relationships show why substituting posterior expected moments into a single standardized ratio is inadequate. All raw per-draw quantities and the complete correlations are retained.

No outcome here establishes that an alternative prior would solve the failure. Model inadequacy, posterior numerical approximation and repeated-sampling policy calibration are separate questions. The saved bank/gate status is retained for every case; no failed/unqualified bank is promoted. No new data, scientific refit, replacement interval, tuning or confirmatory experiment was generated.
