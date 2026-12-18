# Paired uncertainty reporting correction

The first read-only report used Student intervals on paired pilot differences.
For constant four-case differences that produced [0,0], which cannot establish
population equality or noninferiority. The preliminary report/tables are preserved
under raw report-v1; no observation, fit, prior, prediction, action, score, seed,
threshold or numerical qualification changes.

For binary paired joint success, let D in{-1,0,1}. Then |E D|<=Pr(D!=0).
The discordance count is binomial within a law. A one-sided95% exact upper
Clopper–Pearson limit u on discordance gives [-u,u] for the mean reliability
difference. With0/4 discordances, u=1-.05^(1/4)=.5271292, rather than0.
This is a pointwise conservative bound, not a simultaneous/superiority claim.
For constant paired widths, retain the observed mean difference and mark the
uncertainty interval unresolved; variable-width Student intervals stay descriptive.

Only publication.py changed after the sealed pilot, to correct uncertainty
reporting. The pilot execution commit54db1da and full source hashes are retained;
all scientific sampling/decision/scoring code and configuration are unchanged.
The broad source cache intentionally rejects those old prediction folders as a
current-source resume after a reporting-source change. Read/verify them as
historical sealed artifacts; use a fresh output root for replay. Final integration
checks test the complete current code. This reporting correction selects no
method, prior or study outcome and does not reopen any experiment.
