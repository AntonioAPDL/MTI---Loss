# B3 pre-execution verification

The passing preflight has114 distinct tests:99 unchanged B2R checks plus15
focused B3 checks. A first114-test attempt had one descriptive metadata failure:
inherited SBC g had no mean-limit field, so its legacy benchmark displayed true
rather than comparing against .02. The display now compares .02 explicitly;
all99 inherited checks passed in both attempts. Failures/logs/cost retained.

The15 new checks cover local progression/systemic safety, no64h stopping gate,
80h reservation+delivery, fixed primary SBC length independent of mean/CDF/q,
full-denominator interval-KS versus independent enumeration, g benchmark
nonblocking, constant q frequencies plus[0,1], action-specific exact BB
expectations, frozen prior, ordinary/oracle leakage guard and bitwise B3
checkpoint continuation. Relevant production transition/physical integration,
nested variance/grouping, extreme/remainder, rank ties, tiny posterior and
predictive oracles, emission serial/process parity are inherited checks.

Software tests do not prove MCMC exploration or population adequacy. Scientific
counts and diagnostics must come from actual102-fit execution, not these checks.
The final integrated candidate must run the full relevant release suite; its
receipt is separate from this pre-execution evidence. No C++ port/sanitizers
or broad unrelated validation is claimed. Existing B2R99 outcome unchanged.

A subsequent import smoke caught a stale import while removing the unused new
copy of the old power runner. The import was removed, all15 focused tests passed
before launch, and that failure log remains private. No stochastic fit had begun.
