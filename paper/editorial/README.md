# Integrated manuscript revision

[Article](artifacts/MTI_Manuscript.pdf) · [Validation](verification.json)

Seven main sections present the statistical target, inference, reporting comparisons and sand application. Appendices A–E collect geometry and weighted optimization, asymptotic proofs, stability and counterexamples, reliability proofs, and additional simulation results. One bibliography serves both the text and appendices. The complete coverage table carries the critical-allowance results formerly shown twice. Computational records remain in the repository.

### Appendix review

A retains the convex-order characterization, admissible shifts, weighted score equations and fixed-shift inference supporting Sections 2–3. B retains each step from the marked quantile bound through localization and the conditional bootstrap limit. C supplies transport and minimizer bounds and the counterexamples delimiting width and endpoint stability.

D keeps the maximin and rank proofs, the smooth-density example, threshold table and adaptive content scan. The full absolute-allowance and independently trained anchor arguments moved to [the archive](../../research/manuscript_stage_a/editorial_archive/reliability_variants.tex). Their scope and conclusions remain in D. Neither derivation enters the standardized reliability proof.

E keeps population specifications and the gap figure, complete coverage table, randomized rule and paired table with confidence-bound calculations, adverse Below analysis, and retrospective adaptive and fixed-rank comparisons. The paired table gives exact estimates and width bounds for all 15 laws. Its companion plot, including the individual reliability lower bounds, remains available [in the repository](reporting.pdf). The root Overleaf entry point compiled to the same page-layout text as the canonical article.

Two independent clean builds agreed byte for byte. All 35 pages were inspected. The final log contains one underfull line in the asymptotic proof. All ten verification commands passed, including 17 unit tests and reproduction of the 1,304-row numerical ledger. All 34 frozen checksums passed. The preceding two-document release is available at commit 8dd574e8eda229eb9a6903b0b78fe226d3727ad4.

Before submission, coauthors should independently review localization and the conditional bootstrap argument in Appendix B, the maximin quantifiers and containment bounds in Appendix D, and priority for the coupled endpoint limits and joint reliability formula.
