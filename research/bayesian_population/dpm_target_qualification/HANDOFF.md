# Handoff: authorized theory/engineering stage

Repository: `/home/jaguir26/projects/interval-coverage/MTI-Jerez/repos/MTI-STAGE16`
on `jerez.be.ucsc.edu`. Public remote:
`https://github.com/AntonioAPDL/MTI---Loss.git`. Research branch:
`research/mti-dpm-target-qualification`; intended verified delivery includes main.
The final remote SHA is recorded by the final Git readback and private publication
receipt; source checkpoint/tree are in the public delivery receipt. This file
cannot contain the hash of the commit containing itself.

Exact starting public main: `29e301acfde2ddd969160bc8d1953bdb275cada6`.
Protocol registration: `b4b3673`.
Author scope amendment commit: `8afd0a8`.
The brief is privately retained as IMPLEMENTATION_BRIEF.txt, SHA256
`88f3c3d8a0206f4178bbc385745ae87f4c52df7004a1b87260f1ff84db28266e`.
User's controlling instruction: **“Complete theory and engineering only; do not
launch stochastic qualification.”** All downstream phases are NOT RUN, R=0.

Stage work root:
`/data/muscat_data/jaguir26/mti_bayesian_population_runs/dpm_target_qualification_v1`.
Private status/logs/ledger: STATUS.json, usage.jsonl, test-attempts/*/tests.log,
builds/*/receipt.json, prior-integrals.json, counterexamples.json,
preservation.json, prior-archive-check.json and delivery-receipt.json.
Public compact evidence: `research/bayesian_population/evidence/dpm_target_qualification_v1`.
Environment lock records the existing venv, packages, compiler, BLAS, OS and
thread settings. No package/system installation occurred. Missing native runtime
files: `/usr/lib64/libasan.so.5.0.0`, `/usr/lib64/libubsan.so.1.0.0`.

Useful read-only commands, from repository root:

```bash
PY=/home/jaguir26/projects/interval-coverage/MTI-Jerez/scratch/venv/bin/python
"$PY" -m research.bayesian_population.dpm_target_qualification.cli status
cat /data/muscat_data/jaguir26/mti_bayesian_population_runs/dpm_target_qualification_v1/usage.jsonl
git log -6 --oneline
git status --short --branch
git ls-remote origin refs/heads/main refs/heads/research/mti-dpm-target-qualification
```

No scientific job IDs were submitted, no scientific supervisor exists, and no
scientific workers are active or queued. Do not wait for an automatic study or
resume old failed jobs. Stochastic allocation is zero; the separate engineering
ceiling is 2 CPU-hours including all failed attempts and 300 seconds of
conservative administrative allowance. Exact final CPU and memory/disk telemetry
are in resource-final.json. Ledger entries with waited-child CPU charge that
CPU once; internal old test ledgers are not added a second time. No stochastic
study seed namespaces/DGP hashes exist because no new study was registered or
generated. Deterministic config and source hashes are in config/source-lock;
these do not constitute a production scientific lock.

Completion evidence: 130 distinct top-level checks, new proof PDF (9 pages),
private builds of original manuscript (17 pages) and supplement (14 pages),
all 562 original current files' bytes/modes, Stage16 checksum set and 62,920
old completed manifests / 210,834 unique old payloads checked. Historical483
protection is an exact subset. Companions remain clean at:

- RQR-GIBBS `150a7b7d8da2ebba61fed66674c8a044e550c33d`.
- MTI-EXTENSIONS `488d072507f977362ba6c2890e02692e81df9d72`.

Prior archives, both rehashed against verified receipts:

1. `/data/muscat_data/jaguir26/mti_bayesian_population_runs/archives/mti-extended-dpm-v1-20261217.tar.gz`,
17,428,470,392 bytes, SHA256
`6bc3c858dfa8fd2aa0cb0d4adfa589a098a9c7310872af38f2cfbb5da529439f`,
source `7d5f231707d3dc55da56fc9382e88a3b35db0e60`.
2. `/data/muscat_data/jaguir26/mti_bayesian_population_runs/minimax_followup_v1/mti-sharp-minimax-v1-20261218.tar.gz`,
9,285,360 bytes, SHA256
`dbf54c60925695f581b8c3a9677b8205e272c5e9c06686fe038281cfb20ccb14`,
source `b28af580bad804f10f59b2ea7387f60670a0c11f`.

New incremental artifact:
`/data/muscat_data/jaguir26/mti_bayesian_population_runs/dpm_target_qualification_v1/mti-target-theory-engineering-v1-20261218.tar.gz`.
Its exact bytes/SHA/source/tree/member count are in the public/private
delivery-receipt.json. All member hashes, lengths and filesystem modes are
read back; fresh offline Git recovery verifies its source tree and all protected
562 file bytes. It contains a thin bundle above b28af580, opt-in source snapshot,
compact evidence, brief, ledger snapshot and full rechecked historical manifest
index. No old raw populations, 16GiB archive or copyrighted primary PDFs are
duplicated. Final publication/resource metadata is a later Git commit, explicitly
outside this source artifact; main contains that metadata too.

Exact offline recovery structure, in a **new empty** directory after checking
the three archive SHA256 values against their receipts:

```bash
tar -xzf /data/muscat_data/jaguir26/mti_bayesian_population_runs/archives/mti-extended-dpm-v1-20261217.tar.gz mti-extended-dpm-v1/work/source-history.bundle
tar -xzf /data/muscat_data/jaguir26/mti_bayesian_population_runs/minimax_followup_v1/mti-sharp-minimax-v1-20261218.tar.gz
tar -xzf /data/muscat_data/jaguir26/mti_bayesian_population_runs/dpm_target_qualification_v1/mti-target-theory-engineering-v1-20261218.tar.gz
git init recovered
git -C recovered fetch ../mti-extended-dpm-v1/work/source-history.bundle HEAD:refs/heads/historical-base
git -C recovered fetch ../mti-sharp-minimax-v1/stage-history.bundle refs/heads/research/mti-sharp-minimax:refs/heads/minimax-base
git -C recovered fetch ../mti-target-theory-engineering-v1/stage-history.bundle refs/heads/research/mti-dpm-target-qualification:refs/heads/recovered
git -C recovered checkout --detach recovered
git -C recovered fsck --full
```

This sequence was exercised using authenticated local bundle copies and the
new archive readback, without network, in `offline-repository`. Old raw datasets
are restored separately only if rerunning original regressions; source restoration
does not regenerate or refit missing banks. New source tools and test reproduction
commands are in README.md. Use a fresh output root to preserve failed attempts.

Remaining scientific work is precise: independent human proof/priority review;
external scale/tail prior elicitation and predictive plausibility criteria;
candidate-specific posterior consistency conditions if making that claim;
production sampler/global functional certificates; own-model SBC and independent
exploration/precision; a new paired pilot and powered independent confirmation.
These are deliberately unrun research, not unfinished authorized jobs. Literature
full-text access for Nieto-Barajas/Cabras remains limited as recorded. Scope
amendments never turn diagnostic or software fixtures into validation datasets.
Do not tune to the historical 192, reopen Stage16, change BB defaults or put this
analytical prior into the article without subsequent scientific review.
