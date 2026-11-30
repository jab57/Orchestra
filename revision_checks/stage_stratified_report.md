# Stage-stratified DACH1 methylation analysis (CESC) - report

## Provenance

- Orchestra repo: `git describe --tags --always --dirty` = `v1.3.13-5-g4479b30`
- cBioPortal study: `cesc_tcga` (legacy), attribute `CLINICAL_STAGE`, stage data fetched 2026-11-30 (cached, not re-fetched)
- scipy 1.16.3, numpy 2.3.5
- Seed: 20261124. Reserved for future permutation/null-model extensions; nothing in this analysis is stochastic, so the seed does not affect any result.
- Matched cohort: 246 of 253 samples (unmatched IDs: `revision_checks/stage_join_unmatched.csv`)
- Per-stratum n used: stage I = 126, stage II = 62, stage III = 42, stage IV = 16

## Status

Prespecified stratified follow-up on the discovery cohort. It is **not** replication or validation: stage I is a subset of the cohort in which the pooled association was found. Findings are descriptive and computationally derived (bulk tumour data).

## Pre-registered rule

Stage I only; CADM1 (lead), ESR1, SLIT2; Spearman two-sided; a target passes only if (a) rho < 0 with BH p < 0.05 across the 3 targets AND (b) the purity-adjusted partial Spearman (ABSOLUTE purity, df = n - 2 - 1) keeps the sign with BH p < 0.05 across its own separate family of 3. EDNRB is exploratory and outside both families. Strata with n < 100 get `not_interpreted`. No stage-comparison test was performed (see below).

## Stage I result (primary)

| Target | n | rho | p (raw) | p (BH) | purity n | rho (purity-adj) | p (purity, BH) | Verdict |
|---|---|---|---|---|---|---|---|---|
| CADM1 (lead) | 126 | -0.111 | 0.215 | 0.215 | 119 | -0.092 | 0.323 | fail |
| ESR1 | 126 | -0.328 | 0.000178 | 0.000533 | 119 | -0.363 | 0.000162 | pass |
| SLIT2 | 126 | -0.187 | 0.036 | 0.0539 | 119 | -0.180 | 0.0762 | fail |
| EDNRB (exploratory) | 126 | -0.064 | 0.474 | - | 119 | -0.092 | - | not_interpreted |

**Summary:** 1 of 3 primary targets passed (ESR1). CADM1, the lead target, did not pass; the relationship was not established for it in stage I under the prespecified thresholds. Do not read this as the pooled association being carried by later stages: that would be a stage-dependent claim these strata cannot support.

## Secondary strata (no verdict)

Stages II, III and IV are underpowered (n < 100) and are reported without interpretation.

| Stratum | Target | n | rho | p (raw) | rho (purity-adj) | Power at alpha 0.05 | Min detectable abs(rho) |
|---|---|---|---|---|---|---|---|
| II | CADM1 | 62 | -0.342 | 0.00652 | -0.335 | 0.50 | 0.349 |
| II | ESR1 | 62 | -0.368 | 0.00324 | -0.388 | 0.49 | 0.349 |
| II | SLIT2 | 62 | -0.279 | 0.0281 | -0.277 | 0.54 | 0.349 |
| II | EDNRB | 62 | -0.197 | 0.124 | -0.252 | 0.23 | 0.349 |
| III | CADM1 | 42 | -0.454 | 0.00253 | -0.438 | 0.35 | 0.421 |
| III | ESR1 | 42 | 0.056 | 0.725 | 0.068 | 0.35 | 0.421 |
| III | SLIT2 | 42 | -0.475 | 0.0015 | -0.497 | 0.39 | 0.421 |
| III | EDNRB | 42 | -0.245 | 0.117 | -0.237 | 0.17 | 0.421 |
| IV | CADM1 | 16 | -0.753 | 0.000761 | -0.635 | 0.15 | 0.651 |
| IV | ESR1 | 16 | -0.474 | 0.0639 | -0.544 | 0.15 | 0.651 |
| IV | SLIT2 | 16 | -0.688 | 0.0032 | -0.470 | 0.16 | 0.651 |
| IV | EDNRB | 16 | -0.674 | 0.00423 | -0.409 | 0.08 | 0.651 |

## Pooled reference (all 253), for drift check

| Target | rho | published rho | p | published p |
|---|---|---|---|---|
| CADM1 | -0.249 | -0.249 | 6.38e-05 | 6.4e-05 |
| ESR1 | -0.248 | -0.248 | 6.6e-05 | 6.6e-05 |
| SLIT2 | -0.263 | -0.263 | 2.35e-05 | 2.4e-05 |
| EDNRB | -0.157 | -0.157 | 0.0123 | 0.012 |

## Power

Recomputed from the actual matched counts with the Fisher-z approximation at each target's pooled |rho|, alpha 0.05 (columns `power_at_observed`) and the Bonferroni planning alpha 0.0167 (`power_at_alpha_0.0167_bonferroni_planning`, a conservative planning reference, not equivalent to BH). Stage I is n=126, smaller than the n~137 the spec projected.

## What was deliberately not done

- No Fisher r-to-z or other early-vs-late difference test. At n=196 early vs n=57 late and rho~-0.25, a significant early result beside a null late result is the expected outcome of unequal sample size, not evidence of stage dependence.
- No claims about CIN lesions, detection or screening performance; TCGA holds no pre-invasive samples.

Wet-lab confirmation is required for any biological interpretation.
