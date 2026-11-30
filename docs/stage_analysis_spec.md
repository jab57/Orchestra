# Stage-Stratified DACH1 Methylation Analysis — Build Spec for Claude Code

Nov 24, 2026 · @Jose

## Objective

Test whether the inverse DACH1-expression / target-methylation relationship is already present in FIGO stage I cervical cancer, where n is sufficient to answer it.

One of the four targets carries more weight than the others. CADM1 is half of the validated CADM1/MAL methylation triage panel used clinically on hrHPV-positive women, and its methylation rises in step with lesion severity, reaching about 86% of CIN3 cases in combination with MAL. So DACH1 is already a candidate regulator of a gene with proven pre-invasive lead time. That is the early-detection hook, and it is why the stage I test is worth running before anything is built.

The analysis answers exactly one question: **does the relationship hold in early-stage disease on its own?** A positive result supports DACH1-associated target methylation as an early-detection candidate rather than a late-tumour phenomenon.

The analysis does **not** claim any of the following, and the build must not produce output that invites those readings:

- that the relationship strengthens or weakens with stage
- that early and late stages differ
- anything about pre-invasive disease (CIN1/2/3), which TCGA does not contain

Stage III-IV has roughly n=57 and about 46% power at the observed effect size. A null there is uninformative and must be reported as underpowered, never as a negative finding.

### Status of this analysis

This is a **prespecified stratified follow-up** on the discovery cohort. It is not independent replication and must not be described as replication or validation anywhere in the write-up.

The pooled associations were found in these same 253 patients, and stage I is a subset of them. Two consequences follow:

- Stage I contributes roughly 54% of the pooled estimate, so the stage I rho is partly a component of the pooled rho rather than an independent measurement of it. A significant pooled result raises the probability of a significant stage I result for arithmetic reasons, irrespective of biology.
- What the analysis can therefore establish is **descriptive**: whether the relationship is present in early-stage disease. It cannot establish that the relationship replicates.

The question itself is new even though the data are not — "is this present at stage I" did not generate the pooled finding — so the analysis is weaker than independent validation but not circular. State it in those terms.

If stage I does not meet the prespecified criteria, the finding to report is that the relationship was not established in stage I. Do not conclude that the pooled association is carried by later-stage samples: that is a stage-dependent claim, and the remaining strata are underpowered to support one.

## Focal-gene selection

This does not change the script, but it changes which result matters and what comes next. Record it in the spec so the reasoning is not re-derived later.

The existing 24-gene panel was selected on "recurrently silenced in cervical cancer." For an early-detection goal the criterion has to be "silenced **before** invasion, and measurable in an accessible sample." Those are different sets, and the current panel mixes them: BRCA1, PTEN and STK11 have no pre-invasive evidence, while CADM1 and MAL are validated clinical markers.

Proposed inclusion rule for any future early-detection panel. A gene qualifies only if both hold:

1. Published methylation evidence at CIN2/3, not only in invasive carcinoma.
2. A working assay in cervical scrapes or self-collected samples.

Genes from the current panels that would qualify: CADM1, MAL, JAM3, PAX1. Candidates to add from the literature: FAM19A4, miR124-2, ZNF582, SOX1.

That shrinks 24 genes to roughly 6-8, which strengthens rather than weakens the design — Fisher enrichment over a purpose-selected panel is a sharper test than over a mixed one.

### The clinical gap to aim at

Existing markers are sensitive but not specific: CADM1/MAL reports 68-87% sensitivity against 51-78% specificity for CIN3+. The unmet need is specificity, not sensitivity — too many women are referred to colposcopy unnecessarily. A regulator whose methylation adds specificity on top of the existing panel is a concrete and fundable target, and a much more defensible aim than "find early biomarkers."

This reframes the eventual question from discovery to explanation: not which new genes are early markers, but what regulates the ones already known to be, and whether that regulator is itself measurable.

### What these experiments cannot establish

The early-detection motivation is the reason for the work, not a result of it. Neither experiment establishes any of the following, and none may be stated as a finding:

- that DACH1 independently predicts CADM1 or MAL methylation
- that DACH1 improves specificity beyond existing markers
- that DACH1 can be reliably measured in cervical scrapes
- that a DACH1-based assay would improve screening performance

Improved specificity is a **future research hypothesis** that motivates the design. Write it as such.

The clinical performance figures quoted in this spec come from the literature, not from this work, and need citing wherever they appear: the CADM1/MAL sensitivity and specificity ranges from the review literature on host-cell methylation markers in cervical screening; the validated CADM1-m18/MAL-m1 panel from Hesselink et al., Clin Cancer Res 2011; the JAM3 specificity figures from the JAM3 triage study; and CIN2 regression and CIN3 progression rates from the CIN natural-history literature. Pull the exact citations before the manuscript draft rather than carrying the numbers unsourced.

## Pre-registered rules

Write these into the script as module-level constants before writing any analysis code, and do not change them after seeing a result. This mirrors the existing gate-rule discipline in `screening/`.

| Rule | Value |
| --- | --- |
| Primary stratum | FIGO stage I only |
| Primary targets | CADM1 (lead), ESR1, SLIT2 |
| Exploratory target | EDNRB (underpowered, label as such) |
| Correlation | Spearman rank, two-sided |
| Pass threshold | rho < 0 and p < 0.05 after Benjamini-Hochberg across the 3 primary targets |
| Purity adjustment | Partial Spearman on ABSOLUTE purity; must retain sign and remain p < 0.05 |
| Minimum stratum n | 100; below that the stratum is reported as underpowered and not interpreted |
| Stage comparison | Not performed |
| Random seed | 20261124, recorded in the output |

Stage I is the primary stratum because it is the only one with adequate power. Stages II, III and IV are computed and reported for completeness but are flagged `underpowered=True` in the output and carry no pass/fail verdict.

EDNRB stays in the output but outside the BH family, because including a target with 45% power in the correction would dilute the three that are adequately powered.

CADM1 stays inside the BH family alongside ESR1 and SLIT2, so the primary test is unchanged. It is named the lead target only for reporting: it is the one with pre-invasive clinical evidence, so its stage I result is the one the early-detection reading rests on. If CADM1 passes and the other two do not, that is still a reportable result and should be written up as such, not as a partial failure.

## Data sources

Three of the four inputs already exist in the repo. Only stage has to be fetched.

| Input | Source | Status |
| --- | --- | --- |
| DACH1 expression + target methylation, 253 samples | `dach1_partial_corr_cesc.csv` | In repo |
| ABSOLUTE purity, 241 samples | `revision_checks/purity_absolute_cesc.csv` | In repo |
| Extra target methylation | `revision_checks/cbioportal_extra_meth_cesc.csv` | In repo |
| FIGO stage, 300 patients | cBioPortal `cesc_tcga`, attribute `CLINICAL_STAGE` | **Fetch** |

The stage fetch, using the existing `cbioportal_client.py`:

```
GET https://www.cbioportal.org/api/studies/cesc_tcga/clinical-data
    ?clinicalDataType=PATIENT
    &attributeId=CLINICAL_STAGE
    &pageSize=500
```

Two things to know about this endpoint. Stage lives in the **legacy** `cesc_tcga` study, not `cesc_tcga_pan_can_atlas_2018` — the PanCanAtlas version has no FIGO or clinical-stage attribute at all, and its `AJCC_PATHOLOGIC_TUMOR_STAGE` returns zero rows for CESC. Cervical cancer is clinically FIGO-staged rather than pathologically staged, which is why the field is named `CLINICAL_STAGE`.

The returned values are fine-grained and must be collapsed. Expected distribution across 300 patients:

| Collapsed stage | Raw values | n |
| --- | --- | --- |
| I | Stage I, IA, IA1, IA2, IB, IB1, IB2 | 163 |
| II | Stage II, IIA, IIA1, IIA2, IIB | 70 |
| III | Stage III, IIIA, IIIB | 46 |
| IV | Stage IVA, IVB | 21 |

Collapse by prefix matching on the Roman numeral, longest first, so that `IIIB` is not matched as `II`. Assert the four counts sum to 300 and fail loudly if the upstream distribution has changed.

Cache the raw JSON response to `revision_checks/stage_cesc_raw.json` and the collapsed table to `revision_checks/stage_cesc.csv` so the analysis is reproducible without network access.

## The join

Stage comes from one study and the molecular data from another, so the join is the step most likely to fail silently.

Sample IDs in `dach1_partial_corr_cesc.csv` are sample barcodes such as `TCGA-2W-A8YY-01`. Stage is recorded per **patient**, keyed `TCGA-2W-A8YY`. Join on the first 12 characters.

All 253 rows are already one sample per patient, confirmed — 253 samples, 253 distinct patients — so no aggregation is needed. Assert this rather than assume it.

The guard, in the style of `scripts/gene_match_guard.py`:

1. Assert 253 input rows and 253 distinct 12-character patient IDs.
2. Assert the stage table holds 300 patients summing across the four collapsed strata.
3. Join, then assert the matched count is at least 240. Anything lower means an ID-format mismatch between the two studies, not genuine missingness — stop and report rather than proceeding on a partial cohort.
4. Write the unmatched IDs to the output so they can be inspected.
5. Assert stage I matched count is at least 120 before running the primary test.

These are hard assertions, not warnings. A quiet partial join would produce a plausible-looking but wrong result, which is the failure mode worth spending code on.

## Analysis steps

Run in this order. Each step writes its output before the next begins, so a failure part-way leaves a readable trail.

1. **Fetch and cache stage.** Hit the endpoint, cache raw JSON, collapse to four strata, assert the counts.
2. **Join and guard.** Apply all five assertions. Stop on any failure.
3. **Primary test.** Within stage I only, Spearman DACH1 expression against each of CADM1, ESR1, SLIT2 methylation. Report rho, raw p, BH-adjusted p, and n per pair.
4. **Purity adjustment.** Repeat as a partial Spearman controlling for ABSOLUTE purity, on the subset with purity available. Report the adjusted rho, the n, and how many samples were dropped.
5. **Secondary strata.** Same correlations in stages II, III and IV, each flagged `underpowered=True` where n is below 100. No verdict attached.
6. **Exploratory.** EDNRB in stage I, outside the BH family, flagged exploratory.
7. **Full-cohort reference.** Rerun the pooled correlation so the stage I result can be compared to the published values and any drift is visible.

### Partial Spearman: inference, not just the statistic

Step 4 is where a default library call will silently give the wrong p-value. The procedure:

1. Rank-transform all three variables: DACH1 expression, target methylation, ABSOLUTE purity.
2. Regress ranked expression on ranked purity; keep the residuals. Regress ranked methylation on ranked purity; keep the residuals.
3. Correlate the two residual vectors.

The statistic is fine. The inference is not, if taken from a default call. Two degrees of freedom are consumed by the two regressions on purity, so the correct test uses **df = n - 2 - k**, with k = 1 for a single control variable:

```latex
t = r_{partial}\sqrt{\frac{n - 2 - k}{1 - r_{partial}^{2}}}
```

Do not pass the residuals to `scipy.stats.pearsonr` and use its p-value: it assumes df = n - 2 and is anti-conservative here. Compute t and the p-value explicitly, or use a partial-correlation implementation that takes the number of covariates. Assert the df used in the output.

Report per target: partial rho, raw p, n after dropping missing purity, and the number dropped.

**Two separate BH families.** Correct the three unadjusted primary targets as one family, and the three purity-adjusted targets as a second, independent family. Do not pool the six tests into one correction, and do not carry an adjusted p from one family into the other — they test the same hypothesis under different models, not six distinct hypotheses.

For reference, the pooled full-cohort values the stage I result should be read against:

| Target | rho | p | n |
| --- | --- | --- | --- |
| CADM1 | -0.249 | 6.4e-05 | 253 |
| ESR1 | -0.248 | 6.6e-05 | 253 |
| SLIT2 | -0.263 | 2.4e-05 | 253 |
| EDNRB | -0.157 | 1.2e-02 | 253 |

If a stage I rho lands materially outside this range, suspect the join before believing the biology.

## Power reference

Computed at the observed effect size of rho = -0.25, alpha = 0.05, two-sided. Projected n assumes stage availability is independent of methylation availability, at the observed 84% coverage. Have the script recompute these from the actual matched counts rather than hard-coding them.

| Stratum | Projected n | Power at alpha 0.05 | Power at alpha 0.0167 | Min detectable abs(rho), alpha 0.05 |
| --- | --- | --- | --- | --- |
| Stage I | 137 | 0.84 | 0.71 | 0.237 |
| Early (I-II) | 196 | 0.94 | 0.88 | 0.199 |
| Stage II | 59 | 0.48 | 0.31 | 0.358 |
| Late (III-IV) | 57 | 0.47 | 0.30 | 0.364 |
| Stage III | 39 | 0.33 | 0.19 | 0.436 |
| Stage IV | 18 | 0.17 | 0.08 | 0.619 |

Do not claim "80% power" without naming the calculation. Stage I reaches 0.84 at alpha 0.05 but only 0.71 under a Bonferroni planning alpha of 0.0167 for three targets. The prespecified procedure is Benjamini-Hochberg, which is less conservative than Bonferroni, so true power sits between those two figures and closer to the upper one. The Bonferroni column is a conservative planning reference only and is not equivalent to BH.

Per-target power at stage I, alpha 0.05 then 0.0167: CADM1 0.84 / 0.71, ESR1 0.83 / 0.70, SLIT2 0.88 / 0.77, EDNRB 0.45 / 0.29. Everything below stage I in the table above is underpowered on either calculation.

The purity-adjusted analysis loses samples to missing purity, leaving roughly n = 131 at stage I, which gives 0.82 at alpha 0.05 and 0.69 at 0.0167.

### The trap

The tempting next move is to compare stage I against stage III-IV and read a difference as stage dependence. The study cannot support that. With n = 196 against n = 57, detecting a real difference at 80% power requires the late rho to fall outside the range -0.60 to +0.17 — a swing of roughly 0.42 in rho.

So a significant early result beside a null late result is the **expected** outcome of unequal sample size at this effect size. It is not evidence that the relationship is stage-specific.

The script should therefore not compute a Fisher r-to-z difference test, and the output should carry a one-line note recording why, so that a later reader does not add one. If a difference test is ever wanted, the honest route is an external cohort, not this one.

## Guards and reproducibility

Match the conventions already in `revision_checks/`, so this slots into the existing methods section without special pleading.

**Hard failures.** Any of these stops the run with a non-zero exit and a named reason: stage counts not summing to 300, matched cohort below 240, stage I below 120, a stage value that matches none of the four collapsed strata, or a target column entirely absent.

**Record in the output header:**

- `git describe --tags --always --dirty` for the Orchestra repo
- the random seed, 20261124
- the date the stage data was fetched, and the cBioPortal study ID `cesc_tcga`
- scipy and numpy versions
- the matched cohort size and the per-stratum n actually used

**Do not** impute missing methylation values, drop samples on any criterion not listed in the pre-registered rules, or re-run with a different stratum definition after seeing a result. If a stratum boundary genuinely needs changing, record the original result alongside the revised one, as the earlier reverted fixes were handled.

**Probe-level check.** The existing work established that gene-level methylation betas can disagree with probe-level values. If the stage I result is weaker than the pooled result, re-check at probe level before concluding anything, using the same UCSC Xena route already used for `item3_null_all_genes_A.csv`.

**Idempotence.** The script must produce identical analytical output on a second run from the cached stage JSON. Compare the results files only, excluding the provenance header — a check that includes the run timestamp or fetch metadata will fail for reasons that have nothing to do with the analysis. Write the header to a separate block or file so the comparison stays clean.

**The random seed.** Nothing in this analysis is stochastic: Spearman, BH and the partial correlation are all deterministic. Record the seed anyway, but state in the header that it is reserved for the permutation and null-model extensions and does not affect the current results. A seed presented without that note implies a randomised step that does not exist.

### Additional data handling

**Inspect before asserting.** Fetch the stage values and print the distinct raw values with counts *before* applying the collapse. The expected distribution documented above is what the endpoint returned on 24 November 2026; treat it as a check, not a precondition. Report any value matching none of the four strata, and any patient with stage missing, rather than letting them vanish into a filter.

**Normalise stage strings** before classification: strip whitespace, collapse internal spaces, uppercase, strip a leading "STAGE". Match the Roman numeral longest-first so IIIB is not caught by the II rule.

**Verify identity.** Assert patient IDs are unique after truncation to 12 characters, and that every sample barcode carries a primary-tumour sample-type code. A metastatic or normal sample slipping into the cohort would shift the correlation without any assertion firing.

**Probe-level provenance.** For the companion experiment, record in the output: every probe ID used, the genome build, the annotation source and version, and the exact filtering criteria applied (RefGene group, CpG island status). Without these the probe selection cannot be audited, and probe selection is the step most open to challenge.

**Preserve the cache.** Keep the raw stage JSON and its original fetch date. Do not re-fetch on each run; a silent upstream change would alter results with no record of why.

### Data availability and licensing

Probe-level betas from the Xena GDC hub can be committed per-sample. Xena states it has no Data Use Agreement because it does not generate the data, and asks only to be cited; the obligation runs to the upstream source, which for this hub is open-access TCGA. GDC's open-access terms require two things: do not attempt to identify participants, and cite the dataset and repository in any publication. Both are already satisfied by current practice.

This is looser than two sources already in the repo, so it needs no new caution:

| Source | Terms |
| --- | --- |
| TCGA ARACNe networks | CC BY-NC-ND 4.0 — correctly not redistributed |
| cBioPortal files | ODbL — attribution and share-alike |
| Xena GDC hub | No data licence; citation requested |

`dach1_partial_corr_cesc.csv` already commits per-sample TCGA methylation betas, so adding DACH1 probe-level values is the same data type from a more permissive source. Drop the aggregate-only restriction for new Xena-derived files; leave the existing note on `item3_null_all_genes_A.csv` unchanged, since loosening it retroactively gains nothing.

Data-availability statement to use:

```markdown
DNA methylation (HM450) and expression data for TCGA-CESC were obtained from
cBioPortal (Cerami et al. 2012; Gao et al. 2013) and, for probe-level
methylation, from the UCSC Xena GDC hub (xena.ucsc.edu; Goldman et al. 2020).
TCGA data are open-access and used in accordance with the NIH Genomic Data
Sharing Policy. No attempt was made to identify individual participants.
```

This is a reading of the published policies, not legal advice. If the institution has a research data governance office, they are the authority.

## Outputs

Four files, under `revision_checks/`, named consistently with what is already there.

| File | Contents |
| --- | --- |
| `stage_cesc_raw.json` | Cached cBioPortal response, unmodified |
| `stage_cesc.csv` | `patient_id`, `stage_raw`, `stage_collapsed` |
| `stage_stratified_results.csv` | One row per stratum x target |
| `stage_stratified_report.md` | Human-readable summary with the provenance header |

Columns for `stage_stratified_results.csv`:

`stratum`, `target`, `n`, `rho`, `p_raw`, `p_bh`, `rho_purity_adj`, `n_purity`, `p_purity`, `min_detectable_rho`, `power_at_observed`, `underpowered`, `exploratory`, `verdict`

`verdict` takes one of three values only: `pass`, `fail`, or `not_interpreted`. Every stratum below n=100 gets `not_interpreted`, never `fail`.

### What goes in the manuscript

If stage I passes, one paragraph and one table. The claim to write is that the inverse relationship is present in stage I disease at n of roughly 137, with the purity-adjusted value beside it, and that stages II to IV were underpowered and are reported without interpretation. State explicitly that no stage comparison was performed and why.

Where CADM1 specifically passes, one further sentence is warranted and no more: that the relationship holds at stage I for a gene forming half of a clinically validated pre-invasive triage marker. Do not extend that into a claim about CIN lesions, detection, or screening performance. TCGA holds no pre-invasive samples, so nothing here speaks to lead time directly. The honest framing is that it motivates testing in a CIN-staged cohort — which is the next study, not this one.

If stage I does not meet the prespecified criteria, report exactly that: the relationship was not established in stage I under the prespecified thresholds. That is a real and reportable result. Do not extend it into a claim that the pooled association is carried by later-stage samples — that is a stage-dependent conclusion, and no stratum outside stage I has the power to support one. Deciding what to report only after seeing the number is what the pre-registered rules exist to prevent.

## Companion test: is DACH1 itself methylated?

This is a separate, smaller experiment and it decides whether the biomarker route exists at all. Run it alongside or before the stage analysis. Script name: `scripts/experiment_dach1_own_methylation.py`.

The reason it is needed: the existing finding is about DACH1 **expression**, and expression cannot be used in a screening assay — RNA degrades in cervical scrapes and intact cells are required. Every marker in this field is a methylation marker, which is why CADM1/MAL works on self-collected samples. So "DACH1 as a biomarker" means DACH1's own promoter methylation, which has not been tested.

### The circularity trap

cBioPortal's gene-level methylation values are not probe averages. For genes with multiple probes the profile uses **the probe most anti-correlated with that gene's expression**.

So testing DACH1 methylation against DACH1 expression using the cBioPortal column would be circular — the probe was selected for exactly that anti-correlation, and a negative result is impossible by construction. This test must use unselected probe-level data.

The existing published result is not affected: the CADM1 probe was selected against CADM1's own expression, not DACH1's, so DACH1 expression against CADM1 methylation is clean. One disclosure sentence in Methods covers it.

### Steps

1. **Unselected probes.** Pull DACH1's HM450 probes from the UCSC Xena GDC hub — the same route already used for `item3_null_all_genes_A.csv`. Keep promoter-region probes only: TSS1500, TSS200 or 5'UTR, within a CpG island. Do not use cBioPortal and do not use gene-level values.
2. **The gate.** Spearman each promoter probe's beta against DACH1 expression across the 253 samples. Pass if any island probe gives rho < -0.3 at p < 0.05 after BH across probes. **If this fails, stop**, and report it in these terms: no evidence of a sufficiently strong DACH1 promoter-methylation association was detected under the prespecified assay and threshold, so the proposed promoter-methylation biomarker route is not supported by this experiment. That is not proof that DACH1 expression loss is methylation-independent — a different probe set, platform or threshold could give a different answer. The mechanistic finding stands untouched either way.
3. **Module co-methylation.** Partial Spearman of DACH1 promoter beta against CADM1, ESR1 and SLIT2 beta, controlling for `burden_index`. This control is not optional: tumours with high global methylation co-methylate everything, so an unadjusted correlation here carries no information.
4. **CIN go/no-go.** GSE46306 — HM450 data on 20 normal, 18 CIN3, 6 cervical cancers. Compare DACH1 promoter beta between normal and CIN3.

### Why GSE46306 is big enough

GSE46306 is small, but the group difference a candidate marker would have to produce is large, so it is adequate as an exploratory screen. It is not a validation cohort.

| Marker quality | Cohen's d | Power in GSE46306 |
| --- | --- | --- |
| AUC 0.75 (minimum useful) | 0.95 | 0.82 |
| AUC 0.80 | 1.19 | 0.95 |
| AUC 0.85 | 1.47 | 0.99 |

Minimum detectable d at 80% power is 0.94. Two limits on how far that reasoning goes, both of which belong in the write-up:

- The AUC-to-d mapping assumes normally distributed betas with equal variance in both groups. Methylation betas are bounded and often bimodal, so treat the mapping as a rough planning guide, not a performance estimate.
- A normal-versus-CIN3 group difference is not diagnostic performance. It says nothing about threshold selection, reproducibility across platforms, or behaviour in the CIN1 and cervicitis cases that actually drive specificity.

So a null here means the experiment found no evidence of a difference large enough to be worth pursuing, under this assay and this cohort. It is not evidence that DACH1 is useless as a biomarker under all assay conditions. And a positive result is not demonstrated screening utility — it is grounds for a larger graded cohort.

### Decision table

| Step 2 (gate) | Step 4 (CIN) | What may be concluded |
| --- | --- | --- |
| Fail | not run | Promoter-methylation route not supported under this assay. Publish the mechanistic finding; do not claim methylation-independence |
| Pass | Fail | No CIN3 difference detected at this effect size. Consistent with a late event, but the cohort cannot establish timing |
| Pass | Pass | Exploratory support for a candidate marker. Next step is a graded cohort (54 normal, 50 CIN1, 40 CIN2, 42 CIN3), which remains necessary for any clinical claim |

Steps 1 to 3 run on data available today. Step 4 is roughly a day including the GEO download.

### Prompt for the companion test

```markdown
Read the "Companion test" section of docs/stage_analysis_spec.md and implement
it as scripts/experiment_dach1_own_methylation.py.

Critical: do NOT use cBioPortal gene-level methylation for DACH1. That profile
picks the probe most anti-correlated with the gene's own expression, which
makes step 2 circular. Use probe-level HM450 data from the UCSC Xena GDC hub,
the same source as revision_checks/item3_null_all_genes_A.csv.

Build in two stages, stopping after each:

Stage 1 - fetch DACH1 promoter probes, annotate each with its UCSC RefGene
  group and CpG island status, print how many island promoter probes were
  found and their beta distributions. Stop.

Stage 2 - run the gate (step 2). Report rho, raw p and BH-adjusted p per
  probe. Tell me plainly whether the gate passed. If it failed, STOP and do
  not run step 3. Word the result as "no evidence of a sufficiently strong
  association under the prespecified assay and threshold" - not as proof that
  DACH1 loss is methylation-independent. Do not look for an alternative
  threshold.

Only if the gate passes, continue to step 3 with burden_index as the
control variable.

Same guards as the stage script: hard assertions, git describe in the header,
seed recorded, byte-identical on re-run.
```

## Prompt for the stage analysis

Save this doc as `docs/stage_analysis_spec.md` in the Orchestra repo first (export to Markdown from the menu), then paste the block below. Pointing Claude Code at a file in the repo works better than pasting the whole spec into the prompt, because it can re-read it as it goes.

```markdown
Read docs/stage_analysis_spec.md and implement it as
scripts/experiment_stage_stratified_dach1.py.

First, before any code: list any methodological issues in the spec that you
think are unresolved or internally inconsistent, and explain them. Wait for
my response before proceeding.

Then, before writing any analysis code:
1. Read dach1_partial_corr_cesc.csv, revision_checks/purity_absolute_cesc.csv
   and scripts/gene_match_guard.py so you match the existing conventions.
2. Put every pre-registered rule from the spec in a PREREG dict at module
   level, and read all thresholds from it. No magic numbers inline.

Then build it in this order, stopping after each for me to check:

Step A - stage fetch only. Use cbioportal_client.py. Cache the raw JSON,
  collapse the stages by longest-prefix Roman numeral match, assert the four
  counts sum to 300. Print the distribution. Do not analyse anything yet.

Step B - the join and all five guards from the spec, as hard assertions with
  named failure messages. Print matched count, per-stratum n, and the
  unmatched patient IDs. Stop here.

Step C - the analysis. Stage I primary on CADM1/ESR1/SLIT2 with BH
  correction. Then the purity-adjusted partial Spearman: rank-transform all
  three variables, residualise on ranked purity, correlate residuals. Compute
  the p-value with df = n - 2 - 1 explicitly; do NOT take scipy pearsonr's
  p-value on the residuals, it assumes df = n - 2 and is anti-conservative.
  Assert the df used. Apply BH separately to the three unadjusted targets and
  the three purity-adjusted targets as two independent families - never pool
  the six. Then the secondary strata and EDNRB, flagged per the spec.
  Recompute power from the actual matched n, at both alpha 0.05 and the
  Bonferroni planning alpha 0.0167, and label which is which.

Step D - write the four output files, then run the script twice and diff the
  outputs to confirm byte-identical results.

Constraints:
- Do NOT compute a Fisher r-to-z or any other early-vs-late difference test.
  The spec explains why; put that reason as a comment where someone would
  otherwise add one.
- Any stratum with n below 100 gets verdict "not_interpreted", never "fail".
- Record git describe, the seed, the fetch date and library versions in the
  report header.
- If a guard fails, exit non-zero with the reason. Do not fall back to a
  partial cohort.

When all four steps pass, summarise the stage I result and tell me plainly
whether it passed the pre-registered rule. Report CADM1 on its own line as
well as within the BH family - it is the lead target. Do not soften a null.
```

The step-by-step stopping matters more than usual here. The join is the step that can fail quietly, and checking the matched counts before any correlation is computed is what stops a wrong number from reaching the report.

## Decisions recorded before any run (2026-11-30)

These resolve two ambiguities in the rules table above. They were fixed before any stage data was fetched or any correlation computed, and must not change after a result is seen.

1. **Purity-adjusted threshold.** The purity-adjusted result must keep its sign and have **BH-adjusted p < 0.05** within its own family of three (the second BH family described above), not raw p < 0.05.
2. **Overall stage I verdict.** Stage I **passes for a target only if both** the unadjusted test (rho < 0, BH p < 0.05) **and** the purity-adjusted test (same sign, BH p < 0.05 in its own family) pass. If only the unadjusted test passes, the verdict is `fail` (not established under the prespecified rule), and the purity-adjusted result is reported alongside. CADM1 is reported on its own line as the lead target, as already specified.
3. **Prerequisite check.** `burden_index` is present in `dach1_partial_corr_cesc.csv` (columns: sample_id, DACH1_expr, burden_index, CADM1_meth, ESR1_meth, SLIT2_meth, EDNRB_meth). GSE46306 group sizes (20 normal, 18 CIN3, 6 cancer) are unverified and must be checked at download before the step 4 power figures are quoted.

### Amendment to the companion test (2026-11-30, before any DACH1 promoter methylation value was viewed)

**Original rule (as written above):** DACH1 probes annotated TSS1500, TSS200 or 5'UTR AND within a CpG island (`Relation_to_UCSC_CpG_Island == "Island"`).

**Original result:** zero probes. DACH1 has 29 probes on the HM450 array (manifest v1.1, GPL13534); the 8 promoter-region probes (cg06524757, cg07061916, cg18041207 TSS200; cg11664313, cg12247968 TSS1500; cg01311064, cg16183813, cg26413827 5'UTR/1stExon) are all annotated `S_Shore`, none `Island`. The prespecified assay therefore cannot be run as originally defined. The script's hard guard stopped the run (commit 43bfb31).

**Amended rule (author-approved 2026-11-30):** promoter-region probes (TSS1500, TSS200 or 5'UTR) that are in a CpG island OR a CpG island shore (`Island`, `N_Shore`, `S_Shore`). This is annotation-only selection and, for DACH1, equals all promoter-region probes (8). The gate is unchanged: any probe with rho < -0.3 and BH p < 0.05 across the probes. Any write-up must say the original island-only rule matched no probes and that the shore-inclusive rule is an amendment, not the original design. A result under the amended rule is not a result under the prespecified rule.

### Decisions recorded before the CIN go/no-go comparison (companion test step 4; 2026-11-30, before any GSE46306 methylation value was opened)

Facts established from the GEO series matrix labels only: GSE46306 has 44 samples (HM450, all cervix): 20 normal (all HPV negative), 17 CIN3 (all HPV positive), 6 cancer (all HPV positive), and 1 sample (GSM1128506) with no disease or HPV label. The spec's "18 CIN3" does not match the labels; the unlabelled sample is excluded and named in the output, not assigned to a group.

1. **Groups compared:** 20 normal vs 17 labelled CIN3. The 6 cancers are reported as descriptive medians only, with no test.
2. **DACH1 value:** mean beta of the same 8 annotation-selected promoter probes used in Stage 1 (all 8, no selection). Per-probe results are descriptive context.
3. **Test:** two-sided Mann-Whitney U (betas are bounded and often non-normal). Report the median difference, AUC (U / (n1*n2)), Cohen's d, and the minimum detectable d at 80% power recomputed for 20 vs 17.
4. **Criterion fixed in advance:** "CIN3 difference detected" = two-sided p < 0.05 AND higher methylation in CIN3 than normal. Otherwise "no difference detected". The spec's AUC 0.75 / d 0.95 "minimum useful" reference is reported alongside but is not a pass criterion.
5. **HPV confound:** normals are all HPV negative and CIN3 all HPV positive, so a difference cannot be attributed to lesion grade rather than HPV infection. Any write-up must state this.
6. **Licensing (conservative):** raw GSE46306 files are stored outside the repo (`C:\Dev\geo_raw\GSE46306_dl\`). Only derived group-level summaries are committed, never per-sample betas. Cite Farkas et al. 2013 and accession GSE46306.

### Literature figures: unverified (note added 2026-11-30)

The clinical and literature figures in this spec were NOT verified against the primary papers and must not be quoted until they are. A quick web search on 2026-11-30 suggests:

- The CADM1-M18/MAL-M1 scrape panel paper appears to be Overmeer et al., Int J Cancer 2011;129:2218-2225, not "Hesselink et al., Clin Cancer Res 2011" as written above (authorship was ambiguous in the results; check the primary source). It reported the panel detecting 90% of CIN3 in scrapes (n=30), not the 86% quoted above, and 78% specificity with 70% sensitivity in hrHPV-positive women.
- SLIT2 has some pre-invasive evidence (a 2016 Tianjin Medical Journal pyrosequencing study of cervical scrapes, about 81% sensitivity and 83% specificity at a 6.41% cut-off, and Narayan et al. 2006 on early Slit-Robo methylation), from single small studies. The statement above that only CADM1 has pre-invasive evidence is therefore too strong.
- No study measuring ESR1 promoter methylation at CIN2/3 was found.

Before any manuscript use, pull the exact citations and numbers from the primary papers.
