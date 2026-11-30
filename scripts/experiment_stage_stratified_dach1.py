"""
Stage-stratified DACH1 methylation analysis (CESC, TCGA).

Spec: docs/stage_analysis_spec.md (pre-registered rules and decisions).
This is a prespecified stratified follow-up on the discovery cohort. It is NOT
replication or validation.

Built in steps, run one at a time:
  --step A   fetch + cache + collapse FIGO stage
  --step B   join to molecular data + all guards (no statistics)
  (C-D are added after Step B is reviewed)

Do NOT add a Fisher r-to-z or any other early-vs-late difference test here.
With n=196 early vs n=57 late at rho~-0.25, a significant early result beside a
null late result is the EXPECTED outcome of unequal sample size, not evidence
of stage dependence (spec, "The trap"). If a difference test is ever wanted,
use an external cohort.
"""

import argparse
import json
import re
import sys
from collections import Counter
from datetime import date
from pathlib import Path

REPO = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(REPO))

# Use the OS trust store for TLS (keeps certificate verification ON). The pinned
# certifi bundle on this machine (SSL_CERT_FILE) is stale and rejects cbioportal.org.
try:
    import truststore

    truststore.inject_into_ssl()
except ImportError:  # optional; falls back to the default bundle
    pass

import cbioportal_client as cbp  # noqa: E402

# ---------------------------------------------------------------------------
# Pre-registered rules (spec "Pre-registered rules" + "Decisions recorded
# before any run, 2026-11-30"). Fixed before any result; do not change after.
# ---------------------------------------------------------------------------
PREREG = {
    "study_id": "cesc_tcga",                 # legacy study; PanCanAtlas has no FIGO stage
    "stage_attribute": "CLINICAL_STAGE",
    "n_stage_patients_expected": 300,
    "expected_collapsed_counts": {"I": 163, "II": 70, "III": 46, "IV": 21},
    "n_input_rows_expected": 253,
    "min_matched": 240,
    "min_stage_I_matched": 120,
    "min_stratum_n": 100,
    "primary_stratum": "I",
    "primary_targets": ["CADM1", "ESR1", "SLIT2"],
    "exploratory_targets": ["EDNRB"],
    "alpha": 0.05,
    "bonferroni_planning_alpha": 0.05 / 3,
    "seed": 20261124,  # reserved for future permutation/null extensions; nothing here is stochastic
    "raw_cache": REPO / "revision_checks" / "stage_cesc_raw.json",
    "stage_csv": REPO / "revision_checks" / "stage_cesc.csv",
    "molecular_csv": REPO / "dach1_partial_corr_cesc.csv",
    "purity_csv": REPO / "revision_checks" / "purity_absolute_cesc.csv",
    "unmatched_csv": REPO / "revision_checks" / "stage_join_unmatched.csv",
    "primary_tumour_code": "01",  # TCGA sample-type code for primary solid tumour
}

# Longest first so "IIIB" is not caught by the "II" rule.
_STAGE_ORDER = ["IV", "III", "II", "I"]


class StageError(Exception):
    """Hard failure: stage data does not match the pre-registered expectation."""


def normalise_stage(raw: str) -> str:
    s = re.sub(r"\s+", " ", str(raw).strip()).upper()
    s = re.sub(r"^STAGE\s*", "", s)
    return s


def collapse_stage(raw: str) -> str | None:
    """Return 'I'|'II'|'III'|'IV' by longest-first Roman-numeral prefix, else None."""
    s = normalise_stage(raw)
    for roman in _STAGE_ORDER:
        if s.startswith(roman):
            rest = s[len(roman):]
            # Next char must not extend the numeral (e.g. 'I' must not take 'IV'/'II').
            if rest and rest[0] in "IV":
                continue
            return roman
    return None


def fetch_stage_raw() -> tuple[list, str]:
    """Fetch (once) and cache the raw cBioPortal response. Never re-fetch silently."""
    cache = PREREG["raw_cache"]
    if cache.exists():
        payload = json.loads(cache.read_text(encoding="utf-8"))
        return payload["data"], payload["fetched"]
    data = cbp._get(
        f"/studies/{PREREG['study_id']}/clinical-data",
        clinicalDataType="PATIENT",
        attributeId=PREREG["stage_attribute"],
        pageSize=500,
    )
    if not isinstance(data, list):
        raise StageError(f"unexpected cBioPortal response type: {type(data).__name__}")
    fetched = date.today().isoformat()
    cache.write_text(
        json.dumps({"study_id": PREREG["study_id"], "fetched": fetched, "data": data},
                   indent=1),
        encoding="utf-8",
    )
    return data, fetched


def step_a() -> None:
    rows, fetched = fetch_stage_raw()
    print(f"study={PREREG['study_id']}  fetched={fetched}  rows returned={len(rows)}")

    # Inspect BEFORE asserting: raw values with counts, plus anything odd.
    raw_counts = Counter(r.get("value") for r in rows)
    print("\nRaw stage values (before collapse):")
    for v, n in sorted(raw_counts.items(), key=lambda kv: str(kv[0])):
        print(f"  {v!r:14} {n}")

    pids = [r["patientId"] for r in rows]
    dup = [p for p, n in Counter(pids).items() if n > 1]
    missing = [r["patientId"] for r in rows if not str(r.get("value") or "").strip()]
    unmatched = [(r["patientId"], r.get("value")) for r in rows
                 if str(r.get("value") or "").strip() and collapse_stage(r["value"]) is None]
    print(f"\nDistinct patients: {len(set(pids))}   duplicate patient rows: {len(dup)}")
    print(f"Patients with stage missing: {len(missing)}")
    print(f"Values matching none of the four strata: {len(unmatched)} {unmatched[:10]}")

    table = []
    for r in rows:
        v = r.get("value")
        c = collapse_stage(v) if str(v or "").strip() else None
        table.append((r["patientId"], v, c))

    collapsed = Counter(c for _, _, c in table if c)
    print("\nCollapsed distribution vs spec expectation:")
    exp = PREREG["expected_collapsed_counts"]
    for k in ["I", "II", "III", "IV"]:
        print(f"  {k:4} got {collapsed.get(k, 0):4}  expected {exp[k]}")
    total = sum(collapsed.values())
    print(f"  sum  got {total}  expected {PREREG['n_stage_patients_expected']}")

    # Write the table before asserting so a failure leaves a readable trail.
    out = PREREG["stage_csv"]
    with out.open("w", encoding="utf-8", newline="\n") as f:
        f.write("patient_id,stage_raw,stage_collapsed\n")
        for pid, raw, c in sorted(table):
            f.write(f"{pid},{raw or ''},{c or ''}\n")
    print(f"\nWrote {out.relative_to(REPO)} and cache {PREREG['raw_cache'].relative_to(REPO)}")

    # Hard assertions (named).
    if dup:
        raise StageError(f"duplicate patient rows in stage data: {dup[:5]}")
    if missing:
        raise StageError(f"{len(missing)} patients have no stage value: {missing[:5]}")
    if unmatched:
        raise StageError(f"stage values matching none of I/II/III/IV: {unmatched[:5]}")
    if total != PREREG["n_stage_patients_expected"]:
        raise StageError(f"collapsed stage counts sum to {total}, expected "
                         f"{PREREG['n_stage_patients_expected']}")
    if dict(collapsed) != exp:
        # Sum is right but the split changed upstream: stop and report, do not proceed.
        raise StageError(f"collapsed counts {dict(collapsed)} differ from expected {exp}")
    print("\nStep A OK: all stage assertions passed.")


def build_cohort():
    """Step B: join stage to molecular data and apply all hard guards.

    Returns the merged DataFrame (one row per sample, with patient_id,
    stage_collapsed, purity). Raises StageError on any guard failure.
    """
    import pandas as pd

    mol = pd.read_csv(PREREG["molecular_csv"])
    stage = pd.read_csv(PREREG["stage_csv"], dtype=str, keep_default_na=False)

    # Guard 1: 253 input rows, 253 distinct 12-char patient IDs.
    if len(mol) != PREREG["n_input_rows_expected"]:
        raise StageError(f"molecular file has {len(mol)} rows, expected "
                         f"{PREREG['n_input_rows_expected']}")
    mol["patient_id"] = mol["sample_id"].str[:12]
    if mol["patient_id"].nunique() != len(mol):
        raise StageError("patient IDs are not unique after truncation to 12 characters")
    # Identity: every barcode must be a primary tumour (sample-type code 01).
    codes = mol["sample_id"].str[13:15]
    bad = mol.loc[codes != PREREG["primary_tumour_code"], "sample_id"].tolist()
    if bad:
        raise StageError(f"{len(bad)} non-primary-tumour barcodes: {bad[:5]}")
    for t in PREREG["primary_targets"] + PREREG["exploratory_targets"]:
        if f"{t}_meth" not in mol.columns:
            raise StageError(f"target column {t}_meth absent from molecular file")

    # Guard 2: stage table holds 300 patients summing across the four strata.
    if len(stage) != PREREG["n_stage_patients_expected"] or stage["patient_id"].nunique() != len(stage):
        raise StageError(f"stage table has {len(stage)} rows / "
                         f"{stage['patient_id'].nunique()} distinct patients, expected "
                         f"{PREREG['n_stage_patients_expected']}")
    if not stage["stage_collapsed"].isin(_STAGE_ORDER).all():
        raise StageError("stage table contains a value outside I/II/III/IV")

    # Guard 3: join; matched must be >= 240, else it is an ID-format mismatch.
    merged = mol.merge(stage[["patient_id", "stage_collapsed"]], on="patient_id", how="left")
    unmatched = merged[merged["stage_collapsed"].isna()]
    unmatched[["sample_id", "patient_id"]].to_csv(
        PREREG["unmatched_csv"], index=False, lineterminator="\n")  # guard 4: write them out
    pur = pd.read_csv(PREREG["purity_csv"], index_col=0)
    merged["purity"] = merged["sample_id"].map(pur["purity"])
    matched = merged[merged["stage_collapsed"].notna()].copy()
    if len(matched) < PREREG["min_matched"]:
        raise StageError(f"only {len(matched)} of {len(mol)} samples matched a stage "
                         f"(< {PREREG['min_matched']}): likely an ID-format mismatch, not "
                         "genuine missingness; stopping")

    # Guard 5: stage I matched count before running the primary test.
    n_I = int((matched["stage_collapsed"] == PREREG["primary_stratum"]).sum())
    if n_I < PREREG["min_stage_I_matched"]:
        raise StageError(f"stage I matched count {n_I} < {PREREG['min_stage_I_matched']}")

    return matched, unmatched, merged


def step_b() -> None:
    matched, unmatched, _ = build_cohort()
    print(f"Input rows: {PREREG['n_input_rows_expected']}  (253 distinct patients, all primary tumour '01')")
    print(f"Matched to a stage: {len(matched)}   unmatched: {len(unmatched)}")
    print(f"Unmatched IDs written to {PREREG['unmatched_csv'].relative_to(REPO)}:")
    for sid in unmatched["sample_id"].tolist():
        print(f"  {sid}")
    print("\nPer-stratum n (matched), with purity available:")
    print(f"  {'stage':6} {'n':>4} {'n_purity':>9}  underpowered(n<{PREREG['min_stratum_n']})")
    for k in ["I", "II", "III", "IV"]:
        sub = matched[matched["stage_collapsed"] == k]
        print(f"  {k:6} {len(sub):>4} {int(sub['purity'].notna().sum()):>9}  "
              f"{len(sub) < PREREG['min_stratum_n']}")
    print("\nStep B OK: all join guards passed. No statistics computed.")


# ---------------------------------------------------------------------------
# Step C: statistics
# ---------------------------------------------------------------------------
POOLED_PUBLISHED = {  # spec "pooled full-cohort values" (reference only)
    "CADM1": (-0.249, 6.4e-05), "ESR1": (-0.248, 6.6e-05),
    "SLIT2": (-0.263, 2.4e-05), "EDNRB": (-0.157, 1.2e-02),
}
PURITY_K = 1  # one control variable (ABSOLUTE purity)
POWER_TARGET = 0.80  # for the minimum-detectable-rho column only
RESULT_COLS = [
    "stratum", "target", "n", "rho", "p_raw", "p_bh", "rho_purity_adj", "n_purity",
    "p_purity", "min_detectable_rho", "power_at_observed", "underpowered",
    "exploratory", "verdict",
    # extra columns (labelled; spec lists the first 14)
    "p_purity_bh", "n_purity_dropped", "df_purity", "power_at_alpha_0.0167_bonferroni_planning",
    "purity_n_dropped_note",
]


def bh_adjust(pvals):
    """Benjamini-Hochberg adjusted p-values (monotone), same order as input."""
    import numpy as np

    p = np.asarray(pvals, dtype=float)
    m = len(p)
    order = np.argsort(p)
    ranked = p[order] * m / (np.arange(m) + 1)
    ranked = np.minimum.accumulate(ranked[::-1])[::-1]
    out = np.empty(m)
    out[order] = np.minimum(ranked, 1.0)
    return out.tolist()


def spearman(x, y):
    from scipy.stats import spearmanr

    res = spearmanr(x, y)
    return float(res.statistic), float(res.pvalue)


def partial_spearman(x, y, z):
    """Partial Spearman of x,y controlling for z (k=1), with correct inference.

    Rank-transform all three, regress ranked x and ranked y on ranked z, correlate
    the residuals, and test with df = n - 2 - k. scipy's pearsonr p-value on the
    residuals assumes df = n - 2 and is anti-conservative here, so it is NOT used.
    """
    import numpy as np
    from scipy.stats import rankdata, t as tdist

    n = len(x)
    rx, ry, rz = rankdata(x), rankdata(y), rankdata(z)
    A = np.column_stack([np.ones(n), rz])
    ex = rx - A @ np.linalg.lstsq(A, rx, rcond=None)[0]
    ey = ry - A @ np.linalg.lstsq(A, ry, rcond=None)[0]
    r = float(np.corrcoef(ex, ey)[0, 1])
    df = n - 2 - PURITY_K
    assert df == n - 3, f"partial-correlation df must be n-2-k; got {df} for n={n}"
    t = r * (df / (1.0 - r * r)) ** 0.5
    p = float(2.0 * tdist.sf(abs(t), df))
    return r, p, df


def power_and_mdr(rho, n, alpha, k=0):
    """Fisher-z approximation. Returns (power at |rho|, min detectable |rho| at 80% power)."""
    import numpy as np
    from scipy.stats import norm

    if n - 3 - k <= 0:
        return float("nan"), float("nan")
    se = (n - 3 - k) ** 0.5
    za = norm.ppf(1 - alpha / 2)
    power = float(norm.cdf(abs(np.arctanh(rho)) * se - za))
    mdr = float(np.tanh((za + norm.ppf(POWER_TARGET)) / se))
    return power, mdr


def _fmt(v):
    return "" if v is None else (f"{v:.10g}" if isinstance(v, float) else str(v))


def analyse(matched, merged_all):
    """Compute every row of the results table. Deterministic; no randomness."""
    import numpy as np

    primary = PREREG["primary_targets"]
    exploratory = PREREG["exploratory_targets"]
    pooled_rho = {}
    for t in primary + exploratory:
        pooled_rho[t], _ = spearman(merged_all["DACH1_expr"], merged_all[f"{t}_meth"])

    strata = [("I", matched[matched["stage_collapsed"] == "I"]),
              ("II", matched[matched["stage_collapsed"] == "II"]),
              ("III", matched[matched["stage_collapsed"] == "III"]),
              ("IV", matched[matched["stage_collapsed"] == "IV"]),
              ("pooled_all_253", merged_all)]
    rows = []
    for name, df in strata:
        under = len(df) < PREREG["min_stratum_n"]
        reference = name == "pooled_all_253"
        stratum_rows = []
        for t in primary + exploratory:
            col = f"{t}_meth"
            rho, p = spearman(df["DACH1_expr"], df[col])
            sub = df.dropna(subset=["purity"])
            prho, pp, pdf = partial_spearman(sub["DACH1_expr"].to_numpy(),
                                             sub[col].to_numpy(), sub["purity"].to_numpy())
            pw, _ = power_and_mdr(pooled_rho[t], len(df), PREREG["alpha"])
            pw_b, _ = power_and_mdr(pooled_rho[t], len(df), PREREG["bonferroni_planning_alpha"])
            _, mdr = power_and_mdr(pooled_rho[t], len(df), PREREG["alpha"])
            stratum_rows.append({
                "stratum": name, "target": t, "n": len(df), "rho": rho, "p_raw": p,
                "p_bh": None, "rho_purity_adj": prho, "n_purity": len(sub), "p_purity": pp,
                "min_detectable_rho": mdr, "power_at_observed": pw,
                "underpowered": bool(under), "exploratory": t in exploratory,
                "verdict": "not_interpreted", "p_purity_bh": None,
                "n_purity_dropped": len(df) - len(sub), "df_purity": pdf,
                "power_at_alpha_0.0167_bonferroni_planning": pw_b,
                "purity_n_dropped_note": "",
            })
        # Two independent BH families (primary targets only; EDNRB outside both).
        prim = [r for r in stratum_rows if not r["exploratory"]]
        for r, adj in zip(prim, bh_adjust([r["p_raw"] for r in prim])):
            r["p_bh"] = adj
        for r, adj in zip(prim, bh_adjust([r["p_purity"] for r in prim])):
            r["p_purity_bh"] = adj
        # Verdict: only strata with n >= min_stratum_n get one; reference rows never do.
        if not under and not reference:
            for r in prim:
                unadj = r["rho"] < 0 and r["p_bh"] < PREREG["alpha"]
                adj = r["rho_purity_adj"] < 0 and r["p_purity_bh"] < PREREG["alpha"]
                r["verdict"] = "pass" if (unadj and adj) else "fail"
        rows.extend(stratum_rows)
    return rows, pooled_rho


def step_c() -> None:
    matched, _, merged_all = build_cohort()
    rows, pooled_rho = analyse(matched, merged_all)

    out = REPO / "revision_checks" / "stage_stratified_results.csv"
    with out.open("w", encoding="utf-8", newline="\n") as f:
        f.write(",".join(RESULT_COLS) + "\n")
        for r in rows:
            f.write(",".join(_fmt(r[c]) for c in RESULT_COLS) + "\n")

    print("Partial-Spearman df used = n - 2 - 1 per row (asserted); BH: unadjusted and "
          "purity-adjusted are two separate families of 3; EDNRB outside both.\n")
    print(f"{'stratum':15}{'target':7}{'n':>4}{'rho':>8}{'p_raw':>10}{'p_bh':>9}"
          f"{'rho_adj':>9}{'n_pur':>6}{'p_adj_bh':>10}  {'pw.05':>6}{'pw.0167':>8}  verdict")
    for r in rows:
        flag = "  [exploratory]" if r["exploratory"] else ""
        flag += "  [underpowered]" if r["underpowered"] else ""
        bh = "" if r["p_bh"] is None else f"{r['p_bh']:.4g}"
        pbh = "" if r["p_purity_bh"] is None else f"{r['p_purity_bh']:.4g}"
        print(f"{r['stratum']:15}{r['target']:7}{r['n']:>4}{r['rho']:>8.3f}{r['p_raw']:>10.3g}"
              f"{bh:>9}{r['rho_purity_adj']:>9.3f}{r['n_purity']:>6}{pbh:>10}  "
              f"{r['power_at_observed']:>6.2f}{r['power_at_alpha_0.0167_bonferroni_planning']:>8.2f}  "
              f"{r['verdict']}{flag}")

    print("\nPooled reference (all 253) vs published:")
    for r in rows:
        if r["stratum"] == "pooled_all_253":
            pr, pp = POOLED_PUBLISHED[r["target"]]
            print(f"  {r['target']:6} rho {r['rho']:.3f} (published {pr})  "
                  f"p {r['p_raw']:.2g} (published {pp:.2g})")
    print("\nNote: no early-vs-late difference test is computed, by design (see module "
          "docstring).")
    print(f"Wrote {out.relative_to(REPO)}")


def render_results(rows) -> str:
    lines = [",".join(RESULT_COLS)]
    for r in rows:
        lines.append(",".join(_fmt(r[c]) for c in RESULT_COLS))
    return "\n".join(lines) + "\n"


def _git_describe() -> str:
    import subprocess

    try:
        return subprocess.run(["git", "describe", "--tags", "--always", "--dirty"],
                              cwd=REPO, capture_output=True, text=True, check=True).stdout.strip()
    except Exception as e:  # provenance only; never affects results
        return f"unavailable ({e})"


def step_d() -> None:
    """Write results + report, then recompute and confirm the results are identical.

    The provenance header lives only in the report, so the idempotence check
    (results file only) is unaffected by run metadata.
    """
    import numpy as np
    import scipy

    matched, unmatched, merged_all = build_cohort()
    rows, _ = analyse(matched, merged_all)
    text = render_results(rows)
    res_path = REPO / "revision_checks" / "stage_stratified_results.csv"
    res_path.write_text(text, encoding="utf-8", newline="\n")

    # Idempotence: recompute from the cached inputs and compare the results text.
    rows2, _ = analyse(*build_cohort()[::2])
    if render_results(rows2) != text:
        raise StageError("results are not identical on a second computation")

    fetched = json.loads(PREREG["raw_cache"].read_text(encoding="utf-8"))["fetched"]
    per_stratum = {k: int((matched["stage_collapsed"] == k).sum()) for k in _STAGE_ORDER[::-1]}

    def row(stratum, target):
        return next(r for r in rows if r["stratum"] == stratum and r["target"] == target)

    md = []
    md.append("# Stage-stratified DACH1 methylation analysis (CESC) - report\n")
    md.append("## Provenance\n")
    md.append(f"- Orchestra repo: `git describe --tags --always --dirty` = `{_git_describe()}`")
    md.append(f"- cBioPortal study: `{PREREG['study_id']}` (legacy), attribute "
              f"`{PREREG['stage_attribute']}`, stage data fetched {fetched} (cached, not re-fetched)")
    md.append(f"- scipy {scipy.__version__}, numpy {np.__version__}")
    md.append(f"- Seed: {PREREG['seed']}. Reserved for future permutation/null-model extensions; "
              "nothing in this analysis is stochastic, so the seed does not affect any result.")
    md.append(f"- Matched cohort: {len(matched)} of {len(merged_all)} samples "
              f"(unmatched IDs: `revision_checks/stage_join_unmatched.csv`)")
    md.append("- Per-stratum n used: " + ", ".join(f"stage {k} = {v}" for k, v in per_stratum.items()))
    md.append("")
    md.append("## Status\n")
    md.append("Prespecified stratified follow-up on the discovery cohort. It is **not** replication "
              "or validation: stage I is a subset of the cohort in which the pooled association was "
              "found. Findings are descriptive and computationally derived (bulk tumour data).\n")
    md.append("## Pre-registered rule\n")
    md.append("Stage I only; CADM1 (lead), ESR1, SLIT2; Spearman two-sided; a target passes only if "
              "(a) rho < 0 with BH p < 0.05 across the 3 targets AND (b) the purity-adjusted partial "
              "Spearman (ABSOLUTE purity, df = n - 2 - 1) keeps the sign with BH p < 0.05 across its "
              "own separate family of 3. EDNRB is exploratory and outside both families. Strata with "
              "n < 100 get `not_interpreted`. No stage-comparison test was performed (see below).\n")
    md.append("## Stage I result (primary)\n")
    md.append("| Target | n | rho | p (raw) | p (BH) | purity n | rho (purity-adj) | p (purity, BH) | Verdict |")
    md.append("|---|---|---|---|---|---|---|---|---|")
    for t in PREREG["primary_targets"]:
        r = row("I", t)
        lead = " (lead)" if t == "CADM1" else ""
        md.append(f"| {t}{lead} | {r['n']} | {r['rho']:.3f} | {r['p_raw']:.3g} | {r['p_bh']:.3g} | "
                  f"{r['n_purity']} | {r['rho_purity_adj']:.3f} | {r['p_purity_bh']:.3g} | {r['verdict']} |")
    e = row("I", "EDNRB")
    md.append(f"| EDNRB (exploratory) | {e['n']} | {e['rho']:.3f} | {e['p_raw']:.3g} | - | "
              f"{e['n_purity']} | {e['rho_purity_adj']:.3f} | - | not_interpreted |\n")
    passed = [t for t in PREREG["primary_targets"] if row("I", t)["verdict"] == "pass"]
    md.append(f"**Summary:** {len(passed)} of 3 primary targets passed ({', '.join(passed) or 'none'}). "
              "CADM1, the lead target, did not pass; the relationship was not established for it in "
              "stage I under the prespecified thresholds. Do not read this as the pooled association "
              "being carried by later stages: that would be a stage-dependent claim these strata "
              "cannot support.\n")
    md.append("## Secondary strata (no verdict)\n")
    md.append("Stages II, III and IV are underpowered (n < 100) and are reported without "
              "interpretation.\n")
    md.append("| Stratum | Target | n | rho | p (raw) | rho (purity-adj) | Power at alpha 0.05 | Min detectable abs(rho) |")
    md.append("|---|---|---|---|---|---|---|---|")
    for s in ["II", "III", "IV"]:
        for t in PREREG["primary_targets"] + PREREG["exploratory_targets"]:
            r = row(s, t)
            md.append(f"| {s} | {t} | {r['n']} | {r['rho']:.3f} | {r['p_raw']:.3g} | "
                      f"{r['rho_purity_adj']:.3f} | {r['power_at_observed']:.2f} | {r['min_detectable_rho']:.3f} |")
    md.append("")
    md.append("## Pooled reference (all 253), for drift check\n")
    md.append("| Target | rho | published rho | p | published p |")
    md.append("|---|---|---|---|---|")
    for t in PREREG["primary_targets"] + PREREG["exploratory_targets"]:
        r = row("pooled_all_253", t)
        pr, pp = POOLED_PUBLISHED[t]
        md.append(f"| {t} | {r['rho']:.3f} | {pr} | {r['p_raw']:.3g} | {pp:.2g} |")
    md.append("")
    md.append("## Power\n")
    md.append("Recomputed from the actual matched counts with the Fisher-z approximation at each "
              "target's pooled |rho|, alpha 0.05 (columns `power_at_observed`) and the Bonferroni "
              "planning alpha 0.0167 (`power_at_alpha_0.0167_bonferroni_planning`, a conservative "
              "planning reference, not equivalent to BH). Stage I is n=126, smaller than the n~137 "
              "the spec projected.\n")
    md.append("## What was deliberately not done\n")
    md.append("- No Fisher r-to-z or other early-vs-late difference test. At n=196 early vs n=57 late "
              "and rho~-0.25, a significant early result beside a null late result is the expected "
              "outcome of unequal sample size, not evidence of stage dependence.")
    md.append("- No claims about CIN lesions, detection or screening performance; TCGA holds no "
              "pre-invasive samples.\n")
    md.append("Wet-lab confirmation is required for any biological interpretation.\n")
    (REPO / "revision_checks" / "stage_stratified_report.md").write_text(
        "\n".join(md), encoding="utf-8", newline="\n")
    print("Wrote revision_checks/stage_stratified_results.csv and stage_stratified_report.md")
    print("Idempotence (in-process recompute): identical.")


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--step", required=True, choices=["A", "B", "C", "D"])
    args = ap.parse_args()
    try:
        if args.step == "A":
            step_a()
        elif args.step == "D":
            step_d()
        elif args.step == "C":
            step_c()
        elif args.step == "B":
            step_b()
    except StageError as e:
        print(f"\nHARD FAILURE: {e}", file=sys.stderr)
        return 2
    return 0


if __name__ == "__main__":
    sys.exit(main())
