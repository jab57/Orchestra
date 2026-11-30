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
    matched = merged[merged["stage_collapsed"].notna()].copy()
    if len(matched) < PREREG["min_matched"]:
        raise StageError(f"only {len(matched)} of {len(mol)} samples matched a stage "
                         f"(< {PREREG['min_matched']}): likely an ID-format mismatch, not "
                         "genuine missingness; stopping")

    # Guard 5: stage I matched count before running the primary test.
    n_I = int((matched["stage_collapsed"] == PREREG["primary_stratum"]).sum())
    if n_I < PREREG["min_stage_I_matched"]:
        raise StageError(f"stage I matched count {n_I} < {PREREG['min_stage_I_matched']}")

    # Purity (informational here; used in Step C). Index column is unnamed.
    pur = pd.read_csv(PREREG["purity_csv"], index_col=0)
    matched["purity"] = matched["sample_id"].map(pur["purity"])
    return matched, unmatched


def step_b() -> None:
    matched, unmatched = build_cohort()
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


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--step", required=True, choices=["A", "B"])
    args = ap.parse_args()
    try:
        if args.step == "A":
            step_a()
        elif args.step == "B":
            step_b()
    except StageError as e:
        print(f"\nHARD FAILURE: {e}", file=sys.stderr)
        return 2
    return 0


if __name__ == "__main__":
    sys.exit(main())
