r"""Companion test: is DACH1's own promoter methylated, and does it track DACH1 expression?

Spec: docs/stage_analysis_spec.md, section "Companion test: is DACH1 itself methylated?".

Circularity guard: cBioPortal's gene-level methylation picks, per gene, the probe most
anti-correlated with that gene's own expression, so DACH1 methylation vs DACH1 expression
from cBioPortal would be circular. This script uses UNSELECTED probe-level HM450 betas
from the UCSC Xena GDC hub and selects probes from the Illumina annotation only.

Built in stages, run one at a time:
  --stage 1   fetch DACH1 promoter probes, annotate, print beta distributions. STOP.
  --stage 2   the gate: Spearman of each promoter probe vs DACH1 expression, BH across probes.
              If it fails, STOP; step 3 (module co-methylation) is NOT run.

Probe selection rule (fixed here, from annotation only, never from expression):
  gene symbol DACH1 in UCSC_RefGene_Name with, at the SAME index in
  UCSC_RefGene_Group, one of TSS1500 / TSS200 / 5'UTR, AND
  Relation_to_UCSC_CpG_Island in {Island, N_Shore, S_Shore}  (AMENDED; original was Island only
  and matched no DACH1 probes, see the spec's amendment note).
"""
import argparse
import csv
import gzip
import subprocess
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(REPO / "scripts"))

PREREG = {
    "gene": "DACH1",
    "seed": 20261124,  # reserved for future null-model extensions; nothing here is stochastic
    "groups": ("TSS1500", "TSS200", "5'UTR"),
    # ORIGINAL rule was island only ("Island"); it matched 0 DACH1 probes (all 8 promoter
    # probes are S_Shore). Amended 2026-11-30, before any methylation value was viewed:
    # island OR shore. See docs/stage_analysis_spec.md, "Amendment to the companion test".
    "island_values": ("Island", "N_Shore", "S_Shore"),
    "n_samples_expected": 253,
    "gate_rho": -0.3,          # used in Stage 2
    "gate_alpha": 0.05,        # BH across probes, Stage 2
    "xena_dir": Path(r"C:\Dev\xena_data\cesc_dl"),
    "xena_file": "TCGA-CESC.methylation450.tsv.gz",
    "manifest": Path(r"C:\Dev\xena_data\GPL13534_HumanMethylation450_15017482_v.1.1.csv.gz"),
    "molecular_csv": REPO / "dach1_partial_corr_cesc.csv",
    "probe_csv": REPO / "revision_checks" / "dach1_promoter_probe_betas_cesc.csv",
    "annot_csv": REPO / "revision_checks" / "dach1_promoter_probes_annotation.csv",
    "gate_csv": REPO / "revision_checks" / "dach1_own_methylation_gate.csv",
}


class ProbeError(Exception):
    """Hard failure: data does not match the pre-registered expectation."""


def select_probes():
    """Select DACH1 promoter-island probes from the Illumina manifest (annotation only)."""
    out, all_dach1 = [], 0
    with gzip.open(PREREG["manifest"], "rt", encoding="latin-1") as f:
        for line in f:
            if line.startswith("IlmnID"):
                header = next(csv.reader([line]))
                break
        ix = {c: i for i, c in enumerate(header)}
        for row in csv.reader(f):
            if len(row) <= ix["UCSC_RefGene_Group"]:
                continue
            names = row[ix["UCSC_RefGene_Name"]].split(";")
            groups = row[ix["UCSC_RefGene_Group"]].split(";")
            if PREREG["gene"] not in names:
                continue
            all_dach1 += 1
            hit = [g for n, g in zip(names, groups)
                   if n == PREREG["gene"] and g in PREREG["groups"]]
            island = row[ix["Relation_to_UCSC_CpG_Island"]]
            if hit and island in PREREG["island_values"]:
                out.append({
                    "probe_id": row[ix["IlmnID"]],
                    "refgene_group": "/".join(sorted(set(hit))),
                    "cpg_island_relation": island,
                    "chr": row[ix["CHR"]],
                    "mapinfo_hg19": row[ix["MAPINFO"]],
                })
    return out, all_dach1


def fetch_betas(probe_ids, sample_ids):
    """Stream the Xena file once; keep only the selected probes and the 253 samples."""
    wanted = set(probe_ids)
    keep15 = {s: s for s in sample_ids}  # sample_id is a 15-char barcode e.g. TCGA-2W-A8YY-01
    betas, col_idx = {}, None
    path = PREREG["xena_dir"] / PREREG["xena_file"]
    with gzip.open(path, "rt", encoding="utf-8") as f:
        header = f.readline().rstrip("\n").split("\t")
        by15 = {}
        for i, c in enumerate(header[1:], start=1):  # col 0 is the probe id
            by15.setdefault(c[:15], []).append(i)
        missing = [s for s in sample_ids if s not in by15]
        if missing:
            raise ProbeError(f"{len(missing)} of {len(sample_ids)} samples absent from Xena "
                             f"file: {missing[:5]}")
        multi = {s: by15[s] for s in sample_ids if len(by15[s]) > 1}
        if multi:
            raise ProbeError(f"{len(multi)} samples map to >1 Xena column (vials): "
                             f"{list(multi.items())[:3]}")
        col_idx = [by15[s][0] for s in sample_ids]
        for line in f:
            probe, _, rest = line.partition("\t")
            if probe in wanted:
                parts = rest.rstrip("\n").split("\t")  # parts[i-1] is column i
                betas[probe] = [parts[i - 1] for i in col_idx]
                if len(betas) == len(wanted):
                    break
    absent = wanted - set(betas)
    if absent:
        raise ProbeError(f"selected probes absent from the Xena file: {sorted(absent)}")
    return betas


def git_describe():
    try:
        return subprocess.run(["git", "describe", "--tags", "--always", "--dirty"], cwd=REPO,
                              capture_output=True, text=True, check=True).stdout.strip()
    except Exception as e:
        return f"unavailable ({e})"


def stage1():
    import numpy as np
    import pandas as pd
    import scipy

    mol = pd.read_csv(PREREG["molecular_csv"])
    sample_ids = mol["sample_id"].tolist()
    if len(sample_ids) != PREREG["n_samples_expected"]:
        raise ProbeError(f"{len(sample_ids)} samples, expected {PREREG['n_samples_expected']}")

    probes, n_dach1_all = select_probes()
    print(f"Header: git describe = {git_describe()}; seed {PREREG['seed']} (reserved, "
          f"nothing stochastic); scipy {scipy.__version__}, numpy {np.__version__}")
    print("Annotation: Illumina HumanMethylation450 manifest v1.1 (GEO GPL13534), "
          "coordinates hg19; Xena GDC hub betas are hg38 (probe IDs are build-independent).")
    print(f"Filter: DACH1 in UCSC_RefGene_Name, group at same index in "
          f"{PREREG['groups']}, Relation_to_UCSC_CpG_Island in {PREREG['island_values']} "
          "(amended from Island-only, which matched 0 probes)")
    print(f"\nDACH1 probes in manifest (any region): {n_dach1_all}; "
          f"promoter+island probes selected: {len(probes)}")
    if not probes:
        raise ProbeError("no DACH1 promoter island probes found")

    betas = fetch_betas([p["probe_id"] for p in probes], sample_ids)

    ann = pd.DataFrame(probes)
    PREREG["annot_csv"].write_text(ann.to_csv(index=False, lineterminator="\n"),
                                   encoding="utf-8", newline="\n")
    mat = pd.DataFrame({k: pd.to_numeric(pd.Series(v, dtype=object), errors="coerce").to_numpy()
                        for k, v in betas.items()}, index=sample_ids).T
    mat.index.name = "probe_id"
    PREREG["probe_csv"].write_text(mat.to_csv(float_format="%.6g", lineterminator="\n"),
                                   encoding="utf-8", newline="\n")

    print(f"\nSamples: {len(sample_ids)} (all matched to one Xena column each)")
    print("\nProbe | group | island | chr:pos(hg19) | n | NA | min | Q1 | median | Q3 | max")
    for p in probes:
        v = mat.loc[p["probe_id"]].astype(float)
        q = v.quantile([0.25, 0.5, 0.75])
        print(f"{p['probe_id']} | {p['refgene_group']} | {p['cpg_island_relation']} | "
              f"{p['chr']}:{p['mapinfo_hg19']} | {int(v.notna().sum())} | {int(v.isna().sum())} | "
              f"{v.min():.3f} | {q[0.25]:.3f} | {q[0.5]:.3f} | {q[0.75]:.3f} | {v.max():.3f}")
    print(f"\nWrote {PREREG['annot_csv'].relative_to(REPO)} and "
          f"{PREREG['probe_csv'].relative_to(REPO)}")
    print("Stage 1 done. No correlation computed.")


def stage2():
    """The gate. Pass if ANY probe has rho < gate_rho AND BH p < gate_alpha (BH across probes).

    Pairwise-complete Spearman (no imputation; samples missing a probe are dropped for that
    probe only, n reported). No alternative threshold is explored on failure.
    """
    import pandas as pd
    from experiment_stage_stratified_dach1 import bh_adjust, spearman

    mol = pd.read_csv(PREREG["molecular_csv"]).set_index("sample_id")
    mat = pd.read_csv(PREREG["probe_csv"], index_col=0)
    ann = pd.read_csv(PREREG["annot_csv"]).set_index("probe_id")
    if list(mat.columns) != list(mol.index):
        raise ProbeError("probe matrix samples do not match the molecular file order")
    rows = []
    for pid in mat.index:
        ok = mat.loc[pid].notna()
        rho, p = spearman(mol.loc[ok[ok].index, "DACH1_expr"], mat.loc[pid][ok])
        rows.append({"probe_id": pid, "refgene_group": ann.loc[pid, "refgene_group"],
                     "cpg_island_relation": ann.loc[pid, "cpg_island_relation"],
                     "n": int(ok.sum()), "rho": rho, "p_raw": p})
    for r, adj in zip(rows, bh_adjust([r["p_raw"] for r in rows])):
        r["p_bh"] = adj
        r["passes_gate"] = bool(r["rho"] < PREREG["gate_rho"] and adj < PREREG["gate_alpha"])
    out = pd.DataFrame(rows)
    PREREG["gate_csv"].write_text(
        out.to_csv(index=False, float_format="%.6g", lineterminator="\n"),
        encoding="utf-8", newline="\n")
    print(f"Header: git describe = {git_describe()}; gate: rho < {PREREG['gate_rho']} and "
          f"BH p < {PREREG['gate_alpha']} across {len(rows)} probes; seed {PREREG['seed']} "
          "(reserved, nothing stochastic)")
    print(out.to_string(index=False, float_format=lambda v: f"{v:.3g}"))
    passed = bool(out["passes_gate"].any())
    print(f"\nGATE {'PASSED' if passed else 'FAILED'}: "
          f"{int(out['passes_gate'].sum())} of {len(out)} probes pass.")
    if not passed:
        print("No evidence of a sufficiently strong DACH1 promoter-methylation association was "
              "detected under the prespecified assay and threshold, so the proposed "
              "promoter-methylation biomarker route is not supported by this experiment. This is "
              "not proof that DACH1 expression loss is methylation-independent: a different "
              "probe set, platform or threshold could give a different answer. Step 3 is not run.")


def stage3():
    """Step 3: module co-methylation, controlling for burden_index.

    Fixed before computing (the spec gives no definition or pass rule):
      - DACH1 promoter value = mean beta of ALL 8 annotation-selected promoter probes
        (NOT the gate-passing subset, which was chosen on expression and would bias this).
      - Targets = cBioPortal gene-level methylation of CADM1, ESR1, SLIT2 (as in the spec).
      - Partial Spearman controlling for burden_index, df = n - 2 - 1 (own inference,
        not scipy's pearsonr p). BH across the 3 targets. Descriptive: no verdict.
        Positive rho = co-methylation with DACH1's promoter.
    """
    import numpy as np
    import pandas as pd
    from experiment_stage_stratified_dach1 import bh_adjust, partial_spearman, spearman

    mol = pd.read_csv(PREREG["molecular_csv"]).set_index("sample_id")
    mat = pd.read_csv(PREREG["probe_csv"], index_col=0)
    if list(mat.columns) != list(mol.index):
        raise ProbeError("probe matrix samples do not match the molecular file order")
    dach1 = mat.mean(axis=0, skipna=True).to_numpy()  # mean over the 8 probes, per sample
    if np.isnan(dach1).any():
        raise ProbeError("a sample has no DACH1 promoter probe value")
    burden = mol["burden_index"].to_numpy()
    rows = []
    for t in ["CADM1", "ESR1", "SLIT2"]:
        y = mol[f"{t}_meth"].to_numpy()
        raw, p_raw = spearman(dach1, y)
        r, p, df = partial_spearman(dach1, y, burden)
        rows.append({"target": t, "n": len(y), "rho_unadjusted": raw, "p_unadjusted": p_raw,
                     "rho_partial_burden": r, "p_partial": p, "df": df})
    for r, adj in zip(rows, bh_adjust([r["p_partial"] for r in rows])):
        r["p_partial_bh"] = adj
    out = pd.DataFrame(rows)
    path = REPO / "revision_checks" / "dach1_own_methylation_comethylation.csv"
    path.write_text(out.to_csv(index=False, float_format="%.6g", lineterminator="\n"),
                    encoding="utf-8", newline="\n")
    print(f"Header: git describe = {git_describe()}; DACH1 promoter value = mean of "
          f"{len(mat)} probes; control = burden_index; df = n - 2 - 1; BH across 3; "
          f"seed {PREREG['seed']} (reserved, nothing stochastic)")
    print(out.to_string(index=False, float_format=lambda v: f"{v:.3g}"))
    print("\nDescriptive only, no verdict. Unadjusted rho is shown for reference; the spec "
          "says it carries no information because high-burden tumours co-methylate everything.")
    print(f"Wrote {path.relative_to(REPO)}")


def stage4():
    """Step 4: CIN go/no-go on GSE46306 (rules fixed in docs/stage_analysis_spec.md first).

    20 normal vs 17 labelled CIN3; the 1 unlabelled sample is excluded and named; the 6
    cancers are descriptive only. Two-sided Mann-Whitney on the mean beta of the same 8
    annotation-selected promoter probes. "Difference detected" = p < 0.05 AND higher in CIN3.
    Normals are HPV-negative and CIN3 HPV-positive: a difference cannot be attributed to
    lesion grade vs HPV infection. Raw GEO data stays outside the repo; only group-level
    summaries are written.
    """
    import gzip

    import numpy as np
    import pandas as pd
    from scipy import stats
    from scipy.optimize import brentq
    from experiment_stage_stratified_dach1 import bh_adjust

    path = Path(r"C:\Dev\geo_raw\GSE46306_dl\GSE46306_series_matrix.txt.gz")
    probes = pd.read_csv(PREREG["annot_csv"])["probe_id"].tolist()
    meta, vals, header = {}, {}, None
    with gzip.open(path, "rt", encoding="utf-8", errors="replace") as f:
        for line in f:
            if line.startswith("!series_matrix_table_begin"):
                break
            if line.startswith("!Sample_"):
                k, _, rest = line.rstrip("\n").partition("\t")
                meta.setdefault(k, []).append([x.strip('"') for x in rest.split("\t")])
        header = [x.strip('"') for x in f.readline().rstrip("\n").split("\t")]
        wanted = set(probes)
        for line in f:
            pid, _, rest = line.partition("\t")
            pid = pid.strip('"')
            if pid in wanted:
                vals[pid] = [float(x) if x not in ("", "NA", "null") else np.nan
                             for x in rest.rstrip("\n").split("\t")]
            if len(vals) == len(wanted):
                break
    gsm = meta["!Sample_geo_accession"][0]
    if header[1:] != gsm:
        raise ProbeError("series-matrix column order differs from the sample metadata order")
    missing = wanted - set(vals)
    if missing:
        raise ProbeError(f"promoter probes absent from GSE46306: {sorted(missing)}")
    disease = next(v for v in meta["!Sample_characteristics_ch1"]
                   if any("disease status" in x for x in v))
    lab = {"disease status: normal": "normal", "disease status: cin3": "cin3",
           "disease status: cancer": "cancer"}
    group = pd.Series([lab.get(d, "unlabelled") for d in disease], index=gsm)
    counts = group.value_counts().to_dict()
    expected = {"normal": 20, "cin3": 17, "cancer": 6, "unlabelled": 1}
    if counts != expected:
        raise ProbeError(f"group counts {counts} differ from the recorded {expected}")
    mat = pd.DataFrame(vals, index=gsm)[probes]
    if not ((mat.stack() >= 0) & (mat.stack() <= 1)).all():
        raise ProbeError("beta values outside [0, 1]")
    mean_beta = mat.mean(axis=1, skipna=True)
    excluded = group[group == "unlabelled"].index.tolist()

    def compare(x, y):  # x = normal, y = CIN3
        u, p = stats.mannwhitneyu(x, y, alternative="two-sided")
        auc_cin3_higher = 1.0 - u / (len(x) * len(y))  # P(CIN3 > normal)
        sp = (((len(x) - 1) * x.var(ddof=1) + (len(y) - 1) * y.var(ddof=1))
              / (len(x) + len(y) - 2)) ** 0.5
        d = (y.mean() - x.mean()) / sp
        return float(np.median(y) - np.median(x)), float(auc_cin3_higher), float(d), float(p)

    nrm, cin = group == "normal", group == "cin3"
    med_diff, auc, d, p = compare(mean_beta[nrm].to_numpy(), mean_beta[cin].to_numpy())
    detected = bool(p < 0.05 and med_diff > 0 and np.mean(mean_beta[cin]) > np.mean(mean_beta[nrm]))

    def power(dd, n1, n2):  # two-sided t test, noncentral t
        df = n1 + n2 - 2
        ncp = dd * (n1 * n2 / (n1 + n2)) ** 0.5
        tc = stats.t.ppf(0.975, df)
        return float(1 - stats.nct.cdf(tc, df, ncp) + stats.nct.cdf(-tc, df, ncp))

    mdd = float(brentq(lambda x: power(x, 20, 17) - 0.8, 0.1, 2.0))
    rows = [{"unit": "mean_of_8_probes", "median_normal": float(mean_beta[nrm].median()),
             "median_cin3": float(mean_beta[cin].median()),
             "median_cancer": float(mean_beta[group == "cancer"].median()),
             "median_diff_cin3_minus_normal": med_diff, "auc_cin3_higher": auc,
             "cohens_d": d, "p_raw": p, "p_bh": p}]
    per = []
    for pid in probes:
        x, y = mat.loc[nrm, pid].dropna().to_numpy(), mat.loc[cin, pid].dropna().to_numpy()
        md, a, dd, pp = compare(x, y)
        per.append({"unit": pid, "median_normal": float(np.median(x)),
                    "median_cin3": float(np.median(y)),
                    "median_cancer": float(mat.loc[group == "cancer", pid].median()),
                    "median_diff_cin3_minus_normal": md, "auc_cin3_higher": a,
                    "cohens_d": dd, "p_raw": pp})
    for r, adj in zip(per, bh_adjust([r["p_raw"] for r in per])):
        r["p_bh"] = adj
    out = pd.DataFrame(rows + per)
    path_out = REPO / "revision_checks" / "dach1_cin3_comparison.csv"
    path_out.write_text(out.to_csv(index=False, float_format="%.6g", lineterminator="\n"),
                        encoding="utf-8", newline="\n")
    print(f"Header: git describe = {git_describe()}; seed {PREREG['seed']} (reserved, "
          "nothing stochastic). Source: GEO GSE46306 (Farkas et al. 2013), HM450; raw files "
          "kept outside the repo, only group-level summaries written.")
    print(f"Groups used: normal {int(nrm.sum())} vs CIN3 {int(cin.sum())}; cancer "
          f"{int((group == 'cancer').sum())} descriptive only; excluded unlabelled: {excluded}")
    print(f"Minimum detectable Cohen's d at 80% power, 20 vs 17: {mdd:.2f}")
    print(out.to_string(index=False, float_format=lambda v: f"{v:.3g}"))
    print(f"\nCRITERION (fixed in advance): p < 0.05 and higher in CIN3 -> "
          f"{'CIN3 DIFFERENCE DETECTED' if detected else 'NO DIFFERENCE DETECTED'}")
    print("Confound: normals are all HPV-negative and CIN3 all HPV-positive, so any "
          "difference cannot be attributed to lesion grade rather than HPV infection.")
    print(f"Wrote {path_out.relative_to(REPO)}")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--stage", required=True, choices=["1", "2", "3", "4"])
    args = ap.parse_args()
    try:
        if args.stage == "1":
            stage1()
        elif args.stage == "2":
            stage2()
        elif args.stage == "3":
            stage3()
        elif args.stage == "4":
            stage4()
    except ProbeError as e:
        print(f"\nHARD FAILURE: {e}", file=sys.stderr)
        return 2
    return 0


if __name__ == "__main__":
    sys.exit(main())
