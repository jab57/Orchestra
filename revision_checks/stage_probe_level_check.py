r"""Descriptive robustness check for the stage-stratified DACH1 analysis.

Why: the stage I result for CADM1 was weaker than pooled. cBioPortal's gene-level
methylation uses the probe most anti-correlated with the gene's OWN expression, so it
can flatter correlations. This repeats the stage I and pooled correlations with the
expression-independent promoter definition A (TSS200, TSS1500 fallback) already used
in the DACH1 v3 paper (built from the Xena HM450 probe data by
build_gene_promoter_matrix.py). The definition is fixed from annotation only.

This is NOT a new test and gives NO verdict. The pre-registered stage I verdict
(scripts/experiment_stage_stratified_dach1.py, Step C) stands unchanged.

Run from c:\Dev\Orchestra:  python -I -X utf8 revision_checks/stage_probe_level_check.py
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

REPO = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(REPO / "scripts"))
import experiment_stage_stratified_dach1 as S  # noqa: E402

MATRIX_A = (REPO / "private/manuscript/research-square/dach1-cesc/revision_checks/"
            "gene_promoter_meth_cesc_A_tss200_fallback1500.csv.gz")
TARGETS = S.PREREG["primary_targets"] + S.PREREG["exploratory_targets"]
OUT = REPO / "revision_checks" / "stage_probe_level_check.csv"


def ci95(r, n):
    z, se = np.arctanh(r), 1.0 / (n - 3) ** 0.5
    return float(np.tanh(z - 1.96 * se)), float(np.tanh(z + 1.96 * se))


def main():
    matched, _, merged_all = S.build_cohort()
    A = pd.read_csv(MATRIX_A, index_col=0)
    rows = []
    for name, df in [("I", matched[matched["stage_collapsed"] == "I"]),
                     ("pooled_all_253", merged_all)]:
        for t in TARGETS:
            probe = df["sample_id"].map(A.loc[t])
            if probe.isna().any():
                raise S.StageError(f"{t}: probe-level values missing for {int(probe.isna().sum())} samples")
            rho_c, p_c = S.spearman(df["DACH1_expr"], df[f"{t}_meth"])
            rho_p, p_p = S.spearman(df["DACH1_expr"], probe)
            lo, hi = ci95(rho_p, len(df))
            sub = df.assign(probe=probe.to_numpy()).dropna(subset=["purity"])
            adj, p_adj, _ = S.partial_spearman(sub["DACH1_expr"].to_numpy(),
                                               sub["probe"].to_numpy(), sub["purity"].to_numpy())
            rows.append(dict(stratum=name, target=t, n=len(df),
                             rho_cbioportal=rho_c, p_cbioportal=p_c,
                             rho_probe_A=rho_p, p_probe_A=p_p,
                             ci95_lo=lo, ci95_hi=hi,
                             rho_probe_A_purity_adj=adj, p_probe_A_purity_adj=p_adj,
                             n_purity=len(sub)))
    out = pd.DataFrame(rows)
    with OUT.open("w", encoding="utf-8", newline="\n") as f:
        f.write(out.to_csv(index=False, float_format="%.6g", lineterminator="\n"))
    print(out.to_string(index=False, float_format=lambda v: f"{v:.3g}"))
    print(f"\nWrote {OUT.relative_to(REPO)}. Descriptive only; no verdict, no BH, "
          "pre-registered verdict unchanged.")


if __name__ == "__main__":
    main()
