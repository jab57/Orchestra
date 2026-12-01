"""
cBioPortal REST API client for TCGA expression + methylation data.

Used by the fetch_tcga_methylation_correlation Orchestra tool to compute
Spearman correlations between a regulator's RNA-seq expression and target
gene promoter methylation beta values across TCGA tumour samples.

No authentication required. SSL bypass via ORCHESTRA_SSL_NO_VERIFY=1.
"""

import asyncio
import math
import os
import time
from concurrent.futures import ThreadPoolExecutor, TimeoutError as _FutureTimeout

import requests
from scipy.stats import spearmanr

_BASE = "https://www.cbioportal.org/api"
_CONNECT_TIMEOUT = 5   # fail fast if server is unreachable
_READ_TIMEOUT = 15     # allow time for payload once connected
_TIMEOUT = (_CONNECT_TIMEOUT, _READ_TIMEOUT)
_SSL_VERIFY = os.getenv("ORCHESTRA_SSL_NO_VERIFY") != "1"

_TCGA_STUDY_IDS: dict[str, str] = {
    "blca": "blca_tcga",
    "brca": "brca_tcga",
    "cesc": "cesc_tcga",
    "coad": "coadread_tcga",   # cBioPortal merges COAD+READ under coadread_tcga
    "hnsc": "hnsc_tcga",
    "kirc": "kirc_tcga",
    "lihc": "lihc_tcga",
    "luad": "luad_tcga",
    "lusc": "lusc_tcga",
    "ov":   "ov_tcga",
    "paad": "paad_tcga",
    "prad": "prad_tcga",
    "stad": "stad_tcga",
    "ucec": "ucec_tcga",
}


def _get(path: str, **params) -> list | dict:
    r = requests.get(f"{_BASE}{path}", params=params, timeout=_TIMEOUT, verify=_SSL_VERIFY)
    r.raise_for_status()
    return r.json()


def _post(path: str, body: dict | list, **params) -> list:
    r = requests.post(f"{_BASE}{path}", json=body, params=params, timeout=_TIMEOUT, verify=_SSL_VERIFY)
    r.raise_for_status()
    return r.json()


def _entrez_id(gene: str) -> int | None:
    """Resolve a Hugo gene symbol to its Entrez gene ID via cBioPortal."""
    try:
        data = _get(f"/genes/{gene}", geneIdType="HUGO_GENE_SYMBOL")
        if isinstance(data, dict):
            return data.get("entrezGeneId")
        return None
    except Exception:
        return None


def _entrez_ids(genes: list[str]) -> dict[str, int]:
    """
    Batch Hugo symbol → Entrez ID via single POST to /genes/fetch.
    Falls back to serial GET calls if the batch endpoint fails.
    """
    if not genes:
        return {}
    try:
        data = _post("/genes/fetch", body=genes, geneIdType="HUGO_GENE_SYMBOL")
        if isinstance(data, list):
            return {
                item["hugoGeneSymbol"]: item["entrezGeneId"]
                for item in data
                if isinstance(item, dict)
                and "hugoGeneSymbol" in item
                and "entrezGeneId" in item
            }
    except Exception:
        pass
    # Serial fallback (batch endpoint unavailable or returned unexpected shape)
    result = {}
    for gene in genes:
        eid = _entrez_id(gene)
        if eid is not None:
            result[gene] = eid
    return result


def _discover_profiles(study_id: str) -> tuple[str | None, str | None]:
    """
    Return (rna_profile_id, methylation_profile_id) for a TCGA study.
    Prefers rna_seq_v2_mrna and methylation_hm450; falls back to any
    MRNA_EXPRESSION / METHYLATION profile if the preferred ID is absent.
    """
    try:
        profiles = _get(f"/studies/{study_id}/molecular-profiles")
    except Exception:
        return None, None

    by_id = {p["molecularProfileId"]: p for p in profiles}

    # RNA-seq: prefer rna_seq_v2_mrna, then any MRNA_EXPRESSION profile
    rna_id: str | None = None
    preferred_rna = f"{study_id}_rna_seq_v2_mrna"
    if preferred_rna in by_id:
        rna_id = preferred_rna
    else:
        for p in profiles:
            if p.get("molecularAlterationType") == "MRNA_EXPRESSION":
                rna_id = p["molecularProfileId"]
                break

    # Methylation: prefer HM450 over HM27, then any METHYLATION profile
    meth_id: str | None = None
    for suffix in ["methylation_hm450", "methylation_hm27"]:
        candidate = f"{study_id}_{suffix}"
        if candidate in by_id:
            meth_id = candidate
            break
    if meth_id is None:
        for p in profiles:
            if p.get("molecularAlterationType") == "METHYLATION":
                meth_id = p["molecularProfileId"]
                break

    return rna_id, meth_id


def _get_sample_ids(study_id: str) -> list[str]:
    """Return all sample IDs for a study, handling pagination."""
    ids: list[str] = []
    page = 0
    while True:
        try:
            batch = _get(f"/studies/{study_id}/samples", pageSize=500, pageNumber=page)
        except Exception:
            break
        if not batch:
            break
        ids.extend(s["sampleId"] for s in batch)
        if len(batch) < 500:
            break
        page += 1
    return ids


def _get_sample_ids_by_clinical_attr(
    study_id: str,
    attribute_id: str,
    allowed_values: list[str],
) -> list[str]:
    """
    Return sample IDs where a clinical attribute matches one of the allowed values.
    Useful for histotype filtering (e.g. CANCER_TYPE_DETAILED = 'Cervical Squamous Cell Carcinoma').
    Returns empty list if the attribute is unavailable or the call fails.
    """
    try:
        records = _get(
            f"/studies/{study_id}/clinical-data",
            clinicalDataType="SAMPLE",
            attributeId=attribute_id,
        )
    except Exception:
        return []
    allowed = set(allowed_values)
    return [r["sampleId"] for r in records if r.get("value") in allowed]


# Histology filter applied when the caller does not choose one. Only cohorts whose
# pooled histologies are different diseases get a default; everything else runs
# unfiltered, but the sample mix is always reported.
_DEFAULT_HISTOLOGY: dict[str, str] = {
    "cesc": "Cervical Squamous Cell Carcinoma",
    "ucec": "Uterine Endometrioid Carcinoma",
}
_HISTOLOGY_ALL = "all"


def _get_histology_map(study_id: str) -> dict[str, str] | None:
    """sampleId -> CANCER_TYPE_DETAILED for a study, or None if unavailable."""
    try:
        records = _get(
            f"/studies/{study_id}/clinical-data",
            clinicalDataType="SAMPLE",
            attributeId="CANCER_TYPE_DETAILED",
            pageSize=10000,
        )
    except Exception:
        return None
    out = {r["sampleId"]: r["value"] for r in records if r.get("value")}
    return out or None


def _fetch_values(profile_id: str, entrez_id: int, sample_ids: list[str]) -> dict[str, float]:
    """
    Return {sampleId: float_value} for one gene in one molecular profile.
    Processes samples in batches of 500 (API limit). Skips failed batches silently.
    """
    values: dict[str, float] = {}
    for i in range(0, len(sample_ids), 500):
        batch = sample_ids[i:i + 500]
        try:
            rows = _post(
                f"/molecular-profiles/{profile_id}/molecular-data/fetch",
                body={"entrezGeneIds": [entrez_id], "sampleIds": batch},
                projection="SUMMARY",
            )
            for row in rows:
                sid = row.get("sampleId")
                val = row.get("value")
                if sid and val is not None:
                    try:
                        values[sid] = float(val)
                    except (ValueError, TypeError):
                        pass
        except Exception:
            pass
    return values


_PER_FETCH_TIMEOUT = 10  # hard wall-clock limit per _fetch_values call (seconds)


def _fetch_values_timed(profile_id: str, entrez_id: int, sample_ids: list[str]) -> dict[str, float]:
    """Run _fetch_values in a thread and raise TimeoutError if it exceeds _PER_FETCH_TIMEOUT."""
    with ThreadPoolExecutor(max_workers=1) as _ex:
        _fut = _ex.submit(_fetch_values, profile_id, entrez_id, sample_ids)
        try:
            return _fut.result(timeout=_PER_FETCH_TIMEOUT)
        except _FutureTimeout:
            raise TimeoutError(f"cBioPortal fetch exceeded {_PER_FETCH_TIMEOUT}s")


def _correlation_sync(
    regulator: str,
    target_genes: list[str],
    tcga_network: str,
    log=None,
    histology: str | None = None,
) -> dict:
    def _log(msg: str) -> None:
        if log:
            log(msg)

    t0 = time.monotonic()

    def _check(step: str = "") -> None:
        _log(f"  checkpoint '{step}' at {time.monotonic() - t0:.1f}s")

    study_id = _TCGA_STUDY_IDS.get(tcga_network.lower())
    if not study_id:
        valid = ", ".join(sorted(_TCGA_STUDY_IDS))
        return {"error": f"Unknown TCGA code {tcga_network!r}. Valid: {valid}"}

    _log(f"study_id={study_id}")
    _check("before discover profiles")
    rna_profile, meth_profile = _discover_profiles(study_id)
    _log(f"profiles: rna={rna_profile} meth={meth_profile}")
    if not rna_profile:
        return {"error": f"No RNA-seq expression profile found for {study_id}"}
    if not meth_profile:
        return {"error": f"No methylation profile found for {study_id}"}

    all_genes = [regulator] + list(target_genes)
    _check("before resolve gene IDs")
    entrez_map = _entrez_ids(all_genes)
    _log(f"entrez_map={entrez_map}")

    if regulator not in entrez_map:
        return {"error": f"Could not resolve Entrez ID for regulator {regulator!r}"}

    _check("before fetch sample list")
    sample_ids = _get_sample_ids(study_id)
    _log(f"sample_ids count={len(sample_ids)}")
    if not sample_ids:
        return {"error": f"No samples found for {study_id}"}

    # Histology filter: explicit choice > cohort default > no filter. Never fall back
    # silently: if a filter was requested and cannot be applied, stop with an error.
    code = tcga_network.lower()
    requested = histology if histology is not None else _DEFAULT_HISTOLOGY.get(code)
    if requested is not None and requested.strip().lower() == _HISTOLOGY_ALL:
        requested = None
    hist_map = _get_histology_map(study_id)
    histology_filter = None
    cohort_mix: dict[str, int] | None = None
    if hist_map is not None:
        cohort_mix = {}
        for sid in sample_ids:
            h = hist_map.get(sid, "unknown")
            cohort_mix[h] = cohort_mix.get(h, 0) + 1
    if requested is not None:
        if hist_map is None:
            return {"error": f"Histology filter {requested!r} requested for {study_id} but "
                             f"CANCER_TYPE_DETAILED is unavailable; pass histology='all' to run unfiltered"}
        if requested not in (cohort_mix or {}):
            avail = ", ".join(sorted(cohort_mix or {}))
            return {"error": f"Histology {requested!r} not found in {study_id}. Available: {avail}"}
        sample_ids = [sid for sid in sample_ids if hist_map.get(sid) == requested]
        histology_filter = requested
    used_mix: dict[str, int] | None = None
    if hist_map is not None:
        used_mix = {}
        for sid in sample_ids:
            h = hist_map.get(sid, "unknown")
            used_mix[h] = used_mix.get(h, 0) + 1
    _log(f"histology_filter={histology_filter!r} n={len(sample_ids)}")

    _check("before fetch expression data")
    try:
        expr = _fetch_values_timed(rna_profile, entrez_map[regulator], sample_ids)
    except TimeoutError:
        return {"error": f"Timed out fetching expression data for {regulator} (>{_PER_FETCH_TIMEOUT}s) — cBioPortal may be slow"}
    _log(f"expr values={len(expr)}")
    if not expr:
        return {"error": f"No expression data returned for {regulator} in {rna_profile}"}

    correlations = []
    for target in target_genes:
        if target not in entrez_map:
            correlations.append({
                "target_gene": target,
                "n_samples": 0,
                "rho": None,
                "p_value": None,
                "direction": "error",
                "note": f"Could not resolve Entrez ID for {target}",
            })
            continue

        _check(f"before fetch methylation for {target}")
        try:
            meth = _fetch_values_timed(meth_profile, entrez_map[target], sample_ids)
        except TimeoutError:
            correlations.append({
                "target_gene": target,
                "n_samples": 0,
                "rho": None,
                "p_value": None,
                "direction": "timeout",
                "note": f"cBioPortal timed out returning methylation data (>{_PER_FETCH_TIMEOUT}s)",
            })
            continue
        _log(f"meth values for {target}={len(meth)}")
        shared = sorted(set(expr) & set(meth))

        if len(shared) < 5:
            correlations.append({
                "target_gene": target,
                "n_samples": len(shared),
                "rho": None,
                "p_value": None,
                "direction": "insufficient_data",
                "note": f"Only {len(shared)} samples with matched data (need ≥ 5)",
            })
            continue

        x = [expr[s] for s in shared]
        y = [meth[s] for s in shared]
        # spearmanr returns SpearmanrResult(statistic, pvalue); unpack as tuple
        # scipy stubs are incomplete in Pyright so we access by position.
        _rr = spearmanr(x, y)
        rho_raw: float = float(_rr[0])  # type: ignore[arg-type]
        p_raw: float = float(_rr[1])  # type: ignore[arg-type]

        rho_f = rho_raw if not math.isnan(rho_raw) else None
        p_f = p_raw if not math.isnan(p_raw) else None

        if rho_f is None:
            direction = "undefined"
        elif rho_f < -0.2:
            direction = "inverse (high expression → low methylation)"
        elif rho_f > 0.2:
            direction = "concordant (high expression → high methylation)"
        else:
            direction = "no clear trend (|ρ| < 0.2)"

        correlations.append({
            "target_gene": target,
            "n_samples": len(shared),
            "rho": round(rho_f, 3) if rho_f is not None else None,
            "p_value": p_f,
            "direction": direction,
        })

    return {
        "regulator": regulator,
        "tcga_network": tcga_network,
        "study_id": study_id,
        "rna_profile": rna_profile,
        "methylation_profile": meth_profile,
        "n_total_samples": len(sample_ids),
        "histology_filter": histology_filter,
        "histology_default_applied": histology is None and histology_filter is not None,
        "histology_mix": used_mix,
        "cohort_histology_mix": cohort_mix,
        "correlations": correlations,
    }


async def methylation_expression_correlation(
    regulator: str,
    target_genes: list[str],
    tcga_network: str,
    histology: str | None = None,
) -> dict:
    """
    Spearman correlation between a regulator's RNA-seq expression and target gene
    methylation beta values across a TCGA cohort. All HTTP calls run in a thread
    so the asyncio event loop is not blocked.
    """
    return await asyncio.to_thread(_correlation_sync, regulator, target_genes, tcga_network, None, histology)


def _fmt_mix(mix: dict[str, int]) -> str:
    return "; ".join(f"{k}: {v}" for k, v in sorted(mix.items(), key=lambda kv: -kv[1]))


def _histology_lines(result: dict) -> list[str]:
    flt = result.get("histology_filter")
    mix = result.get("histology_mix")
    cohort_mix = result.get("cohort_histology_mix")
    if flt:
        origin = "cohort default" if result.get("histology_default_applied") else "requested"
        lines = [f"**Histology filter ({origin}):** {flt}  |  n = {result['n_total_samples']} of "
                 f"{sum((cohort_mix or {}).values()) or '?'} cohort samples "
                 f"(pass histology='all' to run unfiltered)"]
        return lines
    if mix and len(mix) > 1:
        return [f"**Histology filter:** none (pooled)  |  sample mix: {_fmt_mix(mix)}",
                "_Pooled histologies can inflate or create correlations through between-group differences._"]
    if mix:
        return [f"**Histology:** {_fmt_mix(mix)}"]
    return ["**Histology:** unavailable for this study"]


def format_correlation_report(result: dict) -> str:
    """Format a methylation_expression_correlation result as a markdown report."""
    if "error" in result:
        return f"## TCGA Methylation-Expression Correlation\n\n**Error:** {result['error']}"

    regulator = result["regulator"]
    network = result["tcga_network"].upper()
    n_samples = result["n_total_samples"]
    rna_p = result["rna_profile"]
    meth_p = result["methylation_profile"]
    correlations = result["correlations"]

    lines = [
        f"## TCGA Methylation-Expression Correlation",
        f"**Regulator:** {regulator} (RNA-seq expression)  "
        f"**Cohort:** {network}  |  n = {n_samples} samples",
        f"**Profiles:** `{rna_p}` · `{meth_p}`  |  **Study:** `{result.get('study_id', '')}`",
    ]
    lines += _histology_lines(result)
    lines += [
        "",
        "| Target Gene | n | Spearman ρ | p-value | Direction |",
        "|-------------|---|------------|---------|-----------|",
    ]

    for c in correlations:
        target = c["target_gene"]
        n = c["n_samples"]
        rho = f"{c['rho']:+.3f}" if c["rho"] is not None else "—"
        p = f"{c['p_value']:.2e}" if c["p_value"] is not None else "—"
        direction = c.get("direction", "")
        note = c.get("note", "")
        direction_cell = note if note else direction
        lines.append(f"| {target} | {n} | {rho} | {p} | {direction_cell} |")

    lines += [
        "",
        "_Negative ρ (high regulator expression → low methylation beta) is consistent with the_",
        "_hypothesis that regulator activity antagonises silencing of these targets. It is an_",
        "_association in bulk tumour data and does not show the regulator acts on these promoters._",
        "_Thresholds: |ρ| > 0.2 = directional trend · p < 0.05 = nominally significant_",
        "",
        "> ⚠️ Computationally derived from bulk tumour RNA-seq + array methylation. "
        "Requires experimental validation.",
    ]
    return "\n".join(lines)
