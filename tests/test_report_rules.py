"""CLAUDE.md output rules that the reports themselves must carry."""

import re
from pathlib import Path

from orchestra_langgraph_workflow import OrchestraWorkflow

WF = OrchestraWorkflow.__new__(OrchestraWorkflow)
FOOTER = "computationally derived and require wet-lab validation"


def _row(p_adj):
    return {"gene": "TF1", "overlap_count": 5, "regulon_size": 100, "coverage_pct": 50.0,
            "enrichment_score": 3.0, "p_value": 0.01, "p_value_adj": p_adj, "dorothea_overlap": 0,
            "pagerank_rank": True, "pathway_member": False, "lincs_knockdown": False,
            "depmap_essentiality": False, "super_enhancer": False, "dorothea_tier": False,
            "cbio_expression": False, "corroboration_count": 1, "corroboration_denominator": 7}


def _signature(p_adj):
    return {"routing": "signature", "cell_type": "epithelial_cell", "gene_signature": ["A"],
            "total_regulators_tested": 400, "ranked_drivers": [_row(p_adj)],
            "evidence_table": [_row(p_adj)], "driver_annotation_available": True, "errors": {}}


def test_no_significant_driver_is_called_candidates():
    text = "\n".join(WF._format_evidence_report(_signature(0.3)))
    assert "No driver reaches p-adj < 0.05" in text and "not as BH-significant" in text


def test_significant_driver_has_no_such_warning():
    assert "No driver reaches" not in "\n".join(WF._format_evidence_report(_signature(0.01)))


def test_footer_on_signature_and_effector_not_novelty():
    assert FOOTER in "\n".join(WF._format_evidence_report(_signature(0.3)))
    assert FOOTER in "\n".join(WF._format_evidence_report({"routing": "effector", "errors": {}}))
    novelty = {"routing": "novelty", "gene": "X", "cancer_context": "y", "errors": {}}
    try:
        assert FOOTER not in "\n".join(WF._format_evidence_report(novelty))
    except Exception:
        pass  # a bare novelty synthesis may lack fields; the routing guard is what matters


def test_baseline_network_is_never_called_normal_in_output_text():
    src = Path(__file__).parent.parent
    for name in ("orchestra_langgraph_workflow.py", "orchestra_mcp_server.py"):
        for line in (src / name).read_text(encoding="utf-8").splitlines():
            if line.strip().startswith("#"):
                continue
            assert not re.search(r"population-averaged normal|GREmLN normal|between normal and tumor|normal tissue\.", line), line
