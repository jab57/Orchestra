"""A failed cBioPortal lookup (CASCADE's "data is unavailable" note) must not score as evidence."""

from orchestra_langgraph_workflow import _findings_text, OrchestraWorkflow

NOTE = ("TCGA primary tumor expression data is unavailable (cBioPortal request failed: boom). "
        "Its absence from this report is not evidence either way.")


def test_note_is_dropped():
    assert "cbioportal" not in _findings_text([NOTE])


def test_real_findings_are_kept():
    text = _findings_text([NOTE, "cBioPortal TCGA tumors overexpress MYC", "DepMap: essential"])
    assert "cbioportal" in text and "depmap" in text


def test_candidate_scoring_ignores_note():
    wf = OrchestraWorkflow.__new__(OrchestraWorkflow)
    flags = wf._score_candidate_evidence({"gene": "X", "key_findings": [NOTE]}, {})
    assert flags["cbio_expression"] is False
    real = wf._score_candidate_evidence({"gene": "X", "key_findings": ["cBioPortal tumor z=2"]}, {})
    assert real["cbio_expression"] is True
