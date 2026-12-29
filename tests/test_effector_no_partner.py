"""An effector run with no TF partner must say why, not blame the two servers."""

from orchestra_langgraph_workflow import OrchestraWorkflow


def _report(**over):
    synthesis = {"gene": "APC", "cell_type": "epithelial_cell", "tf_partner": None,
                 "regnetagents_available": False, "cascade_available": False, "errors": {}}
    synthesis.update(over)
    return "\n".join(OrchestraWorkflow.__new__(OrchestraWorkflow)._format_effector_report(synthesis))


def test_no_partner_does_not_blame_servers():
    text = _report()
    assert "No TF partner identified" in text
    assert "RegNetAgents unavailable" not in text and "CASCADE unavailable" not in text


def test_lookup_error_is_shown():
    assert "Could not find protein" in _report(errors={"ppi": "Could not find protein 'APC' in STRING database"})


def test_partner_found_keeps_server_warnings():
    text = _report(tf_partner="CTNNB1")
    assert "RegNetAgents unavailable" in text and "CASCADE unavailable" in text
    assert "No TF partner identified" not in text
