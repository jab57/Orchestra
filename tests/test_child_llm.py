"""The RegNetAgents child runs without its LLM unless the user opts back in."""

from mcp_client import make_regnetagents_client


def test_llm_off_by_default(monkeypatch):
    monkeypatch.delenv("ORCHESTRA_REGNETAGENTS_LLM", raising=False)
    monkeypatch.setenv("USE_LLM_AGENTS", "true")
    assert (make_regnetagents_client()._params.env or {})["USE_LLM_AGENTS"] == "false"


def test_opt_in_keeps_existing_setting(monkeypatch):
    monkeypatch.setenv("ORCHESTRA_REGNETAGENTS_LLM", "1")
    monkeypatch.setenv("USE_LLM_AGENTS", "true")
    assert (make_regnetagents_client()._params.env or {})["USE_LLM_AGENTS"] == "true"
