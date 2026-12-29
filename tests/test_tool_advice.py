"""Tool/prompt descriptions carry the key CLAUDE.md behaviour rules, so users
without our CLAUDE.md still see them."""
import asyncio

import orchestra_mcp_server as srv


def _tools():
    return {t.name: t.description for t in asyncio.run(srv.list_tools())}


def _prompts():
    return {p.name: p.description for p in asyncio.run(srv.list_prompts())}


def test_signature_tool_advice():
    d = _tools()["analyze_gene_signature"]
    assert "confirm the gene list" in d
    assert "wait one turn" in d
    assert "do not run them" in d


def test_rewiring_tool_advice():
    d = _tools()["compare_network_contexts"]
    assert "do not run them" in d


def test_biomarker_prompt_advice():
    d = _prompts()["biomarker_discovery"]
    assert "wait" in d
    assert "without running them" in d
