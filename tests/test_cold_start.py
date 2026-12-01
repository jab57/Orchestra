"""Cold-start behaviour: first-call grace in MCPClient, and the 'warming up' reply only for the MCP server."""
from contextlib import ExitStack
from datetime import timedelta
from unittest.mock import AsyncMock, MagicMock, patch

import pytest

from mcp_client import MCPClient
from orchestra_langgraph_workflow import OrchestraWorkflow
from tests.test_mcp_client import _enter_patches, _make_result, _make_session

pytestmark = pytest.mark.asyncio


def _timeouts(session):
    return [c.kwargs["read_timeout_seconds"] for c in session.call_tool.call_args_list]


class TestFirstCallGrace:
    async def test_first_call_gets_grace_then_normal_timeout(self):
        session = _make_session(tool_result=_make_result(structured={"ok": 1}))
        with ExitStack() as stack:
            _enter_patches(stack, session)
            stack.enter_context(patch("mcp_client.COLD_START_GRACE", 100.0))
            async with MCPClient("Test", "python", ["server.py"]) as client:
                await client.call_tool("a", {}, timeout_seconds=60.0)
                await client.call_tool("b", {}, timeout_seconds=60.0)
        assert _timeouts(session) == [timedelta(seconds=160.0), timedelta(seconds=60.0)]

    async def test_grace_zero_disables_it(self):
        session = _make_session(tool_result=_make_result(structured={"ok": 1}))
        with ExitStack() as stack:
            _enter_patches(stack, session)
            stack.enter_context(patch("mcp_client.COLD_START_GRACE", 0.0))
            async with MCPClient("Test", "python", ["server.py"]) as client:
                await client.call_tool("a", {}, timeout_seconds=60.0)
        assert _timeouts(session) == [timedelta(seconds=60.0)]

    async def test_timeout_does_not_mark_server_warm(self):
        session = _make_session(tool_result=_make_result(structured={"ok": 1}))
        session.call_tool = AsyncMock(side_effect=[TimeoutError("slow"), _make_result(structured={"ok": 1})])
        with ExitStack() as stack:
            _enter_patches(stack, session)
            stack.enter_context(patch("mcp_client.COLD_START_GRACE", 100.0))
            async with MCPClient("Test", "python", ["server.py"]) as client:
                with pytest.raises(TimeoutError):
                    await client.call_tool("a", {}, timeout_seconds=60.0)
                await client.call_tool("b", {}, timeout_seconds=60.0)
        assert _timeouts(session) == [timedelta(seconds=160.0), timedelta(seconds=160.0)]


class _CM:
    def __init__(self, value):
        self.value = value

    async def __aenter__(self):
        return self.value

    async def __aexit__(self, *a):
        return False


def _workflow_with_stub_graph():
    wf = OrchestraWorkflow()
    wf.graph = MagicMock()
    wf.graph.ainvoke = AsyncMock(return_value={"final_report": "REAL REPORT"})
    return wf


class TestWarmingUpReply:
    async def test_direct_python_use_runs_per_call_not_stub(self):
        wf = _workflow_with_stub_graph()
        assert wf._persistent_expected is False
        with patch("orchestra_langgraph_workflow.make_cascade_client", return_value=_CM(MagicMock())), \
             patch("orchestra_langgraph_workflow.make_regnetagents_client", return_value=_CM(MagicMock())):
            result = await wf.run_analysis(gene="APC", cell_type="epithelial_cell", analysis_type="causal_chain")
        assert result["final_report"] == "REAL REPORT"
        wf.graph.ainvoke.assert_awaited_once()

    async def test_mcp_server_mode_answers_warming_up_until_ready(self):
        wf = _workflow_with_stub_graph()
        wf._persistent_expected = True
        result = await wf.run_analysis(gene="APC", cell_type="epithelial_cell", analysis_type="causal_chain")
        assert "warming up" in result["final_report"]
        wf.graph.ainvoke.assert_not_awaited()

    async def test_mcp_server_mode_falls_back_when_init_failed(self):
        wf = _workflow_with_stub_graph()
        wf._persistent_expected = True
        wf._persistent_ready.set()  # init finished (failed): connections stay None
        with patch("orchestra_langgraph_workflow.make_cascade_client", return_value=_CM(MagicMock())), \
             patch("orchestra_langgraph_workflow.make_regnetagents_client", return_value=_CM(MagicMock())):
            result = await wf.run_analysis(gene="APC", cell_type="epithelial_cell", analysis_type="causal_chain")
        assert result["final_report"] == "REAL REPORT"

    async def test_persistent_connections_still_used_when_present(self):
        wf = _workflow_with_stub_graph()
        wf._persistent_expected = True
        wf._persistent_cascade, wf._persistent_regnetagents = MagicMock(), MagicMock()
        result = await wf.run_analysis(gene="APC", cell_type="epithelial_cell", analysis_type="causal_chain")
        assert result["final_report"] == "REAL REPORT"
