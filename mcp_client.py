"""
Orchestra MCP Client

Manages subprocess lifecycle and MCP stdio transport for CASCADE and RegNetAgents
child servers. Each MCPClient instance is a persistent connection to one child server.

Usage:
    async with make_cascade_client() as cascade:
        result = await cascade.call_tool("get_gene_metadata", {"gene": "TP53", "cell_type": "epithelial_cell"})
"""

import json
import os
import sys
from contextlib import AsyncExitStack
from datetime import timedelta
from typing import Any

from anyio import BrokenResourceError
from mcp.client.session import ClientSession
from mcp.client.stdio import StdioServerParameters, stdio_client


# Per-tool timeouts (seconds) matching the plan's latency budget
TIMEOUT_PERTURBATION = 60.0            # comprehensive_perturbation_analysis
TIMEOUT_PPI = 15.0                     # get_protein_interactions
TIMEOUT_NETWORK = 60.0                 # comprehensive_gene_analysis, pathway_focused_analysis
TIMEOUT_NETWORK_COMPARISON = 180.0    # compare_cell_contexts path — hub genes (e.g. MYC) can have 400+ targets
TIMEOUT_MASTER_REGULATORS = 300.0     # find_master_regulators — Fisher's exact test across all regulators
TIMEOUT_SERVER_WARMUP = 120.0         # warm-up query to absorb server cold-start (~60-90s lazy load)
TIMEOUT_DEFAULT = 30.0

# Extra seconds added to the timeout of calls made before a freshly started child server has
# answered anything. RegNetAgents loads its network data lazily on the first call (~60-90s), so
# a per-call (non-persistent) run would otherwise hit the 60s tool timeout on that first call and
# return a partial, single-server result. Override with ORCHESTRA_COLD_START_GRACE (seconds, 0 disables).
try:
    COLD_START_GRACE = max(0.0, float(os.getenv("ORCHESTRA_COLD_START_GRACE", "180")))
except ValueError:
    COLD_START_GRACE = 180.0


class MCPToolError(Exception):
    """Raised when a child server tool call returns isError=True."""


class MCPClient:
    """
    Persistent MCP connection to one child server subprocess via stdio transport.

    Spawns the child server as a subprocess on __aenter__, calls initialize(),
    and tears down cleanly on __aexit__. Keep one instance open per workflow run.
    """

    def __init__(
        self,
        server_name: str,
        command: str,
        args: list[str],
        cwd: str | None = None,
        env: dict[str, str] | None = None,
    ):
        self.server_name = server_name
        self._params = StdioServerParameters(
            command=command,
            args=args,
            cwd=cwd,
            env=env,
        )
        self._exit_stack: AsyncExitStack | None = None
        self._session: ClientSession | None = None
        self._warm = False  # True once the child server has completed one call

    async def __aenter__(self) -> "MCPClient":
        self._warm = False
        self._exit_stack = AsyncExitStack()
        await self._exit_stack.__aenter__()
        read, write = await self._exit_stack.enter_async_context(stdio_client(self._params))
        self._session = await self._exit_stack.enter_async_context(ClientSession(read, write))
        await self._session.initialize()
        return self

    async def __aexit__(self, exc_type, exc_val, exc_tb):
        if self._exit_stack is not None:
            try:
                result = await self._exit_stack.__aexit__(exc_type, exc_val, exc_tb)
            except BaseException as cleanup_err:
                # Suppress MCP stdio cleanup races (server writes to stdout after the
                # client has closed the read stream) when no original exception exists.
                if exc_type is not None or not _is_broken_resource_only(cleanup_err):
                    raise
                result = None
            self._exit_stack = None
            self._session = None
            return result

    async def call_tool(
        self,
        name: str,
        arguments: dict[str, Any],
        timeout_seconds: float = TIMEOUT_DEFAULT,
    ) -> dict[str, Any]:
        """
        Call a tool on the child server and return its result as a dict.

        Raises MCPToolError if the server returns isError=True.
        Raises TimeoutError (from anyio) if the call exceeds timeout_seconds.
        """
        if self._session is None:
            raise RuntimeError(
                f"MCPClient '{self.server_name}' not connected — use 'async with'"
            )

        if not self._warm:
            timeout_seconds += COLD_START_GRACE

        result = await self._session.call_tool(
            name,
            arguments,
            read_timeout_seconds=timedelta(seconds=timeout_seconds),
        )
        self._warm = True  # the server answered, so it is loaded (an error reply counts too)

        if result.isError:
            raise MCPToolError(
                f"{self.server_name}.{name} returned error: {_extract_text(result.content)}"
            )

        # Prefer structured content if available; fall back to JSON-parsing text
        # structuredContent added in mcp >1.9; use getattr for compatibility
        structured = getattr(result, "structuredContent", None)
        if structured:
            return structured

        text = _extract_text(result.content)
        try:
            return json.loads(text)
        except (json.JSONDecodeError, TypeError):
            return {"text": text}

    async def health_check(self) -> list[str]:
        """
        Verify the connection is live by listing available tools.
        Returns tool names. Raises if the connection is unhealthy.
        """
        if self._session is None:
            raise RuntimeError(
                f"MCPClient '{self.server_name}' not connected — use 'async with'"
            )
        result = await self._session.list_tools()
        return [t.name for t in result.tools]


def _is_broken_resource_only(err: BaseException) -> bool:
    """Return True if err is (or is a group containing only) BrokenResourceError."""
    if isinstance(err, BrokenResourceError):
        return True
    if isinstance(err, BaseExceptionGroup):
        return all(_is_broken_resource_only(sub) for sub in err.exceptions)
    return False


def _extract_text(content: list) -> str:
    return "\n".join(c.text for c in content if hasattr(c, "text"))


# ---------------------------------------------------------------------------
# Pre-configured clients for the two child servers
# ---------------------------------------------------------------------------

_ORCHESTRA_DIR = os.path.dirname(os.path.abspath(__file__))

# Load Orchestra's .env (if present) so CASCADE_SERVER_PATH / REGNETAGENTS_SERVER_PATH set there
# take effect when the server is launched by Claude Desktop. Existing environment wins.
try:
    from dotenv import load_dotenv
    load_dotenv(os.path.join(_ORCHESTRA_DIR, ".env"), override=False)
except ImportError:
    pass


def _venv_python(server_dir: str) -> str:
    """Return the venv Python for a child server, falling back to sys.executable.

    Looks for env/, venv/ and .venv/ under the server directory, Windows (Scripts) and
    macOS/Linux (bin) layouts.
    """
    for venv in ("env", "venv", ".venv"):
        for rel in (("Scripts", "python.exe"), ("bin", "python")):
            candidate = os.path.join(server_dir, venv, *rel)
            if os.path.isfile(candidate):
                return candidate
    return sys.executable


def _server_dir(env_var: str, dirname: str) -> str:
    """Locate a child server's directory.

    Order: the environment variable (path to the server script, or to its folder), then a
    folder named ``dirname`` next to the Orchestra folder (e.g. ``../CASCADE``).
    """
    configured = os.environ.get(env_var, "").strip().strip('"')
    if configured:
        return os.path.dirname(configured) if os.path.splitext(configured)[1] else configured
    return os.path.join(os.path.dirname(_ORCHESTRA_DIR), dirname)


def _child_env(extra: dict[str, str] | None = None) -> dict[str, str]:
    """Build subprocess env: inherit current environment, propagate SSL bypass flags."""
    env = dict(os.environ)
    if os.environ.get("ORCHESTRA_SSL_NO_VERIFY") == "1":
        env["ORCHESTRA_SSL_NO_VERIFY"] = "1"
        env["CASCADE_SSL_NO_VERIFY"] = "1"   # CASCADE cBioPortal client checks this flag
        # Disable SSL verification at the Python HTTP stack level so child-server
        # outbound calls (e.g. RegNetAgents Ensembl lookups) are not blocked by
        # corporate SSL inspection proxies.
        env["PYTHONHTTPSVERIFY"] = "0"
        env["REQUESTS_CA_BUNDLE"] = ""
        env["CURL_CA_BUNDLE"] = ""
    if extra:
        env.update(extra)
    return env


def make_cascade_client(cwd: str | None = None) -> MCPClient:
    """Returns a pre-configured MCPClient for the CASCADE child server.

    ``cwd`` defaults to CASCADE_SERVER_PATH, else a ``CASCADE`` folder next to Orchestra.
    """
    cwd = cwd or _server_dir("CASCADE_SERVER_PATH", "CASCADE")
    return MCPClient(
        server_name="CASCADE",
        command=_venv_python(cwd),
        args=["cascade_langgraph_mcp_server.py"],
        cwd=cwd,
        env=_child_env(),
    )


def make_regnetagents_client(cwd: str | None = None) -> MCPClient:
    """Returns a pre-configured MCPClient for the RegNetAgents child server.

    ``cwd`` defaults to REGNETAGENTS_SERVER_PATH, else a ``RegNetAgents`` folder next to Orchestra.
    """
    cwd = cwd or _server_dir("REGNETAGENTS_SERVER_PATH", "RegNetAgents")
    # Orchestra never reads RegNetAgents' LLM-written domain analyses, and waiting for them can
    # exceed TIMEOUT_NETWORK and drop the whole network result. Turn them off for this child only;
    # ORCHESTRA_REGNETAGENTS_LLM=1 leaves RegNetAgents' own USE_LLM_AGENTS setting in charge.
    extra = None
    if os.environ.get("ORCHESTRA_REGNETAGENTS_LLM") != "1":
        extra = {"USE_LLM_AGENTS": "false"}
    return MCPClient(
        server_name="RegNetAgents",
        command=_venv_python(cwd),
        args=["regnetagents_langgraph_mcp_server.py"],
        cwd=cwd,
        env=_child_env(extra),
    )
