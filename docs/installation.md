# Installation

## Prerequisites

- Python 3.10 or later
- [RegNetAgents](https://github.com/jab57/RegNetAgents) installed and working in its own directory
- [CASCADE](https://github.com/jab57/CASCADE) installed and working in its own directory
- Both child servers must have their own virtual environments (`env/`) with all dependencies installed

## Prepare the child servers first

Install each child server by following its own README, then fetch the data it needs. Orchestra cannot start without the first two items below.

| What | Needed for | Size | How |
|---|---|---|---|
| CASCADE install | everything | | `pip install -r requirements.txt` in the CASCADE folder |
| GREmLN model checkpoint | CASCADE embedding tools (required) | ~120 MB | `python scripts/download_model.py` in the CASCADE folder |
| DepMap `CRISPRGeneEffect.csv` | `get_depmap_essentiality` and the DepMap evidence source | ~413 MB | manual download, see the CASCADE README (Data Setup) |
| TCGA ARACNe networks | any `tcga_network` option | ~115 MB per child server | see the TCGA section below |

The population-average baseline networks ship inside the RegNetAgents and CASCADE repositories. DepMap and the TCGA networks are optional: without them Orchestra still runs, with the matching evidence missing.

Orchestra spawns RegNetAgents and CASCADE as subprocesses via the MCP stdio transport. It uses each child server's own `env/Scripts/python.exe` (Windows) or `env/bin/python` (Unix), so the child servers' Python environments are independent of Orchestra's.

## TCGA Tumor-State Networks (Optional)

The `tcga_network` options use 14 TCGA ARACNe networks that live in the RegNetAgents and CASCADE installations. Orchestra does not ship or redistribute them. They are published by Giorgi & Alvarez on Zenodo ([doi:10.5281/zenodo.22918956](https://doi.org/10.5281/zenodo.22918956)) under CC BY-NC-ND 4.0 (non-commercial; no sharing of modified versions). Each child server installs its own copy. For RegNetAgents, run this in its directory, using its own virtual environment. The first line adds the one extra package the script needs (`rdata`); without it the script stops with an error saying so:

```bash
pip install -e ".[tcga]"
python scripts/setup_tcga_networks.py --accept-license
```

CASCADE has a separate setup step (in its folder: `python scripts/extract_tcga_networks.py --accept-license --output-dir data/networks/tcga`); see the TCGA section of the [CASCADE README](https://github.com/jab57/CASCADE#readme). Each step downloads from Zenodo, checks the file checksums and took about 4 minutes in a fresh-install test. Run `python verify_setup.py` afterwards: it should show "14 of 14 networks" for both servers.

Do not share the locally built caches or use them for commercial work. Without them, the GREmLN population-average baseline analyses still work.

## Install Orchestra

```bash
git clone https://github.com/jab57/Orchestra.git
cd Orchestra
python -m venv env
# Windows:
env\Scripts\activate
# macOS/Linux:
source env/bin/activate
pip install -r requirements.txt
```

## Configure Environment

```bash
cp .env.example .env
```

Open `.env` and set the paths to your child server installations:

```env
REGNETAGENTS_SERVER_PATH=C:\Dev\RegNetAgents\regnetagents_langgraph_mcp_server.py
CASCADE_SERVER_PATH=C:\Dev\CASCADE\cascade_langgraph_mcp_server.py
```

If you leave these unset, Orchestra looks for `RegNetAgents` and `CASCADE` folders next to the Orchestra folder. Each may point to the server script or to its folder. They can also go in the `env` block of the Claude Desktop config.

## Verify Installation

First check that Orchestra can find its child servers and data (read-only; downloads nothing):

```bash
python verify_setup.py
```

It lists anything missing, such as the CASCADE model checkpoint, and says which items are optional.

Then run the unit tests (no child servers required):

```bash
pytest tests/
```

All unit tests should pass. The integration tests are skipped by default.

To run integration tests (requires running RegNetAgents and CASCADE):

```bash
set ORCHESTRA_INTEGRATION_TESTS=1   # Windows
# or: export ORCHESTRA_INTEGRATION_TESTS=1  (macOS/Linux)
pytest tests/
```

## Run a Validation Case (Optional)

Verify end-to-end with a live run:

```bash
python run_validation.py apc
```

Expected output: an APC→CTNNB1→Wnt signaling analysis report saved to `outputs/`.

## Connect to Claude Desktop (Optional)

To expose Orchestra as an MCP server to Claude Desktop, add it to your Claude Desktop configuration file:

**macOS:** `~/Library/Application Support/Claude/claude_desktop_config.json`  
**Windows:** `%APPDATA%\Claude\claude_desktop_config.json`

```json
{
  "mcpServers": {
    "orchestra": {
      "command": "C:\\Dev\\Orchestra\\env\\Scripts\\python.exe",
      "args": ["C:\\Dev\\Orchestra\\orchestra_mcp_server.py"],
      "env": {
        "PYTHONPATH": "C:\\Dev\\Orchestra"
      }
    }
  }
}
```

Adjust paths for your installation. After restarting Claude Desktop, the Orchestra tools (for example `causal_chain_analysis`, `validate_therapeutic_targets`, `analyze_gene_signature` and `compare_network_contexts`) will appear in the tools list.

Two things to get right in this file:

- `command` must be the Python from the environment where you installed Orchestra's requirements. A different Python usually fails on a missing package.
- In JSON, write Windows paths with doubled backslashes (`C:\\Dev\\...`) or forward slashes (`C:/Dev/...`).

Settings in Orchestra's `.env` (such as `ORCHESTRA_SSL_NO_VERIFY=1` or the child-server paths) are also read when Claude Desktop starts the server, so you do not need to repeat them in the `env` block.

If the Orchestra tools do not appear after a restart, open the server's log: `%APPDATA%\Claude\logs\mcp-server-orchestra.log` on Windows, or `~/Library/Logs/Claude/mcp-server-orchestra.log` on macOS. The first error in that file is almost always a wrong path or a missing package.

## Troubleshooting

### SSL verification errors

On networks with corporate SSL inspection, connections to external APIs (STRING, GitHub) may fail with SSL certificate errors. Add this to your `.env`:

```env
ORCHESTRA_SSL_NO_VERIFY=1
```

This propagates the bypass to child server subprocesses. Note: only use this on internal/trusted networks.

### Child server not found

If Orchestra cannot start a child server, verify:
1. The directories exist next to the Orchestra folder (or at the paths in `REGNETAGENTS_SERVER_PATH` / `CASCADE_SERVER_PATH`)
2. Each has a virtual environment (`env`, `venv` or `.venv`; `Scripts\python.exe` on Windows, `bin/python` on macOS/Linux)
3. Each child server runs independently: `python regnetagents_langgraph_mcp_server.py` should start without errors

### NumPy version conflict

Orchestra uses each child server's own Python environment (`env/Scripts/python.exe`) to avoid NumPy 2.x vs 1.x conflicts between projects. If you see import errors, confirm that `env/Scripts/python.exe` exists in both child server directories.

### Subprocess timeout

Default timeouts: 60s for perturbation analysis, 15s for PPI, 60s for network analysis. If you see `TimeoutError` on slow hardware, increase them in `.env`:

```env
CASCADE_TIMEOUT=60
REGNETAGENTS_TIMEOUT=60
```
