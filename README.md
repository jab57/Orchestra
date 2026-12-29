# Orchestra

[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](https://opensource.org/licenses/MIT)
[![Python 3.10+](https://img.shields.io/badge/python-3.10+-blue.svg)](https://www.python.org/downloads/)
[![Tests](https://github.com/jab57/Orchestra/actions/workflows/test.yml/badge.svg)](https://github.com/jab57/Orchestra/actions/workflows/test.yml)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.21192968.svg)](https://doi.org/10.5281/zenodo.21192968)

**MCP Orchestrator for Multi-System Causal Reasoning in Bioinformatics**

Orchestra automates multi-step causal reasoning across gene regulatory networks by composing two specialized MCP servers — [RegNetAgents](https://github.com/jab57/RegNetAgents) and [CASCADE](https://github.com/jab57/CASCADE) — via the Model Context Protocol. A single natural language query triggers an orchestrated LangGraph workflow that combines regulatory network analysis, perturbation simulation, protein interactions, and pathway enrichment into a unified causal report.

Neither system alone can answer: *"What transcription factors drive this gene signature, and what happens downstream if we inhibit the top candidate?"* Orchestra can.

## Quick Start

```bash
# 1. Clone and install
git clone https://github.com/jab57/Orchestra.git
cd Orchestra
python -m venv env
env\Scripts\activate       # Windows
# source env/bin/activate  # macOS/Linux
pip install -r requirements.txt

# 2. Configure paths to child servers
cp .env.example .env
# Edit .env: set REGNETAGENTS_SERVER_PATH and CASCADE_SERVER_PATH

# 3. Run a validation case
python run_validation.py apc
```

> **Prerequisites:** [RegNetAgents](https://github.com/jab57/RegNetAgents) and [CASCADE](https://github.com/jab57/CASCADE) must be installed separately, each with their own virtual environments.

## Architecture

Orchestra acts as both an MCP server (to Claude Desktop or any MCP client) and an MCP client (to RegNetAgents and CASCADE). A LangGraph DAG coordinates three layers:

- **Decision layer** — classifies gene type (TF vs. effector), routes to the appropriate analysis path
- **Evidence layer** — parallel MCP calls to RegNetAgents and CASCADE
- **Explanation layer** — cross-system corroboration counting; optional LLM narrative

```
Claude Desktop
      │
      ▼
Orchestra (MCP Server + LangGraph DAG)
      │                    │
      ▼                    ▼
RegNetAgents           CASCADE
(network analysis,     (perturbation sim,
 pathway enrichment,    PPI, LINCS, DepMap,
 domain agents)         super-enhancers,
                        DoRothEA, cBioPortal)
```

### Key Benefits of LangGraph Architecture

- **Intelligent Routing**: Automatically selects analysis strategy based on gene role (TF, effector, scaffold)
- **Parallel Execution**: RegNetAgents and CASCADE evidence calls run concurrently
- **Cross-System Synthesis**: Builds a corroboration count per candidate across 7 independent evidence sources
- **Graceful Degradation**: Falls back to single-system results if one child server is unavailable
- **Optional LLM Narrative**: Structured evidence always returned; LLM synthesis prepended when enabled

## Composite Tools

Orchestra exposes eleven composite tools:

### `causal_chain_analysis(gene, cell_type, tcga_network=None)`

Classifies a gene, runs regulatory network analysis (RegNetAgents) and perturbation simulation (CASCADE) in parallel, and synthesizes results into an integrated causal report. Two routing paths:

- **TF path** (master regulators, transcription factors): parallel RegNetAgents comprehensive analysis + CASCADE perturbation; identifies downstream genes corroborated by both network topology and experimental data
- **Effector path** (scaffold proteins, effectors): PPI → TF partner → simulate TF partner → pathway enrichment

Supply `tcga_network` (e.g. `"cesc"`) to scope both the network analysis and perturbation simulation to a TCGA tumor network instead of the population-averaged GREmLN network. In the effector path, only the TF partner's own analysis is scoped — PPI discovery and TF-partner classification have no TCGA-scoping equivalent. The report header shows which network was actually used.

### `validate_therapeutic_targets(gene, cell_type, tcga_network=None)`

Ranks upstream regulators by PageRank centrality (RegNetAgents), combines with drug target discovery (CASCADE super-enhancers, PPI), and validates top candidates against LINCS experimental knockdown data. Output: 7-source corroboration table. Supply `tcga_network` to scope the RegNetAgents ranking and CASCADE validation to a TCGA tumor network instead of GREmLN — drug target discovery and PPI lookup have no TCGA-scoping equivalent and remain network-agnostic.

### `effector_analysis(gene, cell_type)`

Handles scaffold/effector genes (e.g. APC) that have no direct transcriptional targets. Detects effector role, finds TF partners via protein-protein interactions (CASCADE), simulates the TF partner, and enriches the downstream cascade against Reactome pathways (RegNetAgents).

### `analyze_gene_signature(genes, cell_type, tcga_network=None, cancer_contexts=None)`

Identifies which transcription factors are most likely driving a list of differentially expressed genes. RegNetAgents ranks TFs by Fisher's exact test enrichment in the input gene set (ARACNe regulon overlap); p-values are Benjamini-Hochberg FDR-corrected across all regulators tested (typically 250–270). CASCADE validates the top candidates with 7-source perturbation evidence. Output: ranked driver table with raw and BH-adjusted p-values, signature coverage %, cross-system corroboration count, and DoRothEA regulon overlap count (number of signature genes in the TF's curated DoRothEA regulon). Candidates with ≤ 2 overlapping signature genes are flagged as indicative only — fold-enrichment at that scale is driven by 1–2 gene overlap counts and should not be over-interpreted. Every ranked driver is additionally annotated against IntOGen's cancer-driver compendium (Martínez-Jiménez et al. 2020) — known drivers are flagged with their role (oncogene/tumor_suppressor/mixed/ambiguous), plus whether IntOGen independently establishes them as a driver specifically in the queried `tcga_network`'s cancer type (the same annotation `compare_network_contexts` surfaces). If the reference data isn't available for a given call, driver status is reported as unknown rather than absent. Supply `tcga_network` (e.g. `"hnsc"`) to run enrichment against a TCGA tumor network instead of the population-averaged GREmLN network — recommended for tumor-derived signatures. When `tcga_network` is set, the corresponding cancer context is automatically included in the cross-context novelty gap table alongside any additional contexts supplied in `cancer_contexts`.

### `compare_cell_contexts(gene, cell_types)`

Compares a gene's regulatory evidence across multiple cell types. Runs RegNetAgents network analysis and CASCADE perturbation analysis for each cell type in parallel (2N total MCP calls), then produces a 7-source evidence heatmap classifying each source as conserved (≥ 2/3 of cell types), enriched, cell-type-specific, or absent. Use this to determine tissue specificity before selecting a therapeutic context.

### `compare_network_contexts(gene, cancer_type, cell_type="epithelial_cell")`

Compares a gene's regulatory wiring between population-averaged GREmLN ARACNe networks and TCGA tumor-state ARACNe networks. Classifies rewiring as low/moderate/high (Jaccard ≥ 0.6 / 0.3 thresholds), then validates conserved regulators via CASCADE experimental data (LINCS, DepMap, super-enhancers, DoRothEA). Output: tiered regulator list (conserved + CASCADE-validated, conserved without experimental support, tumor-acquired only). Tumor-acquired regulators are additionally annotated against IntOGen's cancer-driver compendium (Martínez-Jiménez et al. 2020) — known drivers are flagged with their role (oncogene/tumor_suppressor/mixed/ambiguous), helping distinguish likely real signal from ARACNe network noise. Within the known drivers, a further tissue-matched subset flags which are specifically established as drivers in the queried `cancer_type` itself (not just known drivers somewhere else) — the strongest candidates. If the reference data isn't available for a given call, driver status is reported as unknown rather than absent.

If the gene has no GREmLN population-average baseline entry (absent from the network), the tumor-vs-baseline comparison is undefined — Orchestra falls back to a direct TCGA-only regulatory-neighborhood query and reports that instead of an empty error, clearly labeled as having no baseline to compare against.

Available TCGA cancer types: `blca`, `brca`, `cesc`, `coad`, `hnsc`, `kirc`, `lihc`, `luad`, `lusc`, `ov`, `paad`, `prad`, `stad`, `ucec`.

### `novelty_assessment(gene, cancer_context, gene2=None)`

Queries PubMed via NCBI E-utilities for a gene (or gene pair) in a plain-text cancer context. Returns total hit count split into experimental vs. computational papers, most-recent publication year, and a structured novelty verdict:

- **Novel** — fewer than 5 papers: limited prior characterisation, primary publication value
- **Emerging** — 5–20 papers: active area with supporting evidence
- **Established** — more than 20 papers: well-characterised in this context

Requires `NCBI_API_KEY` in `.env` for the 10 req/s rate limit (3 req/s without key).

**Embedded pair novelty** — `causal_chain_analysis`, `validate_therapeutic_targets`, `compare_network_contexts`, and `compare_tumor_networks` automatically embed pair-level PubMed queries when a cancer context can be determined (explicit `cancer_context` parameter, or inferred from the TCGA cancer type). For `compare_tumor_networks`, the first cancer type's context is used for pair novelty queries on convergent core regulators. For each of the top 5 edges identified during synthesis (TF → target, regulator → gene, or conserved regulator → subject gene), Orchestra queries PubMed for co-occurrence of both gene names and appends a "Regulatory Pair Novelty" table to the report. This surfaces edges with 0 experimental papers even when both individual genes are individually well-studied — the actionable gap `novelty_assessment` on single genes would miss.

### `novelty_assessment_batch(genes, cancer_context)`

Atomic batch variant of `novelty_assessment`. Accepts a list of gene symbols and runs all PubMed queries in parallel, returning a single summary table with verdict, hit counts, experimental/computational breakdown, and most-recent year for every gene. Use this instead of calling `novelty_assessment` repeatedly when assessing multiple candidates — a single tool call cannot be silently truncated mid-list.

### `compare_network_contexts_batch(genes, cancer_type, cell_type="epithelial_cell")`

Atomic batch variant of `compare_network_contexts`. Accepts a list of gene symbols and runs the full GREmLN vs TCGA comparison sequentially for each gene, returning combined reports separated by `---`. Use this instead of calling `compare_network_contexts` repeatedly when comparing multiple candidate genes in the same cancer type.

### `compare_tumor_networks(gene, cancer_types, cell_type="epithelial_cell", include_gremln_baseline=True)`

Tumor-vs-tumor cross-cancer convergence analysis. Compares a gene's TCGA tumor regulatory network directly across 2–4 cancer types — not against the GREmLN population-average baseline network — to identify which regulators are shared across cancer types (convergent) and which are cancer-type-specific (divergent).

For each requested cancer type, Orchestra calls `compare_network_contexts` and reconstructs the full TCGA tumor regulator set (`conserved ∪ tumor-acquired`; no display truncation). It then computes pairwise regulator overlap (Jaccard similarity) across all C(N,2) cancer-type pairs, identifies the convergent core (regulators present in all tested types), and classifies the overall pattern as:

- **Convergent** — mean pairwise Jaccard ≥ 0.40 and non-empty core: shared oncogenic rewiring across cancer types
- **Divergent** — mean pairwise Jaccard < 0.15 or empty core: type-specific regulatory programs
- **Mixed** — partial core with substantial type-specific regulators

Output: pairwise overlap table, convergent core table with CASCADE validation, known-driver status (IntOGen-sourced, same annotation as `compare_network_contexts`), and — per convergent-core regulator — which of the tested cancer types independently tissue-match it as an IntOGen driver, alongside a PubMed pair-novelty verdict, cancer-type-specific divergent regulator lists, and an optional GREmLN baseline section (each type's tumor-vs-population-average-baseline rewiring). Convergent-core regulators that are also known drivers are the highest-priority cross-cancer candidates; those additionally tissue-matched in the same tested cancer types are corroborated by two independent methods (ARACNe network convergence and IntOGen's mutational driver calling) rather than one. Use this to answer "is gene X's tumor regulatory wiring shared between cancer types?" — a distinct question from `compare_network_contexts`, which asks "how much did each tumor type rewire relative to the population-average baseline?"

### `fetch_tcga_methylation_correlation(regulator, target_genes, tcga_network, histology=None)`

Orthogonal TCGA validation tool. Queries cBioPortal for matched RNA-seq expression (RSEM) and HM450 methylation beta values across the tumour samples in the specified TCGA cohort, then computes the Spearman rank correlation between the regulator's expression and each target gene's methylation beta. A negative ρ (high regulator expression → low methylation) supports the hypothesis that regulator activity antagonises epigenetic silencing of that target.

Histology filter: pooled histologies can create or inflate correlations through between-group differences, so the tool restricts by cBioPortal `CANCER_TYPE_DETAILED`. Omit `histology` for the cohort default (`cesc` = Cervical Squamous Cell Carcinoma, `ucec` = Uterine Endometrioid Carcinoma; every other cohort runs unfiltered), pass an exact `CANCER_TYPE_DETAILED` value to choose one, or pass `all` to pool. The output always states the filter and, when unfiltered, the sample mix. If a requested filter cannot be applied the tool stops with an error rather than silently pooling.

Output: per-target Spearman ρ, two-tailed p-value, matched sample count, and direction annotation. Calls cBioPortal directly — no child server hop required.

## How It Works

Each tool makes a specific sequence of MCP calls to the child servers.

### `causal_chain_analysis` — TF path

```
1. CASCADE  ← get_gene_metadata(gene, cell_type)
              → gene_role: master_regulator | transcription_factor

2. [parallel]
   CASCADE  ← comprehensive_perturbation_analysis(gene, cell_type)
              → evidence_synthesis.key_findings (LINCS, DepMap, super-enhancer, DoRothEA)
   RegNetAgents ← comprehensive_gene_analysis(gene, cell_type)
              → network_rank, pathway_membership, domain_insights

3. Synthesis: for each candidate target — count independent evidence sources
   - network topology rank        [RegNetAgents]
   - pathway membership (Reactome)[RegNetAgents]
   - LINCS experimental knockdown [CASCADE]
   - DepMap CRISPR essentiality   [CASCADE]
   - super-enhancer / BET status  [CASCADE]
   - DoRothEA TF confidence tier  [CASCADE]
   - cBioPortal tumor expression  [CASCADE]
```

### `causal_chain_analysis` — Effector path

```
1. CASCADE  ← get_gene_metadata(gene, cell_type)
              → gene_role: effector | isolated

2. CASCADE  ← get_protein_interactions(gene)
              → PPI partners with STRING confidence scores

3. Find TF partner: classify top 10 PPI partners in parallel; pick highest-target TF

4. [parallel on TF partner]
   CASCADE  ← comprehensive_perturbation_analysis(tf_partner, cell_type)
   RegNetAgents ← comprehensive_gene_analysis(tf_partner, cell_type)

5. Return: gene → TF partner → downstream cascade → pathway annotation
   (e.g. APC → CTNNB1 → Wnt signaling)
```

This path is unreachable by either child server alone: CASCADE dead-ends on empty perturbation; RegNetAgents has no PPI data to bridge from effector to TF partner.

### `validate_therapeutic_targets`

```
1. [parallel]
   RegNetAgents ← comprehensive_gene_analysis → ranked upstream regulators (PageRank)
   CASCADE      ← therapeutic_target_discovery → super-enhancer + drug db candidates
   CASCADE      ← get_protein_interactions → top STRING PPI partners

2. Merge unique candidates from all three sources

3. [parallel, top 3 candidates]
   CASCADE ← comprehensive_perturbation_analysis(candidate, cell_type)

4. Return: 7-source corroboration table sorted by evidence count
```

### Synthesis Layer

The core of what Orchestra produces is a **corroboration count** per candidate — how many independent evidence sources agree. The LLM narrates this pre-scored table; it does not generate the scores.

| Evidence source | System | What it captures |
|---|---|---|
| PageRank rank | RegNetAgents | Topological centrality in GREmLN population-averaged network |
| Pathway membership | RegNetAgents | Reactome enrichment membership |
| LINCS knockdown | CASCADE | Experimental CRISPR knockdown response |
| DepMap essentiality | CASCADE | Fitness dependency across cancer cell lines |
| Super-enhancer | CASCADE | BET inhibitor sensitivity via dbSUPER |
| DoRothEA tier | CASCADE | Curated TF-regulon confidence (A–E) |
| cBioPortal expression | CASCADE | Primary tumor expression from TCGA/ICGC |

**Important limitation:** RegNetAgents networks are population-averaged (GREmLN corpus — heterogeneous mix of healthy and disease/cancer-infiltrating cell states; not purely normal). CASCADE LINCS/DepMap data are from cancer cell lines. Agreement between systems is methodologically independent but does not imply a matched biological context — it is a hypothesis generator, not experimental validation.

## Why Orchestra

### APC — the strict-necessity case

APC is a scaffold protein with no transcriptional targets. A perturbation query returns empty results. Orchestra:
1. Detects APC as effector automatically
2. Queries STRING PPI → CTNNB1 (combined_score 0.999)
3. Simulates CTNNB1 overexpression → 2,740 affected genes
4. Enriches cascade against Reactome → Wnt signaling pathway

Neither child server completes this analysis alone.

### BRD4→MYC — the complementarity case

CASCADE's super-enhancer analysis identifies BRD4 as a therapeutic target for MYC (MYC has super-enhancers in 32 cell types → BET inhibitor sensitivity). BRD4 is absent from the ARACNe TF network — expected, because BRD4 acts through chromatin-level co-activation, not direct transcriptional regulation. Orchestra presents both views together: CASCADE epigenetic evidence + RegNetAgents network absence, which is itself informative. BRD4→MYC via super-enhancers is published (Lovén et al. 2013, *Cell*); BET inhibitors are in clinical trials.

## Supported Cell Types

Both child servers support these cell types (use exact strings as `cell_type` parameter):

```
cd4_t_cells          cd8_t_cells
cd14_monocytes       cd16_monocytes
nk_cells             nkt_cells
cd20_b_cells         monocyte-derived_dendritic_cells
erythrocytes         epithelial_cell
```

## Installation

### Required

```bash
git clone https://github.com/jab57/Orchestra.git
cd Orchestra
python -m venv env
env\Scripts\activate       # Windows
# source env/bin/activate  # macOS/Linux
pip install -r requirements.txt
```

### Child Server Prerequisites

Orchestra spawns RegNetAgents and CASCADE as subprocesses. Each must be installed with its own virtual environment:

```
c:\Dev\RegNetAgents\   (or your path)
  ├── env\Scripts\python.exe   ← Orchestra uses this Python
  └── regnetagents_langgraph_mcp_server.py

c:\Dev\CASCADE\
  ├── env\Scripts\python.exe   ← Orchestra uses this Python
  └── cascade_langgraph_mcp_server.py
```

Orchestra uses each child server's own `env/Scripts/python.exe`, not its own Python. This keeps NumPy and other dependencies isolated across projects.

By default Orchestra looks for `RegNetAgents` and `CASCADE` folders next to the Orchestra folder (for example `../RegNetAgents`). If they are elsewhere, set `REGNETAGENTS_SERVER_PATH` and `CASCADE_SERVER_PATH` (to the server script or its folder) in `.env`, or in the `env` block of your Claude Desktop config. Each child folder may hold its virtual environment as `env`, `venv` or `.venv` (Windows `Scripts` or macOS/Linux `bin` layout); if none is found, Orchestra falls back to its own Python.

### TCGA Tumor-State Networks (Optional)

The `tcga_network` options (e.g. `tcga_network="cesc"`) use the 14 TCGA tumor-state ARACNe networks, which are loaded by the RegNetAgents and CASCADE child servers. **Orchestra does not ship or redistribute these networks.** The authors (Giorgi & Alvarez) publish them on Zenodo ([doi:10.5281/zenodo.22918956](https://doi.org/10.5281/zenodo.22918956)) under [CC BY-NC-ND 4.0](https://creativecommons.org/licenses/by-nc-nd/4.0/) (attribution; non-commercial use only; no sharing of modified versions). Each child server installs its own copy. For RegNetAgents, run `python scripts/setup_tcga_networks.py --accept-license` in its directory (see the [RegNetAgents installation guide](https://github.com/jab57/RegNetAgents/blob/main/INSTALL.md#optional-tcga-tumor-state-networks)). CASCADE has a separate setup step; follow the TCGA section of the [CASCADE README](https://github.com/jab57/CASCADE#readme). Do not share the locally built network caches, and do not use them for commercial work. Without them, everything except the TCGA-scoped analyses still works (GREmLN population-average baseline networks).

### Configure Environment

```bash
cp .env.example .env
```

Key variables:

| Variable | Default | Description |
|---|---|---|
| `REGNETAGENTS_SERVER_PATH` | `../RegNetAgents` | Path to the RegNetAgents server script or its folder |
| `CASCADE_SERVER_PATH` | `../CASCADE` | Path to the CASCADE server script or its folder |
| `USE_LLM_SYNTHESIS` | `false` | Enable LLM biological narrative in reports |
| `ORCHESTRA_REGNETAGENTS_LLM` | unset | By default Orchestra starts RegNetAgents with its LLM analyses off (Orchestra does not use them and they slow calls down). Set to `1` to keep RegNetAgents' own `USE_LLM_AGENTS` setting |
| `LLM_PROVIDER` | `ollama` | `ollama` \| `anthropic` |
| `ORCHESTRA_SSL_NO_VERIFY` | — | Set to `1` on networks with corporate SSL inspection |
| `NCBI_API_KEY` | — | NCBI API key for `novelty_assessment` (10 req/s with key, 3 without) |
| `REGNETAGENTS_TIMEOUT` | `20` | Per-tool timeout (seconds) |
| `CASCADE_TIMEOUT` | `30` | Per-tool timeout (seconds) |

### Verify Installation

First check that Orchestra can find its child servers and data (read-only; downloads nothing):

```bash
python verify_setup.py
```

Then run the unit tests:

```bash
pytest tests/
```

402 unit tests should pass. Integration tests (requiring live child servers) are skipped by default:

```bash
set ORCHESTRA_INTEGRATION_TESTS=1   # Windows
pytest tests/
```

Or run a live validation case:

```bash
python run_validation.py apc
```

### Claude Desktop Configuration

Add to `%APPDATA%\Claude\claude_desktop_config.json` (Windows) or `~/Library/Application Support/Claude/claude_desktop_config.json` (macOS):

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

Restart Claude Desktop after editing. The eleven Orchestra tools will appear in the tools list.

## Usage

### Run the Validation Script

```bash
python run_validation.py            # all three biological validation cases
python run_validation.py apc        # APC effector analysis (strict-necessity case)
python run_validation.py tp53       # TP53 causal chain (TF path sanity check)
python run_validation.py brd4       # MYC therapeutic targets (BRD4 complementarity)
```

Results saved to `outputs/validation_<case>_<timestamp>.txt`.

### Use from Python

```python
import asyncio
from orchestra_langgraph_workflow import OrchestraWorkflow

async def main():
    workflow = OrchestraWorkflow()

    # TF path: parallel RegNetAgents + CASCADE, cross-system corroboration
    result = await workflow.run_analysis(
        gene="TP53",
        cell_type="epithelial_cell",
        analysis_type="causal_chain",
    )
    print(result["final_report"])

    # Effector path: APC → CTNNB1 via PPI
    result = await workflow.run_analysis(
        gene="APC",
        cell_type="epithelial_cell",
        analysis_type="causal_chain",
    )

    # Therapeutic target validation: 7-source corroboration table
    result = await workflow.run_analysis(
        gene="MYC",
        cell_type="cd4_t_cells",
        analysis_type="therapeutic_validation",
    )

asyncio.run(main())
```

See `examples/` for focused scripts: `apc_effector_analysis.py`, `tp53_causal_chain.py`, `brd4_target_validation.py`.

### Example Prompts (Claude Desktop)

**Causal chain analysis:**
- "Run Orchestra causal chain analysis on TP53 in epithelial cells"
- "What drives APC loss in colorectal cancer? Use effector analysis."
- "Analyze MYC regulatory network in CD4 T cells"

**Therapeutic target validation:**
- "Find therapeutic targets for MYC in CD4 T cells using Orchestra"
- "What are the druggable upstream regulators of CTNNB1 in epithelial cells?"

**Novelty assessment:**
- "How novel is EHF as a cervical cancer target? Use Orchestra novelty assessment."
- "Check the PubMed literature for FOXM1 and TOP2A in head and neck squamous cancer"
- "Examine candidates for cervical cancer treatment and report on the novelty"

### LLM Synthesis Configuration

LLM synthesis is **off by default** (`USE_LLM_SYNTHESIS=false`). Orchestra returns structured text; Claude Desktop handles narrative interpretation. This is the recommended mode for MCP clients.

To enable a 2–3 sentence biological narrative prepended to each report:

**Option A: Ollama local (default, no API key)**

```bash
ollama pull llama3.1:8b
# Then set in .env:
USE_LLM_SYNTHESIS=true
LLM_PROVIDER=ollama
OLLAMA_MODEL=llama3.1:8b
```

**Option B: Anthropic**

```bash
USE_LLM_SYNTHESIS=true
LLM_PROVIDER=anthropic
LLM_API_KEY=sk-ant-...
LLM_MODEL=claude-haiku-4-5-20251001
```

| Variable | Default | Description |
|---|---|---|
| `USE_LLM_SYNTHESIS` | `false` | Enable LLM narrative |
| `LLM_PROVIDER` | `ollama` | `ollama` \| `anthropic` |
| `OLLAMA_MODEL` | `llama3.1:8b` | Ollama model name |
| `OLLAMA_HOST` | `http://localhost:11434` | Ollama server URL |
| `LLM_MODEL` | — | Override model (Anthropic only) |
| `LLM_API_KEY` | — | Required for Anthropic provider |

**Troubleshooting:**
- Ollama not running → `ollama serve` then retry
- Model not found → `ollama pull llama3.1:8b`
- SSL errors (corporate networks) → set `ORCHESTRA_SSL_NO_VERIFY=1` in `.env`

## Project Structure

```
Orchestra/
├── orchestra_mcp_server.py          # MCP server — exposes 11 composite tools to Claude Desktop
├── orchestra_langgraph_workflow.py  # LangGraph DAG, OrchestraState, all analysis paths
├── pubmed_client.py                 # NCBI E-utilities client for novelty_assessment
├── cbioportal_client.py             # cBioPortal REST client for fetch_tcga_methylation_correlation
├── mcp_client.py                    # MCPClient class, subprocess lifecycle, factory functions
├── run_validation.py                # Standalone validation runner (3 biological cases)
├── generate_figure.py               # Architecture figure generator
├── figure_architecture.png/.pdf     # Architecture figure
├── pyproject.toml                   # pytest configuration
├── requirements.txt                 # Python dependencies (exact versions)
├── .env.example                     # Environment variable template
├── docs/
│   ├── installation.md              # Step-by-step setup with troubleshooting
│   ├── usage.md                     # Tool reference and output interpretation
│   └── architecture.md             # Three-layer design and LangGraph DAG details
├── examples/
│   ├── apc_effector_analysis.py     # APC→CTNNB1 canonical effector use case
│   ├── tp53_causal_chain.py         # TP53 TF path demonstration
│   └── brd4_target_validation.py    # MYC/BRD4 therapeutic target validation
└── tests/
    ├── test_orchestra.py               # Routing, synthesis, report formatting (123 unit tests)
    ├── test_mcp_client.py              # MCP client lifecycle and tool call tests (17 tests)
    ├── test_graceful_degradation.py    # Degradation with mock clients (17 unit tests)
    ├── test_effector_analysis.py       # APC integration test (8 tests; requires child servers)
    ├── test_causal_chain.py            # TP53 integration test (9 tests; requires child servers)
    ├── test_gene_signature.py          # Gene signature path: routing, enrichment, synthesis, DoRothEA overlap (56 tests)
    ├── test_network_comparison.py      # GREmLN vs TCGA network comparison, incl. TCGA-only fallback when a gene has no GREmLN baseline (74 tests)
    ├── test_novelty_assessment.py      # PubMed novelty: mocked HTTP, verdict thresholds, cancer synonyms, pair thresholds (66 tests)
    ├── test_methylation_correlation.py # TCGA methylation-expression correlation: mocked cBioPortal REST (33 unit tests)
    ├── test_mcp_routing.py             # MCP tool name -> analysis_type routing, incl. tcga_network dispatch threading (7 tests)
    └── test_tcga_scoped_paths.py       # tcga_network scoping for causal_chain_analysis / validate_therapeutic_targets (12 tests)
```

## Performance

### Per-Tool Latency Budget

| Tool call | Timeout | Notes |
|---|---|---|
| `comprehensive_perturbation_analysis` | 60s | CASCADE — most variable; depends on LINCS/STRING API |
| `comprehensive_gene_analysis` | 60s | RegNetAgents — network + pathway + domain agents |
| `get_protein_interactions` | 15s | CASCADE — STRING API |
| Other CASCADE calls | 30s | get_gene_metadata, therapeutic_target_discovery |

### End-to-End Workflow

| Workflow | Measured time | Notes |
|---|---|---|
| TF path (`causal_chain_analysis`, TP53) | ~13s warm, ~26s first call | RegNetAgents + CASCADE run in parallel |
| Effector path (`causal_chain_analysis`, APC) | ~14–16s warm, ~24s first call | PPI lookup + parallel analysis on TF partner |
| Same query, per-call connections, cold start (direct Python use) | ~40s | Both child servers are spawned and loaded for the call |
| `validate_therapeutic_targets` (MYC, TP53) | ~48–61s warm, ~68–83s first call | 3 parallel candidate extractions + 3 parallel validations |

Measured 2026-12-01 on one Windows machine with persistent connections (the mode the MCP server uses), 3 runs per gene, epithelial_cell; "warm" is runs 2–3 (the range for `validate_therapeutic_targets`, the median for the causal-chain rows). Times vary with the machine, the state of the child servers' caches, and a local Ollama model if RegNetAgents uses one for narratives. The first call on a freshly started child server gets a one-time timeout grace (default 180s, `ORCHESTRA_COLD_START_GRACE`; set 0 to disable) because RegNetAgents loads its network data lazily.

### Manual vs. Orchestra

| Approach | Steps | Tool calls | Estimated time |
|---|---|---|---|
| Manual (APC use case) | 7 steps (query → dead-end → PPI → reason → simulate → enrich → interpret) | 6+ | ~20 min (estimate, not timed) |
| Orchestra | 1 query | 1 | ~15–40s (measured, see above) |

## Requirements

- Python 3.10+
- [RegNetAgents](https://github.com/jab57/RegNetAgents) — regulatory network analysis
- [CASCADE](https://github.com/jab57/CASCADE) — perturbation simulation and experimental corroboration
- `mcp==1.9.1`, `langgraph==0.2.34`, `python-dotenv==1.0.1`, `requests==2.32.5`, `scipy==1.16.3`
- `ollama==0.6.1` — required only when `USE_LLM_SYNTHESIS=true` and `LLM_PROVIDER=ollama`
- `anthropic==0.97.0` — required only when `LLM_PROVIDER=anthropic`

## Running Tests

```bash
pip install pytest pytest-cov pytest-asyncio
pytest tests/ -v
```

Unit tests (402) run without live child servers. Integration tests (20) require RegNetAgents and CASCADE:

```bash
set ORCHESTRA_INTEGRATION_TESTS=1
pytest tests/ -v
```

See [CONTRIBUTING.md](CONTRIBUTING.md) for coverage commands and testing guidelines.

## Citation

```bibtex
@software{bird2026orchestra,
  author       = {Bird, Jose},
  title        = {Orchestra: MCP-Level Composition of Bioinformatics Servers for Multi-System Causal Reasoning},
  year         = {2026},
  url          = {https://github.com/jab57/Orchestra},
  doi          = {10.5281/zenodo.21192968}
}
```

## Related Publications

- Bird, J. (2026). *DACH1 expression is inversely associated with promoter methylation of CADM1, ESR1, and SLIT2 in TCGA cervical squamous carcinoma: a network-based candidate regulator discovery.* Research Square preprint. https://doi.org/10.21203/rs.3.rs-10386608/v1

  A biological application of Orchestra's `analyze_gene_signature` and `fetch_tcga_methylation_correlation` tools. Preprint, not yet peer-reviewed.

## License

MIT License — see [LICENSE](LICENSE)

This covers Orchestra's code. Third-party data keeps its upstream license: the TCGA ARACNe networks are CC BY-NC-ND 4.0 and are not redistributed (see [TCGA Tumor-State Networks](#tcga-tumor-state-networks-optional)). `dach1_partial_corr_cesc.csv` contains per-sample expression and methylation values from the TCGA Cervical Squamous Cell Carcinoma cohort (TCGA-CESC), retrieved from [cBioPortal](https://www.cbioportal.org) (open-access TCGA data; TCGA Research Network, cBioPortal: Cerami et al. 2012, Gao et al. 2013). The `gse68339_*` files derive from GEO series GSE68339. The data files in `revision_checks/` are derived the same way: `target_expression_cesc.csv` and `cbioportal_extra_meth_cesc.csv` (TCGA-CESC values from cBioPortal), `purity_absolute_cesc.csv` (ABSOLUTE purity calls from the GDC PanCanAtlas release), `item3_null_all_genes_A.csv` (one correlation per gene, computed from probe-level HM450 data on the UCSC Xena GDC hub; aggregate values only, no per-sample data) and `item8_pubmed_results.tsv` (PubMed titles and identifiers). cBioPortal data are available under the Open Database License (ODbL) with attribution to the original studies, and the cBioPortal-derived files here are shared on the same terms.
