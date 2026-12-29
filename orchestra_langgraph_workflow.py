"""
Orchestra: LangGraph workflow for MCP-over-MCP orchestration.

Issue #2 implemented: effector path (APC→CTNNB1 proof of concept)
Issue #3 implemented: TF path (TP53, BRD4→MYC — parallel RegNetAgents + CASCADE)
Issue #4 implemented: therapeutic target validation (MYC→BRD4 via super-enhancers + PPI)
Issue #9 implemented: cross-system discordance reporting (discordance_flags in synthesis layer)
Issue #10 implemented: gene signature driver analysis (analyze_gene_signature — DEG list → ranked TF drivers)
Issue #11 implemented: cross-cell-type context comparison (compare_cell_contexts — 7-source heatmap across N cell types)
Issue #13 implemented: GREmLN vs TCGA network context comparison (compare_network_contexts — conservation + CASCADE validation)
GitHub #14 implemented: tumor-vs-tumor network comparison (compare_tumor_networks — cross-cancer convergence analysis)
"""

import asyncio
import logging
import math
import os
from collections.abc import Callable, Coroutine
from contextvars import ContextVar
from typing import Any, Optional, TypedDict

from dotenv import load_dotenv
from langgraph.graph import END, StateGraph

load_dotenv()

from mcp_client import (
    TIMEOUT_MASTER_REGULATORS,
    TIMEOUT_NETWORK,
    TIMEOUT_NETWORK_COMPARISON,
    TIMEOUT_PERTURBATION,
    TIMEOUT_PPI,
    make_cascade_client,
    make_regnetagents_client,
)

logger = logging.getLogger(__name__)

# Gene-signature path: regulators shown / sent on for validation, and how many to fetch so BH covers the
# whole family tested (a network has well under 5000 regulators).
SIGNATURE_TOP_N = 10
SIGNATURE_BH_FETCH_N = 5000

# Task-local progress callback — inherited by asyncio sub-tasks (gather), safe for concurrent calls.
_progress_cb: ContextVar[Callable[[str], Coroutine] | None] = ContextVar(
    "_progress_cb", default=None
)


_TCGA_TO_CANCER_CONTEXT: dict[str, str] = {
    "blca": "bladder cancer",
    "brca": "breast cancer",
    "cesc": "cervical cancer",
    "coad": "colorectal",
    "hnsc": "head and neck squamous",
    "kirc": "kidney clear cell carcinoma",
    "lihc": "hepatocellular carcinoma",
    "luad": "lung adenocarcinoma",
    "lusc": "lung squamous cell carcinoma",
    "ov": "ovarian cancer",
    "paad": "pancreatic cancer",
    "prad": "prostate cancer",
    "stad": "gastric cancer",
    "ucec": "endometrial cancer",
}


class OrchestraState(TypedDict):
    # Input
    gene: str
    cell_type: str
    analysis_type: str       # "causal_chain", "therapeutic_validation", "effector_analysis"
    analysis_depth: str      # "basic", "comprehensive"

    # Gene classification (from CASCADE get_gene_metadata)
    gene_role: Optional[str]      # master_regulator, transcription_factor, effector, isolated
    ensembl_id: Optional[str]

    # Effector path: TF partner found via PPI
    tf_partner: Optional[str]

    # RegNetAgents results (via MCP)
    network_analysis: Optional[dict]
    network_stats: Optional[dict]   # query_network result — true num_targets/num_regulators
    network_targets: Optional[dict] # query_network(gene_neighbors) — full ranked target list
    pathway_enrichment: Optional[dict]
    domain_insights: Optional[dict]

    # CASCADE results (via MCP)
    perturbation_result: Optional[dict]
    ppi_interactions: Optional[dict]
    lincs_effects: Optional[dict]
    depmap_essentiality: Optional[dict]

    # Gene signature analysis (Issue #10 + GitHub #13)
    gene_signature: Optional[list]    # input DEG list for analyze_gene_signature
    master_regulators: Optional[dict] # RegNetAgents find_master_regulators output
    cancer_contexts: Optional[list]   # cancer contexts for cross-context novelty gap (GitHub #13)
    cross_context_novelty: Optional[dict]  # {reg: {ctx: novelty_result}} from GitHub #13
    driver_annotation_available: Optional[bool]  # IntOGen annotate_cancer_drivers reachable for this run

    # Cross-cell-type comparison (Issue #11)
    cell_types: Optional[list]        # input list of cell types for compare_cell_contexts
    comparison_results: Optional[dict] # per-cell-type {network, perturbation} results

    # GREmLN vs TCGA network context comparison (Issue #13)
    cancer_type: Optional[str]        # TCGA cancer type (e.g. "hnsc", "brca")
    network_comparison: Optional[dict] # RegNetAgents compare_network_contexts output + CASCADE validation
    network_comparison_tcga_fallback: Optional[dict]  # TCGA-only regulator view when the gene has no
        # GREmLN baseline (compare_network_contexts errors) — purely additive/display-only; never
        # feeds validate_tumor_acquired scoring, so that path's existing behavior is unchanged.
    validate_tumor_acquired: Optional[bool]  # opt-in: also CASCADE-validate the tumor_state_only tier (default False)
    rank_tumor_acquired: Optional[bool]  # opt-in: order the tumor_state_only tier by ARACNe MI weight before capping (default False = alphabetical)

    # Tumor-vs-tumor comparison (GitHub #14)
    cancer_types: Optional[list]           # list of TCGA codes for compare_tumor_networks
    include_gremln_baseline: Optional[bool]  # include GREmLN-vs-tumor baseline stats alongside tumor-vs-tumor
    tumor_network_results: Optional[dict]  # {cancer_type: compare_network_contexts result} + "_cascade_validation"

    # PubMed novelty assessment (Issue #15)
    cancer_context: Optional[str]     # plain-text cancer context for PubMed queries (e.g. "head and neck squamous")
    gene2: Optional[str]              # optional second gene for gene-pair novelty queries
    novelty_result: Optional[dict]    # structured result from pubmed_client.novelty_assessment
    edge_novelty_results: Optional[list]  # list of pair novelty dicts from Issue #16

    # Composite results
    validated_targets: Optional[list]
    causal_chain: Optional[dict]
    synthesis: Optional[dict]      # structured evidence table from _synthesize

    # Workflow state
    completed_steps: list
    errors: dict

    # Output
    final_report: Optional[str]


def _findings_text(findings) -> str:
    """Lower-cased CASCADE key_findings for keyword matching, without failure notices.

    CASCADE >= the cBioPortal fix adds "TCGA primary tumor ... data is unavailable (cBioPortal
    request failed: ...)" when a lookup fails. That sentence names the source it could not reach,
    so substring matching on "cbioportal" would score an outage as corroborating evidence.
    """
    return "\n".join(
        str(f) for f in (findings or []) if "data is unavailable" not in str(f)
    ).lower()


class OrchestraWorkflow:
    """
    LangGraph DAG that orchestrates RegNetAgents and CASCADE via MCP protocol calls.

    MCP clients are opened in run_analysis for the duration of the workflow.

    LLM synthesis is optional (USE_LLM_SYNTHESIS=false by default) and follows the
    same provider pattern as CASCADE and RegNetAgents:
      LLM_PROVIDER=ollama (default) | anthropic
      OLLAMA_MODEL, OLLAMA_HOST, OLLAMA_TEMPERATURE, OLLAMA_MAX_TOKENS, OLLAMA_TIMEOUT
      LLM_MODEL, LLM_API_KEY  (used when LLM_PROVIDER=anthropic)

    When disabled (default), _generate_report returns formatted structured text and
    Claude Desktop handles narrative interpretation. When enabled, a 2-3 sentence
    biological narrative is prepended — useful for standalone script output.
    """

    def __init__(self):
        self.graph = self._build_graph()
        self._cascade = None
        self._regnetagents = None
        # Persistent connections set by MCP server at startup to avoid per-call cold starts
        self._persistent_cascade: Any = None
        self._persistent_regnetagents: Any = None
        # Event set when persistent connections are ready — callers wait on this
        # instead of spawning a second subprocess during cold start
        self._persistent_ready: asyncio.Event = asyncio.Event()
        # True only when a host (the MCP server) has announced that it is opening persistent
        # connections in the background. Only then may run_analysis() answer "warming up";
        # direct Python callers leave this False and simply use per-call connections.
        self._persistent_expected: bool = False

        # Optional LLM synthesis — disabled by default
        self.use_llm = os.getenv("USE_LLM_SYNTHESIS", "false").lower() == "true"
        self.llm_client: Any = None
        self.llm_available = self._initialize_llm() if self.use_llm else False
        self.ollama_model = os.getenv("OLLAMA_MODEL", "llama3.1:8b")
        self.ollama_temperature = float(os.getenv("OLLAMA_TEMPERATURE", "0.3"))
        self.ollama_max_tokens = int(os.getenv("OLLAMA_MAX_TOKENS", "2000"))

    # ------------------------------------------------------------------
    # LLM provider initialization (mirrors CASCADE / RegNetAgents pattern)
    # ------------------------------------------------------------------

    def _initialize_llm(self) -> bool:
        provider = os.getenv("LLM_PROVIDER", "ollama").lower()
        if provider == "ollama":
            return self._initialize_ollama_provider()
        elif provider == "anthropic":
            return self._initialize_anthropic_provider()
        else:
            logger.error(f"Unknown LLM_PROVIDER: {provider}. Use: ollama | anthropic")
            return False

    def _initialize_ollama_provider(self) -> bool:
        try:
            import ollama
        except ImportError:
            logger.warning("ollama package not installed. Run: pip install ollama")
            return False

        api_key = os.getenv("OLLAMA_API_KEY")
        if api_key:
            logger.info("Using Ollama Cloud (API key detected)")
            self.llm_client = ollama.Client(
                host="https://ollama.com",
                headers={"Authorization": f"Bearer {api_key}"},
            )
        else:
            host = os.getenv("OLLAMA_HOST", "http://localhost:11434")
            logger.info(f"Using local Ollama at {host}")
            self.llm_client = ollama.Client(host=host)

        try:
            models_response = self.llm_client.list()
            available = []
            for m in models_response.models if hasattr(models_response, "models") else models_response:
                name = getattr(m, "model", None) or getattr(m, "name", None) or (m.get("name") if isinstance(m, dict) else None)
                if name:
                    available.append(name)
            model_name = os.getenv("OLLAMA_MODEL", "llama3.1:8b")
            if model_name not in available:
                logger.error(f"Ollama model '{model_name}' not found. Available: {available}")
                logger.error(f"Run: ollama pull {model_name}")
                return False
            logger.info(f"Ollama available, model: {model_name}")
            return True
        except Exception as e:
            logger.warning(f"Ollama not available: {e}")
            return False

    def _initialize_anthropic_provider(self) -> bool:
        try:
            import anthropic
            api_key = os.getenv("LLM_API_KEY")
            if not api_key:
                logger.error("LLM_API_KEY required for anthropic provider")
                return False
            self.llm_client = anthropic.AsyncAnthropic(api_key=api_key)
            model = os.getenv("LLM_MODEL", "claude-haiku-4-5-20251001")
            logger.info(f"Anthropic provider initialized, model: {model}")
            return True
        except ImportError:
            logger.error("anthropic package not installed. Run: pip install anthropic")
            return False
        except Exception as e:
            logger.error(f"Anthropic provider initialization failed: {e}")
            return False

    async def _emit(self, msg: str) -> None:
        cb = _progress_cb.get()
        if cb is not None:
            try:
                await cb(msg)
            except Exception:
                pass

    async def _call_llm(self, prompt: str, system_prompt: Optional[str] = None) -> str:
        provider = os.getenv("LLM_PROVIDER", "ollama").lower()
        if provider == "ollama":
            return await self._call_ollama_provider(prompt, system_prompt)
        elif provider == "anthropic":
            return await self._call_anthropic_provider(prompt, system_prompt)
        raise ValueError(f"Unknown LLM_PROVIDER: {provider}")

    async def _call_ollama_provider(self, prompt: str, system_prompt: Optional[str] = None) -> str:
        timeout = int(os.getenv("OLLAMA_TIMEOUT", "60"))
        messages = []
        if system_prompt:
            messages.append({"role": "system", "content": system_prompt})
        messages.append({"role": "user", "content": prompt})

        for attempt in range(2):
            try:
                response = await asyncio.wait_for(
                    asyncio.to_thread(
                        self.llm_client.chat,
                        model=self.ollama_model,
                        messages=messages,
                        options={
                            "temperature": self.ollama_temperature,
                            "num_predict": self.ollama_max_tokens,
                        },
                    ),
                    timeout=timeout,
                )
                return response.message.content or ""
            except Exception as e:
                if attempt == 1:
                    raise
                logger.warning(f"Ollama call failed (attempt 1): {e}, retrying...")
                await asyncio.sleep(1)
        raise RuntimeError("unreachable")

    async def _call_anthropic_provider(self, prompt: str, system_prompt: Optional[str] = None) -> str:
        model = os.getenv("LLM_MODEL", "claude-haiku-4-5-20251001")
        timeout = int(os.getenv("OLLAMA_TIMEOUT", "60"))

        for attempt in range(2):
            try:
                kwargs = {
                    "model": model,
                    "max_tokens": self.ollama_max_tokens,
                    "messages": [{"role": "user", "content": prompt}],
                }
                if system_prompt:
                    kwargs["system"] = system_prompt
                response = await asyncio.wait_for(
                    self.llm_client.messages.create(**kwargs),
                    timeout=timeout,
                )
                return response.content[0].text
            except Exception as e:
                if attempt == 1:
                    raise
                logger.warning(f"Anthropic call failed (attempt 1): {e}, retrying...")
                await asyncio.sleep(1)
        raise RuntimeError("unreachable")

    # ------------------------------------------------------------------
    # Graph
    # ------------------------------------------------------------------

    def _build_graph(self) -> StateGraph:
        graph = StateGraph(OrchestraState)

        graph.add_node("initialize", self._initialize)
        graph.add_node("classify_gene", self._classify_gene)
        graph.add_node("route_analysis", self._route_analysis)
        graph.add_node("run_tf_path", self._run_tf_path)
        graph.add_node("run_effector_path", self._run_effector_path)
        graph.add_node("run_validation_path", self._run_validation_path)
        graph.add_node("run_signature_path", self._run_signature_path)
        graph.add_node("run_comparison_path", self._run_comparison_path)
        graph.add_node("run_network_comparison_path", self._run_network_comparison_path)
        graph.add_node("run_novelty_path", self._run_novelty_path)
        graph.add_node("run_tumor_network_comparison_path", self._run_tumor_network_comparison_path)
        graph.add_node("synthesize", self._synthesize)
        graph.add_node("run_edge_novelty", self._run_edge_novelty)
        graph.add_node("generate_report", self._generate_report)

        graph.set_entry_point("initialize")
        graph.add_edge("initialize", "classify_gene")
        graph.add_edge("classify_gene", "route_analysis")
        graph.add_conditional_edges(
            "route_analysis",
            self._routing_decision,
            {
                "tf_path": "run_tf_path",
                "effector_path": "run_effector_path",
                "validation_path": "run_validation_path",
                "signature_path": "run_signature_path",
                "comparison_path": "run_comparison_path",
                "network_comparison_path": "run_network_comparison_path",
                "novelty_path": "run_novelty_path",
                "tumor_network_comparison_path": "run_tumor_network_comparison_path",
            },
        )
        graph.add_edge("run_tf_path", "synthesize")
        graph.add_edge("run_effector_path", "synthesize")
        graph.add_edge("run_validation_path", "synthesize")
        graph.add_edge("run_signature_path", "synthesize")
        graph.add_edge("run_comparison_path", "synthesize")
        graph.add_edge("run_network_comparison_path", "synthesize")
        graph.add_edge("run_novelty_path", "synthesize")
        graph.add_edge("run_tumor_network_comparison_path", "synthesize")
        graph.add_edge("synthesize", "run_edge_novelty")
        graph.add_edge("run_edge_novelty", "generate_report")
        graph.add_edge("generate_report", END)

        return graph.compile()

    # ------------------------------------------------------------------
    # Routing
    # ------------------------------------------------------------------

    def _routing_decision(self, state: OrchestraState) -> str:
        if state.get("analysis_type") == "gene_signature":
            return "signature_path"
        if state.get("analysis_type") == "cell_context_comparison":
            return "comparison_path"
        if state.get("analysis_type") == "network_comparison":
            return "network_comparison_path"
        if state.get("analysis_type") == "tumor_network_comparison":
            return "tumor_network_comparison_path"
        if state.get("analysis_type") == "novelty_assessment":
            return "novelty_path"
        if state.get("analysis_type") == "therapeutic_validation":
            return "validation_path"
        if state.get("analysis_type") == "effector_analysis":
            return "effector_path"
        role = state.get("gene_role") or "isolated"
        if role in ("master_regulator", "transcription_factor", "minor_regulator"):
            return "tf_path"
        return "effector_path"

    # ------------------------------------------------------------------
    # Nodes
    # ------------------------------------------------------------------

    def _initialize(self, state: OrchestraState) -> OrchestraState:
        state["completed_steps"] = []
        state["errors"] = {}
        return state

    async def _classify_gene(self, state: OrchestraState) -> OrchestraState:
        """Call CASCADE get_gene_metadata to determine gene role and routing."""
        # Signature, comparison, and novelty analyses have no single cell_type to classify — skip.
        if state.get("analysis_type") in ("gene_signature", "cell_context_comparison", "novelty_assessment", "tumor_network_comparison"):
            state["completed_steps"].append("classify_gene")
            return state
        cancer_type = state.get("cancer_type") or None
        params = {"gene": state["gene"], "cell_type": state["cell_type"]}
        if cancer_type:
            # get_gene_metadata now supports TCGA scoping (CASCADE, 2026-08-30) -- classify
            # against the requested tumor network instead of always GREmLN, so a gene whose
            # role differs between networks routes to the correct path (TF vs. effector).
            params["network_source"] = "tcga"
            params["tcga_network"] = cancer_type
        try:
            meta = await self._cascade.call_tool("get_gene_metadata", params)
            state["gene_role"] = meta.get("gene_type")
            state["ensembl_id"] = meta.get("ensembl_id")
        except Exception as e:
            state["errors"]["classify_gene"] = str(e)
            state["gene_role"] = "effector"  # safe default
        state["completed_steps"].append("classify_gene")
        return state

    def _route_analysis(self, state: OrchestraState) -> OrchestraState:
        state["completed_steps"].append("route_analysis")
        return state

    @staticmethod
    def _rna_gene_analysis_params(gene: str, cell_type: str, cancer_type: Optional[str]) -> dict:
        """RegNetAgents comprehensive_gene_analysis params — TCGA-scoped when cancer_type is set,
        else the population-averaged GREmLN network (comprehensive_gene_analysis's own default)."""
        params = {"gene": gene, "cell_type": cell_type}
        if cancer_type:
            params["tcga_network"] = cancer_type
        return params

    @staticmethod
    def _cascade_perturbation_params(gene: str, cell_type: str, cancer_type: Optional[str]) -> dict:
        """CASCADE comprehensive_perturbation_analysis params — TCGA-scoped when cancer_type is
        set, else the population-averaged GREmLN network (the tool's own default)."""
        params = {"gene": gene, "cell_type": cell_type}
        if cancer_type:
            params["network_source"] = "tcga"
            params["tcga_network"] = cancer_type
        return params

    async def _run_tf_path(self, state: OrchestraState) -> OrchestraState:
        """
        TF / master regulator path: run RegNetAgents comprehensive network analysis and
        CASCADE perturbation in parallel, then cross-system synthesis in _synthesize.

        This is the core contribution — genes corroborated by both RegNetAgents
        network topology and CASCADE experimental data score higher than either alone.
        """
        gene = state["gene"]
        cell_type = state["cell_type"]
        cancer_type = state.get("cancer_type") or None

        network_label = f"TCGA {cancer_type.upper()}" if cancer_type else f"GREmLN {cell_type}"
        await self._emit(f"[Orchestra] Running RegNetAgents + CASCADE in parallel for {gene} in {network_label}...")
        neighbors_params = {"query_type": "gene_neighbors", "gene": gene, "cell_type": cell_type}
        if cancer_type:
            neighbors_params["network_source"] = "tcga"
            neighbors_params["tcga_network"] = cancer_type
        rna_result, cascade_result, neighbors_result = await asyncio.gather(
            self._regnetagents.call_tool(
                "comprehensive_gene_analysis",
                self._rna_gene_analysis_params(gene, cell_type, cancer_type),
                timeout_seconds=TIMEOUT_NETWORK,
            ),
            self._cascade.call_tool(
                "comprehensive_perturbation_analysis",
                self._cascade_perturbation_params(gene, cell_type, cancer_type),
                timeout_seconds=TIMEOUT_PERTURBATION,
            ),
            self._regnetagents.call_tool(
                "query_network",
                neighbors_params,
                timeout_seconds=TIMEOUT_NETWORK,
            ),
            return_exceptions=True,
        )

        if isinstance(rna_result, Exception):
            state["errors"]["network"] = str(rna_result)
        else:
            state["network_analysis"] = rna_result

        if isinstance(cascade_result, Exception):
            state["errors"]["perturbation"] = str(cascade_result)
        else:
            state["perturbation_result"] = cascade_result

        if not isinstance(neighbors_result, BaseException) and not (neighbors_result or {}).get("error"):
            state["network_targets"] = neighbors_result

        state["completed_steps"].append("run_tf_path")
        return state

    async def _run_effector_path(self, state: OrchestraState) -> OrchestraState:
        """
        Effector path: PPI → TF partner → parallel CASCADE perturbation + RegNetAgents analysis.
        Implements the APC→CTNNB1 use case and generalizes to other scaffold genes.
        """
        gene = state["gene"]
        cell_type = state["cell_type"]
        cancer_type = state.get("cancer_type") or None

        # Step 1: get PPI partners and find the most influential TF
        await self._emit(f"[Orchestra] Finding TF partner for {gene} via STRING PPI...")
        try:
            ppi = await self._cascade.call_tool(
                "get_protein_interactions",
                {"gene": gene},
                timeout_seconds=TIMEOUT_PPI,
            )
            state["ppi_interactions"] = ppi
            if ppi.get("error"):
                # CASCADE reports a failed STRING lookup (e.g. a blocked connection) as an
                # error dict, not an exception; keep the real message instead of "no partner".
                state["errors"]["ppi"] = str(ppi["error"])
            tf_partner = await self._find_tf_partner(ppi.get("interactions", []), cell_type)
            state["tf_partner"] = tf_partner
        except Exception as e:
            state["errors"]["ppi"] = str(e)
            state["completed_steps"].append("run_effector_path")
            return state

        if not tf_partner:
            state["errors"]["tf_partner"] = f"No TF partner found in PPI for {gene}"
            state["completed_steps"].append("run_effector_path")
            return state

        # Step 2: parallel CASCADE perturbation + RegNetAgents network analysis on TF partner
        await self._emit(f"[Orchestra] Running parallel CASCADE + RegNetAgents for TF partner {tf_partner}...")
        cascade_result, rna_result = await asyncio.gather(
            self._cascade.call_tool(
                "comprehensive_perturbation_analysis",
                self._cascade_perturbation_params(tf_partner, cell_type, cancer_type),
                timeout_seconds=TIMEOUT_PERTURBATION,
            ),
            self._regnetagents.call_tool(
                "comprehensive_gene_analysis",
                self._rna_gene_analysis_params(tf_partner, cell_type, cancer_type),
                timeout_seconds=TIMEOUT_NETWORK,
            ),
            return_exceptions=True,
        )

        if isinstance(cascade_result, Exception):
            state["errors"]["perturbation"] = str(cascade_result)
        else:
            state["perturbation_result"] = cascade_result

        if isinstance(rna_result, Exception):
            state["errors"]["network"] = str(rna_result)
        else:
            state["network_analysis"] = rna_result

        state["completed_steps"].append("run_effector_path")
        return state

    async def _find_tf_partner(
        self, interactions: list[dict], cell_type: str
    ) -> Optional[str]:
        """
        Find the highest-influence TF partner from PPI interactions.
        Checks top 10 partners in parallel; returns the TF with the most downstream targets.
        """
        top = sorted(interactions, key=lambda x: x.get("combined_score", 0), reverse=True)[:10]
        if not top:
            return None

        async def classify(partner: str) -> tuple[str, bool, int]:
            try:
                meta = await self._cascade.call_tool(
                    "get_gene_metadata", {"gene": partner, "cell_type": cell_type}
                )
                is_tf = meta.get("is_transcription_factor", False) or meta.get(
                    "gene_type"
                ) in ("master_regulator", "transcription_factor")
                return partner, is_tf, meta.get("num_targets", 0)
            except Exception:
                return partner, False, 0

        results = await asyncio.gather(*[classify(p["partner"]) for p in top])
        tf_candidates = [(name, n_targets) for name, is_tf, n_targets in results if is_tf]
        if not tf_candidates:
            return None
        return max(tf_candidates, key=lambda x: x[1])[0]

    async def _run_signature_path(self, state: OrchestraState) -> OrchestraState:
        """
        Gene signature driver analysis path (Issue #10).

        1. RegNetAgents find_master_regulators — ranks TFs by Fisher enrichment in the
           input gene set; uses ARACNe regulon overlap, not MR inference.
        2. Parallel CASCADE comprehensive_perturbation_analysis on the top 3 TFs —
           adds experimental validation (LINCS, DepMap, super-enhancers, etc.).

        Synthesis in _synthesize_signature_path combines:
          - Signature coverage % (overlap_count / genes resolved in network, from RegNetAgents)
          - 7-source corroboration count (from CASCADE evidence_synthesis)
        to produce a ranked driver table neither system alone can generate.
        """
        gene_signature = state.get("gene_signature") or []
        cell_type = state["cell_type"]

        if not gene_signature:
            state["errors"]["signature_path"] = "gene_signature is empty"
            state["completed_steps"].append("run_signature_path")
            return state

        # Step 1: RegNetAgents master regulator enrichment analysis
        conn_mode = "persistent" if self._regnetagents is self._persistent_regnetagents else "per-call"
        tcga_network = state.get("cancer_type")
        network_label = f"TCGA {tcga_network.upper()}" if tcga_network else f"GREmLN {cell_type}"
        await self._emit(
            f"[Orchestra] Running Fisher enrichment across all regulators "
            f"for {len(gene_signature)}-gene signature in {network_label} "
            f"[connection: {conn_mode}] (this may take several minutes)..."
        )
        try:
            # asyncio.wait_for enforces the cut independently of the MCP library's
            # read_timeout_seconds, which does not reliably cancel hung stdio calls on Windows.
            # 200s gives RegNetAgents room to complete (TIMEOUT_MASTER_REGULATORS=300s)
            # while staying under Claude Desktop's ~240s hard timeout.
            # Fetch every regulator's Fisher p so BH runs over the full family tested, not just
            # the 10 shown; the list is trimmed back to the top 10 below.
            mr_params = {"gene_set": gene_signature, "cell_type": cell_type, "top_n": SIGNATURE_BH_FETCH_N}
            tcga_network = state.get("cancer_type")
            if tcga_network:
                mr_params["network_source"] = "tcga"
                mr_params["tcga_network"] = tcga_network
            mr_result = await asyncio.wait_for(
                self._regnetagents.call_tool(
                    "find_master_regulators",
                    mr_params,
                    timeout_seconds=TIMEOUT_MASTER_REGULATORS,
                ),
                timeout=200.0,
            )
            all_regs = mr_result.get("master_regulators") or []
            n_tested = (mr_result.get("query_summary") or {}).get("total_regulators_tested") or len(all_regs)
            adj = self._bh_correct([r.get("p_value", 1.0) for r in all_regs], n_total=n_tested)
            for reg, a in zip(all_regs, adj):
                reg["p_value_adj"] = a
            mr_result["master_regulators"] = all_regs[:SIGNATURE_TOP_N]
            state["master_regulators"] = mr_result
        except Exception as e:
            await self._emit(f"[Orchestra] find_master_regulators failed: {type(e).__name__}: {e}")
            state["errors"]["master_regulators"] = str(e)
            state["completed_steps"].append("run_signature_path")
            return state

        # DoRothEA regulon overlap: for each candidate driver, count how many
        # signature genes appear in the TF's DoRothEA regulon (independent of ARACNe).
        mr_list = mr_result.get("master_regulators") or []
        all_tfs = [r["gene"] for r in mr_list]
        if all_tfs and self._cascade is not None:
            signature_set = {g.upper() for g in gene_signature}

            async def _fetch_regulon(tf: str) -> tuple:
                try:
                    res = await asyncio.wait_for(
                        self._cascade.call_tool(
                            "get_tf_regulon",
                            {"gene": tf},
                            timeout_seconds=30,
                        ),
                        timeout=30.0,
                    )
                    targets = {t.upper() for t in (res.get("targets") or [])}
                    return tf, len(targets & signature_set)
                except Exception:
                    return tf, 0

            regulon_results = await asyncio.gather(*[_fetch_regulon(tf) for tf in all_tfs])
            dorothea_overlap_map = dict(regulon_results)
            for entry in mr_list:
                entry["dorothea_overlap"] = dorothea_overlap_map.get(entry["gene"], 0)

        # IntOGen driver annotation (one batched call across all candidate TFs) —
        # mirrors the annotation compare_network_contexts already returns for
        # Pipelines 2/8/9; find_master_regulators has no driver info of its own.
        if all_tfs and self._regnetagents is not None:
            driver_params: dict = {"genes": all_tfs}
            if tcga_network:
                driver_params["cancer_type"] = tcga_network
            try:
                driver_result = await asyncio.wait_for(
                    self._regnetagents.call_tool(
                        "annotate_cancer_drivers",
                        driver_params,
                        timeout_seconds=30,
                    ),
                    timeout=30.0,
                )
                annotation_available = bool(
                    driver_result.get("driver_annotation_available")
                ) and "error" not in driver_result
                state["driver_annotation_available"] = annotation_available
                driver_map = driver_result.get("results") or {}
                for entry in mr_list:
                    d = driver_map.get(entry["gene"].upper()) or {}
                    entry["is_known_driver"] = bool(d.get("is_driver", False))
                    entry["driver_role"] = d.get("role")
                    entry["tissue_matched"] = d.get("tissue_matched")
            except Exception as e:
                await self._emit(f"[Orchestra] annotate_cancer_drivers failed: {type(e).__name__}: {e}")
                state["driver_annotation_available"] = False

        # Step 2: parallel CASCADE validation on top 3 enriched TFs
        top_tfs = [
            r["gene"]
            for r in (mr_result.get("master_regulators") or [])[:3]
        ]
        if top_tfs:
            await self._emit(f"[Orchestra] Validating top TFs via CASCADE: {', '.join(top_tfs)}")
            # Sequential (not concurrent) to prevent 24+ simultaneous cBioPortal connections
            # overwhelming the corporate SSL proxy (8 threads × 3 genes = 24 concurrent HTTPS).
            validation_results = []
            for tf in top_tfs:
                try:
                    res = await asyncio.wait_for(
                        self._cascade.call_tool(
                            "comprehensive_perturbation_analysis",
                            {"gene": tf, "cell_type": cell_type},
                            timeout_seconds=TIMEOUT_PERTURBATION,
                        ),
                        timeout=TIMEOUT_PERTURBATION,
                    )
                    validation_results.append(res)
                except Exception as e:
                    validation_results.append(e)
            # Attach CASCADE evidence back onto the master regulator entries
            mr_list = mr_result.get("master_regulators") or []
            for i, (tf, result) in enumerate(zip(top_tfs, validation_results)):
                entry = mr_list[i] if i < len(mr_list) else None
                if entry is None:
                    continue
                if isinstance(result, Exception):
                    entry["cascade_error"] = str(result)
                else:
                    ev = (result or {}).get("evidence_synthesis") or {}
                    entry["key_findings"] = ev.get("key_findings", [])
                    entry["multi_source_genes"] = [
                        g["symbol"] for g in (ev.get("multi_source_genes") or [])[:10]
                    ]
                    entry["cbioportal_summary"] = ev.get("cbioportal_summary")

        # Step 3: cross-context novelty gap (GitHub #13)
        # Run novelty_assessment for top 5 regulators × each cancer context in parallel.
        # When tcga_network is set, the corresponding cancer context is auto-prepended.
        cancer_contexts = self._effective_cancer_contexts(state)
        if cancer_contexts:
            from pubmed_client import novelty_assessment as _pubmed_novelty
            top_5 = [
                r["gene"]
                for r in (mr_result.get("master_regulators") or [])[:5]
            ]
            if top_5:
                await self._emit(
                    f"[Orchestra] Cross-context novelty: querying {len(top_5)} regulators "
                    f"× {len(cancer_contexts)} contexts..."
                )
                _sem = asyncio.Semaphore(2)

                async def _bounded(reg: str, ctx: str):
                    async with _sem:
                        for attempt in range(3):
                            try:
                                return await _pubmed_novelty(reg, ctx)
                            except Exception:
                                if attempt == 2:
                                    raise
                                await asyncio.sleep(1.5 * (attempt + 1))

                tasks = [
                    _bounded(reg, ctx)
                    for reg in top_5
                    for ctx in cancer_contexts
                ]
                results = await asyncio.gather(*tasks, return_exceptions=True)
                # Reshape flat results into {reg: {ctx: result}}
                cross_novelty: dict = {}
                idx = 0
                for reg in top_5:
                    cross_novelty[reg] = {}
                    for ctx in cancer_contexts:
                        res = results[idx]
                        cross_novelty[reg][ctx] = (
                            {"error": str(res)} if isinstance(res, Exception) else res
                        )
                        idx += 1
                state["cross_context_novelty"] = cross_novelty

        state["completed_steps"].append("run_signature_path")
        return state

    async def _run_validation_path(self, state: OrchestraState) -> OrchestraState:
        """
        Therapeutic target validation path:
        1. Parallel: RegNetAgents PageRank regulators + CASCADE drug target discovery
        2. Merge unique candidates from both sources
        3. Validate top 3 via CASCADE comprehensive_perturbation_analysis (parallel)
        4. State carries validated_targets list for _synthesize_validation_path

        Two evidence layers cover complementary regulation:
        - RegNetAgents: classical TF regulators via ARACNe/GREmLN network topology
        - CASCADE: epigenetic/drug targets via super-enhancers, PPI, DoRothEA, DepMap
        Targets appearing in both layers have the highest cross-system confidence.
        """
        gene = state["gene"]
        cell_type = state["cell_type"]
        cancer_type = state.get("cancer_type") or None

        import re

        network_label = f"TCGA {cancer_type.upper()}" if cancer_type else f"GREmLN {cell_type}"
        await self._emit(f"[Orchestra] Querying RegNetAgents PageRank + CASCADE drug discovery for {gene} in {network_label}...")
        # Step 1: parallel — RegNetAgents network analysis + CASCADE drug discovery + CASCADE PPI
        # Three calls cover complementary layers: network topology, drug db, protein interactions.
        # therapeutic_target_discovery and get_protein_interactions have no TCGA-scoping
        # parameter (network-agnostic by design — drug DB / STRING PPI, not ARACNe-derived).
        # The two CASCADE calls serialize within the same subprocess but are fast.
        rna_result, cascade_discovery, ppi_result = await asyncio.gather(
            self._regnetagents.call_tool(
                "comprehensive_gene_analysis",
                self._rna_gene_analysis_params(gene, cell_type, cancer_type),
                timeout_seconds=TIMEOUT_NETWORK,
            ),
            self._cascade.call_tool(
                "therapeutic_target_discovery",
                {"gene": gene, "cell_type": cell_type},
                timeout_seconds=TIMEOUT_NETWORK,
            ),
            self._cascade.call_tool(
                "get_protein_interactions",
                {"gene": gene},
                timeout_seconds=TIMEOUT_PPI,
            ),
            return_exceptions=True,
        )

        if isinstance(rna_result, Exception):
            state["errors"]["network"] = str(rna_result)
            rna_result = None
        else:
            state["network_analysis"] = rna_result

        if isinstance(cascade_discovery, Exception):
            state["errors"]["cascade_discovery"] = str(cascade_discovery)
            cascade_discovery = None

        if isinstance(ppi_result, Exception):
            state["errors"]["ppi"] = str(ppi_result)
            ppi_result = None

        # Step 2: extract candidate target names — three ordered sources
        candidates: list[dict] = []
        seen: set[str] = set()

        def _add_candidate(name: str, info: dict) -> None:
            if name and name not in seen:
                seen.add(name)
                candidates.append({"gene": name, **info})

        # Source A: RegNetAgents ranked upstream regulators by PageRank
        if rna_result:
            ttp = (rna_result or {}).get("therapeutic_target_prioritization") or {}
            for r in (ttp.get("ranked_regulators") or [])[:5]:
                name = r.get("regulator")
                _add_candidate(name, {
                    "source": "regnetagents_pagerank",
                    "pagerank": (r.get("centrality_metrics") or {}).get("pagerank", 0),
                    "downstream_targets": r.get("regulator_downstream_targets", 0),
                })

        # Source B: CASCADE drug suggestions — explicit target field OR gene names in action text
        _ACTION_GENE_RE = re.compile(r'\bConsider\s+([A-Z][A-Z0-9]{1,5})\b')
        if cascade_discovery:
            for suggestion in (cascade_discovery or {}).get("therapeutic_targets") or []:
                target = suggestion.get("target")
                if target and target != "unknown":
                    _add_candidate(target, {
                        "source": "cascade_drug_discovery",
                        "priority": suggestion.get("priority", ""),
                        "reason": suggestion.get("reason", ""),
                    })
                else:
                    # Extract gene name from action text (e.g. "Consider BRD4/BET inhibitors")
                    action = suggestion.get("action", "")
                    m = _ACTION_GENE_RE.search(action)
                    if m:
                        _add_candidate(m.group(1), {
                            "source": "cascade_drug_discovery",
                            "priority": suggestion.get("priority", ""),
                            "reason": suggestion.get("reason", ""),
                        })

        # Source C: STRING PPI top partners (protein-level interactors as drug targets)
        if ppi_result:
            interactions = sorted(
                (ppi_result or {}).get("interactions", []),
                key=lambda x: x.get("combined_score", 0),
                reverse=True,
            )[:3]
            for i in interactions:
                partner = i.get("partner")
                _add_candidate(partner, {
                    "source": "cascade_ppi",
                    "ppi_score": i.get("combined_score", 0),
                })

        # Step 3: validate top 3 unique candidates via CASCADE comprehensive perturbation
        top = candidates[:3]
        if top:
            await self._emit(f"[Orchestra] Validating top candidates via CASCADE: {', '.join(c['gene'] for c in top)}")
            validation_results = await asyncio.gather(
                *[
                    self._cascade.call_tool(
                        "comprehensive_perturbation_analysis",
                        self._cascade_perturbation_params(c["gene"], cell_type, cancer_type),
                        timeout_seconds=TIMEOUT_PERTURBATION,
                    )
                    for c in top
                ],
                return_exceptions=True,
            )
            for candidate, result in zip(top, validation_results):
                if isinstance(result, Exception):
                    candidate["cascade_error"] = str(result)
                else:
                    ev = (result or {}).get("evidence_synthesis") or {}
                    candidate["key_findings"] = ev.get("key_findings", [])
                    candidate["multi_source_genes"] = [
                        g["symbol"] for g in (ev.get("multi_source_genes") or [])[:10]
                    ]

        # Fill remaining candidates (not validated) with empty evidence
        for candidate in candidates[3:]:
            candidate.setdefault("key_findings", [])
            candidate.setdefault("multi_source_genes", [])

        state["validated_targets"] = candidates
        state["completed_steps"].append("run_validation_path")
        return state

    async def _run_comparison_path(self, state: OrchestraState) -> OrchestraState:
        """
        Cross-cell-type comparison path (Issue #11).

        For each cell type in cell_types, runs RegNetAgents comprehensive_gene_analysis
        and CASCADE comprehensive_perturbation_analysis in parallel (2N total calls).
        Results are stored per-cell-type in comparison_results for conservation scoring
        in _synthesize_comparison_path.
        """
        gene = state["gene"]
        cell_types = state.get("cell_types") or []

        if not cell_types:
            state["errors"]["comparison"] = "cell_types list is empty"
            state["completed_steps"].append("run_comparison_path")
            return state

        await self._emit(
            f"[Orchestra] Running parallel RegNetAgents + CASCADE for {gene} "
            f"across {len(cell_types)} cell types: {', '.join(cell_types)}"
        )
        async def _analyze_one(ct: str):
            rna, casc = await asyncio.gather(
                self._regnetagents.call_tool(
                    "comprehensive_gene_analysis",
                    {"gene": gene, "cell_type": ct},
                    timeout_seconds=TIMEOUT_NETWORK_COMPARISON,
                ),
                self._cascade.call_tool(
                    "comprehensive_perturbation_analysis",
                    {"gene": gene, "cell_type": ct},
                    timeout_seconds=TIMEOUT_PERTURBATION,
                ),
                return_exceptions=True,
            )
            return (
                ct,
                rna if not isinstance(rna, Exception) else None,
                str(rna) if isinstance(rna, Exception) else None,
                casc if not isinstance(casc, Exception) else None,
                str(casc) if isinstance(casc, Exception) else None,
            )

        all_results = await asyncio.gather(
            *[_analyze_one(ct) for ct in cell_types],
            return_exceptions=True,
        )

        comparison_results: dict = {}
        for i, item in enumerate(all_results):
            ct = cell_types[i] if i < len(cell_types) else f"cell_type_{i}"
            if isinstance(item, Exception):
                comparison_results[ct] = {
                    "network": None, "network_error": str(item),
                    "perturbation": None, "perturbation_error": str(item),
                }
            else:
                ct_name, net, net_err, perturb, perturb_err = item
                comparison_results[ct_name] = {
                    "network": net, "network_error": net_err,
                    "perturbation": perturb, "perturbation_error": perturb_err,
                }

        state["comparison_results"] = comparison_results
        state["completed_steps"].append("run_comparison_path")
        return state

    async def _run_network_comparison_path(self, state: OrchestraState) -> OrchestraState:
        """
        GREmLN vs TCGA network context comparison path (Issue #13).

        1. RegNetAgents compare_network_contexts — returns conserved, population-averaged-only,
           and tumor-state-only regulator sets with rewiring classification.
        2. CASCADE comprehensive_perturbation_analysis on top 3 conserved regulators in
           parallel — provides experimental corroboration for the conserved program.

        Synthesis classifies each conserved regulator as:
          Conserved + CASCADE-validated  → highest confidence therapeutic candidates
          Conserved, not CASCADE-validated → regulatory inference without experimental support
        Tumor-state-only regulators are reported without CASCADE validation by default (shown
        as emerging in tumor context, not yet experimentally corroborated) — unless the caller
        opts in via validate_tumor_acquired=True, in which case up to 10 of them are also
        CASCADE-validated. By default that subset is RegNetAgents' alphabetical order; if the
        caller also opts into rank_tumor_acquired=True, it is instead ordered by ARACNe MI
        edge weight before capping.
        """
        gene = state["gene"]
        cell_type = state.get("cell_type") or "epithelial_cell"
        cancer_type = state.get("cancer_type") or ""

        if not cancer_type:
            state["errors"]["network_comparison"] = "cancer_type is required for network_comparison analysis"
            state["completed_steps"].append("run_network_comparison_path")
            return state

        await self._emit(
            f"[Orchestra] Comparing network contexts for {gene}: "
            f"{cell_type} (GREmLN) vs TCGA {cancer_type.upper()}..."
        )

        # Step 1: RegNetAgents compare_network_contexts
        try:
            context_result = await self._regnetagents.call_tool(
                "compare_network_contexts",
                {"gene": gene, "cancer_type": cancer_type, "cell_type": cell_type},
                timeout_seconds=TIMEOUT_NETWORK,
            )
        except Exception as e:
            state["errors"]["network_comparison"] = str(e)
            state["completed_steps"].append("run_network_comparison_path")
            return state

        if context_result.get("error"):
            state["errors"]["network_comparison"] = context_result.get(
                "message", "compare_network_contexts failed"
            )
            # No GREmLN population-average baseline for this gene (e.g. absent from the
            # epithelial_cell network) -- the tumor-vs-baseline comparison this path exists
            # for is undefined, but the TCGA side alone is still independently queryable and
            # otherwise gets discarded. Fetch it as a supplementary, display-only fallback.
            # Deliberately NOT wired into validate_tumor_acquired scoring below (that block
            # only ever reads from context_result, which stays absent here) -- existing
            # reproduction scripts that call this path with validate_tumor_acquired=True see
            # byte-identical behavior to before this fallback existed.
            try:
                tcga_only = await self._regnetagents.call_tool(
                    "query_network",
                    {
                        "query_type": "gene_neighbors",
                        "network_source": "tcga",
                        "tcga_network": cancer_type,
                        "gene": gene,
                    },
                    timeout_seconds=TIMEOUT_NETWORK,
                )
                if not tcga_only.get("error"):
                    state["network_comparison_tcga_fallback"] = tcga_only
            except Exception:
                pass  # fallback is best-effort; the recorded error above already covers this call
            state["completed_steps"].append("run_network_comparison_path")
            return state

        # Step 2: CASCADE validation on top 3 conserved regulators
        conserved = context_result.get("regulators", {}).get("conserved", [])[:3]

        cascade_validation: dict = {}
        if conserved:
            await self._emit(
                f"[Orchestra] Running CASCADE validation on {len(conserved)} conserved regulators: "
                f"{', '.join(conserved)}..."
            )
            tasks = [
                self._cascade.call_tool(
                    "comprehensive_perturbation_analysis",
                    {"gene": reg, "cell_type": cell_type},
                    timeout_seconds=TIMEOUT_PERTURBATION,
                )
                for reg in conserved
            ]
            results = await asyncio.gather(*tasks, return_exceptions=True)
            for reg, res in zip(conserved, results):
                cascade_validation[reg] = (
                    {"error": str(res)} if isinstance(res, Exception) else res
                )

        context_result["cascade_validation"] = cascade_validation

        # Step 3: CASCADE validation on tumor-acquired regulators (opt-in, off by default —
        # existing callers get unchanged behavior/latency unless they explicitly ask for this).
        # Capped at 10. By default this is an arbitrary (RegNetAgents alphabetical-order)
        # subset, not "top 10 most important" — unless the caller also opts into
        # rank_tumor_acquired=True, in which case the tumor-acquired set is re-ordered by
        # ARACNe MI edge weight before capping. RegNetAgents >=1.2.5's compare_network_contexts
        # exposes this directly as regulators.tumor_state_only_weights (a {gene: weight} dict
        # alongside the unchanged, still-alphabetical tumor_state_only list) — no extra network
        # call needed; prior versions required a second query_network call to recover it, which
        # is why this reads the weight from context_result rather than issuing another call.
        #
        # Uses 4 lightweight, structured CASCADE tools (LINCS, super-enhancer, DoRothEA,
        # DepMap) rather than comprehensive_perturbation_analysis — the heavy tool's full
        # GPU perturbation-propagation model contends badly under concurrency (confirmed
        # empirically: individual calls took 150-180s once more than one ran at a time,
        # blowing past TIMEOUT_PERTURBATION=60s) and its narrative key_findings text is a
        # less direct signal than these tools' structured fields anyway.
        #
        # LINCS is relationship-specific (find_expression_regulators(focal_gene), checking
        # whether the candidate is among the genes whose knockdown moves the focal gene) —
        # the correct causal direction, swapped from the earlier get_knockdown_effects
        # reading; verified 2026-08-20 against the full BRCA/COAD panel (43 queries, 427
        # candidates) that the paper's >=2-corroboration finding survives unchanged
        # (p=0.0086 -> 0.0091). Note LINCS fires rarely on this panel (1/229 focal, 4/198
        # negative candidates) — mostly a coverage limit, not an absence-of-signal finding:
        # only 5,049 genes were ever knocked down in the underlying LINCS L1000 CRISPR
        # library, and 62.8% of this panel's 368 unique candidate genes fall outside that
        # set, so lincs_knockdown=False for those means "never testable," not "checked and
        # no relationship." Confirmed via counterfactual the >=2 finding doesn't depend on
        # LINCS either way (still significant without it, p=0.0179; negative controls still
        # non-significant, p=0.1180) — this is a data-coverage caveat, not a validity risk.
        #
        # DoRothEA, super-enhancer, and DepMap remain intrinsic-property checks on the
        # candidate alone (not specific to the claimed candidate->focal_gene edge) — see
        # the corroboration paper's Limitations section.
        # Two relationship-specific alternatives were tried and reverted 2026-08-20, both
        # verified against the same full BRCA/COAD panel:
        #   - DoRothEA: get_tf_regulon(candidate), checking focal_gene in its regulon.
        #     Collapses the >=2-corroboration signal (p=0.0086 -> 0.085, no longer
        #     significant) because DoRothEA's curated regulons are themselves literature-
        #     derived, so requiring the exact candidate->focal_gene edge to already be
        #     curated is near-tautologically sparse for RegNetAgents' tumor-acquired/novel
        #     candidate tier by construction.
        #   - DepMap: get_gene_codependency(candidate, focal_gene) (CASCADE v1.4.0, pairwise
        #     Pearson correlation of CRISPR fitness scores across matched cell lines, hit =
        #     p<0.05). Not sparse (fires for ~40% of candidates), but not specific either:
        #     it fires at nearly the same rate for negative-control candidates (housekeeping/
        #     non-driver focal genes, 78/198 = 39%) as for real focal-gene candidates
        #     (92/229 = 40%) — it's picking up a general essentiality/proliferation module
        #     confound (broadly-essential genes correlate with each other genome-wide,
        #     independent of any real pathway link), not focal-gene-specific coupling. This
        #     makes the paper's negative-control specificity check newly *fail* at >=2
        #     (p=0.135 -> 0.012, 11.5%->25.4% OncoKB rate) — a worse failure mode than
        #     DoRothEA's sparsity, since it would have made corroboration look like it works
        #     for the wrong reason. get_gene_codependency remains a valid, tested CASCADE
        #     tool (reference values hold: MYC/MAX r=0.32 p=1.2e-29, BRD4/MYC r=0.12 p=2.6e-5,
        #     CTNNB1/TP53 r=0.01 n.s.) — the confound is in using it unconditionally as a
        #     corroboration source, not a defect in the tool itself. A partial-correlation
        #     variant (controlling for general essentiality) might fix this but wasn't
        #     attempted; out of scope for now.
        # LINCS has no such circularity (experimental, not curated) and is the only source
        # made relationship-specific to date.
        tumor_acquired_validation: dict = {}
        if state.get("validate_tumor_acquired"):
            tumor_acquired_all = context_result.get("regulators", {}).get("tumor_state_only", [])
            tumor_acquired_ranking_method = "alphabetical"

            if state.get("rank_tumor_acquired") and tumor_acquired_all:
                weights = context_result.get("regulators", {}).get("tumor_state_only_weights") or {}
                if weights:
                    tumor_acquired_all = sorted(
                        tumor_acquired_all, key=lambda g: weights.get(g, -1.0), reverse=True
                    )
                    tumor_acquired_ranking_method = "mi_weight"

            tumor_acquired = tumor_acquired_all[:10]
            context_result["tumor_acquired_ranking_method"] = tumor_acquired_ranking_method
            if tumor_acquired:
                await self._emit(
                    f"[Orchestra] Running lightweight CASCADE evidence checks on "
                    f"{len(tumor_acquired)} tumor-acquired regulators: {', '.join(tumor_acquired)}..."
                )

                # LINCS: one call asking who regulates the focal gene's expression (correct
                # direction — knockdowns of these genes move the focal gene, not the other
                # way around); check which tumor-acquired candidates appear in that set.
                lincs_genes: set[str] = set()
                try:
                    lincs = await self._cascade.call_tool(
                        "find_expression_regulators", {"gene": gene, "top_k": 300},
                        timeout_seconds=TIMEOUT_NETWORK,
                    )
                    for entry in (lincs.get("regulators") or []):
                        sym = entry.get("gene_ko") if isinstance(entry, dict) else entry
                        if sym:
                            lincs_genes.add(sym.upper())
                except Exception as e:
                    state["errors"]["tumor_acquired_lincs"] = str(e)

                # Super-enhancer: one batch call covering all candidates at once.
                se_hits: set[str] = set()
                try:
                    se = await self._cascade.call_tool(
                        "check_genes_super_enhancers", {"genes": tumor_acquired},
                        timeout_seconds=TIMEOUT_NETWORK,
                    )
                    se_results = se.get("results") or se
                    if isinstance(se_results, dict):
                        for sym, val in se_results.items():
                            has_se = val.get("has_super_enhancer") if isinstance(val, dict) else bool(val)
                            if has_se:
                                se_hits.add(sym.upper())
                    elif isinstance(se_results, list):
                        for entry in se_results:
                            if isinstance(entry, dict) and entry.get("has_super_enhancer"):
                                se_hits.add((entry.get("gene") or "").upper())
                except Exception as e:
                    state["errors"]["tumor_acquired_super_enhancer"] = str(e)

                # DoRothEA + DepMap: per-candidate, but lightweight (no GPU/model) — safe to
                # run all concurrently, unlike comprehensive_perturbation_analysis.
                async def _score_one(reg: str) -> tuple[str, dict]:
                    dorothea_hit = False
                    depmap_hit = False
                    try:
                        dr = await self._cascade.call_tool(
                            "validate_tf_classification", {"gene": reg}, timeout_seconds=TIMEOUT_NETWORK,
                        )
                        dorothea_hit = bool(dr.get("is_known_tf") or dr.get("is_tf"))
                    except Exception:
                        pass
                    try:
                        dm = await self._cascade.call_tool(
                            "get_depmap_essentiality", {"gene": reg}, timeout_seconds=TIMEOUT_NETWORK,
                        )
                        depmap_hit = bool(dm.get("pan_cancer_essential")) or (
                            (dm.get("mean_chronos_score") or 0) < -0.5
                        )
                    except Exception:
                        pass
                    lincs_hit = reg.upper() in lincs_genes
                    se_hit = reg.upper() in se_hits
                    return reg, {
                        "lincs_knockdown": lincs_hit,
                        "super_enhancer": se_hit,
                        "dorothea_tf": dorothea_hit,
                        "depmap_essential": depmap_hit,
                        "corroboration_count": sum([lincs_hit, se_hit, dorothea_hit, depmap_hit]),
                        "corroboration_denominator": 4,
                    }

                pairs = await asyncio.gather(*(_score_one(reg) for reg in tumor_acquired))
                tumor_acquired_validation = dict(pairs)

            context_result["tumor_acquired_cascade_validation"] = tumor_acquired_validation

        state["network_comparison"] = context_result
        state["completed_steps"].append("run_network_comparison_path")
        return state

    async def _run_tumor_network_comparison_path(self, state: OrchestraState) -> OrchestraState:
        """
        Tumor-vs-tumor cross-cancer convergence analysis (GitHub #14).

        Calls compare_network_contexts for each requested cancer type sequentially —
        each call internally queries both GREmLN (population-averaged) and the TCGA
        tumor network, returning full untruncated regulator/target lists.

        The full TCGA tumor regulator set per cancer type is reconstructed as:
          conserved ∪ tumor_state_only
        (conserved = in both GREmLN and TCGA; tumor_state_only = TCGA-only)

        CASCADE validation is run on the convergent core (regulators present in ALL
        requested cancer types), prioritising the top 3 by lexicographic order.
        """
        gene = state["gene"]
        cell_type = state.get("cell_type") or "epithelial_cell"
        cancer_types = state.get("cancer_types") or []

        if len(cancer_types) < 2:
            state["errors"]["tumor_network_comparison"] = (
                "cancer_types must contain 2–4 TCGA codes"
            )
            state["completed_steps"].append("run_tumor_network_comparison_path")
            return state

        await self._emit(
            f"[Orchestra] Cross-cancer convergence for {gene}: "
            f"{', '.join(ct.upper() for ct in cancer_types)} ..."
        )

        tumor_results: dict = {}
        for ct in cancer_types:
            await self._emit(
                f"[Orchestra] Querying {gene} in TCGA {ct.upper()} vs GREmLN {cell_type}..."
            )
            try:
                result = await self._regnetagents.call_tool(
                    "compare_network_contexts",
                    {"gene": gene, "cancer_type": ct, "cell_type": cell_type},
                    timeout_seconds=TIMEOUT_NETWORK,
                )
                tumor_results[ct] = result
            except Exception as e:
                state["errors"][f"tumor_network_{ct}"] = str(e)
                tumor_results[ct] = {"error": True, "message": str(e)}

        # Compute convergent core for CASCADE validation
        valid_reg_sets: list[set] = []
        for ct, raw in tumor_results.items():
            if raw and not raw.get("error"):
                reg_data = raw.get("regulators", {})
                conserved_set = set(reg_data.get("conserved") or [])
                tumor_only_set = set(reg_data.get("tumor_state_only") or [])
                valid_reg_sets.append(conserved_set | tumor_only_set)

        convergent_core = sorted(set.intersection(*valid_reg_sets)) if len(valid_reg_sets) >= 2 else []

        # CASCADE validation on top 3 convergent core regulators
        cascade_validation: dict = {}
        if convergent_core:
            top_core = convergent_core[:3]
            await self._emit(
                f"[Orchestra] CASCADE validation on {len(top_core)} convergent core regulators: "
                f"{', '.join(top_core)}..."
            )
            tasks = [
                self._cascade.call_tool(
                    "comprehensive_perturbation_analysis",
                    {"gene": reg, "cell_type": cell_type},
                    timeout_seconds=TIMEOUT_PERTURBATION,
                )
                for reg in top_core
            ]
            results = await asyncio.gather(*tasks, return_exceptions=True)
            for reg, res in zip(top_core, results):
                cascade_validation[reg] = (
                    {"error": str(res)} if isinstance(res, Exception) else res
                )

        tumor_results["_cascade_validation"] = cascade_validation
        state["tumor_network_results"] = tumor_results
        state["completed_steps"].append("run_tumor_network_comparison_path")
        return state

    async def _run_novelty_path(self, state: OrchestraState) -> OrchestraState:
        """
        PubMed novelty assessment path (Issue #15).

        Queries NCBI E-utilities for a gene (or gene pair) in a cancer context
        and returns a structured novelty verdict. Does not call RegNetAgents or CASCADE.
        """
        from pubmed_client import novelty_assessment as _pubmed_novelty

        gene = state["gene"]
        cancer_context = state.get("cancer_context") or ""
        gene2 = state.get("gene2")

        if not cancer_context:
            state["errors"]["novelty_assessment"] = "cancer_context is required for novelty_assessment"
            state["completed_steps"].append("run_novelty_path")
            return state

        subject = f"{gene}/{gene2}" if gene2 else gene
        await self._emit(f"[Orchestra] Querying PubMed: {subject} in {cancer_context}...")

        try:
            result = await _pubmed_novelty(gene, cancer_context, gene2)
            state["novelty_result"] = result
        except Exception as e:
            state["errors"]["novelty_assessment"] = str(e)
            state["novelty_result"] = None

        state["completed_steps"].append("run_novelty_path")
        return state

    async def _run_edge_novelty(self, state: OrchestraState) -> OrchestraState:
        """
        Issue #16: query PubMed for regulatory edge pair novelty after synthesis.

        Extracts the top 5 gene pairs from the synthesis result (analysis-type-specific),
        queries pubmed_client.novelty_assessment concurrently, and stores the results in
        synthesis["edge_novelty_results"] so the report formatters can append a
        "Regulatory Pair Novelty" table.

        Silently skips if:
          - cancer_context cannot be determined (not provided and no TCGA mapping)
          - analysis_type is not one of: tf, validation, network_comparison
        """
        from pubmed_client import novelty_assessment as _pubmed_novelty

        synthesis = state.get("synthesis") or {}
        routing = synthesis.get("routing", "")

        # Resolve cancer_context: explicit param first, then TCGA mapping
        cancer_context = state.get("cancer_context") or ""
        if not cancer_context and routing == "network_comparison":
            cancer_type = state.get("cancer_type") or ""
            cancer_context = _TCGA_TO_CANCER_CONTEXT.get(cancer_type, cancer_type)
        if not cancer_context and routing == "tumor_network_comparison":
            # Use first cancer type as the PubMed context for pair novelty queries
            first_ct = (state.get("cancer_types") or [""])[0]
            cancer_context = _TCGA_TO_CANCER_CONTEXT.get(first_ct, first_ct)

        if not cancer_context or routing not in ("tf", "validation", "network_comparison", "tumor_network_comparison"):
            synthesis["edge_novelty_results"] = []
            state["synthesis"] = synthesis
            state["completed_steps"].append("run_edge_novelty")
            return state

        gene = state.get("gene", "")
        pairs: list[tuple[str, str]] = []  # (gene1, gene2) for novelty_assessment calls

        if routing == "tf":
            # gene is the TF; pairs are gene → downstream_target
            cross_hits = synthesis.get("cross_system_hits", [])
            partners = [h["symbol"] for h in cross_hits[:5]]
            if len(partners) < 5:
                for sym in synthesis.get("network_targets_sample", []):
                    if sym not in partners:
                        partners.append(sym)
                    if len(partners) >= 5:
                        break
            pairs = [(gene, p) for p in partners]

        elif routing == "validation":
            # gene is the target; evidence_table rows are upstream candidate regulators
            evidence_table = synthesis.get("evidence_table", [])
            pairs = [(row["gene"], gene) for row in evidence_table[:5]]

        elif routing == "network_comparison":
            # gene is the subject; conserved regulators are upstream of gene
            validated_conserved = synthesis.get("validated_conserved", [])
            conserved_regs = synthesis.get("conserved_regulators", [])
            # Prioritise cascade-validated tier, then remaining conserved regulators
            ordered: list[str] = [
                e["gene"] for e in validated_conserved
                if e.get("tier") == "conserved_cascade_validated"
            ]
            ordered_set = set(ordered)
            for r in conserved_regs:
                if r not in ordered_set:
                    ordered.append(r)
            pairs = [(reg, gene) for reg in ordered[:5]]

        elif routing == "tumor_network_comparison":
            # gene is the subject; convergent core regulators are upstream
            convergent_core = synthesis.get("convergent_core") or []
            # Prioritise cascade-validated entries, then remaining core regulators
            cc_cascade = synthesis.get("convergent_core_cascade") or []
            ordered_tnc: list[str] = [
                e["gene"] for e in cc_cascade if e.get("tier") == "cascade_validated"
            ]
            ordered_tnc_set = set(ordered_tnc)
            for r in convergent_core:
                if r not in ordered_tnc_set:
                    ordered_tnc.append(r)
            pairs = [(reg, gene) for reg in ordered_tnc[:5]]

        if not pairs:
            synthesis["edge_novelty_results"] = []
            state["synthesis"] = synthesis
            state["completed_steps"].append("run_edge_novelty")
            return state

        await self._emit(
            f"[Orchestra] Querying PubMed pair novelty for {len(pairs)} edges "
            f"in '{cancer_context}'..."
        )

        async def _query(g1: str, g2: str) -> dict:
            result = await _pubmed_novelty(g1, cancer_context, g2)
            result = dict(result)
            result["pair"] = f"{g1} → {g2}"
            return result

        raw = await asyncio.gather(*[_query(g1, g2) for g1, g2 in pairs], return_exceptions=True)

        edge_novelty: list[dict] = []
        for r in raw:
            if isinstance(r, Exception):
                logger.warning(f"[Orchestra] edge novelty query failed: {r}")
            else:
                edge_novelty.append(r)

        synthesis["edge_novelty_results"] = edge_novelty
        state["synthesis"] = synthesis
        state["completed_steps"].append("run_edge_novelty")
        return state

    # ------------------------------------------------------------------
    # Synthesis
    # ------------------------------------------------------------------

    def _synthesize(self, state: OrchestraState) -> OrchestraState:
        if state.get("analysis_type") == "gene_signature":
            return self._synthesize_signature_path(state)
        if state.get("analysis_type") == "cell_context_comparison":
            return self._synthesize_comparison_path(state)
        if state.get("analysis_type") == "network_comparison":
            return self._synthesize_network_comparison_path(state)
        if state.get("analysis_type") == "tumor_network_comparison":
            return self._synthesize_tumor_network_comparison_path(state)
        if state.get("analysis_type") == "novelty_assessment":
            return self._synthesize_novelty_path(state)
        if state.get("analysis_type") == "therapeutic_validation":
            return self._synthesize_validation_path(state)
        role = state.get("gene_role") or "effector"
        if role in ("master_regulator", "transcription_factor", "minor_regulator"):
            return self._synthesize_tf_path(state)
        return self._synthesize_effector_path(state)

    def _synthesize_tf_path(self, state: OrchestraState) -> OrchestraState:
        """
        TF path synthesis: cross-system corroboration between RegNetAgents network
        targets and CASCADE experimentally validated genes.

        A gene that appears in both RegNetAgents downstream targets (network topology)
        AND CASCADE multi_source_genes (experimental data) is a cross-system hit —
        the core evidence Orchestra produces that neither system alone can generate.
        """
        perturbation = state.get("perturbation_result") or {}
        network = state.get("network_analysis") or {}

        evidence_synthesis = perturbation.get("evidence_synthesis", {})
        key_findings = evidence_synthesis.get("key_findings", [])
        multi_source_genes = evidence_synthesis.get("multi_source_genes", [])
        source_agreements = evidence_synthesis.get("source_agreements", [])
        source_disagreements = evidence_synthesis.get("source_disagreements", [])

        # Extract RegNetAgents downstream targets for cross-system overlap
        rna_targets = self._extract_regnetagents_targets(network, state.get("network_targets"))

        # Cross-system hits: genes supported by both RegNetAgents network topology
        # AND CASCADE experimental evidence (LINCS, DepMap, etc.)
        cross_system_hits = [
            {
                "symbol": g["symbol"],
                "source_count": g["source_count"],
                "sources": g["sources"],
            }
            for g in multi_source_genes
            if g["symbol"] in rna_targets
        ]

        network_summary = (
            network.get("summary")
            or network.get("network_analysis")
            or network.get("workflow_summary")
            or {}
        )

        errors = state.get("errors", {})
        discordance_flags = self._compute_tf_discordance_flags(
            multi_source_genes, rna_targets, cross_system_hits
        )
        state["synthesis"] = {
            "gene": state["gene"],
            "cell_type": state["cell_type"],
            "cancer_type": state.get("cancer_type"),
            "routing": "tf",
            "gene_role": state.get("gene_role"),
            "cascade_key_findings": key_findings,
            "corroborated_targets": [
                {
                    "symbol": g["symbol"],
                    "source_count": g["source_count"],
                    "sources": g["sources"],
                }
                for g in multi_source_genes[:10]
            ],
            "cross_system_hits": cross_system_hits,
            "network_targets_sample": list(rna_targets)[:10],
            "source_agreements": source_agreements,
            "source_disagreements": source_disagreements,
            "network_context": network_summary,
            "regnetagents_target_count": len(rna_targets),
            "regnetagents_true_target_count": (state.get("network_targets") or {}).get("num_targets"),
            "regnetagents_available": bool(network) and "network" not in errors,
            "cascade_available": bool(perturbation) and "perturbation" not in errors,
            "discordance_flags": discordance_flags,
            "errors": errors,
        }
        state["completed_steps"].append("synthesize")
        return state

    def _synthesize_effector_path(self, state: OrchestraState) -> OrchestraState:
        """
        Effector path synthesis: consumes CASCADE's pre-synthesized evidence block
        for the TF partner, plus RegNetAgents network context for pathway framing.
        """
        perturbation = state.get("perturbation_result") or {}
        network = state.get("network_analysis") or {}

        evidence_synthesis = perturbation.get("evidence_synthesis", {})
        key_findings = evidence_synthesis.get("key_findings", [])
        multi_source_genes = evidence_synthesis.get("multi_source_genes", [])
        source_agreements = evidence_synthesis.get("source_agreements", [])
        source_disagreements = evidence_synthesis.get("source_disagreements", [])

        network_summary = (
            network.get("summary")
            or network.get("network_analysis")
            or network.get("workflow_summary")
            or {}
        )

        errors = state.get("errors", {})
        state["synthesis"] = {
            "gene": state["gene"],
            "cell_type": state["cell_type"],
            "cancer_type": state.get("cancer_type"),
            "routing": "effector",
            "tf_partner": state.get("tf_partner"),
            "cascade_key_findings": key_findings,
            "corroborated_targets": [
                {
                    "symbol": g["symbol"],
                    "source_count": g["source_count"],
                    "sources": g["sources"],
                }
                for g in multi_source_genes[:10]
            ],
            "source_agreements": source_agreements,
            "source_disagreements": source_disagreements,
            "network_context": network_summary,
            "regnetagents_available": bool(network) and "network" not in errors,
            "cascade_available": bool(perturbation) and "perturbation" not in errors,
            "discordance_flags": [],
            "errors": errors,
        }
        state["completed_steps"].append("synthesize")
        return state

    def _extract_regnetagents_targets(self, network: dict, network_targets: dict = None) -> set:
        """
        Extract downstream target gene symbols for the cross-system overlap check.

        Primary path: query_network(gene_neighbors) result — complete, MI-ranked, fast (<50ms).
        Fallback: target_analysis.cascade_targets from comprehensive_gene_analysis output.
        """
        # Prefer query_network(gene_neighbors) — independent of comprehensive_gene_analysis
        # timeout, returns all targets, proven to surface top-ranked genes correctly.
        if network_targets and network_targets.get("targets"):
            return {
                entry["gene"]
                for entry in network_targets["targets"]
                if entry.get("gene") and not str(entry["gene"]).startswith("ENSG")
            }

        targets = set()

        def _collect(container):
            if isinstance(container, list):
                for item in container:
                    if isinstance(item, str):
                        if not item.startswith("ENSG"):
                            targets.add(item)
                    elif isinstance(item, dict):
                        sym = (
                            item.get("gene_symbol")
                            or item.get("symbol")
                            or item.get("gene")
                            or item.get("name")
                        )
                        if sym and not sym.startswith("ENSG"):
                            targets.add(sym)

        # Primary: target_analysis.cascade_targets (confirmed structure from RegNetAgents output)
        target_analysis = network.get("target_analysis") or {}
        _collect(target_analysis.get("cascade_targets"))

        # Fallback: generic field names at top level and in common sub-blocks
        for field in ("targets", "downstream_targets", "regulated_genes", "top_targets", "network_targets"):
            _collect(network.get(field))

        for block_key in ("network_analysis", "summary", "workflow_summary"):
            block = network.get(block_key)
            if isinstance(block, dict):
                for field in ("targets", "downstream_targets", "regulated_genes", "top_targets", "cascade_targets"):
                    _collect(block.get(field))

        return targets

    def _is_in_pathway_enrichment(self, gene: str, network_analysis: dict) -> bool:
        """
        Check if a gene symbol appears in RegNetAgents pathway enrichment gene lists.
        Searches pathway-related sections only to avoid matching the query gene itself.
        """
        if not gene or not network_analysis:
            return False
        gene_upper = gene.upper()

        def _in_gene_list(obj) -> bool:
            if not isinstance(obj, list):
                return False
            for item in obj:
                if isinstance(item, str) and item.upper() == gene_upper:
                    return True
                if isinstance(item, dict):
                    sym = (
                        item.get("gene_symbol") or item.get("symbol")
                        or item.get("gene") or item.get("name") or ""
                    )
                    if isinstance(sym, str) and sym.upper() == gene_upper:
                        return True
            return False

        def _search(obj, depth: int = 0) -> bool:
            if depth > 6:
                return False
            if isinstance(obj, dict):
                for k, v in obj.items():
                    k_lower = k.lower()
                    if k_lower in ("genes", "gene_list", "gene_set", "members",
                                   "pathway_genes", "leading_edge"):
                        if _in_gene_list(v):
                            return True
                    elif ("pathway" in k_lower or "reactome" in k_lower
                          or "enrichment" in k_lower or "gene_set" in k_lower):
                        if _search(v, depth + 1):
                            return True
            elif isinstance(obj, list):
                return any(_search(item, depth + 1) for item in obj)
            return False

        return _search(network_analysis)

    def _score_candidate_evidence(
        self, candidate: dict, network_analysis: dict
    ) -> dict:
        """
        Score a validation candidate against 7 independent evidence sources.

        Returns per-source boolean flags and a total corroboration_count (out of 7).
        The 7 sources span two methodologically independent systems:
          RegNetAgents: PageRank rank, pathway membership
          CASCADE: LINCS knockdown, DepMap essentiality, super-enhancer, DoRothEA, cBioPortal
        """
        # Gather all text signals: key_findings + reason + explanation + any other string fields
        text_parts = [f for f in (candidate.get("key_findings") or []) if "data is unavailable" not in str(f)]
        for field in ("reason", "explanation", "notes", "description"):
            val = candidate.get(field)
            if isinstance(val, str):
                text_parts.append(val)
        findings_text = "\n".join(text_parts).lower()

        # RegNetAgents sources
        pagerank_hit = (
            candidate.get("source") == "regnetagents_pagerank"
            or float(candidate.get("pagerank") or 0) > 0
        )
        pathway_hit = self._is_in_pathway_enrichment(candidate["gene"], network_analysis)

        # CASCADE sources — inferred from key_findings text
        # LINCS: match the directional-agreement phrase precisely. CASCADE also emits a
        # directional-disagreement sentence ("... requires investigation") that contains
        # the substring "lincs" too — a bare substring check would count a documented
        # network/LINCS conflict as LINCS confirmation.
        lincs_hit = "confirmed by both network propagation and lincs" in findings_text
        # DepMap: "not essential" is a negative signal; any other DepMap mention is positive
        depmap_hit = "depmap" in findings_text and "not essential" not in findings_text
        se_hit = (
            "super-enhancer" in findings_text
            or "super_enhancer" in findings_text
            or "bet inhibitor" in findings_text
        )
        dorothea_hit = "dorothea" in findings_text
        cbio_hit = "cbioportal" in findings_text or "cbio" in findings_text

        flags: dict[str, bool] = {
            "pagerank_rank": pagerank_hit,
            "pathway_member": pathway_hit,
            "lincs_knockdown": lincs_hit,
            "depmap_essentiality": depmap_hit,
            "super_enhancer": se_hit,
            "dorothea_tier": dorothea_hit,
            "cbio_expression": cbio_hit,
        }
        return {
            **flags,
            "corroboration_count": sum(1 for v in flags.values() if v),
            "corroboration_denominator": 7,
        }

    def _compute_tf_discordance_flags(
        self,
        multi_source_genes: list,
        rna_targets: set,
        cross_system_hits: list,
    ) -> list:
        """
        Detect discordances between CASCADE experimental evidence and RegNetAgents
        network topology for the TF analysis path.

        Two patterns:
        - Genes with CASCADE experimental support absent from the regulatory network
          (experimentally active but not a classical TF target in this context).
        - Large regulatory network with no experimentally corroborated targets
          (topological predictions without experimental validation).
        """
        flags = []

        cascade_only = [
            g for g in multi_source_genes if g["symbol"] not in rna_targets
        ][:5]
        if cascade_only:
            flags.append({
                "type": "experimentally_active_not_in_network",
                "description": (
                    "Experimentally supported by CASCADE but absent from the ARACNe/GREmLN "
                    "mRNA regulatory network — regulatory mechanism uncharacterized; "
                    "absence from the mRNA network does not imply non-transcriptional biology"
                ),
                "genes": [
                    {"symbol": g["symbol"], "source_count": g["source_count"],
                     "sources": g["sources"]}
                    for g in cascade_only
                ],
            })

        if rna_targets and multi_source_genes and not cross_system_hits:
            flags.append({
                "type": "network_topology_without_experimental_support",
                "description": (
                    f"RegNetAgents identifies {len(rna_targets)} downstream network targets "
                    "but none overlap with CASCADE multi-source experimental data — "
                    "may reflect cell context differences or stale network edges"
                ),
                "genes": [],
            })

        return flags

    def _compute_validation_discordance_flags(self, evidence_table: list) -> list:
        """
        Detect per-candidate discordances in the validation path evidence table.

        Two patterns:
        - High network rank (PageRank) with no CASCADE experimental support →
          topological hub not experimentally validated.
        - CASCADE experimental support with no network rank →
          experimentally active but absent from ARACNe network (BRD4 pattern).
        """
        flags = []

        for row in evidence_table:
            gene_name = row["gene"]
            experimental_support = any([
                row["lincs_knockdown"],
                row["depmap_essentiality"],
                row["super_enhancer"],
                row["dorothea_tier"],
                row["cbio_expression"],
            ])

            if row["pagerank_rank"] and not experimental_support:
                flags.append({
                    "type": "topological_hub_not_validated",
                    "gene": gene_name,
                    "description": (
                        f"{gene_name} ranks in the regulatory network (PageRank) "
                        "but has no experimental support from CASCADE — "
                        "may be topologically central but not functionally essential "
                        "in this cell type"
                    ),
                    "genes": [],
                })

            if experimental_support and not row["pagerank_rank"]:
                flags.append({
                    "type": "experimentally_active_not_in_network",
                    "gene": gene_name,
                    "description": (
                        f"{gene_name} has CASCADE experimental support but is absent "
                        "from the ARACNe/GREmLN mRNA regulatory network — regulatory "
                        "mechanism uncharacterized; absence from the mRNA network does "
                        "not imply non-transcriptional biology"
                    ),
                    "genes": [],
                })

        return flags

    def _effective_cancer_contexts(self, state: OrchestraState) -> list:
        """Return cancer_contexts with the TCGA network's context auto-prepended if absent."""
        contexts = list(state.get("cancer_contexts") or [])
        tcga_network = state.get("cancer_type")
        if tcga_network:
            tcga_ctx = _TCGA_TO_CANCER_CONTEXT.get(tcga_network)
            if tcga_ctx and tcga_ctx not in contexts:
                contexts = [tcga_ctx] + contexts
        return contexts

    @staticmethod
    def _classify_novelty_gap(verdicts: dict) -> str:
        """
        Classify a regulator's cross-context novelty gap.
        verdicts: {ctx: novelty_result_dict} where result has "novelty_verdict" key.
        "emerging" counts as non-novel for transfer_opportunity classification.
        """
        vals = [v.get("novelty_verdict", "novel") for v in verdicts.values() if not v.get("error")]
        if not vals:
            return "unknown"
        non_novel = sum(1 for v in vals if v in ("established", "emerging"))
        novel = sum(1 for v in vals if v == "novel")
        if non_novel >= 1 and novel >= 1:
            return "transfer_opportunity"
        if all(v == "novel" for v in vals):
            return "bilateral_novel"
        return "bilateral_established"

    @staticmethod
    def _bh_correct(p_values: list[float], n_total: Optional[int] = None) -> list[float]:
        """Benjamini-Hochberg FDR correction. Returns adjusted p-values, capped at 1.0.

        n_total is the size of the whole family of tests. Pass it when p_values holds only the
        smallest p-values of a larger family; the result is then conservative (never smaller
        than the exact value). When p_values is the full family, leave it as None.
        """
        n = len(p_values)
        if n == 0:
            return []
        m = max(n_total or n, n)
        order = sorted(range(n), key=lambda i: p_values[i])
        p_adj = list(p_values)
        for rank, idx in enumerate(order):
            p_adj[idx] = p_values[idx] * m / (rank + 1)
        for k in range(n - 2, -1, -1):
            p_adj[order[k]] = min(p_adj[order[k]], p_adj[order[k + 1]])
        return [min(v, 1.0) for v in p_adj]

    def _synthesize_signature_path(self, state: OrchestraState) -> OrchestraState:
        """
        Signature path synthesis: combines RegNetAgents Fisher enrichment (network
        coverage of the input signature) with CASCADE experimental corroboration
        (7-source evidence table) for each candidate TF driver.

        Ranking: primary = overlap_count (signature genes in TF regulon),
                 secondary = corroboration_count (CASCADE experimental support).
        Reuses _score_candidate_evidence and _compute_validation_discordance_flags.
        """
        gene_signature = state.get("gene_signature") or []
        mr_result = state.get("master_regulators") or {}
        errors = state.get("errors", {})
        mr_list = mr_result.get("master_regulators") or []
        query_summary = mr_result.get("query_summary") or {}

        signature_size = len(gene_signature)
        # Coverage % denominator: genes actually resolved in the network, not the raw
        # input count — matches the denominator RegNetAgents' own Fisher enrichment math
        # already uses internally (query_summary["genes_found_in_network"] == gene_set_found
        # in find_master_regulators). Falls back to signature_size only if that field is
        # absent (e.g. an older RegNetAgents). `signature_size` itself is left untouched —
        # it still reports the full input panel size for the report header.
        coverage_denominator = query_summary.get("genes_found_in_network") or signature_size

        # Build ranked_drivers list — one entry per TF candidate
        ranked_drivers = []
        evidence_table = []
        for entry in mr_list:
            overlap_count = entry.get("overlap_count", 0)
            coverage_pct = (
                round(overlap_count / coverage_denominator * 100, 1) if coverage_denominator else 0.0
            )

            # Build a candidate dict compatible with _score_candidate_evidence.
            # enrichment_score > 0 acts as the "network" signal (maps to pagerank_rank flag).
            candidate = {
                "gene": entry["gene"],
                "source": "regnetagents_enrichment",
                "pagerank": entry.get("enrichment_score", 0),  # > 0 → pagerank_rank=True
                "key_findings": entry.get("key_findings", []),
            }
            scores = self._score_candidate_evidence(candidate, {})

            row = {
                "gene": entry["gene"],
                "overlap_count": overlap_count,
                "dorothea_overlap": entry.get("dorothea_overlap", 0),
                "coverage_pct": coverage_pct,
                "regulon_size": entry.get("regulon_size", 0),
                "enrichment_score": entry.get("enrichment_score", 0),
                "p_value": entry.get("p_value", 1.0),
                "overlapping_genes": entry.get("overlapping_genes", []),
                "is_known_driver": entry.get("is_known_driver", False),
                "driver_role": entry.get("driver_role"),
                "tissue_matched": entry.get("tissue_matched"),
                **scores,
            }
            evidence_table.append(row)

            ranked_drivers.append({
                "gene": entry["gene"],
                "overlap_count": overlap_count,
                "dorothea_overlap": entry.get("dorothea_overlap", 0),
                "coverage_pct": coverage_pct,
                "enrichment_score": entry.get("enrichment_score", 0),
                "p_value": entry.get("p_value", 1.0),
                "corroboration_count": scores["corroboration_count"],
                "corroboration_denominator": scores["corroboration_denominator"],
                "overlapping_genes": entry.get("overlapping_genes", []),
                "cascade_key_findings": entry.get("key_findings", []),
                "multi_source_genes": entry.get("multi_source_genes", []),
                "cbioportal_summary": entry.get("cbioportal_summary"),
                "cascade_error": entry.get("cascade_error"),
                "is_known_driver": entry.get("is_known_driver", False),
                "driver_role": entry.get("driver_role"),
                "tissue_matched": entry.get("tissue_matched"),
            })

        # BH FDR correction across all regulators tested in this run. The signature path computes it
        # over the full family before trimming to the top N; if an entry has none (older input),
        # fall back to a conservative correction using the tool's reported total tested.
        raw_p = [row["p_value"] for row in evidence_table]
        n_tested = query_summary.get("total_regulators_tested") or len(raw_p)
        fallback_adj = self._bh_correct(raw_p, n_total=n_tested)
        for row, drv, entry, fb in zip(evidence_table, ranked_drivers, mr_list, fallback_adj):
            adj = entry.get("p_value_adj", fb)
            row["p_value_adj"] = adj
            drv["p_value_adj"] = adj

        # Sort by overlap_count desc, corroboration_count desc as tiebreaker
        ranked_drivers.sort(key=lambda x: (-x["overlap_count"], -x["corroboration_count"]))
        evidence_table.sort(key=lambda x: (-x["overlap_count"], -x.get("corroboration_count", 0)))

        regnetagents_available = bool(mr_list) and "master_regulators" not in errors
        cascade_available = any(
            "key_findings" in entry and "cascade_error" not in entry
            for entry in mr_list
        )

        discordance_flags = self._compute_validation_discordance_flags(evidence_table)

        # Cross-context novelty gap (GitHub #13)
        raw_novelty = state.get("cross_context_novelty") or {}
        cancer_contexts = state.get("cancer_contexts") or []
        cross_context_novelty = []
        for reg, ctx_results in raw_novelty.items():
            cross_context_novelty.append({
                "gene": reg,
                "gap_classification": self._classify_novelty_gap(ctx_results),
                "by_context": ctx_results,
            })

        tcga_net = state.get("cancer_type")
        network_label = (
            f"TCGA {tcga_net.upper()} ARACNe" if tcga_net
            else f"GREmLN population-average baseline ({state['cell_type']})"
        )

        state["synthesis"] = {
            "gene": "",
            "cell_type": state["cell_type"],
            "routing": "signature",
            "network_label": network_label,
            "gene_signature": gene_signature,
            "signature_size": signature_size,
            "genes_found_in_network": query_summary.get("genes_found_in_network", 0),
            "genes_not_found": query_summary.get("genes_not_found", []),
            "network_size": query_summary.get("network_size", 0),
            "total_regulators_tested": query_summary.get("total_regulators_tested", 0),
            "ranked_drivers": ranked_drivers,
            "evidence_table": evidence_table,
            "regnetagents_available": regnetagents_available,
            "cascade_available": cascade_available,
            "discordance_flags": discordance_flags,
            "cancer_contexts": cancer_contexts,
            "cross_context_novelty": cross_context_novelty,
            "driver_annotation_available": state.get("driver_annotation_available", False),
            "errors": errors,
        }
        state["completed_steps"].append("synthesize")
        return state

    def _synthesize_validation_path(self, state: OrchestraState) -> OrchestraState:
        """
        Validation path synthesis: builds per-candidate 7-source corroboration table
        from RegNetAgents network rank + CASCADE perturbation evidence.

        Evidence sources:
          RegNetAgents: PageRank rank, pathway membership (2 sources)
          CASCADE: LINCS knockdown, DepMap essentiality, super-enhancer,
                   DoRothEA TF tier, cBioPortal expression (5 sources)
        Corroboration count = number of independent sources supporting each candidate.
        """
        validated_targets = state.get("validated_targets") or []
        network = state.get("network_analysis") or {}
        errors = state.get("errors", {})
        network_summary = (
            network.get("summary")
            or network.get("network_analysis")
            or network.get("workflow_summary")
            or {}
        )

        # Score each validated candidate (top 3 that received CASCADE perturbation calls)
        evidence_table = []
        for candidate in validated_targets:
            if candidate.get("key_findings") is not None:
                scores = self._score_candidate_evidence(candidate, network)
                evidence_table.append({"gene": candidate["gene"], **scores})

        # Sort by corroboration_count descending so highest-evidence candidate leads
        evidence_table.sort(key=lambda x: x.get("corroboration_count", 0), reverse=True)

        # Graceful degradation flags — used by formatter to warn on partial data
        regnetagents_available = bool(network) and "network" not in errors
        cascade_available = any(
            c.get("key_findings") is not None and "cascade_error" not in c
            for c in validated_targets
        )

        discordance_flags = self._compute_validation_discordance_flags(evidence_table)
        state["synthesis"] = {
            "gene": state["gene"],
            "cell_type": state["cell_type"],
            "cancer_type": state.get("cancer_type"),
            "routing": "validation",
            "validated_targets": validated_targets,
            "evidence_table": evidence_table,
            "network_context": network_summary,
            "regnetagents_available": regnetagents_available,
            "cascade_available": cascade_available,
            "discordance_flags": discordance_flags,
            "errors": errors,
        }
        state["completed_steps"].append("synthesize")
        return state

    def _synthesize_comparison_path(self, state: OrchestraState) -> OrchestraState:
        """
        Cross-cell-type comparison synthesis (Issue #11).

        Scores each cell type against the 7-source evidence framework, then classifies
        each source by conservation level using the 2/3-majority threshold (min 2):
          conserved        — present in >= ceil(2/3 * N) cell types
          enriched         — present in 2 to threshold-1 cell types
          cell_type_specific — present in exactly 1 cell type
          absent           — present in 0 cell types
        """
        gene = state["gene"]
        cell_types = state.get("cell_types") or []
        comparison_results = state.get("comparison_results") or {}

        _SOURCES = [
            "pagerank_rank", "pathway_member", "lincs_knockdown",
            "depmap_essentiality", "super_enhancer", "dorothea_tier", "cbio_expression",
        ]

        per_cell_type: dict = {}
        for ct in cell_types:
            ct_data = comparison_results.get(ct) or {}
            scores = self._score_cell_type_evidence(
                ct_data.get("network"), ct_data.get("perturbation")
            )
            scores["network_error"] = ct_data.get("network_error")
            scores["perturbation_error"] = ct_data.get("perturbation_error")
            per_cell_type[ct] = scores

        n = len(cell_types)
        threshold = max(2, math.ceil(2 / 3 * n))

        conservation_scores: dict = {}
        for src in _SOURCES:
            count = sum(
                1 for ct in cell_types
                if per_cell_type.get(ct, {}).get(src, False)
            )
            conservation_scores[src] = {
                "count": count,
                "n": n,
                "label": self._classify_conservation(count, n, threshold),
            }

        state["synthesis"] = {
            "routing": "comparison",
            "gene": gene,
            "cell_types": cell_types,
            "per_cell_type": per_cell_type,
            "conservation_scores": conservation_scores,
            "errors": state.get("errors") or {},
        }
        state["completed_steps"].append("synthesize")
        return state

    def _synthesize_network_comparison_path(self, state: OrchestraState) -> OrchestraState:
        """
        GREmLN vs TCGA network context comparison synthesis (Issue #13).

        Reads RegNetAgents compare_network_contexts output and CASCADE validation results
        for conserved regulators. Classifies each conserved regulator by evidence tier:
          - conserved_cascade_validated: in both networks + CASCADE experimental support
          - conserved_not_validated: in both networks, no CASCADE experimental support
        Tumor-state-only regulators are listed separately (no CASCADE validation here).
        """
        gene = state["gene"]
        cell_type = state.get("cell_type") or "epithelial_cell"
        cancer_type = state.get("cancer_type") or ""
        nc = state.get("network_comparison") or {}
        errors = state.get("errors") or {}
        tcga_fallback = state.get("network_comparison_tcga_fallback")

        reg_data = nc.get("regulators") or {}
        tgt_data = nc.get("targets") or {}
        interp = nc.get("interpretation") or {}
        cascade_validation = nc.get("cascade_validation") or {}

        conserved_regs = reg_data.get("conserved") or []
        tumor_only_regs = reg_data.get("tumor_state_only") or []
        pop_only_regs = reg_data.get("population_averaged_only") or []

        # Cancer-driver annotation (RegNetAgents >=1.2.6's compare_network_contexts, IntOGen-
        # sourced) — purely additive read of fields RegNetAgents already computes; no new call.
        driver_roles = reg_data.get("driver_gene_roles") or {}
        tumor_state_only_known_drivers = reg_data.get("tumor_state_only_known_drivers") or []
        tumor_state_only_known_driver_count = interp.get("tumor_state_only_known_driver_count", 0)
        driver_annotation_available = nc.get("driver_annotation_available", False)
        # Tissue-matched subset (RegNetAgents >=1.2.7) — of the known drivers above, which are
        # specifically established in *this* cancer_type per IntOGen, not just "a driver somewhere."
        # cancer_type is already required by compare_network_contexts itself, so this needs no new
        # param on Orchestra's side — the field just appears in the response.
        tumor_state_only_tissue_matched_drivers = reg_data.get("tumor_state_only_tissue_matched_drivers") or []
        tumor_state_only_tissue_matched_driver_count = interp.get(
            "tumor_state_only_tissue_matched_driver_count", 0
        )

        # Score CASCADE evidence for each validated conserved regulator
        validated_conserved = []
        for reg in conserved_regs[:3]:
            casc = cascade_validation.get(reg) or {}
            if casc.get("error"):
                tier = "conserved_not_validated"
                key_findings = []
            else:
                ev = (casc.get("evidence_synthesis") or {})
                key_findings = ev.get("key_findings") or []
                findings_text = _findings_text(key_findings)
                # LINCS matched precisely (see _score_candidate_evidence) — a bare "lincs"
                # substring also matches CASCADE's directional-disagreement sentence.
                has_cascade = (
                    "confirmed by both network propagation and lincs" in findings_text
                    or any(
                        kw in findings_text
                        for kw in ("depmap", "super-enhancer", "dorothea", "cbioportal")
                    )
                )
                tier = "conserved_cascade_validated" if has_cascade else "conserved_not_validated"

            validated_conserved.append({
                "gene": reg,
                "tier": tier,
                "cascade_key_findings": key_findings,
                "cascade_error": casc.get("error"),
            })

        # Score tumor-acquired regulators, if the caller opted into validate_tumor_acquired.
        # Already-scored by the lightweight-tool checks (LINCS/super-enhancer/DoRothEA/DepMap) —
        # no key_findings parsing needed here, unlike the conserved tier above. Tier threshold
        # (>=2 of 4) matches the validated result in the corroboration paper
        # (arXiv:2609.05496):
        # a single source is confounded by data-availability bias, >=2 is not.
        tumor_acquired_validation = nc.get("tumor_acquired_cascade_validation") or {}
        validated_tumor_acquired = []
        for reg in tumor_only_regs[:10]:
            tav = tumor_acquired_validation.get(reg) or {}
            if "corroboration_count" not in tav:
                validated_tumor_acquired.append({
                    "gene": reg, "tier": "tumor_acquired_not_validated",
                    "corroboration_count": 0, "corroboration_denominator": 4,
                    "sources": {}, "cascade_error": tav.get("error"),
                })
                continue
            count = tav["corroboration_count"]
            tier = "tumor_acquired_corroborated" if count >= 2 else "tumor_acquired_weak_evidence"
            validated_tumor_acquired.append({
                "gene": reg, "tier": tier,
                "corroboration_count": count,
                "corroboration_denominator": tav.get("corroboration_denominator", 4),
                "sources": {
                    k: tav.get(k) for k in
                    ("lincs_knockdown", "super_enhancer", "dorothea_tf", "depmap_essential")
                },
                "cascade_error": None,
            })

        state["synthesis"] = {
            "routing": "network_comparison",
            "gene": gene,
            "cell_type": cell_type,
            "cancer_type": cancer_type,
            "tumor_state_context": nc.get("tumor_state_context", f"tcga_{cancer_type}"),
            "rewiring_classification": interp.get("regulatory_rewiring", "unknown"),
            "reg_conserved_fraction": reg_data.get("conserved_fraction", 0.0),
            "reg_pop_total": reg_data.get("population_averaged_total", 0),
            "reg_tumor_total": reg_data.get("tumor_state_total", 0),
            "conserved_regulators": conserved_regs,
            "tumor_state_only_regulators": tumor_only_regs,
            "tumor_state_only_known_drivers": tumor_state_only_known_drivers,
            "tumor_state_only_known_driver_count": tumor_state_only_known_driver_count,
            "driver_gene_roles": driver_roles,
            "driver_annotation_available": driver_annotation_available,
            "tumor_state_only_tissue_matched_drivers": tumor_state_only_tissue_matched_drivers,
            "tumor_state_only_tissue_matched_driver_count": tumor_state_only_tissue_matched_driver_count,
            "population_averaged_only_regulators": pop_only_regs,
            "validated_conserved": validated_conserved,
            "validated_tumor_acquired": validated_tumor_acquired,
            "tgt_conserved_count": tgt_data.get("conserved_count", 0),
            "tgt_conserved_fraction": tgt_data.get("conserved_fraction", 0.0),
            "tgt_tumor_only": tgt_data.get("tumor_state_only") or [],
            "regnetagents_available": bool(nc) and "network_comparison" not in errors,
            "cascade_available": not conserved_regs or bool(cascade_validation),
            "tcga_only_fallback": tcga_fallback,
            "errors": errors,
        }
        state["completed_steps"].append("synthesize")
        return state

    def _synthesize_tumor_network_comparison_path(self, state: OrchestraState) -> OrchestraState:
        """
        Tumor-vs-tumor cross-cancer convergence synthesis (GitHub #14).

        Reconstructs full TCGA tumor regulator sets from compare_network_contexts output:
          full_tumor_regulators = conserved ∪ tumor_state_only
        (conserved = in both GREmLN and TCGA; truncation only applies to display, not data)

        Computes pairwise Jaccard/overlap, convergent core, and divergent sets.
        Verdict thresholds (explicit, stated in output):
          convergent : mean pairwise Jaccard ≥ 0.40 AND non-empty core
          divergent  : mean pairwise Jaccard < 0.15 OR empty core
          mixed      : otherwise (0.15 ≤ Jaccard < 0.40 or partial core)
        """
        gene = state["gene"]
        cell_type = state.get("cell_type") or "epithelial_cell"
        cancer_types = state.get("cancer_types") or []
        include_gremln_baseline = state.get("include_gremln_baseline")
        if include_gremln_baseline is None:
            include_gremln_baseline = True
        tumor_results = state.get("tumor_network_results") or {}
        cascade_validation = tumor_results.get("_cascade_validation") or {}
        errors = state.get("errors") or {}

        # Reconstruct full TCGA tumor regulator sets per cancer type
        tumor_reg_sets: dict[str, set] = {}
        tumor_tgt_sets: dict[str, set] = {}  # tumor-state-only targets (GREmLN-shared excluded)
        gremln_baseline: dict[str, dict] = {}

        # Cancer-driver annotation (RegNetAgents >=1.2.6, IntOGen-sourced), merged across all
        # queried cancer types — the reference data is static/context-independent, so any
        # cancer type's driver_gene_roles contributes the same per-symbol roles. Skipped calls
        # (guarded by the `if not raw or raw.get("error"): continue` below) simply don't
        # contribute, same as for tumor_reg_sets.
        merged_driver_roles: dict[str, str] = {}
        any_driver_annotation_available = False
        # Tissue-matched status (RegNetAgents >=1.2.7) is inherently per-cancer-type — unlike
        # merged_driver_roles above (context-independent, safe to merge), a regulator can be
        # tissue-matched in one tested cancer type and not another. Kept per-ct here so the
        # convergent-core table below can report exactly which tested cancer types independently
        # confirm each regulator, not just a single merged yes/no.
        tissue_matched_by_ct: dict[str, set[str]] = {}

        for ct in cancer_types:
            raw = tumor_results.get(ct)
            if not raw or raw.get("error"):
                continue
            reg_data = raw.get("regulators", {})
            conserved_regs = set(reg_data.get("conserved") or [])
            tumor_only_regs = set(reg_data.get("tumor_state_only") or [])
            tumor_reg_sets[ct] = conserved_regs | tumor_only_regs

            tgt_data = raw.get("targets", {})
            tumor_tgt_sets[ct] = set(tgt_data.get("tumor_state_only") or [])

            merged_driver_roles.update(
                {k: v for k, v in (reg_data.get("driver_gene_roles") or {}).items() if v}
            )
            any_driver_annotation_available = any_driver_annotation_available or bool(
                raw.get("driver_annotation_available")
            )
            tissue_matched_by_ct[ct] = set(reg_data.get("tumor_state_only_tissue_matched_drivers") or [])

            if include_gremln_baseline:
                interp = raw.get("interpretation", {})
                gremln_baseline[ct] = {
                    "rewiring_classification": interp.get("regulatory_rewiring", "unknown"),
                    "conserved_fraction": reg_data.get("conserved_fraction", 0.0),
                    "pop_total": reg_data.get("population_averaged_total", 0),
                    "tumor_total": reg_data.get("tumor_state_total", 0),
                    "conserved_count": len(conserved_regs),
                }

        available_cts = sorted(tumor_reg_sets.keys())

        # Pairwise overlaps (all C(N,2) pairs)
        pairwise: list[dict] = []
        for i, ct_a in enumerate(available_cts):
            for ct_b in available_cts[i + 1:]:
                regs_a = tumor_reg_sets[ct_a]
                regs_b = tumor_reg_sets[ct_b]
                shared_regs = regs_a & regs_b
                union_regs = regs_a | regs_b
                jaccard = round(len(shared_regs) / len(union_regs), 4) if union_regs else 0.0

                shared_tgts = tumor_tgt_sets.get(ct_a, set()) & tumor_tgt_sets.get(ct_b, set())

                pairwise.append({
                    "cancer_a": ct_a,
                    "cancer_b": ct_b,
                    "shared_regulators": sorted(shared_regs),
                    "shared_regulators_count": len(shared_regs),
                    "shared_tumor_targets_count": len(shared_tgts),
                    "jaccard_regulators": jaccard,
                    "total_a": len(regs_a),
                    "total_b": len(regs_b),
                })

        # Convergent core: regulators present in ALL cancer types with data
        if len(available_cts) >= 2:
            convergent_core_set = set.intersection(*[tumor_reg_sets[ct] for ct in available_cts])
        elif len(available_cts) == 1:
            convergent_core_set = set()
        else:
            convergent_core_set = set()

        # Divergent/specific: regulators unique to ONE cancer type only
        divergent: dict[str, list] = {}
        for ct in available_cts:
            other_sets = [tumor_reg_sets[c] for c in available_cts if c != ct]
            others_union = set.union(*other_sets) if other_sets else set()
            divergent[ct] = sorted(tumor_reg_sets[ct] - others_union)

        # Build convergent core table with CASCADE validation
        convergent_core_cascade: list[dict] = []
        for reg in sorted(convergent_core_set):
            casc = cascade_validation.get(reg) or {}
            if casc.get("error"):
                tier = "not_validated"
                findings: list = []
            else:
                ev = (casc.get("evidence_synthesis") or {})
                findings = ev.get("key_findings") or []
                findings_text = _findings_text(findings)
                has_cascade = any(
                    kw in findings_text
                    for kw in ("lincs", "depmap", "super-enhancer", "dorothea", "cbioportal")
                )
                tier = "cascade_validated" if has_cascade else "not_validated"

            convergent_core_cascade.append({
                "gene": reg,
                "n_cancer_types": len(available_cts),
                "tier": tier,
                "cascade_key_findings": findings[:3],
                "cascade_error": casc.get("error"),
                "driver_role": merged_driver_roles.get(reg),
                "is_known_driver": reg in merged_driver_roles,
                "tissue_matched_cancer_types": sorted(
                    ct for ct in available_cts if reg in tissue_matched_by_ct.get(ct, set())
                ),
            })

        # Verdict with explicit numeric thresholds
        mean_jaccard = (
            sum(p["jaccard_regulators"] for p in pairwise) / len(pairwise)
            if pairwise else 0.0
        )

        if len(available_cts) < 2:
            verdict = "insufficient_data"
        elif mean_jaccard >= 0.4 and convergent_core_set:
            verdict = "convergent"
        elif mean_jaccard < 0.15 or not convergent_core_set:
            verdict = "divergent"
        else:
            verdict = "mixed"

        state["synthesis"] = {
            "routing": "tumor_network_comparison",
            "gene": gene,
            "cell_type": cell_type,
            "cancer_types": cancer_types,
            "available_cancer_types": available_cts,
            "include_gremln_baseline": include_gremln_baseline,
            "pairwise_overlaps": pairwise,
            "convergent_core": sorted(convergent_core_set),
            "convergent_core_cascade": convergent_core_cascade,
            "divergent_specific": {ct: regs for ct, regs in divergent.items()},
            "verdict": verdict,
            "mean_jaccard": mean_jaccard,
            "gremln_baseline": gremln_baseline,
            "driver_annotation_available": any_driver_annotation_available,
            "errors": errors,
        }
        state["completed_steps"].append("synthesize")
        return state

    def _synthesize_novelty_path(self, state: OrchestraState) -> OrchestraState:
        state["synthesis"] = {
            "routing": "novelty",
            "gene": state["gene"],
            "gene2": state.get("gene2"),
            "cancer_context": state.get("cancer_context", ""),
            "novelty_result": state.get("novelty_result"),
            "errors": state.get("errors", {}),
        }
        state["completed_steps"].append("synthesize")
        return state

    def _classify_conservation(self, count: int, n: int, threshold: int) -> str:
        if count == 0:
            return "absent"
        if count == 1:
            return "cell_type_specific"
        if count >= threshold:
            return "conserved"
        return "enriched"

    def _score_cell_type_evidence(
        self,
        network_result: Optional[dict],
        perturbation_result: Optional[dict],
    ) -> dict:
        """
        Score regulatory evidence for the query gene in one cell type context.

        RegNetAgents sources: hub status (pagerank_rank) and pathway enrichment.
        CASCADE sources: extracted from evidence_synthesis.key_findings text —
        same keyword signals as _score_candidate_evidence.
        """
        net = network_result or {}
        # comprehensive_gene_analysis returns network_analysis = state['gene_info']
        # which has regulatory_role ("hub_regulator", ...) and pagerank (float)
        net_analysis = net.get("network_analysis") or {}
        regulatory_role = net_analysis.get("regulatory_role") or ""
        pagerank_rank = regulatory_role == "hub_regulator"

        enriched_pathways = (
            (net.get("pathway_enrichment") or {}).get("enriched_pathways")
            or (net.get("pathway_enrichment") or {}).get("pathways")
            or []
        )
        pathway_member = bool(enriched_pathways)

        perturb = perturbation_result or {}
        ev = (perturb.get("evidence_synthesis") or {})
        key_findings = ev.get("key_findings") or []
        findings_text = _findings_text(key_findings)

        # See _score_candidate_evidence for why this matches the agreement phrase
        # precisely rather than a bare "lincs" substring.
        lincs_hit = "confirmed by both network propagation and lincs" in findings_text
        depmap_hit = "depmap" in findings_text and "not essential" not in findings_text
        se_hit = (
            "super-enhancer" in findings_text
            or "super_enhancer" in findings_text
            or "bet inhibitor" in findings_text
        )
        dorothea_hit = "dorothea" in findings_text
        cbio_hit = "cbioportal" in findings_text or "cbio" in findings_text

        flags: dict = {
            "pagerank_rank": pagerank_rank,
            "pathway_member": pathway_member,
            "lincs_knockdown": lincs_hit,
            "depmap_essentiality": depmap_hit,
            "super_enhancer": se_hit,
            "dorothea_tier": dorothea_hit,
            "cbio_expression": cbio_hit,
        }
        return {
            **flags,
            "corroboration_count": sum(1 for v in flags.values() if v),
            "corroboration_denominator": 7,
            "network_available": network_result is not None,
            "perturbation_available": perturbation_result is not None,
        }

    # ------------------------------------------------------------------
    # Report generation
    # ------------------------------------------------------------------

    @staticmethod
    def _format_pair_novelty_section(synthesis: dict) -> list[str]:
        """Return "Regulatory Pair Novelty" lines if edge_novelty_results is present and non-empty."""
        results = synthesis.get("edge_novelty_results") or []
        if not results:
            return []
        lines = [
            "",
            "## Regulatory Pair Novelty",
            "",
            "| Pair | PubMed hits | Experimental | Verdict |",
            "|------|-------------|--------------|---------|",
        ]
        for r in results:
            pair = r.get("pair", f"{r.get('gene', '?')} → {r.get('gene2', '?')}")
            hits = r.get("pubmed_hits", 0)
            exp = r.get("experimental_hits", 0)
            verdict = r.get("novelty_verdict", "unknown").upper()
            lines.append(f"| {pair} | {hits} | {exp} | {verdict} |")
        lines.append("")
        cancer_ctx = (results[0].get("cancer_context") or "") if results else ""
        ctx_note = f" AND \"{cancer_ctx}\"" if cancer_ctx else ""
        lines.append(
            f'_Pair novelty queries: "gene1 AND gene2{ctx_note}"[tiab]. '
            "Novel = <5 papers; Emerging = 5–20; Established = >20._"
        )
        return lines

    async def _generate_report(self, state: OrchestraState) -> OrchestraState:
        """
        Format the structured synthesis as a report.

        Always returns well-formatted structured text — Claude Desktop handles
        the narrative interpretation when running as an MCP server.

        When USE_LLM_SYNTHESIS=true, prepends a 2-3 sentence biological narrative
        generated by the configured LLM provider (LLM_PROVIDER=ollama|anthropic).
        Useful for standalone script runs where no host LLM is present.
        """
        synthesis = state.get("synthesis") or {}

        report_sections = self._format_evidence_report(synthesis)

        routing = synthesis.get("routing", "effector")
        llm_trigger = (
            bool(synthesis.get("tf_partner")) if routing == "effector"
            else routing in ("tf", "validation", "signature", "comparison", "network_comparison", "tumor_network_comparison")
            # novelty path: no LLM synthesis — the verdict is already structured prose
        )

        if self.llm_available and llm_trigger:
            try:
                narrative = await self._call_llm_synthesis(synthesis)
                report_sections.insert(0, narrative + "\n")
            except Exception as e:
                logger.warning(f"LLM synthesis failed, using structured report: {e}")

        state["final_report"] = "\n".join(report_sections)
        state["completed_steps"].append("generate_report")
        return state

    def _format_evidence_report(self, synthesis: dict) -> list[str]:
        lines = self._format_report_body(synthesis)
        routing = synthesis.get("routing", "effector")
        # Novelty is a literature count; the tumor-vs-tumor report already carries its own line.
        if routing not in ("novelty", "tumor_network_comparison"):
            lines = [*lines, "", "_All findings are computationally derived and require wet-lab validation._"]
        return lines

    def _format_report_body(self, synthesis: dict) -> list[str]:
        routing = synthesis.get("routing", "effector")
        if routing == "tf":
            return self._format_tf_report(synthesis)
        if routing == "validation":
            return self._format_validation_report(synthesis)
        if routing == "signature":
            return self._format_signature_report(synthesis)
        if routing == "comparison":
            return self._format_comparison_report(synthesis)
        if routing == "network_comparison":
            return self._format_network_comparison_report(synthesis)
        if routing == "tumor_network_comparison":
            return self._format_tumor_network_comparison_report(synthesis)
        if routing == "novelty":
            return self._format_novelty_report(synthesis)
        return self._format_effector_report(synthesis)

    def _format_tf_report(self, synthesis: dict) -> list[str]:
        gene = synthesis.get("gene", "unknown")
        cell_type = synthesis.get("cell_type", "unknown")
        cancer_type = synthesis.get("cancer_type")
        network_label = f"TCGA {cancer_type.upper()}" if cancer_type else f"GREmLN {cell_type}"
        gene_role = synthesis.get("gene_role", "transcription_factor")
        key_findings = synthesis.get("cascade_key_findings", [])
        corroborated = synthesis.get("corroborated_targets", [])
        cross_system_hits = synthesis.get("cross_system_hits", [])
        agreements = synthesis.get("source_agreements", [])
        disagreements = synthesis.get("source_disagreements", [])
        network_ctx = synthesis.get("network_context", {})
        rna_target_count = synthesis.get("regnetagents_target_count", 0)
        rna_true_target_count = synthesis.get("regnetagents_true_target_count")
        errors = synthesis.get("errors", {})

        regnetagents_available = synthesis.get("regnetagents_available", True)
        cascade_available = synthesis.get("cascade_available", True)

        lines = [
            f"## Orchestra Analysis: {gene} in {cell_type}",
            f"**Network:** {network_label}",
            f"**Routing:** TF / {gene_role}",
            "",
        ]
        if not regnetagents_available:
            lines.append("> ⚠️ **RegNetAgents unavailable** — network topology and pathway evidence missing; showing CASCADE-only results.")
            lines.append("")
        if not cascade_available:
            lines.append("> ⚠️ **CASCADE unavailable** — experimental validation missing; showing RegNetAgents-only results.")
            lines.append("")
        lines.append("### CASCADE Evidence")

        if key_findings:
            for f in key_findings:
                lines.append(f"- {f}")
        else:
            lines.append("- No key findings available")

        if corroborated:
            lines.append("")
            lines.append("**CASCADE multi-source corroborated downstream genes:**")
            for g in corroborated[:8]:
                lines.append(
                    f"- {g['symbol']}: {g['source_count']} sources "
                    f"({', '.join(g['sources'])})"
                )

        if agreements:
            lines.append("")
            lines.append("**Cross-source agreements (within CASCADE):**")
            for a in agreements[:5]:
                lines.append(f"- {a}")

        if disagreements:
            lines.append("")
            lines.append("**Cross-source disagreements (within CASCADE) — requires investigation:**")
            for d in disagreements[:5]:
                lines.append(f"- {d}")

        lines.append("")
        lines.append("### Cross-System Corroboration")
        if rna_true_target_count is not None and rna_true_target_count > rna_target_count:
            lines.append(
                f"RegNetAgents regulatory network: {rna_true_target_count} total downstream targets "
                f"({rna_target_count} shown in analysis)"
            )
        else:
            lines.append(
                f"RegNetAgents downstream targets: {rna_target_count} genes"
            )

        if cross_system_hits:
            lines.append(
                f"**Cross-system hits** ({len(cross_system_hits)} genes in both "
                "RegNetAgents network topology AND CASCADE experimental data):"
            )
            for g in cross_system_hits[:10]:
                lines.append(
                    f"- {g['symbol']}: CASCADE {g['source_count']} sources "
                    f"({', '.join(g['sources'])}) + RegNetAgents network target"
                )
        else:
            lines.append(
                "No cross-system hits detected — CASCADE and RegNetAgents targets "
                "do not overlap for this gene/cell-type combination."
            )
            if rna_target_count == 0:
                lines.append(
                    "  (RegNetAgents returned 0 extractable targets — "
                    "check network_analysis field structure)"
                )

        if network_ctx:
            lines.append("")
            lines.append("### RegNetAgents Network Context")
            lines.extend(self._format_network_context(network_ctx))

        discordance_flags = synthesis.get("discordance_flags", [])
        if discordance_flags:
            lines.append("")
            lines.append("### Notable Discordances")
            for flag in discordance_flags:
                lines.append(f"- **{flag['description']}**")
                for g in flag.get("genes", [])[:5]:
                    sym = g.get("symbol", "?")
                    sc = g.get("source_count", "")
                    srcs = g.get("sources", [])
                    detail = f"{sc} sources ({', '.join(srcs)})" if sc else ""
                    lines.append(f"  - {sym}: {detail}" if detail else f"  - {sym}")

        lines.extend(self._format_pair_novelty_section(synthesis))

        lines.extend(self._format_data_gaps(synthesis))

        return lines

    def _format_effector_report(self, synthesis: dict) -> list[str]:
        gene = synthesis.get("gene", "unknown")
        cell_type = synthesis.get("cell_type", "unknown")
        cancer_type = synthesis.get("cancer_type")
        network_label = f"TCGA {cancer_type.upper()}" if cancer_type else f"GREmLN {cell_type}"
        tf_partner = synthesis.get("tf_partner") or "not identified"
        key_findings = synthesis.get("cascade_key_findings", [])
        corroborated = synthesis.get("corroborated_targets", [])
        agreements = synthesis.get("source_agreements", [])
        disagreements = synthesis.get("source_disagreements", [])
        network_ctx = synthesis.get("network_context", {})
        errors = synthesis.get("errors", {})
        regnetagents_available = synthesis.get("regnetagents_available", True)
        cascade_available = synthesis.get("cascade_available", True)

        lines = [
            f"## Orchestra Analysis: {gene} in {cell_type}",
            f"**Network:** {network_label}",
            f"**Routing:** effector/scaffold",
            f"**TF partner (via PPI):** {tf_partner}",
            "",
        ]
        if not synthesis.get("tf_partner"):
            # Neither server was asked about a partner, so "unavailable" would be wrong.
            reason = errors.get("ppi") or f"no TF partner found in the STRING interactions for {gene}"
            lines.append(f"> ⚠️ **No TF partner identified** — {reason}. Both servers were reachable; "
                         "no partner analysis was run. If this gene should have partners, check that "
                         "STRING (string-db.org) is reachable (on networks with SSL inspection set "
                         "`ORCHESTRA_SSL_NO_VERIFY=1`).")
            lines.append("")
        else:
            if not regnetagents_available:
                lines.append("> ⚠️ **RegNetAgents unavailable** — pathway context missing; showing CASCADE-only results.")
                lines.append("")
            if not cascade_available:
                lines.append("> ⚠️ **CASCADE unavailable** — PPI and perturbation data missing.")
                lines.append("")
        lines.append("### CASCADE Evidence")

        if key_findings:
            for f in key_findings:
                lines.append(f"- {f}")
        else:
            lines.append("- No key findings available")

        if corroborated:
            lines.append("")
            lines.append("**Multi-source corroborated downstream genes:**")
            for g in corroborated[:8]:
                lines.append(
                    f"- {g['symbol']}: {g['source_count']} sources "
                    f"({', '.join(g['sources'])})"
                )

        if agreements:
            lines.append("")
            lines.append("**Cross-source agreements:**")
            for a in agreements[:5]:
                lines.append(f"- {a}")

        if disagreements:
            lines.append("")
            lines.append("**Cross-source disagreements — requires investigation:**")
            for d in disagreements[:5]:
                lines.append(f"- {d}")

        if network_ctx:
            lines.append("")
            lines.append("### RegNetAgents Network Context")
            lines.extend(self._format_network_context(network_ctx))

        discordance_flags = synthesis.get("discordance_flags", [])
        if discordance_flags:
            lines.append("")
            lines.append("### Notable Discordances")
            for flag in discordance_flags:
                lines.append(f"- **{flag['description']}**")
                for g in flag.get("genes", [])[:5]:
                    sym = g.get("symbol", "?")
                    sc = g.get("source_count", "")
                    srcs = g.get("sources", [])
                    detail = f"{sc} sources ({', '.join(srcs)})" if sc else ""
                    lines.append(f"  - {sym}: {detail}" if detail else f"  - {sym}")

        lines.extend(self._format_data_gaps(synthesis))

        return lines

    def _format_signature_report(self, synthesis: dict) -> list[str]:
        cell_type = synthesis.get("cell_type", "unknown")
        gene_signature = synthesis.get("gene_signature") or []
        signature_size = synthesis.get("signature_size", len(gene_signature))
        genes_found = synthesis.get("genes_found_in_network", 0)
        genes_not_found = synthesis.get("genes_not_found", [])
        total_tested = synthesis.get("total_regulators_tested", 0)
        ranked_drivers = synthesis.get("ranked_drivers") or []
        evidence_table = synthesis.get("evidence_table") or []
        errors = synthesis.get("errors", {})
        regnetagents_available = synthesis.get("regnetagents_available", True)
        cascade_available = synthesis.get("cascade_available", True)
        driver_annotation_available = synthesis.get("driver_annotation_available", False)

        def driver_label(row: dict) -> str:
            if not driver_annotation_available:
                return "unknown"
            if row.get("is_known_driver"):
                role = row.get("driver_role") or "driver"
                tm = " [tissue-matched]" if row.get("tissue_matched") else ""
                return f"✓ {role}{tm}"
            return "No"

        network_label = synthesis.get("network_label", f"GREmLN population-average baseline ({cell_type})")

        lines = [
            f"## Orchestra Gene Signature Driver Analysis — {cell_type}",
            f"**Network (ARACNe regulons):** {network_label}",
            f"**Signature size:** {signature_size} genes  |  "
            f"**Found in network:** {genes_found}  |  "
            f"**Regulators tested:** {total_tested}",
            "",
        ]

        if not regnetagents_available:
            lines.append("> ⚠️ **RegNetAgents unavailable** — master regulator enrichment missing.")
            lines.append("")
        if not cascade_available:
            lines.append("> ⚠️ **CASCADE unavailable** — experimental validation missing; showing network enrichment only.")
            lines.append("")

        if not ranked_drivers:
            lines.append("No master regulators identified for this gene signature.")
            if genes_not_found:
                lines.append(f"Genes not found in network: {', '.join(genes_not_found[:10])}")
            lines.extend(self._format_data_gaps(synthesis))
            return lines

        # Corroboration + coverage table
        if evidence_table:
            lines.append("### Ranked TF Drivers")
            lines.append("")
            lines.append(
                "| TF Driver | Known Driver (IntOGen) | Coverage | ARACNe Ovlp | DoRothEA Ovlp | Enrichment | p-value | p-adj (BH)"
                " | PageRank | Pathway | LINCS | DepMap | SE | DoRothEA | cBio | Score |"
            )
            lines.append("|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|")

            def flag(v: bool) -> str:
                return "✓" if v else "-"

            any_low_overlap = False
            for row in evidence_table:
                low_overlap = row["overlap_count"] <= 2
                if low_overlap:
                    any_low_overlap = True
                gene_label = f"{row['gene']}†" if low_overlap else row["gene"]
                p_adj_str = f"{row.get('p_value_adj', 1.0):.2e}"
                lines.append(
                    f"| {gene_label} "
                    f"| {driver_label(row)} "
                    f"| {row['coverage_pct']}% "
                    f"| {row['overlap_count']}/{row.get('regulon_size', '?')} "
                    f"| {row.get('dorothea_overlap', 0)} "
                    f"| {row['enrichment_score']:.2f} "
                    f"| {row['p_value']:.2e} "
                    f"| {p_adj_str} "
                    f"| {flag(row['pagerank_rank'])} "
                    f"| {flag(row['pathway_member'])} "
                    f"| {flag(row['lincs_knockdown'])} "
                    f"| {flag(row['depmap_essentiality'])} "
                    f"| {flag(row['super_enhancer'])} "
                    f"| {flag(row['dorothea_tier'])} "
                    f"| {flag(row['cbio_expression'])} "
                    f"| **{row['corroboration_count']}/{row['corroboration_denominator']}** |"
                )
            lines.append("")
            footnote = (
                "_Coverage = signature genes in ARACNe regulon. "
                "ARACNe Ovlp = signature/ARACNe-regulon overlap count/regulon-size. "
                "DoRothEA Ovlp = signature genes also in DoRothEA regulon (independent validation). "
                "PageRank/Pathway = RegNetAgents enrichment. "
                "LINCS, DepMap, SE, DoRothEA, cBio = CASCADE sources. "
                f"p-adj = Benjamini-Hochberg FDR correction across all {total_tested or len(evidence_table)} regulators tested."
            )
            if any_low_overlap:
                footnote += " † overlap ≤ 2 genes — fold-enrichment is indicative only."
            footnote += "_"
            lines.append(footnote)
            lines.append("")
            if not any(float(r.get("p_value_adj", 1.0)) < 0.05 for r in evidence_table):
                lines.append(
                    "_No driver reaches p-adj < 0.05 over the full family of regulators tested. "
                    "Treat the drivers above as ranked candidates for follow-up, not as "
                    "BH-significant findings._"
                )
                lines.append("")
            if not driver_annotation_available:
                lines.append(
                    "_Driver annotation unavailable for this call — \"unknown\" above means "
                    "**unknown**, not confirmed absent from the driver list._"
                )
            else:
                lines.append(
                    "_Driver source: Martínez-Jiménez et al. 2020 (IntOGen Compendium of "
                    "Mutational Cancer Driver Genes). \"No\" means not a positive-selection "
                    "driver in IntOGen's compendium — not a confirmation the gene isn't a "
                    "cancer driver by other mechanisms (fusion, copy-number, epigenetic). "
                    "[tissue-matched] means IntOGen independently calls this gene a driver "
                    "specifically in the tumor type used for this network (only shown when "
                    "a TCGA network was specified)._"
                )
            lines.append("")

        # Per-driver detail for top 3
        lines.append("### Driver Details")
        for i, d in enumerate(ranked_drivers[:3], 1):
            dro_ovlp = d.get("dorothea_overlap", 0)
            dro_part = f" / {dro_ovlp} DoRothEA" if dro_ovlp > 0 else ""
            lines.append(f"**{i}. {d['gene']}** — {d['coverage_pct']}% coverage "
                         f"({d['overlap_count']} ARACNe{dro_part} signature genes), "
                         f"enrichment={d['enrichment_score']:.2f}, "
                         f"p={d['p_value']:.2e}, p-adj={d.get('p_value_adj', 1.0):.2e}")
            lines.append(f"   Known driver (IntOGen): {driver_label(d)}")
            if d["overlap_count"] <= 2:
                lines.append("   ⚠ Overlap ≤ 2 genes — fold-enrichment is indicative; verify with a larger gene panel.")
            if d.get("overlapping_genes"):
                lines.append(f"   Overlapping: {', '.join(d['overlapping_genes'][:10])}")
            cascade_findings = d.get("cascade_key_findings") or []
            if cascade_findings:
                lines.append("   CASCADE evidence:")
                for f in cascade_findings[:3]:
                    lines.append(f"   - {f}")
            elif d.get("cascade_error"):
                lines.append(f"   CASCADE validation error: {d['cascade_error']}")
            cbio = d.get("cbioportal_summary")
            if cbio is not None:
                pan_z = cbio.get("pan_cancer_mean_z")
                overexp = cbio.get("tumor_overexpressed", False)
                if pan_z is not None:
                    if overexp:
                        lines.append(f"   cBioPortal (TCGA): pan-cancer z={pan_z:.2f} — overexpressed in primary tumors")
                    else:
                        lines.append(f"   cBioPortal (TCGA): pan-cancer z={pan_z:.2f} — not overexpressed in primary tumors (data present, expression near baseline)")
            elif not d.get("cascade_error"):
                lines.append("   cBioPortal (TCGA): data not returned (possible connectivity issue)")
            lines.append("")

        if genes_not_found:
            lines.append(f"_Genes not found in network ({len(genes_not_found)}): "
                         f"{', '.join(genes_not_found[:10])}_")
            lines.append("")

        discordance_flags = synthesis.get("discordance_flags", [])
        if discordance_flags:
            lines.append("### Notable Discordances")
            for flag_entry in discordance_flags:
                lines.append(f"- **{flag_entry['description']}**")
            lines.append("")

        # Cross-context novelty gap table (GitHub #13)
        cross_context_novelty = synthesis.get("cross_context_novelty") or []
        cancer_contexts = synthesis.get("cancer_contexts") or []
        if cross_context_novelty and cancer_contexts:
            lines.append("### Cross-Context Novelty Gap")
            lines.append("")
            header = "| Regulator | " + " | ".join(cancer_contexts) + " | Gap |"
            sep = "|---|" + "---|" * len(cancer_contexts) + "---|"
            lines.append(header)
            lines.append(sep)
            _GAP_LABEL = {
                "transfer_opportunity": "✓ transfer opportunity",
                "bilateral_novel": "bilateral novel",
                "bilateral_established": "bilateral established",
                "unknown": "unknown",
            }
            for entry in cross_context_novelty:
                reg = entry["gene"]
                by_ctx = entry.get("by_context") or {}
                ctx_cells = []
                for ctx in cancer_contexts:
                    res = by_ctx.get(ctx) or {}
                    if res.get("error"):
                        ctx_cells.append("error")
                    else:
                        verdict = res.get("novelty_verdict", "?")
                        total = res.get("pubmed_hits", "?")
                        ctx_cells.append(f"{verdict} ({total} papers)")
                gap = _GAP_LABEL.get(entry.get("gap_classification", "unknown"), "unknown")
                lines.append(f"| {reg} | " + " | ".join(ctx_cells) + f" | {gap} |")
            lines.append("")
            lines.append(
                "_Transfer opportunity: established (>5 papers) in one context, "
                "novel (<5) in the other — highest priority for cross-cancer work._"
            )
            lines.append("")

        lines.extend(self._format_data_gaps(synthesis))

        return lines

    def _format_comparison_report(self, synthesis: dict) -> list[str]:
        gene = synthesis.get("gene", "unknown")
        cell_types = synthesis.get("cell_types") or []
        per_cell_type = synthesis.get("per_cell_type") or {}
        conservation_scores = synthesis.get("conservation_scores") or {}
        errors = synthesis.get("errors") or {}

        _SOURCE_LABELS = {
            "pagerank_rank": "PageRank hub",
            "pathway_member": "Pathway enrichment",
            "lincs_knockdown": "LINCS knockdown",
            "depmap_essentiality": "DepMap essentiality",
            "super_enhancer": "Super-enhancer",
            "dorothea_tier": "DoRothEA TF",
            "cbio_expression": "cBioPortal",
        }
        _CONSERVATION_SYMBOLS = {
            "conserved": "conserved",
            "enriched": "enriched",
            "cell_type_specific": "cell-type-specific",
            "absent": "absent",
        }

        lines: list[str] = []
        lines.append(f"## Cross-Cell-Type Context Comparison: {gene}")
        lines.append("")
        lines.append(f"**Cell types compared:** {', '.join(cell_types)}")
        lines.append(f"**Conservation threshold:** ≥ ⌈2/3 × {len(cell_types)}⌉ = "
                     f"{max(2, math.ceil(2 / 3 * len(cell_types)))} cell types")
        lines.append("")

        if not cell_types:
            lines.append("> ⚠️ No cell types provided.")
            return lines

        # Evidence heatmap table
        lines.append("### Evidence Heatmap")
        lines.append("")
        header = "| Source | " + " | ".join(cell_types) + " | Conservation |"
        separator = "|---|" + "|".join(["---"] * len(cell_types)) + "|---|"
        lines.append(header)
        lines.append(separator)

        for src, label in _SOURCE_LABELS.items():
            cons = conservation_scores.get(src) or {}
            count = cons.get("count", 0)
            n = cons.get("n", len(cell_types))
            cons_label = _CONSERVATION_SYMBOLS.get(cons.get("label", "absent"), "absent")
            cells = []
            for ct in cell_types:
                score = per_cell_type.get(ct) or {}
                present = score.get(src, False)
                net_avail = score.get("network_available", False)
                perturb_avail = score.get("perturbation_available", False)
                if src in ("pagerank_rank", "pathway_member"):
                    avail = net_avail
                else:
                    avail = perturb_avail
                if not avail:
                    cells.append("N/A")
                elif present:
                    cells.append("✓")
                else:
                    cells.append("—")
            cons_cell = f"{cons_label} ({count}/{n})"
            lines.append(f"| {label} | " + " | ".join(cells) + f" | {cons_cell} |")

        lines.append("")
        lines.append(
            "_PageRank hub, Pathway enrichment = RegNetAgents sources (ARACNe/GREmLN). "
            "LINCS, DepMap, SuperEnhancer, DoRothEA, cBioPortal = CASCADE sources. "
            "Independent of mRNA network: LINCS knockdown, DepMap essentiality, SuperEnhancer._"
        )
        lines.append("")

        # Conservation summary
        lines.append("### Conservation Summary")
        lines.append("")
        by_label: dict = {"conserved": [], "enriched": [], "cell_type_specific": [], "absent": []}
        for src, cons in conservation_scores.items():
            by_label.setdefault(cons.get("label", "absent"), []).append(
                _SOURCE_LABELS.get(src, src)
            )

        if by_label.get("conserved"):
            lines.append(f"**Conserved (≥2/3 cell types):** {', '.join(by_label['conserved'])}")
        if by_label.get("enriched"):
            lines.append(f"**Enriched (majority):** {', '.join(by_label['enriched'])}")
        if by_label.get("cell_type_specific"):
            # Find which cell type for each specific source
            specifics = []
            for src, cons in conservation_scores.items():
                if cons.get("label") == "cell_type_specific":
                    for ct in cell_types:
                        if (per_cell_type.get(ct) or {}).get(src, False):
                            specifics.append(f"{_SOURCE_LABELS.get(src, src)} ({ct} only)")
                            break
            lines.append(f"**Cell-type-specific:** {', '.join(specifics)}")
        if by_label.get("absent"):
            lines.append(f"**Absent across all cell types:** {', '.join(by_label['absent'])}")

        lines.append("")

        # Data availability warnings
        unavailable = [
            ct for ct in cell_types
            if not (per_cell_type.get(ct) or {}).get("network_available", True)
            or not (per_cell_type.get(ct) or {}).get("perturbation_available", True)
        ]
        if unavailable:
            lines.append("### Data Availability")
            lines.append("")
            for ct in unavailable:
                scores = per_cell_type.get(ct) or {}
                if scores.get("network_error"):
                    lines.append(f"> ⚠️ **{ct}**: RegNetAgents unavailable — {scores['network_error']}")
                if scores.get("perturbation_error"):
                    lines.append(f"> ⚠️ **{ct}**: CASCADE unavailable — {scores['perturbation_error']}")
            lines.append("")

        lines.extend(self._format_data_gaps(synthesis))

        return lines

    def _format_novelty_report(self, synthesis: dict) -> list[str]:
        gene = synthesis.get("gene", "unknown")
        gene2 = synthesis.get("gene2")
        cancer_context = synthesis.get("cancer_context", "")
        result = synthesis.get("novelty_result") or {}
        errors = synthesis.get("errors", {})

        subject = f"{gene}/{gene2}" if gene2 else gene
        lines: list[str] = [
            f"## PubMed Novelty Assessment: {subject} in {cancer_context}",
            "",
        ]

        if not result:
            lines.append("_PubMed query returned no result._")
            lines.extend(self._format_data_gaps(synthesis))
            return lines

        verdict = result.get("novelty_verdict", "unknown").upper()
        lines += [
            f"**Verdict:** {verdict}",
            "",
            "| Metric | Value |",
            "|--------|-------|",
            f"| PubMed hits | {result.get('pubmed_hits', 0)} |",
            f"| Experimental papers | {result.get('experimental_hits', 0)} |",
            f"| Computational papers | {result.get('computational_hits', 0)} |",
            f"| Most recent year | {result.get('most_recent_year') or 'N/A'} |",
            "",
            f"**Rationale:** {result.get('verdict_rationale', '')}",
            "",
            "_Thresholds: >20 hits = established · 5–20 = emerging · <5 = novel_",
        ]

        lines.extend(self._format_data_gaps(synthesis))

        return lines

    def _format_network_comparison_report(self, synthesis: dict) -> list[str]:
        gene = synthesis.get("gene", "unknown")
        cell_type = synthesis.get("cell_type", "epithelial_cell")
        cancer_type = synthesis.get("cancer_type", "unknown")
        tumor_ctx = synthesis.get("tumor_state_context", f"tcga_{cancer_type}")
        rewiring = synthesis.get("rewiring_classification", "unknown")
        reg_frac = synthesis.get("reg_conserved_fraction", 0.0)
        reg_pop_total = synthesis.get("reg_pop_total", 0)
        reg_tumor_total = synthesis.get("reg_tumor_total", 0)
        conserved_regs = synthesis.get("conserved_regulators") or []
        tumor_only_regs = synthesis.get("tumor_state_only_regulators") or []
        pop_only_regs = synthesis.get("population_averaged_only_regulators") or []
        validated_conserved = synthesis.get("validated_conserved") or []
        validated_tumor_acquired = synthesis.get("validated_tumor_acquired") or []
        tgt_conserved_count = synthesis.get("tgt_conserved_count", 0)
        tgt_conserved_fraction = synthesis.get("tgt_conserved_fraction", 0.0)
        tgt_tumor_only = synthesis.get("tgt_tumor_only") or []
        errors = synthesis.get("errors") or {}
        regnetagents_available = synthesis.get("regnetagents_available", True)
        cascade_available = synthesis.get("cascade_available", True)
        tcga_only_fallback = synthesis.get("tcga_only_fallback")

        lines: list[str] = []
        lines.append(f"## Network Context Comparison: {gene}")
        lines.append(f"**Population-averaged context:** {cell_type} (GREmLN ARACNe)")
        lines.append(f"**Tumor-state context:** {tumor_ctx} (TCGA ARACNe)")
        lines.append("")

        if not regnetagents_available:
            if tcga_only_fallback:
                lines.append(
                    f"> ⚠️ **No GREmLN baseline for {gene}** — this gene is absent from the "
                    f"{cell_type} population-average network, so tumor-vs-baseline rewiring "
                    "cannot be computed. Showing the TCGA-only regulatory neighborhood instead."
                )
                lines.append("")
                fallback_regs = tcga_only_fallback.get("regulators") or []
                fallback_targets = tcga_only_fallback.get("targets") or []
                reg_syms = [r.get("gene") if isinstance(r, dict) else r for r in fallback_regs]
                tgt_syms = [t.get("gene") if isinstance(t, dict) else t for t in fallback_targets]
                lines.append(f"**TCGA {cancer_type.upper()} upstream regulators:** {len(reg_syms)}")
                if reg_syms:
                    lines.append(f"  {', '.join(reg_syms[:20])}" + (" ..." if len(reg_syms) > 20 else ""))
                lines.append(f"**TCGA {cancer_type.upper()} downstream targets:** {len(tgt_syms)}")
                if tgt_syms:
                    lines.append(f"  {', '.join(tgt_syms[:20])}" + (" ..." if len(tgt_syms) > 20 else ""))
                return lines
            lines.append("> ⚠️ **RegNetAgents unavailable** — network comparison could not be completed.")
            if errors:
                for k, v in errors.items():
                    lines.append(f"- {k}: {v}")
            return lines

        # Rewiring summary
        lines.append("### Regulatory Rewiring")
        lines.append("")
        lines.append(f"**Rewiring classification:** {rewiring.upper()}")
        lines.append(
            f"**Conserved regulator fraction:** {reg_frac:.2%} "
            f"({len(conserved_regs)} conserved / {reg_pop_total} GREmLN / {reg_tumor_total} TCGA)"
        )
        rewiring_note = {
            "low":      "Stable regulatory program — core upstream wiring is preserved in the tumor context.",
            "moderate": "Partial rewiring — some regulators shift between the population-average baseline and the tumor context.",
            "high":     "Substantial rewiring — tumor-state regulatory program differs markedly from population-averaged.",
        }.get(rewiring, "")
        if rewiring_note:
            lines.append(f"_{rewiring_note}_")
        lines.append("")

        # Conserved regulators + CASCADE validation
        lines.append("### Conserved Regulators (present in both networks)")
        lines.append("")
        if not conserved_regs:
            lines.append("_No conserved regulators found._")
        else:
            lines.append(f"**{len(conserved_regs)} conserved upstream regulators** — "
                         f"top 3 validated by CASCADE:")
            lines.append("")
            for entry in validated_conserved:
                reg = entry["gene"]
                tier = entry["tier"]
                findings = entry.get("cascade_key_findings") or []
                err = entry.get("cascade_error")
                tier_label = (
                    "**Conserved + CASCADE-validated** ✓" if tier == "conserved_cascade_validated"
                    else "Conserved (no CASCADE experimental support)"
                )
                lines.append(f"#### {reg}  —  {tier_label}")
                if err:
                    lines.append(f"  _CASCADE error: {err}_")
                elif findings:
                    for f in findings[:3]:
                        lines.append(f"  - {f}")
                else:
                    lines.append("  _No CASCADE key findings._")
                lines.append("")
            remaining = [r for r in conserved_regs if r not in {e["gene"] for e in validated_conserved}]
            if remaining:
                lines.append(f"**Additional conserved regulators (not CASCADE-validated):** "
                             f"{', '.join(remaining)}")
                lines.append("")

        # Tumor-state-only regulators
        lines.append("### Tumor-State-Only Regulators (emerging in TCGA, absent from GREmLN)")
        lines.append("")
        was_validated = any(e["tier"] != "tumor_acquired_not_validated" for e in validated_tumor_acquired)
        if not tumor_only_regs:
            lines.append("_None identified._")
        elif not was_validated:
            lines.append(", ".join(tumor_only_regs[:15]))
            if len(tumor_only_regs) > 15:
                lines.append(f"_…and {len(tumor_only_regs) - 15} more_")
            lines.append("")
            lines.append(
                "_Not experimentally validated — call with `validate_tumor_acquired=true` to "
                "check LINCS, super-enhancer, DoRothEA, and DepMap evidence for these regulators._"
            )
        else:
            lines.append(
                f"**{len(tumor_only_regs)} tumor-acquired regulators** — "
                f"first {len(validated_tumor_acquired)} checked against 4 independent CASCADE "
                f"evidence sources (LINCS, super-enhancer, DoRothEA, DepMap):"
            )
            lines.append("")
            _SRC_LABELS = {
                "lincs_knockdown": "LINCS", "super_enhancer": "super-enhancer",
                "dorothea_tf": "DoRothEA TF", "depmap_essential": "DepMap essential",
            }
            for entry in validated_tumor_acquired:
                reg = entry["gene"]
                count = entry["corroboration_count"]
                denom = entry["corroboration_denominator"]
                if entry["tier"] == "tumor_acquired_corroborated":
                    label = f"**corroborated ({count}/{denom})** ✓ — meets the validated ≥2 bar"
                elif entry.get("cascade_error"):
                    label = f"validation error: {entry['cascade_error']}"
                else:
                    label = f"weak evidence ({count}/{denom}) — below the validated ≥2 bar"
                hits = [_SRC_LABELS[k] for k, v in entry.get("sources", {}).items() if v]
                hit_str = f" ({', '.join(hits)})" if hits else ""
                lines.append(f"- **{reg}** — {label}{hit_str}")
            remaining = [r for r in tumor_only_regs if r not in {e["gene"] for e in validated_tumor_acquired}]
            if remaining:
                lines.append("")
                lines.append(f"**Additional tumor-acquired regulators (not checked, beyond the "
                             f"10-candidate cap):** {', '.join(remaining[:15])}"
                             + (f", …and {len(remaining) - 15} more" if len(remaining) > 15 else ""))
            lines.append("")
            lines.append(
                "_A single source can reflect data-availability bias rather than real signal — "
                "only the ≥2 tier is validated as distinguishing real cancer regulators from "
                "background genes. See the Orchestra corroboration paper "
                "(arXiv:2609.05496)._"
            )
        lines.append("")

        # Known cancer-driver status among tumor-acquired regulators (IntOGen-sourced,
        # RegNetAgents >=1.2.6). Separate signal from CASCADE validation above — purely additive.
        driver_annotation_available = synthesis.get("driver_annotation_available", False)
        known_drivers = synthesis.get("tumor_state_only_known_drivers") or []
        driver_roles = synthesis.get("driver_gene_roles") or {}
        tissue_matched_drivers = set(synthesis.get("tumor_state_only_tissue_matched_drivers") or [])
        if tumor_only_regs:
            lines.append("### Known Cancer-Driver Status (tumor-acquired regulators)")
            lines.append("")
            if not driver_annotation_available:
                lines.append(
                    "_Driver annotation unavailable for this call — status below is **unknown**, "
                    "not confirmed absent._"
                )
            elif known_drivers:
                labeled = [
                    f"{g} ({driver_roles.get(g, 'ambiguous')}" +
                    (", tissue-matched)" if g in tissue_matched_drivers else ")")
                    for g in known_drivers
                ]
                lines.append(
                    f"**{len(known_drivers)} of {len(tumor_only_regs)} tumor-acquired regulators "
                    f"are known cancer drivers** (IntOGen): {', '.join(labeled)}"
                )
                if tissue_matched_drivers:
                    lines.append(
                        f"**{len(tissue_matched_drivers)} of those {len(known_drivers)} are "
                        f"tissue-matched** — specifically established as drivers in this cancer "
                        f"type ({cancer_type.upper()}), not just known drivers somewhere. Treat "
                        f"these as the strongest candidates; the remaining known drivers are "
                        f"real drivers, but established in other cancer types only."
                    )
                else:
                    lines.append(
                        f"_None of the known drivers above are specifically established in "
                        f"{cancer_type.upper()} per IntOGen — they're real drivers elsewhere, not "
                        f"yet confirmed in this cancer type._"
                    )
                lines.append(
                    "_A gene not listed here is not a positive-selection driver in IntOGen's "
                    "compendium — this does not confirm it isn't a cancer driver identified by "
                    "other mechanisms (fusion, copy-number, epigenetic silencing). Source: "
                    "Martínez-Jiménez et al. 2020._"
                )
            else:
                lines.append(
                    "_None of the tumor-acquired regulators are known drivers in IntOGen's "
                    "compendium — treat this list as lower-confidence candidates, possibly "
                    "ARACNe network noise, pending other validation. Source: Martínez-Jiménez "
                    "et al. 2020._"
                )
            lines.append("")

        # Population-averaged-only regulators
        lines.append("### Population-Averaged-Only Regulators (lost in tumor context)")
        lines.append("")
        if pop_only_regs:
            lines.append(", ".join(pop_only_regs[:15]))
            if len(pop_only_regs) > 15:
                lines.append(f"_…and {len(pop_only_regs) - 15} more_")
        else:
            lines.append("_None identified._")
        lines.append("")

        # Target overlap summary
        lines.append("### Downstream Target Overlap")
        lines.append("")
        lines.append(
            f"**Conserved targets:** {tgt_conserved_count} ({tgt_conserved_fraction:.2%} of union)"
        )
        if tgt_tumor_only:
            lines.append(
                f"**Tumor-state-only targets (first 10):** {', '.join(tgt_tumor_only[:10])}"
            )
        lines.append("")

        if not cascade_available:
            lines.append(
                "> ⚠️ **CASCADE unavailable** — conserved regulators shown without experimental validation."
            )
            lines.append("")

        lines.extend(self._format_pair_novelty_section(synthesis))

        lines.extend(self._format_data_gaps(synthesis))

        return lines

    def _format_tumor_network_comparison_report(self, synthesis: dict) -> list[str]:
        gene = synthesis.get("gene", "unknown")
        cell_type = synthesis.get("cell_type", "epithelial_cell")
        cancer_types = synthesis.get("cancer_types") or []
        available_cts = synthesis.get("available_cancer_types") or []
        pairwise = synthesis.get("pairwise_overlaps") or []
        convergent_core = synthesis.get("convergent_core") or []
        convergent_core_cascade = synthesis.get("convergent_core_cascade") or []
        divergent_specific = synthesis.get("divergent_specific") or {}
        verdict = synthesis.get("verdict", "unknown")
        mean_jaccard = synthesis.get("mean_jaccard", 0.0)
        gremln_baseline = synthesis.get("gremln_baseline") or {}
        include_gremln = synthesis.get("include_gremln_baseline", True)
        errors = synthesis.get("errors") or {}

        lines: list[str] = []
        lines.append(f"## Cross-Cancer Convergence Analysis: {gene}")
        lines.append(f"**Cancer types:** {', '.join(ct.upper() for ct in cancer_types)}")
        lines.append(f"**GREmLN baseline cell type:** {cell_type}")
        lines.append("")

        if not available_cts:
            lines.append("> ⚠️ **No valid data returned** — all cancer type queries failed.")
            if errors:
                for k, v in errors.items():
                    lines.append(f"- {k}: {v}")
            return lines

        failed = [ct for ct in cancer_types if ct not in available_cts]
        if failed:
            lines.append(
                f"> ⚠️ **Partial data:** {', '.join(ct.upper() for ct in failed)} query failed — "
                "comparison covers remaining cancer types only."
            )
            lines.append("")

        # Pairwise overlap table
        lines.append("### Pairwise Regulator Overlap (Tumor-vs-Tumor)")
        lines.append("")
        lines.append(
            "| Cancer A | Cancer B | TCGA regs A | TCGA regs B | "
            "Shared regulators (n) | Shared tumor-acquired targets (n) | Jaccard % |"
        )
        lines.append(
            "|----------|----------|-------------|-------------|"
            "----------------------|-----------------------------------|-----------|"
        )
        for p in pairwise:
            jaccard_pct = f"{p['jaccard_regulators'] * 100:.1f}%"
            lines.append(
                f"| {p['cancer_a'].upper()} | {p['cancer_b'].upper()} | "
                f"{p['total_a']} | {p['total_b']} | "
                f"{p['shared_regulators_count']} | "
                f"{p['shared_tumor_targets_count']} | "
                f"{jaccard_pct} |"
            )
        lines.append("")
        lines.append(
            f"_Mean pairwise regulator Jaccard: {mean_jaccard * 100:.1f}%. "
            "TCGA regs = full tumor regulator set (GREmLN-conserved + tumor-acquired). "
            "Shared tumor-acquired targets = tumor-state-only targets; "
            "GREmLN-baseline targets excluded from target overlap count._"
        )
        lines.append("")

        # Convergent core
        lines.append("### Convergent Core (present in ALL tested cancer types)")
        lines.append("")
        if convergent_core:
            lines.append(
                f"**{len(convergent_core)} convergent core regulators** "
                f"(all {len(available_cts)} cancer types):"
            )
            lines.append("")
            lines.append(
                "| Regulator | CASCADE-validated | Known driver (IntOGen) | "
                "Tissue-matched in | Key evidence |"
            )
            lines.append(
                "|-----------|-------------------|-------------------------|"
                "--------------------|--------------|"
            )
            for entry in convergent_core_cascade:
                reg = entry["gene"]
                casc_label = "✓ YES" if entry["tier"] == "cascade_validated" else "No"
                findings = entry.get("cascade_key_findings") or []
                evidence_note = findings[0][:60] if findings else "—"
                err = entry.get("cascade_error")
                if err:
                    evidence_note = f"CASCADE error: {err[:40]}"
                driver_label = (
                    f"✓ {entry['driver_role']}" if entry.get("is_known_driver")
                    else "No"
                )
                tissue_matched_cts = entry.get("tissue_matched_cancer_types") or []
                tissue_label = (
                    ", ".join(ct.upper() for ct in tissue_matched_cts) if tissue_matched_cts
                    else "None"
                )
                lines.append(
                    f"| {reg} | {casc_label} | {driver_label} | {tissue_label} | {evidence_note} |"
                )
            lines.append("")
            if not synthesis.get("driver_annotation_available", False):
                lines.append(
                    "_Driver annotation unavailable for this call — \"No\"/\"None\" above means "
                    "**unknown**, not confirmed absent._"
                )
                lines.append("")
            else:
                lines.append(
                    "_Driver source: Martínez-Jiménez et al. 2020 (IntOGen). \"No\" means not a "
                    "positive-selection driver in IntOGen's compendium — not a confirmation the "
                    "gene isn't a cancer driver by other mechanisms. \"Tissue-matched in\" lists "
                    "which of the tested cancer types IntOGen independently confirms as a driver "
                    "context for this regulator — a regulator convergent across all tested types "
                    "**and** tissue-matched in those same types is corroborated by two independent "
                    "methods (ARACNe network rewiring and IntOGen's mutational driver calling), "
                    "not just one._"
                )
                lines.append("")
            # Full findings for CASCADE-validated entries
            for entry in convergent_core_cascade:
                if entry["tier"] == "cascade_validated" and entry.get("cascade_key_findings"):
                    lines.append(f"**{entry['gene']}** (CASCADE-validated):")
                    for f in entry["cascade_key_findings"]:
                        lines.append(f"  - {f}")
                    lines.append("")
            lines.append(
                "_Convergent core regulators without CASCADE experimental support are "
                "computationally derived — prioritize cascade-validated entries for follow-up._"
            )
        else:
            lines.append(
                "_No convergent core identified — no regulator is shared across ALL tested cancer types._"
            )
        lines.append("")

        # Divergent/specific table
        lines.append("### Cancer-Specific Regulators (unique to one cancer type)")
        lines.append("")
        has_divergent = any(regs for regs in divergent_specific.values())
        if has_divergent:
            for ct in sorted(divergent_specific.keys()):
                regs = divergent_specific[ct]
                if regs:
                    display = ", ".join(regs[:15])
                    extra = f" _…and {len(regs) - 15} more_" if len(regs) > 15 else ""
                    lines.append(f"**{ct.upper()}** ({len(regs)} unique): {display}{extra}")
            lines.append("")
        else:
            lines.append("_No cancer-type-specific regulators — all regulators are shared._")
            lines.append("")

        # Verdict
        lines.append("### Cross-Cancer Pattern Verdict")
        lines.append("")
        verdict_labels = {
            "convergent": (
                f"**CONVERGENT** — {gene}'s tumor-state regulatory program is substantially "
                "shared across cancer types. Convergent core regulators are the "
                "highest-priority candidates for cross-cancer translation."
            ),
            "divergent": (
                f"**DIVERGENT** — {gene}'s tumor-state regulatory wiring differs substantially "
                "across cancer types. Cancer-type-specific regulators dominate; "
                "cross-cancer transfer of findings requires caution."
            ),
            "mixed": (
                f"**MIXED** — {gene}'s tumor-state rewiring is partially convergent. "
                "A subset of regulators is shared; type-specific programs are substantial."
            ),
            "insufficient_data": "**INSUFFICIENT DATA** — Fewer than 2 cancer types returned valid results.",
        }
        lines.append(verdict_labels.get(verdict, f"**{verdict.upper()}**"))
        lines.append("")
        lines.append(
            "_Verdict thresholds: convergent = mean Jaccard ≥ 0.40 AND non-empty core; "
            "divergent = mean Jaccard < 0.15 OR empty core; mixed = otherwise._"
        )
        lines.append("")

        # GREmLN baseline
        if include_gremln and gremln_baseline:
            lines.append("### GREmLN Baseline (each cancer type vs. the population-average baseline network)")
            lines.append("")
            lines.append(
                "| Cancer type | Rewiring vs GREmLN | Conserved fraction | "
                "GREmLN regs | TCGA regs |"
            )
            lines.append(
                "|-------------|--------------------|--------------------|"
                "-------------|-----------|"
            )
            for ct in sorted(gremln_baseline.keys()):
                base = gremln_baseline[ct]
                lines.append(
                    f"| {ct.upper()} | {base['rewiring_classification'].upper()} | "
                    f"{base['conserved_fraction']:.2%} | "
                    f"{base['pop_total']} | "
                    f"{base['tumor_total']} |"
                )
            lines.append("")
            lines.append(
                "_GREmLN baseline: each cancer type compared individually to population-averaged "
                "the GREmLN population-average baseline network (not a matched-normal control). High GREmLN rewiring + high pairwise tumor-vs-tumor overlap "
                "indicates convergent oncogenic rewiring rather than baseline variation._"
            )
            lines.append("")

        lines.append(
            "_All findings are computationally derived and require wet-lab validation. "
            "Convergent regulators are higher-priority cross-cancer candidates but not "
            "confirmed causal drivers._"
        )

        lines.extend(self._format_pair_novelty_section(synthesis))

        return lines

    # ------------------------------------------------------------------
    # LLM synthesis
    # ------------------------------------------------------------------

    @staticmethod
    def _format_network_context(ctx) -> list[str]:
        """Readable lines for the RegNetAgents network-context block.

        Previously the report printed ``str(ctx)[:600]``, i.e. a raw Python dict cut off mid-sentence.
        Anything that is not a dict falls back to that old behaviour.
        """
        if not isinstance(ctx, dict):
            return [str(ctx)[:600]]
        lines: list[str] = []
        info = ctx.get("gene_info") if isinstance(ctx.get("gene_info"), dict) else {}
        name = info.get("gene_name") or ctx.get("gene")
        head = [str(v) for v in (name, ctx.get("ensembl_id"), ctx.get("cell_type")) if v]
        if head:
            lines.append("- " + " | ".join(head))
        function = info.get("function")
        if function:
            text = " ".join(str(function).split())
            if len(text) > 300:
                cut = text[:300].rsplit(" ", 1)[0]
                text = cut.rstrip(".,;:") + "..."
            lines.append(f"- Function: {text}")
        shown = {"gene", "ensembl_id", "cell_type", "gene_info"}
        extra = 0
        for key, value in ctx.items():
            if key in shown or extra >= 8:
                continue
            if isinstance(value, (int, float)) or (isinstance(value, str) and len(value) <= 80):
                lines.append(f"- {key}: {value}")
            elif isinstance(value, (list, tuple, set)):
                lines.append(f"- {key}: {len(value)} items")
            elif isinstance(value, dict):
                lines.append(f"- {key}: {len(value)} fields")
            else:
                continue
            extra += 1
        return lines or [str(ctx)[:600]]

    def _format_data_gaps(self, synthesis: dict) -> list[str]:
        """Return a Data Gaps section for any missing or failed evidence sources.

        Surfaces both explicit tool call failures (errors dict) and silent empty
        results from external API sources — so Claude Desktop cannot silently fill
        gaps from prior context.
        """
        errors = synthesis.get("errors") or {}
        evidence_table = synthesis.get("evidence_table") or []
        cascade_available = synthesis.get("cascade_available", True)

        gaps = []

        for k, v in errors.items():
            gaps.append(f"**{k}**: {v}")

        # Detect silent empty results from external CASCADE sources.
        # Only fires when CASCADE ran (cascade_available=True) but the source
        # returned nothing for every candidate — most likely an SSL/network failure.
        if cascade_available and evidence_table:
            ranked_drivers = synthesis.get("ranked_drivers") or []
            cbio_data_present = any(
                d.get("cbioportal_summary") is not None for d in ranked_drivers
            )
            if all(not row.get("cbio_expression", False) for row in evidence_table):
                if not cbio_data_present:
                    gaps.append(
                        "**cBioPortal (TCGA primary tumor expression)**: no data returned "
                        "for any candidate — verify SSL/network connectivity to cbioportal.org "
                        "(set CASCADE_SSL_NO_VERIFY=1 if behind a corporate proxy)"
                    )
                # else: data was fetched but genes are not pan-cancer overexpressed —
                # already shown per-driver as "near baseline"; not a connectivity failure

        if not gaps:
            return []

        lines = [
            "",
            "### Data Gaps",
            "_The following evidence sources returned no data. "
            "Do not cite these sources in downstream analysis._",
        ]
        for g in gaps:
            lines.append(f"- {g}")
        return lines

    def _format_validation_report(self, synthesis: dict) -> list[str]:
        gene = synthesis.get("gene", "unknown")
        cell_type = synthesis.get("cell_type", "unknown")
        cancer_type = synthesis.get("cancer_type")
        network_label = f"TCGA {cancer_type.upper()}" if cancer_type else f"GREmLN {cell_type}"
        candidates = synthesis.get("validated_targets") or []
        evidence_table = synthesis.get("evidence_table") or []
        errors = synthesis.get("errors", {})
        regnetagents_available = synthesis.get("regnetagents_available", True)
        cascade_available = synthesis.get("cascade_available", True)

        lines = [
            f"## Orchestra Therapeutic Target Validation: {gene} in {cell_type}",
            f"**Network:** {network_label}",
            f"**Routing:** therapeutic_validation",
            f"**Candidates evaluated:** {len(candidates)}",
            "",
        ]

        if not regnetagents_available:
            lines.append("> ⚠️ **RegNetAgents unavailable** — PageRank and pathway evidence missing; showing CASCADE-only results.")
            lines.append("")
        if not cascade_available:
            lines.append("> ⚠️ **CASCADE unavailable** — experimental validation missing; showing RegNetAgents-only results.")
            lines.append("")

        if not candidates:
            lines.append("No therapeutic target candidates identified.")
            lines.extend(self._format_pair_novelty_section(synthesis))
            lines.extend(self._format_data_gaps(synthesis))
            return lines

        # Corroboration table: structured 7-source evidence summary
        if evidence_table:
            lines.append("### Evidence Corroboration Table")
            lines.append("")
            lines.append(
                "| Candidate | PageRank | Pathway | LINCS | DepMap | SuperEnhancer"
                " | DoRothEA | cBioPortal | Score |"
            )
            lines.append("|---|---|---|---|---|---|---|---|---|")
            for row in evidence_table:
                def flag(v: bool) -> str:
                    return "✓" if v else "-"
                lines.append(
                    f"| {row['gene']} "
                    f"| {flag(row['pagerank_rank'])} "
                    f"| {flag(row['pathway_member'])} "
                    f"| {flag(row['lincs_knockdown'])} "
                    f"| {flag(row['depmap_essentiality'])} "
                    f"| {flag(row['super_enhancer'])} "
                    f"| {flag(row['dorothea_tier'])} "
                    f"| {flag(row['cbio_expression'])} "
                    f"| **{row['corroboration_count']}/{row['corroboration_denominator']}** |"
                )
            lines.append("")
            lines.append(
                "_PageRank, Pathway = RegNetAgents sources (ARACNe/GREmLN mRNA network). "
                "LINCS, DepMap, SuperEnhancer, DoRothEA, cBioPortal = CASCADE sources. "
                "Methodologically independent of mRNA network: LINCS knockdown, DepMap CRISPR, SuperEnhancer. "
                "Partially shared biological priors with mRNA network: STRING PPI, DoRothEA, cBioPortal._"
            )
            lines.append("")

        # Detailed per-candidate breakdown
        for i, c in enumerate(candidates, 1):
            name = c.get("gene", "unknown")
            source = c.get("source", "unknown")
            lines.append(f"### Candidate {i}: {name}")

            if source == "regnetagents_pagerank":
                lines.append(
                    f"**Source:** RegNetAgents PageRank  |  "
                    f"pagerank={c.get('pagerank', 0):.4f}  |  "
                    f"downstream_targets={c.get('downstream_targets', 0)}"
                )
            elif source == "cascade_drug_discovery":
                lines.append(
                    f"**Source:** CASCADE drug discovery  |  "
                    f"priority={c.get('priority', '')}  |  "
                    f"reason: {c.get('reason', '')}"
                )
            else:
                lines.append(f"**Source:** {source}")

            findings = c.get("key_findings") or []
            if findings:
                lines.append("**CASCADE perturbation evidence:**")
                for f in findings:
                    lines.append(f"  - {f}")
            elif "cascade_error" in c:
                lines.append(f"**CASCADE validation error:** {c['cascade_error']}")
            else:
                lines.append("**CASCADE validation:** not run (candidate beyond top 3)")

            downstream = c.get("multi_source_genes") or []
            if downstream:
                lines.append(f"**Top downstream genes (CASCADE):** {', '.join(downstream[:8])}")

            lines.append("")

        discordance_flags = synthesis.get("discordance_flags", [])
        if discordance_flags:
            lines.append("### Notable Discordances")
            for flag in discordance_flags:
                lines.append(f"- **{flag['description']}**")
            lines.append("")

        lines.extend(self._format_pair_novelty_section(synthesis))

        lines.extend(self._format_data_gaps(synthesis))

        return lines

    async def _call_llm_synthesis(self, synthesis: dict) -> str:
        routing = synthesis.get("routing", "effector")
        if routing == "tf":
            return await self._call_llm_tf_synthesis(synthesis)
        if routing == "validation":
            return await self._call_llm_validation_synthesis(synthesis)
        if routing == "signature":
            return await self._call_llm_signature_synthesis(synthesis)
        return await self._call_llm_effector_synthesis(synthesis)

    async def _call_llm_tf_synthesis(self, synthesis: dict) -> str:
        gene = synthesis.get("gene", "unknown")
        cell_type = synthesis.get("cell_type", "unknown")
        gene_role = synthesis.get("gene_role", "transcription_factor")
        key_findings = synthesis.get("cascade_key_findings", [])
        cross_system_hits = synthesis.get("cross_system_hits", [])[:5]
        corroborated = synthesis.get("corroborated_targets", [])[:5]

        cross_str = (
            "\n".join(
                f"- {g['symbol']}: CASCADE {g['source_count']} sources + RegNetAgents target"
                for g in cross_system_hits
            )
            if cross_system_hits
            else "No cross-system overlap detected."
        )

        prompt = (
            f"Gene: {gene} ({gene_role}) in {cell_type}\n\n"
            "CASCADE key findings:\n"
            + "\n".join(f"- {f}" for f in key_findings)
            + "\n\nCross-system corroborated targets (in both network topology and experimental data):\n"
            + cross_str
            + "\n\nTop CASCADE-only corroborated genes:\n"
            + "\n".join(f"- {g['symbol']}: {g['source_count']} sources" for g in corroborated)
            + f"\n\nWrite a concise 2-3 sentence biological interpretation of {gene}'s "
            f"regulatory role and what the cross-system evidence tells us about its "
            "downstream targets and therapeutic relevance. "
            "Be specific about pathways and what the cross-system agreement implies."
        )
        system_prompt = (
            "You are Orchestra, a bioinformatics analysis system. "
            "Narrate structured evidence concisely. Do not speculate beyond the data provided."
        )
        return await self._call_llm(prompt, system_prompt)

    async def _call_llm_validation_synthesis(self, synthesis: dict) -> str:
        gene = synthesis.get("gene", "unknown")
        cell_type = synthesis.get("cell_type", "unknown")
        candidates = synthesis.get("validated_targets") or []

        candidate_lines = []
        for c in candidates[:5]:
            name = c.get("gene", "unknown")
            source = c.get("source", "")
            findings = c.get("key_findings") or []
            findings_str = "; ".join(findings[:2]) if findings else "not validated"
            candidate_lines.append(f"- {name} [{source}]: {findings_str}")

        prompt = (
            f"Therapeutic target analysis for {gene} in {cell_type}.\n\n"
            "Candidate therapeutic targets identified:\n"
            + "\n".join(candidate_lines)
            + f"\n\nWrite a concise 2-3 sentence summary of the top therapeutic targets "
            f"for inhibiting {gene}, which candidates have the strongest evidence, "
            "and what the CASCADE perturbation data says about each. "
            "Be specific about evidence sources and therapeutic relevance."
        )
        system_prompt = (
            "You are Orchestra, a bioinformatics analysis system. "
            "Narrate structured evidence concisely. Do not speculate beyond the data provided."
        )
        return await self._call_llm(prompt, system_prompt)

    async def _call_llm_signature_synthesis(self, synthesis: dict) -> str:
        cell_type = synthesis.get("cell_type", "unknown")
        signature_size = synthesis.get("signature_size", 0)
        genes_found = synthesis.get("genes_found_in_network", 0)
        ranked_drivers = synthesis.get("ranked_drivers") or []

        driver_lines = []
        for d in ranked_drivers[:5]:
            findings_str = "; ".join((d.get("cascade_key_findings") or [])[:2]) or "no CASCADE data"
            driver_lines.append(
                f"- {d['gene']}: {d['coverage_pct']}% coverage "
                f"({d['overlap_count']} genes), enrichment={d['enrichment_score']:.2f}, "
                f"corroboration={d['corroboration_count']}/7, CASCADE: {findings_str}"
            )

        prompt = (
            f"Gene signature driver analysis in {cell_type}.\n"
            f"Signature: {signature_size} genes ({genes_found} found in network).\n\n"
            "Top TF drivers (ranked by signature coverage + cross-system corroboration):\n"
            + "\n".join(driver_lines)
            + "\n\nWrite a concise 2-3 sentence biological interpretation identifying "
            "which transcription factors most likely drive this gene signature, "
            "which have the strongest cross-system evidence (both network enrichment "
            "and CASCADE experimental support), and what this suggests about the "
            "regulatory mechanism. Be specific."
        )
        system_prompt = (
            "You are Orchestra, a bioinformatics analysis system. "
            "Narrate structured evidence concisely. Do not speculate beyond the data provided."
        )
        return await self._call_llm(prompt, system_prompt)

    async def _call_llm_effector_synthesis(self, synthesis: dict) -> str:
        gene = synthesis.get("gene", "unknown")
        cell_type = synthesis.get("cell_type", "unknown")
        tf_partner = synthesis.get("tf_partner", "unknown")
        key_findings = synthesis.get("cascade_key_findings", [])
        corroborated = synthesis.get("corroborated_targets", [])[:5]

        prompt = (
            f"Gene queried: {gene} in {cell_type}\n"
            f"Analysis: effector/scaffold — TF partner: {tf_partner}\n\n"
            "CASCADE key findings:\n"
            + "\n".join(f"- {f}" for f in key_findings)
            + "\n\nTop corroborated downstream genes:\n"
            + "\n".join(f"- {g['symbol']}: {g['source_count']} sources" for g in corroborated)
            + f"\n\nWrite a concise 2-3 sentence biological interpretation of how {gene} "
            f"acts through {tf_partner} and what the downstream effects mean. "
            "Be specific about pathways and therapeutic relevance."
        )
        system_prompt = (
            "You are Orchestra, a bioinformatics analysis system. "
            "Narrate structured evidence concisely. Do not speculate beyond the data provided."
        )
        return await self._call_llm(prompt, system_prompt)

    # ------------------------------------------------------------------
    # Entry point
    # ------------------------------------------------------------------

    async def run_analysis(
        self,
        gene: str,
        cell_type: str,
        analysis_type: str = "causal_chain",
        analysis_depth: str = "comprehensive",
        gene_signature: Optional[list] = None,
        cell_types: Optional[list] = None,
        cancer_type: Optional[str] = None,
        cancer_context: Optional[str] = None,
        gene2: Optional[str] = None,
        cancer_contexts: Optional[list] = None,
        cancer_types: Optional[list] = None,
        include_gremln_baseline: Optional[bool] = None,
        validate_tumor_acquired: Optional[bool] = None,
        rank_tumor_acquired: Optional[bool] = None,
        progress: Optional[Callable] = None,
    ) -> dict:
        """Run a full Orchestra analysis. Opens MCP client connections for the duration."""
        token = _progress_cb.set(progress)
        initial_state = OrchestraState(
            gene=gene,
            cell_type=cell_type,
            analysis_type=analysis_type,
            analysis_depth=analysis_depth,
            gene_role=None,
            ensembl_id=None,
            tf_partner=None,
            network_analysis=None,
            network_stats=None,
            network_targets=None,
            pathway_enrichment=None,
            domain_insights=None,
            perturbation_result=None,
            ppi_interactions=None,
            lincs_effects=None,
            depmap_essentiality=None,
            validated_targets=None,
            causal_chain=None,
            gene_signature=gene_signature,
            master_regulators=None,
            cell_types=cell_types,
            comparison_results=None,
            cancer_type=cancer_type,
            network_comparison=None,
            network_comparison_tcga_fallback=None,
            validate_tumor_acquired=validate_tumor_acquired,
            rank_tumor_acquired=rank_tumor_acquired,
            cancer_types=cancer_types,
            include_gremln_baseline=include_gremln_baseline,
            tumor_network_results=None,
            cancer_context=cancer_context,
            gene2=gene2,
            cancer_contexts=cancer_contexts,
            cross_context_novelty=None,
            driver_annotation_available=None,
            novelty_result=None,
            edge_novelty_results=None,
            synthesis=None,
            completed_steps=[],
            errors={},
            final_report=None,
        )

        try:
            if self._persistent_cascade is not None and self._persistent_regnetagents is not None:
                self._cascade = self._persistent_cascade
                self._regnetagents = self._persistent_regnetagents
                try:
                    result = await self.graph.ainvoke(initial_state)
                finally:
                    self._cascade = None
                    self._regnetagents = None
            else:
                # Persistent connections not ready yet (cold start: RegNetAgents loads ~90s).
                # Waiting here would push total time past Claude Desktop's ~120s timeout.
                # Fail fast with a clear retry message; the background task keeps loading.
                if self._persistent_expected and not self._persistent_ready.is_set():
                    result = {
                        **initial_state,
                        "final_report": (
                            "Orchestra is warming up: loading network data and initializing "
                            "analysis modules (~2 minutes on first use). Please retry in 2 minutes."
                        ),
                    }
                else:
                    # Either no host expects persistent connections (direct Python use), or the
                    # event is set but connections are None (_init_persistent failed).
                    # Both fall back to per-call connections.
                    async with make_cascade_client() as cascade, make_regnetagents_client() as regnetagents:
                        self._cascade = cascade
                        self._regnetagents = regnetagents
                        try:
                            result = await self.graph.ainvoke(initial_state)
                        finally:
                            self._cascade = None
                            self._regnetagents = None
        finally:
            _progress_cb.reset(token)

        return result
