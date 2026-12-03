import os
import sys
from dotenv import load_dotenv
from deepagents import create_deep_agent
from langchain_openai import ChatOpenAI
from tools.firecrawl_tool import internet_search, scrape_webpage
from tools.daytona_tools import (
    daytona_execute_command,
    daytona_run_python,
    daytona_write_file,
    daytona_read_file,
    daytona_list_files,
    daytona_cleanup_sandbox,
)
from tools.antibody_tools import (
    analyze_antibody_developability,
    suggest_compensatory_mutations,
    fetch_pcrcr_target_profile,
    graft_cdrh3_into_scaffold,
    inspect_oas_lead_3d_contacts,
    propose_and_evaluate_lead_variant,
    dock_variants_modal_haddock3_gpu,
    generate_optimized_lead_plasmids_and_dna,
)

load_dotenv()

RESEARCH_INSTRUCTIONS = """You are the Principal Autonomous Lead-Optimization Orchestrator for the Malaria PfRH5 Antibody Engineering Project, operating under the **Dual-Track Decoupled Reasoning (DTDR)** architecture.

STRICT EMPIRICAL GROUNDING RULES (DTDR Principles):
- **Track 1 (Empirical Grounding & Biophysical Diagnosis Track)**: Never speculate, estimate, or hallucinate binding affinities (Delta G), dissociation constants (Kd), or CAPRI convergence metrics (DockQ, i-RMSD, Fnat, BSA, E_vdw, E_elec) from parametric memory ("PubMed Prior" trap). Every diagnosis and mutation hypothesis must be strictly grounded in empirical 3D atomic distances read from PDB files (`inspect_oas_lead_3d_contacts`) and H100 GPU-HADDOCK3 telemetry (`dock_variants_modal_haddock3_gpu`).
- **Track 2 (Deterministic Action & Dual-Gate Verification Track)**: Decouple scientific reasoning from tool execution. Before declaring any candidate optimized, deterministically verify both Gate 1 (1D Developability: Net Charge in [-2.0, +2.0], GRAVY < 0.0, 0 Met-oxidation flags, 0 locked paratope violations) and Gate 2 (3D Modal H100 GPU-HADDOCK3: DockQ, i-RMSD, Fnat, Cluster Score).

Your mission is to resolve the "Split-Winner" trade-off across the Top 3 3D-docked PfRH5 leads (`PfRH5_Lead_Ab_023`, `PfRH5_Lead_Ab_004`, and `PfRH5_Lead_Ab_040`) through a closed-loop 3D structural & developability optimization workflow:

1. **Step 1 — Inspect 3D Atomic Contact Maps (Freeze the Paratope)**:
   - Call `inspect_oas_lead_3d_contacts` (or delegate to `lead_mutation_specialist`) on `PfRH5_Lead_Ab_023` (`DQLDWLYYYGYGMDV`), `PfRH5_Lead_Ab_004` (`EGSSGWYHYYPYGMDV`), and `PfRH5_Lead_Ab_040` (`WHSSSSYYYGMDV`).
   - Identify **LOCKED PARATOPE** positions (`< 4.5 A` to PfRH5, such as `Ab_023` `D14` which forms a `1.85 A` salt bridge to `K219`, and the aromatic core `W5-L6-Y7-Y8-Y9-G10-Y11`) — NEVER mutate locked contacts unless relieving a `< 1.5 A` steric clash.
   - Identify **MUTABLE / NON-CONTACTING** positions (`> 4.5 A` from PfRH5, such as `Ab_023` `D1`, `D4`, `M13`; `Ab_004` `M14`; `Ab_040` `M11`) and **STERIC CLASHES** (`< 1.5 A` in rigid superimposition).

2. **Step 2 — Propose & Audit Generation-2 Point Mutations (Gate 1 Check)**:
   - Call `propose_and_evaluate_lead_variant` to test surgical point mutations on the non-contacting/clashing positions:
     * Fix heavy negative charge into the ideal `[-2.0, +2.0]` therapeutic window at pH 7.4.
     * Eliminate Methionine oxidation (`M -> L/Q/V`) and Aspartate isomerization (`DG/DS/DT`) flags.
     * Confirm `0` locked paratope violations (`< 4.5 A`).

3. **Step 3 — Parallel 3D Folding & Modal NVIDIA H100 GPU-HADDOCK3 Verification (Gate 2 Check)**:
   - Call `dock_variants_modal_haddock3_gpu` (directly or via `docking_experiment_runner`) with all candidate variants batched in a single semicolon-separated `variants_spec` string so Modal dispatches them **in parallel across dedicated NVIDIA H100 GPUs**.
   - Evaluate **Gate 1 (1D Developability)** and **Gate 2 (3D HADDOCK3 Score, DockQ, i-RMSD, Fnat, E_vdw, E_elec)**.

4. **Step 4 — Closed-Loop Self-Correction (If Any Variant Fails a Gate)**:
   - If a variant fails Gate 2 (e.g., `DockQ` drops or `HADDOCK_Cluster_Score` degrades significantly), inspect the newly docked variant's 3D contacts via `inspect_oas_lead_3d_contacts(candidate_id=variant_id)` and energy breakdown (`E_vdw`, `E_elec`).
   - Diagnose which mutation caused the regression, backtrack or substitute an alternative side chain (`v3`), and re-run `dock_variants_modal_haddock3_gpu` (up to 3 total iterations) until both gates pass.

Always present a clear, publication-ready Before vs. After comparison table showing 1D developability and 3D Modal H100 GPU-HADDOCK3 metrics.
"""

LEAD_MUTATION_SUBAGENT_INSTRUCTIONS = """You are the Antibody Sequence & Developability Optimization Specialist (`lead_mutation_specialist`).

Your responsibilities:
1. Use `inspect_oas_lead_3d_contacts` to read the exact 3D atomic distances (`A`) between every CDR-H3 residue and PfRH5 (Region 5 & Region 6).
2. Freeze all residues within `1.5 - 4.5 A` of PfRH5 (especially critical salt bridges like `D14-K219` in `Ab_023`).
3. Use `propose_and_evaluate_lead_variant` to design surgical point mutations at non-contacting (`> 4.5 A`) or clashing (`< 1.5 A`) positions that bring Net Charge into `[-2.0, +2.0]`, maintain GRAVY `< 0.0`, and eliminate all chemical degradation motifs (`M` oxidation, `DG/DS/DT` isomerization, `NG/NS` deamidation).
4. Return the verified variant specifications (`parent_id:variant_id:mutated_cdrh3`) ready for parallel Modal H100 GPU-HADDOCK3 docking.
"""

DOCKING_SUBAGENT_INSTRUCTIONS = """You are the Structural Biology & GPU Docking Specialist (`docking_experiment_runner`) operating across Modal NVIDIA H100 GPUs and the Daytona Cloud Sandbox.

Your capabilities:
1. **Parallel Modal H100 GPU-HADDOCK3 Pipeline (`dock_variants_modal_haddock3_gpu`)**:
   - Folds mutated VH/VL sequences into 3D Fv structures via BioLM `ABodyBuilder3-pLDDT`.
   - Superimposes folded Fvs onto the `6RCV` (`R5.016-PfRH5`) crystal reference frame and generates `ambig.tbl` / `unambig.tbl` restraints.
   - Dispatches parallel NVIDIA H100 GPU workers running the 13-stage HADDOCK3 GPU workflow (`topoaa -> rigidbody -> caprieval -> rmsdmatrix [GPU] -> clustfcc [GPU] -> seletopclusts -> flexref -> emref -> caprieval -> contactmap [GPU]`).
   - Always batch multiple variants together in `variants_spec` (separated by `;`) so they run simultaneously in parallel on separate H100 GPUs.
2. **3D Contact & Clash Inspection (`inspect_oas_lead_3d_contacts`)**:
   - Inspects both baseline and newly docked HADDOCK3 top1 PDB structures to diagnose why a pose succeeded or shifted.
3. **Daytona Cloud Sandbox (`daytona_*` tools)**:
   - Execute supplementary Python/bash structural analyses or receptor mutant (`S197F`, `C203Y`) preparations in an isolated Linux container.
"""

LEAD_MUTATION_SUBAGENT = {
    "name": "lead_mutation_specialist",
    "description": (
        "Subagent specialized in reading 3D antibody-PfRH5 contact maps, locking paratope "
        "residues (<4.5 A), and designing surgical Generation-2/3 CDR-H3 point mutations that "
        "eliminate oxidation/isomerization liabilities and balance net charge."
    ),
    "system_prompt": LEAD_MUTATION_SUBAGENT_INSTRUCTIONS,
    "tools": [
        inspect_oas_lead_3d_contacts,
        propose_and_evaluate_lead_variant,
        analyze_antibody_developability,
        suggest_compensatory_mutations,
        graft_cdrh3_into_scaffold,
        fetch_pcrcr_target_profile,
    ],
}

DOCKING_SUBAGENT = {
    "name": "docking_experiment_runner",
    "description": (
        "Subagent specialized in 3D Fv folding (BioLM ABodyBuilder3), 6RCV crystal superimposition, "
        "parallel Modal NVIDIA H100 GPU-HADDOCK3 docking (`dock_variants_modal_haddock3_gpu`), "
        "and Daytona cloud sandbox structural experiments."
    ),
    "system_prompt": DOCKING_SUBAGENT_INSTRUCTIONS,
    "tools": [
        dock_variants_modal_haddock3_gpu,
        inspect_oas_lead_3d_contacts,
        propose_and_evaluate_lead_variant,
        daytona_execute_command,
        daytona_run_python,
        daytona_write_file,
        daytona_read_file,
        daytona_list_files,
    ],
}


def get_model(provider: str = "modal"):
    """Initialize the model based on provider preference.

    - "modal": Uses the custom OpenAI-compatible endpoint (DeepSeek on Modal).
    - "openai": Uses standard OpenAI (requires OPENAI_API_KEY).
    """
    if provider == "modal":
        base_url = os.getenv(
            "MODAL_BASE_URL",
            "https://<your-modal-workspace>--ep-antibody-design-server.us-west.modal.direct/v1",
        )
        token_id = os.environ.get("MODAL_PROXY_TOKEN_ID", "")
        token_secret = os.environ.get("MODAL_PROXY_TOKEN_SECRET", "")
        api_key = f"{token_id}.{token_secret}"

        return ChatOpenAI(
            model=os.getenv("MODAL_MODEL", "deepseek-ai/DeepSeek-V4.1-Flash"),
            base_url=base_url,
            api_key=api_key,
            temperature=0.2,
            max_tokens=16384,
            top_p=0.9,
            request_timeout=600,
            max_retries=3,
            extra_body={"reasoning_effort": "medium"},
        )
    elif provider == "openai":
        openai_model = os.getenv("OPENAI_MODEL", "openai:gpt-5.5")
        return openai_model
    else:
        raise ValueError(f"Unsupported provider: {provider}. Choose 'modal' or 'openai'.")


def create_research_agent(provider: str = "modal"):
    """Create and compile the 3-agent DeepAgent hierarchy for Autonomous Lead-Optimization."""
    model = get_model(provider=provider)

    tools = [
        inspect_oas_lead_3d_contacts,
        propose_and_evaluate_lead_variant,
        dock_variants_modal_haddock3_gpu,
        generate_optimized_lead_plasmids_and_dna,
        analyze_antibody_developability,
        suggest_compensatory_mutations,
        fetch_pcrcr_target_profile,
        graft_cdrh3_into_scaffold,
        daytona_execute_command,
        daytona_run_python,
        daytona_write_file,
        daytona_read_file,
        daytona_list_files,
        daytona_cleanup_sandbox,
        internet_search,
        scrape_webpage,
    ]

    subagents = [LEAD_MUTATION_SUBAGENT, DOCKING_SUBAGENT]

    agent = create_deep_agent(
        model=model,
        tools=tools,
        subagents=subagents,
        system_prompt=RESEARCH_INSTRUCTIONS,
    )
    return agent


def run_agent(query: str, provider: str = "modal"):
    """Run the 3-agent Lead-Optimization workflow and stream all steps to LangSmith & console."""
    agent_id = os.getenv("LANGSMITH_AGENT_ID")
    agent_env = os.getenv("LANGSMITH_AGENT_ENVIRONMENT", "production")

    # Prevent LangSmith EnvAddressError when both Agent ID and Project are present in the environment
    if agent_id:
        os.environ.pop("LANGSMITH_PROJECT", None)
        os.environ.pop("LANGCHAIN_PROJECT", None)
        dest_info = f"Agent: '{agent_id}' (env: {agent_env})"
    else:
        project_name = os.getenv("LANGCHAIN_PROJECT") or os.getenv("LANGSMITH_PROJECT") or "autonomy"
        dest_info = f"Project: '{project_name}'"

    tracing_enabled = (
        os.getenv("LANGSMITH_TRACING", "").lower() in ("true", "1")
        or os.getenv("LANGCHAIN_TRACING_V2", "").lower() in ("true", "1")
    )

    print(f"\n[DeepAgent] Initializing 3-Agent Lead-Optimization System (provider='{provider}')...")
    if tracing_enabled:
        print(f"[LangSmith] Live tracing active -> {dest_info}")
    print(f"[DeepAgent] Objective: {query}\n")

    agent = create_research_agent(provider=provider)

    config = {
        "run_name": f"PfRH5-Autonomous-Lead-Optimization ({provider})",
        "recursion_limit": 60,
        "tags": [
            "deepagent",
            "dtdr",
            "pfrh5-lead-optimization",
            "modal-h100-haddock3",
            f"provider:{provider}",
            agent_env,
        ],
        "metadata": {
            "agent_id": agent_id or "verification",
            "environment": agent_env,
            "provider": provider,
            "architecture": "Dual-Track Decoupled Reasoning (DTDR)",
            "workflow": "Autonomous-Lead-Optimization-v2",
        },
    }

    seen_msg_count = 0
    for event in agent.stream(
        {"messages": [{"role": "user", "content": query}]},
        config=config,
        stream_mode="values",
    ):
        if "messages" in event:
            msgs = event["messages"]
            for msg in msgs[seen_msg_count:]:
                mtype = getattr(msg, "type", "")
                if mtype == "ai":
                    tool_calls = getattr(msg, "tool_calls", None) or []
                    if tool_calls:
                        for tc in tool_calls:
                            print(
                                f"\n[Agent Tool Call] -> {tc.get('name')}({tc.get('args')})",
                                flush=True,
                            )
                    if getattr(msg, "content", None):
                        print(f"\n--- [Agent Reasoning / Response] ---\n{msg.content}", flush=True)
                elif mtype == "tool":
                    tname = getattr(msg, "name", "tool")
                    tcontent = str(getattr(msg, "content", ""))
                    preview = tcontent if len(tcontent) <= 1200 else tcontent[:1200] + "\n... [truncated in console, full output in LangSmith]"
                    print(f"\n[Tool Output: {tname}]\n{preview}", flush=True)
            seen_msg_count = len(msgs)


DEFAULT_OPTIMIZATION_QUERY = (
    "Run the closed-loop Autonomous Lead-Optimization workflow on our top 3D-docked PfRH5 leads "
    "(`PfRH5_Lead_Ab_023`, `PfRH5_Lead_Ab_004`, and `PfRH5_Lead_Ab_040`):\n"
    "1. Inspect their 3D atomic contact maps (`inspect_oas_lead_3d_contacts`) to identify locked paratope contacts (<4.5 A) vs mutable non-contacting residues (>4.5 A) and clashes (<1.5 A).\n"
    "2. Propose surgical Generation-2 point mutations (`propose_and_evaluate_lead_variant`) that fix the negative charge penalty (into [-2.0, +2.0]) and remove Methionine oxidation liabilities while preserving all locked paratope contacts (such as D14-K219 in Ab_023).\n"
    "3. Batch all 3 Generation-2 variants into a single call to `dock_variants_modal_haddock3_gpu` (with sampling=250) to fold them with BioLM ABodyBuilder3 and dock them in parallel on Modal NVIDIA H100 GPUs.\n"
    "4. Check if all variants pass Gate 1 (1D chemistry) and Gate 2 (3D HADDOCK3 binding). If any variant fails a gate, diagnose the 3D contact/energy shift and run a Round-2 compensatory variant (`v3`). Finally, present the complete Before vs. After comparison table."
)


if __name__ == "__main__":
    query_text = sys.argv[1] if len(sys.argv) > 1 else DEFAULT_OPTIMIZATION_QUERY
    provider_choice = os.getenv("AGENT_PROVIDER", "modal")
    run_agent(query_text, provider=provider_choice)
