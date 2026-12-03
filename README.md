# Machine Learning–Guided Antibody Sequence Design Targeting the *Pf*RH5 Subunit of the Malaria PCRCR Complex

Reproducibility repository for the MSc Bioinformatics dissertation by **Redeemer Salami Okekale** (Department of Biochemistry, Cell and Molecular Biology & WACCBIP, University of Ghana, Legon; Supervisors: Prof. Peter Kojo Quashie & Dr. Henrietta Esi Mensah-Brown).

This repository archives the full computational pipeline, docking configuration, restraint tables, generative sequence datasets, NVIDIA H100 GPU-`HADDOCK3` telemetry (baseline `N = 1,000`, iterative closed-loop `N = 250`, and confirmatory/negative-control `N = 1,000`), orthogonal `PRODIGY` binding free-energy scores, and `100%` sequence-verified `pcDNA3.4-TOPO` GenBank plasmids and linear IVT mRNA blueprints.

---

## Repository Structure

```text
├── agent.py                                         # DTDR 3-agent closed-loop optimization orchestrator
├── main.py                                          # CLI entrypoint
├── modal_client.py                                  # Modal OpenAI-compatible client wrapper
├── .env.example                                     # Environment variable template (no credentials)
├── configs/
│   ├── workflow.cfg                                 # 13-stage CUDA-accelerated HADDOCK3 configuration
│   ├── restraints_Ab_023_v4d_ambig.tbl              # Ambiguous Interaction Restraints (Region 5/6 epitope)
│   └── restraints_Ab_023_v4d_unambig.tbl            # Inter-domain VH–VL and PfRH5 gap Cα locks
├── data/stage1_to_3/
│   ├── iglm_pf_rh5_candidates.csv / .fasta          # All 50 IgLM-generated CDR-H3 sequences (9–22 aa)
│   ├── top10_leads.csv / .fasta                     # 12 Stage-2 MCDA-shortlisted leads (9–17 aa)
│   ├── superimposition_scores.csv                   # 6RCV framework superimposition telemetry
│   └── haddock3_gpu_crossvalidation_scores.csv      # Stage-3 baseline N = 1,000 GPU-HADDOCK3 scores
├── scripts/stage1_to_3/                             # Stage 1–3 analysis, conservation, folding & modal scripts
├── tools/
│   └── antibody_tools.py                            # 1D developability audit, 3D contact inspection & HADDOCK tools
├── experiments/
│   ├── haddock3_modal_pipeline.py                   # ABodyBuilder3 folding, 6RCV superimposition & H100 HADDOCK3
│   ├── run_confirmatory_and_controls_modal.py       # Parallel N = 1,000 confirmatory & negative-control runner
│   └── results/
│       ├── autonomous_lead_optimization_summary.csv # 11 iterative N = 250 GPU-docked variants
│       ├── confirmatory_controls_summary.csv        # 8 confirmatory & negative-control N = 1,000 H100 runs
│       ├── confirmatory_controls/                   # Top-1 PDBs & JSON telemetry for all 8 N = 1,000 runs
│       ├── haddock3_gpu/                            # Top-1 PDBs & JSON telemetry for all 11 iterative runs
│       ├── fv_pdbs/ & complexes/                    # Folded Fv & 6RCV-superimposed reference PDBs
│       ├── plasmids/                                # 5 verified pcDNA3.4-TOPO GenBank (.gb) plasmids
│       ├── transcripts/                             # 5 verified linear IVT mRNA blueprints (.fasta)
│       └── optimized_gene_synthesis_order_sheet.csv # Vendor-ready cDNA insert synthesis order sheet
└── thesis/
    ├── generate_figures_okabe_ito.py                # 300 DPI Okabe–Ito publication figure generator
    ├── build_ug_dissertation.py                     # University of Ghana Appendix I DOCX/PDF compiler
    ├── chapters/                                    # Revision-controlled Markdown dissertation chapters
    └── figures/                                     # 300 DPI thesis figures (Figures 4.1–4.5)
```

---

## Key Empirical Results

### 1. Iterative Closed-Loop Optimization (`N = 250`, 11 Variants, `55.9` GPU-min on NVIDIA H100)

| Lead Family | Round | CDR-H3 Sequence | Mutations | Loop Charge (pH 7.4) | Met Ox. | Best DockQ | Cluster DockQ | Best I-RMSD (Å) | Cluster Score |
| :--- | :--- | :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| `Ab_023` | Parent (`v1`) | `DQLDWLYYYGYGMDV` | WT | `-3.45` | 1 | `0.812` | — | `1.03` | `-127.24` |
| `Ab_023` | `v4` | `DQLNWLYYYGYGKDV` | `D4N, M13K` | `-1.45` | 0 | `0.039` | **`0.784`** | `0.96`* | `-122.44` |
| `Ab_023` | `v4d` | `NQLNWLYYYGYGKDV` | `D1N, D4N, M13K` | `-0.45` | 0 | **`0.829`** | `0.047` | **`0.93`** | `-118.48` |
| `Ab_040` | Parent (`v1`) | `WHSSSSYYYGMDV` | WT | `-1.41` | 1 | `0.076` | — | `12.41` | `-115.13` |
| `Ab_040` | `v2` | `WHSSSSYYYGLDV` | `M11L` | `-1.41` | 0 | **`0.639`** | **`0.655`** | **`1.77`** | `-103.71` |
| `Ab_004` | Parent (`v1`) | `EGSSGWYHYYPYGMDV` | WT | `-2.31` | 1 | `0.226` | — | `5.39` | `-109.82` |
| `Ab_004` | `v3` | `EGSSGWYHYYPYGLNV` | `M14L, D15N` | `-1.31` | 0 | **`0.418`** | **`0.352`** | **`2.40`** | `-113.63` |

### 2. Confirmatory High-Sampling Re-Docking (`N = 1,000`), Negative Controls, `PRODIGY` $\Delta G$, and Whole-Fv Charge

| Run / Control ID | Category | CDR-H3 Sequence | Whole-Fv Charge (`pI`) | Best DockQ | Cluster DockQ | Cluster I-RMSD (Å) | Cluster Score (±SD) | PRODIGY $\Delta G$ (kcal/mol) [ICs] |
| :--- | :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| `PDB 6RCV` (`R5.016`) | Crystal Ref. | `DGPQVGDFDWQVYYYYGMDV` | `+1.41 (8.30)` | — | — | — | — | `-11.29 [62]` |
| **`Ab_023_v4`** | **Tier-1 Lead** | `DQLNWLYYYGYGKDV` | **`+4.41 (8.96)`** | **`0.658`** | **`0.767`** | **`1.04`** | **`-123.45 ± 3.08`** | **`-15.14 [104]`** |
| **`Ab_040_v2`** | **Tier-1 Lead** | `WHSSSSYYYGLDV` | **`+4.45 (8.99)`** | **`0.701`** | **`0.665`** | **`1.38`** | **`-100.10 ± 7.43`** | **`-16.39 [90]`** |
| `Ab_023_v4d` | Tier-2 Comp. | `NQLNWLYYYGYGKDV` | `+5.41 (9.10)` | `0.039` | `0.043` | `14.31` | `-118.93 ± 7.29` | `-14.87 [116]` |
| `Ab_004_v3` | Tier-2 Comp. | `EGSSGWYHYYPYGLNV` | `+4.45 (8.98)` | `0.046` | `0.039` | `14.43` | `-105.16 ± 8.01` | `-11.38 [94]` |
| `Scram1_Ab023` | Scrambled Ctrl | `YGKYNWDVYLQNGLY` | `+5.41 (9.10)` | `0.056` | `0.064` | `5.01` | `-109.32 ± 10.45` | `-16.82 [122]` |
| `Scram2_Ab023` | Scrambled Ctrl | `GYDYVKLQYNWNLGY` | `+5.41 (9.10)` | `0.691` | `0.686` | `1.63` | `-110.85 ± 11.73` | `-14.48 [103]` |
| `Scram3_Ab040` | Scrambled Ctrl | `SYGSLWYDVSHSY` | `+4.45 (8.99)` | `0.074` | `0.084` | `12.15` | `-106.29 ± 12.02` | `-13.40 [81]` |
| `OffTarget_PfCyRPA` | Off-Target (`5EZO`) | `NQLNWLYYYGYGKDV` | `+5.41 (9.10)` | `0.045` | `0.047` | `15.23` | `-125.08 ± 2.66` | `-13.79 [89]` |

*Note:* All `DockQ`/`I-RMSD` values measure convergence against a framework-superimposed modeled reference (`6RCV` for *Pf*RH5; `5EZO` for *Pf*CyRPA). Experimental verification via Expi293F expression, SPR/BLI kinetics, and *P. falciparum* Growth Inhibition Assays (GIA) is required before clinical ranking.

---

## Reproducing Key Analyses

```bash
# 1. Regenerate 300 DPI Okabe-Ito publication figures
uv run --with matplotlib --with pandas --with numpy python thesis/generate_figures_okabe_ito.py

# 2. Re-run confirmatory N = 1,000 docking and negative controls on Modal NVIDIA H100 GPUs
MODAL_PROFILE=<your-profile> uv run --with "modal[api-proxy-support]" --with prodigy-prot \
  --with biopython --with pandas --with requests --with python-dotenv \
  python experiments/run_confirmatory_and_controls_modal.py

# 3. Run the autonomous 3-agent closed-loop workflow (requires .env credentials from .env.example)
uv run python agent.py
```
