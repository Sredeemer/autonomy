# SEPARATE SOFT COPY OF ABSTRACT

*(Prepared per University of Ghana School of Graduate Studies Format Guidelines, Appendix I, Section 4.5.3 iv)*

**TITLE:** Machine Learning–Guided Antibody Sequence Design Targeting the PfRH5 Subunit of the Malaria PCRCR Complex  
**CANDIDATE:** Redeemer Salami Okekale (22495746)  
**SUPERVISORS:** Prof. Peter Kojo Quashie; Dr. Henrietta Esi Mensah-Brown

---

## ABSTRACT

**Background:** *Plasmodium falciparum* malaria caused an estimated 263 million clinical cases and 597,000 deaths in 2023, roughly 76% of them in African children under five. Licensed vaccines (`RTS,S/AS01`, `R21/Matrix-M`) target pre-erythrocytic sporozoites, yet a single escaping liver-stage parasite initiates blood-stage disease. Because erythrocyte invasion depends obligatorily on the *Pf*RH5 subunit of the PCRCR complex binding human Basigin (`CD147`), passive human anti-*Pf*RH5 monoclonal antibodies offer direct blood-stage blockade. Designing CDR-H3 loops balancing binding geometry and pharmaceutical developability remains difficult because sequence plausibility rarely guarantees atomic packing or chemical stability.

**Aim:** To computationally design and prioritize high-affinity human antibody sequences targeting the *Pf*RH5 subunit of the *P. falciparum* PCRCR invasion complex using machine learning.

**Methods:** Conservation across `n = 11` curated UniProtKB *P. falciparum* *Pf*RH5 entries (`Q8IFM5`) was quantified via Clustal Omega and mapped onto apo *Pf*RH5 (`PDB 4WAT`), *Pf*RH5–9AD4 (`4U0R`), *Pf*RH5–Basigin (`4U0Q`), and *Pf*RH5–R5.016 (`6RCV`), with *Pf*CyRPA (`5EZO`) as an off-target control. Fifty novel `9–22`-residue CDR-H3 loops (median `16` aa) were generated on `R5.016` via `IgLM`, triaged by multi-criteria sequence filtering (`N = 12`, `9–17` aa), folded via `ABodyBuilder3`, and docked on NVIDIA H100 GPUs via 13-stage CUDA-accelerated `HADDOCK3` (`N = 1,000` baseline; `N = 250` iterative optimization). Three parent families (`13–16` aa) underwent closed-loop dual-gate optimization, `N = 1,000` confirmatory re-docking, scrambled/off-target controls, `PRODIGY` affinity estimation, whole-Fv profiling, and `pcDNA3.4-TOPO` plasmid and linear IVT mRNA design.

**Results:** Within the `n = 11` panel, *Pf*RH5 Region 6 (`residues 320–347`) showed `100.0%` non-gap identity (`28/28`, `BLOSUM62 = 5.79`) and `11/19` 9AD4 contacts overlapping Basigin `Asn347` (`3.66 Å`). All `12` shortlisted loops carried `GMDV` methionines, and none passed both developability and docking gates unoptimized. Across `11` iterative `N = 250` variants (`55.9` GPU-minutes), `Ab_023_v4d`, `Ab_023_v4`, `Ab_040_v2`, and `Ab_004_v3` removed all methionines and converged toward the `6RCV`-aligned modeled reference (`Best DockQ 0.829`, `Cluster 0.784`, `0.639`, `0.418`). Confirmatory `N = 1,000` re-docking promoted **`Ab_023_v4`** (`Cluster DockQ = 0.767`, `I-RMSD = 1.04 Å`, `Cluster Score = -123.45 ± 3.08`, `PRODIGY` $\Delta G = -15.14\text{ kcal/mol}$, Fv `+4.41`) and **`Ab_040_v2`** (`Best DockQ = 0.701`, `Cluster 0.665`, `PRODIGY -16.39 kcal/mol`, Fv `+4.45`) as Tier-1 ensemble-reproducible leads, whereas `Ab_023_v4d` and `Ab_004_v3` shifted to alternate basins (`0.043`, `0.039`). Controls rejected off-target *Pf*CyRPA (`0.047`) and `2/3` scrambled loops (`0.064`, `0.084`; `1/3` background hit `0.686`), while five exported plasmids (`6,436–7,150 bp`) and IVT mRNA blueprints (`1,029–1,743 nt`) passed `100%` ORF verification.

**Conclusion:** Combining generative language modeling, dual-gate GPU-`HADDOCK3` optimization, confirmatory `N = 1,000` controls, and orthogonal `PRODIGY` profiling prioritized two Tier-1 leads (`Ab_023_v4`, `Ab_040_v2`) and two comparators (`Ab_023_v4d`, `Ab_004_v3`), archived publicly with five synthesis-ready constructs for recombinant `Expi293F` expression, binding kinetics, and *P. falciparum* Growth Inhibition Assays at WACCBIP.
