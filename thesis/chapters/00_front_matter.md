<!-- PAGE: TITLE_PAGE (UNNUMBERED, CENTERED) -->

COLLEGE OF BASIC AND APPLIED SCIENCES

DEPARTMENT OF BIOCHEMISTRY, CELL AND MOLECULAR BIOLOGY

# MACHINE LEARNING–GUIDED ANTIBODY SEQUENCE DESIGN TARGETING THE PFRH5 SUBUNIT OF THE MALARIA PCRCR COMPLEX

BY

REDEEMER SALAMI OKEKALE

(22495746)

THIS DISSERTATION IS SUBMITTED TO THE UNIVERSITY OF GHANA, LEGON IN PARTIAL FULFILLMENT OF THE REQUIREMENT FOR THE AWARD OF MASTER OF SCIENCE DEGREE IN BIOINFORMATICS

DECEMBER, 2026

---

<!-- PAGE: DECLARATION (ROMAN PAGE i) -->

# DECLARATION

I, Redeemer Salami Okekale, hereby declare that this dissertation entitled "Machine Learning–Guided Antibody Sequence Design Targeting the PfRH5 Subunit of the Malaria PCRCR Complex" is the outcome of my own original research conducted under supervision at the Department of Biochemistry, Cell and Molecular Biology and the West African Centre for Cell Biology of Infectious Pathogens (WACCBIP), University of Ghana, Legon. This work has neither in part nor in whole been presented to this University or elsewhere for the award of another degree. All literature, datasets, and computational tools cited have been duly acknowledged.

\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_ &nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp; \_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_  
**Redeemer Salami Okekale** &nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp; **Date**  
*(Candidate)*

\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_ &nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp; \_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_  
**Prof. Peter Kojo Quashie** &nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp; **Date**  
*(Principal Supervisor)*

\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_ &nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp; \_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_  
**Dr. Henrietta Esi Mensah-Brown** &nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp; **Date**  
*(Co-Supervisor)*

---

<!-- PAGE: ABSTRACT (ROMAN PAGES ii–iii, MAX 2 PAGES DOUBLE-SPACED — UG RULE 4.3.1) -->

# ABSTRACT

**Background:** *Plasmodium falciparum* malaria caused an estimated 263 million clinical cases and 597,000 deaths in 2023, roughly 76% of them in African children under five. Licensed vaccines (`RTS,S/AS01`, `R21/Matrix-M`) target pre-erythrocytic sporozoites, yet a single escaping liver-stage parasite initiates blood-stage disease. Because erythrocyte invasion depends obligatorily on the *Pf*RH5 subunit of the PCRCR complex binding human Basigin (`CD147`), passive human anti-*Pf*RH5 monoclonal antibodies offer direct blood-stage blockade. Designing CDR-H3 loops balancing binding geometry and pharmaceutical developability remains difficult because sequence plausibility rarely guarantees atomic packing or chemical stability.

**Aim:** To computationally design and prioritize high-affinity human antibody sequences targeting the *Pf*RH5 subunit of the *P. falciparum* PCRCR invasion complex using machine learning.

**Methods:** Conservation across `n = 11` curated UniProtKB *P. falciparum* *Pf*RH5 entries (`Q8IFM5`) was quantified via Clustal Omega and mapped onto apo *Pf*RH5 (`PDB 4WAT`), *Pf*RH5–9AD4 (`4U0R`), *Pf*RH5–Basigin (`4U0Q`), and *Pf*RH5–R5.016 (`6RCV`), with *Pf*CyRPA (`5EZO`) as an off-target control. Fifty novel `9–22`-residue CDR-H3 loops (median `16` aa) were generated on `R5.016` via `IgLM`, triaged by multi-criteria sequence filtering (`N = 12`, `9–17` aa), folded via `ABodyBuilder3`, and docked on NVIDIA H100 GPUs via 13-stage CUDA-accelerated `HADDOCK3` (`N = 1,000` baseline; `N = 250` iterative optimization). Three parent families (`13–16` aa) underwent closed-loop dual-gate optimization, `N = 1,000` confirmatory re-docking, scrambled/off-target controls, `PRODIGY` affinity estimation, whole-Fv profiling, and `pcDNA3.4-TOPO` plasmid and linear IVT mRNA design.

**Results:** Within the `n = 11` panel, *Pf*RH5 Region 6 (`residues 320–347`) showed `100.0%` non-gap identity (`28/28`, `BLOSUM62 = 5.79`) and `11/19` 9AD4 contacts overlapping Basigin `Asn347` (`3.66 Å`). All `12` shortlisted loops carried `GMDV` methionines, and none passed both developability and docking gates unoptimized. Across `11` iterative `N = 250` variants (`55.9` GPU-minutes), `Ab_023_v4d`, `Ab_023_v4`, `Ab_040_v2`, and `Ab_004_v3` removed all methionines and converged toward the `6RCV`-aligned modeled reference (`Best DockQ 0.829`, `Cluster 0.784`, `0.639`, `0.418`). Confirmatory `N = 1,000` re-docking promoted **`Ab_023_v4`** (`Cluster DockQ = 0.767`, `I-RMSD = 1.04 Å`, `Cluster Score = -123.45 ± 3.08`, `PRODIGY` $\Delta G = -15.14\text{ kcal/mol}$, Fv `+4.41`) and **`Ab_040_v2`** (`Best DockQ = 0.701`, `Cluster 0.665`, `PRODIGY -16.39 kcal/mol`, Fv `+4.45`) as Tier-1 ensemble-reproducible leads, whereas `Ab_023_v4d` and `Ab_004_v3` shifted to alternate basins (`0.043`, `0.039`). Controls rejected off-target *Pf*CyRPA (`0.047`) and `2/3` scrambled loops (`0.064`, `0.084`; `1/3` background hit `0.686`), while five exported plasmids (`6,436–7,150 bp`) and IVT mRNA blueprints (`1,029–1,743 nt`) passed `100%` ORF verification.

**Conclusion:** Combining generative language modeling, dual-gate GPU-`HADDOCK3` optimization, confirmatory `N = 1,000` controls, and orthogonal `PRODIGY` profiling prioritized two Tier-1 leads (`Ab_023_v4`, `Ab_040_v2`) and two comparators (`Ab_023_v4d`, `Ab_004_v3`), archived publicly with five synthesis-ready constructs for recombinant `Expi293F` expression, binding kinetics, and *P. falciparum* Growth Inhibition Assays at WACCBIP.

---

<!-- PAGE: DEDICATION (OPTIONAL — ROMAN PAGE iv) -->

# DEDICATION

*To my family, whose unwavering patience, sacrifices, and belief in my education made this work possible, and to every child across Africa whose future deserves lasting protection from malaria.*

*(Note: Personalize dedication names as desired before final printing.)*

---

<!-- PAGE: ACKNOWLEDGEMENT (MAX 1 PAGE DOUBLE-SPACED — UG RULE 4.3.1 v) -->

# ACKNOWLEDGEMENT

I express my deepest gratitude to my Principal Supervisor, **Prof. Peter Kojo Quashie**, and my Co-Supervisor, **Dr. Henrietta Esi Mensah-Brown**, for their rigorous scientific guidance, constructive critique from proposal defense through final revision, and steadfast mentorship throughout my Master of Science training at the Department of Biochemistry, Cell and Molecular Biology (BCMB) and the West African Centre for Cell Biology of Infectious Pathogens (WACCBIP), University of Ghana, Legon.

I gratefully acknowledge the collaborative methodological work undertaken in conjunction with Prof. Peter Kojo Quashie and fellow WACCBIP researchers on GPU-accelerated structural clustering in `HADDOCK3` and autonomous bioinformatics agent architectures (documented in Appendix III), whose open engineering tools supported the docking and closed-loop optimization workflows of this dissertation.

My sincere appreciation goes to the faculty, administrative staff, and bioinformatics research fellows of BCMB and WACCBIP, as well as my colleagues in the MSc Bioinformatics cohort, for technical discussions and collegial support. I also acknowledge the public data stewards behind UniProtKB, the RCSB Protein Data Bank, and Observed Antibody Space, together with the cloud GPU compute environments that enabled reproducible large-scale structural screening. Finally, I thank my family and friends for their constant encouragement throughout this study.

*(Note: Add any specific scholarship, fellowship, or individual acknowledgements before final printing; keep within 1 double-spaced page.)*

---

<!-- PAGE: TABLE OF CONTENTS -->

# TABLE OF CONTENTS

*(Exact page numbers are populated automatically upon Microsoft Word compilation in Milestone 9.)*

- **DECLARATION** .......................................................................................................... i
- **ABSTRACT** ............................................................................................................... ii
- **DEDICATION** ........................................................................................................... iv
- **ACKNOWLEDGEMENT** ............................................................................................ v
- **TABLE OF CONTENTS** ............................................................................................. vi
- **LIST OF FIGURES** .................................................................................................... viii
- **LIST OF TABLES** ...................................................................................................... ix
- **LIST OF ABBREVIATIONS** ...................................................................................... x

- **CHAPTER ONE: INTRODUCTION**
  - 1.1 Background
  - 1.2 Problem Statement
  - 1.3 Justification of the Study
  - 1.4 Aim
  - 1.5 Specific Objectives

- **CHAPTER TWO: LITERATURE REVIEW**
  - 2.1 Epidemiology and Blood-Stage Pathobiology of *Plasmodium falciparum*
  - 2.2 Malaria Vaccine Progress and the Unmet Blood-Stage Gap
  - 2.3 Molecular Architecture of Erythrocyte Invasion: The PCRCR Pentamer and the *Pf*RH5 Subunit
  - 2.4 Passive Immunization and Neutralizing Anti-*Pf*RH5 Monoclonal Antibodies
  - 2.5 Antibody Structural Architecture, CDR-H3 Recognition, and Clinical Developability
  - 2.6 Machine Learning in Antibody Design: Protein Language Models and Fast Structure Prediction
  - 2.7 Information-Driven Molecular Docking (`HADDOCK3`), `CAPRI`, and `DockQ` Scoring
  - 2.8 Autonomous Multi-Agent Workflows in Computational Structural Biology
  - 2.9 Summary of Literature and Identified Research Gaps

- **CHAPTER THREE: MATERIALS AND METHODS**
  - 3.1 Study Design and Overall Computational Architecture
  - 3.2 Sequence Datasets, Structural Templates, and Compute Infrastructure
  - 3.3 Objective 1: PCRCR Conservation Profiling and *Pf*RH5 Epitope Footprint Mapping
  - 3.4 Objective 2: Generative CDR-H3 Infilling and 1D Developability Screening
  - 3.5 Objective 3: 3D Folding, GPU-Accelerated `HADDOCK3` Docking, and Autonomous Multi-Agent Optimization
  - 3.6 Translational Construct Engineering (`pcDNA3.4-TOPO` Plasmids and Linear IVT mRNA)
  - 3.7 Data Management, Reproducibility, and Ethical Considerations

- **CHAPTER FOUR: RESULTS**
  - 4.1 Conservation Profiling and Epitope Footprint Mapping of the *Pf*RH5 Subunit
  - 4.2 Generative CDR-H3 Infilling and Multi-Stage Candidate Selection
  - 4.3 Autonomous Closed-Loop Structural Optimization and GPU-HADDOCK3 Telemetry
  - 4.4 Translational Expression Constructs: `pcDNA3.4-TOPO` Plasmids and Linear IVT mRNA

- **CHAPTER FIVE: DISCUSSION**
  - 5.1 Evolutionary Constraint and Structural Rationale for Targeting the *Pf*RH5 Region 5/6 Cleft
  - 5.2 Balancing CDR-H3 Affinity and Developability with Protein Language Models
  - 5.3 Closed-Loop Autonomous Multi-Agent Optimization: Resolving Charge Traps and Pose Collapse
  - 5.4 Translational Readiness for Wet-Lab Validation and Malaria Biologics Deployment
  - 5.5 Strengths and Limitations of the Study

- **CHAPTER SIX: CONCLUSIONS AND RECOMMENDATIONS**
  - 6.1 Conclusions
  - 6.2 Recommendations

- **REFERENCES**

- **APPENDICES**
  - APPENDIX I: GPU-HADDOCK3 Configuration, Restraints, and Stage-by-Stage Telemetry
    - A1.1 Thirteen-Stage CUDA-Accelerated HADDOCK3 Workflow Configuration (`workflow.cfg`)
    - A1.2 Docking Restraint Residue Sets (`ambig.tbl` and `unambig.tbl`)
    - A1.3 Per-Stage NVIDIA H100 Runtime and Framework RMSD Telemetry Across All 11 Variants
  - APPENDIX II: Translational Plasmid Annotations, Codon-Optimized cDNA Inserts, and IVT mRNA Architecture
    - A2.1 Annotated `pcDNA3.4-TOPO` GenBank Feature Coordinates
    - A2.2 Codon-Optimized cDNA Insert Sequences (FASTA Format)
    - A2.3 Linear IVT mRNA Construct Architecture
  - APPENDIX III: Related Preprint Contributions and Candidate's Contribution Statement
    - A3.1 Preprint 1: GPU-Accelerated Structural Clustering in `HADDOCK3`
    - A3.2 Preprint 2: Autonomous Bioinformatics Reasoning Architecture

---

<!-- PAGE: LIST OF FIGURES -->

# LIST OF FIGURES

- **Figure 4.1:** Evolutionary conservation and crystal interface mapping of the *Pf*RH5 subunit.
- **Figure 4.2:** Stage 1–3 candidate attrition from IgLM generation through baseline GPU-HADDOCK3 screening.
- **Figure 4.3:** Closed-loop autonomous multi-agent optimization across all 11 GPU-docked variants.
- **Figure 4.4:** Intermolecular HADDOCK3 energy decomposition and NVIDIA H100 runtime telemetry.
- **Figure 4.5:** Annotated circular `pcDNA3.4-TOPO` mammalian expression plasmids engineered for recombinant IgG1 validation.

---

<!-- PAGE: LIST OF TABLES -->

# LIST OF TABLES

- **Table 2.1:** Major Biophysical and Chemical Developability Liabilities in Therapeutic Antibody Design
- **Table 2.2:** CAPRI and DockQ Structural Quality Tiers for Protein–Protein Docking Evaluation
- **Table 3.1:** Databases, Structural Templates, and Software Stack Used in the Study
- **Table 3.2:** GPU-Accelerated `HADDOCK3` Configuration and Dual-Gate Acceptance Criteria
- **Table 4.1:** Conservation Metrics Across 11 *P. falciparum* *Pf*RH5 Sequences and Crystal Interface Contacts (`≤ 4.5 Å`)
- **Table 4.2:** Complete Stage-2 Shortlist (`N = 12`) Biophysical Profiles and Stage-3 Baseline GPU-HADDOCK3 Docking (`N = 1,000`)
- **Table 4.3:** Before-vs-After Summary of Autonomous Closed-Loop Lead Optimization Across All Three Parent Families
- **Table 4.4:** Complete 11-Variant Autonomous Optimization Trajectory, Intermolecular Energy Decomposition, and NVIDIA H100 Telemetry
- **Table 4.5:** Confirmatory `N = 1,000` GPU-HADDOCK3 Re-Docking, Negative Controls, Orthogonal `PRODIGY` Affinity, and Whole-Fv Developability
- **Table 4.6:** Synthesis-Ready `pcDNA3.4-TOPO` Plasmid and Linear IVT mRNA Specifications for Optimized Anti-*Pf*RH5 Leads
- **Table A1.1:** Stage-Level NVIDIA H100 (`80 GB HBM3`) Execution Timings and `6RCV` Superimposition Framework RMSD (`N = 250`)
- **Table A2.1:** Structural and Regulatory Feature Coordinates Across the Five Exported GenBank (`.gb`) Plasmids

---

<!-- PAGE: LIST OF ABBREVIATIONS -->

# LIST OF ABBREVIATIONS

| Abbreviation | Full Term |
| :--- | :--- |
| **AA / aa** | Amino acid |
| **AIRs** | Ambiguous Interaction Restraints |
| **AMA1** | Apical Membrane Antigen 1 |
| **API** | Application Programming Interface |
| **BCMB** | Department of Biochemistry, Cell and Molecular Biology |
| **bGH** | Bovine Growth Hormone (polyadenylation signal) |
| **BLI** | Bio-Layer Interferometry |
| **BLOSUM62** | Blocks Substitution Matrix 62 |
| **bp** | Base pair(s) |
| **BSA** | Buried Surface Area |
| **Cap-1** | 5'-Terminal mRNA Cap-1 Structure |
| **CAPRI** | Critical Assessment of PRedicted Interactions |
| **CD147** | Cluster of Differentiation 147 (Human Basigin / BSG) |
| **cDNA** | Complementary Deoxyribonucleic Acid |
| **CDR / CDR-H3** | Complementarity-Determining Region / Heavy-Chain Third CDR |
| **CH1 / CH2 / CH3** | Heavy-Chain Constant Domains 1, 2, and 3 |
| **Cκ** | Kappa Light-Chain Constant Domain |
| **CMV** | Cytomegalovirus (promoter) |
| **CNS** | Crystallography & NMR System |
| **CSP** | Circumsporozoite Protein |
| **CSS** | Cysteine-Rich Small Secreted Protein |
| **CUDA** | Compute Unified Device Architecture |
| **CyRPA** | Cysteine-Rich Protective Antigen |
| **DTDR** | Dual-Track Decoupled Reasoning |
| **EBA** | Erythrocyte Binding Antigen |
| **EBL** | Erythrocyte Binding-Like (protein family) |
| **EC50** | Half-Maximal Effective Concentration |
| **Fab** | Fragment Antigen-Binding |
| **Fc** | Fragment Crystallizable |
| **FCC** | Fraction of Common Contacts |
| **FcRn** | Neonatal Fc Receptor |
| **FR1–FR4** | Antibody Framework Regions 1 through 4 |
| **Fv** | Variable Fragment (`VH`–`VL` domain pair) |
| **GC** | Guanine–Cytosine (nucleotide content) |
| **GIA** | Growth Inhibition Assay |
| **GPU** | Graphics Processing Unit |
| **GRAVY** | Grand Average of Hydropathicity |
| **HADDOCK3** | High Ambiguity Driven protein–protein DOCKing, Version 3 |
| **HBM3** | High Bandwidth Memory 3 |
| **HC** | Antibody Heavy Chain |
| **IgG / IgG1** | Immunoglobulin G / Subclass 1 |
| **IgLM** | Immunoglobulin Language Model |
| **IMGT** | ImMunoGeneTics Information System |
| **I-RMSD** | Interface Root-Mean-Square Deviation |
| **IVT** | *In Vitro* Transcribed |
| **KanR** | Kanamycin Resistance Gene |
| **LC** | Antibody Light Chain |
| **LLM** | Large Language Model |
| **LNP** | Lipid Nanoparticle |
| **L-RMSD** | Ligand Root-Mean-Square Deviation |
| **m1Ψ** | $N^1$-Methylpseudouridine |
| **mAb** | Monoclonal Antibody |
| **MalariaGEN** | Malaria Genomic Epidemiology Network |
| **MCDA** | Multi-Criteria Decision Analysis |
| **MD** | Molecular Dynamics |
| **mRNA** | Messenger Ribonucleic Acid |
| **MSA** | Multiple Sequence Alignment |
| **MSP1** | Merozoite Surface Protein 1 |
| **nt** | Nucleotide(s) |
| **OAS** | Observed Antibody Space |
| **ORF** | Open Reading Frame |
| **PCRCR** | PTRAMP–CSS–Ripr–CyRPA–RH5 Invasion Complex |
| **PDB** | Protein Data Bank |
| **PDBePISA** | Protein Data Bank in Europe: Proteins, Interfaces, Structures and Assemblies |
| **PfRH5** | *Plasmodium falciparum* Reticulocyte-Binding Protein Homologue 5 |
| **PfRipr** | *Plasmodium falciparum* RH5-Interacting Protein |
| **pI** | Theoretical Isoelectric Point |
| **pLM** | Protein Language Model |
| **PPCs** | Preferred Product Characteristics |
| **PRODIGY** | PROtein binDIng enerGY prediction |
| **PTM** | Post-Translational Modification |
| **PTRAMP** | *Plasmodium* Thrombospondin-Related Apical Merozoite Protein |
| **RCSB** | Research Collaboratory for Structural Bioinformatics |
| **RMSD** | Root-Mean-Square Deviation |
| **SNP** | Single-Nucleotide Polymorphism |
| **SPR** | Surface Plasmon Resonance |
| **TAP** | Therapeutic Antibody Profiler |
| **UG** | University of Ghana |
| **UniProtKB** | Universal Protein Resource Knowledgebase |
| **UTR** | Untranslated Region (`5'-UTR` / `3'-UTR`) |
| **VH / VL** | Heavy-Chain Variable Domain / Light-Chain Variable Domain |
| **VRAM** | Video Random Access Memory |
| **WACCBIP** | West African Centre for Cell Biology of Infectious Pathogens |
| **WHO** | World Health Organization |
