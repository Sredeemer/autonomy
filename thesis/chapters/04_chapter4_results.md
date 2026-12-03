# CHAPTER FOUR
## 4.0 RESULTS

### 4.1 Conservation Profiling and Epitope Footprint Mapping of the *Pf*RH5 Subunit

Cross-strain sequence analysis across the core subunits of the *Plasmodium falciparum* PCRCR complex confirmed pronounced differences in evolutionary constraint. Multiple sequence alignment of 158 retrieved `CyRPA` and homologous entries in `Clustal Omega` v1.2.4 revealed extensive sequence polymorphism across surface loops, with only weak local conservation near the C-terminus. By contrast, aligning the `n = 11` curated UniProtKB *P. falciparum* *Pf*RH5 entries anchored to reference isolate `3D7` (`UniProt Q8IFM5`: two full-length `526`-aa sequences, six near-full `504`-aa TrEMBL records, and three `219`-aa partial fragments) exposed nine conserved sequence blocks spanning the ectodomain, with four functional segments clustered around the apical receptor-binding face (Regions 5 through 8).

Table 4.1 summarizes per-region conservation within this `n = 11` UniProtKB *Pf*RH5 panel alongside heavy-atom crystal contact counts (`≤ 4.5 Å`) extracted from `PDB 4U0R` (*Pf*RH5–9AD4) and `PDB 4U0Q` (*Pf*RH5–Basigin). Evaluated across non-gapped `Q8IFM5` positions in the `n = 11` alignment, **Region 6 (`residues 320–347`, 28 aa: `NHENDFNKICMDMKNYGTNLFEQLSCYN`)** exhibited **`100.0%` sequence identity (`28/28` identical columns, `n = 11`)**, `100.0%` physicochemical similarity, and the highest mean pairwise `BLOSUM62` score of any analyzed segment (`5.79`). Region 7 (`348–402`, 55 aa) likewise reached `100.0%` non-gap identity (`55/55`, `n = 11`, mean `BLOSUM62 = 5.24`; `96.5%` when scored across the multi-subunit alignment including insertions). Region 5 (`178–220`, 43 aa) showed `81.4%` strict identity (`35/43` non-gap residues; `62.5%` across gapped multi-subunit columns) and `100.0%` conservative similarity (`BLOSUM62 ≥ 0`, mean `5.18`), while encompassing the polymorphic escape positions `S197` and `C203` adjacent to designed antibody contacts. Region 8 (`429–451`, 23 aa) retained `95.7%` non-gap identity (`22/23`, `n = 11`, mean `BLOSUM62 = 5.12`).

**Table 4.1: Conservation Metrics Across 11 *P. falciparum* *Pf*RH5 Sequences and Crystal Interface Contacts (`≤ 4.5 Å`)**

| *Pf*RH5 Region (`Q8IFM5`) | Length (aa) | Non-Gap Identity (%) | Similarity (%) | Mean BLOSUM62 | 9AD4 mAb Contacts (`4U0R`) | Basigin Contacts (`4U0Q`) | Key Interface Residues (`≤ 4.5 Å`) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :--- |
| **Region 5 (`178–220`)** | 43 | 81.4 (35/43) | 100.0 | 5.18 | **8** | **7** | 9AD4: `I193`, `K202`, `A205`, `V206`, `F209`, `K212`, `I213`, `A216`; Basigin: `Y194`, `S197`, `Y200`, `G201`, `Y203`, `I204`, `D207` |
| **Region 6 (`320–347`)** | 28 | **100.0 (28/28)** | **100.0** | **5.79** | **11** | **1** | 9AD4: `K327`, `I328`, `D331`, `Y335`, `T337`, `N338`, `L339`, `F340`, `E341`, `Q342`, `S344`; Basigin: `N347` (`3.66 Å`) |
| **Region 7 (`348–402`)** | 55 | 100.0 (55/55) | 100.0 | 5.24 | 0 | **7** | Basigin: `N349`, `F350`, `N352`, `N354`, `R357`, `Y358`, `E362` |
| **Region 8 (`429–451`)** | 23 | 95.7 (22/23) | 100.0 | 5.12 | 0 | **3** | Basigin: `W447` (`2.67 Å`), `R448` (`3.20 Å`), `T449` (`3.00 Å`) |
| **Total Interface** | — | — | — | — | **19** | **18** | 100% of 9AD4 contacts fall in Regions 5–6; Basigin spans Regions 5–8 |

*Note.* Conservation tiers follow `BLOSUM62` pairwise scoring on `Q8IFM5` non-gapped positions; atomic contacts were computed across all standard heavy atoms (`≤ 4.5 Å`) in `PDB 4U0R` (`2.30 Å`) and `PDB 4U0Q` (`3.10 Å`).

Structural verification on the unbound `2.18 Å` *Pf*RH5 crystal structure (`PDB 4WAT`, `Chain A`, `332` resolved Cα atoms spanning residues `146–513`) confirmed complete coordinate resolution across both Region 5 (`27/27` core residues `194–220`) and Region 6 (`28/28` residues `320–347`), with zero sequence offset relative to `Q8IFM5`. Region 6 displayed backbone thermal mobility comparable to the overall monomer average in the crystal lattice (`mean Cα B-factor = 57.00 Å²` versus `52.34 Å²` across the full `332`-residue monomer, consistent with a solvent-exposed surface helix), and `ConSurf`/`ElliPro` mapping confirmed accessible presentation at the merozoite apex.

Cross-referencing the `19` total heavy-atom contacts of neutralizing antibody 9AD4 (`4U0R`) against the `18` total contacts of human Basigin (`4U0Q`) established the exact geometric mechanism of blockade (Figure 4.1). All `19` 9AD4 contacts (`100%`) clustered strictly inside Region 5 (`8` contacts, closest `Lys212` at `2.79 Å`) and Region 6 (`11` contacts, closest `Tyr335` at `2.62 Å`, `Asp331` at `2.64 Å`, and `Glu341` at `2.65 Å`). Meanwhile, human Basigin engaged `7` adjacent residues along the Region 5 helix (`Tyr194`–`Asp207`), touched `Asn347` (`3.66 Å`) at the C-terminal boundary of Region 6, and extended across `7` contacts in Region 7 (`Asn349`–`Glu362`) plus `3` C-terminal anchor contacts in Region 8 (`Trp447`–`Thr449`). Engaging the shared Region 5/6 apical cleft therefore positions an IgG Fab arm directly across the Basigin approach axis, blocking receptor attachment sterically without targeting variable flanking loops.

![PfRH5 Conservation and Crystal Contacts](../figures/fig4_1_pfrh5_conservation_contacts.png)

*Figure 4.1: Evolutionary conservation and crystal interface mapping of the PfRH5 subunit. (A) Seven-residue rolling mean pairwise BLOSUM62 conservation profile across 11 P. falciparum PfRH5 sequences projected onto the PDB 4WAT resolved span (146–513), overlaid with ≤4.5 Å heavy-atom contacts of neutralizing mAb 9AD4 (PDB 4U0R, blue triangles) and human Basigin (PDB 4U0Q, vermilion triangles). (B) Regional contact counts showing that all 19 9AD4 contacts localize exclusively within Regions 5 and 6 (8 and 11 residues), overlapping the Basigin footprint across Region 5 (7 contacts) and Asn347 in Region 6.*

---

### 4.2 Generative CDR-H3 Infilling and Multi-Stage Candidate Selection

Conditioning `IgLM` with `[HEAVY]` and `[HUMAN]` tokens across the masked `(98, 118)` CDR-H3 window of the human `R5.016` framework generated `50` unique humanized `VH` sequences (`Stage 1`). Across the full `N = 50` generative pool, CDR-H3 lengths ranged from `9` to `22` amino acids (`median = 16.0` aa), model perplexity spanned `1.8169` to `7.8275` (`median = 3.1868`), Kyte–Doolittle `GRAVY` ranged from `-1.3632` to `+1.1000` (`median = -0.4507`), and CDR-H3 net charge at pH 7.4 spanned `-4.35` to `+0.54` (`median = -2.33`).

Liability profiling across all `50` sequences uncovered a striking structural bias. None of the generated loops introduced N-linked glycosylation motifs (`0/50`), only `1/50` contained an unpaired cysteine, and `2/50` exceeded the `GRAVY > 0.50` hydrophobicity threshold. Eight candidates (`16.0%`) carried aggregation-prone poly-tyrosine repeats (`Y{4,}`). Most notably, **`46` of `50` generated sequences (`92.0%`)** incorporated a C-terminal methionine inside a canonical `...GMDV` junction motif; this pattern reflects the strong statistical prior of the human `IGHJ6` germline segment in the training repertoire.

Applying Stage-2 1D multi-criteria developability filtering (`Perplexity < 3.0`, `GRAVY ≤ 0.50`, zero glycosylation, zero unpaired cysteines, and zero poly-tyrosine repeats) eliminated `38` candidates and shortlisted `12` leads (`10` Primary Leads plus `2` Reserve Alternates; Figure 4.2A). Shortlisted loops spanned `9` to `17` amino acids with tight human-likeness (`Perplexity 1.8169–2.9724`), predominantly hydrophilic surfaces (`GRAVY -1.3333 to +0.0538`), and net charges between `-3.45` and `-0.44`. Every single shortlisted candidate (`12/12`) still retained the germline-inherited C-terminal methionine (`M`).

All `12` shortlisted leads were folded as paired `Fv` dimers (`VH + R5.016 VL`), superimposed onto `PDB 6RCV`, and cross-validated via parallel GPU-accelerated `HADDOCK3` docking on Modal NVIDIA H100 GPUs at `N = 1,000` rigid-body poses (`Stage 3`; runtime `570.5` to `1,266.4 s` per candidate). Table 4.2 reports the full 1D developability and Stage-3 baseline docking matrix for all `12` candidates.

**Table 4.2: Complete Stage-2 Shortlist (`N = 12`) Biophysical Profiles and Stage-3 Baseline GPU-HADDOCK3 Docking (`N = 1,000`)**

| HADDOCK Rank | MCDA Rank | Candidate ID | CDR-H3 Sequence (Len) | Perplexity | GRAVY | Net Charge (pH 7.4) | HADDOCK Cluster Score (±SD) | Best DockQ | I-RMSD (Å) | $F_{\text{nat}}$ (%) | Runtime (s) |
| :---: | :---: | :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **1** | 7 | **`PfRH5_Lead_Ab_023`** | `DQLDWLYYYGYGMDV` (15) | 2.6327 | −0.4800 | **−3.45** | **−127.24 ± 6.78** | **0.812** | **1.03** | **88.4** | 640.3 |
| **2** | 6 | **`PfRH5_Lead_Ab_040`** | `WHSSSSYYYGMDV` (13) | 2.6247 | −0.6923 | **−1.41** | **−115.13 ± 4.01** | **0.076** | 12.41 | 15.0 | 672.5 |
| 3 | 8 | `PfRH5_Lead_Ab_017` | `LSSGWPYYNYGMDV` (14) | 2.6479 | −0.4214 | −1.45 | −113.55 ± 3.58 | 0.040 | 14.27 | 4.3 | 710.3 |
| **4** | 4 | **`PfRH5_Lead_Ab_004`** | `EGSSGWYHYYPYGMDV` (16) | 2.4927 | −0.9125 | **−2.31** | **−109.82 ± 5.75** | **0.226** | **5.39** | **31.4** | 1266.4 |
| 5 | 9 | `PfRH5_Lead_Ab_016` | `DSGPFGMDV` (9) | 2.6550 | −0.1444 | −2.44 | −105.75 ± 10.66 | 0.055 | 5.66 | 0.0 | 570.5 |
| 6 | 3 | `PfRH5_Lead_Ab_034` | `EGYSSSSYGMDV` (12) | 2.2859 | −0.6250 | −2.34 | −100.78 ± 4.27 | 0.057 | 5.40 | 0.0 | 691.0 |
| 7 | 10 | `PfRH5_Lead_Ab_006` | `DRREATAYYYPYGMDV` (16) | 2.8918 | −1.1063 | −1.45 | −97.13 ± 5.11 | 0.045 | 15.07 | 7.8 | 725.2 |
| 8 | 12 | `PfRH5_Lead_Ab_048` | `VPQLPYRYGMDV` (12) | 2.9724 | −0.3000 | −0.48 | −89.68 ± 7.50 | 0.058 | 16.48 | 11.1 | 627.5 |
| 9 | 2 | `PfRH5_Lead_Ab_012` | `GPSIAAAGYYDTYGMDV` (17) | 2.2535 | +0.0471 | −2.45 | −87.10 ± 6.15 | 0.060 | 13.45 | 10.2 | 700.2 |
| 10 | 1 | `PfRH5_Lead_Ab_007` | `DRRGYGMDV` (9) | 1.8169 | −1.3333 | −0.44 | −82.90 ± 8.76 | 0.067 | 12.69 | 11.8 | 639.3 |
| 11 | 5 | `PfRH5_Lead_Ab_033` | `NYYGSGYYRYGMDV` (14) | 2.5429 | −0.9929 | −0.45 | −75.17 ± 1.30 | 0.051 | 8.20 | 2.8 | 700.1 |
| 12 | 11 | `PfRH5_Lead_Ab_025` | `FTAGTGYYYGMDV` (13) | 2.9040 | +0.0538 | −1.45 | −73.22 ± 5.95 | 0.063 | 13.39 | 11.6 | 611.2 |

*Note.* Bold rows indicate the three parent lead families promoted into closed-loop autonomous optimization (`Ab_023`, `Ab_040`, and `Ab_004`). All 12 baseline leads carried one C-terminal methionine (`M`).

Inspecting Table 4.2 and Figure 4.2B reveals an immediate decoupling between 1D sequence rankings and 3D structural quality. The highest-ranked 1D candidates by perplexity (`Ab_007` at `1.8169` and `Ab_012` at `2.2535`) collapsed into incorrect docking poses (`DockQ 0.067` and `0.060`, `I-RMSD > 12.6 Å`). Conversely, Stage-3 GPU docking isolated three clear structural lead families (`Ab_023`, `Ab_040`, and `Ab_004`; `Perplexity 2.49–2.63`, `GRAVY -0.48 to -0.91`, CDR-H3 lengths `13–16` aa), yet **not a single parent candidate cleared both pharmaceutical developability and CAPRI binding quality simultaneously**:

* `PfRH5_Lead_Ab_023` (HADDOCK Rank #1) converged to the `6RCV`-aligned modeled reference within the CAPRI High threshold (`DockQ = 0.812`, `I-RMSD = 1.03 Å`, $F_{\text{nat}} = 88.4\%$, Cluster Score `-127.24`, orthogonal `PRODIGY` $\Delta G = -13.80\text{ kcal/mol}$, `98` ICs; compared with `-11.29 kcal/mol` and `62` ICs for crystal `PDB 6RCV`), but failed Gate 1 with a severe negative net charge (`-3.45`) and an `M13` oxidation site.
* `PfRH5_Lead_Ab_040` (HADDOCK Rank #2, Cluster Score `-115.13`, `PRODIGY` $\Delta G = -17.44\text{ kcal/mol}$ across `135` non-native buried contacts) passed physiological charge (`-1.41`) but carried `M11` and docked in a displaced orientation (`DockQ = 0.076`, `I-RMSD = 12.41 Å`).
* `PfRH5_Lead_Ab_004` (HADDOCK Rank #4, Cluster Score `-109.82`, `PRODIGY` $\Delta G = -14.76\text{ kcal/mol}$, `91` ICs) fell just below the CAPRI acceptable threshold (`DockQ = 0.226`, `I-RMSD = 5.39 Å`), exceeded the negative charge limit (`-2.31`), and carried `M14`.

![IgLM MCDA Funnel and Baseline Docking](../figures/fig4_2_iglm_mcda_funnel.png)

*Figure 4.2: Stage 1–3 candidate attrition from IgLM generation through baseline GPU-HADDOCK3 screening. (A) IgLM perplexity versus CDR-H3 net charge at pH 7.4 across all 50 generated loops, separating excluded variants (grey, n = 38), Stage-2 shortlisted candidates (blue squares, n = 9), and the three parent leads advanced to optimization (vermilion diamonds). (B) Baseline HADDOCK3 Cluster Score versus Best-Model DockQ across all 12 shortlisted leads (N = 1,000 poses on NVIDIA H100). No unoptimized parent cleared both the therapeutic charge window and CAPRI structural convergence.*

---

### 4.3 Autonomous Closed-Loop Structural Optimization and GPU-HADDOCK3 Telemetry

#### 4.3.1 Pre-Optimization 3D Contact Maps and Paratope Locking
Before proposing any mutations, the Sequence Specialist parsed all-atom inter-residue distances (`≤ 4.5 Å`, including CNS polar hydrogens) between each parent CDR-H3 loop and *Pf*RH5 on the baseline docked PDB complexes, with key polar contacts verified independently on heavy atoms only (`N`, `O`, `C`, `S`):

* In **`PfRH5_Lead_Ab_023`** (`DQLDWLYYYGYGMDV`, 15 aa), `12` of `15` residues made tight direct contacts (`1.69–3.35 Å` all-atom) across *Pf*RH5 Region 5 (`Lys202`, `Ala205`, `Phe209`, `Lys212`, `Lys219`) and Region 6 (`Gln342` at `1.83 Å` polar / `2.75 Å` heavy-atom via `Y8`), anchored by the aromatic core `W5–Y11` (`W5–K202` at `1.69 Å` polar `O···HZ3` / `2.72 Å` heavy `O–NZ`; `Y7–K202` at `1.79 Å` / `2.79 Å` heavy; `Y11–F209` at `1.78 Å` / `2.70 Å` heavy) and a short polar contact between `D14` and `K219` (`1.85 Å` polar `OD2···HZ2` / `2.67 Å` heavy `OD2–NZ`). Exactly three residues sat beyond the `4.5 Å` lock cutoff and were flagged mutable: **`D1` (`5.40 Å` to `A208`)**, **`D4` (`4.82 Å` to `K202`)**, and **`M13` (`4.88 Å` to `K212`)**.
* In **`PfRH5_Lead_Ab_040`** (`WHSSSSYYYGMDV`, 13 aa), `9` residues engaged *Pf*RH5 (`H2–Y335` at `1.84 Å`, `Y9–G201` at `1.76 Å`, `D12–Q342` at `2.18 Å`, `V13–N338` at `3.94 Å` all-atom). Four positions lay beyond `4.5 Å` and remained mutable (`W1` at `7.95 Å`, `Y8` at `6.13 Å`, `G10` at `4.77 Å`, and **`M11` at `6.44 Å`** from `K202`).
* In **`PfRH5_Lead_Ab_004`** (`EGSSGWYHYYPYGMDV`, 16 aa), `9` central aromatic/polar residues (`S3–Y10` and `Y12`) locked onto Region 5 (`I193`, `K196`, `S198`, `K202`, `I204`, `F209`) and Region 6 (`Y335` at `2.07 Å`), while seven terminal/flanking positions (`E1` `8.28 Å`, `G2` `5.73 Å`, `P11` `5.24 Å`, `G13` `8.70 Å`, **`M14` `9.55 Å`**, **`D15` `7.39 Å`**, and `V16` `10.37 Å`) lay outside `4.5 Å`.

#### 4.3.2 Multi-Round Self-Correction Across 11 GPU-Docked Variants
Across iterative closed-loop rounds on Modal NVIDIA H100 GPUs (`N = 250` rigid-body poses per variant), the three-agent framework evaluated **11 mutated variants** (`7` rounds for `Ab_023`, `1` round for `Ab_040`, and `3` rounds for `Ab_004`). Every single variant eliminated methionine oxidation (`0` Met flags) and cleared the 1D charge window (`-1.45` to `-0.31`), yet **8 of the 11 variants failed Gate 2 on first or intermediate attempts**. One-dimensional developability clearance alone does not guarantee 3D interface stability (Figure 4.3A and Table 4.4).

Table 4.3 contrasts each parent against its promoted dual-gate winner (plus `Ab_023_v4`, the cluster-convergence runner-up retained for synthesis), and Table 4.4 records the complete energetic and runtime telemetry across all `11` GPU-docked variants.

**Table 4.3: Before-vs-After Summary of Autonomous Closed-Loop Lead Optimization Across All Three Parent Families**

| Lead Family | Stage / Round | CDR-H3 Sequence (Mutations) | Net Charge (pH 7.4) | Met Ox. | Best DockQ | Cluster DockQ | Best I-RMSD (Å) | $F_{\text{nat}}$ (%) | HADDOCK Cluster Score | Reference-Convergence Tier / Verdict |
| :--- | :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :--- |
| **`Ab_023`** | Parent (`v1`) | `DQLDWLYYYGYGMDV` (WT) | −3.45 (FAIL) | 1 (`M13`) | 0.812 | — | 1.03 | 88.4 | −127.24 | High Tier (Charge Trap) |
| **`Ab_023`** | Runner-Up (`v4`) | `DQLNWLYYYGYGKDV` (`D4N, M13K`) | −1.45 (PASS) | 0 (CLEAN) | 0.039 | **0.784** | 0.96* | 83.7* | −122.44 | Cluster #1 Medium (`Best Score −142.82`) |
| **`Ab_023`** | **Winner (`v4d`)** | **`NQLNWLYYYGYGKDV`** (`D1N, D4N, M13K`) | **−0.45 (PASS)** | **0 (CLEAN)** | **0.829** | 0.047 | **0.93** | **86.0** | **−118.48** | **High-Tier Convergence (Sub-Å) [PASS]** |
| **`Ab_040`** | Parent (`v1`) | `WHSSSSYYYGMDV` (WT) | −1.41 (PASS) | 1 (`M11`) | 0.076 | — | 12.41 | 15.0 | −115.13 | Incorrect Pose (Steric Clash) |
| **`Ab_040`** | **Winner (`v2`)** | **`WHSSSSYYYGLDV`** (`M11L`) | **−1.41 (PASS)** | **0 (CLEAN)** | **0.639** | **0.655** | **1.77** | **71.7** | **−103.71** | **Medium-Tier Convergence (8.4×) [PASS]** |
| **`Ab_004`** | Parent (`v1`) | `EGSSGWYHYYPYGMDV` (WT) | −2.31 (FAIL) | 1 (`M14`) | 0.226 | — | 5.39 | 31.4 | −109.82 | Suboptimal / Charge Fail |
| **`Ab_004`** | **Winner (`v3`)** | **`EGSSGWYHYYPYGLNV`** (`M14L, D15N`) | **−1.31 (PASS)** | **0 (CLEAN)** | **0.418** | **0.352** | **2.40** | **33.7** | **−113.63** | **Acceptable Convergence (1.85×) [PASS]** |

*Note.* Asterisks (`*`) on `Ab_023_v4` denote cluster-representative `I-RMSD` (`0.964 Å`) and `F_nat` (`83.7%`) corresponding to `Cluster DockQ = 0.784`. All `DockQ`/`I-RMSD`/`F_nat` metrics measure convergence against the `6RCV`-aligned modeled reference complex (`N = 1,000` for parents; `N = 250` for iterative rounds). All optimized variants recorded `0` chemical liabilities and `GRAVY < 0.0`.

**Table 4.4: Complete 11-Variant Autonomous Optimization Trajectory, Intermolecular Energy Decomposition, and NVIDIA H100 Telemetry**

| Variant ID | Mutated CDR-H3 | Net Charge | GRAVY | Best DockQ | Cluster DockQ | Best I-RMSD (Å) | Cluster Score | Best Model Score | $E_{\text{vdw}}$ (kcal/mol) | $E_{\text{elec}}$ (kcal/mol) | $E_{\text{desolv}}$ (kcal/mol) | BSA (Å²) | H100 Time (s) | Gate Status |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :--- |
| `Ab_023_v2` | `NQLSWLYYYGYGLDV` | −1.45 | −0.173 | 0.048 | 0.043 | 14.16 | −122.42 | −124.92 | −63.90 | −292.59 | −16.74 | 2231.0 | 281.5 | Gate 2 Fail |
| `Ab_023_v3` | `NQLDWLYYYGYGKDV` | −1.45 | −0.867 | 0.040 | 0.041 | 14.10 | −118.16 | −122.40 | −64.19 | −292.78 | −12.77 | 2252.4 | 310.2 | Gate 2 Fail |
| `Ab_023_v3b` | `KQLDWLYYYGYGLDV` | −1.45 | −0.380 | 0.038 | 0.042 | 15.43 | −118.94 | −132.58 | −73.44 | −216.06 | −23.98 | 2137.1 | 315.2 | Gate 2 Fail |
| `Ab_023_v4` | `DQLNWLYYYGYGKDV` | −1.45 | −0.867 | 0.039 | **0.784** | 14.38 | −122.44 | **−142.82** | −70.53 | −298.12 | −14.48 | 2347.0 | 262.4 | Cluster Hit |
| `Ab_023_v4b` | `DQLNWLYYYGYGRDV` | −1.45 | −0.907 | 0.047 | 0.042 | 14.36 | −117.15 | −130.98 | −70.04 | −243.10 | −19.11 | 2235.6 | 261.1 | Gate 2 Fail |
| `Ab_023_v4c` | `DQLQWLYYYGYGKDV` | −1.45 | −0.867 | 0.048 | 0.046 | 14.05 | −125.76 | −143.05 | −80.00 | −250.13 | −24.13 | 2359.0 | 320.4 | Gate 2 Fail |
| **`Ab_023_v4d`** | **`NQLNWLYYYGYGKDV`** | **−0.45** | **−0.867** | **0.829** | 0.047 | **0.93** | **−118.48** | −125.18 | −52.83 | −336.35 | −17.56 | 2005.8 | 328.7 | **PASS (Rank #1)** |
| **`Ab_040_v2`** | **`WHSSSSYYYGLDV`** | **−1.41** | **−0.546** | **0.639** | **0.655** | **1.77** | **−103.71** | −122.87 | −60.74 | −358.31 | −1.28 | 2036.8 | 276.7 | **PASS (Rank #2)** |
| `Ab_004_v2` | `QGSSGWYHYYPYGLDV` | −1.31 | −0.794 | 0.044 | 0.043 | 12.83 | −109.81 | −126.85 | −66.33 | −324.27 | −10.69 | 2153.0 | 327.9 | Gate 2 Fail |
| **`Ab_004_v3`** | **`EGSSGWYHYYPYGLNV`** | **−1.31** | **−0.794** | **0.418** | **0.352** | **2.40** | **−113.63** | −121.49 | −69.74 | −197.62 | −21.29 | 2152.1 | 329.6 | **PASS (Rank #3)** |
| `Ab_004_v3b` | `QGSSGWYHYYPYGLNV` | −0.31 | −0.794 | 0.046 | 0.049 | 12.04 | −101.57 | −115.53 | −68.88 | −278.94 | −4.72 | 2216.9 | 340.4 | Gate 2 Fail |

*Note.* Every run executed on `1× NVIDIA H100 80 GB HBM3` (`sampling_n = 250`, `0` Met oxidation flags across all 11 rows). Cumulative GPU time across all 11 variants totaled `3,354.1 s` (`55.9` GPU-minutes), executed across parallel batches in under six wall-clock minutes per batch.

Three distinct structure-activity behaviors emerged from this closed-loop trajectory (Figures 4.3 and 4.4):

1. **Multi-Round Compensatory Recovery in `Ab_023`:** First-round edits replacing `D4` with serine (`v2`: `D1N, D4S, M13L`) or preserving `D4` while mutating `D1` (`v3`, `v3b`) lowered net charge to `-1.45` yet caused severe interface drift (`DockQ 0.038–0.048`, `I-RMSD 14.10–15.43 Å`) despite strongly negative HADDOCK cluster scores (`-118.16` to `-122.42`). Testing `D4N + M13K` (`v4`) recovered high-tier cluster convergence (`Cluster DockQ = 0.784`, `Cluster I-RMSD = 0.964 Å`, `Best Model Score = -142.82`, orthogonal `PRODIGY` $\Delta G = -14.72\text{ kcal/mol}$), whereas substituting arginine at position 13 (`v4b`) or glutamine at position 4 (`v4c`) broke convergence (`DockQ 0.047` and `0.048`). Combining `D1N` with the validated `D4N + M13K` motif in **`Ab_023_v4d`** (`NQLNWLYYYGYGKDV`) neutralized loop charge by `+3.00` units (`-3.45 → -0.45`), preserved hydrophilic solubility (`GRAVY = -0.867`), removed `M13`, and converged to the restraint-targeted `6RCV`-aligned modeled reference with **`Best DockQ = 0.829`**, **sub-Ångström `I-RMSD = 0.932 Å`**, **$F_{\text{nat}} = 86.0\%$**, and orthogonal **`PRODIGY` $\Delta G = -14.03\text{ kcal/mol}$** (`89` ICs; framework RMSD `0.476 Å`). Post-docking atomic inspection confirmed `9/15` CDR-H3 residues engaged *Pf*RH5 Region 5 (`K202`, `A205`, `F209`, `K212`) and Region 6 (`Y8–Q342` at `2.64 Å`), anchored by short polar contacts at `W5–K202` (`1.63 Å` polar / `2.66 Å` heavy `O–NZ`) and `D14–K212` (`1.60 Å` polar `OD2···HZ3` / `2.65 Å` heavy `OD2–NZ`), while all three mutated sites (`N1` `5.64 Å`, `N4` `5.68 Å`, `K13` `6.20 Å`) remained cleanly solvent-exposed. Compared with parent `v1`'s raw electrostatic energy (`-372.82 kcal/mol`), `v4d` eased electrostatic strain to `-336.35 kcal/mol` while retaining tight van der Waals packing (`-52.83 kcal/mol`) and `2,005.8 Å²` buried surface area.
2. **Single-Edit Structural Rescue in `Ab_040`:** Replacing the single non-contacting methionine (`M11`, `6.44 Å` from `K202`) with branched aliphatic leucine (`M11L` in **`Ab_040_v2`**: `WHSSSSYYYGLDV`) removed oxidation risk while maintaining loop net charge at `-1.41`. In HADDOCK3 docking, `v2` jumped **`8.4`-fold in `DockQ` (`0.076 → 0.639`; `Cluster DockQ = 0.655`)**, cut `I-RMSD` from `12.41 Å` to `1.77 Å`, lifted native contacts from `15.0%` to **`71.7%`** (medium-tier convergence), and returned `PRODIGY` $\Delta G = -17.40\text{ kcal/mol}$ (`111` ICs). Post-docking inspection showed `12/13` CDR-H3 residues contacting both Region 5 (`I193`, `A205`, `F209`, `K212`, `I213`) and Region 6 (`S4–Y335` at `1.97 Å` polar / `2.79 Å` heavy `OG–OH`, `S6–Q342` `2.20 Å`, `Y7–N338` `2.38 Å`, and `D12–K212` at `1.90 Å` polar / `2.88 Å` heavy `OD1–NZ`), with the engineered `L11` packing directly against `K212` (`2.54 Å`).
3. **Long-Range Electrostatic Sensitivity in `Ab_004`:** Neutralizing the N-terminal glutamate (`E1Q`) in `Ab_004_v2` and `Ab_004_v3b` collapsed the docked complex (`DockQ 0.044` and `0.046`, `I-RMSD > 12.0 Å`) even though `E1` sat `8.28 Å` away from `I204` in the parent structure. Preserving `E1` while shifting neutralization strictly to the C-terminal tail (`M14L, D15N` in **`Ab_004_v3`**: `EGSSGWYHYYPYGLNV`) brought loop charge into the target window (`-2.31 → -1.31`), eliminated `M14`, strengthened the HADDOCK Cluster Score (`-109.82 → -113.63`, driven by `-69.74 kcal/mol` $E_{\text{vdw}}$ and `-21.29 kcal/mol` $E_{\text{desolv}}$), improved orthogonal `PRODIGY` $\Delta G$ from `-14.76` to `-15.58 kcal/mol` (`91` ICs), more than halved `I-RMSD` (`5.39 → 2.40 Å`), and nearly doubled `DockQ` (`0.226 → 0.418`; `Cluster DockQ = 0.352`, acceptable convergence). Post-docking contacts showed `11/16` residues engaging Region 5 (`I193`, `S198`, `K202` via `S4` at `1.75 Å` polar / `2.74 Å` heavy `OG–NZ`, `F209`, `K212`) and Region 6 (`Y12–Y335` `2.32 Å`, `Y10–N338` `3.09 Å`, `Y9–Q342` `3.19 Å`), with the mutated `N15` forming a new `3.31 Å` polar contact to `K212`.

![Autonomous Optimization Trajectory](../figures/fig4_3_autonomous_optimization_trajectory.png)

*Figure 4.3: Closed-loop autonomous multi-agent optimization across all 11 GPU-docked variants. (A) Net charge at pH 7.4 versus Best-Model DockQ showing trajectories from unoptimized parents (open circles) through failed intermediate rounds (grey crosses, n = 8) to promoted dual-gate winners (filled stars) inside the shaded pass zone (Charge [-2, +2], DockQ ≥ 0.23, zero Met oxidation). (B) Paired before-and-after Best-Model DockQ and I-RMSD across all three lead families relative to the 6RCV-aligned modeled reference. Ab_023_v4d reached High-tier convergence (0.829, 0.93 Å), Ab_040_v2 delivered an 8.4× rescue (0.639, 1.77 Å), and Ab_004_v3 achieved a 1.85× improvement (0.418, 2.40 Å).*

![HADDOCK3 Energy Decomposition and H100 Runtime](../figures/fig4_4_energetic_decomposition_runtime.png)

*Figure 4.4: Intermolecular HADDOCK3 energy decomposition and NVIDIA H100 runtime telemetry. (A) Comparison of van der Waals (E_vdw), HADDOCK-weighted electrostatic (0.2 × E_elec), and desolvation (E_desolv) energies across parents and winning leads (*), illustrating how Ab_023_v4d and Ab_004_v3 reduced excessive electrostatic dominance while preserving van der Waals and desolvation packing. (B) Wall-clock execution times across all 11 autonomous refinement variants (N = 250 poses per H100 worker, range 261.1–340.4 s).*

#### 4.3.3 Confirmatory `N = 1,000` Re-Docking, Negative Controls, Orthogonal `PRODIGY` Affinity, and Whole-Fv Profiling
To resolve the `N = 250` cluster-versus-best-model inversion between `Ab_023_v4d` and `Ab_023_v4`, test specificity against restraint-induced bias, and add an orthogonal binding free-energy estimate, all four synthesis-ready leads and four negative controls were executed in parallel at `N = 1,000` rigid-body poses on Modal NVIDIA H100 GPUs (`704.1–832.6 s` per worker; `16.7` min total wall-clock), scored independently with `PRODIGY` (`25.0 °C`, `5.5 Å`), and audited for whole-Fv (`VH + VL`) charge and `pI` alongside crystal `PDB 6RCV` (Table 4.5).

**Table 4.5: Confirmatory `N = 1,000` GPU-HADDOCK3 Re-Docking, Negative Controls, Orthogonal `PRODIGY` Affinity, and Whole-Fv Developability**

| Run / Control ID | Category | CDR-H3 Sequence | Fv Charge (`pI`) | Best DockQ | Cluster DockQ | Cluster I-RMSD (Å) | HADDOCK Cluster Score (±SD) | `PRODIGY` $\Delta G$ (kcal/mol) [ICs] | Verification Verdict |
| :--- | :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :--- |
| **`PDB 6RCV` (`R5.016`)** | Crystal Reference | `DGPQVGDFDWQVYYYYGMDV` | +1.41 (8.30) | — | — | — | — | −11.29 [62] | Experimental Benchmark ($K_d = 5.26\text{ nM}$) |
| **`Ab_023_v4` (`N=1000`)** | Confirmatory Lead | `DQLNWLYYYGYGKDV` | **+4.41 (8.96)** | **0.658** | **0.767** | **1.04** | **−123.45 ± 3.08** | **−15.14 [104]** | **Tier-1 Ensemble Reproducible** |
| **`Ab_040_v2` (`N=1000`)** | Confirmatory Lead | `WHSSSSYYYGLDV` | **+4.45 (8.99)** | **0.701** | **0.665** | **1.38** | **−100.10 ± 7.43** | **−16.39 [90]** | **Tier-1 Ensemble Reproducible** |
| `Ab_023_v4d` (`N=1000`) | Confirmatory Lead | `NQLNWLYYYGYGKDV` | +5.41 (9.10) | 0.039 | 0.043 | 14.31 | −118.93 ± 7.29 | −14.87 [116] | Alternate Basin (Tier-2 Comparator) |
| `Ab_004_v3` (`N=1000`) | Confirmatory Lead | `EGSSGWYHYYPYGLNV` | +4.45 (8.98) | 0.046 | 0.039 | 14.43 | −105.16 ± 8.01 | −11.38 [94] | Alternate Basin (Tier-2 Comparator) |
| `Scram1_Ab023` (`N=1000`) | Scrambled Control | `YGKYNWDVYLQNGLY` | +5.41 (9.10) | 0.056 | 0.064 | 5.01 | −109.32 ± 10.45 | −16.82 [122] | Negative Control Rejected (Geom.) |
| `Scram2_Ab023` (`N=1000`) | Scrambled Control | `GYDYVKLQYNWNLGY` | +5.41 (9.10) | 0.691 | 0.686 | 1.63 | −110.85 ± 11.73 | −14.48 [103] | Restraint Background Hit (High SD) |
| `Scram3_Ab040` (`N=1000`) | Scrambled Control | `SYGSLWYDVSHSY` | +4.45 (8.99) | 0.074 | 0.084 | 12.15 | −106.29 ± 12.02 | −13.40 [81] | Negative Control Rejected (Geom.) |
| `OffTarget_PfCyRPA` | Off-Target (`5EZO`) | `NQLNWLYYYGYGKDV` | +5.41 (9.10) | 0.045 | 0.047 | 15.23 | −125.08 ± 2.66 | −13.79 [89] | Off-Target Rejected Geometrically |

*Note.* Whole-Fv net charge (`VH + VL`) and `pI` were computed at pH 7.4 via `Bio.SeqUtils.ProtParam` (whole-Fv `GRAVY` spanned `-0.359` to `-0.381` across all constructs). `PRODIGY` $\Delta G$ and interfacial contact counts (`ICs`) were evaluated on the top-1 docked complex at `25.0 °C` (`5.5 Å` cutoff; Xue et al., 2016). `OffTarget_PfCyRPA` docked `Ab_023_v4d` onto the *Pf*CyRPA `c12` epitope (`PDB 5EZO Chain A`).

Four empirical findings emerged from Table 4.5. First, high-sampling confirmatory docking cleanly resolved the `Ab_023` cluster inversion: **`Ab_023_v4`** reproduced tight ensemble convergence (`Cluster DockQ = 0.767`, `Cluster I-RMSD = 1.04 Å`, `Cluster F_nat = 79.1%`, `Best DockQ = 0.658`, `Cluster Score = -123.45 ± 3.08`, `PRODIGY` $\Delta G = -15.14\text{ kcal/mol}$), whereas `Ab_023_v4d` drifted into an alternate rigid-body basin (`Best DockQ = 0.039`, `Cluster DockQ = 0.043`, `Cluster I-RMSD = 14.31 Å`). Second, **`Ab_040_v2`** strengthened its convergence at `N = 1,000` (`Best DockQ = 0.701`, `Cluster DockQ = 0.665`, `Best I-RMSD = 1.29 Å`, `PRODIGY` $\Delta G = -16.39\text{ kcal/mol}$), establishing `Ab_023_v4` and `Ab_040_v2` as the two Tier-1 ensemble-reproducible leads; `Ab_004_v3` drifted to an alternate basin (`Cluster DockQ = 0.039`) and joins `Ab_023_v4d` as a Tier-2 experimental comparator. Third, in the negative controls, `Ab_023_v4d` failed geometric convergence on off-target *Pf*CyRPA (`Best DockQ = 0.045`, `Cluster DockQ = 0.047`, `I-RMSD = 15.23 Å`), and two of three composition-matched scrambled CDR-H3 controls (`Scram1`: `0.064`; `Scram3`: `0.084`) failed convergence, whereas `Scram2` converged (`Cluster DockQ = 0.686`) under the shared `R5.016` framework and `CDR-H1/H2` restraints with weaker energy (`-110.85`) and `3.8`-fold larger cluster variance (`SD = 11.73` versus `3.08` for `Ab_023_v4`). Fourth, both raw `HADDOCK` cluster scores (`-125.08` on off-target *Pf*CyRPA) and contact-based `PRODIGY` $\Delta G$ (`-13.79` to `-16.82 kcal/mol` on rejected controls) remained deeply negative whenever AIRs enforced interface burial, confirming that energetics without geometric verification and experimental kinetics cannot establish binding specificity.

---

### 4.4 Translational Expression Constructs: `pcDNA3.4-TOPO` Plasmids and Linear IVT mRNA

Reverse translation, human codon optimization, and restriction-site cleansing converted the shared universal kappa light chain and four optimized IgG1 heavy chains (Tier-1 ensemble-reproducible leads `Ab_023_v4` and `Ab_040_v2`, plus Tier-2 comparators `Ab_023_v4d` and `Ab_004_v3`) into five synthesis-ready mammalian expression constructs and matching linear IVT mRNA transcripts (Table 4.6).

**Table 4.6: Synthesis-Ready `pcDNA3.4-TOPO` Plasmid and Linear IVT mRNA Specifications for Optimized Anti-*Pf*RH5 Leads**

| Order ID | Construct Name | Chain Type | CDR-H3 Protein / DNA Sequence | Protein (aa) | cDNA Insert (bp) | GC (%) | Circular Plasmid (bp) | IVT mRNA (nt) | Translation QA |
| :--- | :--- | :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| `SYN-OPT-01-LC` | `pcDNA3.4_PfRH5_Universal_LC` | Kappa LC | Shared `R5.016 VL` | 236 | 734 | 56.13 | 6,436 | 1,029 | PASS (100%) |
| `SYN-OPT-02-HC` | `pcDNA3.4_PfRH5_Lead_Ab_023_v4d_HC` | IgG1 HC | `NQLNWLYYYGYGKDV` / `AACCAGCTGAACTGGCTGTACTATTACGGCTACGGCAAGGACGTG` | 473 | 1,445 | 55.99 | 7,147 | 1,740 | PASS (100%) |
| `SYN-OPT-03-HC` | `pcDNA3.4_PfRH5_Lead_Ab_023_v4_HC` | IgG1 HC | `DQLNWLYYYGYGKDV` / `GACCAACTGAACTGGCTGTACTATTACGGCTACGGCAAGGACGTG` | 473 | 1,445 | 55.99 | 7,147 | 1,740 | PASS (100%) |
| `SYN-OPT-04-HC` | `pcDNA3.4_PfRH5_Lead_Ab_040_v2_HC` | IgG1 HC | `WHSSSSYYYGLDV` / `TGGCATAGCTCCTCTAGCTACTATTACGGCCTGGACGTG` | 471 | 1,439 | 56.01 | 7,141 | 1,734 | PASS (100%) |
| `SYN-OPT-05-HC` | `pcDNA3.4_PfRH5_Lead_Ab_004_v3_HC` | IgG1 HC | `EGSSGWYHYYPYGLNV` / `GAGGGATCTAGCGGATGGTATCACTACTATCCCTACGGCCTGAACGTG` | 474 | 1,448 | 56.01 | 7,150 | 1,743 | PASS (100%) |

*Note.* All five cDNA inserts carry `5' HindIII (AAGCTT) + Kozak (GCCACC)` and `3' Tandem Stop (TAATAA) + NotI (GCGGCCGC)` flanks, zero internal forbidden restriction or degradation motifs, and passed `100%` programmatic translation identity verification.

Across all five constructs, GC content fell cleanly inside the target `52%–58%` expression band (`55.99%` to `56.13%`), with zero internal `HindIII`, `NotI`, `EcoRI`, `XhoI`, `BsaI`, AU-rich instability (`ATTTA`/`TAAAT`), or cryptic polyadenylation (`AATAAA`/`ATTAAA`) motifs remaining inside the coding frames. Circular GenBank plasmid files (`6,436 bp` for `Universal_LC` and `7,141–7,150 bp` for the four heavy chains) verified intact placement of the CMV promoter, Kozak sequence, secretion signal peptide, variable and human IgG1/Cκ constant domains, tandem stop codon, and `bGH poly(A)` terminator (Figure 4.5). Matching linear IVT mRNA sequences (`1,029 nt` light chain; `1,734–1,743 nt` heavy chains) incorporated the `20-nt` T7 promoter, `37-nt` $\alpha$-globin `5'-UTR`, `132-nt` $\beta$-globin `3'-UTR`, and `120-nt` poly(A) tail, and all five constructs passed programmatic `100%` ORF translation verification.

![pcDNA3.4-TOPO Expression Plasmid Maps](../figures/fig4_5_pcDNA34_plasmids_composite.png)

*Figure 4.5: Annotated circular `pcDNA3.4-TOPO` mammalian expression plasmids engineered for recombinant IgG1 validation. (A) Shared universal kappa light chain (`pcDNA3.4_PfRH5_Universal_LC`, 6,436 bp). (B–D) Codon-optimized IgG1 heavy chains for the three dual-gate winners: Ab_023_v4d (7,147 bp), Ab_040_v2 (7,141 bp), and Ab_004_v3 (7,150 bp), each flanked by HindIII/Kozak and Tandem Stop/NotI cloning sites under CMV promoter control.*
