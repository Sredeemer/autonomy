#!/usr/bin/env python3
"""
export_top_leads.py

Filters the top 10 primary leads and 2 reserve alternates from
notebook/iglm_pf_rh5_candidates.csv, pairs each candidate VH with the
wild-type R5.016 VL (107 AA), and exports both:
  1. notebook/top10_leads.csv
  2. notebook/top10_leads.fasta
"""

import os
import re
import pandas as pd
from Bio.SeqUtils.ProtParam import ProteinAnalysis

# Path configuration
BASE_DIR = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
INPUT_CSV = os.path.join(BASE_DIR, "notebook", "iglm_pf_rh5_candidates.csv")
OUTPUT_CSV = os.path.join(BASE_DIR, "notebook", "top10_leads.csv")
OUTPUT_FASTA = os.path.join(BASE_DIR, "notebook", "top10_leads.fasta")

# Constant Wild-Type Light Chain (107 AA)
R5_016_VL_WT = (
    "AIRMTQSPSTLSASVGDRVTITCRASQSINTWLAWYQQKPGKAPNLLIS"
    "KASSLESGVPSRFSGSGSGTEFTLTISSLQPDDFATYFCQQYNSYLYTF"
    "GQGTKVEIR"
)

# Standard flexible linker for scFv construct: (GGGGS)3
SCFV_LINKER = "GGGGSGGGGSGGGGS"

# Target selection mapping: Original Rank -> Role
SELECTED_RANKS = [
    (1, "Primary Lead"),
    (4, "Primary Lead"),
    (5, "Primary Lead"),
    (7, "Primary Lead"),
    (8, "Primary Lead"),
    (9, "Primary Lead"),
    (10, "Primary Lead"),
    (11, "Primary Lead"),
    (12, "Primary Lead"),
    (19, "Primary Lead"),
    (20, "Reserve Alternate"),
    (21, "Reserve Alternate"),
]

def main():
    print(f"Reading candidates from: {INPUT_CSV}")
    df_raw = pd.read_csv(INPUT_CSV)
    
    # Assert expected VL length
    assert len(R5_016_VL_WT) == 107, f"Expected 107 AA for VL, got {len(R5_016_VL_WT)}"
    
    rows = []
    fasta_records = []
    
    rank_counter = 1
    for orig_rank, role in SELECTED_RANKS:
        match = df_raw[df_raw["Rank"] == orig_rank]
        if match.empty:
            raise ValueError(f"Could not find Rank {orig_rank} in input CSV.")
        row = match.iloc[0]
        
        cdrh3 = row["CDRH3_Sequence"]
        vh_seq = row["Full_VH_Sequence"]
        cand_id = row["Candidate_ID"]
        ppl = float(row["Perplexity"])
        log_lik = float(row["Log_Likelihood"])
        
        # Calculate biophysical parameters for CDRH3
        pa_cdrh3 = ProteinAnalysis(cdrh3)
        gravy = round(pa_cdrh3.gravy(), 4)
        charge = round(pa_cdrh3.charge_at_pH(7.4), 2)
        
        # Verify developability flags
        assert not re.search(r"N[^P][ST]", cdrh3), f"N-glyc found in {cand_id}"
        assert cdrh3.count("C") % 2 == 0, f"Unpaired C found in {cand_id}"
        assert not re.search(r"Y{4,}", cdrh3), f"Poly-Y found in {cand_id}"
        assert gravy <= 0.50, f"High GRAVY found in {cand_id}"
        
        # Form scFv sequence: VH - Linker - VL
        scfv_seq = f"{vh_seq}{SCFV_LINKER}{R5_016_VL_WT}"
        
        rows.append({
            "Rank": rank_counter,
            "Original_Rank": orig_rank,
            "Candidate_ID": cand_id,
            "Role": role,
            "CDRH3_Sequence": cdrh3,
            "CDRH3_Length": len(cdrh3),
            "Log_Likelihood": log_lik,
            "Perplexity": ppl,
            "CDRH3_GRAVY": gravy,
            "CDRH3_Net_Charge_pH7.4": charge,
            "Full_VH_Sequence": vh_seq,
            "VL_Sequence": R5_016_VL_WT,
            "scFv_Sequence": scfv_seq
        })
        
        # FASTA entry - Section 1: VH
        header_vh = (
            f">Rank{rank_counter:02d}_{cand_id}_VH|OrigRank_{orig_rank:02d}|Role_{role.replace(' ', '_')}"
            f"|CDRH3_{cdrh3}|CDRH3Len_{len(cdrh3)}|PPL_{ppl:.4f}"
        )
        fasta_records.append((header_vh, vh_seq))
        
        rank_counter += 1
        
    df_out = pd.DataFrame(rows)
    df_out.to_csv(OUTPUT_CSV, index=False)
    print(f"Successfully wrote {len(df_out)} rows to: {OUTPUT_CSV}")
    
    # Write FASTA file with VH entries, constant VL, and paired multimers
    with open(OUTPUT_FASTA, "w") as f:
        # Part A: Heavy chains
        f.write("; ==========================================================================\n")
        f.write("; Section 1: Heavy Chain Variable Domains (VH)\n")
        f.write("; ==========================================================================\n")
        for header, seq in fasta_records:
            f.write(f"{header}\n{seq}\n")
            
        # Part B: Constant Light chain
        f.write("\n; ==========================================================================\n")
        f.write("; Section 2: Shared Constant Wild-Type Light Chain (R5.016 VL, 107 AA)\n")
        f.write("; ==========================================================================\n")
        f.write(">R5.016_VL_WT|Chain_L|Length_107AA\n")
        f.write(f"{R5_016_VL_WT}\n")
        
        # Part C: Paired Two-Chain Multimers (AlphaFold / ColabFold format)
        f.write("\n; ==========================================================================\n")
        f.write("; Section 3: Paired Multimer Chains (ColabFold / AlphaFold-Multimer format)\n")
        f.write("; ==========================================================================\n")
        for r in rows:
            f.write(f">Rank{r['Rank']:02d}_{r['Candidate_ID']}_Fv_Multimer|VH_and_VL\n")
            f.write(f"{r['Full_VH_Sequence']}:{R5_016_VL_WT}\n")
            
        # Part D: Single-Chain Fv (scFv)
        f.write("\n; ==========================================================================\n")
        f.write("; Section 4: Single-Chain Fv Constructs (VH - (GGGGS)3 - VL)\n")
        f.write("; ==========================================================================\n")
        for r in rows:
            f.write(f">Rank{r['Rank']:02d}_{r['Candidate_ID']}_scFv|Linker_(GGGGS)3\n")
            f.write(f"{r['scFv_Sequence']}\n")
            
    print(f"Successfully wrote FASTA sets to: {OUTPUT_FASTA}")

if __name__ == "__main__":
    main()
