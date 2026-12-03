"""
superimpose_and_score.py
========================
Superimpose all 12 candidate ABB3 Fv structures onto the 6RCV crystal reference frame,
assemble Fv–PfRH5 complexes, and score each with PRODIGY (ΔG / Kd) and FreeSASA (BSA).

Reference structure: notebook/6rcv-PfRH5.pdb
  Chain A → PfRH5 antigen (residues 144–500)
  Chain E → R5.016 VH (residues 1–127: Fv portion; 128–232: CH1, discarded)
  Chain D → R5.016 VL (residues 1–107: Fv portion; 108–210: CL, discarded)

Candidates: data/generated/fv_pdbs/abb3/Rank*_Fv_ABB3.pdb
  Chain H → Candidate VH (118 residues, sequential 0–117)
  Chain L → Candidate VL (107 residues, sequential 118–224)

Output:
  data/generated/complexes/Rank*_complex.pdb   (12 assembled complex PDBs)
  data/generated/superimposition_scores.csv     (ranked scoring table)
"""

import os
import copy
import subprocess
import glob
import re
import tempfile

import pandas as pd
import freesasa
from Bio.PDB import PDBParser, PDBIO, Superimposer, Structure, Model, Chain as PDBChain
from Bio.SeqUtils import seq1

# ---------------------------------------------------------------------------
# Paths
# ---------------------------------------------------------------------------
REF_PDB          = "notebook/6rcv-PfRH5.pdb"
ABB3_DIR         = "data/generated/fv_pdbs/abb3"
STRUCT_SUMMARY   = "data/generated/fv_pdbs/structure_summary.csv"
COMPLEX_DIR      = "data/generated/complexes"
OUTPUT_CSV       = "data/generated/superimposition_scores.csv"
PRODIGY_BIN      = ".venv/bin/prodigy"

# 6RCV chain IDs
REF_AG_CHAIN  = "A"   # PfRH5 antigen
REF_VH_CHAIN  = "E"   # R5.016 VH (full Fab heavy; we trim to Fv)
REF_VL_CHAIN  = "D"   # R5.016 VL (full Fab light; we trim to Fv)

# ABB3 candidate chain IDs
CAND_VH_CHAIN = "H"
CAND_VL_CHAIN = "L"

# Conserved sequence motifs that bracket CDRH3 in VH
FR3_END_MOTIF   = "TAVYYCAR"   # last residues of FR3; CDRH3 starts immediately after
FR4_START_MOTIF = "WGQGTTVTVSS"  # entire FR4 sequence

# Conserved VL motif marking the end of VL (last residue of VL FR4)
VL_END_MOTIF    = "FGQGTKVEIR"   # end of VL Fv; CL constant starts after

# CH1 boundary in reference VH (Chain E); Fv ends with WGQGTTVTVSS
VH_FV_END_MOTIF = "WGQGTTVTVSS"


# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------

def get_std_residues(chain):
    """Return only ATOM (non-HETATM, non-insertion) residues."""
    return [r for r in chain.get_residues() if r.id[0] == " " and r.id[2] == " "]


def residues_to_seq(residues):
    """Convert a list of Bio.PDB residues to a 1-letter AA string."""
    return "".join(seq1(r.resname) for r in residues)


def get_ca(residue):
    """Return the Cα atom of a residue, or None if missing."""
    return residue["CA"] if "CA" in residue else None


def find_motif_end(seq, motif):
    """Return the index ONE PAST the end of `motif` in `seq`, or None."""
    idx = seq.find(motif)
    return None if idx == -1 else idx + len(motif)


def find_motif_start(seq, motif):
    """Return the start index of `motif` in `seq`, or None."""
    idx = seq.find(motif)
    return None if idx == -1 else idx


# ---------------------------------------------------------------------------
# Step 1: Load & trim the reference Fv from 6RCV
# ---------------------------------------------------------------------------

def load_reference(ref_pdb):
    """
    Parse 6RCV and return:
      - antigen_residues  : Chain A residues (PfRH5, frozen)
      - ref_vh_fv_res     : Chain E trimmed to Fv (VH only, up to end of WGQGTTVTVSS)
      - ref_vl_fv_res     : Chain D trimmed to Fv (VL only, up to end of FGQGTKVEIR)
      - antigen_chain     : the raw Chain A object (used to build complex)
    """
    parser = PDBParser(QUIET=True)
    structure = parser.get_structure("ref", ref_pdb)
    model = structure[0]

    # --- PfRH5 antigen: Chain A, take all std residues ---
    antigen_chain = model[REF_AG_CHAIN]
    antigen_residues = get_std_residues(antigen_chain)

    # --- Reference VH: Chain E, truncate to Fv (drop CH1) ---
    chain_e_res = get_std_residues(model[REF_VH_CHAIN])
    seq_e = residues_to_seq(chain_e_res)
    vh_end = find_motif_end(seq_e, VH_FV_END_MOTIF)
    if vh_end is None:
        raise ValueError(f"Could not find VH Fv end motif '{VH_FV_END_MOTIF}' in 6RCV Chain E.")
    ref_vh_fv_res = chain_e_res[:vh_end]

    # --- Reference VL: Chain D, truncate to Fv (drop CL) ---
    chain_d_res = get_std_residues(model[REF_VL_CHAIN])
    seq_d = residues_to_seq(chain_d_res)
    vl_end = find_motif_end(seq_d, VL_END_MOTIF)
    if vl_end is None:
        raise ValueError(f"Could not find VL Fv end motif '{VL_END_MOTIF}' in 6RCV Chain D.")
    ref_vl_fv_res = chain_d_res[:vl_end]

    print(f"  [Ref] PfRH5 (Chain A): {len(antigen_residues)} residues")
    print(f"  [Ref] VH Fv (Chain E trimmed): {len(ref_vh_fv_res)} residues")
    print(f"  [Ref] VL Fv (Chain D trimmed): {len(ref_vl_fv_res)} residues")

    return antigen_chain, ref_vh_fv_res, ref_vl_fv_res


# ---------------------------------------------------------------------------
# Step 2: Extract framework Cα atoms (excluding CDRH3)
# ---------------------------------------------------------------------------

def get_framework_ca(residues, label="VH"):
    """
    From a list of VH residues, return Cα atoms for all framework residues
    (excluding CDRH3). CDRH3 is bracketed by FR3_END_MOTIF and FR4_START_MOTIF.
    """
    seq = residues_to_seq(residues)

    cdrh3_start = find_motif_end(seq, FR3_END_MOTIF)    # index right after TAVYYCAR
    cdrh3_end   = find_motif_start(seq, FR4_START_MOTIF) # index at start of WGQGTTVTVSS

    if cdrh3_start is None or cdrh3_end is None:
        raise ValueError(
            f"[{label}] Could not determine CDRH3 boundaries.\n"
            f"  FR3 end  motif '{FR3_END_MOTIF}': {'found' if cdrh3_start else 'MISSING'}\n"
            f"  FR4 start motif '{FR4_START_MOTIF}': {'found' if cdrh3_end else 'MISSING'}\n"
            f"  Sequence: {seq}"
        )

    cdrh3_seq = seq[cdrh3_start:cdrh3_end]

    # Framework = all residues before CDRH3 + all residues at/after FR4
    framework_residues = residues[:cdrh3_start] + residues[cdrh3_end:]
    ca_atoms = [get_ca(r) for r in framework_residues]
    ca_atoms = [a for a in ca_atoms if a is not None]

    return ca_atoms, cdrh3_seq


# ---------------------------------------------------------------------------
# Step 3: Superimpose candidate Fv onto reference VH framework
# ---------------------------------------------------------------------------

def superimpose_candidate(candidate_pdb, ref_vh_fv_res, ref_vl_fv_res, antigen_chain):
    """
    Load one candidate ABB3 Fv PDB, superimpose its VH framework onto the reference
    VH framework in 6RCV, apply the same transform to the full Fv (VH + VL),
    and return:
      - framework_rmsd (Å)
      - cdrh3_seq
      - deep-copied, transformed candidate VH residues (as chain)
      - deep-copied, transformed candidate VL residues (as chain)
      - assembled complex structure (PfRH5 + Candidate VH + Candidate VL)
    """
    parser = PDBParser(QUIET=True)
    cand_struct = parser.get_structure("cand", candidate_pdb)
    cand_model = cand_struct[0]

    cand_vh_res = get_std_residues(cand_model[CAND_VH_CHAIN])
    cand_vl_res = get_std_residues(cand_model[CAND_VL_CHAIN])

    # --- Reference framework Cα ---
    ref_ca, _ = get_framework_ca(ref_vh_fv_res, label="REF_VH")

    # --- Candidate framework Cα ---
    cand_ca, cdrh3_seq = get_framework_ca(cand_vh_res, label=f"CAND_{os.path.basename(candidate_pdb)}")

    # Ensure equal lengths (should be equal since frameworks are identical)
    min_len = min(len(ref_ca), len(cand_ca))
    if len(ref_ca) != len(cand_ca):
        print(f"  [WARN] Framework Cα count mismatch: ref={len(ref_ca)}, cand={len(cand_ca)} — truncating to {min_len}")
    ref_ca_aligned  = ref_ca[:min_len]
    cand_ca_aligned = cand_ca[:min_len]

    # --- Compute superimposition (rotation + translation) ---
    sup = Superimposer()
    sup.set_atoms(ref_ca_aligned, cand_ca_aligned)
    framework_rmsd = round(sup.rms, 4)

    # --- Apply the same transform to ALL atoms in candidate VH and VL ---
    # Work on deep copies so originals are unchanged
    cand_vh_chain_copy = copy.deepcopy(cand_model[CAND_VH_CHAIN])
    cand_vl_chain_copy = copy.deepcopy(cand_model[CAND_VL_CHAIN])

    all_cand_atoms = list(cand_vh_chain_copy.get_atoms()) + list(cand_vl_chain_copy.get_atoms())
    sup.apply(all_cand_atoms)

    # --- Assemble complex structure ---
    # Chain A: PfRH5 (deep copy of frozen antigen)
    # Chain H: superimposed candidate VH
    # Chain L: superimposed candidate VL
    ag_chain_copy = copy.deepcopy(antigen_chain)

    complex_struct = Structure.Structure("complex")
    complex_model  = Model.Model(0)

    # Rename chains for output clarity
    ag_chain_copy.id      = "A"
    cand_vh_chain_copy.id = "H"
    cand_vl_chain_copy.id = "L"

    complex_model.add(ag_chain_copy)
    complex_model.add(cand_vh_chain_copy)
    complex_model.add(cand_vl_chain_copy)
    complex_struct.add(complex_model)

    return framework_rmsd, cdrh3_seq, complex_struct


# ---------------------------------------------------------------------------
# Step 4: Score with PRODIGY (via CLI)
# ---------------------------------------------------------------------------

def score_prodigy(complex_pdb_path):
    """
    Run PRODIGY CLI on the complex PDB.
    Selection: Chain A (PfRH5) vs Chains H,L (candidate Fv).
    Returns (delta_g, kd) or (None, None) on failure.
    """
    cmd = [
        PRODIGY_BIN,
        "--selection", "A", "H,L",
        "--temperature", "25.0",
        "-q",
        complex_pdb_path
    ]
    try:
        result = subprocess.run(cmd, capture_output=True, text=True, timeout=60)
        output = result.stdout + result.stderr

        delta_g = None
        kd      = None

        for line in output.splitlines():
            line = line.strip()
            if not line:
                continue
            # PRODIGY v2 tab-separated output:
            # "<pdb_name>\t<delta_g>" (1 or 2 column format)
            # Also handles older colon-separated format.
            parts = line.split("\t")
            if len(parts) >= 2:
                # Tab-separated: last column is ΔG
                try:
                    val = float(parts[-1].strip())
                    if delta_g is None:
                        delta_g = val
                except ValueError:
                    pass
            # Colon-separated fallback
            elif ":" in line:
                if "binding affinity" in line.lower() and "kcal" in line.lower():
                    colon_parts = line.split(":")
                    try:
                        delta_g = float(colon_parts[-1].strip().split()[0])
                    except ValueError:
                        pass
                elif "dissociation constant" in line.lower():
                    colon_parts = line.split(":")
                    try:
                        kd = float(colon_parts[-1].strip().split()[0])
                    except ValueError:
                        pass

        # Derive Kd from ΔG if not separately reported: Kd = exp(ΔG / RT), R=1.987e-3, T=298.15K
        if delta_g is not None and kd is None:
            import math
            RT = 1.987e-3 * 298.15
            kd = math.exp(delta_g / RT)   # keep as float; format at display time

        if delta_g is None:
            print(f"  [WARN] PRODIGY parse failed for {complex_pdb_path}. Output:\n{output}")

        return delta_g, kd

    except subprocess.TimeoutExpired:
        print(f"  [ERROR] PRODIGY timed out for {complex_pdb_path}")
        return None, None
    except Exception as e:
        print(f"  [ERROR] PRODIGY failed for {complex_pdb_path}: {e}")
        return None, None


# ---------------------------------------------------------------------------
# Step 5: Score with FreeSASA (BSA)
# ---------------------------------------------------------------------------

def score_freesasa_bsa(complex_pdb_path):
    """
    Compute Buried Surface Area (BSA) in Å² using FreeSASA.
    BSA = (SASA_antigen_alone + SASA_fv_alone - SASA_complex) / 2
    Returns float BSA or None on failure.
    """
    try:
        parser = PDBParser(QUIET=True)
        full_model = parser.get_structure("full", complex_pdb_path)[0]
        io = PDBIO()

        def sasa_for_chains(model, chain_ids, struct_id="tmp"):
            """Write chains to temp PDB; compute total SASA via native freesasa API."""
            tmp_struct = Structure.Structure(struct_id)
            tmp_model  = Model.Model(0)
            for cid in chain_ids:
                if cid in model:
                    tmp_model.add(copy.deepcopy(model[cid]))
            tmp_struct.add(tmp_model)

            with tempfile.NamedTemporaryFile(suffix=".pdb", delete=False, mode="w") as tf:
                tf_name = tf.name
            io.set_structure(tmp_struct)
            io.save(tf_name)

            # Native freesasa API — reads PDB file directly, no BioPython bridge
            fs_struct = freesasa.Structure(tf_name)
            fs_result = freesasa.calc(fs_struct)
            total     = fs_result.totalArea()
            os.unlink(tf_name)
            return total

        sasa_complex  = sasa_for_chains(full_model, ["A", "H", "L"], "complex")
        sasa_ag_alone = sasa_for_chains(full_model, ["A"],            "ag")
        sasa_fv_alone = sasa_for_chains(full_model, ["H", "L"],       "fv")

        bsa = (sasa_ag_alone + sasa_fv_alone - sasa_complex) / 2.0
        return round(bsa, 2)

    except Exception as e:
        print(f"  [ERROR] FreeSASA failed for {complex_pdb_path}: {e}")
        return None


# ---------------------------------------------------------------------------
# Main pipeline
# ---------------------------------------------------------------------------

def main():
    os.makedirs(COMPLEX_DIR, exist_ok=True)

    print("=" * 60)
    print("Superimposition & Interface Scoring Pipeline")
    print("=" * 60)

    # Load reference
    print("\n[1/4] Loading 6RCV reference...")
    antigen_chain, ref_vh_fv_res, ref_vl_fv_res = load_reference(REF_PDB)

    # Load structure summary (IgFold pRMSD)
    summary_df = pd.read_csv(STRUCT_SUMMARY) if os.path.exists(STRUCT_SUMMARY) else pd.DataFrame()

    # Discover candidate ABB3 PDBs
    abb3_pdbs = sorted(glob.glob(os.path.join(ABB3_DIR, "Rank*_Fv_ABB3.pdb")))
    print(f"\n[2/4] Found {len(abb3_pdbs)} ABB3 candidate structures.")

    results = []

    for pdb_path in abb3_pdbs:
        fname = os.path.basename(pdb_path)  # e.g. Rank01_PfRH5_Lead_Ab_007_Fv_ABB3.pdb
        # Parse rank and candidate ID from filename
        m = re.match(r"(Rank\d+)_(.+?)_Fv_ABB3\.pdb", fname)
        rank_str    = m.group(1) if m else fname
        candidate_id = m.group(2) if m else fname
        rank_num    = int(re.search(r"\d+", rank_str).group()) if m else 0

        print(f"\n  Processing {rank_str} ({candidate_id})...")

        try:
            # --- Superimpose ---
            fw_rmsd, cdrh3_seq, complex_struct = superimpose_candidate(
                pdb_path, ref_vh_fv_res, ref_vl_fv_res, antigen_chain
            )
            print(f"    Framework RMSD: {fw_rmsd:.4f} Å | CDRH3: {cdrh3_seq} ({len(cdrh3_seq)} aa)")

            # --- Save complex PDB ---
            complex_pdb_path = os.path.join(
                COMPLEX_DIR, f"{rank_str}_{candidate_id}_complex.pdb"
            )
            io = PDBIO()
            io.set_structure(complex_struct)
            io.save(complex_pdb_path)
            print(f"    Saved complex: {complex_pdb_path}")

            # --- PRODIGY ---
            print("    Running PRODIGY...")
            delta_g, kd = score_prodigy(complex_pdb_path)
            if delta_g is not None:
                print(f"    ΔG = {delta_g:.2f} kcal/mol | Kd = {kd:.2e} M")
            else:
                print("    PRODIGY: score unavailable")

            # --- FreeSASA ---
            print("    Running FreeSASA (BSA)...")
            bsa = score_freesasa_bsa(complex_pdb_path)
            if bsa is not None:
                print(f"    BSA = {bsa:.1f} Å²")
            else:
                print("    FreeSASA: BSA unavailable")

            # --- Lookup IgFold pRMSD confidence from summary ---
            prmsd_fv    = None
            prmsd_cdrh3 = None
            perplexity  = None
            if not summary_df.empty:
                row = summary_df[summary_df["Candidate_ID"].str.contains(candidate_id.replace("PfRH5_Lead_Ab_", "Ab_"), na=False)]
                if not row.empty:
                    prmsd_fv    = row.iloc[0].get("pRMSD_Fv_mean")
                    prmsd_cdrh3 = row.iloc[0].get("pRMSD_CDRH3_mean")
                    perplexity  = row.iloc[0].get("Perplexity")

            results.append({
                "Rank":              rank_num,
                "Candidate_ID":      candidate_id,
                "CDRH3":             cdrh3_seq,
                "CDRH3_Length":      len(cdrh3_seq),
                "Perplexity":        perplexity,
                "Framework_RMSD_A":  fw_rmsd,
                "pRMSD_Fv_A":        prmsd_fv,
                "pRMSD_CDRH3_A":     prmsd_cdrh3,
                "DeltaG_kcal_mol":   delta_g,
                "Kd_M":              kd,
                "BSA_A2":            bsa,
                "Complex_PDB":       complex_pdb_path,
            })

        except Exception as e:
            print(f"    [ERROR] {rank_str} failed: {e}")
            import traceback; traceback.print_exc()
            continue

    # --- Compile & rank ---
    if not results:
        print("\n[ERROR] No results collected. Aborting.")
        return

    print("\n[3/4] Compiling results...")
    df = pd.DataFrame(results)

    # Sort by ΔG ascending (most negative = strongest predicted binder)
    df_sorted = df.sort_values("DeltaG_kcal_mol", ascending=True).reset_index(drop=True)
    df_sorted.insert(0, "Score_Rank", df_sorted.index + 1)

    df_sorted.to_csv(OUTPUT_CSV, index=False, float_format="%.4f")

    print("\n[4/4] Done! Results saved to:", OUTPUT_CSV)
    print("\n--- Top 5 by Predicted Binding Affinity (ΔG) ---")
    cols = ["Score_Rank", "Rank", "Candidate_ID", "CDRH3", "CDRH3_Length",
            "DeltaG_kcal_mol", "Kd_M", "BSA_A2", "Framework_RMSD_A"]
    available_cols = [c for c in cols if c in df_sorted.columns]
    print(df_sorted[available_cols].head(5).to_string(index=False))


if __name__ == "__main__":
    main()
