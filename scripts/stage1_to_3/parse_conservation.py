#!/usr/bin/env python3
"""
Parse Clustal Omega alignment files and compute BLOSUM62-based conservation
metrics for PfRH5 conserved Regions 5, 6, and 7.

Three conservation tiers are reported for each alignment column:
  - Identity     (*): All residues in the column are identical.
  - Similarity   (S): Average pairwise BLOSUM62 score >= 0 (conservative substitutions).
  - Non-conserved(X): Average pairwise BLOSUM62 score < 0 (physicochemically incompatible).

For each region the following metrics are reported:
  - Identity %       : % columns where all residues are identical
  - Similarity %     : % columns with mean pairwise BLOSUM62 score >= 0
  - Mean BLOSUM62    : average of per-column mean BLOSUM62 scores across the region
  - Per-residue table: per-position (Q8IFM5) identity/similarity classification and BLOSUM62 score
"""

import re
from itertools import combinations
from pathlib import Path

from Bio.Align import substitution_matrices

# Load BLOSUM62 once at module level
BLOSUM62 = substitution_matrices.load("BLOSUM62")


# ---------------------------------------------------------------------------
# Alignment parsing
# ---------------------------------------------------------------------------

def parse_clustal_alignment(filepath):
    """Parse a Clustal Omega alignment file block-by-block.

    Returns a dict mapping sequence ID -> full aligned sequence string.
    Block-by-block parsing keeps alignment columns synchronised even when
    the file is split across many blocks.
    """
    with open(filepath) as fh:
        lines = fh.readlines()

    blocks, current = [], []
    for line in lines:
        if line.startswith("CLUSTAL"):
            continue
        if not line.strip():
            if current:
                blocks.append(current)
                current = []
        else:
            current.append(line)
    if current:
        blocks.append(current)

    sequences = {}
    for block in blocks:
        for line in block:
            line = line.rstrip()
            if re.match(r'^[a-z]{2}\|', line) or re.match(r'^tr\|', line):
                parts = line.split()
                seq_id, chunk = parts[0], (parts[1] if len(parts) > 1 else "")
                sequences.setdefault(seq_id, []).append(chunk)

    return {sid: "".join(chunks) for sid, chunks in sequences.items()}


# ---------------------------------------------------------------------------
# BLOSUM62 column scoring
# ---------------------------------------------------------------------------

def blosum62_column_score(residues):
    """Compute the mean pairwise BLOSUM62 score for a list of residues.

    Parameters
    ----------
    residues : list[str]
        Non-gap residues observed at a single alignment column.

    Returns
    -------
    float | None
        Mean pairwise BLOSUM62 score, or None if the column is entirely gapped.
    """
    if not residues:
        return None

    # Single residue — use diagonal (self-score)
    if len(residues) == 1:
        aa = residues[0]
        return BLOSUM62[aa][aa] if aa in BLOSUM62.alphabet else 0.0

    scores = []
    for a, b in combinations(residues, 2):
        try:
            scores.append(BLOSUM62[a][b])
        except (KeyError, IndexError):
            # Unknown amino acid character (B, Z, X …); skip pair
            continue

    return (sum(scores) / len(scores)) if scores else None


def classify_column(residues):
    """Return ('*', score) for identity, ('S', score) for similarity,
    or ('X', score) for non-conserved, plus the BLOSUM62 mean score."""
    if not residues:
        return ' ', None

    score = blosum62_column_score(residues)
    unique = set(residues)

    if len(unique) == 1:
        return '*', score          # perfect identity
    if score is not None and score >= 0:
        return 'S', score          # conservative substitution
    return 'X', score              # non-conservative


# ---------------------------------------------------------------------------
# Per-column conservation over an aligned set
# ---------------------------------------------------------------------------

def compute_conservation_profile(sequences, target_ids):
    """Compute per-column conservation classification and BLOSUM62 scores.

    Parameters
    ----------
    sequences : dict[str, str]
        Full aligned sequences keyed by sequence ID.
    target_ids : list[str]
        IDs of the sequences to include in the analysis.

    Returns
    -------
    list[tuple[str, float | None]]
        One (classification, blosum62_score) per alignment column.
    """
    aligned = [sequences[sid] for sid in target_ids if sid in sequences]
    if not aligned:
        return []

    align_len = len(aligned[0])
    profile = []
    for col in range(align_len):
        residues = [seq[col] for seq in aligned if seq[col] != '-']
        cls, score = classify_column(residues)
        profile.append((cls, score))
    return profile


# ---------------------------------------------------------------------------
# Reference position mapping
# ---------------------------------------------------------------------------

def ref_positions_for_region(ref_seq_aligned, ref_start_1indexed, ref_end_1indexed):
    """Return (aln_start, aln_end) alignment column indices for a reference region."""
    pos, aln_start, aln_end = 0, None, None
    for col, char in enumerate(ref_seq_aligned):
        if char != '-':
            pos += 1
            if pos == ref_start_1indexed:
                aln_start = col
            if pos == ref_end_1indexed:
                aln_end = col
                break
    return aln_start, aln_end


# ---------------------------------------------------------------------------
# Region statistics helper
# ---------------------------------------------------------------------------

def region_stats(profile_segment):
    """Summarise conservation metrics over a profile segment.

    Parameters
    ----------
    profile_segment : list[tuple[str, float | None]]
        Slice of the alignment profile covering the region.

    Returns
    -------
    dict with keys: identity_pct, similarity_pct, mean_blosum62,
                    n_identical, n_similar, n_variable, n_cols
    """
    n_identical = sum(1 for cls, _ in profile_segment if cls == '*')
    n_similar   = sum(1 for cls, _ in profile_segment if cls == 'S')
    n_variable  = sum(1 for cls, _ in profile_segment if cls == 'X')
    n_cols      = len(profile_segment)

    valid_scores = [s for _, s in profile_segment if s is not None]
    mean_b62     = (sum(valid_scores) / len(valid_scores)) if valid_scores else 0.0

    return {
        "n_identical"    : n_identical,
        "n_similar"      : n_similar,
        "n_variable"     : n_variable,
        "n_cols"         : n_cols,
        "identity_pct"   : (n_identical / n_cols * 100) if n_cols else 0.0,
        "similarity_pct" : ((n_identical + n_similar) / n_cols * 100) if n_cols else 0.0,
        "mean_blosum62"  : mean_b62,
    }


# ---------------------------------------------------------------------------
# Per-residue contact-level analysis
# ---------------------------------------------------------------------------

def per_residue_blosum62(sequences, target_ids, ref_seq_aligned, contact_residue_nums):
    """Return a per-residue BLOSUM62 score and classification for specified residues.

    Parameters
    ----------
    sequences : dict[str, str]
        Full aligned sequences.
    target_ids : list[str]
        PfRH5 sequence IDs to include.
    ref_seq_aligned : str
        Aligned reference (Q8IFM5) sequence string.
    contact_residue_nums : list[int]
        1-indexed residue numbers (Q8IFM5 numbering) to analyse.

    Returns
    -------
    list[dict] sorted by residue number.
    """
    profile = compute_conservation_profile(sequences, target_ids)
    ref_ungapped = ref_seq_aligned.replace("-", "")
    results = []

    for resnum in sorted(contact_residue_nums):
        if resnum < 1 or resnum > len(ref_ungapped):
            continue
        ref_aa = ref_ungapped[resnum - 1]

        # Find alignment column for this residue
        pos = 0
        aln_col = None
        for col, char in enumerate(ref_seq_aligned):
            if char != '-':
                pos += 1
                if pos == resnum:
                    aln_col = col
                    break

        if aln_col is None:
            continue

        cls, score = profile[aln_col]

        # Collect all residues seen at this column
        aligned = [sequences[sid] for sid in target_ids if sid in sequences]
        residues = sorted(set(seq[aln_col] for seq in aligned if seq[aln_col] != '-'))

        results.append({
            "resnum"   : resnum,
            "ref_aa"   : ref_aa,
            "cls"      : cls,
            "score"    : score,
            "variants" : residues,
        })

    return results


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------

def main():
    data_dir   = Path(__file__).parent.parent.parent / "data"
    pfrh5_file = (data_dir / "aligned_data" /
                  "clustalo-I20260505-003037-0370-87111402-p2m.aln-clustal_num")

    print("=" * 80)
    print("PfRH5 CONSERVATION ANALYSIS — BLOSUM62 PAIRWISE SCORING")
    print(f"Alignment file: {pfrh5_file.name}")
    print("=" * 80)

    # ── Load alignment ──────────────────────────────────────────────────────
    seqs   = parse_clustal_alignment(pfrh5_file)
    ref_id = "sp|Q8IFM5|RH5_PLAF7"
    ref_seq = seqs[ref_id]

    # ── Select P. falciparum PfRH5 sequences ────────────────────────────────
    pfrh5_ids = []
    for sid, seq in seqs.items():
        same  = sum(1 for c1, c2 in zip(ref_seq, seq)
                    if c1 != '-' and c2 != '-' and c1 == c2)
        total = sum(1 for c1, c2 in zip(ref_seq, seq)
                    if c1 != '-' and c2 != '-')
        pct = (same / total * 100) if total else 0.0
        if pct > 50 and ("PLAFA" in sid or "PLAF7" in sid):
            pfrh5_ids.append(sid)

    print(f"\nTotal sequences in alignment : {len(seqs)}")
    print(f"P. falciparum PfRH5 sequences: {len(pfrh5_ids)}")
    print(f"Alignment length             : {len(ref_seq)} columns\n")

    # ── Compute full alignment profile ──────────────────────────────────────
    profile = compute_conservation_profile(seqs, pfrh5_ids)

    # ── Define regions ──────────────────────────────────────────────────────
    regions = {
        5: {"seq": "HYTFLDYYKHLSYNSIYHKSSTYGKCIAVDAFIKKINETYDKV"},
        6: {"seq": "NHENDFNKICMDMKNYGTNLFEQLSCYN"},
        7: {"seq": "NNFCNTNGIRYHYDEYIHKLILSVKSKNLNKDLSDMTNILQQSELLLTNLNKKMG"},
    }

    ref_ungapped = ref_seq.replace("-", "")

    print("-" * 80)
    print("CONSERVATION METRICS — REGIONS 5, 6, AND 7")
    print("-" * 80)

    region_coords = {}   # store for downstream contact table

    for r_num, r_info in regions.items():
        r_seq     = r_info["seq"]
        start_idx = ref_ungapped.find(r_seq)
        if start_idx == -1:
            print(f"\nRegion {r_num}: sequence not found in Q8IFM5 — skipping.")
            continue

        ref_start = start_idx + 1          # 1-indexed
        ref_end   = ref_start + len(r_seq) - 1
        region_coords[r_num] = (ref_start, ref_end)

        aln_start, aln_end = ref_positions_for_region(ref_seq, ref_start, ref_end)
        if aln_start is None or aln_end is None:
            print(f"\nRegion {r_num}: alignment column mapping failed.")
            continue

        seg   = profile[aln_start:aln_end + 1]
        stats = region_stats(seg)

        print(f"\nRegion {r_num} (Q8IFM5 {ref_start}–{ref_end}, {len(r_seq)} aa):")
        print(f"  Sequence         : {r_seq}")
        print(f"  Alignment columns: {aln_start}–{aln_end}  ({stats['n_cols']} cols)")
        print()
        print(f"  {'Metric':<35}{'Value':>10}")
        print(f"  {'─'*45}")
        print(f"  {'Identity  (%, all * columns)':<35}{stats['identity_pct']:>9.1f}%")
        print(f"  {'Similarity (%, * + S columns)':<35}{stats['similarity_pct']:>9.1f}%")
        print(f"  {'Mean BLOSUM62 score (per col)':<35}{stats['mean_blosum62']:>10.2f}")
        print(f"  {'Identical columns (*)':<35}{stats['n_identical']:>10d}")
        print(f"  {'Similar columns (S, avg≥0)':<35}{stats['n_similar']:>10d}")
        print(f"  {'Variable columns (X, avg<0)':<35}{stats['n_variable']:>10d}")
        print()

        # Per-position BLOSUM62 table
        print(f"  {'Pos':>5}  {'AA':>3}  {'Class':>6}  {'BLOSUM62':>9}  Variants")
        print(f"  {'─'*60}")
        ref_pos = ref_start
        for col_offset, (cls, score) in enumerate(seg):
            aln_col = aln_start + col_offset
            if ref_seq[aln_col] == '-':
                continue                   # gap in reference at this column
            aligned_seqs_here = [seqs[sid] for sid in pfrh5_ids if sid in seqs]
            variants = sorted(set(s[aln_col] for s in aligned_seqs_here
                                  if s[aln_col] != '-'))
            score_str = f"{score:+.2f}" if score is not None else "  N/A"
            cls_label = {'*': 'IDENT', 'S': 'SIMIL', 'X': 'VARIA', ' ': 'GAP'}.get(cls, cls)
            print(f"  {ref_pos:>5}  {ref_seq[aln_col]:>3}  {cls_label:>6}  {score_str:>9}  "
                  f"{'/'.join(variants)}")
            ref_pos += 1

    # ── Contact-residue BLOSUM62 summary ────────────────────────────────────
    print("\n" + "=" * 80)
    print("CONTACT RESIDUE BLOSUM62 CONSERVATION")
    print("(residues that physically contact 9AD4 or Basigin in the PDB structures)")
    print("=" * 80)

    # Contact residues from our earlier map_epitopes.py analysis
    contacts_9ad4    = [193, 202, 205, 206, 209, 212, 213, 216,
                        327, 328, 331, 335, 337, 338, 339, 340, 341, 342, 344]
    contacts_basigin = [194, 197, 200, 201, 203, 204, 207,
                        347, 349, 350, 352, 354, 357, 358, 362,
                        447, 448, 449]
    all_contacts = sorted(set(contacts_9ad4 + contacts_basigin))

    contact_data = per_residue_blosum62(seqs, pfrh5_ids, ref_seq, all_contacts)

    def region_label(resnum, coords):
        for rn, (rs, re) in coords.items():
            if rs <= resnum <= re:
                return f"Region {rn}"
        return "Other"

    print(f"\n{'Residue':>9}  {'AA':>3}  {'Class':>6}  {'BLOSUM62':>9}  "
          f"{'Region':<12}  {'Partners (9AD4/BSG)':>20}  Variants")
    print("─" * 90)

    for row in contact_data:
        rn  = row["resnum"]
        tag = []
        if rn in contacts_9ad4:
            tag.append("9AD4")
        if rn in contacts_basigin:
            tag.append("BSG")
        partner_str = "+".join(tag)

        score_str = f"{row['score']:+.2f}" if row["score"] is not None else "  N/A"
        cls_label = {'*': 'IDENT', 'S': 'SIMIL', 'X': 'VARIA', ' ': 'GAP'}.get(
            row["cls"], row["cls"])
        reg = region_label(rn, region_coords)
        variants_str = "/".join(row["variants"])

        print(f"  A:{rn:<6}  {row['ref_aa']:>3}  {cls_label:>6}  {score_str:>9}  "
              f"{reg:<12}  {partner_str:>20}  {variants_str}")

    print()
    # Summary
    total_contacts = len(contact_data)
    n_ident  = sum(1 for r in contact_data if r["cls"] == '*')
    n_simil  = sum(1 for r in contact_data if r["cls"] == 'S')
    n_varia  = sum(1 for r in contact_data if r["cls"] == 'X')
    valid_sc = [r["score"] for r in contact_data if r["score"] is not None]
    mean_all = sum(valid_sc) / len(valid_sc) if valid_sc else 0.0

    print(f"Contact residue summary ({total_contacts} unique residues):")
    print(f"  Identity  (all strains identical): {n_ident}/{total_contacts} "
          f"({n_ident/total_contacts*100:.1f}%)")
    print(f"  Similarity (BLOSUM62 avg ≥ 0)    : {n_ident+n_simil}/{total_contacts} "
          f"({(n_ident+n_simil)/total_contacts*100:.1f}%)")
    print(f"  Variable   (BLOSUM62 avg < 0)    : {n_varia}/{total_contacts} "
          f"({n_varia/total_contacts*100:.1f}%)")
    print(f"  Mean BLOSUM62 score (all contacts): {mean_all:.2f}")


if __name__ == "__main__":
    main()
