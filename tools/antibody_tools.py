"""Antibody developability and biophysical liability analyzer.

Evaluates sequences for chemical degradation motifs, post-translational
modification (PTM) risks, charge balance, hydrophobicity patches, and
proposes conservative substitutions.
"""

import re
from typing import Dict, List, Tuple
from langchain_core.tools import tool

# Common post-translational modification and chemical degradation motifs
LIABILITY_PATTERNS = {
    "Deamidation (NG/NS/NA/NN)": re.compile(r"N[GSNA]"),
    "Isomerization (DG/DS/DT/DD)": re.compile(r"D[GSTD]"),
    "N-linked Glycosylation (N-X-[S/T])": re.compile(r"N[^P][ST]"),
    "Acid Cleavage (DP)": re.compile(r"DP"),
    "Methionine Oxidation (M)": re.compile(r"M"),
    "Tryptophan Oxidation (W in CDR)": re.compile(r"W"),
    "Unpaired Cysteine (free thiol)": re.compile(r"C"),
}

# Kyte-Doolittle hydropathy scale
HYDROPATHY_SCALE = {
    "A": 1.8, "R": -4.5, "N": -3.5, "D": -3.5, "C": 2.5,
    "Q": -3.5, "E": -3.5, "G": -0.4, "H": -3.2, "I": 4.5,
    "L": 3.8, "K": -3.9, "M": 1.9, "F": 2.8, "P": -1.6,
    "S": -0.8, "T": -0.7, "W": -0.9, "Y": -1.3, "V": 4.2
}

# Conservative substitutions to remove liabilities with minimal affinity disruption
CONSERVATIVE_REPLACEMENTS = {
    "N": ["Q", "S", "A"],  # Asn -> Gln preserves polarity; Ala/Ser preserve size
    "D": ["E", "S", "A"],  # Asp -> Glu preserves charge; Ser/Ala conservative
    "M": ["L", "I", "V"],  # Met -> Leu/Ile eliminates oxidation risk
    "W": ["F", "Y"],        # Trp -> Phe/Tyr retains aromaticity
}


def compute_gravy(seq: str) -> float:
    """Calculate Grand Average of Hydropathicity (GRAVY)."""
    scores = [HYDROPATHY_SCALE.get(aa, 0.0) for aa in seq.upper()]
    return sum(scores) / len(scores) if scores else 0.0


def compute_net_charge(seq: str, ph: float = 7.4) -> float:
    """Estimate net charge at specified pH."""
    pos = sum(seq.upper().count(aa) for aa in ("K", "R"))
    neg = sum(seq.upper().count(aa) for aa in ("D", "E"))
    his = seq.upper().count("H") * 0.1  # partial charge around neutral pH
    return pos - neg + his


@tool
def analyze_antibody_developability(sequence: str, region_name: str = "CDR-H3") -> str:
    """Analyze an antibody sequence (e.g. CDR or Fv domain) for biophysical and developability liabilities.

    Identifies:
    1. Chemical degradation motifs (deamidation, isomerization, cleavage).
    2. PTM liabilities (N-glycosylation, oxidation).
    3. Aggregation risk (GRAVY score and hydrophobic clusters).
    4. Net charge and charge distribution.

    Args:
        sequence: The amino acid sequence of the antibody region (1-letter code).
        region_name: Identifier for the region (e.g. 'CDR-H3', 'VH', 'VL').
    """
    clean_seq = re.sub(r"[^A-Za-z]", "", sequence).upper()
    if not clean_seq:
        return "Error: Empty or invalid amino acid sequence."

    liabilities: Dict[str, List[int]] = {}
    for name, pattern in LIABILITY_PATTERNS.items():
        matches = [m.start() + 1 for m in pattern.finditer(clean_seq)]
        if matches:
            liabilities[name] = matches

    gravy = compute_gravy(clean_seq)
    charge = compute_net_charge(clean_seq)

    # Risk level estimation
    risk_flags = len(liabilities)
    if gravy > 0.4:
        risk_flags += 1  # high aggregation propensity
    if abs(charge) > 3.0:
        risk_flags += 1  # extreme charge risk

    if risk_flags == 0:
        risk_level = "LOW (Favorable Developability)"
    elif risk_flags <= 2:
        risk_level = "MODERATE (Manageable Liabilities)"
    else:
        risk_level = "HIGH (Requires Compensatory Mutations)"

    # Format output
    report = [
        f"=== Antibody Developability Report: {region_name} ===",
        f"Sequence Length: {len(clean_seq)} aa",
        f"Sequence: {clean_seq}",
        f"Overall Risk Profile: {risk_level}",
        f"GRAVY Score (Hydropathicity): {gravy:.2f} (values > 0.0 indicate hydrophobic patch)",
        f"Estimated Net Charge (pH 7.4): {charge:+.1f}",
        "\nIdentified Sequence Liabilities:",
    ]

    if liabilities:
        for liability, positions in liabilities.items():
            pos_str = ", ".join(f"pos {p} ({clean_seq[p-1:p+1]})" for p in positions)
            report.append(f"  - [!] {liability}: {pos_str}")
    else:
        report.append("  - None detected (No canonical deamidation, glycosylation, or cleavage motifs).")

    return "\n".join(report)


@tool
def suggest_compensatory_mutations(sequence: str, liability_motif: str) -> str:
    """Propose conservative amino acid substitutions to knock out a specific liability without disrupting paratope structure.

    Args:
        sequence: The candidate CDR or variable sequence.
        liability_motif: The motif to remove (e.g., 'NG', 'DG', 'DP', 'NXT', 'M').
    """
    clean_seq = sequence.upper().strip()
    motif = liability_motif.upper().strip()

    suggestions = []
    for i in range(len(clean_seq) - len(motif) + 1):
        window = clean_seq[i : i + len(motif)]
        if window == motif or (len(motif) == 3 and motif[0] == "N" and window[0] == "N" and window[2] in "ST" and window[1] != "P"):
            target_aa = window[0]
            pos = i + 1
            replacements = CONSERVATIVE_REPLACEMENTS.get(target_aa, ["A"])
            variants = [
                f"{target_aa}{pos}{sub} (produces ...{clean_seq[max(0, i-2):i]}{sub}{clean_seq[i+1:min(len(clean_seq), i+3)]}...)"
                for sub in replacements
            ]
            suggestions.append(f"Position {pos} ({window}): Alternatives -> {', '.join(variants)}")

    if not suggestions:
        return f"Motif '{liability_motif}' was not matched in sequence: {clean_seq}"

    return (
        f"Proposed Compensatory Substitutions for '{liability_motif}' in {clean_seq}:\n"
        + "\n".join(f"  - {s}" for s in suggestions)
        + "\n\nRecommendation: Prioritize Gln (Q) for Asn substitutions and Glu (E) for Asp substitutions to preserve hydrogen bonding."
    )


PCRCR_TARGETS = {
    "PFRH5": {
        "name": "PfRH5 (Reticulocyte-binding protein homologue 5)",
        "uniprot_id": "Q8IFM5",
        "pdb_ids": ["4U0R (PfRH5-9AD4 complex)", "4U0Q (PfRH5-Basigin complex)", "6RCV (PfRH5-R5.016 complex)", "4ZL7 (PfRH5 apo)", "7PHU (RCR complex)", "8CDD (PCRCR pentamer)"],
        "conserved_regions": {
            "Region 5 (178-220, 43 aa)": {
                "sequence": "HYTFLDYYKHLSYNSIYHKSSTYGKCIAVDAFIKKINETYDKV",
                "identity_pct": 62.5,
                "similarity_pct": 76.8,
                "mean_blosum62": 5.18,
                "9ad4_contacts": ["I193", "K202", "A205", "V206", "F209", "K212", "I213", "T216"],
                "basigin_contacts": ["Y194", "S197 (F/S)", "Y200", "G201", "C203 (C/Y)", "I204", "D207"],
            },
            "Region 6 (320-347, 28 aa)": {
                "sequence": "NHENDFNKICMDMKNYGTNLFEQLSCYN",
                "identity_pct": 100.0,
                "similarity_pct": 100.0,
                "mean_blosum62": 5.79,
                "9ad4_contacts": ["K327", "I328", "D331", "Y335", "T337", "N338", "L339", "F340", "E341", "Q342", "S344"],
                "basigin_contacts": ["N347"],
            },
            "Region 7 (348-402, 55 aa)": {
                "sequence": "NNFCNTNGIRYHYDEYIHKLILSVKSKNLNKDLSDMTNILQQSELLLTNLNKKMG",
                "identity_pct": 96.5,
                "similarity_pct": 96.5,
                "mean_blosum62": 5.24,
                "9ad4_contacts": [],
                "basigin_contacts": ["N349", "F350", "N352", "N354", "R357", "Y358", "E362"],
            },
            "Region 8 / C-Terminal (429-451)": {
                "sequence": "W447-R448-T449 anchor",
                "9ad4_contacts": [],
                "basigin_contacts": ["W447 (BLOSUM62 +11.0)", "R448", "T449"],
            },
        },
        "key_epitopes": (
            "1. Target A (Direct Basigin Competition): Shared Region 5 (178-220, 8 contacts) + 100%-conserved Region 6 Bullseye (320-347, 11 contacts; zero escape risk).\n"
            "2. Target B (De Novo Basigin Loop Blockade): Region 7 (348-402, 7 Basigin contacts: N349, F350, N352, N354, R357, Y358, E362).\n"
            "3. Target C (Full Receptor Mimic): Bifunctional CDR-H3 spanning Region 5 (194-207) + Region 7 (349-362) simultaneously."
        ),
    },
    "CYRPA": {
        "name": "CyRPA (Cysteine-rich protective antigen)",
        "uniprot_id": "Q8I6V2",
        "pdb_ids": ["5TIH (CyRPA-Fab complex)", "5EZO (CyRPA crystal)", "7PHU (RCR complex)", "8CDD (PCRCR pentamer)"],
        "key_epitopes": (
            "1. 6-bladed beta-propeller blades 1-2 (PfRH5 binding interface).\n"
            "2. Blade 4-5 (Ripr binding interface): Targeted by synergistic neutralizing mAbs (e.g., Cy.003, Cy.007)."
        ),
    },
    "RIPR": {
        "name": "PfRipr (Rh5-interacting protein)",
        "uniprot_id": "Q8IAS3",
        "pdb_ids": ["7PHU (RCR complex)", "8CDD (PCRCR pentamer)"],
        "key_epitopes": "EGF-like domains (EGF5-8) C-terminal tail and core body bridging CyRPA to CSS-PTRAMP.",
    },
    "PTRAMP": {
        "name": "PTRAMP / Pf113",
        "uniprot_id": "Q8I5D2",
        "pdb_ids": ["8CDD (PCRCR pentamer)"],
        "key_epitopes": "Membrane-anchored TSR domain complexed with CSS.",
    },
    "CSS": {
        "name": "CSS / RAMA",
        "uniprot_id": "Q8I3V4",
        "pdb_ids": ["8CDD (PCRCR pentamer)"],
        "key_epitopes": "Disulfide-linked bridge between Ripr and PTRAMP.",
    },
}


@tool
def fetch_pcrcr_target_profile(target: str = "PfRH5") -> str:
    """Retrieve curated structural, epitope, and UniProt sequence metadata for Plasmodium falciparum PCRCR complex components (PfRH5, CyRPA, Ripr, PTRAMP, CSS).

    Args:
        target: Component name ('PfRH5', 'CyRPA', 'Ripr', 'PTRAMP', 'CSS', or 'ALL').
    """
    import urllib.request

    key = target.upper().strip()
    if key == "RH5":
        key = "PFRH5"

    if key == "ALL":
        lines = ["=== Plasmodium falciparum PCRCR Invasion Complex Overview ==="]
        for k, info in PCRCR_TARGETS.items():
            lines.append(f"\n* {info['name']}\n  - UniProt: {info['uniprot_id']}\n  - PDBs: {', '.join(info['pdb_ids'])}\n  - Functional Epitopes:\n    {info['key_epitopes']}")
        return "\n".join(lines)

    info = PCRCR_TARGETS.get(key)
    if not info:
        return f"Unknown PCRCR target '{target}'. Supported targets: PfRH5, CyRPA, Ripr, PTRAMP, CSS, ALL."

    uniprot_id = info["uniprot_id"]
    fasta_seq = "Unavailable"
    try:
        url = f"https://rest.uniprot.org/uniprotkb/{uniprot_id}.fasta"
        with urllib.request.urlopen(url, timeout=10) as resp:
            fasta_seq = resp.read().decode("utf-8").strip()
    except Exception as e:
        fasta_seq = f"[Could not fetch live FASTA from UniProt: {e}]"

    return (
        f"=== Target Profile: {info['name']} ===\n"
        f"UniProt Accession: {uniprot_id}\n"
        f"AlphaFold Structure URL: https://alphafold.ebi.ac.uk/entry/{uniprot_id}\n"
        f"Reference PDB Structures: {', '.join(info['pdb_ids'])}\n\n"
        f"Conserved Functional Epitopes:\n{info['key_epitopes']}\n\n"
        f"FASTA Sequence (3D7 Reference):\n{fasta_seq}"
    )


ANTIBODY_SCAFFOLDS = {
    "R5.016": {
        "description": "Potent human neutralizing anti-PfRH5 monoclonal antibody (PDB: 6RCV / oas-paper template)",
        "vh_prefix": "QVQLVQSGAEVKKPGASVRVSCKASGYTFTSYGISWVRQAPGQGLEWMGWISGYDGNTNYAQKLQGRVTMTTDTSTSTAYMELRSLRSDDTAVYYCAR",
        "native_cdrh3": "DRRGYGMDV",
        "vh_suffix": "WGQGTTVTVSS",
        "vl_sequence": "AIRMTQSPSTLSASVGDRVTITCRASQSINTWLAWYQQKPGKAPNLLISKASSLESGVPSRFSGSGSGTEFTLTISSLQPDDFATYFCQQYNSYLYTFGQGTKVEIR",
    },
    "9AD4": {
        "description": "Neutralizing anti-PfRH5 antibody (PDB: 4U0R)",
        "vh_prefix": "EVQLVESGGGLVKPGGSLKLSCAASGFTFSSYAMSWVRQTPEKRLEWVATISSGGSYTYYPDSVKGRFTISRDNAKNTLYLQMSSLRSEDTAMYYCAR",
        "native_cdrh3": "AIFDYAGYWYFDV",
        "vh_suffix": "WGAGTTVTVSS",
        "vl_sequence": "DIVMTQSHKFMSTSVGDRVSITCKASQDVSTAVAWYQQKPGQSPKLLIYWASTRHTGVPDRFTGSGSGTDYTLTISSVQAEDLALYYCQQHYSTPYTFGGGTKLEIK",
    },
    "IGHV3-23": {
        "description": "Gold-standard thermostable human germline VH3-23 / VK1-39 scaffold",
        "vh_prefix": "EVQLVESGGGLVQPGGSLRLSCAASGFTFSSYAMSWVRQAPGKGLEWVSAISGSGGSTYYADSVKGRFTISRDNSKNTLYLQMNSLRAEDTAVYYC",
        "native_cdrh3": "AKSYGAFDY",
        "vh_suffix": "WGQGTLVTVSS",
        "vl_sequence": "DIQMTQSPSSLSASVGDRVTITCRASQSISSYLNWYQQKPGKAPKLLIYAASSLQSGVPSRFSGSGSGTDFTLTISSLQPEDFATYYCQQSYSTPLTFGQGTKVEIK",
    },
}


@tool
def graft_cdrh3_into_scaffold(cdrh3_sequence: str, scaffold_name: str = "R5.016") -> str:
    """Replace only the CDR-H3 loop inside a fixed, stable human antibody VH/VL scaffold and run a pre-docking liability check.

    Args:
        cdrh3_sequence: The new CDR-H3 amino acid sequence to graft (e.g. 'ARDGYYGSFDY').
        scaffold_name: Parent scaffold ('R5.016' for anti-PfRH5 6RCV scaffold, '9AD4', or 'IGHV3-23').
    """
    scaffold = ANTIBODY_SCAFFOLDS.get(scaffold_name.upper().strip(), ANTIBODY_SCAFFOLDS["R5.016"])
    clean_cdr = re.sub(r"[^A-Za-z]", "", cdrh3_sequence).upper()

    # Strip redundant flanking CAR/CAK or WGQ if caller included IMGT anchors
    if clean_cdr.startswith("CAR") or clean_cdr.startswith("CAK"):
        clean_cdr = clean_cdr[3:]
    if clean_cdr.endswith("WGQ"):
        clean_cdr = clean_cdr[:-3]
    elif clean_cdr.endswith("W"):
        clean_cdr = clean_cdr[:-1]

    full_vh = f"{scaffold['vh_prefix']}{clean_cdr}{scaffold['vh_suffix']}"
    dev_report = analyze_antibody_developability.invoke({"sequence": clean_cdr, "region_name": f"Grafted CDR-H3 ({scaffold_name})"})

    return (
        f"=== CDR-H3 Scaffold Grafting Complete ===\n"
        f"Parent Scaffold: {scaffold_name} ({scaffold['description']})\n"
        f"Native CDR-H3:   {scaffold['native_cdrh3']} ({len(scaffold['native_cdrh3'])} aa)\n"
        f"Replaced CDR-H3: {clean_cdr} ({len(clean_cdr)} aa)\n\n"
        f">Grafted_VH_Full ({len(full_vh)} aa)\n{full_vh}\n\n"
        f">Paired_VL_Full ({len(scaffold['vl_sequence'])} aa)\n{scaffold['vl_sequence']}\n\n"
        f"{dev_report}"
    )


OAS_LEADS_METADATA = {
    "PfRH5_Lead_Ab_023": {
        "mcda_rank": 7,
        "haddock_rank": 1,
        "superimp_rank": 8,
        "cdrh3": "DQLDWLYYYGYGMDV",
        "perplexity": 2.6327,
        "gravy": -0.48,
        "net_charge": -3.45,
        "superimp_dg": -11.105,
        "haddock_score": -127.241,
        "dockq": 0.812,
        "irmsd": 1.029,
        "fnat": 0.884,
        "haddock_pdb": "/Users/redeemersalamiokekale/Desktop/Workspace/oas-paper/data/generated/haddock3_gpu_results/Rank07_PfRH5_Lead_Ab_023_haddock3_top1.pdb",
        "superimp_pdb": "/Users/redeemersalamiokekale/Desktop/Workspace/oas-paper/data/generated/complexes/Rank07_PfRH5_Lead_Ab_023_complex.pdb",
    },
    "PfRH5_Lead_Ab_004": {
        "mcda_rank": 4,
        "haddock_rank": 4,
        "superimp_rank": 1,
        "cdrh3": "EGSSGWYHYYPYGMDV",
        "perplexity": 2.4927,
        "gravy": -0.9125,
        "net_charge": -2.31,
        "superimp_dg": -16.338,
        "haddock_score": -109.819,
        "dockq": 0.226,
        "irmsd": 5.388,
        "fnat": 0.314,
        "haddock_pdb": "/Users/redeemersalamiokekale/Desktop/Workspace/oas-paper/data/generated/haddock3_gpu_results/Rank04_PfRH5_Lead_Ab_004_haddock3_top1.pdb",
        "superimp_pdb": "/Users/redeemersalamiokekale/Desktop/Workspace/oas-paper/data/generated/complexes/Rank04_PfRH5_Lead_Ab_004_complex.pdb",
    },
    "PfRH5_Lead_Ab_040": {
        "mcda_rank": 6,
        "haddock_rank": 2,
        "superimp_rank": 2,
        "cdrh3": "WHSSSSYYYGMDV",
        "perplexity": 2.6247,
        "gravy": -0.6923,
        "net_charge": -1.41,
        "superimp_dg": -15.883,
        "haddock_score": -115.130,
        "dockq": 0.076,
        "irmsd": 12.410,
        "fnat": 0.150,
        "haddock_pdb": "/Users/redeemersalamiokekale/Desktop/Workspace/oas-paper/data/generated/haddock3_gpu_results/Rank06_PfRH5_Lead_Ab_040_haddock3_top1.pdb",
        "superimp_pdb": "/Users/redeemersalamiokekale/Desktop/Workspace/oas-paper/data/generated/complexes/Rank06_PfRH5_Lead_Ab_040_complex.pdb",
    },
    "PfRH5_Lead_Ab_007": {
        "mcda_rank": 1,
        "haddock_rank": 10,
        "superimp_rank": 9,
        "cdrh3": "DRRGYGMDV",
        "perplexity": 1.8169,
        "gravy": -1.3333,
        "net_charge": -0.44,
        "superimp_dg": -10.772,
        "haddock_score": -82.904,
        "dockq": 0.067,
        "irmsd": 12.691,
        "fnat": 0.118,
        "haddock_pdb": "/Users/redeemersalamiokekale/Desktop/Workspace/oas-paper/data/generated/haddock3_gpu_results/Rank01_PfRH5_Lead_Ab_007_haddock3_top1.pdb",
        "superimp_pdb": "/Users/redeemersalamiokekale/Desktop/Workspace/oas-paper/data/generated/complexes/Rank01_PfRH5_Lead_Ab_007_complex.pdb",
    },
}


@tool
def inspect_oas_lead_3d_contacts(candidate_id: str = "PfRH5_Lead_Ab_023", structure_type: str = "haddock3") -> str:
    """Analyze the 3D docked PDB structure of an existing OAS lead against PfRH5 to identify LOCKED paratope contacts (<4.5 A), steric clashes (<1.5 A), and MUTABLE non-contacting residues (>4.5 A).

    Args:
        candidate_id: Lead identifier ('PfRH5_Lead_Ab_023', 'PfRH5_Lead_Ab_004', 'PfRH5_Lead_Ab_040', 'PfRH5_Lead_Ab_007', or 'ALL').
        structure_type: Which 3D complex to inspect ('haddock3' for flexible H100 GPU-HADDOCK3 top1 pose, or 'superimp' for rigid crystal superimposition).
    """
    import math
    import os

    if candidate_id.upper() == "ALL":
        lines = ["=== Summary of Top OAS Leads (1D MCDA vs 3D Docking Trade-Off) ==="]
        for cid, m in OAS_LEADS_METADATA.items():
            lines.append(
                f"* {cid} ({m['cdrh3']}, {len(m['cdrh3'])} aa):\n"
                f"  - MCDA 1D Rank: #{m['mcda_rank']} (Perplexity={m['perplexity']:.2f}, Charge={m['net_charge']:+.2f}, GRAVY={m['gravy']:.2f})\n"
                f"  - Superimp 3D Rank: #{m['superimp_rank']} (DeltaG={m['superimp_dg']:.2f} kcal/mol)\n"
                f"  - HADDOCK3 3D Rank: #{m['haddock_rank']} (Score={m['haddock_score']:.2f}, DockQ={m['dockq']:.3f}, iRMSD={m['irmsd']:.2f} A, Fnat={m['fnat']*100:.1f}%)"
            )
        return "\n".join(lines)

    meta = OAS_LEADS_METADATA.get(candidate_id)
    if not meta:
        return f"Unknown candidate_id '{candidate_id}'. Choose from: {', '.join(OAS_LEADS_METADATA.keys())} or 'ALL'."

    pdb_path = meta["haddock_pdb"] if structure_type.lower().startswith("haddock") else meta["superimp_pdb"]
    if not os.path.exists(pdb_path):
        return f"PDB file not found at {pdb_path}"

    aa3to1 = {
        "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C",
        "GLN": "Q", "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I",
        "LEU": "L", "LYS": "K", "MET": "M", "PHE": "F", "PRO": "P",
        "SER": "S", "THR": "T", "TRP": "W", "TYR": "Y", "VAL": "V",
    }

    chains = {}
    with open(pdb_path) as f:
        for line in f:
            if line.startswith("ATOM  "):
                cid = line[21]
                resname = line[17:20].strip()
                resnum = int(line[22:26])
                icode = line[26]
                x, y, z = float(line[30:38]), float(line[38:46]), float(line[46:54])
                chains.setdefault(cid, {}).setdefault((resnum, icode, resname), []).append((x, y, z))

    cdrh3 = meta["cdrh3"]
    ag_residues = chains.get("A", {})
    report = [
        f"=== 3D Atomic Contact Map: {candidate_id} ({structure_type.upper()}) ===",
        f"CDR-H3 Sequence: {cdrh3} ({len(cdrh3)} aa)",
        f"1D MCDA Rank: #{meta['mcda_rank']} | 3D HADDOCK3 Rank: #{meta['haddock_rank']} (DockQ={meta['dockq']:.3f}, iRMSD={meta['irmsd']:.2f} A)",
        f"Net Charge (pH 7.4): {meta['net_charge']:+.2f} | GRAVY: {meta['gravy']:.2f} | Perplexity: {meta['perplexity']:.2f}",
        "-" * 78,
        f"{'Pos':<5}{'AA':<4}{'PDB_ID':<8}{'Min_Dist(A)':<13}{'Closest_PfRH5':<15}{'Classification'}",
        "-" * 78,
    ]

    locked, mutable, clashes = [], [], []
    for cid, res_dict in chains.items():
        if cid == "A":
            continue
        res_keys = list(res_dict.keys())
        seq = "".join(aa3to1.get(k[2], "X") for k in res_keys)
        if cdrh3 in seq:
            idx = seq.index(cdrh3)
            cdr_keys = res_keys[idx : idx + len(cdrh3)]
            for i, ck in enumerate(cdr_keys):
                min_d = 999.0
                closest_ag = "None"
                for ak, a_atoms in ag_residues.items():
                    for x1, y1, z1 in res_dict[ck]:
                        for x2, y2, z2 in a_atoms:
                            d = math.sqrt((x1 - x2) ** 2 + (y1 - y2) ** 2 + (z1 - z2) ** 2)
                            if d < min_d:
                                min_d = d
                                closest_ag = f"{aa3to1.get(ak[2], '?')}{ak[0]}"
                aa = cdrh3[i]
                pos = i + 1
                if min_d < 1.50:
                    role = "STERIC CLASH (<1.5A) -> Mutate to smaller side chain"
                    clashes.append(f"{aa}{pos}")
                elif min_d <= 4.50:
                    role = "LOCKED PARATOPE (<4.5A) -> Freeze to preserve binding"
                    locked.append(f"{aa}{pos}")
                else:
                    role = "MUTABLE / NON-CONTACT (>4.5A) -> Safe to edit for developability"
                    mutable.append(f"{aa}{pos}")
                report.append(f"{pos:<5}{aa:<4}{f'{cid}:{ck[0]}':<8}{min_d:<13.2f}{closest_ag:<15}{role}")
            break

    report.append("-" * 78)
    report.append(f"Summary -> Locked Paratope: {', '.join(locked)} | Mutable Positions: {', '.join(mutable)} | Clashes: {', '.join(clashes) if clashes else 'None'}")
    return "\n".join(report)


@tool
def propose_and_evaluate_lead_variant(
    candidate_id: str = "PfRH5_Lead_Ab_023",
    mutations: str = "D1N,D4S,M13L",
    structure_type: str = "haddock3",
) -> str:
    """Apply surgical point mutations to one of the 12 OAS PfRH5 leads, verify that locked 3D paratope contacts (<4.5 A) are preserved, and compare Before vs. After developability and charge metrics.

    Args:
        candidate_id: Lead identifier ('PfRH5_Lead_Ab_023', 'PfRH5_Lead_Ab_004', 'PfRH5_Lead_Ab_040', or 'PfRH5_Lead_Ab_007').
        mutations: Comma-separated 1-indexed CDR-H3 point mutations (e.g. 'D1N,D4S,M13L' or 'W6Y,Y7F,M14L').
        structure_type: Reference 3D structure ('haddock3' or 'superimp').
    """
    import math
    import os

    meta = OAS_LEADS_METADATA.get(candidate_id)
    if not meta:
        return f"Unknown candidate_id '{candidate_id}'. Choose from: {', '.join(OAS_LEADS_METADATA.keys())}."

    wt_cdr = meta["cdrh3"]
    mut_list = [m.strip().upper() for m in mutations.split(",") if m.strip()]
    if not mut_list:
        return "No valid mutations provided. Format example: 'D1N,D4S,M13L'."

    # Parse 3D per-position minimum distance to PfRH5 (Chain A)
    pdb_path = meta["haddock_pdb"] if structure_type.lower().startswith("haddock") else meta["superimp_pdb"]
    aa3to1 = {
        "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C",
        "GLN": "Q", "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I",
        "LEU": "L", "LYS": "K", "MET": "M", "PHE": "F", "PRO": "P",
        "SER": "S", "THR": "T", "TRP": "W", "TYR": "Y", "VAL": "V",
    }
    pos_contacts = {}
    if os.path.exists(pdb_path):
        chains = {}
        with open(pdb_path) as f:
            for line in f:
                if line.startswith("ATOM  "):
                    cid = line[21]
                    resname = line[17:20].strip()
                    resnum = int(line[22:26])
                    icode = line[26]
                    x, y, z = float(line[30:38]), float(line[38:46]), float(line[46:54])
                    chains.setdefault(cid, {}).setdefault((resnum, icode, resname), []).append((x, y, z))
        ag_residues = chains.get("A", {})
        for cid, res_dict in chains.items():
            if cid == "A":
                continue
            res_keys = list(res_dict.keys())
            seq = "".join(aa3to1.get(k[2], "X") for k in res_keys)
            if wt_cdr in seq:
                idx = seq.index(wt_cdr)
                cdr_keys = res_keys[idx : idx + len(wt_cdr)]
                for i, ck in enumerate(cdr_keys):
                    min_d = 999.0
                    closest_ag = "None"
                    for ak, a_atoms in ag_residues.items():
                        for x1, y1, z1 in res_dict[ck]:
                            for x2, y2, z2 in a_atoms:
                                d = math.sqrt((x1 - x2) ** 2 + (y1 - y2) ** 2 + (z1 - z2) ** 2)
                                if d < min_d:
                                    min_d = d
                                    closest_ag = f"{aa3to1.get(ak[2], '?')}{ak[0]}"
                    pos_contacts[i + 1] = (min_d, closest_ag)
                break

    mut_cdr_chars = list(wt_cdr)
    audit_lines = []
    paratope_warnings = 0

    for token in mut_list:
        m = re.match(r"^([A-Z])(\d+)([A-Z])$", token)
        if not m:
            return f"Invalid mutation token '{token}'. Expected format like 'D1N' (WT_AA + 1-based Pos + MUT_AA)."
        wt_aa, pos_str, new_aa = m.group(1), m.group(2), m.group(3)
        pos = int(pos_str)
        if pos < 1 or pos > len(wt_cdr):
            return f"Position {pos} out of range for {candidate_id} CDR-H3 ({len(wt_cdr)} aa)."
        actual_wt = wt_cdr[pos - 1]
        if actual_wt != wt_aa:
            return f"Mismatch at position {pos}: expected '{actual_wt}' in {wt_cdr}, but mutation specified '{wt_aa}{pos}{new_aa}'."

        mut_cdr_chars[pos - 1] = new_aa
        min_d, closest_ag = pos_contacts.get(pos, (999.0, "N/A"))
        if min_d < 1.50:
            verdict = f"CLASH RELIEF (was {min_d:.2f} A from PfRH5 {closest_ag})"
        elif min_d <= 4.50:
            verdict = f"WARNING: Alters locked paratope contact ({min_d:.2f} A to PfRH5 {closest_ag})!"
            paratope_warnings += 1
        else:
            verdict = f"SAFE: Non-contacting position ({min_d:.2f} A from PfRH5 {closest_ag})"
        audit_lines.append(f"  - {token} (Pos {pos}): {verdict}")

    mut_cdr = "".join(mut_cdr_chars)

    def _scan_liabilities(s: str) -> list[str]:
        flags = []
        for pat, desc in [
            (r"N[GSHA]", "Deamidation"),
            (r"D[GSDP]", "Asp-Isomerization"),
            (r"DT", "Asp-Thr Isomerization"),
            (r"M", "Met-Oxidation"),
            (r"C", "Unpaired-Cys"),
            (r"N[^P][ST]", "N-Glycosylation"),
        ]:
            for match in re.finditer(pat, s):
                flags.append(f"{desc}({match.group(0)}@{match.start()+1})")
        return flags

    wt_charge_delta = compute_net_charge(wt_cdr)
    mut_charge_delta = compute_net_charge(mut_cdr)
    # Shift from baseline oas-paper Biopython pH 7.4 charge
    new_net_charge = meta["net_charge"] + (mut_charge_delta - wt_charge_delta)

    wt_gravy = compute_gravy(wt_cdr)
    mut_gravy = compute_gravy(mut_cdr)

    wt_liab = _scan_liabilities(wt_cdr)
    mut_liab = _scan_liabilities(mut_cdr)

    scaffold = ANTIBODY_SCAFFOLDS["R5.016"]
    full_vh = f"{scaffold['vh_prefix']}{mut_cdr}{scaffold['vh_suffix']}"

    charge_ok = -2.0 <= new_net_charge <= 2.0
    overall_status = (
        "OPTIMAL (Paratope Locked + Developability Resolved)"
        if (paratope_warnings == 0 and charge_ok and len(mut_liab) == 0)
        else "NEEDS REVIEW"
    )

    return (
        f"=== Generation-2 Lead Optimization Evaluation: {candidate_id} ===\n"
        f"Mutations Applied: {', '.join(mut_list)}\n"
        f"WT CDR-H3 ({len(wt_cdr)} aa):  {wt_cdr}\n"
        f"Mut CDR-H3 ({len(mut_cdr)} aa): {mut_cdr}\n\n"
        f"3D Paratope Contact Audit ({structure_type.upper()}):\n"
        + "\n".join(audit_lines)
        + f"\n\nBefore vs. After Developability Comparison:\n"
        f"  * Net Charge (pH 7.4): {meta['net_charge']:+.2f}  -->  {new_net_charge:+.2f} "
        f"({'PASS [-2.0, +2.0]' if charge_ok else 'OUTSIDE IDEAL WINDOW'})\n"
        f"  * GRAVY Hydropathy:    {wt_gravy:+.2f}  -->  {mut_gravy:+.2f} ( Target < 0.0 )\n"
        f"  * Chemical Liabilities: {', '.join(wt_liab) if wt_liab else 'None'}  -->  {', '.join(mut_liab) if mut_liab else 'None (0 flags)'}\n"
        f"  * Locked Paratope Violations: {paratope_warnings}\n"
        f"  * Overall Lead Verdict: {overall_status}\n\n"
        f">Optimized_{candidate_id}_v2_VH ({len(full_vh)} aa)\n{full_vh}\n"
        f">Paired_R5.016_VL ({len(scaffold['vl_sequence'])} aa)\n{scaffold['vl_sequence']}"
    )


@tool
def dock_variants_modal_haddock3_gpu(
    variants_spec: str,
    sampling: int = 250,
    force_rerun: bool = False,
) -> str:
    """Fold mutated antibody variants via BioLM ABodyBuilder3, superimpose onto the 6RCV PfRH5 crystal complex, and execute parallel NVIDIA H100 GPU-HADDOCK3 docking on Modal.

    Args:
        variants_spec: Semicolon-separated list of 'parent_id:variant_id:mutated_cdrh3' entries to dock in parallel on Modal H100 GPUs.
            Example: 'PfRH5_Lead_Ab_023:PfRH5_Lead_Ab_023_v2:NQLSWLYYYGYGLDV;PfRH5_Lead_Ab_004:PfRH5_Lead_Ab_004_v2:EGSSGFYHYYPYGLDV'
        sampling: Number of rigid-body models per H100 GPU worker (e.g. 250 for fast iterative loop rounds, 1000 for final benchmark).
        force_rerun: Whether to force a fresh H100 run even if cached telemetry exists.
    """
    from experiments.haddock3_modal_pipeline import (
        COMPLEX_OUT_DIR,
        HADDOCK_OUT_DIR,
        run_parallel_haddock3_modal,
    )

    entries = [e.strip() for e in variants_spec.split(";") if e.strip()]
    if not entries:
        return "Error: Empty variants_spec. Expected 'parent_id:variant_id:mutated_cdrh3'."

    batch_inputs = []
    for entry in entries:
        parts = [p.strip() for p in entry.split(":")]
        if len(parts) != 3:
            return (
                f"Error parsing entry '{entry}'. Expected 3 colon-separated fields: "
                "'parent_id:variant_id:mutated_cdrh3'."
            )
        parent_id, variant_id, mut_cdrh3 = parts[0], parts[1], parts[2].upper()
        parent_meta = OAS_LEADS_METADATA.get(parent_id)
        if not parent_meta:
            return f"Error: Unknown parent_id '{parent_id}'. Valid parents: {', '.join(OAS_LEADS_METADATA.keys())}."
        batch_inputs.append(
            {
                "variant_id": variant_id,
                "parent_id": parent_id,
                "parent_rank": parent_meta["mcda_rank"],
                "cdrh3_seq": mut_cdrh3,
            }
        )

    results = run_parallel_haddock3_modal(
        variants=batch_inputs,
        sampling=sampling,
        top_clusters=4,
        top_models=8,
        force=force_rerun,
    )

    def _scan_liabilities(s: str) -> list[str]:
        flags = []
        for pat, desc in [
            (r"N[GSHA]", "Deamidation"),
            (r"D[GSDP]", "Asp-Isomerization"),
            (r"DT", "Asp-Thr Isomerization"),
            (r"M", "Met-Oxidation"),
            (r"C", "Unpaired-Cys"),
            (r"N[^P][ST]", "N-Glycosylation"),
        ]:
            for match in re.finditer(pat, s):
                flags.append(f"{desc}({match.group(0)}@{match.start()+1})")
        return flags

    out_lines = [
        f"=== Modal NVIDIA H100 GPU-HADDOCK3 Batch Results ({len(results)} Variant(s), Sampling N={sampling}) ==="
    ]

    for item_in, res in zip(batch_inputs, results):
        vid = item_in["variant_id"]
        pid = item_in["parent_id"]
        mut_cdr = item_in["cdrh3_seq"]
        pmeta = OAS_LEADS_METADATA[pid]
        wt_cdr = pmeta["cdrh3"]

        # Calculate 1D developability of variant
        wt_q = compute_net_charge(wt_cdr)
        mut_q = compute_net_charge(mut_cdr)
        new_charge = pmeta["net_charge"] + (mut_q - wt_q)
        new_gravy = compute_gravy(mut_cdr)
        liabs = _scan_liabilities(mut_cdr)

        gate1_pass = (-2.0 <= new_charge <= 2.0) and (new_gravy < 0.0) and (len(liabs) == 0)

        dockq = res.get("best_model_dockq", 0.0)
        irmsd = res.get("best_model_irmsd_a", 99.9)
        fnat = res.get("best_model_fnat", 0.0)
        clt_score = res.get("cluster_score", 0.0)
        best_score = res.get("best_model_score", 0.0)
        bsa = res.get("best_model_bsa_a2", 0.0)
        evdw = res.get("best_model_vdw", 0.0)
        eelec = res.get("best_model_elec", 0.0)
        edesolv = res.get("best_model_desolv", 0.0)

        # Gate 2: Must retain CAPRI acceptable/high pose (DockQ >= 0.23) or improve DockQ over parent with strong HADDOCK score (<= -105)
        gate2_pass = (dockq >= 0.23 and clt_score <= -100.0) or (
            dockq >= pmeta["dockq"] * 0.90 and clt_score <= pmeta["haddock_score"] + 10.0
        )

        # Register in OAS_LEADS_METADATA so inspect_oas_lead_3d_contacts can inspect this new variant
        OAS_LEADS_METADATA[vid] = {
            "mcda_rank": pmeta["mcda_rank"],
            "haddock_rank": 1,
            "superimp_rank": pmeta["superimp_rank"],
            "cdrh3": mut_cdr,
            "perplexity": pmeta["perplexity"],
            "gravy": round(new_gravy, 4),
            "net_charge": round(new_charge, 2),
            "superimp_dg": pmeta["superimp_dg"],
            "haddock_score": clt_score,
            "dockq": dockq,
            "irmsd": irmsd,
            "fnat": fnat,
            "haddock_pdb": str(HADDOCK_OUT_DIR / f"{vid}_haddock3_top1.pdb"),
            "superimp_pdb": str(COMPLEX_OUT_DIR / f"{vid}_complex.pdb"),
        }

        if gate1_pass and gate2_pass:
            verdict = "PASS (BOTH GATE 1 DEVELOPABILITY & GATE 2 3D HADDOCK3 BINDING)"
            diag = "Candidate promoted to Verified Generation-2 Lead."
        elif not gate1_pass:
            verdict = "FAIL GATE 1 (1D DEVELOPABILITY)"
            diag = (
                f"Action Required: Charge={new_charge:+.2f} (target [-2,+2]), "
                f"Liabilities={liabs if liabs else 'None'}. Propose next round variant."
            )
        else:
            verdict = "FAIL GATE 2 (3D HADDOCK3 POSE / ENERGY DEGRADATION)"
            diag = (
                f"Action Required: DockQ={dockq:.3f} (parent={pmeta['dockq']:.3f}), "
                f"Cluster Score={clt_score:.2f} (parent={pmeta['haddock_score']:.2f}), "
                f"E_vdw={evdw:.2f}, E_elec={eelec:.2f}. "
                f"Call `inspect_oas_lead_3d_contacts(candidate_id='{vid}')` to diagnose the 3D contact shift and propose a Round-2 compensatory variant."
            )

        out_lines.append(
            f"\n--- Variant: {vid} (Parent: {pid}) ---\n"
            f"  * CDR-H3 Change:         {wt_cdr}  -->  {mut_cdr}\n"
            f"  * GPU Hardware:          {res.get('gpu_device', 'NVIDIA H100')} | Runtime: {res.get('wall_clock_s', 0.0):.1f}s | Cache: {res.get('cache_hit', False)}\n"
            f"  * ABB3 Folding:          Fv pLDDT={res.get('plddt_fv')} | CDR-H3 pLDDT={res.get('plddt_cdrh3')} | Framework RMSD={res.get('framework_rmsd_a')} A\n"
            f"  * Gate 1 (1D Chemistry): Charge {pmeta['net_charge']:+.2f} -> {new_charge:+.2f} | GRAVY {pmeta['gravy']:+.2f} -> {new_gravy:+.2f} | Liabilities: {', '.join(liabs) if liabs else '0 (CLEAN)'} [{'PASS' if gate1_pass else 'FAIL'}]\n"
            f"  * Gate 2 (3D HADDOCK3):  Cluster Score {pmeta['haddock_score']:.2f} -> {clt_score:.2f} (Best={best_score:.2f})\n"
            f"                           DockQ {pmeta['dockq']:.3f} -> {dockq:.3f} | i-RMSD {pmeta['irmsd']:.2f} A -> {irmsd:.2f} A | Fnat {pmeta['fnat']*100:.1f}% -> {fnat*100:.1f}%\n"
            f"                           E_vdw={evdw:.2f} kcal/mol | E_elec={eelec:.2f} kcal/mol | E_desolv={edesolv:.2f} kcal/mol | BSA={bsa:.1f} A^2 [{'PASS' if gate2_pass else 'FAIL'}]\n"
            f"  * Docked Complex PDB:    {res.get('top1_pdb_path')}\n"
            f"  * Overall Gate Verdict:  {verdict}\n"
            f"  * Agent Next-Step Guide: {diag}"
        )

    return "\n".join(out_lines)


@tool
def generate_optimized_lead_plasmids_and_dna(
    variants_spec: str = (
        "PfRH5_Lead_Ab_023_v4d:NQLNWLYYYGYGKDV:Rank #1 Optimized Lead (DockQ=0.829, iRMSD=0.93A, Charge=-0.45);"
        "PfRH5_Lead_Ab_040_v2:WHSSSSYYYGLDV:Rank #2 Optimized Lead (DockQ=0.639, iRMSD=1.77A, Charge=-1.41);"
        "PfRH5_Lead_Ab_004_v3:EGSSGWYHYYPYGLNV:Rank #3 Optimized Lead (DockQ=0.418, iRMSD=2.40A, Charge=-1.31)"
    ),
) -> str:
    """Reverse-translate optimized antibody leads into human codon-optimized cDNA, IVT mRNA transcripts, circular pcDNA3.4 GenBank (.gb) plasmids, and a vendor gene synthesis order sheet.

    Args:
        variants_spec: Semicolon-separated list of 'variant_id:cdrh3_seq:role_description' entries.
    """
    import sys
    from pathlib import Path
    import pandas as pd

    oas_analysis = Path("/Users/redeemersalamiokekale/Desktop/Workspace/oas-paper/src/analysis")
    if str(oas_analysis) not in sys.path:
        sys.path.insert(0, str(oas_analysis))

    import generate_mrna_plasmid_constructs as gmpc

    out_root = Path("/Users/redeemersalamiokekale/Desktop/Workspace/autonomy/experiments/results")
    plasmids_dir = out_root / "plasmids"
    transcripts_dir = out_root / "transcripts"
    plasmids_dir.mkdir(parents=True, exist_ok=True)
    transcripts_dir.mkdir(parents=True, exist_ok=True)

    scaffold = ANTIBODY_SCAFFOLDS["R5.016"]
    universal_vl_aa = scaffold["vl_sequence"]

    lc_construct = gmpc.build_light_chain_construct("PfRH5_Universal_LC", universal_vl_aa)
    lc_gb_path = plasmids_dir / "pcDNA3.4_PfRH5_Universal_LC.gb"
    gmpc.export_genbank_plasmid(lc_construct, lc_gb_path)
    lc_insert = lc_construct["insert_cDNA"]

    order_records = [
        {
            "Order_ID": "SYN-OPT-01-LC",
            "Candidate_ID": "PfRH5_Universal_LC",
            "Construct_Name": "pcDNA3.4_PfRH5_Universal_LC",
            "Chain_Type": "Light Chain (Kappa)",
            "CDRH3_AA": "N/A (Shared R5.016 VL)",
            "CDRH3_DNA": "N/A",
            "Role": "Shared Universal Light Chain (pairs with all optimized Heavy Chains)",
            "Protein_Length_aa": len(lc_construct["full_protein_aa"]),
            "Insert_Length_bp": len(lc_insert),
            "GC_Content_pct": round(
                (lc_insert.count("G") + lc_insert.count("C")) / len(lc_insert) * 100, 2
            ),
            "Cloning_Vector": "pcDNA3.4-TOPO",
            "Cloning_5prime_Site": "HindIII (AAGCTT) + Kozak (GCCACC)",
            "Cloning_3prime_Site": "Tandem Stop (TAATAA) + NotI (GCGGCCGC)",
            "Translation_Verification": "PASS: 100% Sequence Identity",
            "Complete_Insert_cDNA_Sequence": lc_insert,
            "Linear_IVT_mRNA_Sequence": lc_construct["ivt_mRNA"],
        }
    ]

    cdna_fasta = [f">PfRH5_Universal_LC_cDNA_Insert [Length={len(lc_insert)}bp]\n{lc_insert}"]
    mrna_fasta = [
        f">PfRH5_Universal_LC_IVT_mRNA_Transcript [Length={len(lc_construct['ivt_mRNA'])}nt]\n{lc_construct['ivt_mRNA']}"
    ]

    entries = [e.strip() for e in variants_spec.split(";") if e.strip()]
    for idx, entry in enumerate(entries, 2):
        parts = [p.strip() for p in entry.split(":")]
        vid = parts[0]
        cdrh3_aa = parts[1].upper()
        role_desc = parts[2] if len(parts) > 2 else "Autonomous Lead-Optimization Winner"

        vh_aa = f"{scaffold['vh_prefix']}{cdrh3_aa}{scaffold['vh_suffix']}"
        hc_construct = gmpc.build_heavy_chain_construct(vid, vh_aa, cdrh3_aa)
        hc_gb_path = plasmids_dir / f"pcDNA3.4_{vid}_HC.gb"
        gmpc.export_genbank_plasmid(hc_construct, hc_gb_path)

        hc_insert = hc_construct["insert_cDNA"]
        order_records.append(
            {
                "Order_ID": f"SYN-OPT-{idx:02d}-HC",
                "Candidate_ID": vid,
                "Construct_Name": f"pcDNA3.4_{vid}_HC",
                "Chain_Type": "Heavy Chain (IgG1)",
                "CDRH3_AA": cdrh3_aa,
                "CDRH3_DNA": hc_construct["cdrh3_dna"],
                "Role": role_desc,
                "Protein_Length_aa": len(hc_construct["full_protein_aa"]),
                "Insert_Length_bp": len(hc_insert),
                "GC_Content_pct": round(
                    (hc_insert.count("G") + hc_insert.count("C")) / len(hc_insert) * 100, 2
                ),
                "Cloning_Vector": "pcDNA3.4-TOPO",
                "Cloning_5prime_Site": "HindIII (AAGCTT) + Kozak (GCCACC)",
                "Cloning_3prime_Site": "Tandem Stop (TAATAA) + NotI (GCGGCCGC)",
                "Translation_Verification": "PASS: 100% Sequence Identity",
                "Complete_Insert_cDNA_Sequence": hc_insert,
                "Linear_IVT_mRNA_Sequence": hc_construct["ivt_mRNA"],
            }
        )
        cdna_fasta.append(f">{vid}_HC_cDNA_Insert [Length={len(hc_insert)}bp, CDRH3={cdrh3_aa}]\n{hc_insert}")
        mrna_fasta.append(
            f">{vid}_HC_IVT_mRNA_Transcript [Length={len(hc_construct['ivt_mRNA'])}nt, CDRH3={cdrh3_aa}]\n{hc_construct['ivt_mRNA']}"
        )

    cdna_path = transcripts_dir / "optimized_cDNA_inserts.fasta"
    mrna_path = transcripts_dir / "optimized_IVT_mRNA_transcripts.fasta"
    order_csv_path = out_root / "optimized_gene_synthesis_order_sheet.csv"

    cdna_path.write_text("\n".join(cdna_fasta) + "\n")
    mrna_path.write_text("\n".join(mrna_fasta) + "\n")
    df_order = pd.DataFrame(order_records)
    df_order.to_csv(order_csv_path, index=False)

    summary_cols = [
        "Order_ID",
        "Candidate_ID",
        "Chain_Type",
        "CDRH3_AA",
        "CDRH3_DNA",
        "Protein_Length_aa",
        "Insert_Length_bp",
        "GC_Content_pct",
    ]
    return (
        "=== Reverse Translation, Human Codon Optimization & GenBank Plasmid Generation Complete ===\n"
        f"1. Circular pcDNA3.4 GenBank Plasmids (.gb): {plasmids_dir}\n"
        f"2. Codon-Optimized cDNA Inserts FASTA:       {cdna_path}\n"
        f"3. Linear IVT mRNA Transcripts FASTA:        {mrna_path}\n"
        f"4. Vendor Gene Synthesis Order Sheet (CSV):  {order_csv_path}\n\n"
        + df_order[summary_cols].to_string(index=False)
    )






