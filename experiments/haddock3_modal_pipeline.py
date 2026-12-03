#!/usr/bin/env python3
"""
haddock3_modal_pipeline.py
==========================
End-to-end 3D folding (BioLM ABodyBuilder3-pLDDT), crystal reference superimposition
(6rcv-PfRH5.pdb), restraint generation (ambig.tbl / unambig.tbl), and parallel
NVIDIA H100 GPU-HADDOCK3 docking on Modal for Generation-2/3 optimized antibody variants.
"""

from __future__ import annotations

import copy
import io
import json
import math
import os
import re
import sys
import time
from pathlib import Path
from typing import Any, Dict, List, Tuple

import modal
import numpy as np
import requests
from Bio.PDB import Chain as PDBChain
from Bio.PDB import Model, PDBIO, PDBParser, Structure, Superimposer
from Bio.SeqUtils import seq1
from dotenv import load_dotenv

load_dotenv()

OAS_PAPER_ROOT = Path("/Users/redeemersalamiokekale/Desktop/Workspace/oas-paper")
AUTONOMY_ROOT = Path("/Users/redeemersalamiokekale/Desktop/Workspace/autonomy")
RESULTS_DIR = AUTONOMY_ROOT / "experiments" / "results"
FV_OUT_DIR = RESULTS_DIR / "fv_pdbs"
COMPLEX_OUT_DIR = RESULTS_DIR / "complexes"
HADDOCK_OUT_DIR = RESULTS_DIR / "haddock3_gpu"

for _d in (FV_OUT_DIR, COMPLEX_OUT_DIR, HADDOCK_OUT_DIR):
    _d.mkdir(parents=True, exist_ok=True)

# Import the existing Modal App & H100 worker from oas-paper so Modal reuses the cached image
if str(OAS_PAPER_ROOT / "src" / "analysis") not in sys.path:
    sys.path.insert(0, str(OAS_PAPER_ROOT / "src" / "analysis"))

import run_haddock3_gpu_modal as h3_modal  # noqa: E402

# R5.016 Scaffold Constants (6RCV)
R5016_VH_PREFIX = (
    "QVQLVQSGAEVKKPGASVRVSCKASGYTFTSYGISWVRQAPGQGLEWMGWISGYDGNTNYAQKLQG"
    "RVTMTTDTSTSTAYMELRSLRSDDTAVYYCAR"
)
R5016_VH_SUFFIX = "WGQGTTVTVSS"
R5016_VL_SEQ = (
    "AIRMTQSPSTLSASVGDRVTITCRASQSINTWLAWYQQKPGKAPNLLISKASSLESGVPSRFSGSG"
    "SGTEFTLTISSLQPDDFATYFCQQYNSYLYTFGQGTKVEIR"
)

FR3_END_MOTIF = "TAVYYCAR"
FR4_START_MOTIF = "WGQGTTVTVSS"
VL_END_MOTIF = "FGQGTKVEIR"

AA1TO3 = {
    "A": "ALA", "R": "ARG", "N": "ASN", "D": "ASP", "C": "CYS",
    "Q": "GLN", "E": "GLU", "G": "GLY", "H": "HIS", "I": "ILE",
    "L": "LEU", "K": "LYS", "M": "MET", "F": "PHE", "P": "PRO",
    "S": "SER", "T": "THR", "W": "TRP", "Y": "TYR", "V": "VAL",
}


def fold_fv_abodybuilder3(
    variant_id: str,
    cdrh3_seq: str,
    parent_fv_pdb: Path | None = None,
) -> Dict[str, Any]:
    """Fold the full VH + VL sequence via BioLM ABodyBuilder3-pLDDT (with cached & backbone fallback)."""
    out_pdb = FV_OUT_DIR / f"{variant_id}_Fv_ABB3.pdb"
    full_vh = f"{R5016_VH_PREFIX}{cdrh3_seq}{R5016_VH_SUFFIX}"
    full_vl = R5016_VL_SEQ

    if out_pdb.exists() and out_pdb.stat().st_size > 1000:
        pdb_text = out_pdb.read_text()
        plddt_fv, plddt_cdrh3 = _extract_bfactors(pdb_text, len(cdrh3_seq))
        return {
            "variant_id": variant_id,
            "fv_pdb_path": str(out_pdb),
            "plddt_fv": plddt_fv,
            "plddt_cdrh3": plddt_cdrh3,
            "source": "cached_abb3",
        }

    api_key = os.getenv("API_KEY_BIOLM", "").strip().strip("'\"")
    if api_key:
        url = "https://biolm.ai/api/v3/abodybuilder3-plddt/predict/"
        headers = {
            "Authorization": f"Token {api_key}",
            "Content-Type": "application/json",
        }
        payload = {"params": {}, "items": [{"H": full_vh, "L": full_vl}]}
        for attempt in range(1, 2):
            try:
                resp = requests.post(url, headers=headers, json=payload, timeout=30)
                if resp.status_code == 200:
                    res_list = resp.json().get("results", [])
                    if res_list and res_list[0] and "pdb" in res_list[0]:
                        pdb_text = res_list[0]["pdb"]
                        out_pdb.write_text(pdb_text)
                        plddt_fv, plddt_cdrh3 = _extract_bfactors(pdb_text, len(cdrh3_seq))
                        return {
                            "variant_id": variant_id,
                            "fv_pdb_path": str(out_pdb),
                            "plddt_fv": plddt_fv,
                            "plddt_cdrh3": plddt_cdrh3,
                            "source": "biolm_abb3_live",
                        }
            except Exception as exc:
                print(f"[ABB3] Live API skipped ({type(exc).__name__}), using parent ABB3 3D structure + CNS topoaa sidechain builder.")

    # Fallback: thread point mutations onto parent ABB3 Fv structure if same CDRH3 length
    if parent_fv_pdb and parent_fv_pdb.exists():
        threaded_pdb = _thread_cdrh3_mutations_on_fv(parent_fv_pdb, cdrh3_seq)
        out_pdb.write_text(threaded_pdb)
        plddt_fv, plddt_cdrh3 = _extract_bfactors(threaded_pdb, len(cdrh3_seq))
        return {
            "variant_id": variant_id,
            "fv_pdb_path": str(out_pdb),
            "plddt_fv": plddt_fv,
            "plddt_cdrh3": plddt_cdrh3,
            "source": "parent_abb3_threaded",
        }

    raise RuntimeError(f"Could not fold Fv for {variant_id} via BioLM ABB3 and no parent Fv fallback found.")


def _extract_bfactors(pdb_text: str, cdrh3_len: int) -> Tuple[float | None, float | None]:
    h_res, l_res = {}, {}
    for line in pdb_text.splitlines():
        if line.startswith("ATOM  ") and line[12:16].strip() == "CA":
            try:
                ch = line[21]
                resid = int(line[22:26].strip())
                bfac = float(line[60:66].strip())
                if ch == "H":
                    h_res[resid] = bfac
                elif ch == "L":
                    l_res[resid] = bfac
            except ValueError:
                pass
    all_b = list(h_res.values()) + list(l_res.values())
    if not all_b:
        return None, None
    fv_mean = round(sum(all_b) / len(all_b), 2)
    h_sorted = [b for _, b in sorted(h_res.items())]
    # CDRH3 precedes the 11-residue FR4 suffix WGQGTTVTVSS
    if len(h_sorted) > cdrh3_len + 11:
        cdr_b = h_sorted[-(cdrh3_len + 11) : -11]
        cdr_mean = round(sum(cdr_b) / len(cdr_b), 2)
    else:
        cdr_mean = fv_mean
    return fv_mean, cdr_mean


def _thread_cdrh3_mutations_on_fv(parent_fv_pdb: Path, new_cdrh3: str) -> str:
    """Thread point mutations onto parent ABB3 Fv backbone+CB (CNS topoaa rebuilds missing sidechain atoms)."""
    parser = PDBParser(QUIET=True)
    struct = parser.get_structure("parent_fv", str(parent_fv_pdb))
    model = struct[0]
    vh_chain = model["H"]
    vh_res = [r for r in vh_chain.get_residues() if r.id[0] == " "]
    vh_seq = "".join(seq1(r.resname) for r in vh_res)

    start_idx = vh_seq.find(FR3_END_MOTIF)
    end_idx = vh_seq.find(FR4_START_MOTIF)
    if start_idx == -1 or end_idx == -1:
        return parent_fv_pdb.read_text()

    cdr_start = start_idx + len(FR3_END_MOTIF)
    cdr_residues = vh_res[cdr_start:end_idx]
    if len(cdr_residues) != len(new_cdrh3):
        return parent_fv_pdb.read_text()

    backbone_atoms = {"N", "CA", "C", "O", "CB"}
    for res, target_aa in zip(cdr_residues, new_cdrh3):
        cur_aa = seq1(res.resname)
        if cur_aa != target_aa:
            res.resname = AA1TO3[target_aa]
            keep_names = {"N", "CA", "C", "O"} if target_aa == "G" else backbone_atoms
            for atom in list(res.get_atoms()):
                if atom.get_name() not in keep_names:
                    res.detach_child(atom.get_id())

    buf = io.StringIO()
    pdb_io = PDBIO()
    pdb_io.set_structure(struct)
    pdb_io.save(buf)
    return buf.getvalue()


def superimpose_variant_onto_6rcv(
    variant_id: str,
    fv_pdb_path: Path,
) -> Dict[str, Any]:
    """Superimpose folded candidate Fv onto 6RCV crystal reference frame and save assembled complex PDB."""
    ref_pdb_path = OAS_PAPER_ROOT / "notebook" / "6rcv-PfRH5.pdb"
    parser = PDBParser(QUIET=True)
    ref_struct = parser.get_structure("ref_6rcv", str(ref_pdb_path))
    ref_model = ref_struct[0]

    ag_chain = ref_model["A"]
    chain_e_res = [r for r in ref_model["E"].get_residues() if r.id[0] == " " and r.id[2] == " "]
    seq_e = "".join(seq1(r.resname) for r in chain_e_res)
    vh_end = seq_e.find(FR4_START_MOTIF) + len(FR4_START_MOTIF)
    ref_vh_res = chain_e_res[:vh_end]

    cand_struct = parser.get_structure("cand_fv", str(fv_pdb_path))
    cand_model = cand_struct[0]
    cand_vh_res = [r for r in cand_model["H"].get_residues() if r.id[0] == " " and r.id[2] == " "]
    cand_vl_res = [r for r in cand_model["L"].get_residues() if r.id[0] == " " and r.id[2] == " "]

    def _fw_ca(res_list):
        s = "".join(seq1(r.resname) for r in res_list)
        c_start = s.find(FR3_END_MOTIF) + len(FR3_END_MOTIF)
        c_end = s.find(FR4_START_MOTIF)
        fw = res_list[:c_start] + res_list[c_end:]
        return [r["CA"] for r in fw if "CA" in r], s[c_start:c_end]

    ref_ca, _ = _fw_ca(ref_vh_res)
    cand_ca, cdrh3_seq = _fw_ca(cand_vh_res)
    min_len = min(len(ref_ca), len(cand_ca))

    sup = Superimposer()
    sup.set_atoms(ref_ca[:min_len], cand_ca[:min_len])
    fw_rmsd = round(float(sup.rms), 4)

    all_cand_atoms = [a for r in (cand_vh_res + cand_vl_res) for a in r.get_atoms()]
    sup.apply(all_cand_atoms)

    comp_struct = Structure.Structure(variant_id)
    comp_model = Model.Model(0)

    new_ag = PDBChain.Chain("A")
    for r in ag_chain.get_residues():
        if r.id[0] == " " and r.id[2] == " ":
            new_ag.add(r.copy())
    new_vh = PDBChain.Chain("H")
    for r in cand_vh_res:
        new_vh.add(r.copy())
    new_vl = PDBChain.Chain("L")
    for r in cand_vl_res:
        new_vl.add(r.copy())

    comp_model.add(new_ag)
    comp_model.add(new_vh)
    comp_model.add(new_vl)
    comp_struct.add(comp_model)

    out_comp_pdb = COMPLEX_OUT_DIR / f"{variant_id}_complex.pdb"
    pdb_io = PDBIO()
    pdb_io.set_structure(comp_struct)
    pdb_io.save(str(out_comp_pdb))

    return {
        "variant_id": variant_id,
        "cdrh3_seq": cdrh3_seq,
        "framework_rmsd_a": fw_rmsd,
        "complex_pdb_path": str(out_comp_pdb),
    }


def build_haddock3_payload_for_variant(
    variant_id: str,
    rank: int,
    cdrh3_seq: str,
    fv_pdb_path: Path,
    comp_pdb_path: Path,
) -> Dict[str, Any]:
    """Build exact HADDOCK3 GPU payload (receptor, unified Fv, reference complex, ambig.tbl, unambig.tbl)."""
    parser = PDBParser(QUIET=True)
    rec_pdb_path = OAS_PAPER_ROOT / "notebook" / "PfRH5_receptor_clean.pdb"
    rec_struct_raw = parser.get_structure("PfRH5_rec", str(rec_pdb_path))

    # 1. Clean Receptor (Chain A)
    rec_s = Structure.Structure("rec")
    rec_m = Model.Model(0)
    rec_c = PDBChain.Chain("A")
    for r in rec_struct_raw[0]["A"]:
        if r.id[0] == " ":
            rec_c.add(r.copy())
    rec_m.add(rec_c)
    rec_s.add(rec_m)
    receptor_pdb_str = h3_modal._structure_to_pdb_str(rec_s)

    # 2. Unified Candidate Fv (Merge H and L into Chain B with 1-based numbering)
    fv_raw = parser.get_structure(f"fv_{variant_id}", str(fv_pdb_path))[0]
    fv_s = Structure.Structure("fv")
    fv_m = Model.Model(0)
    fv_c = PDBChain.Chain("B")

    vh_residues = [r for r in fv_raw["H"] if r.id[0] == " "]
    vl_residues = [r for r in fv_raw["L"] if r.id[0] == " "]
    vh_len = len(vh_residues)

    seq_idx = 1
    for r in vh_residues + vl_residues:
        rc = r.copy()
        rc.id = (" ", seq_idx, " ")
        fv_c.add(rc)
        seq_idx += 1
    fv_m.add(fv_c)
    fv_s.add(fv_m)
    ligand_fv_pdb_str = h3_modal._structure_to_pdb_str(fv_s)

    # 3. Reference Complex (Chain A = PfRH5, Chain B = Unified Fv)
    comp_raw = parser.get_structure(f"comp_{variant_id}", str(comp_pdb_path))[0]
    ref_s = Structure.Structure("ref")
    ref_m = Model.Model(0)
    ref_ca = PDBChain.Chain("A")
    for r in comp_raw["A"]:
        if r.id[0] == " ":
            ref_ca.add(r.copy())
    ref_cb = PDBChain.Chain("B")
    seq_idx = 1
    for ch_id in ["H", "L"]:
        for r in comp_raw[ch_id]:
            if r.id[0] == " ":
                rc = r.copy()
                rc.id = (" ", seq_idx, " ")
                ref_cb.add(rc)
                seq_idx += 1
    ref_m.add(ref_ca)
    ref_m.add(ref_cb)
    ref_s.add(ref_m)
    ref_complex_pdb_str = h3_modal._structure_to_pdb_str(ref_s)

    # 4. Unambiguous Restraints (VH-VL lock & PfRH5 gap lock)
    unambig_pairs_b = [
        (22, vh_len + 23),
        (36, vh_len + 35),
        (92, vh_len + 88),
        (22, vh_len + 88),
        (36, vh_len + 23),
    ]
    unambig_pairs_a = [(180, 350), (220, 450), (195, 335)]
    unambig_lines = ["! Unambiguous inter-domain C-alpha restraints (VH-VL lock & PfRH5 gap lock)"]
    for r1, r2 in unambig_pairs_b:
        d = h3_modal._ca_distance(fv_c, r1, r2)
        unambig_lines.append(
            f"assign (segid B and resi {r1:d} and name CA) "
            f"(segid B and resi {r2:d} and name CA) {d:.3f} 0.00 0.00"
        )
    for r1, r2 in unambig_pairs_a:
        d = h3_modal._ca_distance(rec_c, r1, r2)
        unambig_lines.append(
            f"assign (segid A and resi {r1:d} and name CA) "
            f"(segid A and resi {r2:d} and name CA) {d:.3f} 0.00 0.00"
        )
    unambig_tbl_str = "\n".join(unambig_lines) + "\n"

    # 5. Ambiguous Interaction Restraints (ambig.tbl)
    vh_seq = "".join(seq1(r.resname) for r in vh_residues)
    pos = vh_seq.find(cdrh3_seq)
    if pos == -1:
        raise ValueError(f"CDRH3 {cdrh3_seq} not found in {variant_id} VH sequence!")

    cdrh3_resids_1b = list(range(pos + 1, pos + 1 + len(cdrh3_seq)))
    cdrh1_h2_anchors = [26, 27, 28, 31, 32, 54]
    active_fv = sorted(set(cdrh3_resids_1b + cdrh1_h2_anchors))
    passive_fv = [vh_len + 50, vh_len + 53, vh_len + 54, vh_len + 55]

    active_rec = [193, 196, 197, 200, 201, 202, 204, 205, 208, 212, 215, 335, 338, 339, 342]
    passive_rec = [189, 192, 194, 198, 199, 203, 206, 207, 209, 210, 211, 216, 219, 327]

    ambig_tbl_str = h3_modal._generate_ambig_tbl_str(
        active_rec=active_rec,
        passive_rec=passive_rec,
        active_fv=active_fv,
        passive_fv=passive_fv,
        segid_rec="A",
        segid_fv="B",
    )

    return {
        "candidate_id": variant_id,
        "rank": rank,
        "cdrh3_seq": cdrh3_seq,
        "receptor_pdb_str": receptor_pdb_str,
        "ligand_fv_pdb_str": ligand_fv_pdb_str,
        "ref_complex_pdb_str": ref_complex_pdb_str,
        "ambig_tbl_str": ambig_tbl_str,
        "unambig_tbl_str": unambig_tbl_str,
    }


def run_parallel_haddock3_modal(
    variants: List[Dict[str, Any]],
    sampling: int = 1000,
    top_clusters: int = 4,
    top_models: int = 8,
    force: bool = False,
) -> List[Dict[str, Any]]:
    """
    Fold, superimpose, and run parallel Modal H100 GPU-HADDOCK3 for a batch of variants.

    Each item in `variants` has:
      - variant_id: e.g. 'PfRH5_Lead_Ab_023_v2'
      - parent_id:  e.g. 'PfRH5_Lead_Ab_023'
      - parent_rank: e.g. 7
      - cdrh3_seq:  e.g. 'NQLSWLYYYGYGLDV'
    """
    prepared_payloads = []
    cached_results = []
    meta_by_id = {}

    for idx, v in enumerate(variants, 1):
        vid = v["variant_id"]
        pid = v["parent_id"]
        prank = int(v.get("parent_rank", idx))
        cdrh3 = v["cdrh3_seq"]

        parent_fv_path = (
            OAS_PAPER_ROOT / f"data/generated/fv_pdbs/abb3/Rank{prank:02d}_{pid}_Fv_ABB3.pdb"
        )
        fold_info = fold_fv_abodybuilder3(vid, cdrh3, parent_fv_pdb=parent_fv_path)
        sup_info = superimpose_variant_onto_6rcv(vid, Path(fold_info["fv_pdb_path"]))
        meta_by_id[vid] = {**v, **fold_info, **sup_info}

        telem_path = HADDOCK_OUT_DIR / f"{vid}_telemetry.json"
        pdb_path = HADDOCK_OUT_DIR / f"{vid}_haddock3_top1.pdb"

        if not force and telem_path.exists() and pdb_path.exists():
            cached = json.loads(telem_path.read_text())
            cached["top1_pdb_path"] = str(pdb_path)
            cached["plddt_fv"] = fold_info["plddt_fv"]
            cached["plddt_cdrh3"] = fold_info["plddt_cdrh3"]
            cached["framework_rmsd_a"] = sup_info["framework_rmsd_a"]
            cached["cache_hit"] = True
            cached_results.append(cached)
        else:
            payload = build_haddock3_payload_for_variant(
                variant_id=vid,
                rank=prank,
                cdrh3_seq=cdrh3,
                fv_pdb_path=Path(fold_info["fv_pdb_path"]),
                comp_pdb_path=Path(sup_info["complex_pdb_path"]),
            )
            prepared_payloads.append(payload)

    live_results = []
    if prepared_payloads:
        print(
            f"[Modal H100 GPU-HADDOCK3] Dispatching {len(prepared_payloads)} variant(s) in parallel "
            f"(sampling={sampling}, gpu=H100)...",
            flush=True,
        )
        with modal.enable_output():
            with h3_modal.app.run():
                raw_outputs = list(
                    h3_modal.dock_candidate_haddock3_gpu.map(
                        [p["candidate_id"] for p in prepared_payloads],
                        [p["rank"] for p in prepared_payloads],
                        [p["receptor_pdb_str"] for p in prepared_payloads],
                        [p["ligand_fv_pdb_str"] for p in prepared_payloads],
                        [p["ref_complex_pdb_str"] for p in prepared_payloads],
                        [p["ambig_tbl_str"] for p in prepared_payloads],
                        [p["unambig_tbl_str"] for p in prepared_payloads],
                        [p["cdrh3_seq"] for p in prepared_payloads],
                        [sampling for _ in prepared_payloads],
                        [top_clusters for _ in prepared_payloads],
                        [top_models for _ in prepared_payloads],
                    )
                )

        for r in raw_outputs:
            vid = r["candidate_id"]
            pdb_path = HADDOCK_OUT_DIR / f"{vid}_haddock3_top1.pdb"
            telem_path = HADDOCK_OUT_DIR / f"{vid}_telemetry.json"
            if r.get("top_model_bytes"):
                pdb_path.write_bytes(r["top_model_bytes"])

            clean_r = {k: val for k, val in r.items() if k != "top_model_bytes"}
            clean_r["top1_pdb_path"] = str(pdb_path)
            clean_r["plddt_fv"] = meta_by_id[vid]["plddt_fv"]
            clean_r["plddt_cdrh3"] = meta_by_id[vid]["plddt_cdrh3"]
            clean_r["framework_rmsd_a"] = meta_by_id[vid]["framework_rmsd_a"]
            clean_r["cache_hit"] = False
            telem_path.write_text(json.dumps(clean_r, indent=2))
            live_results.append(clean_r)

    return cached_results + live_results

