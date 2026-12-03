#!/usr/bin/env python3
"""
run_confirmatory_and_controls_modal.py
======================================
Confirmatory high-sampling (N = 1,000) re-docking of all four synthesis-ready
anti-PfRH5 leads plus four rigorous negative controls on Modal NVIDIA H100 GPUs:

  A. Confirmatory N = 1,000 Re-Docking (resolving N = 250 cluster-rank inversion):
     1. Confirmatory_Ab_023_v4d_N1000  (NQLNWLYYYGYGKDV, charge -0.45, 0 Met)
     2. Confirmatory_Ab_023_v4_N1000   (DQLNWLYYYGYGKDV, charge -1.45, 0 Met)
     3. Confirmatory_Ab_040_v2_N1000   (WHSSSSYYYGLDV,   charge -1.41, 0 Met)
     4. Confirmatory_Ab_004_v3_N1000   (EGSSGWYHYYPYGLNV,charge -1.31, 0 Met)

  B. Composition-Matched Scrambled CDR-H3 Negative Controls (vs. PfRH5, same restraints):
     5. NegCtrl_Scram1_Ab023_N1000     (permutation of Ab_023_v4d, identical composition/charge)
     6. NegCtrl_Scram2_Ab023_N1000     (2nd independent permutation of Ab_023_v4d)
     7. NegCtrl_Scram3_Ab040_N1000     (permutation of Ab_040_v2, identical composition/charge)

  C. Off-Target Malaria Antigen Control (Ab_023_v4d vs. PfCyRPA, PDB 5EZO Chain A):
     8. NegCtrl_OffTarget_PfCyRPA_N1000 (Ab_023_v4d docked onto PfCyRPA c12 epitope)

Usage:
  MODAL_PROFILE=redeemer uv run python experiments/run_confirmatory_and_controls_modal.py
  uv run python experiments/run_confirmatory_and_controls_modal.py --dry-run
"""

from __future__ import annotations

import argparse
import copy
import json
import os
import sys
import time
from pathlib import Path
from typing import Any, Dict, List

import modal
import pandas as pd

# Honor standard SSL_CERT_FILE in corporate/sandbox proxy environments where
# grpclib and modal._utils.http_utils otherwise default solely to certifi.where().
if os.environ.get("SSL_CERT_FILE") and Path(os.environ["SSL_CERT_FILE"]).is_file():
    try:
        import certifi
        _env_ca = os.environ["SSL_CERT_FILE"]
        certifi.where = lambda _p=_env_ca: _p
    except ImportError:
        pass
from Bio.PDB import Chain as PDBChain
from Bio.PDB import Model, PDBIO, PDBParser, Structure, Superimposer
from Bio.SeqUtils import seq1
from Bio.SeqUtils.ProtParam import ProteinAnalysis

AUTONOMY_ROOT = Path(__file__).resolve().parents[1]
OAS_PAPER_ROOT = AUTONOMY_ROOT.parent / "oas-paper"

if str(AUTONOMY_ROOT) not in sys.path:
    sys.path.insert(0, str(AUTONOMY_ROOT))
if str(OAS_PAPER_ROOT / "src" / "analysis") not in sys.path:
    sys.path.insert(0, str(OAS_PAPER_ROOT / "src" / "analysis"))

from experiments import haddock3_modal_pipeline as hmp
import run_haddock3_gpu_modal as h3_modal

OUT_DIR = AUTONOMY_ROOT / "experiments" / "results" / "confirmatory_controls"
OUT_DIR.mkdir(parents=True, exist_ok=True)
SUMMARY_CSV = AUTONOMY_ROOT / "experiments" / "results" / "confirmatory_controls_summary.csv"

# Verify exact composition match of scrambled controls against winners
assert sorted("YGKYNWDVYLQNGLY") == sorted("NQLNWLYYYGYGKDV")
assert sorted("GYDYVKLQYNWNLGY") == sorted("NQLNWLYYYGYGKDV")
assert sorted("SYGSLWYDVSHSY") == sorted("WHSSSSYYYGLDV")

PF_RH5_JOBS = [
    {
        "variant_id": "Confirmatory_Ab_023_v4d_N1000",
        "category": "Confirmatory (N=1000)",
        "parent_id": "PfRH5_Lead_Ab_023",
        "parent_rank": 7,
        "cdrh3_seq": "NQLNWLYYYGYGKDV",
        "reuse_fv": AUTONOMY_ROOT / "experiments/results/fv_pdbs/PfRH5_Lead_Ab_023_v4d_Fv_ABB3.pdb",
    },
    {
        "variant_id": "Confirmatory_Ab_023_v4_N1000",
        "category": "Confirmatory (N=1000)",
        "parent_id": "PfRH5_Lead_Ab_023",
        "parent_rank": 7,
        "cdrh3_seq": "DQLNWLYYYGYGKDV",
        "reuse_fv": AUTONOMY_ROOT / "experiments/results/fv_pdbs/PfRH5_Lead_Ab_023_v4_Fv_ABB3.pdb",
    },
    {
        "variant_id": "Confirmatory_Ab_040_v2_N1000",
        "category": "Confirmatory (N=1000)",
        "parent_id": "PfRH5_Lead_Ab_040",
        "parent_rank": 6,
        "cdrh3_seq": "WHSSSSYYYGLDV",
        "reuse_fv": AUTONOMY_ROOT / "experiments/results/fv_pdbs/PfRH5_Lead_Ab_040_v2_Fv_ABB3.pdb",
    },
    {
        "variant_id": "Confirmatory_Ab_004_v3_N1000",
        "category": "Confirmatory (N=1000)",
        "parent_id": "PfRH5_Lead_Ab_004",
        "parent_rank": 4,
        "cdrh3_seq": "EGSSGWYHYYPYGLNV",
        "reuse_fv": AUTONOMY_ROOT / "experiments/results/fv_pdbs/PfRH5_Lead_Ab_004_v3_Fv_ABB3.pdb",
    },
    {
        "variant_id": "NegCtrl_Scram1_Ab023_N1000",
        "category": "Scrambled CDR-H3 Control",
        "parent_id": "PfRH5_Lead_Ab_023",
        "parent_rank": 7,
        "cdrh3_seq": "YGKYNWDVYLQNGLY",
        "reuse_fv": None,
    },
    {
        "variant_id": "NegCtrl_Scram2_Ab023_N1000",
        "category": "Scrambled CDR-H3 Control",
        "parent_id": "PfRH5_Lead_Ab_023",
        "parent_rank": 7,
        "cdrh3_seq": "GYDYVKLQYNWNLGY",
        "reuse_fv": None,
    },
    {
        "variant_id": "NegCtrl_Scram3_Ab040_N1000",
        "category": "Scrambled CDR-H3 Control",
        "parent_id": "PfRH5_Lead_Ab_040",
        "parent_rank": 6,
        "cdrh3_seq": "SYGSLWYDVSHSY",
        "reuse_fv": None,
    },
]


def build_offtarget_pfcyrpa_payload(fv_pdb_path: Path, cdrh3_seq: str) -> Dict[str, Any]:
    """Build apples-to-apples off-target payload: Ab_023_v4d docked onto PfCyRPA (PDB 5EZO Chain A)."""
    cyrpa_pdb = AUTONOMY_ROOT / "experiments/results/5EZO_PfCyRPA_offtarget.pdb"
    parser = PDBParser(QUIET=True)
    ref_5ezo = parser.get_structure("5EZO", str(cyrpa_pdb))[0]

    # 1. Clean PfCyRPA receptor (Chain A, residues 31..360)
    rec_s = Structure.Structure("rec_cyrpa")
    rec_m = Model.Model(0)
    rec_c = PDBChain.Chain("A")
    for r in ref_5ezo["A"]:
        if r.id[0] == " " and r.id[2] == " ":
            rec_c.add(r.copy())
    rec_m.add(rec_c)
    rec_s.add(rec_m)
    receptor_pdb_str = h3_modal._structure_to_pdb_str(rec_s)

    # 2. Candidate Fv (Ab_023_v4d unified Chain B)
    fv_raw = parser.get_structure("fv_v4d", str(fv_pdb_path))[0]
    vh_res = [r.copy() for r in fv_raw["H"] if r.id[0] == " " and r.id[2] == " "]
    vl_res = [r.copy() for r in fv_raw["L"] if r.id[0] == " " and r.id[2] == " "]
    vh_len = len(vh_res)

    fv_s = Structure.Structure("fv")
    fv_m = Model.Model(0)
    fv_c = PDBChain.Chain("B")
    seq_idx = 1
    for r in vh_res + vl_res:
        rc = r.copy()
        rc.id = (" ", seq_idx, " ")
        fv_c.add(rc)
        seq_idx += 1
    fv_m.add(fv_c)
    fv_s.add(fv_m)
    ligand_fv_pdb_str = h3_modal._structure_to_pdb_str(fv_s)

    # 3. Analogous Reference Complex: superimpose Ab_023_v4d VH FR1-FR3 onto 5EZO c12 Fab Chain H
    ref_h_res = [r for r in ref_5ezo["H"] if r.id[0] == " " and r.id[2] == " "][:95]
    cand_h_ca = [r["CA"] for r in vh_res[:95] if "CA" in r]
    ref_h_ca = [r["CA"] for r in ref_h_res[:len(cand_h_ca)] if "CA" in r]
    n_sup = min(len(ref_h_ca), len(cand_h_ca))
    sup = Superimposer()
    sup.set_atoms(ref_h_ca[:n_sup], cand_h_ca[:n_sup])

    fv_sup = fv_c.copy()
    sup.apply([a for r in fv_sup for a in r.get_atoms()])
    ref_s = Structure.Structure("ref_cyrpa")
    ref_m = Model.Model(0)
    ref_m.add(rec_c.copy())
    ref_m.add(fv_sup)
    ref_s.add(ref_m)
    ref_complex_pdb_str = h3_modal._structure_to_pdb_str(ref_s)

    # 4. Unambiguous locks: VH-VL domain locks + 5EZO Chain A gap-bridging locks (68-73, 123-129)
    unambig_pairs_b = [
        (22, vh_len + 23),
        (36, vh_len + 35),
        (92, vh_len + 88),
        (22, vh_len + 88),
        (36, vh_len + 23),
    ]
    unambig_pairs_a = [(68, 73), (123, 129), (45, 250)]
    unambig_lines = ["! Unambiguous VH-VL & PfCyRPA gap-bridging C-alpha locks"]
    for r1, r2 in unambig_pairs_b:
        d = h3_modal._ca_distance(fv_c, r1, r2)
        unambig_lines.append(f"assign (segid B and resi {r1:d} and name CA) (segid B and resi {r2:d} and name CA) {d:.3f} 0.00 0.00")
    for r1, r2 in unambig_pairs_a:
        d = h3_modal._ca_distance(rec_c, r1, r2)
        unambig_lines.append(f"assign (segid A and resi {r1:d} and name CA) (segid A and resi {r2:d} and name CA) {d:.3f} 0.00 0.00")
    unambig_tbl_str = "\n".join(unambig_lines) + "\n"

    # 5. Ambiguous restraints targeting PfCyRPA 5EZO neutralizing c12 epitope
    vh_seq = "".join(seq1(r.resname) for r in vh_res)
    pos = vh_seq.find(cdrh3_seq)
    active_fv = sorted(set(list(range(pos + 1, pos + 1 + len(cdrh3_seq))) + [26, 27, 28, 31, 32, 54]))
    passive_fv = [vh_len + 50, vh_len + 53, vh_len + 54, vh_len + 55]
    active_rec = [45, 46, 47, 66, 68, 74, 76, 78, 87, 88, 89, 90, 91, 92, 93, 95, 96, 136, 143, 144, 145, 146]
    passive_rec = [43, 44, 48, 67, 73, 75, 80, 94, 97, 98, 135, 142, 147, 348]

    ambig_tbl_str = h3_modal._generate_ambig_tbl_str(
        active_rec=active_rec,
        passive_rec=passive_rec,
        active_fv=active_fv,
        passive_fv=passive_fv,
        segid_rec="A",
        segid_fv="B",
    )

    return {
        "candidate_id": "NegCtrl_OffTarget_PfCyRPA_N1000",
        "category": "Off-Target Antigen Control (PfCyRPA)",
        "rank": 99,
        "cdrh3_seq": cdrh3_seq,
        "receptor_pdb_str": receptor_pdb_str,
        "ligand_fv_pdb_str": ligand_fv_pdb_str,
        "ref_complex_pdb_str": ref_complex_pdb_str,
        "ambig_tbl_str": ambig_tbl_str,
        "unambig_tbl_str": unambig_tbl_str,
        "framework_rmsd_a": round(float(sup.rms), 4),
    }


def score_prodigy(pdb_path: Path) -> Dict[str, Any]:
    try:
        from prodigy_prot.modules.prodigy import Prodigy
        model = PDBParser(QUIET=True).get_structure("top1", str(pdb_path))[0]
        prod = Prodigy(model, name=pdb_path.stem, selection=["A", "B"], temp=25.0)
        prod.predict(temp=25.0, distance_cutoff=5.5, acc_threshold=0.05)
        d = prod.as_dict()
        return {"prodigy_dg_kcal_mol": round(float(d["ba_val"]), 2), "prodigy_kd_m": float(d["kd_val"]), "prodigy_ics": int(d["ICs"])}
    except Exception as exc:
        return {"prodigy_dg_kcal_mol": None, "prodigy_kd_m": None, "prodigy_ics": None, "prodigy_err": str(exc)}


def main() -> None:
    if hasattr(sys.stdout, "reconfigure"):
        sys.stdout.reconfigure(line_buffering=True)
    ap = argparse.ArgumentParser()
    ap.add_argument("--sampling", type=int, default=1000)
    ap.add_argument("--dry-run", action="store_true")
    ap.add_argument("--force", action="store_true")
    args = ap.parse_args()

    payloads: List[Dict[str, Any]] = []
    cached: List[Dict[str, Any]] = []
    meta_map: Dict[str, Dict[str, Any]] = {}

    # Prepare PfRH5 confirmatory & scrambled control payloads
    for job in PF_RH5_JOBS:
        vid = job["variant_id"]
        cdrh3 = job["cdrh3_seq"]
        prank = job["parent_rank"]
        if job["reuse_fv"] and Path(job["reuse_fv"]).exists():
            fv_path = Path(job["reuse_fv"])
            fold_src = "reused_winner_abb3"
        else:
            parent_fv = OAS_PAPER_ROOT / f"data/generated/fv_pdbs/abb3/Rank{prank:02d}_{job['parent_id']}_Fv_ABB3.pdb"
            finfo = hmp.fold_fv_abodybuilder3(vid, cdrh3, parent_fv_pdb=parent_fv)
            fv_path = Path(finfo["fv_pdb_path"])
            fold_src = finfo["source"]

        sup_info = hmp.superimpose_variant_onto_6rcv(vid, fv_path)
        meta_map[vid] = {"category": job["category"], "cdrh3_seq": cdrh3, "fold_source": fold_src, "framework_rmsd_a": sup_info["framework_rmsd_a"]}

        telem_p = OUT_DIR / f"{vid}_telemetry.json"
        pdb_p = OUT_DIR / f"{vid}_haddock3_top1.pdb"
        if not args.force and telem_p.exists() and pdb_p.exists():
            cached.append(json.loads(telem_p.read_text()))
        else:
            pl = hmp.build_haddock3_payload_for_variant(vid, prank, cdrh3, fv_path, Path(sup_info["complex_pdb_path"]))
            pl["category"] = job["category"]
            payloads.append(pl)

    # Prepare Off-Target PfCyRPA control payload
    ot_vid = "NegCtrl_OffTarget_PfCyRPA_N1000"
    ot_fv = AUTONOMY_ROOT / "experiments/results/fv_pdbs/PfRH5_Lead_Ab_023_v4d_Fv_ABB3.pdb"
    ot_pl = build_offtarget_pfcyrpa_payload(ot_fv, "NQLNWLYYYGYGKDV")
    meta_map[ot_vid] = {"category": ot_pl["category"], "cdrh3_seq": ot_pl["cdrh3_seq"], "fold_source": "reused_winner_abb3", "framework_rmsd_a": ot_pl["framework_rmsd_a"]}
    if not args.force and (OUT_DIR / f"{ot_vid}_telemetry.json").exists() and (OUT_DIR / f"{ot_vid}_haddock3_top1.pdb").exists():
        cached.append(json.loads((OUT_DIR / f"{ot_vid}_telemetry.json").read_text()))
    else:
        payloads.append(ot_pl)

    print(f"Prepared {len(payloads)} Modal H100 jobs (cached={len(cached)}, sampling={args.sampling}):")
    for pl in payloads:
        print(f"  - {pl['candidate_id']:34s} | {pl['category']:35s} | CDRH3={pl['cdrh3_seq']} | ambig={len(pl['ambig_tbl_str'])}B")

    if args.dry_run:
        print("DRY RUN OK — all 8 payloads validated locally.")
        return

    live: List[Dict[str, Any]] = []
    if payloads:
        t0 = time.time()
        with modal.enable_output():
            with h3_modal.app.run():
                raw_outputs = list(
                    h3_modal.dock_candidate_haddock3_gpu.map(
                        [p["candidate_id"] for p in payloads],
                        [p["rank"] for p in payloads],
                        [p["receptor_pdb_str"] for p in payloads],
                        [p["ligand_fv_pdb_str"] for p in payloads],
                        [p["ref_complex_pdb_str"] for p in payloads],
                        [p["ambig_tbl_str"] for p in payloads],
                        [p["unambig_tbl_str"] for p in payloads],
                        [p["cdrh3_seq"] for p in payloads],
                        [args.sampling for _ in payloads],
                        [4 for _ in payloads],
                        [8 for _ in payloads],
                    )
                )
        print(f"\nCompleted {len(raw_outputs)} parallel H100 jobs in {time.time() - t0:.1f}s wall-clock!")
        for r in raw_outputs:
            vid = r["candidate_id"]
            pdb_p = OUT_DIR / f"{vid}_haddock3_top1.pdb"
            telem_p = OUT_DIR / f"{vid}_telemetry.json"
            if r.get("top_model_bytes"):
                pdb_p.write_bytes(r["top_model_bytes"])
            clean_r = {k: v for k, v in r.items() if k != "top_model_bytes"}
            clean_r.update(meta_map[vid])
            clean_r.update(score_prodigy(pdb_p))
            clean_r["top1_pdb_path"] = str(pdb_p.relative_to(AUTONOMY_ROOT))
            telem_p.write_text(json.dumps(clean_r, indent=2))
            live.append(clean_r)

    all_res = cached + live
    rows = []
    for r in all_res:
        pa = ProteinAnalysis(r["cdrh3_seq"])
        rows.append({
            "Variant_ID": r["candidate_id"],
            "Category": r.get("category", ""),
            "CDRH3": r["cdrh3_seq"],
            "Net_Charge_pH74": round(pa.charge_at_pH(7.4), 2),
            "Sampling_N": r.get("sampling_n"),
            "Best_DockQ": r.get("best_model_dockq"),
            "Cluster_DockQ": r.get("cluster_dockq"),
            "Best_IRMSD_A": r.get("best_model_irmsd_a"),
            "Cluster_IRMSD_A": r.get("cluster_irmsd_a"),
            "Best_Fnat": r.get("best_model_fnat"),
            "Cluster_Score": r.get("cluster_score"),
            "Cluster_Std": r.get("cluster_score_std"),
            "Best_Model_Score": r.get("best_model_score"),
            "E_vdw": r.get("best_model_vdw"),
            "E_elec": r.get("best_model_elec"),
            "E_desolv": r.get("best_model_desolv"),
            "BSA_A2": r.get("best_model_bsa_a2"),
            "PRODIGY_dG": r.get("prodigy_dg_kcal_mol"),
            "PRODIGY_Kd_M": r.get("prodigy_kd_m"),
            "PRODIGY_ICs": r.get("prodigy_ics"),
            "Runtime_s": r.get("wall_clock_s"),
        })
    df = pd.DataFrame(rows)
    df.to_csv(SUMMARY_CSV, index=False)
    print(f"\nSaved summary table to {SUMMARY_CSV}:\n")
    print(df.to_string(index=False))


if __name__ == "__main__":
    main()
