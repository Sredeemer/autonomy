#!/usr/bin/env python3
"""
run_haddock3_gpu_modal.py
=========================
Parallel cross-validation of the 12 IgLM de novo PfRH5 antibody candidates
using the custom GPU-Accelerated HADDOCK3 engine (/Users/redeemersalamiokekale/Desktop/Workspace/haddock3)
deployed on NVIDIA H100 GPUs via Modal.

Pipeline Architecture:
1. Container image built with CUDA, PyTorch, OpenMM, Linux CNS 1.3 binary, and
   local HADDOCK3 GPU fork (`pip install --no-build-isolation -e '.[gpu]'`).
2. Persistent Modal Volume: 'haddock3-gpu-docking-runs' for storing complete
   HADDOCK3 run directories, cluster matrices, and complex PDBs.
3. Parallel H100 workers (gpu="H100", cpu=16.0):
   - Formats PfRH5 receptor (Chain A, 144-500) and candidate Fv (unified Chain B, 1-N).
   - Generates unambiguous C-alpha distance restraints (`unambig.tbl`) to lock
     conserved VH-VL framework domains and bridge the PfRH5 240-299 loop gap,
     leaving CDR loops free for semi-flexible refinement.
   - Generates Ambiguous Interaction Restraints (`ambig.tbl`) between the candidate's
     CDRH3 + CDR contact anchors and the PfRH5 Region 5 / Region 6 epitope.
   - Executes high-sampling HADDOCK3 GPU workflow (`sampling = 1000` rigid-body poses):
     topoaa -> rigidbody (N=1000) -> caprieval -> rmsdmatrix (GPU N=1000) ->
     clustfcc (GPU N=1000) -> seletopclusts -> flexref -> emref ->
     rmsdmatrix (GPU) -> clustfcc (GPU) -> seletopclusts -> caprieval -> contactmap (GPU).
4. Local aggregation: Downloads top HADDOCK3 cluster representative PDBs to
   `data/generated/haddock3_gpu_results/` and exports master comparison table
   `data/generated/haddock3_gpu_crossvalidation_scores.csv`.
"""

import argparse
import csv
import io
import json
import math
import os
import re
import shutil
import subprocess
import sys
import time
from pathlib import Path
from typing import Any, Dict, List, Tuple

import modal
import numpy as np
import pandas as pd
from Bio.PDB import Chain as PDBChain
from Bio.PDB import Model, NeighborSearch, PDBIO, PDBParser, Structure
from Bio.SeqUtils import seq1

# ---------------------------------------------------------------------------
# Paths & Modal Configuration
# ---------------------------------------------------------------------------
_parents = Path(__file__).resolve().parents
WORKSPACE_ROOT = _parents[2] if len(_parents) > 2 else Path("/root")
HADDOCK3_REPO_PATH = Path("/Users/redeemersalamiokekale/Desktop/Workspace/haddock3")

volume = modal.Volume.from_name("haddock3-gpu-docking-runs", create_if_missing=True)

haddock3_gpu_image = (
    modal.Image.debian_slim(python_version="3.11")
    .apt_install(
        "git",
        "build-essential",
        "gfortran",
        "tcsh",
        "libopenmpi-dev",
        "openmpi-bin",
        "curl",
        "procps",
    )
    .pip_install(
        "torch>=2.0.0",
        "openmm>=8.0.0",
        "pdbfixer",
        "numpy>=1.24.0",
        "scipy>=1.10.0",
        "biopython>=1.80",
        "pandas>=2.0.0",
        "freesasa",
    )
    .add_local_dir(
        local_path=str(HADDOCK3_REPO_PATH),
        remote_path="/root/haddock3",
        ignore=[
            "*.git*",
            "*__pycache__*",
            "*.pytest_cache*",
            "*.ruff_cache*",
            "*.venv*",
            "*assignment_peptide_discovery*",
            "*server*",
            "*examples*",
            "*benchmark*",
            "*tests*",
            "*integration_tests*",
            "*end-to-end_tests*",
            "*personal_docs*",
            "*paper*",
            "*notebooks*",
            "*.pdf",
        ],
        copy=True,
    )
    .run_commands(
        "rm -rf /root/haddock3/src/haddock/bin/* /root/haddock3/build",
        "cd /root/haddock3 && pip install --no-build-isolation -e '.[gpu]'",
        "chmod +x /root/haddock3/src/haddock/cns/bin/*.bin",
    )
)

app = modal.App("haddock3-gpu-antibody-crossval")


# ---------------------------------------------------------------------------
# Remote H100 GPU Worker
# ---------------------------------------------------------------------------
@app.function(
    image=haddock3_gpu_image,
    volumes={"/storage": volume},
    gpu="H100",
    cpu=32.0,
    memory=32768,
    timeout=3600,
)
def dock_candidate_haddock3_gpu(
    candidate_id: str,
    rank: int,
    receptor_pdb_str: str,
    ligand_fv_pdb_str: str,
    ref_complex_pdb_str: str,
    ambig_tbl_str: str,
    unambig_tbl_str: str,
    cdrh3_seq: str,
    sampling: int = 1000,
    top_clusters: int = 4,
    top_models_per_cluster: int = 8,
) -> Dict[str, Any]:
    """Execute full GPU-accelerated HADDOCK3 workflow for one candidate on an NVIDIA H100."""
    import csv
    import os
    import re
    import shutil
    import subprocess
    import time
    from pathlib import Path
    import torch

    # 0. Cold-Start Elimination: Untimed CUDA Warm-Up on H100
    gpu_name = "CPU"
    vram_gb = 0.0
    if torch.cuda.is_available():
        torch.cuda.init()
        gpu_name = torch.cuda.get_device_name(0)
        vram_gb = round(torch.cuda.get_device_properties(0).total_memory / (1024**3), 2)
        warm_a = torch.randn(2048, 2048, device="cuda", dtype=torch.float64)
        warm_b = torch.randn(2048, 2048, device="cuda", dtype=torch.float64)
        _ = torch.matmul(warm_a, warm_b)
        torch.cuda.synchronize()
        del warm_a, warm_b
        torch.cuda.empty_cache()

    print(
        f"[{candidate_id}] Starting HADDOCK3 GPU worker on {gpu_name} ({vram_gb} GB VRAM) | "
        f"Rank {rank:02d} | Sampling N={sampling}...",
        flush=True,
    )

    work_dir = Path(f"/tmp/haddock3_{candidate_id}")
    if work_dir.exists():
        shutil.rmtree(work_dir)
    work_dir.mkdir(parents=True, exist_ok=True)

    # 1. Write input structures & restraints
    (work_dir / "receptor.pdb").write_text(receptor_pdb_str)
    (work_dir / "ligand_fv.pdb").write_text(ligand_fv_pdb_str)
    (work_dir / "reference_complex.pdb").write_text(ref_complex_pdb_str)
    (work_dir / "ambig.tbl").write_text(ambig_tbl_str)
    (work_dir / "unambig.tbl").write_text(unambig_tbl_str)

    # 2. Build HADDOCK3 GPU workflow configuration
    # Stage order:
    # 0_topoaa -> 1_rigidbody (N=sampling) -> 2_caprieval ->
    # 3_rmsdmatrix (GPU N=sampling) -> 4_clustfcc (GPU N=sampling) ->
    # 5_seletopclusts -> 6_flexref -> 7_emref ->
    # 8_rmsdmatrix (GPU) -> 9_clustfcc (GPU) -> 10_seletopclusts ->
    # 11_caprieval -> 12_contactmap (GPU)
    cfg_content = f"""
run_dir = "run_output"
mode = "local"
ncores = 32
max_cpus = true
use_gpu = true
gpu_platform = "cuda"
gpu_devices = [0]

molecules = [
    "receptor.pdb",
    "ligand_fv.pdb"
]

[topoaa]
autohis = true

[rigidbody]
tolerance = 20
ambig_fname = "ambig.tbl"
unambig_fname = "unambig.tbl"
sampling = {sampling}

[caprieval]
reference_fname = "reference_complex.pdb"

[rmsdmatrix]
use_gpu = true
gpu_platform = "cuda"

[clustfcc]
use_gpu = true
gpu_platform = "cuda"
min_population = 4

[seletopclusts]
top_clusters = {top_clusters}
top_models = {top_models_per_cluster}

[flexref]
tolerance = 20
ambig_fname = "ambig.tbl"
unambig_fname = "unambig.tbl"

[emref]
tolerance = 20
ambig_fname = "ambig.tbl"
unambig_fname = "unambig.tbl"

[rmsdmatrix]
use_gpu = true
gpu_platform = "cuda"

[clustfcc]
use_gpu = true
gpu_platform = "cuda"
min_population = 2

[seletopclusts]
top_models = 4

[caprieval]
reference_fname = "reference_complex.pdb"

[contactmap]
use_gpu = true
gpu_platform = "cuda"
"""
    (work_dir / "workflow.cfg").write_text(cfg_content.strip() + "\n")

    # 3. Execute HADDOCK3 workflow with live log streaming
    t0 = time.perf_counter()
    proc = subprocess.Popen(
        ["haddock3", "workflow.cfg"],
        cwd=str(work_dir),
        stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT,
        text=True,
    )

    log_lines = []
    gpu_confirmations = []
    for line in iter(proc.stdout.readline, ""):
        log_lines.append(line)
        sline = line.strip()
        if any(
            kw in sline
            for kw in [
                "Starting [",
                "took",
                "GPU",
                "cuda",
                "Completed",
                "ERROR",
                "WARNING",
            ]
        ):
            print(f"[{candidate_id}] {sline}", flush=True)
        if "GPU" in sline or "cuda" in sline:
            gpu_confirmations.append(sline)

    proc.wait()
    wall_clock_s = round(time.perf_counter() - t0, 2)

    run_out_dir = work_dir / "run_output"
    log_file = run_out_dir / "log"
    full_log = log_file.read_text(errors="replace") if log_file.exists() else "".join(log_lines)

    if proc.returncode != 0:
        tail_log = "\n".join(full_log.splitlines()[-60:])
        raise RuntimeError(
            f"HADDOCK3 failed for {candidate_id} (exit {proc.returncode}).\nLog tail:\n{tail_log}"
        )

    # 4. Extract stage-by-stage timings from HADDOCK3 log
    stage_timings = {}
    stage_idx = 0
    for match in re.finditer(
        r"\[(\w+)\] took (?:(\d+)\s+minutes?\s+and\s+)?([\d\.]+)\s+seconds", full_log
    ):
        mod_name = match.group(1)
        mins = float(match.group(2)) if match.group(2) else 0.0
        secs = float(match.group(3))
        stage_timings[f"{stage_idx}_{mod_name}"] = round(mins * 60.0 + secs, 2)
        stage_idx += 1

    # 5. Parse CAPRI tables from the final caprieval directory (and rigidbody caprieval)
    capri_dirs = sorted(
        run_out_dir.glob("*_caprieval"),
        key=lambda p: int(p.name.split("_")[0]),
    )
    if not capri_dirs:
        raise RuntimeError(f"No caprieval directories found in {run_out_dir}")

    rb_capri_dir = capri_dirs[0]
    final_capri_dir = capri_dirs[-1]

    def _parse_tsv(tsv_path: Path) -> List[Dict[str, str]]:
        rows = []
        if not tsv_path.exists():
            return rows
        with open(tsv_path, "r") as fh:
            filtered = [line for line in fh if not line.startswith("#") and line.strip()]
        reader = csv.DictReader(filtered, delimiter="\t")
        for r in reader:
            rows.append(r)
        return rows

    rb_ss_rows = _parse_tsv(rb_capri_dir / "capri_ss.tsv")
    final_ss_rows = _parse_tsv(final_capri_dir / "capri_ss.tsv")
    final_clt_rows = _parse_tsv(final_capri_dir / "capri_clt.tsv")

    def _safe_float(val: Any, default: float = float("nan")) -> float:
        try:
            return float(val)
        except (ValueError, TypeError):
            return default

    # Best rigid-body score across N=1000 models
    best_rb_score = (
        min(_safe_float(r.get("score")) for r in rb_ss_rows) if rb_ss_rows else float("nan")
    )

    # Top refined cluster metrics (Cluster Rank 1)
    top_clt = final_clt_rows[0] if final_clt_rows else {}
    clt_score = _safe_float(top_clt.get("score"))
    clt_score_std = _safe_float(top_clt.get("score_std"), 0.0)
    clt_size = int(_safe_float(top_clt.get("n"), 1))
    clt_bsa = _safe_float(top_clt.get("bsa"))
    clt_vdw = _safe_float(top_clt.get("vdw"))
    clt_elec = _safe_float(top_clt.get("elec"))
    clt_desolv = _safe_float(top_clt.get("desolv"))
    clt_air = _safe_float(top_clt.get("air"))
    clt_dockq = _safe_float(top_clt.get("dockq"))
    clt_irmsd = _safe_float(top_clt.get("irmsd"))
    clt_lrmsd = _safe_float(top_clt.get("lrmsd"))
    clt_ilrmsd = _safe_float(top_clt.get("ilrmsd"))
    clt_fnat = _safe_float(top_clt.get("fnat"))

    # Top single refined structure metrics (caprieval_rank == 1)
    top_ss = final_ss_rows[0] if final_ss_rows else {}
    best_ss_score = _safe_float(top_ss.get("score"))
    best_ss_bsa = _safe_float(top_ss.get("bsa"))
    best_ss_vdw = _safe_float(top_ss.get("vdw"))
    best_ss_elec = _safe_float(top_ss.get("elec"))
    best_ss_desolv = _safe_float(top_ss.get("desolv"))
    best_ss_dockq = _safe_float(top_ss.get("dockq"))
    best_ss_irmsd = _safe_float(top_ss.get("irmsd"))
    best_ss_lrmsd = _safe_float(top_ss.get("lrmsd"))
    best_ss_ilrmsd = _safe_float(top_ss.get("ilrmsd"))
    best_ss_fnat = _safe_float(top_ss.get("fnat"))

    # Locate top refined PDB model bytes
    top_model_bytes = None
    top_model_rel = top_ss.get("model", "")
    if top_model_rel:
        cand_model_path = (final_capri_dir / top_model_rel).resolve()
        if not cand_model_path.exists():
            gz_path = Path(str(cand_model_path) + ".gz")
            if gz_path.exists():
                import gzip
                with gzip.open(gz_path, "rb") as gzf:
                    top_model_bytes = gzf.read()
        else:
            top_model_bytes = cand_model_path.read_bytes()

    # 6. Persist artifacts to Modal Volume
    storage_dir = Path(f"/storage/{candidate_id}")
    if storage_dir.exists():
        shutil.rmtree(storage_dir)
    storage_dir.mkdir(parents=True, exist_ok=True)

    for fname in ["capri_ss.tsv", "capri_clt.tsv"]:
        src_f = final_capri_dir / fname
        if src_f.exists():
            shutil.copy(src_f, storage_dir / f"final_{fname}")
        rb_f = rb_capri_dir / fname
        if rb_f.exists():
            shutil.copy(rb_f, storage_dir / f"rigidbody_{fname}")

    if log_file.exists():
        shutil.copy(log_file, storage_dir / "haddock3.log")
    if top_model_bytes:
        (storage_dir / "top1_haddock3_complex.pdb").write_bytes(top_model_bytes)

    volume.commit()

    print(
        f"[{candidate_id}] Completed in {wall_clock_s:.1f}s on {gpu_name}! "
        f"Cluster Score: {clt_score:.2f} ± {clt_score_std:.2f} | "
        f"Best Model Score: {best_ss_score:.2f} | DockQ: {best_ss_dockq:.3f} | "
        f"i-RMSD: {best_ss_irmsd:.2f} Å | BSA: {best_ss_bsa:.1f} Å²",
        flush=True,
    )

    return {
        "candidate_id": candidate_id,
        "rank": rank,
        "cdrh3_seq": cdrh3_seq,
        "gpu_device": gpu_name,
        "vram_gb": vram_gb,
        "sampling_n": sampling,
        "wall_clock_s": wall_clock_s,
        "stage_timings": stage_timings,
        "gpu_log_lines": gpu_confirmations,
        "best_rb_score": round(best_rb_score, 3),
        "cluster_score": round(clt_score, 3),
        "cluster_score_std": round(clt_score_std, 3),
        "cluster_size": clt_size,
        "cluster_bsa_a2": round(clt_bsa, 2),
        "cluster_vdw": round(clt_vdw, 2),
        "cluster_elec": round(clt_elec, 2),
        "cluster_desolv": round(clt_desolv, 2),
        "cluster_air": round(clt_air, 2),
        "cluster_dockq": round(clt_dockq, 4),
        "cluster_irmsd_a": round(clt_irmsd, 3),
        "cluster_lrmsd_a": round(clt_lrmsd, 3),
        "cluster_ilrmsd_a": round(clt_ilrmsd, 3),
        "cluster_fnat": round(clt_fnat, 4),
        "best_model_score": round(best_ss_score, 3),
        "best_model_bsa_a2": round(best_ss_bsa, 2),
        "best_model_vdw": round(best_ss_vdw, 2),
        "best_model_elec": round(best_ss_elec, 2),
        "best_model_desolv": round(best_ss_desolv, 2),
        "best_model_dockq": round(best_ss_dockq, 4),
        "best_model_irmsd_a": round(best_ss_irmsd, 3),
        "best_model_lrmsd_a": round(best_ss_lrmsd, 3),
        "best_model_ilrmsd_a": round(best_ss_ilrmsd, 3),
        "best_model_fnat": round(best_ss_fnat, 4),
        "top_model_bytes": top_model_bytes,
    }


# ---------------------------------------------------------------------------
# Local Structure & Restraint Preparation Helpers
# ---------------------------------------------------------------------------
def _structure_to_pdb_str(struct: Structure.Structure) -> str:
    """Serialize a Biopython Structure into a clean HADDOCK3-compatible PDB string."""
    buf = io.StringIO()
    pdb_io = PDBIO()
    pdb_io.set_structure(struct)
    pdb_io.save(buf)
    lines = []
    for line in buf.getvalue().splitlines():
        if line.startswith(("ATOM  ", "HETATM")):
            # Set segid (columns 73-76) equal to chain ID (column 22) for CNS compatibility
            chain_char = line[21]
            padded = line.ljust(80)
            padded = padded[:72] + f"{chain_char:<4}" + padded[76:]
            lines.append(padded.rstrip())
    lines.append("END")
    return "\n".join(lines) + "\n"


def _ca_distance(chain: PDBChain.Chain, res1: int, res2: int) -> float:
    """Calculate exact Euclidean distance between C-alpha atoms of two residues."""
    c1 = chain[(" ", res1, " ")]["CA"].coord
    c2 = chain[(" ", res2, " ")]["CA"].coord
    return float(np.linalg.norm(c1 - c2))


def _generate_ambig_tbl_str(
    active_rec: List[int],
    passive_rec: List[int],
    active_fv: List[int],
    passive_fv: List[int],
    segid_rec: str = "A",
    segid_fv: str = "B",
) -> str:
    """Generate canonical HADDOCK Ambiguous Interaction Restraints (ambig.tbl)."""
    all_rec = sorted(set(active_rec + passive_rec))
    all_fv = sorted(set(active_fv + passive_fv))
    out = ["! HADDOCK3 Ambiguous Interaction Restraints (PfRH5 <-> Candidate Fv)"]

    for r1 in active_rec:
        out.append(f"assign (resi {r1:d} and segid {segid_rec})")
        out.append("(")
        clauses = [f"       (resi {r2:d} and segid {segid_fv})" for r2 in all_fv]
        out.append("\n        or\n".join(clauses))
        out.append(") 2.0 2.0 0.0\n")

    for r2 in active_fv:
        out.append(f"assign (resi {r2:d} and segid {segid_fv})")
        out.append("(")
        clauses = [f"       (resi {r1:d} and segid {segid_rec})" for r1 in all_rec]
        out.append("\n        or\n".join(clauses))
        out.append(") 2.0 2.0 0.0\n")

    return "\n".join(out) + "\n"


def prepare_candidate_payload(
    row: pd.Series,
    rec_struct_raw: Structure.Structure,
    parser: PDBParser,
) -> Dict[str, Any]:
    """Prepare receptor PDB, unified Fv PDB, reference complex PDB, ambig.tbl, and unambig.tbl."""
    cand_id = str(row["Candidate_ID"]).strip()
    rank = int(row["Rank"])
    cdrh3_seq = str(row["CDRH3"]).strip()

    fv_path = WORKSPACE_ROOT / f"data/generated/fv_pdbs/abb3/Rank{rank:02d}_{cand_id}_Fv_ABB3.pdb"
    comp_path = WORKSPACE_ROOT / f"data/generated/complexes/Rank{rank:02d}_{cand_id}_complex.pdb"

    if not fv_path.exists():
        raise FileNotFoundError(f"Missing Fv PDB: {fv_path}")
    if not comp_path.exists():
        raise FileNotFoundError(f"Missing reference complex PDB: {comp_path}")

    # 1. Clean Receptor (Chain A, 144..500)
    rec_s = Structure.Structure("rec")
    rec_m = Model.Model(0)
    rec_c = PDBChain.Chain("A")
    for r in rec_struct_raw[0]["A"]:
        if r.id[0] == " ":
            rec_c.add(r.copy())
    rec_m.add(rec_c)
    rec_s.add(rec_m)
    receptor_pdb_str = _structure_to_pdb_str(rec_s)

    # 2. Unified Candidate Fv (Merge H and L into Chain B with 1-based sequential numbering)
    fv_raw = parser.get_structure(f"fv_{cand_id}", str(fv_path))[0]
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
    ligand_fv_pdb_str = _structure_to_pdb_str(fv_s)

    # 3. Reference Complex (Chain A = PfRH5, Chain B = Unified Fv with identical 1-based numbering)
    comp_raw = parser.get_structure(f"comp_{cand_id}", str(comp_path))[0]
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
    ref_complex_pdb_str = _structure_to_pdb_str(ref_s)

    # 4. Build Unambiguous Restraints (unambig.tbl)
    # Lock conserved VH framework beta-sheet core (residues 22, 36, 92) to
    # conserved VL framework beta-sheet core (vh_len + 23, vh_len + 35, vh_len + 88),
    # and bridge PfRH5 Chain A across the 240-299 disordered loop gap.
    unambig_pairs_b = [
        (22, vh_len + 23),
        (36, vh_len + 35),
        (92, vh_len + 88),
        (22, vh_len + 88),
        (36, vh_len + 23),
    ]
    unambig_pairs_a = [
        (180, 350),
        (220, 450),
        (195, 335),
    ]
    unambig_lines = ["! Unambiguous inter-domain C-alpha restraints (VH-VL lock & PfRH5 gap lock)"]
    for r1, r2 in unambig_pairs_b:
        d = _ca_distance(fv_c, r1, r2)
        unambig_lines.append(
            f"assign (segid B and resi {r1:d} and name CA) "
            f"(segid B and resi {r2:d} and name CA) {d:.3f} 0.00 0.00"
        )
    for r1, r2 in unambig_pairs_a:
        d = _ca_distance(rec_c, r1, r2)
        unambig_lines.append(
            f"assign (segid A and resi {r1:d} and name CA) "
            f"(segid A and resi {r2:d} and name CA) {d:.3f} 0.00 0.00"
        )
    unambig_tbl_str = "\n".join(unambig_lines) + "\n"

    # 5. Build Ambiguous Interaction Restraints (ambig.tbl)
    vh_seq = "".join(seq1(r.resname) for r in vh_residues)
    pos = vh_seq.find(cdrh3_seq)
    if pos == -1:
        raise ValueError(f"CDRH3 {cdrh3_seq} not found in {cand_id} VH sequence!")

    # 1-based CDRH3 residue numbers in unified Chain B
    cdrh3_resids_1b = list(range(pos + 1, pos + 1 + len(cdrh3_seq)))
    # Conserved R5.016 / IGHV1-69 CDRH1 & CDRH2 interface anchor residues (1-based)
    cdrh1_h2_anchors = [26, 27, 28, 31, 32, 54]
    active_fv = sorted(set(cdrh3_resids_1b + cdrh1_h2_anchors))
    # Passive VL CDRL2 contact loop (1-based in Chain B)
    passive_fv = [vh_len + 50, vh_len + 53, vh_len + 54, vh_len + 55]

    # PfRH5 Region 5 & Region 6 core epitope residues (from 6RCV crystal footprint)
    active_rec = [193, 196, 197, 200, 201, 202, 204, 205, 208, 212, 215, 335, 338, 339, 342]
    passive_rec = [189, 192, 194, 198, 199, 203, 206, 207, 209, 210, 211, 216, 219, 327]

    ambig_tbl_str = _generate_ambig_tbl_str(
        active_rec=active_rec,
        passive_rec=passive_rec,
        active_fv=active_fv,
        passive_fv=passive_fv,
        segid_rec="A",
        segid_fv="B",
    )

    return {
        "candidate_id": cand_id,
        "rank": rank,
        "cdrh3_seq": cdrh3_seq,
        "receptor_pdb_str": receptor_pdb_str,
        "ligand_fv_pdb_str": ligand_fv_pdb_str,
        "ref_complex_pdb_str": ref_complex_pdb_str,
        "ambig_tbl_str": ambig_tbl_str,
        "unambig_tbl_str": unambig_tbl_str,
        "perplexity": row.get("Perplexity"),
        "superimp_delta_g": row.get("DeltaG_kcal_mol"),
        "superimp_bsa": row.get("BSA_A2"),
    }


# ---------------------------------------------------------------------------
# Local Orchestration CLI
# ---------------------------------------------------------------------------
def main():
    ap = argparse.ArgumentParser(
        description="Run GPU-Accelerated HADDOCK3 Cross-Validation on Modal H100 GPUs."
    )
    ap.add_argument(
        "--test-single",
        action="store_true",
        help="Smoke-test with only the top candidate (PfRH5_Lead_Ab_004) before full 12-candidate dispatch.",
    )
    ap.add_argument(
        "--sampling",
        type=int,
        default=1000,
        help="Number of rigid-body models to sample per candidate (default: 1000).",
    )
    ap.add_argument(
        "--top-clusters",
        type=int,
        default=4,
        help="Number of top clusters to advance to flexible refinement (default: 4).",
    )
    ap.add_argument(
        "--top-models",
        type=int,
        default=8,
        help="Number of models per cluster to advance to flexible refinement (default: 8).",
    )
    ap.add_argument(
        "--force",
        action="store_true",
        help="Re-run even if local telemetry and top1 PDB already exist.",
    )
    args = ap.parse_args()

    print("=" * 90)
    print("PfRH5 Antibody Cross-Validation: GPU-Accelerated HADDOCK3 on Modal (NVIDIA H100)")
    print("=" * 90)

    scores_csv_path = WORKSPACE_ROOT / "data/generated/superimposition_scores.csv"
    receptor_pdb_path = WORKSPACE_ROOT / "notebook/PfRH5_receptor_clean.pdb"

    if not scores_csv_path.exists():
        print(f"Error: {scores_csv_path} not found.")
        sys.exit(1)
    if not receptor_pdb_path.exists():
        print(f"Error: {receptor_pdb_path} not found.")
        sys.exit(1)

    scores_df = pd.read_csv(scores_csv_path)
    if args.test_single:
        scores_df = scores_df.iloc[:1].copy()
        print("[SMOKE TEST MODE] Running single candidate:", scores_df.iloc[0]["Candidate_ID"])

    parser = PDBParser(QUIET=True)
    rec_struct_raw = parser.get_structure("PfRH5_rec", str(receptor_pdb_path))

    output_dir = WORKSPACE_ROOT / "data/generated/haddock3_gpu_results"
    output_dir.mkdir(parents=True, exist_ok=True)

    all_tasks = []
    pending_tasks = []
    cached_results = []

    for _, row in scores_df.iterrows():
        payload = prepare_candidate_payload(row, rec_struct_raw, parser)
        all_tasks.append(payload)
        cid = payload["candidate_id"]
        rank = payload["rank"]
        telem_path = output_dir / f"Rank{rank:02d}_{cid}_telemetry.json"
        pdb_path = output_dir / f"Rank{rank:02d}_{cid}_haddock3_top1.pdb"
        if not args.force and telem_path.exists() and pdb_path.exists():
            print(f"[CACHE HIT] Reusing completed H100 run for Rank {rank:02d} ({cid})")
            cached_results.append(json.loads(telem_path.read_text()))
        else:
            pending_tasks.append(payload)

    print(
        f"Prepared HADDOCK3 GPU payloads: {len(pending_tasks)} pending dispatch, "
        f"{len(cached_results)} cached | Rigidbody Sampling N={args.sampling} | GPU=H100 (32 vCPUs/worker)"
    )

    modal_results = list(cached_results)
    if pending_tasks:
        t_start = time.time()
        with modal.enable_output():
            with app.run():
                new_results = list(
                    dock_candidate_haddock3_gpu.map(
                        [t["candidate_id"] for t in pending_tasks],
                        [t["rank"] for t in pending_tasks],
                        [t["receptor_pdb_str"] for t in pending_tasks],
                        [t["ligand_fv_pdb_str"] for t in pending_tasks],
                        [t["ref_complex_pdb_str"] for t in pending_tasks],
                        [t["ambig_tbl_str"] for t in pending_tasks],
                        [t["unambig_tbl_str"] for t in pending_tasks],
                        [t["cdrh3_seq"] for t in pending_tasks],
                        [args.sampling for _ in pending_tasks],
                        [args.top_clusters for _ in pending_tasks],
                        [args.top_models for _ in pending_tasks],
                    )
                )
        total_time = time.time() - t_start
        print(
            f"\n>>> Completed {len(new_results)} GPU-Accelerated HADDOCK3 workflow(s) "
            f"in {total_time:.1f}s wall-clock time! <<<"
        )
        modal_results.extend(new_results)

    summary_rows = []
    task_map = {t["candidate_id"]: t for t in all_tasks}

    for r in modal_results:
        cid = r["candidate_id"]
        rank = r["rank"]
        t_info = task_map[cid]

        local_pdb = output_dir / f"Rank{rank:02d}_{cid}_haddock3_top1.pdb"
        if r.get("top_model_bytes"):
            local_pdb.write_bytes(r["top_model_bytes"])

        # Save detailed telemetry JSON per candidate
        telemetry_copy = {k: v for k, v in r.items() if k != "top_model_bytes"}
        (output_dir / f"Rank{rank:02d}_{cid}_telemetry.json").write_text(
            json.dumps(telemetry_copy, indent=2)
        )

        summary_rows.append(
            {
                "Rank": rank,
                "Candidate_ID": cid,
                "CDRH3": r["cdrh3_seq"],
                "Perplexity": t_info["perplexity"],
                "HADDOCK_Cluster_Score": r["cluster_score"],
                "HADDOCK_Cluster_Std": r["cluster_score_std"],
                "HADDOCK_Best_Score": r["best_model_score"],
                "HADDOCK_BSA_A2": r["best_model_bsa_a2"],
                "E_vdw_kcal_mol": r["best_model_vdw"],
                "E_elec_kcal_mol": r["best_model_elec"],
                "E_desolv_kcal_mol": r["best_model_desolv"],
                "DockQ": r["best_model_dockq"],
                "iRMSD_A": r["best_model_irmsd_a"],
                "lRMSD_A": r["best_model_lrmsd_a"],
                "Fnat": r["best_model_fnat"],
                "Cluster_Size": r["cluster_size"],
                "Superimp_DeltaG_kcal_mol": t_info["superimp_delta_g"],
                "Superimp_BSA_A2": t_info["superimp_bsa"],
                "GPU_Device": r["gpu_device"],
                "Sampling_N": r["sampling_n"],
                "Runtime_s": r["wall_clock_s"],
                "Top1_PDB": str(local_pdb.relative_to(WORKSPACE_ROOT)),
            }
        )

    res_df = pd.DataFrame(summary_rows)
    res_df = res_df.sort_values(by="HADDOCK_Cluster_Score", ascending=True).reset_index(drop=True)
    res_df.insert(0, "HADDOCK_Rank", range(1, len(res_df) + 1))

    out_csv_name = (
        "haddock3_gpu_smoke_test.csv"
        if args.test_single
        else "haddock3_gpu_crossvalidation_scores.csv"
    )
    out_csv = WORKSPACE_ROOT / "data/generated" / out_csv_name
    res_df.to_csv(out_csv, index=False)

    print(f"\nSaved HADDOCK3 GPU cross-validation table to: {out_csv}")
    print("\n" + "=" * 110)
    print("HADDOCK3 GPU CROSS-VALIDATION SUMMARY (Ranked by HADDOCK Cluster Score)")
    print("=" * 110)
    print(res_df.to_string(index=False))
    print("=" * 110)


if __name__ == "__main__":
    main()

