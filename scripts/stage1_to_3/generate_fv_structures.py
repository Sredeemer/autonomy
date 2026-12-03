#!/usr/bin/env python3
from __future__ import annotations
"""
generate_fv_structures.py

Generate 3D Fv (VH + VL) coordinate files for all 12 top-lead antibody candidates
using two independent prediction engines:

  Engine A — BioLM ABodyBuilder3-pLDDT (REST API, all-atom, OpenMM-refined)
  Engine B — IgFold 0.4.0              (local, backbone+CB, Chothia renumbered)

Reads: notebook/top10_leads.csv
Writes:
  data/generated/fv_pdbs/abb3/Rank{N}_{id}_Fv_ABB3.pdb     (12 files)
  data/generated/fv_pdbs/igfold/Rank{N}_{id}_Fv_IgFold.pdb (12 files)
  data/generated/fv_pdbs/structure_summary.csv
"""

import os
import re
import json
import time
import logging
import pathlib

# Monkey-patch torch.load for PyTorch 2.6+ compatibility with IgFold checkpoints
import torch
_orig_torch_load = torch.load
def _torch_load_compat(*args, **kwargs):
    kwargs["weights_only"] = False
    return _orig_torch_load(*args, **kwargs)
torch.load = _torch_load_compat

import requests
import pandas as pd
from Bio.PDB import PDBParser

logging.basicConfig(
    level=logging.INFO,
    format="%(asctime)s [%(levelname)s] %(message)s",
    datefmt="%H:%M:%S"
)
log = logging.getLogger(__name__)

# ---------------------------------------------------------------------------
# Paths
# ---------------------------------------------------------------------------
BASE_DIR = pathlib.Path(__file__).resolve().parents[2]
INPUT_CSV = BASE_DIR / "notebook" / "top10_leads.csv"
OUTPUT_DIR = BASE_DIR / "data" / "generated" / "fv_pdbs"
ABB3_DIR = OUTPUT_DIR / "abb3"
IGFOLD_DIR = OUTPUT_DIR / "igfold"
SUMMARY_CSV = OUTPUT_DIR / "structure_summary.csv"

for d in [ABB3_DIR, IGFOLD_DIR]:
    d.mkdir(parents=True, exist_ok=True)

# ---------------------------------------------------------------------------
# Configuration
# ---------------------------------------------------------------------------
_ENV_PATH = BASE_DIR / ".env"
API_KEY = None
if _ENV_PATH.exists():
    for line in _ENV_PATH.read_text().splitlines():
        line = line.strip()
        if line.startswith("API_KEY_BIOLM"):
            API_KEY = line.split("=", 1)[1].strip().strip("'\"")
            break

if not API_KEY:
    raise RuntimeError(".env file missing or API_KEY_BIOLM not found.")

ABB3_URL = "https://biolm.ai/api/v3/abodybuilder3-plddt/predict/"
BATCH_SIZE = 1         # BioLM ABB3 requires exactly 1 item per request
TIMEOUT_S = 180        # seconds per API call
MAX_RETRIES = 2
RETRY_SLEEP = 5        # seconds between retries


# ---------------------------------------------------------------------------
# Engine A: BioLM ABodyBuilder3-pLDDT
# ---------------------------------------------------------------------------

def _call_abb3_batch(batch: list[dict]) -> list[dict | None]:
    """Call the ABB3-pLDDT endpoint with a list of {H, L} dicts."""
    headers = {
        "Authorization": f"Token {API_KEY}",
        "Content-Type": "application/json",
    }
    payload = {"params": {}, "items": batch}

    for attempt in range(1, MAX_RETRIES + 1):
        try:
            log.info(f"  ABB3 batch call ({len(batch)} items), attempt {attempt}...")
            resp = requests.post(
                ABB3_URL, headers=headers,
                data=json.dumps(payload), timeout=TIMEOUT_S
            )
            if resp.status_code == 200:
                return resp.json().get("results", [None] * len(batch))
            else:
                log.warning(f"  ABB3 HTTP {resp.status_code}: {resp.text[:200]}")
        except requests.exceptions.Timeout:
            log.warning(f"  ABB3 batch timed out on attempt {attempt}.")
        except Exception as e:
            log.warning(f"  ABB3 unexpected error on attempt {attempt}: {e}")

        if attempt < MAX_RETRIES:
            log.info(f"  Retrying in {RETRY_SLEEP}s...")
            time.sleep(RETRY_SLEEP)

    return [None] * len(batch)


def _extract_abb3_bfactors(pdb_text: str, cdrh3_seq: str) -> tuple[float | None, float | None]:
    """Extract CA B-factors from the ABB3 PDB structure.
    Returns (mean_fv, mean_cdrh3). If all 0.0, returns (None, None).
    """
    h_residues = {}
    l_residues = {}
    cdrh3_len = len(cdrh3_seq)

    for line in pdb_text.splitlines():
        if not line.startswith("ATOM"):
            continue
        try:
            chain = line[21]
            resid = int(line[22:26].strip())
            bfac = float(line[60:66].strip())
            atom_name = line[12:16].strip()
            if atom_name != "CA":
                continue
            if chain == "H":
                h_residues[resid] = bfac
            elif chain == "L":
                l_residues[resid] = bfac
        except (ValueError, IndexError):
            continue

    all_bfacs = list(h_residues.values()) + list(l_residues.values())
    if not all_bfacs or all(b == 0.0 for b in all_bfacs):
        return None, None

    fv_mean = sum(all_bfacs) / len(all_bfacs)
    h_sorted = sorted(h_residues.items())
    if h_sorted and cdrh3_len > 0:
        cdrh3_bfacs = [b for _, b in h_sorted[-cdrh3_len - 1:-1]]
        cdrh3_mean = sum(cdrh3_bfacs) / len(cdrh3_bfacs) if cdrh3_bfacs else 0.0
    else:
        cdrh3_mean = 0.0

    return round(fv_mean, 2), round(cdrh3_mean, 2)


def run_abb3(df: pd.DataFrame) -> list[dict]:
    """Run all 12 candidates through ABodyBuilder3-pLDDT in batches."""
    log.info("=" * 60)
    log.info("ENGINE A: BioLM ABodyBuilder3-pLDDT")
    log.info("=" * 60)

    records = df.to_dict("records")
    results = []

    batches = [records[i:i + BATCH_SIZE] for i in range(0, len(records), BATCH_SIZE)]

    for batch_idx, batch in enumerate(batches):
        log.info(f"Batch {batch_idx + 1}/{len(batches)} ({len(batch)} candidates)...")

        # Check which candidates in this batch already exist
        needed_indices = []
        api_items = []
        for idx, row in enumerate(batch):
            rank = row["Rank"]
            cid = row["Candidate_ID"]
            out_path = ABB3_DIR / f"Rank{rank:02d}_{cid}_Fv_ABB3.pdb"
            if out_path.exists() and out_path.stat().st_size > 1000:
                log.info(f"  Rank{rank:02d} {cid}: cached PDB found, skipping API call.")
                pdb_text = out_path.read_text()
                plddt_fv, plddt_cdrh3 = _extract_abb3_bfactors(pdb_text, row["CDRH3_Sequence"])
                results.append({
                    "rank": rank,
                    "cid": cid,
                    "pdb_path": str(out_path),
                    "plddt_fv": plddt_fv,
                    "plddt_cdrh3": plddt_cdrh3,
                    "status": "cached"
                })
            else:
                needed_indices.append((idx, row))
                api_items.append({"H": row["Full_VH_Sequence"], "L": row["VL_Sequence"]})

        if not api_items:
            continue

        api_results = _call_abb3_batch(api_items)

        for (_, row), api_result in zip(needed_indices, api_results):
            rank = row["Rank"]
            cid = row["Candidate_ID"]
            cdrh3_seq = row["CDRH3_Sequence"]
            out_path = ABB3_DIR / f"Rank{rank:02d}_{cid}_Fv_ABB3.pdb"

            if api_result is None or "pdb" not in api_result:
                log.error(f"  Rank{rank:02d} {cid}: API returned no PDB. Skipping.")
                results.append({
                    "rank": rank, "cid": cid,
                    "pdb_path": None, "plddt_fv": None, "plddt_cdrh3": None,
                    "status": "failed"
                })
                continue

            pdb_text = api_result["pdb"]
            out_path.write_text(pdb_text)
            plddt_fv, plddt_cdrh3 = _extract_abb3_bfactors(pdb_text, cdrh3_seq)

            log.info(f"  Rank{rank:02d} {cid}: saved → {out_path.name}")
            results.append({
                "rank": rank, "cid": cid,
                "pdb_path": str(out_path),
                "plddt_fv": plddt_fv,
                "plddt_cdrh3": plddt_cdrh3,
                "status": "ok"
            })

        if batch_idx < len(batches) - 1 and api_items:
            time.sleep(1)

    return results


# ---------------------------------------------------------------------------
# Engine B: IgFold 0.4.0
# ---------------------------------------------------------------------------

def _extract_igfold_prmsd(pdb_path: str, cdrh3_len: int) -> tuple[float, float]:
    """Extract CA predicted RMSD from IgFold B-factor column.
    Returns (mean_fv_prmsd, mean_cdrh3_prmsd).
    """
    parser = PDBParser(QUIET=True)
    struct = parser.get_structure("fv", pdb_path)

    h_prmsd = []
    l_prmsd = []

    for chain in struct[0]:
        residues = [r for r in chain if r.id[0] == " " and "CA" in r]
        for res in residues:
            bfac = res["CA"].get_bfactor()
            if chain.id == "H":
                h_prmsd.append(bfac)
            elif chain.id == "L":
                l_prmsd.append(bfac)

    all_prmsd = h_prmsd + l_prmsd
    fv_mean = round(sum(all_prmsd) / len(all_prmsd), 3) if all_prmsd else 0.0
    cdrh3_prmsd = h_prmsd[-cdrh3_len - 1:-1] if len(h_prmsd) >= cdrh3_len else h_prmsd
    cdrh3_mean = round(sum(cdrh3_prmsd) / len(cdrh3_prmsd), 3) if cdrh3_prmsd else 0.0

    return fv_mean, cdrh3_mean


def run_igfold(df: pd.DataFrame) -> list[dict]:
    """Run all 12 candidates through IgFold locally."""
    log.info("=" * 60)
    log.info("ENGINE B: IgFold 0.4.0 (local)")
    log.info("=" * 60)

    from igfold import IgFoldRunner

    log.info("Initializing IgFold runner (4-model ensemble + AntiBERTy)...")
    igfold = IgFoldRunner()

    results = []
    for _, row in df.iterrows():
        rank = row["Rank"]
        cid = row["Candidate_ID"]
        vh = row["Full_VH_Sequence"]
        vl = row["VL_Sequence"]
        cdrh3_seq = row["CDRH3_Sequence"]
        out_path = IGFOLD_DIR / f"Rank{rank:02d}_{cid}_Fv_IgFold.pdb"

        if out_path.exists() and out_path.stat().st_size > 1000:
            log.info(f"  Rank{rank:02d} {cid}: cached PDB found, reading pRMSD...")
            prmsd_fv, prmsd_cdrh3 = _extract_igfold_prmsd(str(out_path), len(cdrh3_seq))
            results.append({
                "rank": rank, "cid": cid,
                "pdb_path": str(out_path),
                "prmsd_fv": prmsd_fv, "prmsd_cdrh3": prmsd_cdrh3,
                "status": "cached"
            })
            continue

        try:
            t0 = time.time()
            out = igfold.fold(
                str(out_path),
                sequences={"H": vh, "L": vl},
                do_refine=False,
                do_renum=False
            )
            elapsed = time.time() - t0
            prmsd_fv, prmsd_cdrh3 = _extract_igfold_prmsd(str(out_path), len(cdrh3_seq))
            log.info(
                f"  Rank{rank:02d} {cid}: folded in {elapsed:.1f}s → "
                f"pRMSD(Fv)={prmsd_fv:.3f} Å, pRMSD(CDRH3)={prmsd_cdrh3:.3f} Å"
            )
            results.append({
                "rank": rank, "cid": cid,
                "pdb_path": str(out_path),
                "prmsd_fv": prmsd_fv, "prmsd_cdrh3": prmsd_cdrh3,
                "status": "ok"
            })
        except Exception as e:
            log.error(f"  Rank{rank:02d} {cid}: IgFold failed — {e}")
            results.append({
                "rank": rank, "cid": cid,
                "pdb_path": None, "prmsd_fv": None, "prmsd_cdrh3": None,
                "status": "failed"
            })

    return results


# ---------------------------------------------------------------------------
# Verification
# ---------------------------------------------------------------------------

def verify_pdbs(pdb_dir: pathlib.Path, engine_name: str):
    """Confirm both chains H and L are present with valid residue counts."""
    parser = PDBParser(QUIET=True)
    log.info(f"\nVerifying {engine_name} PDBs in {pdb_dir.name}/...")
    ok = 0
    for pdb_path in sorted(pdb_dir.glob("*.pdb")):
        try:
            struct = parser.get_structure("fv", str(pdb_path))
            chains = {c.id for c in struct[0]}
            h_res = sum(1 for r in struct[0]["H"] if r.id[0] == " ") if "H" in chains else 0
            l_res = sum(1 for r in struct[0]["L"] if r.id[0] == " ") if "L" in chains else 0
            if "H" in chains and "L" in chains and h_res > 100 and l_res > 90:
                ok += 1
            else:
                log.warning(f"  ⚠️  {pdb_path.name}: chains={chains}, H={h_res}, L={l_res}")
        except Exception as e:
            log.error(f"  ❌ {pdb_path.name}: parse error — {e}")
    log.info(f"  Verified {ok}/12 {engine_name} PDBs with complete H+L chains.")


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------

def main():
    log.info(f"Reading candidates from: {INPUT_CSV}")
    df = pd.read_csv(INPUT_CSV)
    log.info(f"Loaded {len(df)} candidates.")

    # Run Engine A: BioLM ABodyBuilder3-pLDDT
    abb3_results = run_abb3(df)

    # Run Engine B: IgFold
    igfold_results = run_igfold(df)

    # Merge results
    abb3_map = {r["rank"]: r for r in abb3_results}
    igfold_map = {r["rank"]: r for r in igfold_results}

    summary_rows = []
    for _, row in df.iterrows():
        rank = row["Rank"]
        a = abb3_map.get(rank, {})
        ig = igfold_map.get(rank, {})
        summary_rows.append({
            "Rank": rank,
            "Original_Rank": row["Original_Rank"],
            "Candidate_ID": row["Candidate_ID"],
            "Role": row["Role"],
            "CDRH3_Sequence": row["CDRH3_Sequence"],
            "CDRH3_Length": row["CDRH3_Length"],
            "Perplexity": row["Perplexity"],
            "ABB3_pdb_path": a.get("pdb_path"),
            "ABB3_status": a.get("status"),
            "IgFold_pRMSD_Fv": ig.get("prmsd_fv"),
            "IgFold_pRMSD_CDRH3": ig.get("prmsd_cdrh3"),
            "IgFold_pdb_path": ig.get("pdb_path"),
            "IgFold_status": ig.get("status"),
        })

    summary_df = pd.DataFrame(summary_rows)
    summary_df.to_csv(SUMMARY_CSV, index=False)
    log.info(f"\nSaved consolidated summary to: {SUMMARY_CSV}")

    # Verify
    verify_pdbs(ABB3_DIR, "ABB3")
    verify_pdbs(IGFOLD_DIR, "IgFold")

    # Display table
    print("\n" + "=" * 92)
    print("3D FV STRUCTURE PREDICTION SUMMARY (ABB3 + IGFOLD)")
    print("=" * 92)
    print(
        f"{'Rank':<5} {'Candidate_ID':<20} {'CDRH3':<20} "
        f"{'ABB3 PDB':<14} {'IgFold PDB':<14} "
        f"{'IgFold pRMSD(Fv)':<18} {'IgFold pRMSD(H3)':<18}"
    )
    print("-" * 92)
    for _, r in summary_df.iterrows():
        abb3_stat = "✅ Saved" if r["ABB3_status"] in ("ok", "cached") else "❌ Failed"
        igf_stat = "✅ Saved" if r["IgFold_status"] in ("ok", "cached") else "❌ Failed"
        igf_fv = f"{r['IgFold_pRMSD_Fv']:.3f} Å" if pd.notna(r["IgFold_pRMSD_Fv"]) else "N/A"
        igf_h3 = f"{r['IgFold_pRMSD_CDRH3']:.3f} Å" if pd.notna(r["IgFold_pRMSD_CDRH3"]) else "N/A"
        print(
            f"{int(r['Rank']):<5} {r['Candidate_ID']:<20} {r['CDRH3_Sequence']:<20} "
            f"{abb3_stat:<14} {igf_stat:<14} {igf_fv:<18} {igf_h3:<18}"
        )
    print("=" * 92)


if __name__ == "__main__":
    main()
