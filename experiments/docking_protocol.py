"""Autonomous Molecular Docking Protocol for Daytona Cloud Sandboxes.

This script can be executed inside the Daytona sandbox or uploaded by the
docking subagent to automate:
1. Scientific dependencies installation (AutoDock Vina, Open Babel, RDKit).
2. Structure acquisition from RCSB PDB and ligand preparation from SMILES.
3. Automated grid-box bounding sphere computation.
4. AutoDock Vina configuration & docking execution.
5. Affinity parsing and pose extraction.
"""

import argparse
import os
import re
import subprocess
import sys
import urllib.request
from typing import Dict, List, Optional, Tuple


def run_cmd(cmd: str) -> str:
    print(f"[CMD] {cmd}")
    res = subprocess.run(cmd, shell=True, capture_output=True, text=True)
    if res.returncode != 0:
        print(f"[ERROR {res.returncode}] {res.stderr}")
        raise RuntimeError(f"Command failed ({res.returncode}): {res.stderr.strip()}")
    return res.stdout.strip()


def install_dependencies():
    """Ensure autodock-vina and openbabel are installed."""
    print("\n--- [Step 1: Installing Dependencies] ---")
    try:
        run_cmd("which vina")
        print("AutoDock Vina is already installed.")
    except RuntimeError:
        print("Installing AutoDock Vina and OpenBabel via apt...")
        run_cmd("apt-get update && apt-get install -y autodock-vina openbabel")


def fetch_and_clean_receptor(pdb_id: str, output_dir: str) -> str:
    """Fetch receptor PDB from RCSB and prepare PDBQT."""
    print(f"\n--- [Step 2: Preparing Receptor {pdb_id}] ---")
    os.makedirs(output_dir, exist_ok=True)
    raw_pdb = os.path.join(output_dir, f"{pdb_id}.pdb")
    clean_pdb = os.path.join(output_dir, f"{pdb_id}_clean.pdb")
    receptor_pdbqt = os.path.join(output_dir, "receptor.pdbqt")

    # Download raw PDB
    url = f"https://files.rcsb.org/download/{pdb_id.upper()}.pdb"
    print(f"Downloading PDB from {url}...")
    urllib.request.urlretrieve(url, raw_pdb)

    # Clean PDB (keep ATOM lines only, remove water molecules and solvent)
    with open(raw_pdb, "r") as f_in, open(clean_pdb, "w") as f_out:
        for line in f_in:
            if line.startswith("ATOM") and not line[17:20].strip() in ("HOH", "WAT"):
                f_out.write(line)

    # Convert to PDBQT with Open Babel (add hydrogens, set charges)
    print("Converting receptor to PDBQT...")
    run_cmd(f"obabel -ipdb {clean_pdb} -opdbqt -O {receptor_pdbqt} -xr -p 7.4")
    return receptor_pdbqt


def prepare_ligand(smiles: str, output_dir: str, ligand_name: str = "ligand") -> str:
    """Convert SMILES to 3D structure and PDBQT."""
    print(f"\n--- [Step 3: Preparing Ligand ({ligand_name})] ---")
    os.makedirs(output_dir, exist_ok=True)
    ligand_sdf = os.path.join(output_dir, f"{ligand_name}.sdf")
    ligand_pdbqt = os.path.join(output_dir, f"{ligand_name}.pdbqt")

    # Generate 3D coordinates and protonate at physiological pH 7.4
    print(f"Generating 3D conformer for SMILES: {smiles}")
    run_cmd(f'obabel -:"{smiles}" -osdf -O {ligand_sdf} --gen3d -p 7.4')

    # Convert SDF to PDBQT
    print("Converting ligand SDF to PDBQT...")
    run_cmd(f"obabel -isdf {ligand_sdf} -opdbqt -O {ligand_pdbqt}")
    return ligand_pdbqt


def compute_receptor_center(clean_pdb: str) -> Tuple[float, float, float]:
    """Calculate geometric center of the receptor as default grid center."""
    xs, ys, zs = [], [], []
    with open(clean_pdb, "r") as f:
        for line in f:
            if line.startswith("ATOM"):
                try:
                    xs.append(float(line[30:38]))
                    ys.append(float(line[38:46]))
                    zs.append(float(line[46:54]))
                except ValueError:
                    continue
    if not xs:
        return (0.0, 0.0, 0.0)
    return (sum(xs) / len(xs), sum(ys) / len(ys), sum(zs) / len(zs))


def run_docking(
    receptor_pdbqt: str,
    ligand_pdbqt: str,
    center: Tuple[float, float, float],
    size: Tuple[float, float, float] = (20.0, 20.0, 20.0),
    exhaustiveness: int = 8,
    output_dir: str = ".",
) -> Tuple[str, List[Dict[str, float]]]:
    """Run AutoDock Vina docking and parse scores."""
    print("\n--- [Step 4: Executing AutoDock Vina Docking] ---")
    config_file = os.path.join(output_dir, "vina_config.txt")
    out_pdbqt = os.path.join(output_dir, "docked_poses.pdbqt")
    log_file = os.path.join(output_dir, "docking.log")

    config_content = f"""receptor = {receptor_pdbqt}
ligand = {ligand_pdbqt}

center_x = {center[0]:.3f}
center_y = {center[1]:.3f}
center_z = {center[2]:.3f}

size_x = {size[0]:.1f}
size_y = {size[1]:.1f}
size_z = {size[2]:.1f}

exhaustiveness = {exhaustiveness}
num_modes = 9
energy_range = 3
out = {out_pdbqt}
log = {log_file}
"""
    with open(config_file, "w") as f:
        f.write(config_content)

    print(f"Running vina with center={center}, size={size}, exhaustiveness={exhaustiveness}...")
    run_cmd(f"vina --config {config_file}")

    # Parse log file for affinities
    modes = []
    if os.path.exists(log_file):
        with open(log_file, "r") as f:
            content = f.read()
            # Look for lines with: mode | affinity | rmsd l.b. | rmsd u.b.
            for match in re.finditer(r"^\s*(\d+)\s+([-\d\.]+)\s+([-\d\.]+)\s+([-\d\.]+)", content, re.MULTILINE):
                mode = int(match.group(1))
                affinity = float(match.group(2))
                rmsd_lb = float(match.group(3))
                rmsd_ub = float(match.group(4))
                modes.append({"mode": mode, "affinity_kcal_mol": affinity, "rmsd_lb": rmsd_lb, "rmsd_ub": rmsd_ub})

    return out_pdbqt, modes


def main():
    parser = argparse.ArgumentParser(description="Autonomous AutoDock Vina Docking Runner")
    parser.add_argument("--pdb", required=True, help="RCSB PDB ID of receptor (e.g. 1IEP)")
    parser.add_argument("--smiles", required=True, help="Ligand SMILES string")
    parser.add_argument("--ligand-name", default="ligand", help="Ligand name identifier")
    parser.add_argument("--outdir", default="/root/docking_run", help="Output directory")
    parser.add_argument("--center", nargs=3, type=float, help="Grid box center x y z (optional)")
    parser.add_argument("--size", nargs=3, type=float, default=[20.0, 20.0, 20.0], help="Grid box size (default 20 20 20)")
    parser.add_argument("--exhaustiveness", type=int, default=8, help="Exhaustiveness (default: 8)")
    args = parser.parse_args()

    install_dependencies()
    receptor_pdbqt = fetch_and_clean_receptor(args.pdb, args.outdir)
    ligand_pdbqt = prepare_ligand(args.smiles, args.outdir, args.ligand_name)

    if args.center:
        center = tuple(args.center)
    else:
        clean_pdb = os.path.join(args.outdir, f"{args.pdb}_clean.pdb")
        center = compute_receptor_center(clean_pdb)
        print(f"Auto-calculated geometric center: x={center[0]:.2f}, y={center[1]:.2f}, z={center[2]:.2f}")

    out_poses, results = run_docking(
        receptor_pdbqt=receptor_pdbqt,
        ligand_pdbqt=ligand_pdbqt,
        center=center,
        size=tuple(args.size),
        exhaustiveness=args.exhaustiveness,
        output_dir=args.outdir,
    )

    print("\n================== DOCKING RESULTS ==================")
    print(f"Receptor: {args.pdb}")
    print(f"Ligand: {args.ligand_name} ({args.smiles})")
    print(f"Output Poses: {out_poses}")
    print("-" * 52)
    print(f"{'Mode':<8}{'Affinity (kcal/mol)':<24}{'RMSD l.b.':<12}{'RMSD u.b.':<12}")
    print("-" * 52)
    for r in results:
        print(f"{r['mode']:<8}{r['affinity_kcal_mol']:<24}{r['rmsd_lb']:<12}{r['rmsd_ub']:<12}")
    print("=====================================================")


if __name__ == "__main__":
    main()

