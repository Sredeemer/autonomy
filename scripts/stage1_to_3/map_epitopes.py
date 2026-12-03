#!/usr/bin/env python3
"""
Analyze 3D structures of PfRH5 in complex with Basigin (4U0Q) and 9AD4 (4U0R)
to map the binding interface residues (within 4.5 Å) and cross-reference them
with conserved sequence Regions 5, 6, and 7.
"""

from pathlib import Path
import numpy as np
from Bio.PDB import PDBParser

# Define paths
data_dir = Path(__file__).parent.parent.parent / "data"
pdb_4u0r = data_dir / "4U0R.pdb" # PfRH5-9AD4
pdb_4u0q = data_dir / "4U0Q.pdb" # PfRH5-Basigin

# Define conserved regions from sequence conservation analysis
REGIONS = {
    "Region 5": {"start": 178, "end": 220, "seq": "HYTFLDYYKHLSYNSIYHKSSTYGKCIAVDAFIKKINETYDKV"},
    "Region 6": {"start": 320, "end": 347, "seq": "NHENDFNKICMDMKNYGTNLFEQLSCYN"},
    "Region 7": {"start": 348, "end": 402, "seq": "NNFCNTNGIRYHYDEYIHKLILSVKSKNLNKDLSDMTNILQQSELLLTNLNKKMG"}
}

def find_contacts(pdb_path, receptor_chain_id, partner_chain_ids, distance_cutoff=4.5):
    """Find all standard amino acid residues of receptor chain within cutoff of partner chains."""
    parser = PDBParser(QUIET=True)
    structure = parser.get_structure("protein", pdb_path)
    model = structure[0]
    
    # Extract receptor atoms (standard residues only)
    if receptor_chain_id not in model:
        raise ValueError(f"Chain {receptor_chain_id} not found in model.")
        
    receptor_chain = model[receptor_chain_id]
    receptor_atoms = []
    for residue in receptor_chain:
        if residue.id[0] == ' ':  # Standard residue
            for atom in residue.get_atoms():
                receptor_atoms.append((residue, atom))
                
    # Extract partner atoms
    partner_atoms = []
    for c_id in partner_chain_ids:
        if c_id in model:
            chain = model[c_id]
            for residue in chain:
                if residue.id[0] == ' ':  # Standard residue
                    for atom in residue.get_atoms():
                        partner_atoms.append(atom)
                        
    if not receptor_atoms or not partner_atoms:
        print(f"Warning: No atoms found for contact search in {pdb_path.name}")
        return []
        
    # Compute distances
    contact_residues = {}  # residue -> min distance
    for residue, atom in receptor_atoms:
        for p_atom in partner_atoms:
            diff = atom.coord - p_atom.coord
            dist = np.sqrt(np.dot(diff, diff))
            if dist <= distance_cutoff:
                if residue not in contact_residues or dist < contact_residues[residue]:
                    contact_residues[residue] = dist
                    
    # Format and sort results
    results = []
    for residue, dist in contact_residues.items():
        results.append({
            'num': residue.id[1],
            'name': residue.get_resname(),
            'dist': dist
        })
        
    results.sort(key=lambda x: x['num'])
    return results

def get_corresponding_region(res_num):
    """Map a residue number to Region 5, Region 6, Region 7, or 'Other'."""
    for name, limits in REGIONS.items():
        if limits["start"] <= res_num <= limits["end"]:
            return name
    return "Other"

def main():
    print("=" * 80)
    print("3D STRUCTURE INTERFACE MAPPING ( PfRH5 Chain A Contacts < 4.5 Å )")
    print("=" * 80)
    
    # 1. Analyze 4U0R: PfRH5 (Chain A) to 9AD4 antibody (Chains B & C)
    print(f"\nAnalyzing {pdb_4u0r.name} (PfRH5 Chain A to 9AD4 Chains B & C)...")
    contacts_4u0r = find_contacts(pdb_4u0r, 'A', ['B', 'C'])
    print(f"Found {len(contacts_4u0r)} PfRH5 contact residues.")
    
    # 2. Analyze 4U0Q: PfRH5 (Chain A) to Basigin receptor (Chain B)
    print(f"\nAnalyzing {pdb_4u0q.name} (PfRH5 Chain A to Basigin Chain B)...")
    contacts_4u0q = find_contacts(pdb_4u0q, 'A', ['B'])
    print(f"Found {len(contacts_4u0q)} PfRH5 contact residues.")
    
    # 3. Cross-Referencing & Mapping
    print("\n" + "=" * 80)
    print("CROSS-REFERENCING CONTACTS WITH CONSERVED SEQUENCE REGIONS 5, 6, & 7")
    print("=" * 80)
    
    # Output list for 9AD4 (4U0R)
    print("\n9AD4 Antibody Epitope Residues (4U0R):")
    print(f"{'Residue':<12}{'Name':<8}{'Min Distance (Å)':<20}{'Conserved Region':<16}")
    print("-" * 60)
    region_counts_4u0r = {"Region 5": 0, "Region 6": 0, "Region 7": 0, "Other": 0}
    for c in contacts_4u0r:
        region = get_corresponding_region(c['num'])
        region_counts_4u0r[region] += 1
        print(f"A:{c['num']:<10}{c['name']:<8}{c['dist']:<20.2f}{region:<16}")
        
    # Output list for Basigin (4U0Q)
    print("\nBasigin Receptor Epitope Residues (4U0Q):")
    print(f"{'Residue':<12}{'Name':<8}{'Min Distance (Å)':<20}{'Conserved Region':<16}")
    print("-" * 60)
    region_counts_4u0q = {"Region 5": 0, "Region 6": 0, "Region 7": 0, "Other": 0}
    for c in contacts_4u0q:
        region = get_corresponding_region(c['num'])
        region_counts_4u0q[region] += 1
        print(f"A:{c['num']:<10}{c['name']:<8}{c['dist']:<20.2f}{region:<16}")
        
    # Summary of region mappings
    print("\n" + "=" * 80)
    print("SUMMARY MAPPING TABLE")
    print("=" * 80)
    print(f"{'Conserved Region':<20}{'Residues (Q8IFM5)':<20}{'9AD4 Contacts (4U0R)':<25}{'Basigin Contacts (4U0Q)':<25}")
    print("-" * 90)
    for name in ["Region 5", "Region 6", "Region 7"]:
        limits = REGIONS[name]
        range_str = f"{limits['start']}-{limits['end']}"
        count_4u0r = region_counts_4u0r[name]
        count_4u0q = region_counts_4u0q[name]
        print(f"{name:<20}{range_str:<20}{count_4u0r:<25}{count_4u0q:<25}")
    print(f"{'Other / Variable':<20}{'N/A':<20}{region_counts_4u0r['Other']:<25}{region_counts_4u0q['Other']:<25}")
    
    print("\n" + "=" * 80)
    print("DETAILED LIST OF CONTACT RESIDUES BY REGION")
    print("=" * 80)
    for name in ["Region 5", "Region 6", "Region 7"]:
        limits = REGIONS[name]
        res_4u0r = [f"{c['name']}{c['num']} ({c['dist']:.2f}Å)" for c in contacts_4u0r if limits["start"] <= c['num'] <= limits["end"]]
        res_4u0q = [f"{c['name']}{c['num']} ({c['dist']:.2f}Å)" for c in contacts_4u0q if limits["start"] <= c['num'] <= limits["end"]]
        print(f"{name} ({limits['start']}-{limits['end']}):")
        print(f"  9AD4 Contacts:   {', '.join(res_4u0r) if res_4u0r else 'None'}")
        print(f"  Basigin Contacts: {', '.join(res_4u0q) if res_4u0q else 'None'}")
        print()

if __name__ == "__main__":
    main()
