from pymol import cmd
from Bio.PDB import PDBParser, NeighborSearch
from Bio.PDB.Polypeptide import is_aa

def find_hydrogen_bonds(pdb_id):
    # Parse the PDB file
    parser = PDBParser()
    structure = parser.get_structure(pdb_id, f'https://files.rcsb.org/download/{pdb_id}.pdb')
    
    # Create a neighbor search object to find close residues
    ns = NeighborSearch(list(structure.get_atoms()))
    
    # Iterate over all residues in the structure
    hbonds = []
    for residue1 in structure.get_residues():
        # Ignore non-amino acid residues
        if not is_aa(residue1):
            continue
        # Iterate over all nearby residues
        for residue2 in ns.search(residue1.get_unpacked_list(), 3.5, "R"):
            # Ignore non-amino acid residues
            if not is_aa(residue2):
                continue
            # Iterate over all possible donor-acceptor pairs between the two residues
            for atom1 in residue1:
                if atom1.element != "N" and atom1.element != "O":
                    continue
                for atom2 in residue2:
                    if atom2.element != "N" and atom2.element != "O":
                        continue
                    # Calculate the distance between the two atoms
                    dist = atom1 - atom2
                    # Check if the distance is within the hydrogen bond cutoff
                    if 1.5 <= dist <= 3.5:
                        # Add the interacting residues and atoms to the list
                        hbonds.append((residue1.get_resname(), residue1.id[1], atom1.name, residue2.get_resname(), residue2.id[1], atom2.name, dist))
    
    # Print the results in PyMOL console
    cmd.feedback('push', 'warnings')
    for hbond in hbonds:
        cmd.color("yellow", f'resid {hbond[1]} and chain A')
        cmd.color("green", f'resid {hbond[4]} and chain A')
        cmd.distance(f'hbond_{hbond[0]}{hbond[1]}_{hbond[3]}{hbond[4]}', f'resid {hbond[1]} and chain A and name {hbond[2]}', f'resid {hbond[4]} and chain A and name {hbond[5]}')
    cmd.feedback('pop', 'warnings')