import sys
import numpy as np
from pymol import cmd
import Bio
from Bio import PDB
from Bio.PDB import PDBParser, SecondaryStructure, DSSP


def compute_circular_fit_quality(centroids):
    cx, cy = np.mean(centroids, axis=0)
    distances = np.sqrt(np.sum((centroids - [cx, cy]) ** 2, axis=1))
    mean_dist = np.mean(distances)
    residuals = distances - mean_dist
    quality = np.sqrt(np.mean(residuals ** 2))
    return quality


def get_beta_propeller_centroids(structure):
    model = structure[0]
    dssp = DSSP(model, f"{structure.id}.pdb", dssp='mkdssp')

    beta_strand_residues = []
    for res_id, (_, _, _, _, dssp_ss) in dssp.property_list:
        if dssp_ss == 'E':
            residue = model[res_id[0]][res_id[1]][res_id[2]]
            beta_strand_residues.append(residue)

    centroids = []
    i = 0
    while i < len(beta_strand_residues) - 6:
        if beta_strand_residues[i + 6].get_id()[1] - beta_strand_residues[i].get_id()[1] <= 7:
            propeller_residues = beta_strand_residues[i:i + 6]
            propeller_centroid = np.mean([r['CA'].get_coord() for r in propeller_residues], axis=0)
            centroids.append(propeller_centroid[:2])
            i += 6
        else:
            i += 1

    return centroids


def analyze_beta_propellers(pdb_id):
    cmd.fetch(pdb_id)
    parser = PDBParser()
    structure = parser.get_structure(pdb_id, f"{pdb_id}.pdb")

    beta_propeller_centroids = get_beta_propeller_centroids(structure)

    if not beta_propeller_centroids:
        print(f"No beta-propeller structures found in {pdb_id}.")
        return

    circular_fit_quality = compute_circular_fit_quality(np.array(beta_propeller_centroids))

    print(f"Circular fit quality for beta-propellers in {pdb_id}: {circular_fit_quality}")


if __name__ == "__main__":
    if len(sys.argv) != 2:
        print("Usage: python script.py PDB_ID")
        sys.exit(1)

    pdb_id = sys.argv[1]
    analyze_beta_propellers(pdb_id)
