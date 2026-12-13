## Pymol-sub-cluster-identification
Pymol script for automated identification of beta-propeller structures in arbitrary proteins.
# Technologies
- Pymol
- Python
- Numpy
- Scipy
# Features
- Identifying Secondary structure and sorting it into Helices and Sheets
- Validate if the amount of beta strands identified are enough for a beta propeller structure.
# Development
Utilizing the PDB-database identified what information exsists in any given PDB-ID. This gave the picture of what data was available for the task. I settled on; residue ID, secondary structure type, its 3D coordinates and the chain it is a part of. Using the secondary structure data I isolate the beta strands for future processing. 
# Learned
- Scripting; A better understanding of how to look at exsisting software using implemented functionalities to build out new features for said software.
- Protein structure; Had to investigate the differences of how different parts of a protein can interact differently allowing me to identify the type of secondary structure we are processing.
# Future developments
- Identification of beta sheets; using the identified secondary structure to determine wheter they are interacting with other structures for more complex structures.
- Identification of culsters based on the combination of tertriary structures.
- Visualization; Pymol does not have functionality for visualizing full sheets as we would like to observe for beta propellers.
# How to use
1. Download the script (BPSS.py) to a directory you can access in pymol
2. When in the directory, using the pymol terminal, call Identify_SS [PDB-ID]. Alternativly firstly fetch every protein of interest and then just call Identify_SS with no arguemnts and it will run on all proteins in the scene.
# Demo [work in progress]
