## Pymol-sub-cluster-identification
Pymol script for automated identification of beta-propeller structures in arbitrary proteins.
# Background
The study of protein structures, particularly their secondary structures like beta-sheets and
beta-propellers, is a fundamental aspect of understanding protein function, folding, and
misfolding, which has significant implications in drug design and understanding disease
pathology. This project consititutes my attempt at identification and analysis of beta-sheets and beta-propellers in protein structures using the
PyMOL Molecular Graphics System and Python scripting.
# Theory
Beta-propellers are larger, more complex structures composed of these blades, are
radially arranged around a central channel giving it an appearance similar to that of a
propeller. Proteins featuring a b-propeller domain are seen throughout all life forms.
They engage in a wide range of biological operations such as adhesion and
transcription regulation. The current definition leaves a rather big amount of
vagueness as to the exact function and specificity of beta-propellers in protein
structures, therefore have there been defined a wide range of sub families to the
beta-propeller family
# Technologies
- Pymol
- Python
- Numpy
- Scipy
# Features
- Identifying Secondary structure and sorting it into Helices and Sheets
- Validate if the amount of beta strands identified are enough for a beta propeller structure.
- Grouping of multiple strands into beta sheets.
- Validate if the sheet count are enough for a beta propeller structure.
# Development
Utilizing the PDB-database identified what information exsists in any given PDB-ID. This gave the picture of what data was available for the task. I settled on; residue ID, secondary structure type, its 3D coordinates and the chain it is a part of. Using the secondary structure data I isolate the beta strands. The individual beta strands are then evaluated for bonds and distances between one another to identify if they make up a sheet, then evalute for if they are parallel or anti-parallel.
# Learned
- Scripting; A better understanding of how to look at exsisting software using implemented functionalities to build out new features for said software.
- Protein structure; Had to investigate the differences of how different parts of a protein can interact differently allowing me to identify the type of secondary structure we are processing.
# Future developments
- Identification of culsters based on the combination of tertriary structures.
- Visualization; Pymol does not have functionality for visualizing full sheets as we would like to observe for beta propellers.
# How to use
1. Download the script (BPSS.py) to a directory you can access in pymol
2. When in the directory, using the pymol terminal, call Identify_SS [PDB-ID]. Alternativly firstly fetch every protein of interest and then just call Identify_SS with no arguemnts and it will run on all proteins in the scene.
# Demo [work in progress]
