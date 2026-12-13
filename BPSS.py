# Function to identify secondary structure in a given object_name or loaded structures.
def Identify_SS(object_name=None):
    if object_name != None:
        cmd.fetch(object_name)
    elif cmd.iterate('name CA', 'i=0') == 0:
        raise Exception("Missing PDB, either give PDB-ID or load PDB")

    # Identify DSS defined secondary structure for a given object_name or the already loaded structures
    if object_name is not None:
        cmd.dss(object_name)
        cmd.color('white', object_name)
    else:
        cmd.dss
        cmd.color('white')

    # Store for each residue: residue ID, secondary structure type, its 3D coordinates and the chain it is a part of in dicts, with their residue ID as keys.
    stored.info = {}
    if object_name:
        cmd.iterate_state(-1, f'({object_name})  and name CA', 'stored.info[str(int(process_residue_id(resi)))+chain]=[ss,[round(x,2),round(y,2),round(z,2)],chain]')
    else:
        cmd.iterate_state(-1, 'name CA', 'stored.info[str(int(process_residue_id(resi)))+chain]=[ss,[round(x,2),round(y,2),round(z,2)],chain]')
    print(stored.info)

    # Separate the stored secondary structure information into two lists; one containing helices and the other containing beta chains
    stored.helices = [] 
    stored.beta_residue = []
    for info in stored.info:
        if 'H' == stored.info[info][0]:
            stored.helices.append(info)
        elif 'S' == stored.info[info][0]:
            stored.beta_residue.append(info)

    # Check if there are enough beta_chains for a beta_proppeller structure
    i=0
    last_residue = 0
    for residue in stored.beta_residue:
       residue = int(residue[:-1])
       if residue > last_residue + 1:
           last_residue = residue
           i+=1
    if i < 8:
       return print(f"EXIT: {object_name} does not contain a beta-propeller structure.","i:",i)
    
    # Create a dictionary containing the chain ID as keys, and a list of residues contained in said chain.
    res = -1
    chain_resi = {}
    resi_in_chain = []
    i=0
    for idx, beta_residue in enumerate(stored.beta_residue):
        chain = "Chain " + str(i)
        if (int(beta_residue[:-1]) > (int(res) + 1)) or (int(beta_residue[:-1]) < int(res)):
            if int(beta_residue[:-1]) == int(res) + 1 and idx > 0:
                prev_beta_chain = stored.beta_residue[idx - 1]
                fake_residue = create_fake_residue(prev_beta_chain, beta_residue)
                resi_in_chain.append(fake_residue[0])
            i += 1
            chain_resi[chain] = resi_in_chain
            resi_in_chain = []
        res = beta_residue[:-1]
        resi_in_chain.append(beta_residue)
        if beta_residue == stored.beta_residue[-1]:
            i += 1
            chain_resi[chain] = resi_in_chain
            resi_in_chain = []
        res = beta_residue[:-1]
    del chain_resi['Chain 0']

    #Control for correct identification of secoundary structures:
    for chain in chain_resi:
        if object_name:
            color_residues(object_name,stored.info[chain_resi[chain][0]][2],chain_resi[chain],"relevant")
        else:
            color_residues(None,stored.info[chain_resi[chain][0]][2],chain_resi[chain],"relevant")
    return stored.beta_residue, chain_resi, stored.info

#Add functions to PyMOL command line
cmd.extend('Identify_SS', Identify_SS)
