# Function to identify every beta-sheet in a given PDB ID or loaded structure.
def find_beta_sheet(object_name=None):
    # Check for given object_name to know if a given pdb is the protein of interest or every protein in the session is.
    if object_name is None:
        loaded_objects = cmd.get_object_list()
        if not loaded_objects:
            raise Exception("No PDB loaded in the session and no PDB ID provided.")
        for objects in loaded_objects:
            find_beta_sheet(objects)
        return None
    else:
        if object_name not in cmd.get_names():
            cmd.fetch(object_name, type="pdb", async_=0)

    if Identify_SS(object_name) == f"EXIT: {object_name} does not contain a beta-propeller structure.":
        return print(f"EXIT: {object_name} does not contain a beta-propeller structure.")

    Resi_list, Chain_resi, resi_info = Identify_SS(object_name)

    #Implementation of a nearest neighbor search algorithm.    
    closest_chains = {}
    sheets = {}
    added_chains = set()
    for Chain1 in Chain_resi:
        closest_chain = None
        shortest_distance = 5  # VARIABLE
        for Chain2 in Chain_resi:
            if Chain1 != Chain2:
                for resi1 in Chain_resi[Chain1]:
                    for resi2 in Chain_resi[Chain2]:
                        if not (resi1 == Chain_resi[Chain1][0] and resi2 == (Chain_resi[Chain2][0] or Chain_resi[Chain2][-1])) or (resi1 == Chain_resi[Chain1][-1] and resi2 == (Chain_resi[Chain2][0] or Chain_resi[Chain2][-1])):
                            distance = np.sqrt(np.sum((np.array(resi_info[resi1][1]) - np.array(resi_info[resi2][1]))**2))
                            if distance < shortest_distance and distance < 5:
                                shortest_distance = distance
                                closest_chain = Chain2
        if closest_chain is not None and closest_chain:
            closest_chains[Chain1] = closest_chain

    # Parse the closest chain information into a dictionary
    sheets = {}
    representatives = {}
    for chain, closest in closest_chains.items():
        if chain in representatives and chain not in added_chains:
            sheet_number = representatives[chain]
            if closest not in sheets[sheet_number]:
                sheets[sheet_number].append(closest)
                added_chains.add(closest)
                if closest < sheet_number:
                    representatives[closest] = sheet_number
        else:
            if closest in representatives:
                sheet_number = representatives[closest]
                if chain not in sheets[sheet_number]:
                    sheets[sheet_number].append(chain)
                    representatives[chain] = sheet_number
            else:
                sheet_number = min(chain, closest)
                sheets[sheet_number] = [chain, closest]
                representatives[chain] = sheet_number
                representatives[closest] = sheet_number
    chain_to_sheet = {}
    for sheet, chains in list(sheets.items()): #2nd loop to correct rare duplicate chain entries
        for chain in chains:
            if chain in chain_to_sheet:
                other_sheet = chain_to_sheet[chain]
                if other_sheet != sheet:
                    sheets[other_sheet] = merge_and_remove_duplicates(sheets[other_sheet], sheets[sheet])
                    del sheets[sheet]
                    for chain in chains:
                        chain_to_sheet[chain] = other_sheet
                    break
            else:
                chain_to_sheet[chain] = sheet
    corrected_dict = {}
    i=0
    for sheet in sheets:
        i+=1
        corrected_dict[f"sheet {i}"] = sheets[sheet]
    sheets = corrected_dict
    
    # Test if every identified sheet is isolated from one another, if not, we combine 
    # them with other neighboring sheets through a itterative function:
    sheets = Is_sheet_issolated(sheets,Chain_resi, resi_info,len(sheets))

    # Control for correct identification of neighboring sheets:
    for sheet_id, chain_list in sheets.items():
        for chain in chain_list:
            resi_list = Chain_resi[chain]
            color_sheets(object_name, chain, resi_list, sheet_id[6:])
    
    #Uncomment to hide everything but beta_sheets.
    cmd.hide("everything")
    cmd.show("cartoon", "not (color white)")

    return sheets, Chain_resi,Resi_list,resi_info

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
cmd.extend('find_beta_sheet', find_beta_sheet)
