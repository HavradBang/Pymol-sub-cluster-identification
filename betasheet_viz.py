import numpy as np
from pymol import cmd, stored
import pymol
from pymol.cgo import *
from pymol import cgo
from scipy.interpolate import CubicSpline

# Interpolation function
def polynomial_interpolation(points, num_points, degree):
    """
    Perform polynomial interpolation for a set of 3D points with a specified degree.
    
    Parameters:
    - points: List of lists [[x, y, z],[x,y,z]] representing known points.
    - num_points: Total number of interpolated points.
    - degree: Degree of the polynomial to be used for interpolation.
    
    Returns:
    - List of interpolated points as lists [x, y, z].
    """
    print(points)

    points = np.array(points)
    t = np.linspace(0, 1, len(points))
    t_interp = np.linspace(0, 1, num_points)
    
    # Fit polynomial of the specified degree
    poly_x = np.polyfit(t, points[:, 0], degree)
    poly_y = np.polyfit(t, points[:, 1], degree)
    poly_z = np.polyfit(t, points[:, 2], degree)
    
    # Evaluate polynomial at interpolated parameter values
    x_interp = np.polyval(poly_x, t_interp)
    y_interp = np.polyval(poly_y, t_interp)
    z_interp = np.polyval(poly_z, t_interp)
    
    interpolated_points = np.stack((x_interp, y_interp, z_interp), axis=-1)

    print(interpolated_points)
    
    # Approach 1: Reinsertion of Original Points
    interpolated_points = {t_val: point for t_val, point in zip(t_interp, interpolated_points)}
    for t_val, point in zip(t, points):
        interpolated_points[t_val] = point
    
    interpolated_points = np.array([interpolated_points[key] for key in sorted(interpolated_points.keys())])
    print("\n",points,"\n")
    print(interpolated_points)

    # Convert back to list of lists
    return interpolated_points.tolist()

# Function to interpolate points in 3D space between given data points
def interpolate_points(points, interpolation_function, interpolation_n, degree):
    """
    Interpolate points in 3D space between given data points.
    
    Parameters:
    - points: List of lists [x, y, z] representing known points.
    - interpolation_function: Function to use for interpolation.
    - interpolation_n: Number of points to interpolate.
    - degree: Degree of the polynomial to be used for interpolation.
    
    Returns:
    - List of interpolated points as lists [x, y, z].
    """
    # Calculate the total number of points including the original points
    total_points = interpolation_n + 1
    
    # Perform polynomial interpolation
    interpolated_points = interpolation_function(points, total_points, degree)
    
    return interpolated_points

# Function to draw triangles around chains
def draw_chain_triangles(chain, resi_list, shortest_chain_len, resi_info, sheet_chains):
    
    # Collect the coordinates for the residues
    resi_coords = [resi_info[resi][1] for resi in resi_list]

    interpolation_n = 32
    degree = 4

    interpolated_points = interpolate_points(resi_coords, polynomial_interpolation, interpolation_n, degree)

    # Separate the coordinates into individual lists for each dimension
    x_coords, y_coords, z_coords = zip(*interpolated_points)

    # Generate a sequence of evenly spaced numbers the same length as the residue list
    xnew = np.linspace(0, len(interpolated_points)-1, len(interpolated_points))

    # Fit a Cubicspline to each dimension of the coordinates
    spl_x = CubicSpline(range(len(interpolated_points)), x_coords)
    spl_y = CubicSpline(range(len(interpolated_points)), y_coords)
    spl_z = CubicSpline(range(len(interpolated_points)), z_coords)

    # Generate smoothed coordinates for each dimension
    xnew_coords = spl_x(xnew)
    ynew_coords = spl_y(xnew)
    znew_coords = spl_z(xnew)

    # Initialize the coordinate dictionaries
    above_outer_coords = {}
    below_outer_coords = {}

    #Determine step_length and secure the amount of triangles are consistent betweem chains in the same sheet.
    step = len(interpolated_points) // shortest_chain_len
    for i in range(0, len(interpolated_points)-step, step):
        x1, y1, z1 = xnew_coords[i], ynew_coords[i], znew_coords[i]
        x2, y2, z2 = xnew_coords[i+step], ynew_coords[i+step], znew_coords[i+step]

        # Coordinates for the triangles: 1 above and 1 below
        above_tri_coords1 = [[x1-1, y1 + 2, z1], [x1-1, y1 - 2, z1], [x2-1, y2 - 2, z2]]
        above_tri_coords2 = [[x1-1, y1 + 2, z1], [x2-1, y2 - 2, z2], [x2-1, y2 + 2, z2]]
        below_tri_coords1 = [[x1+1, y1 + 2, z1], [x1+1, y1 - 2, z1], [x2+1, y2 - 2, z2]]
        below_tri_coords2 = [[x1+1, y1 + 2, z1], [x2+1, y2 - 2, z2], [x2+1, y2 + 2, z2]]

        # Draw triangles using the coordinate lists
        for j, coords in enumerate(zip([above_tri_coords1, above_tri_coords2])):
            triangle_obj = create_triangle_object(coords[0])
            cmd.load_cgo(triangle_obj, f'{chain[6:]}_above_{j}_{i//step}')  # Add chain order and index to the name
            cmd.group(f'Chain{chain[6:]}', f'{chain[6:]}_above_{j}_{i//step}')

        for j, coords in enumerate(zip([below_tri_coords1, below_tri_coords2])):
            triangle_obj = create_triangle_object(coords[0])
            cmd.load_cgo(triangle_obj, f'{chain[6:]}_below_{j}_{i//step}')  # Add chain order and index to the name
            cmd.group(f'Chain{chain[6:]}', f'{chain[6:]}_below_{j}_{i//step}')
        
        # Initialize the coordinate dictionaries and Append new triangles to the existing lists
        if chain not in above_outer_coords:
            above_outer_coords[chain] = []
        if chain not in below_outer_coords:
            below_outer_coords[chain] = []
        above_outer_coords[chain].append(above_tri_coords1)
        above_outer_coords[chain].append(above_tri_coords2)
        below_outer_coords[chain].append(below_tri_coords1)
        below_outer_coords[chain].append(below_tri_coords2)

    #Returning above_outer_coords, below_outer_coords to save them for creation of connective_triangles. 
    return above_outer_coords, below_outer_coords

# Function to connect triangles acroos sheets.
# def connect_chain_triangles(tri_coords_dict, sheet_chains, rec_type):
#     chain_count = len(sheet_chains)

#     # Looping across every chain in the sheet to connect neighboring chains.
#     for i in range(chain_count - 2):
#         curr_chain = sheet_chains[i]
#         next_chain = sheet_chains[i + 1]

#         print(curr_chain)

#         # Loop through all chains, connectiing their surface with one another
#         if curr_chain in tri_coords_dict and next_chain in tri_coords_dict:
#             curr_chain_tris = tri_coords_dict[curr_chain]
#             next_chain_tris = tri_coords_dict[next_chain]
#             for j in range(min(len(curr_chain_tris), len(next_chain_tris))): 
#                 print(curr_chain_tris[j][2])
#                 connect_coords = [curr_chain_tris[j][2], curr_chain_tris[j][1], next_chain_tris[-j-1][0]]
#                 connect_tri_obj = create_triangle_object(connect_coords)
#                 cmd.load_cgo(connect_tri_obj, f'{curr_chain[6:]}_connect_{i}_{j}_{rec_type}')
#                 cmd.group(f'Chain_{curr_chain[6:]}',f'{curr_chain[6:]}_connect_{i}_{j}_{rec_type}')
#     curr_chain = sheet_chains[-1]
#     next_chain = sheet_chains[0]
#     if curr_chain in tri_coords_dict and next_chain in tri_coords_dict:
#         curr_chain_tris = tri_coords_dict[curr_chain]
#         next_chain_tris = tri_coords_dict[next_chain]
#         for j in range(min(len(curr_chain_tris), len(next_chain_tris))):  
#             connect_coords = [curr_chain_tris[j][2], curr_chain_tris[j][1], next_chain_tris[-j-1][0]]
#             connect_tri_obj = create_triangle_object(connect_coords)
#             cmd.load_cgo(connect_tri_obj, f'{curr_chain[6:]}_connect_{len(sheet_chains)}_{j}_{rec_type}')
#             cmd.group(f'Chain_{curr_chain[6:]}', f'{curr_chain[6:]}_connect_{len(sheet_chains)}_{j}_{rec_type}')
#     return None

# Function to create triangle object
def create_triangle_object(coords):
    bottom_right, bottom_left, top_left = coords

    #Too draw triangles have we defined the following to draw them by the use of two triangles.
    triangle_obj = [
        BEGIN, TRIANGLES,

        # First triangle (bottom left, bottom right, top right)
        COLOR, 1, 1, 1,
        ALPHA, 1.0,
        VERTEX, *bottom_left,
        VERTEX, *bottom_right,
        VERTEX, *top_left,

        END
    ]
    return triangle_obj

# Recursive Function that checks if the first and or last chains in two sheets are in the same sheet and combines them.
def Is_sheet_issolated(sheet_dict, Chain_resi,resi_info, last_length):
    #Implementation of a nearest neighbor search algorithm.    
    closest_chains = {}
    rest_of_Sheets = list(sheet_dict)
    shortest_distance = 10
    for Sheet1 in sheet_dict:
        closest_chain = None
        del rest_of_Sheets[0]
        for Sheet2 in rest_of_Sheets:
            shortest_distance = 5  # VARIABLE
            for resi1 in Chain_resi[sheet_dict[Sheet1][0]][1:-1]:
                for resi2 in Chain_resi[sheet_dict[Sheet2][0]][1:-1]:
                    distance = np.sqrt(np.sum((np.array(resi_info[resi1][1]) - np.array(resi_info[resi2][1]))**2))
                    if distance < shortest_distance:
                        shortest_distance = distance
                        closest_chain = sheet_dict[Sheet2][0]
                        closest_chains[sheet_dict[Sheet1][0]] = [closest_chain, shortest_distance]
            for resi1 in Chain_resi[sheet_dict[Sheet1][0]][1:-1]:
                for resi2 in Chain_resi[sheet_dict[Sheet2][-1]][1:-1]:
                    distance = np.sqrt(np.sum((np.array(resi_info[resi1][1]) - np.array(resi_info[resi2][1]))**2))
                    if distance < shortest_distance:
                        shortest_distance = distance
                        closest_chain = sheet_dict[Sheet2][-1]
                        closest_chains[sheet_dict[Sheet1][0]] = [closest_chain, shortest_distance]
            for resi1 in Chain_resi[sheet_dict[Sheet1][-1]][1:-1]:
                for resi2 in Chain_resi[sheet_dict[Sheet2][0]][1:-1]:
                    distance = np.sqrt(np.sum((np.array(resi_info[resi1][1]) - np.array(resi_info[resi2][1]))**2))
                    if distance < shortest_distance:
                        shortest_distance = distance
                        closest_chain = sheet_dict[Sheet2][0]
                        closest_chains[sheet_dict[Sheet1][-1]] = [closest_chain, shortest_distance]
            for resi1 in Chain_resi[sheet_dict[Sheet1][-1]][1:-1]:
                for resi2 in Chain_resi[sheet_dict[Sheet2][-1]][1:-1]:
                    distance = np.sqrt(np.sum((np.array(resi_info[resi1][1]) - np.array(resi_info[resi2][1]))**2))
                    if distance < shortest_distance:
                        shortest_distance = distance
                        closest_chain = sheet_dict[Sheet2][-1]
                        closest_chains[sheet_dict[Sheet1][-1]] = [closest_chain, shortest_distance]
    remove_biggest_distance = []
    for chains in closest_chains:
        remove_biggest_distance.append([chains] + closest_chains[chains])
    remove_biggest_distance = remove_duplicates(remove_biggest_distance)
    closest_chains = {}
    for sublist in remove_biggest_distance:
        closest_chains[sublist[0]] = sublist[1]
    
    # Parse the closest chain information and combine sheets that are flanking one another in sheet_dict
    sheets = {}
    representatives = {}
    i = 0
    for chain, closest in closest_chains.items():
        if chain in representatives:
            sheet_number = representatives[chain]
            if closest not in sheets[f"sheet {i}"]:
                sheets[f"sheet {i}"].append(closest)
                if closest < sheet_number:
                    representatives[closest] = sheet_number
        else:
            if closest in representatives:
                sheet_number = representatives[closest]
                if chain not in sheets[f"sheet {i}"]:
                    sheets[f"sheet {i}"].append(chain)
                    representatives[chain] = sheet_number
            else:
                i+=1
                sheet_number = min(chain, closest)
                sheets[f"sheet {i}"] = [chain, closest]
                representatives[chain] = sheet_number
                representatives[closest] = sheet_number
    old_sheets = []
    neighbor_found = []
    for key in list(closest_chains): #2nd loop to correct rare duplicate chain entries
        chain1 = key
        chain2 = closest_chains[key]
        for sheet in sheet_dict:
            if chain1 in sheet_dict[sheet]:
                for sheet2 in sheet_dict:
                    if chain2 in sheet_dict[sheet2]:
                        if chain1 not in neighbor_found:
                            sheet_dict[sheet] = merge_lists(chain1, chain2, sheet_dict[sheet], sheet_dict[sheet2])
                            old_sheets.append(sheet2)
                            neighbor_found.append(chain1)
                            break
    for sheet in old_sheets:
        del sheet_dict[sheet]

    # Fix numbering of sheet dictionary keys
    corrected_dict = {}
    i=0
    for sheet in sheet_dict:
        i+=1
        corrected_dict[f"sheet {i}"] = sheet_dict[sheet]
    sheet_dict = corrected_dict

    #Check if all sheets have been identifed, or another recursive call is neccesary
    if len(sheet_dict) == last_length:
        return sheet_dict
    else:
        last_length = len(sheet_dict)
    return Is_sheet_issolated(sheet_dict, Chain_resi, resi_info, last_length)

# Function for fixing duplicate entries in lists
def remove_duplicates(lst):
    chain_dict = {}
    output = []
    lst.sort(key=lambda x: x[2])
    for chain1, chain2, val in lst:
        if chain1 not in chain_dict and chain2 not in chain_dict:
            chain_dict[chain1] = val
            chain_dict[chain2] = val
            output.append([chain1, chain2, val])
    return output

# Function that removes dublicates when mearging list in dictionaries that share entries that are to not be repeated
def merge_and_remove_duplicates(list1, list2):
    combined = list1 + list2
    seen = set()
    result = []
    for item in combined:
        if item not in seen:
            result.append(item)
            seen.add(item)
    return result

# Function that mearges lists in dictionaries
def merge_lists(chain1, chain2, list1, list2):
    if chain1 == list1[0]:
        if chain2 == list2[0]:
            result = list(reversed(list1)) + list2
        elif chain2 == list2[-1]:
            result = list2 + list1
    elif chain1 == list1[-1]:
        if chain2 == list2[0]:
            result = list1 + list2
        elif chain2 == list2[-1]:
            result = list1 + list(reversed(list2))
    else:
        return list1
    return result

def color_residues(object_name, chain_id, resi_list, relevance):
    # Validate inputs
    if  not isinstance(chain_id, str) or not isinstance(resi_list, list) or not isinstance(relevance, str):
        raise ValueError(f"Invalid input types. Expected (str, str, list, str), recived ({type(object_name),type(chain_id),type(resi_list),type(relevance)})")

    # Determine the color based on the relevance value
    if relevance == "relevant":
        color = "green"
    elif relevance == "irrelevant":
        color = "red" 
    else:
        raise ValueError(f"Unexpected relevance value: {relevance}")
    
    # Use the PyMOL command interface to select and color the residues.
    if object_name != None:
        cmd.color(color, f"{object_name}//{chain_id}/{resi_list[0]}-{resi_list[-1]}/CA")
        stored.green_info = [] #Initiating verification of no miss coloring.
        cmd.select(f'color green')
        cmd.iterate_state(-1, f'(sele)', 'stored.green_info.append([ss,resi])')
        for info in stored.green_info:
            if 'S' not in info:
                cmd.color('white', f"{object_name}//{chain_id}/{info[1]}/CA")
    else:
        loaded_objects = cmd.get_object_list()
        for objects in loaded_objects:
            cmd.color(color, f"{objects}//{chain_id}/{resi_list[0]}-{resi_list[-1]}/CA")
            stored.green_info = [] #Initiating verification of no miss coloring.
            cmd.select(f'color green')
            cmd.iterate_state(-1, f'(sele)', 'stored.green_info.append([ss,resi])')
            for info in stored.green_info:
                if 'S' not in info:
                    cmd.color('white', f"{objects}//{chain_id}/{info[1]}/CA")
    return None

# Function that colors identified sheets for differentiation.
def color_sheets(object_name, chain_id, resi_list, sheet_id):
    sheet_id = int(sheet_id)

    # Validate inputs
    if not isinstance(chain_id, str) or not isinstance(resi_list, list) or not isinstance(sheet_id, int):
        raise ValueError(f"Invalid input types. Expected (str, str, list, int), recived ({type(object_name),type(chain_id),type(resi_list),type(sheet_id)})")


    # To insure unique coloring we initialize a valuable that contains every color, made manually to aoivde unessesary computations:
    pymol_colors = [
    "gray90","gray80","gray70","gray60","gray50","gray40","gray30",
    "wheat","bluewhite","orange","tv_orange","brightorange","lightorange","olive","deepolive",
    "cyan","palecyan","aquamarine","greencyan","teal","deepteal","lightteal",
    "magenta","lightmagenta","hotpink","pink","lightpink","dirtyviolet","violet","violetpurple","purple","deeppurple",
    "yellow","tv_yellow","paleyellow","yelloworange","limon","sand","blue","tv_blue","marine","slate","lightblue","skyblue","purpleblue","deepblue","density",
    "green","tv_green","chartreuse","splitpea","smudge","palegreen","limegreen","lime","forest",
    "red","tv_red","raspberry","darksalmon","salmon","deepsalmon","warmpink","firebrick","ruby","chocolate","brown"
    ]

    # Select a color from pymol_colors.
    color = pymol_colors[sheet_id*10 % len(pymol_colors)]
    cmd.color(color, f"{object_name}//{resi_list[0][-1]}/{resi_list[0][:-1]}-{resi_list[-1][:-1]}/CA")
    cmd.select(chain_id[6:]+color, f"{object_name}//{resi_list[0][-1]}/{resi_list[0][:-1]}-{resi_list[-1][:-1]}/CA")
    return None

def create_fake_residue(prev_residue, next_residue):
    fake_residue_number = prev_residue[0] + 1
    fake_residue_ss = 'S'
    prev_residue_coords = np.array(prev_residue[2], dtype=float)
    next_residue_coords = np.array(next_residue[2], dtype=float)
    fake_residue_coords = (prev_residue_coords + next_residue_coords) / 2
    fake_residue_coords = [round(coord, 2) for coord in fake_residue_coords]
    fake_residue = [fake_residue_number, fake_residue_ss, fake_residue_coords]
    return fake_residue

# Function to process the residue ID and convert it to a number taking into account any insertion codes.
def process_residue_id(residue_id):
    residue_number, insertion_code = "", ""
    for char in residue_id:
        if char.isdigit():
            residue_number += char
        elif char.isalpha():
            insertion_code += char  
    residue_number = float(residue_number) + letter_to_number(insertion_code)
    return residue_number

# Function to convert a letter to a number based on its position in the alphabet to insure unique naming conventions.
def letter_to_number(letter):
    if letter.isalpha():
        return (ord(letter.upper()) - 64) / 100
    else:
        return 0

#-----------------------------------------------------------------------------------------------------------------------

# Function to draw semi-transparent structures around all sheets in a given PDB ID or loaded structure.
def draw_sheets(object_name=None):
    sheets, Chain_resi, Resi_list, resi_info = find_beta_sheet(object_name)
    # Get the list of chains from all sheets
    all_chains = [chain for chains in sheets.values() for chain in chains]

    # Store the triangles for each sheet
    sheet_triangles = {}

    while all_chains:
        # Iterate over the chains of each sheet in a round-robin fashion
        for sheet_name, chains in sheets.items():
            for chain in chains:
                if chain in all_chains:
                    # Draw the triangles for the chain and get the list of triangles
                    above_outer_coords, below_outer_coords = draw_chain_triangles(chain, Chain_resi[chain], len(min((Chain_resi[chain] for chain in chains), key=len)), resi_info, chains)

                    # Store the triangles in the dictionary
                    if sheet_name not in sheet_triangles:
                        sheet_triangles[sheet_name] = {"above": {}, "below": {}}
                    sheet_triangles[sheet_name]["above"].update(above_outer_coords)
                    sheet_triangles[sheet_name]["below"].update(below_outer_coords)

                    # Remove the chain from all_chains
                    all_chains.remove(chain)

    # Connect the triangles for each sheet
    # for sheet_name, triangles in sheet_triangles.items():
    #     connect_chain_triangles(triangles["above"], sheets[sheet_name],"above")
    #     connect_chain_triangles(triangles["below"], sheets[sheet_name],"below")

    return None

#-----------------------------------------------------------------------------------------------------------------------

# Function to identify every beta-sheet in a given PDB ID or loaded structure.
def find_beta_sheet(object_name=None):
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

#-----------------------------------------------------------------------------------------------------------------------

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

def SPHERE(object_name=None):
    Resi_list, Chain_resi, resi_info = Identify_SS(object_name)

    i=0
    for resi in Resi_list:
        coords = resi_info[resi][1]
        i+=1
        red_sphere = [cgo.COLOR, 1, 0, 0, cgo.SPHERE, coords[0], coords[1], coords[2], 1]
        cmd.load_cgo(red_sphere, f"resi_{i}")
        cmd.group('resi_',f' resi_{i}')
    return

#Add functions to PyMOL command line
cmd.extend('Identify_SS', Identify_SS)
cmd.extend('find_beta_sheet', find_beta_sheet)
cmd.extend('draw_sheets', draw_sheets)
cmd.extend('SPHERE', SPHERE)