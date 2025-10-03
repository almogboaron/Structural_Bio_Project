import biotite.structure as struc
import numpy as np
import biotite.structure.io as strucio
from sklearn.cluster import DBSCAN

#Correct the reisude numbering in the pdb files before running this script
refrence = "Structural_Biology/Data/1E3G.pdb"
ref_atom_array = strucio.load_structure(refrence)
ref_atom_array=ref_atom_array[~ref_atom_array.hetero]

# Load the structure and extract the interface residues
paths=["Structural_Biology/Data/f213c5_interface_protein.pdb","Structural_Biology/Data/f213c5_interface_ion.pdb","Structural_Biology/Data/f213c5_interface_ligand.pdb","Structural_Biology/Data/f213c5_interface_lipid.pdb"]
for path in paths:
    name = path.split("/")[-1]
    atom_array = strucio.load_structure(path,extra_fields=["b_factor"])
    #Fix Residue numbering
    atom_array.res_id=ref_atom_array.res_id

    # Thereshold for probability to be a an interface residue
    atom_array_interface = atom_array[atom_array.b_factor > 0.9]
    if len(atom_array_interface) == 0:
        print(name, "No interface residues found")
        continue
    # Make input for foldisco
    ator_array_res_id = atom_array_interface.res_id.astype(str)
    atom_array_res_names = np.char.add(atom_array_interface.chain_id,ator_array_res_id)
    atom_array_interface_res = np.unique(atom_array_res_names)
    print(name, ",".join(atom_array_interface_res))

    # Save in results csv
    with open("Structural_Biology/Data/binding_domain_results.csv", "a") as f:
        f.write(f"{name},{','.join(atom_array_interface_res)}\n")
    
    ### Cluster the points into arbitrary binding domains
    # coords = atom_array_interface.coord
    # clustering = DBSCAN(eps=3.7, min_samples=2).fit(coords)
    # labels = clustering.labels_
    
    # print(set(labels))

    # # Annotate the original atom array with binding domain labels
    # atom_array.add_annotation("binding_domain", np.int32)
    # atom_array.binding_domain = -1  # Default label for non-interface residues
    # atom_array.binding_domain[atom_array.b_factor > 0.4] = labels

    # # Annonate also the interface atom array for saving
    # atom_array_interface.add_annotation("binding_domain", np.int32)
    # atom_array_interface.binding_domain = labels

    # # Save full pdb with binding domain annotation
    # strucio.save_structure(f"Structural_Biology/Data/Labled_domains/{name.split('.')[0]+'_full_binding_domain.pdb'}", atom_array)

    # # save pdb with binding domain annotation
    # strucio.save_structure(f"Structural_Biology/Data/Labled_domains/{name.split('.')[0]+'_binding_domain.pdb'}", atom_array_interface)
    
    # n_clusters = len(set(labels)) - (1 if -1 in labels else 0)
    # print(f"Number of binding domains: {n_clusters}")
