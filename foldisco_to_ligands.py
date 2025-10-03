import os
import pandas as pd
import biotite.structure.io as strucio
import biotite.structure as struc
import biotite.database.rcsb as rcsb
import numpy as np

def folddisco_data_to_csv(path):
    # Open text file and iterate over lines
    with open(path, "r") as f:
        lines = f.readlines()
    # Extract the relevant data
    data = {"name":[],"n":[],"Idf":[],"RMSD":[],"residues":[]}
    for line in lines:
        lst = line.strip().split()
        data["name"].append(lst[0])
        data["n"].append(lst[1])
        data["Idf"].append(lst[2])
        data["RMSD"].append(lst[3])
        data["residues"].append(lst[4])
    # Create a DataFrame and save as CSV
    df = pd.DataFrame(data)
    df.to_csv("Structural_Biology/Data/androgen_ligands_results.csv",index=False)

def Closest_Ligand_to_reisudes(pdb_id,residues):
    # pdb_id = "/opt/mmseqs-web/pdb100/2ylq.ent" cleaning it now
    pdb_id =  pdb_id.split("/")[-1].split(".")[0]

    # load strucutre from rcsb with pdb_id
    file_path = rcsb.fetch(pdb_id, "pdb","Structural_Biology/Data/temp_dir")
    structure = strucio.load_structure(file_path)

    # Prepare binding domain residue info
    binding_domain_residues = np.array(residues.split(","))

    # Split into chain and residue number
    binding_chains = np.array([r[0] for r in binding_domain_residues])
    binding_ids = np.array([int(r[1:]) for r in binding_domain_residues])

    # Corelated residues inside whole structure
    mask = np.isin(structure.chain_id, binding_chains) & np.isin(structure.res_id, binding_ids)
    binding_domain_atoms = structure[mask]
    hetatms = structure[structure.hetero]     

    ligands_lst = []

    # Find Closest Ligand
    for ligand in np.unique(hetatms.res_name):
        if ligand == "HOH":
            continue
        print(f"Checking ligand: {ligand}")
        ligand_mask = hetatms.res_name == ligand
        ligand_atoms = hetatms[ligand_mask]
        for atom in ligand_atoms:
            dist = np.sqrt(np.sum((binding_domain_atoms.coord - atom.coord) ** 2, axis=1))
            if dist.min() < 3:
                ligands_lst.append(ligand)
                break

    print(f"Closest ligands {ligands_lst}")
    return ligands_lst

def batch_closest_ligand_to_reisudes():
    # Read the csv file
    df = pd.read_csv("Structural_Biology/Data/androgen_ligands_results.csv")
    df = df[df.Idf> 30]
    df = df[df.RMSD < 10]
    for index, row in df.iterrows():
        pdb_id = row['name'].split("/")[-1].split(".")[0]
        residues = row['residues'].replace(",_,",",").replace("_,","").replace(",_","")
        print(f"Processing {pdb_id} with residues {residues}")
        try:
            ligand = Closest_Ligand_to_reisudes(pdb_id,residues)
        except Exception as e:
            print(f"Error processing {pdb_id}: {e}")
            ligand = "Error"
            dist = "Error"

        df.at[index, 'name'] = pdb_id
        df.at[index, 'closest_ligands'] = ligand

    df = df[['name','closest_ligands','Idf','RMSD']].sort_values(by=['Idf','RMSD'], ascending=[False,True])
    df.to_csv("Structural_Biology/Data/androgen_ligands_results_with_ligands.csv",index=False)

def get_oulier_ligand_helper(ligand,ligand_set):
    ligand = ligand.replace("[", "").replace("]", "").replace("'", "")
    if " " in ligand:
        for l in ligand.split(" "):
            ligand_set.add(l)
    else:
        ligand_set.add(ligand)

def Get_outlier_ligands():
    df = pd.read_csv("Structural_Biology/Data/androgen_ligands_clean.csv")
    # Outlier ligands are those that are not in the androgen receptor binding domain
    set_androgen_ligands = df[df['has_p10275'] == 1]['closest_ligands'].unique()
    df_outlier = df[df['has_p10275'] == 0 & ~df["closest_ligands"].isin(set_androgen_ligands)].sort_values(by=['Idf','RMSD'], ascending=[False,True])
    # save outliere df
    df_outlier.to_csv("Structural_Biology/Data/outlier_ligands.csv",index=False)
    print("Saved outlier_ligands.csv")
    return None

def has_p10275(pdb_path):
    with open(pdb_path) as f:
        text = f.read()
        if "P10275" in text or "ANDROGEN RECEPTOR" in text:
            return 1
        else:
            return 0

def list_p10275_in_dir(dir_path,csv_path):
    # Open the csv file
    df = pd.read_csv(csv_path)
    # Create a new column 'has_p10275' and set it to 0
    df['has_p10275'] = 0
    
    for file_name in os.listdir(dir_path):
        if file_name.endswith(".pdb"):
            file_path = os.path.join(dir_path, file_name)
            complex_name = file_name.split(".")[0].split("/")[-1]
            if has_p10275(file_path):
                df.loc[df['name'] == complex_name, 'has_p10275'] = 1
            else:
                df.loc[df['name'] == complex_name, 'has_p10275'] = 0
    save_path = csv_path.replace(".csv","_with_p10275.csv")
    df.to_csv(save_path,index=False)
    print(f"Saved updated CSV to {save_path}")

def Clean_df():
    import pandas as pd
    import ast
    import re

    df = pd.read_csv("Structural_Biology/Data/androgen_ligands_results_with_ligands_with_p10275.csv")

    def parse_ligands(x):
        if pd.isna(x):
            return []
        s = str(x).strip()
        if s == "":
            return []
        # Try to parse list-like strings: "['GOL', 'TES']"
        try:
            val = ast.literal_eval(s)
            if isinstance(val, list):
                return [str(t).strip().strip(",") for t in val if str(t).strip().strip(",")]
        except Exception:
            pass
        # Otherwise split on commas/whitespace (handles "GOL TES", "GOL, TES", "GOL   TES")
        parts = re.split(r"[,\s]+", s)
        return [p for p in parts if p]

    # 1) Normalize each cell to a list of ligands
    df["closest_ligands_list"] = df["closest_ligands"].map(parse_ligands)

    # 2) Explode to one row per ligand
    df = df.explode("closest_ligands_list", ignore_index=True)

    # 3) Put back into the column name you want and drop helper
    df["closest_ligands"] = df["closest_ligands_list"].fillna("")
    df = df.drop(columns=["closest_ligands_list"])

    # (Optional) Drop empty-ligand rows if you don't want them
    # df = df[df["closest_ligands"] != ""]

    df.to_csv("Structural_Biology/Data/androgen_ligands_clean.csv", index=False)

df = pd.read_csv("Structural_Biology/Data/outlier_ligands.csv")["closest_ligands"].unique()
print(df)

def Take_out_ligand(pdb_path,ligand_name,save_path):
    # Load the structure
    structure = strucio.load_structure(pdb_path)

    # Create a mask to filter out the specified ligand
    mask = (structure.res_name == ligand_name)

    # Apply the mask to get the new structure without the specified ligand
    new_structure = structure[mask]

    # Save the new structure to a file
    strucio.save_structure(save_path, new_structure)
    print(f"Saved modified structure without {ligand_name} to {save_path}")


def Get_protien(pdb_path,save_path):
    # Load the structure
    structure = strucio.load_structure(pdb_path)

    # Create a mask to filter out the protein (keep only heteroatoms)
    mask = structure.hetero

    # Apply the mask to get the new structure without the protein
    new_structure = structure[~mask]

    # Save the new structure to a file
    strucio.save_structure(save_path, new_structure)
    print(f"Saved modified structure without protein to {save_path}")


Take_out_ligand("Structural_Biology/Data/1E3G.pdb","R18","Structural_Biology/Data/1E3G_R18.pdb")