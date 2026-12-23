import shutil
import subprocess
from pathlib import Path

import yaml
from rdkit import Chem
from rdkit.Chem import AllChem, rdMolDescriptors


# --------------------------------------------------
# 1. LOAD CONFIGURATION
# --------------------------------------------------

ROOT = Path(__file__).resolve().parent.parent
CONFIG_FILE = ROOT / "config/config.yaml"

with CONFIG_FILE.open("r", encoding="utf-8") as file:
    config = yaml.safe_load(file)


def project_path(value):
    return ROOT / value


# --------------------------------------------------
# 2. READ CONFIGURATION
# --------------------------------------------------

INPUT_PDB = project_path(config["structure"]["raw_file"])

REFERENCE_SDF = project_path(
    config["ligand"]["reference_sdf"]
)

HYDROGEN_SDF = project_path(
    config["ligand"]["hydrogenated_sdf"]
)

OUTPUT_PDBQT = project_path(
    config["ligand"]["pdbqt"]
)

LIGAND_NAME = config["ligand"]["name"]
CHAIN_ID = config["ligand"]["chain"]
SMILES = config["ligand"]["smiles"]


# --------------------------------------------------
# 3. VALIDATE INPUTS AND CREATE DIRECTORIES
# --------------------------------------------------

if not INPUT_PDB.is_file():
    raise FileNotFoundError(f"Missing input: {INPUT_PDB}")

for path in [REFERENCE_SDF, HYDROGEN_SDF, OUTPUT_PDBQT]:
    path.parent.mkdir(parents=True, exist_ok=True)


# --------------------------------------------------
# 4. CONSTRUCT CHEMICAL TEMPLATE
# --------------------------------------------------

template = Chem.MolFromSmiles(SMILES)

if template is None:
    raise ValueError("Could not construct ligand template from SMILES.")

expected_formula = rdMolDescriptors.CalcMolFormula(template)
expected_heavy_atoms = template.GetNumHeavyAtoms()

print("Configured ligand:", LIGAND_NAME)
print("Expected formula:", expected_formula)
print("Expected heavy atoms:", expected_heavy_atoms)


# --------------------------------------------------
# 5. READ ORIGINAL PDB
# --------------------------------------------------

print("\nReading original PDB structure...")

source = Chem.MolFromPDBFile(
    str(INPUT_PDB),
    sanitize=False,
    removeHs=False,
    proximityBonding=False
)

if source is None:
    raise ValueError("RDKit could not parse the PDB structure.")

if source.GetNumConformers() == 0:
    raise ValueError("Original PDB contains no coordinate conformer.")

source_conf = source.GetConformer()


# --------------------------------------------------
# 6. IDENTIFY LIGAND ATOMS
# --------------------------------------------------

ligand_indices = []

for atom in source.GetAtoms():
    info = atom.GetPDBResidueInfo()

    if info is None:
        continue

    if (
        info.GetResidueName().strip() == LIGAND_NAME
        and info.GetChainId().strip() == CHAIN_ID
    ):
        ligand_indices.append(atom.GetIdx())

if len(ligand_indices) != expected_heavy_atoms:
    raise ValueError(
        f"Expected {expected_heavy_atoms} ligand atoms, "
        f"found {len(ligand_indices)}."
    )

print("Ligand atoms identified:", len(ligand_indices))

atom_map = {
    old_index: new_index
    for new_index, old_index in enumerate(ligand_indices)
}


# --------------------------------------------------
# 7. RECONSTRUCT LIGAND WITH CRYSTAL COORDINATES
# --------------------------------------------------

editable = Chem.RWMol()

for old_index in ligand_indices:
    editable.AddAtom(source.GetAtomWithIdx(old_index))

for bond in source.GetBonds():
    begin = bond.GetBeginAtomIdx()
    end = bond.GetEndAtomIdx()

    if begin in atom_map and end in atom_map:
        editable.AddBond(
            atom_map[begin],
            atom_map[end],
            bond.GetBondType()
        )

ligand = editable.GetMol()

conformer = Chem.Conformer(len(ligand_indices))

for old_index, new_index in atom_map.items():
    position = source_conf.GetAtomPosition(old_index)
    conformer.SetAtomPosition(new_index, position)

ligand.AddConformer(conformer, assignId=True)

print("Ligand bonds recovered:", ligand.GetNumBonds())


# --------------------------------------------------
# 8. RESTORE BOND ORDERS
# --------------------------------------------------

print("\nRestoring chemical bond orders...")

ligand = AllChem.AssignBondOrdersFromTemplate(
    template,
    ligand
)

Chem.SanitizeMol(ligand)

formula = rdMolDescriptors.CalcMolFormula(ligand)

if ligand.GetNumHeavyAtoms() != expected_heavy_atoms:
    raise ValueError("Unexpected ligand heavy atom count.")

if formula != expected_formula:
    raise ValueError(
        f"Formula mismatch: expected {expected_formula}, found {formula}"
    )

Chem.MolToMolFile(ligand, str(REFERENCE_SDF))

print("Chemical structure validated.")
print("Formula:", formula)
print("Heavy atoms:", ligand.GetNumHeavyAtoms())
print("Reference SDF:", REFERENCE_SDF.relative_to(ROOT))


# --------------------------------------------------
# 9. ADD HYDROGENS
# --------------------------------------------------

print("\nAdding hydrogen atoms...")

ligand_with_h = Chem.AddHs(
    ligand,
    addCoords=True
)

Chem.MolToMolFile(
    ligand_with_h,
    str(HYDROGEN_SDF)
)

print("Total atoms after hydrogen addition:", ligand_with_h.GetNumAtoms())


# --------------------------------------------------
# 10. PREPARE PDBQT USING MEEKO
# --------------------------------------------------

meeko = shutil.which("mk_prepare_ligand.py")

if meeko is None:
    raise RuntimeError(
        "mk_prepare_ligand.py not found. Activate the Meeko environment."
    )

command = [
    meeko,
    "-i", str(HYDROGEN_SDF),
    "-o", str(OUTPUT_PDBQT),
    "--add_index_map"
]

print("\nMeeko executable:", meeko)
print("Running Meeko ligand preparation...")

subprocess.run(command, check=True)

if not OUTPUT_PDBQT.is_file() or OUTPUT_PDBQT.stat().st_size == 0:
    raise FileNotFoundError("Ligand PDBQT was not generated correctly.")


# --------------------------------------------------
# 11. FINAL VALIDATION
# --------------------------------------------------

print("\nLigand preparation completed successfully.")
print("Reference SDF:", REFERENCE_SDF.relative_to(ROOT))
print("Hydrogenated SDF:", HYDROGEN_SDF.relative_to(ROOT))
print("Ligand PDBQT:", OUTPUT_PDBQT.relative_to(ROOT))
