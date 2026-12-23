import requests
import yaml

from pathlib import Path
from Bio.PDB import PDBParser

ROOT = Path(__file__).resolve().parent.parent
CONFIG_FILE = ROOT / "config/config.yaml"

with CONFIG_FILE.open("r", encoding="utf-8") as file:
    config = yaml.safe_load(file)

PDB_ID = config["structure"]["pdb_id"]
URL = config["structure"]["source_url"]
OUTPUT = ROOT / config["structure"]["raw_file"]

OUTPUT.parent.mkdir(parents=True, exist_ok=True)

print(f"Downloading structure {PDB_ID}...")
print("Source:", URL)

response = requests.get(URL, timeout=30)
response.raise_for_status()

if not response.text.startswith("HEADER") and "ATOM" not in response.text:
    raise ValueError("Downloaded file does not appear to be a valid PDB structure.")

OUTPUT.write_text(response.text, encoding="utf-8")

print(f"Downloaded to: {OUTPUT.relative_to(ROOT)}")

parser = PDBParser(QUIET=True)
structure = parser.get_structure(PDB_ID, str(OUTPUT))

models = list(structure.get_models())
chains = list(structure.get_chains())
residues = list(structure.get_residues())

print("\nStructure validation")
print("-------------------")
print(f"PDB ID: {PDB_ID}")
print(f"Models: {len(models)}")
print(f"Chains: {len(chains)}")
print(f"Residues: {len(residues)}")

ligands = [
    residue for residue in residues
    if residue.id[0] != " " and residue.resname != "HOH"
]

print("\nNon-standard residues:")

for ligand in ligands:
    print(
        f"Residue: {ligand.resname}, "
        f"Chain: {ligand.get_parent().id}, "
        f"Residue number: {ligand.id[1]}, "
        f"Atoms: {len(list(ligand.get_atoms()))}"
    )

print("\nStructure downloaded and parsed successfully.")
