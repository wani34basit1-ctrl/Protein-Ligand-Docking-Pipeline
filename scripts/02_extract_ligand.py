from pathlib import Path

import yaml
from Bio.PDB import PDBParser, PDBIO, Select

ROOT = Path(__file__).resolve().parent.parent
CONFIG_FILE = ROOT / "config/config.yaml"

with CONFIG_FILE.open("r", encoding="utf-8") as file:
    config = yaml.safe_load(file)

INPUT = ROOT / config["structure"]["raw_file"]
LIGAND_NAME = config["ligand"]["name"]
CHAIN_ID = config["ligand"]["chain"]

OUTPUT = ROOT / "data/processed/erlotinib_reference.pdb"

OUTPUT.parent.mkdir(parents=True, exist_ok=True)

class LigandSelect(Select):

    def accept_residue(self, residue):
        return (
            residue.resname == LIGAND_NAME
            and residue.get_parent().id == CHAIN_ID
        )

parser = PDBParser(QUIET=True)
structure = parser.get_structure(
    config["structure"]["pdb_id"],
    str(INPUT)
)

ligand = [
    residue
    for residue in structure.get_residues()
    if residue.resname == LIGAND_NAME
    and residue.get_parent().id == CHAIN_ID
]

if len(ligand) != 1:
    raise ValueError(
        f"Expected exactly one {LIGAND_NAME} ligand "
        f"in chain {CHAIN_ID}, found {len(ligand)}."
    )

print("Ligand:", ligand[0].resname)
print("Chain:", ligand[0].get_parent().id)
print("Atoms:", len(list(ligand[0].get_atoms())))

io = PDBIO()
io.set_structure(structure)
io.save(str(OUTPUT), LigandSelect())

if not OUTPUT.is_file():
    raise FileNotFoundError("Ligand extraction failed.")

print("Extracted ligand:", OUTPUT.relative_to(ROOT))
