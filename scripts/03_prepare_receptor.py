import shutil
import subprocess
from pathlib import Path

import yaml
from Bio.PDB import PDBParser, PDBIO, Select

ROOT = Path(__file__).resolve().parent.parent

with (ROOT / "config/config.yaml").open() as file:
    config = yaml.safe_load(file)

def project_path(value):
    return ROOT / value

INPUT = project_path(config["structure"]["raw_file"])
OUTPUT = project_path(config["receptor"]["pdb"])
BOX_REFERENCE = project_path(config["receptor"]["box_reference"])

CHAIN_ID = config["receptor"]["chain"]
BOX_PADDING = float(config["receptor"]["box_padding"])
ALTLOC = config["receptor"]["alternate_location"]

RECEPTOR_PDBQT = project_path(config["receptor"]["pdbqt"])
RECEPTOR_JSON = project_path(config["receptor"]["json"])
BOX_FILE = project_path(config["receptor"]["box_file"])

if not INPUT.is_file():
    raise FileNotFoundError(f"Structure missing: {INPUT}")

if not BOX_REFERENCE.is_file():
    raise FileNotFoundError(f"Reference ligand missing: {BOX_REFERENCE}")

OUTPUT.parent.mkdir(parents=True, exist_ok=True)

class ProteinSelect(Select):
    def accept_chain(self, chain):
        return chain.id == CHAIN_ID

    def accept_residue(self, residue):
        return residue.id[0] == " "

print("Extracting protein from structure...")

parser = PDBParser(QUIET=True)
structure = parser.get_structure("EGFR", str(INPUT))

io = PDBIO()
io.set_structure(structure)
io.save(str(OUTPUT), ProteinSelect())

print("Protein extraction completed.")
print("Output:", OUTPUT.relative_to(ROOT))

meeko = shutil.which("mk_prepare_receptor.py")

if meeko is None:
    raise RuntimeError("Meeko not found. Activate the Meeko environment.")

prefix = OUTPUT.with_suffix("")

command = [
    meeko,
    "--read_pdb", str(OUTPUT),
    "-o", str(prefix),
    "-p", "-j", "-v",
    "--box_enveloping", str(BOX_REFERENCE),
    "--padding", str(BOX_PADDING),
    "--default_altloc", ALTLOC,
]

print("\nPreparing receptor using Meeko...")
print("Alternate location:", ALTLOC)
print("Box padding:", BOX_PADDING)

result = subprocess.run(
    command,
    capture_output=True,
    text=True,
)

print(result.stdout)

if result.stderr:
    print(result.stderr)

if result.returncode != 0:
    raise RuntimeError("Meeko receptor preparation failed.")

expected_files = [
    RECEPTOR_PDBQT,
    RECEPTOR_JSON,
    BOX_FILE,
    OUTPUT.parent / "egfr_receptor.box.pdb",
]

for file in expected_files:
    if not file.is_file():
        raise FileNotFoundError(f"Missing output: {file}")

print("\nReceptor preparation completed successfully.")

for file in expected_files:
    print("Generated:", file.relative_to(ROOT))
