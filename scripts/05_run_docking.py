import shutil
import subprocess
from pathlib import Path

import yaml


# --------------------------------------------------
# 1. LOAD PROJECT CONFIGURATION
# --------------------------------------------------

ROOT = Path(__file__).resolve().parent.parent
CONFIG_FILE = ROOT / "config/config.yaml"

with CONFIG_FILE.open("r", encoding="utf-8") as file:
    config = yaml.safe_load(file)

print("Configuration loaded successfully.")

# Resolve project-relative paths
def project_path(value):
    return ROOT / value


# --------------------------------------------------
# 2. READ CONFIGURATION
# --------------------------------------------------

RECEPTOR = project_path(config["receptor"]["pdbqt"])
LIGAND = project_path(config["ligand"]["pdbqt"])
BOX_FILE = project_path(config["receptor"]["box_file"])

DOCKING_OUTPUT = project_path(config["outputs"]["docking_pdbqt"])
SDF_OUTPUT = project_path(config["outputs"]["docking_sdf"])
LOG_FILE = project_path(config["outputs"]["docking_log"])

EXHAUSTIVENESS = int(config["docking"]["exhaustiveness"])
NUM_MODES = int(config["docking"]["num_modes"])
ENERGY_RANGE = int(config["docking"]["energy_range"])
SEED = int(config["docking"]["seed"])
SCORING_FUNCTION = config["docking"]["scoring_function"]


# --------------------------------------------------
# 3. VALIDATE INPUT FILES
# --------------------------------------------------

for file in [RECEPTOR, LIGAND, BOX_FILE]:
    if not file.is_file():
        raise FileNotFoundError(f"Required file missing: {file}")

DOCKING_OUTPUT.parent.mkdir(parents=True, exist_ok=True)
SDF_OUTPUT.parent.mkdir(parents=True, exist_ok=True)
LOG_FILE.parent.mkdir(parents=True, exist_ok=True)


# --------------------------------------------------
# 4. LOCATE EXECUTABLES
# --------------------------------------------------

vina = shutil.which("vina")
meeko_export = shutil.which("mk_export.py")

if vina is None:
    raise RuntimeError("Vina executable not found. Activate vina-env.")

if meeko_export is None:
    raise RuntimeError("mk_export.py not found. Activate the Meeko environment.")

print("Vina executable:", vina)
print("Meeko export executable:", meeko_export)


# --------------------------------------------------
# 5. RUN AUTODOCK VINA
# --------------------------------------------------

command = [
    vina,
    "--receptor", str(RECEPTOR),
    "--ligand", str(LIGAND),
    "--config", str(BOX_FILE),
    "--scoring", SCORING_FUNCTION,
    "--exhaustiveness", str(EXHAUSTIVENESS),
    "--num_modes", str(NUM_MODES),
    "--energy_range", str(ENERGY_RANGE),
    "--seed", str(SEED),
    "--out", str(DOCKING_OUTPUT),
]

print("\nStarting molecular docking...")
print("Scoring function:", SCORING_FUNCTION)
print("Exhaustiveness:", EXHAUSTIVENESS)
print("Number of modes:", NUM_MODES)
print("Energy range:", ENERGY_RANGE)
print("Random seed:", SEED)

with LOG_FILE.open("w", encoding="utf-8") as log:
    process = subprocess.run(
        command,
        stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT,
        text=True,
    )
    log.write(process.stdout)
    print(process.stdout)

if process.returncode != 0:
    raise RuntimeError(f"Vina docking failed. Check {LOG_FILE}")

if not DOCKING_OUTPUT.is_file():
    raise FileNotFoundError("Vina output PDBQT was not generated.")


# --------------------------------------------------
# 6. EXPORT DOCKING POSES TO SDF
# --------------------------------------------------

print("\nExporting docking poses to SDF...")

export_command = [
    meeko_export,
    str(DOCKING_OUTPUT),
    "-s", str(SDF_OUTPUT),
]

subprocess.run(export_command, check=True)

if not SDF_OUTPUT.is_file():
    raise FileNotFoundError("Docked SDF was not generated.")


# --------------------------------------------------
# 7. VALIDATE RESULTS
# --------------------------------------------------

model_count = sum(
    1 for line in DOCKING_OUTPUT.read_text().splitlines()
    if line.startswith("MODEL")
)

sdf_pose_count = sum(
    1 for line in SDF_OUTPUT.read_text().splitlines()
    if line.strip() == "$$$$"
)

if model_count != NUM_MODES:
    raise RuntimeError(
        f"Expected {NUM_MODES} docking models, found {model_count}"
    )

if sdf_pose_count != NUM_MODES:
    raise RuntimeError(
        f"Expected {NUM_MODES} SDF poses, found {sdf_pose_count}"
    )

print("\nDocking completed successfully.")
print("Docking models:", model_count)
print("SDF poses:", sdf_pose_count)
print("Docking output:", DOCKING_OUTPUT.relative_to(ROOT))
print("SDF output:", SDF_OUTPUT.relative_to(ROOT))
print("Docking log:", LOG_FILE.relative_to(ROOT))
