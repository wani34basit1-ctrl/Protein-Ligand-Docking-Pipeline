import json
import math
from pathlib import Path

import yaml
import pandas as pd
import matplotlib.pyplot as plt
from rdkit import Chem


# --------------------------------------------------
# 1. LOAD CONFIGURATION
# --------------------------------------------------

ROOT = Path(__file__).resolve().parent.parent

with open(ROOT / "config/config.yaml", "r") as file:
    config = yaml.safe_load(file)

REFERENCE_FILE = ROOT / config["ligand"]["reference_sdf"]
DOCKED_FILE = ROOT / config["outputs"]["docking_sdf"]

CSV_FILE = ROOT / config["outputs"]["analysis_csv"]
PLOT_FILE = ROOT / config["outputs"]["affinity_plot"]

CSV_FILE.parent.mkdir(parents=True, exist_ok=True)
PLOT_FILE.parent.mkdir(parents=True, exist_ok=True)


# --------------------------------------------------
# 2. LOAD MOLECULES
# --------------------------------------------------

reference = Chem.SDMolSupplier(
    str(REFERENCE_FILE),
    removeHs=True
)[0]

if reference is None:
    raise ValueError("Reference ligand could not be loaded.")

reference = Chem.RemoveHs(reference)
reference_conf = reference.GetConformer()

supplier = Chem.SDMolSupplier(
    str(DOCKED_FILE),
    removeHs=True
)

poses = [mol for mol in supplier if mol is not None]

if not poses:
    raise ValueError("No valid docking poses found.")

print("Reference atoms:", reference.GetNumHeavyAtoms())
print("Docked poses:", len(poses))


# --------------------------------------------------
# 3. CALCULATE RMSD AND EXTRACT SCORES
# --------------------------------------------------

results = []

for pose_number, pose in enumerate(poses, start=1):

    pose = Chem.RemoveHs(pose)
    pose_conf = pose.GetConformer()

    if not pose.HasProp("meeko"):
        raise ValueError(
            f"Meeko metadata missing for pose {pose_number}"
        )

    metadata = json.loads(pose.GetProp("meeko"))

    affinity = metadata["free_energy"]
    intermolecular = metadata["intermolecular_energy"]
    internal = metadata["internal_energy"]

    mappings = pose.GetSubstructMatches(
        reference,
        uniquify=False,
        useChirality=False,
        maxMatches=100000
    )

    if not mappings:
        raise ValueError(
            f"No valid atom mapping for pose {pose_number}"
        )

    best_rmsd = float("inf")

    for mapping in mappings:

        squared_distances = []

        for ref_index, pose_index in enumerate(mapping):

            ref_xyz = reference_conf.GetAtomPosition(ref_index)
            pose_xyz = pose_conf.GetAtomPosition(pose_index)

            distance_squared = (
                (ref_xyz.x - pose_xyz.x) ** 2
                + (ref_xyz.y - pose_xyz.y) ** 2
                + (ref_xyz.z - pose_xyz.z) ** 2
            )

            squared_distances.append(distance_squared)

        rmsd = math.sqrt(
            sum(squared_distances) / len(squared_distances)
        )

        best_rmsd = min(best_rmsd, rmsd)

    results.append({
        "Pose": pose_number,
        "Affinity_kcal_mol": affinity,
        "Intermolecular_energy": intermolecular,
        "Internal_energy": internal,
        "Crystal_RMSD_A": best_rmsd,
        "Atom_mappings": len(mappings)
    })


# --------------------------------------------------
# 4. CREATE RESULTS TABLE
# --------------------------------------------------

df = pd.DataFrame(results)

df = df.sort_values(
    by="Affinity_kcal_mol",
    ascending=True
).reset_index(drop=True)

df.to_csv(CSV_FILE, index=False)

print("\nDOCKING ANALYSIS")
print("=" * 75)
print(df.to_string(index=False, float_format="%.3f"))

best_affinity = df.loc[df["Affinity_kcal_mol"].idxmin()]
best_rmsd = df.loc[df["Crystal_RMSD_A"].idxmin()]

print("\nBEST AFFINITY POSE")
print(best_affinity.to_string())

print("\nBEST CRYSTAL-POSE AGREEMENT")
print(best_rmsd.to_string())


# --------------------------------------------------
# 5. GENERATE AFFINITY VS RMSD PLOT
# --------------------------------------------------

plt.figure(figsize=(9, 6))

plt.scatter(
    df["Affinity_kcal_mol"],
    df["Crystal_RMSD_A"],
    s=100
)

for _, row in df.iterrows():

    plt.annotate(
        f"Pose {int(row['Pose'])}",
        (
            row["Affinity_kcal_mol"],
            row["Crystal_RMSD_A"]
        ),
        xytext=(5, 6),
        textcoords="offset points"
    )

plt.axhline(
    y=2.0,
    linestyle="--",
    label="2 Å reference threshold"
)

plt.xlabel("Vina Affinity (kcal/mol)")
plt.ylabel("Crystal-Pose RMSD (Å)")
plt.title("EGFR–Erlotinib Docking Analysis")

plt.legend()
plt.grid(alpha=0.25)
plt.tight_layout()

plt.savefig(
    PLOT_FILE,
    dpi=300,
    bbox_inches="tight"
)

plt.close()

print("\nAnalysis completed successfully.")
print("CSV:", CSV_FILE.relative_to(ROOT))
print("Plot:", PLOT_FILE.relative_to(ROOT))
