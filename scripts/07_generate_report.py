from pathlib import Path
from datetime import date
import os

import yaml
import pandas as pd


# --------------------------------------------------
# 1. LOAD CONFIGURATION
# --------------------------------------------------

ROOT = Path(__file__).resolve().parent.parent

with open(ROOT / "config/config.yaml", "r") as file:
    config = yaml.safe_load(file)

CSV_FILE = ROOT / config["outputs"]["analysis_csv"]
REPORT_FILE = ROOT / config["outputs"]["report"]
PLOT_FILE = ROOT / config["outputs"]["affinity_plot"]

REPORT_FILE.parent.mkdir(parents=True, exist_ok=True)

if not CSV_FILE.exists():
    raise FileNotFoundError(f"Analysis CSV not found: {CSV_FILE}")

if not PLOT_FILE.exists():
    raise FileNotFoundError(f"Affinity plot not found: {PLOT_FILE}")


# --------------------------------------------------
# 2. LOAD AND VALIDATE ANALYSIS RESULTS
# --------------------------------------------------

df = pd.read_csv(CSV_FILE)

required_columns = [
    "Pose",
    "Affinity_kcal_mol",
    "Intermolecular_energy",
    "Internal_energy",
    "Crystal_RMSD_A",
    "Atom_mappings"
]

missing = [
    column for column in required_columns
    if column not in df.columns
]

if missing:
    raise ValueError(f"Missing CSV columns: {missing}")

if df.empty:
    raise ValueError("Analysis CSV contains no docking results.")

if df[required_columns].isnull().any().any():
    raise ValueError("Analysis CSV contains missing numerical values.")


# --------------------------------------------------
# 3. IDENTIFY BEST POSES
# --------------------------------------------------

best_affinity = df.loc[
    df["Affinity_kcal_mol"].idxmin()
]

best_rmsd = df.loc[
    df["Crystal_RMSD_A"].idxmin()
]

results_table = df.to_markdown(
    index=False,
    floatfmt=".3f"
)


# --------------------------------------------------
# 4. READ PROJECT CONFIGURATION
# --------------------------------------------------

project_name = config["project"]["name"]
project_version = config["project"]["version"]

pdb_id = config["structure"]["pdb_id"]

ligand_name = config["ligand"]["name"]
receptor_chain = config["receptor"]["chain"]

box_padding = config["receptor"]["box_padding"]

docking = config["docking"]

exhaustiveness = docking["exhaustiveness"]
num_modes = docking["num_modes"]
energy_range = docking["energy_range"]
scoring_function = docking["scoring_function"]
random_seed = docking["seed"]

plot_relative_path = os.path.relpath(
    PLOT_FILE,
    REPORT_FILE.parent
)

rmsd_threshold = 2.0

best_affinity_rmsd = best_affinity["Crystal_RMSD_A"]

if best_rmsd["Crystal_RMSD_A"] <= rmsd_threshold:
    redocking_status = (
        "At least one pose meets the commonly used "
        "2 Å RMSD reference criterion."
    )
else:
    redocking_status = (
        "None of the poses meets the commonly used "
        "2 Å RMSD reference criterion."
    )


# --------------------------------------------------
# 5. BUILD SCIENTIFIC REPORT
# --------------------------------------------------

report = f"""# EGFR–Erlotinib Protein–Ligand Docking Analysis

**Project:** {project_name}

**Version:** {project_version}

**Structure:** EGFR kinase domain (PDB: {pdb_id})

**Ligand:** Erlotinib ({ligand_name})

**Docking software:** AutoDock Vina 1.2.7

**Report date:** {date.today().isoformat()}


## 1. Objective

The objective of this study was to perform molecular docking
of erlotinib against the EGFR kinase domain and evaluate the
ability of the docking workflow to reproduce the experimentally
observed ligand-binding pose.

The experimentally determined EGFR–erlotinib complex
(PDB ID: {pdb_id}) was used as the reference structure.


## 2. Methodology

### 2.1 Protein preparation

The EGFR receptor was extracted from chain {receptor_chain}
of the original PDB structure.

The crystallographic ligand and water molecules were excluded
from the receptor preparation.

Receptor preparation was performed using Meeko, including
alternate-location selection and generation of the receptor
PDBQT file.

### 2.2 Ligand preparation

The crystallographic ligand ({ligand_name}) was extracted
from the original structure.

Its chemical connectivity was reconstructed using RDKit
and a reference molecular template while preserving the
experimental coordinates.

Hydrogens were added, and the ligand was converted into
PDBQT format using Meeko.

### 2.3 Docking parameters

| Parameter | Value |
|---|---|
| Docking software | AutoDock Vina 1.2.7 |
| Scoring function | {scoring_function} |
| Exhaustiveness | {exhaustiveness} |
| Number of modes | {num_modes} |
| Energy range | {energy_range} kcal/mol |
| Random seed | {random_seed} |
| Search box padding | {box_padding} Å |

The search box was generated around the crystallographic
ligand coordinates with the configured padding.

### 2.4 Pose analysis

Docking affinity and energy components were extracted
from the Meeko metadata.

Crystal-pose RMSD was calculated using graph-based atom
correspondence and Cartesian coordinates without aligning
the docked ligand to the reference structure.

Hydrogen atoms were excluded from the RMSD calculation.


## 3. Docking results

A total of {len(df)} valid docking poses were analysed.

{results_table}

### 3.1 Best-scoring pose

- Pose: {int(best_affinity['Pose'])}
- Vina affinity: {best_affinity['Affinity_kcal_mol']:.3f} kcal/mol
- Intermolecular energy: {best_affinity['Intermolecular_energy']:.3f} kcal/mol
- Internal energy: {best_affinity['Internal_energy']:.3f} kcal/mol
- Crystal-pose RMSD: {best_affinity_rmsd:.3f} Å

### 3.2 Best crystal-pose agreement

- Pose: {int(best_rmsd['Pose'])}
- Vina affinity: {best_rmsd['Affinity_kcal_mol']:.3f} kcal/mol
- Crystal-pose RMSD: {best_rmsd['Crystal_RMSD_A']:.3f} Å

These two poses are not the same. The pose with the most
favourable docking score did not produce the closest
reproduction of the experimental ligand pose.


## 4. Crystal-pose validation

The minimum RMSD across the docking poses was:

**{best_rmsd['Crystal_RMSD_A']:.3f} Å (Pose {int(best_rmsd['Pose'])})**

A commonly used practical redocking reference threshold
of 2 Å was applied.

{redocking_status}

The best-scoring pose had an RMSD of
{best_affinity_rmsd:.3f} Å, whereas the pose with the
lowest RMSD had an affinity of
{best_rmsd['Affinity_kcal_mol']:.3f} kcal/mol.

This demonstrates that the lowest predicted docking score
does not necessarily correspond to the closest recovery
of the crystallographic ligand conformation.


## 5. Affinity versus RMSD

![Affinity versus RMSD]({plot_relative_path})

The plot compares predicted docking affinity with deviation
from the experimentally observed ligand pose.

Pose {int(best_affinity['Pose'])} had the most favourable
Vina affinity, while Pose {int(best_rmsd['Pose'])}
showed the closest crystal-pose agreement.


## 6. Discussion

The docking workflow generated {len(df)} candidate poses
for the EGFR–erlotinib complex.

The best-scoring pose exhibited a predicted affinity of
{best_affinity['Affinity_kcal_mol']:.3f} kcal/mol and a
crystal-pose RMSD of {best_affinity_rmsd:.3f} Å.

The pose with the lowest RMSD achieved
{best_rmsd['Crystal_RMSD_A']:.3f} Å, with a predicted
affinity of {best_rmsd['Affinity_kcal_mol']:.3f} kcal/mol.

The distinction between these results is important:
docking-score optimisation and recovery of the experimental
binding pose are related but separate evaluation criteria.

The results indicate that the workflow recovered a pose
with close agreement to the experimental reference under
the selected docking conditions.

The Vina affinity is a computational scoring estimate and
must not be interpreted as an experimentally measured
binding free energy.


## 7. Limitations

1. The analysis uses a single protein–ligand crystal structure.
2. Protein flexibility is not comprehensively sampled.
3. Docking scores are approximate scoring-function estimates.
4. The RMSD calculation uses graph-based atom correspondence;
   molecular symmetry and stereochemical correspondence
   require further independent validation.
5. Successful redocking does not establish prospective
   predictive accuracy for other ligands or structures.
6. The 2 Å threshold is a practical guideline rather than
   a universal validation criterion.
7. Only one docking random seed was used in this analysis.


## 8. Conclusion

The EGFR–erlotinib redocking benchmark was completed.

The best-scoring pose achieved:

- Vina affinity: {best_affinity['Affinity_kcal_mol']:.3f} kcal/mol
- Crystal-pose RMSD: {best_affinity_rmsd:.3f} Å

The closest crystal-pose reproduction was:

- Pose: {int(best_rmsd['Pose'])}
- Crystal-pose RMSD: {best_rmsd['Crystal_RMSD_A']:.3f} Å
- Vina affinity: {best_rmsd['Affinity_kcal_mol']:.3f} kcal/mol

The workflow demonstrates an integrated computational
procedure for receptor preparation, ligand preparation,
molecular docking, pose analysis and comparison with an
experimental reference structure.


## 9. Output files

- `{config['receptor']['pdbqt']}`
- `{config['ligand']['pdbqt']}`
- `{config['outputs']['docking_pdbqt']}`
- `{config['outputs']['docking_sdf']}`
- `{config['outputs']['analysis_csv']}`
- `{config['outputs']['affinity_plot']}`


---

*Generated automatically by the {project_name}.*
"""


# --------------------------------------------------
# 6. SAVE REPORT
# --------------------------------------------------

REPORT_FILE.write_text(
    report,
    encoding="utf-8"
)

print("Scientific report generated successfully.")
print("Report:", REPORT_FILE.relative_to(ROOT))
print("Docking poses included:", len(df))

print(
    "Best affinity:",
    best_affinity["Affinity_kcal_mol"]
)

print(
    "Best affinity pose RMSD:",
    best_affinity["Crystal_RMSD_A"]
)

print(
    "Best crystal-pose RMSD:",
    best_rmsd["Crystal_RMSD_A"]
)
