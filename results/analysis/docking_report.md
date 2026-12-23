# EGFR–Erlotinib Protein–Ligand Docking Analysis

**Project:** Protein-Ligand Docking Analysis Pipeline

**Version:** 1.0.0

**Structure:** EGFR kinase domain (PDB: 1M17)

**Ligand:** Erlotinib (AQ4)

**Docking software:** AutoDock Vina 1.2.7

**Report date:** 2026-12-23


## 1. Objective

The objective of this study was to perform molecular docking
of erlotinib against the EGFR kinase domain and evaluate the
ability of the docking workflow to reproduce the experimentally
observed ligand-binding pose.

The experimentally determined EGFR–erlotinib complex
(PDB ID: 1M17) was used as the reference structure.


## 2. Methodology

### 2.1 Protein preparation

The EGFR receptor was extracted from chain A
of the original PDB structure.

The crystallographic ligand and water molecules were excluded
from the receptor preparation.

Receptor preparation was performed using Meeko, including
alternate-location selection and generation of the receptor
PDBQT file.

### 2.2 Ligand preparation

The crystallographic ligand (AQ4) was extracted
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
| Scoring function | vina |
| Exhaustiveness | 16 |
| Number of modes | 9 |
| Energy range | 3 kcal/mol |
| Random seed | 20261222 |
| Search box padding | 5.0 Å |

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

A total of 9 valid docking poses were analysed.

|   Pose |   Affinity_kcal_mol |   Intermolecular_energy |   Internal_energy |   Crystal_RMSD_A |   Atom_mappings |
|-------:|--------------------:|------------------------:|------------------:|-----------------:|----------------:|
|  1.000 |              -6.973 |                 -11.049 |            -1.308 |            5.969 |           1.000 |
|  2.000 |              -6.963 |                 -11.365 |            -0.976 |            1.415 |           1.000 |
|  3.000 |              -6.875 |                 -11.054 |            -1.148 |            7.860 |           1.000 |
|  4.000 |              -6.822 |                 -11.173 |            -0.946 |            8.149 |           1.000 |
|  5.000 |              -6.781 |                 -11.122 |            -0.931 |            4.642 |           1.000 |
|  6.000 |              -6.744 |                 -10.870 |            -1.124 |            3.179 |           1.000 |
|  7.000 |              -6.736 |                 -10.920 |            -1.062 |            8.150 |           1.000 |
|  8.000 |              -6.618 |                 -10.133 |            -1.662 |            8.372 |           1.000 |
|  9.000 |              -6.557 |                 -10.282 |            -1.415 |            8.573 |           1.000 |

### 3.1 Best-scoring pose

- Pose: 1
- Vina affinity: -6.973 kcal/mol
- Intermolecular energy: -11.049 kcal/mol
- Internal energy: -1.308 kcal/mol
- Crystal-pose RMSD: 5.969 Å

### 3.2 Best crystal-pose agreement

- Pose: 2
- Vina affinity: -6.963 kcal/mol
- Crystal-pose RMSD: 1.415 Å

These two poses are not the same. The pose with the most
favourable docking score did not produce the closest
reproduction of the experimental ligand pose.


## 4. Crystal-pose validation

The minimum RMSD across the docking poses was:

**1.415 Å (Pose 2)**

A commonly used practical redocking reference threshold
of 2 Å was applied.

At least one pose meets the commonly used 2 Å RMSD reference criterion.

The best-scoring pose had an RMSD of
5.969 Å, whereas the pose with the
lowest RMSD had an affinity of
-6.963 kcal/mol.

This demonstrates that the lowest predicted docking score
does not necessarily correspond to the closest recovery
of the crystallographic ligand conformation.


## 5. Affinity versus RMSD

![Affinity versus RMSD](../figures/affinity_vs_rmsd.png)

The plot compares predicted docking affinity with deviation
from the experimentally observed ligand pose.

Pose 1 had the most favourable
Vina affinity, while Pose 2
showed the closest crystal-pose agreement.


## 6. Discussion

The docking workflow generated 9 candidate poses
for the EGFR–erlotinib complex.

The best-scoring pose exhibited a predicted affinity of
-6.973 kcal/mol and a
crystal-pose RMSD of 5.969 Å.

The pose with the lowest RMSD achieved
1.415 Å, with a predicted
affinity of -6.963 kcal/mol.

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

- Vina affinity: -6.973 kcal/mol
- Crystal-pose RMSD: 5.969 Å

The closest crystal-pose reproduction was:

- Pose: 2
- Crystal-pose RMSD: 1.415 Å
- Vina affinity: -6.963 kcal/mol

The workflow demonstrates an integrated computational
procedure for receptor preparation, ligand preparation,
molecular docking, pose analysis and comparison with an
experimental reference structure.


## 9. Output files

- `data/processed/egfr_receptor.pdbqt`
- `data/processed/erlotinib.pdbqt`
- `results/docking/erlotinib_docked.pdbqt`
- `results/docking/erlotinib_docked.sdf`
- `results/analysis/docking_pose_analysis.csv`
- `results/figures/affinity_vs_rmsd.png`


---

*Generated automatically by the Protein-Ligand Docking Analysis Pipeline.*
