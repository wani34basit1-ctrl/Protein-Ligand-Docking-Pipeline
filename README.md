# Protein-Ligand Docking Analysis Pipeline

An automated, reproducible molecular docking workflow for preparing a protein receptor and ligand, performing molecular docking with AutoDock Vina, analysing docking poses, and evaluating redocking accuracy against an experimentally determined crystal structure.

## Project Overview

This project benchmarks the redocking of **erlotinib (AQ4)** into the **epidermal growth factor receptor (EGFR) kinase domain**, using Protein Data Bank structure **1M17**.

The workflow integrates:

- BioPython and Gemmi for structural biology operations.
- RDKit for molecular structure and chemical analysis.
- Meeko for receptor and ligand preparation.
- AutoDock Vina for molecular docking.
- Pandas and Matplotlib for result analysis and visualisation.
- Pytest for automated testing.

## Benchmark Details

| Parameter | Value |
|---|---|
| Protein | Epidermal growth factor receptor (EGFR) |
| PDB structure | 1M17 |
| Ligand | Erlotinib (AQ4) |
| Ligand chain | A |
| Docking software | AutoDock Vina 1.2.7 |
| Scoring function | Vina |
| Exhaustiveness | 16 |
| Number of docking modes | 9 |
| Energy range | 3 kcal/mol |
| Random seed | 20261222 |
| Search box padding | 5 Å |

## Pipeline Workflow

The complete workflow is orchestrated through `pipeline.py`.

1. **Structure download** — retrieves the PDB structure from RCSB PDB and validates the downloaded structure.
2. **Ligand extraction** — extracts the crystallographic AQ4 ligand and reconstructs its chemical connectivity.
3. **Receptor preparation** — extracts the EGFR receptor, handles alternate locations and prepares the receptor using Meeko.
4. **Ligand preparation** — adds hydrogens and converts erlotinib into PDBQT format.
5. **Molecular docking** — performs docking using AutoDock Vina.
6. **Pose analysis** — extracts docking scores and calculates crystal-pose RMSD.
7. **Scientific report generation** — generates a Markdown report containing methods, results, interpretation and limitations.

## Installation

### Requirements

- macOS or Linux
- Python 3.14
- Conda or Miniforge
- AutoDock Vina 1.2.7

### 1. Clone the repository

```bash
git clone <YOUR_GITHUB_REPOSITORY_URL>
cd Protein-Ligand-Docking-Pipeline
