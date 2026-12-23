from pathlib import Path
import math
import yaml
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]


def load_config():
    with open(ROOT / "config/config.yaml", encoding="utf-8") as f:
        return yaml.safe_load(f)


def test_configuration():
    config = load_config()
    assert config["structure"]["pdb_id"] == "1M17"
    assert config["ligand"]["name"] == "AQ4"
    assert config["docking"]["num_modes"] == 9
    assert config["docking"]["exhaustiveness"] == 16


def test_all_pipeline_scripts_exist():
    scripts = [
        "01_download_structure.py",
        "02_extract_ligand.py",
        "03_prepare_receptor.py",
        "04_prepare_ligand.py",
        "05_run_docking.py",
        "06_analyze_results.py",
        "07_generate_report.py",
    ]
    for script in scripts:
        assert (ROOT / "scripts" / script).is_file()


def test_analysis_outputs_exist():
    config = load_config()
    for key in ["analysis_csv", "affinity_plot", "report"]:
        path = ROOT / config["outputs"][key]
        assert path.is_file()
        assert path.stat().st_size > 0


def test_docking_results():
    config = load_config()
    csv_path = ROOT / config["outputs"]["analysis_csv"]
    df = pd.read_csv(csv_path)

    required = {
        "Pose",
        "Affinity_kcal_mol",
        "Intermolecular_energy",
        "Internal_energy",
        "Crystal_RMSD_A",
        "Atom_mappings",
    }

    assert required.issubset(df.columns)
    assert len(df) == config["docking"]["num_modes"]
    assert df[list(required)].notna().all().all()

    assert all(math.isfinite(float(x))
               for x in df["Affinity_kcal_mol"])
    assert all(math.isfinite(float(x))
               for x in df["Crystal_RMSD_A"])

    assert (df["Crystal_RMSD_A"] >= 0).all()
    assert (df["Atom_mappings"] > 0).all()
    assert df["Affinity_kcal_mol"].is_monotonic_increasing


def test_report_distinguishes_best_poses():
    config = load_config()
    report_path = ROOT / config["outputs"]["report"]
    report = report_path.read_text(encoding="utf-8")

    assert "Best-scoring pose" in report
    assert "Best crystal-pose agreement" in report
    assert "Limitations" in report
    assert "Vina" in report
