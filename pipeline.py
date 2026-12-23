import os
import sys
import time
import shutil
import logging
import subprocess
from pathlib import Path
from datetime import datetime

import yaml


# --------------------------------------------------
# 1. PROJECT PATHS
# --------------------------------------------------

ROOT = Path(__file__).resolve().parent

CONFIG_FILE = ROOT / "config/config.yaml"
LOG_DIR = ROOT / "logs"
LOG_FILE = LOG_DIR / "pipeline.log"

LOG_DIR.mkdir(parents=True, exist_ok=True)


# --------------------------------------------------
# 2. LOGGING
# --------------------------------------------------

logging.basicConfig(
    level=logging.INFO,
    format="%(asctime)s | %(levelname)s | %(message)s",
    datefmt="%Y-%m-%d %H:%M:%S",
    handlers=[
        logging.FileHandler(LOG_FILE, encoding="utf-8"),
        logging.StreamHandler(sys.stdout)
    ]
)

logger = logging.getLogger(__name__)


# --------------------------------------------------
# 3. LOAD CONFIGURATION
# --------------------------------------------------

if not CONFIG_FILE.exists():
    raise FileNotFoundError(
        f"Configuration file not found: {CONFIG_FILE}"
    )

with open(CONFIG_FILE, "r", encoding="utf-8") as file:
    config = yaml.safe_load(file)

if not isinstance(config, dict):
    raise ValueError("Invalid YAML configuration.")

project_name = config["project"]["name"]
project_version = config["project"]["version"]

stop_on_error = config["pipeline"]["stop_on_error"]


# --------------------------------------------------
# 4. DEFINE PIPELINE STAGES
# --------------------------------------------------

STAGES = [
    ("01", "Download structure", "scripts/01_download_structure.py"),
    ("02", "Extract ligand", "scripts/02_extract_ligand.py"),
    ("03", "Prepare receptor", "scripts/03_prepare_receptor.py"),
    ("04", "Prepare ligand", "scripts/04_prepare_ligand.py"),
    ("05", "Run docking", "scripts/05_run_docking.py"),
    ("06", "Analyse docking results", "scripts/06_analyze_results.py"),
    ("07", "Generate scientific report", "scripts/07_generate_report.py")
]


# --------------------------------------------------
# 5. CHECK REQUIRED EXECUTABLES
# --------------------------------------------------

REQUIRED_EXECUTABLES = [
    "vina",
    "mk_prepare_receptor.py",
    "mk_prepare_ligand.py",
    "mk_export.py"
]


def check_executables():

    logger.info("Checking required executables...")

    missing = []

    for executable in REQUIRED_EXECUTABLES:

        executable_path = shutil.which(executable)

        if executable_path is None:
            missing.append(executable)
        else:
            logger.info(
                "%s: %s",
                executable,
                executable_path
            )

    if missing:

        raise EnvironmentError(
            "Missing executables: "
            + ", ".join(missing)
            + ". Activate the required Conda and Python environments."
        )

    logger.info("Executable checks passed.")


# --------------------------------------------------
# 6. VALIDATE PIPELINE SCRIPTS
# --------------------------------------------------

def check_scripts():

    logger.info("Checking pipeline scripts...")

    for stage_number, stage_name, script_path in STAGES:

        full_path = ROOT / script_path

        if not full_path.exists():

            raise FileNotFoundError(
                f"Stage {stage_number} script missing: {full_path}"
            )

        logger.info(
            "Stage %s: %s",
            stage_number,
            stage_name
        )

    logger.info("All seven stage scripts found.")


# --------------------------------------------------
# 7. DEFINE EXPECTED OUTPUTS
# --------------------------------------------------

def get_expected_outputs():

    return [
        config["structure"]["raw_file"],

        config["ligand"]["reference_sdf"],
        config["ligand"]["hydrogenated_sdf"],
        config["ligand"]["pdbqt"],

        config["receptor"]["pdb"],
        config["receptor"]["pdbqt"],
        config["receptor"]["json"],
        config["receptor"]["box_file"],

        config["outputs"]["docking_pdbqt"],
        config["outputs"]["docking_sdf"],
        config["outputs"]["docking_log"],

        config["outputs"]["analysis_csv"],
        config["outputs"]["affinity_plot"],
        config["outputs"]["report"]
    ]


# --------------------------------------------------
# 8. RUN INDIVIDUAL PIPELINE STAGES
# --------------------------------------------------

def run_stage(stage_number, stage_name, script_path):

    full_path = ROOT / script_path

    logger.info("=" * 70)
    logger.info(
        "STARTING STAGE %s: %s",
        stage_number,
        stage_name
    )
    logger.info("=" * 70)

    start_time = time.perf_counter()

    try:

        result = subprocess.run(
            [sys.executable, str(full_path)],
            cwd=ROOT,
            env=os.environ.copy(),
            check=False
        )

        duration = time.perf_counter() - start_time

        if result.returncode == 0:

            logger.info(
                "STAGE %s COMPLETED | Duration: %.2f seconds",
                stage_number,
                duration
            )

            return True

        logger.error(
            "STAGE %s FAILED | Exit code: %s | Duration: %.2f seconds",
            stage_number,
            result.returncode,
            duration
        )

        return False

    except Exception:

        logger.exception(
            "Unexpected error in stage %s.",
            stage_number
        )

        return False


# --------------------------------------------------
# 9. VERIFY FINAL OUTPUTS
# --------------------------------------------------

def verify_outputs():

    logger.info("=" * 70)
    logger.info("VERIFYING PIPELINE OUTPUTS")
    logger.info("=" * 70)

    missing = []

    for relative_path in get_expected_outputs():

        output_path = ROOT / relative_path

        if output_path.exists() and output_path.stat().st_size > 0:

            logger.info("VERIFIED: %s", relative_path)

        else:

            logger.error("MISSING OR EMPTY: %s", relative_path)
            missing.append(relative_path)

    # Meeko also generates a box PDB file.
    box_file = Path(config["receptor"]["box_file"])
    box_pdb = box_file.with_suffix(".pdb")
    box_pdb_path = ROOT / box_pdb

    if box_pdb_path.exists() and box_pdb_path.stat().st_size > 0:

        logger.info("VERIFIED: %s", box_pdb)

    else:

        logger.error("MISSING OR EMPTY: %s", box_pdb)
        missing.append(str(box_pdb))

    return missing


# --------------------------------------------------
# 10. MAIN PIPELINE
# --------------------------------------------------

def main():

    pipeline_start = time.perf_counter()

    logger.info("=" * 70)
    logger.info("PROTEIN-LIGAND DOCKING ANALYSIS PIPELINE")
    logger.info("Project: %s", project_name)
    logger.info("Version: %s", project_version)
    logger.info("Python: %s", sys.executable)
    logger.info("Started: %s", datetime.now().isoformat(timespec="seconds"))
    logger.info("=" * 70)

    failed_stages = []

    try:

        check_executables()
        check_scripts()

    except Exception:

        logger.exception("Preflight validation failed.")
        sys.exit(1)

    logger.info(
        "Stop on error: %s",
        stop_on_error
    )

    if config["pipeline"].get("regenerate_outputs", True):

        logger.info(
            "Output regeneration is enabled. Existing generated files may be overwritten."
        )

    # Execute stages sequentially.
    for stage_number, stage_name, script_path in STAGES:

        success = run_stage(
            stage_number,
            stage_name,
            script_path
        )

        if not success:

            failed_stages.append(stage_name)

            if stop_on_error:

                logger.error(
                    "Pipeline stopped because a stage failed."
                )

                break

    # Verify expected outputs.
    missing_outputs = verify_outputs()

    total_duration = time.perf_counter() - pipeline_start

    logger.info("=" * 70)
    logger.info("PIPELINE SUMMARY")
    logger.info("=" * 70)

    if failed_stages:

        logger.error(
            "Failed stages: %s",
            ", ".join(failed_stages)
        )

    if missing_outputs:

        logger.error(
            "Missing outputs: %s",
            ", ".join(missing_outputs)
        )

    if not failed_stages and not missing_outputs:

        logger.info("ALL SEVEN STAGES COMPLETED SUCCESSFULLY.")
        logger.info("All expected output files were verified.")

    else:

        logger.error("PIPELINE COMPLETED WITH ERRORS.")

    logger.info(
        "Total execution time: %.2f seconds",
        total_duration
    )

    logger.info("Pipeline log: %s", LOG_FILE.relative_to(ROOT))

    logger.info("=" * 70)

    if failed_stages or missing_outputs:
        sys.exit(1)


# --------------------------------------------------
# 11. ENTRY POINT
# --------------------------------------------------

if __name__ == "__main__":
    main()
