"""Short entry points for checking inputs, interpreting graphs and replaying a fit."""
from pathlib import Path
import argparse
import os
import shutil
import subprocess
import sys


ROOT = Path(__file__).resolve().parents[2]


def r_executable():
    installed = shutil.which("Rscript")
    if installed:
        return installed
    if os.name == "nt":
        directory = Path(os.environ.get("ProgramFiles", "C:/Program Files")) / "R"
        candidates = sorted(directory.glob("R-*/bin/Rscript.exe"))
        if candidates:
            return str(candidates[-1])
    raise FileNotFoundError("Install R and put Rscript on PATH to replay a source fit.")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("operation", choices=("verify", "interpret", "refit"))
    arguments = parser.parse_args()
    if arguments.operation == "verify":
        command = [sys.executable, str(ROOT / "computational/scripts/verify_inputs.py"), "--stdout-only"]
    elif arguments.operation == "interpret":
        toolkit = ROOT / "analysis_materials/source_region_toolkit"
        command = [sys.executable, "-I", "-S", "-B", str(toolkit / "source_regions.py"),
                   str(toolkit / "examples/branches_interpret.json")]
    else:
        command = [r_executable(), "--vanilla", str(ROOT / "computational/scripts/refit_sources.R"),
                   "--module", "C08", "--age", "EA", "--omit", "EA_F8", "--output",
                   str(ROOT / "computational/results/refit_example.json")]
    result = subprocess.run(command, cwd=ROOT)
    raise SystemExit(result.returncode)


if __name__ == "__main__":
    main()
