"""Syntax-check all analysis files in this release."""
import argparse
import ast
import os
from pathlib import Path
import subprocess

root = Path(__file__).resolve().parent
parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("--rscript", default=os.environ.get("RSCRIPT", "Rscript"))
args = parser.parse_args()
folders = [root/"recipes", root/"R", root/"analysis"]
scripts = sorted({root/"install.R", *(p for folder in folders for p in folder.rglob("*.R"))})
python_files = sorted({*root.glob("*.py"), *(p for folder in folders for p in folder.rglob("*.py"))})
for path in python_files:
    ast.parse(path.read_text(encoding="utf-8-sig"), filename=str(path))
subprocess.run([args.rscript, "--vanilla", "-e", "for (f in commandArgs(TRUE)) parse(f, encoding='UTF-8')",
                *[str(p.relative_to(root)) for p in scripts]], cwd=root, check=True)
print(f"Parsed {len(scripts)} R scripts and {len(python_files)} Python scripts.")
