"""Tests for workflow/scripts/autosomes_sexchromosomes.R on a synthetic sequence report.

Skipped without Rscript, jsonlite and dplyr (the packages of workflow/envs/Renv.yaml).
"""

import json
import shutil
import subprocess
from pathlib import Path

import pytest

SCRIPT = Path(__file__).resolve().parent.parent / "workflow" / "scripts" / "autosomes_sexchromosomes.R"

R_PACKAGES = "library(jsonlite); library(dplyr)"
if not shutil.which("Rscript") or subprocess.run(["Rscript", "-e", R_PACKAGES], capture_output=True, check=False).returncode:
    pytest.skip("needs Rscript with jsonlite and dplyr", allow_module_level=True)

# Stands in for the `snakemake` object of a script: directive.
WRAPPER = """
args <- commandArgs(trailingOnly = TRUE)
setClass("Snakemake", representation(params = "list"))
snakemake <- new("Snakemake", params = list(
    seq = args[2], sexchromosomes = args[3], autosomes = args[4],
    chromosome_names = args[5], scaffolds_to_exclude = args[6]))
source(args[1])
"""


def split(tmp_path, chromosomes, exclude="MT"):
    """Run the script on (chrName, role) pairs; return the autosome and sex chrName sets."""
    report = tmp_path / "sequence_report.jsonl"
    names = {}
    lines = []
    for i, (name, role) in enumerate(chromosomes):
        accession = f"OZ{i:06d}.1"
        names[accession] = name
        lines.append(
            json.dumps(
                {
                    "assemblyAccession": "GCA_999999999.1",
                    "chrName": name,
                    "role": role,
                    "length": 1000,
                    "genbankAccession": accession,
                }
            )
        )
    report.write_text("\n".join(lines) + "\n")
    wrapper = tmp_path / "wrapper.R"
    wrapper.write_text(WRAPPER)
    sex, auto, table = (tmp_path / f for f in ("sex", "auto", "names"))
    subprocess.run(
        ["Rscript", str(wrapper), str(SCRIPT), str(report), str(sex), str(auto), str(table), exclude],
        capture_output=True,
        check=True,
    )
    return tuple({names[line.split("\t")[0]] for line in path.read_text().splitlines()} for path in (auto, sex))


def test_numbered_sex_chromosomes_are_not_autosomes(tmp_path):
    autosomes = ["1", "10", "XI"]  # XI is a Roman numeral, not an X chromosome
    sex = ["Z", "W", "Z1", "Z2", "W1", "X1", "Y2"]
    chromosomes = [(name, "assembled-molecule") for name in [*autosomes, *sex, "MT"]]
    chromosomes.append(("Z3", "unlocalized-scaffold"))

    assert split(tmp_path, chromosomes) == (set(autosomes), set(sex))
