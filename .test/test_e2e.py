"""Checks on the outputs of a real end-to-end run on the simulated dataset (.test/e2e/).

Skipped unless EVOLSV_E2E_RESULTS points at a finished run's results directory, so the
dry-run job's `pytest .test/` is unaffected. .test/e2e/run_e2e.sh sets it.

What a pass means: every target of rule all was built, the final VCF keeps only the
autosomes, and the planted DEL/INS on the autosomes are recovered at a loose smoke-test
level. It is NOT a benchmark: the genome is random sequence and the read model is crude
(see .test/e2e/generate_data.py). The recall bar below was fixed before the first run
and must not be tuned to make a failing run pass.
"""

import csv
import gzip
import os
import subprocess
from pathlib import Path

import pytest

REPO_ROOT = Path(__file__).resolve().parent.parent
RESULTS = os.environ.get("EVOLSV_E2E_RESULTS")

pytestmark = pytest.mark.skipif(
    not RESULTS, reason="EVOLSV_E2E_RESULTS not set: no end-to-end run to check"
)

GENOME = "GCA_999999999.1"
SAMPLE = "SIM01"
CONFIG = ".test/e2e/config.yaml"
TRUTH = REPO_ROOT / ".test/e2e/dataset/truth.vcf"
REFERENCE = REPO_ROOT / ".test/e2e/dataset/ref.fna"
AUTOSOMES = {"OZ000001.1", "OZ000002.1"}  # chrName 1 and 2 in sequence_report.jsonl

# Matching rule for a call against a truth SV. Loose by design: callers and Jasmine
# move breakpoints, and DUPs are often reported as INS (add_dup_to_ins.py).
MAX_BREAKPOINT_DISTANCE = 500  # bp, between VCF POS values (both 1-based)
MIN_SIZE_RATIO = 0.7  # min(|SVLEN|) / max(|SVLEN|)
COMPATIBLE_TYPES = {
    "DEL": {"DEL"},
    "INS": {"INS"},
    "DUP": {"DUP", "INS"},
    "INV": {"INV"},
}
# Fixed before the first run. DEL+INS only: INV and DUP are fewer and harder to call.
MIN_DEL_INS_RECALL = 0.5


def wdir():
    return Path(RESULTS) / GENOME / SAMPLE


def read_vcf(path):
    """Parse the SV records of a VCF (plain or gzipped) into dicts. POS stays 1-based."""
    opener = gzip.open if str(path).endswith(".gz") else open
    records = []
    with opener(path, "rt") as f:
        for line in f:
            if line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            info = dict(
                kv.split("=", 1) if "=" in kv else (kv, True)
                for kv in fields[7].split(";")
            )
            svlen = info.get("SVLEN")
            records.append(
                {
                    "chrom": fields[0],
                    "pos": int(fields[1]),
                    "svtype": str(info.get("SVTYPE", "")),
                    "svlen": abs(int(svlen.split(",")[0])) if svlen else None,
                }
            )
    return records


def matches(call, truth):
    if call["chrom"] != truth["chrom"]:
        return False
    if call["svtype"] not in COMPATIBLE_TYPES[truth["svtype"]]:
        return False
    if abs(call["pos"] - truth["pos"]) > MAX_BREAKPOINT_DISTANCE:
        return False
    if call["svlen"] and truth["svlen"]:
        small, large = sorted((call["svlen"], truth["svlen"]))
        if small / large < MIN_SIZE_RATIO:
            return False
    return True


def match_one_to_one(calls, truths):
    """Greedy one-to-one matching, nearest breakpoint first. Returns matched truth indices."""
    pairs = sorted(
        (abs(c["pos"] - t["pos"]), ci, ti)
        for ci, c in enumerate(calls)
        for ti, t in enumerate(truths)
        if matches(c, t)
    )
    used_calls, used_truths = set(), set()
    for _, ci, ti in pairs:
        if ci not in used_calls and ti not in used_truths:
            used_calls.add(ci)
            used_truths.add(ti)
    return used_calls, used_truths


@pytest.fixture(scope="module")
def final_calls():
    return read_vcf(wdir() / f"{GENOME}_final.vcf.gz")


def test_every_target_was_built():
    """A dry run after the real run finds nothing left to do: every rule-all target
    exists and is up to date. Uses the DAG itself, so the list of targets cannot drift.

    --rerun-triggers mtime: the question is whether every target was built and is newer
    than its inputs. The default triggers also compare software envs, which needs
    `conda` on PATH and the run's exact --conda-prefix, and is not what is tested here."""
    result = subprocess.run(
        ["snakemake", "-s", "workflow/Snakefile", "-n", "--profile", "profiles/ci"]
        + ["--rerun-triggers", "mtime"]
        + ["--configfile", CONFIG],
        cwd=REPO_ROOT,
        capture_output=True,
        text=True,
        check=False,
    )
    assert result.returncode == 0, result.stdout + result.stderr
    assert "Nothing to be done" in result.stdout + result.stderr, result.stdout


def test_final_vcf_is_not_empty(final_calls):
    assert final_calls, "the final VCF has no records"


def test_sv_counts_table(final_calls):
    """One row per caller callset (2 aligners x 4 callers) and one for the final VCF."""
    with open(wdir() / "sv_counts" / f"{GENOME}_sv_counts.csv") as handle:
        rows = list(csv.DictReader(handle))
    assert len(rows) == 9
    for row in rows:
        parts = sum(int(row[key]) for key in ("DEL", "INS", "INV", "other"))
        assert int(row["total"]) == parts, row
        assert int(row["DUP"]) <= int(row["INS"]), row
    assert int(rows[-1]["total"]) == len(final_calls)


def test_truvari_grm_is_not_empty(final_calls):
    """An empty file is what rule truvari_grm writes when it finds no SV."""
    grm = wdir() / "annotate_grm" / f"{GENOME}_grm.jl"
    assert final_calls and grm.stat().st_size > 0, f"{grm} is empty despite SV calls"


def test_final_vcf_keeps_only_the_autosomes(final_calls):
    """X goes to the sex-chromosome VCF and MT is in scaffolds_to_exclude: both carry
    planted SVs, and none of them may reach the final VCF."""
    contigs = {c["chrom"] for c in final_calls}
    assert contigs <= AUTOSOMES, (
        f"final VCF has records on {sorted(contigs - AUTOSOMES)}"
    )


def test_planted_svs_are_recovered(final_calls):
    truths = [t for t in read_vcf(TRUTH) if t["chrom"] in AUTOSOMES]
    used_calls, used_truths = match_one_to_one(final_calls, truths)

    print("\nRecovery of the planted autosomal SVs in the final VCF")
    print(f"{'type':<6}{'truth':>7}{'found':>7}{'recall':>8}")
    for svtype in ("DEL", "INS", "DUP", "INV"):
        idx = [i for i, t in enumerate(truths) if t["svtype"] == svtype]
        found = sum(i in used_truths for i in idx)
        recall = found / len(idx) if idx else float("nan")
        print(f"{svtype:<6}{len(idx):>7}{found:>7}{recall:>8.2f}")
    precision = len(used_calls) / len(final_calls)
    print(
        f"calls: {len(final_calls)}, matched: {len(used_calls)}, precision: {precision:.2f}"
    )

    del_ins = [i for i, t in enumerate(truths) if t["svtype"] in ("DEL", "INS")]
    recall = sum(i in used_truths for i in del_ins) / len(del_ins)
    assert recall >= MIN_DEL_INS_RECALL, (
        f"DEL+INS recall {recall:.2f} is below the smoke-test bar {MIN_DEL_INS_RECALL}"
    )


def test_staged_reference_is_the_committed_fasta():
    """Provenance: the run used the committed reference, not an NCBI download."""
    staged = Path(RESULTS) / GENOME / "genome" / f"{GENOME}.fna"
    assert staged.resolve() == REFERENCE.resolve()
