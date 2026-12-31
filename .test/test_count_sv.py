"""Test for workflow/scripts/count_sv.py (rule count_sv), on tiny synthetic VCFs.

It needs pysam, which the script imports, and is skipped without it.
"""

import csv
import subprocess
import sys
from pathlib import Path

import pytest

pytest.importorskip("pysam")

SCRIPT = Path(__file__).resolve().parent.parent / "workflow" / "scripts" / "count_sv.py"

HEADER = [
    "##fileformat=VCFv4.2",
    "##contig=<ID=chr1,length=1000>",
    "##contig=<ID=chrX,length=1000>",
    '##INFO=<ID=SVTYPE,Number=1,Type=String,Description="Type">',
    '##INFO=<ID=OLDTYPE,Number=1,Type=String,Description="Type before DUP to INS">',
    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO",
]


def write_vcf(path, records):
    lines = [
        f"{chrom}\t{10 * i}\tsv{i}\tA\t<SV>\t.\t.\t{info}"
        for i, (chrom, info) in enumerate(records, start=1)
    ]
    path.write_text("\n".join(HEADER + lines) + "\n")


def test_counts_by_type_on_autosomes(tmp_path):
    caller_vcf = tmp_path / "caller.vcf"
    write_vcf(
        caller_vcf,
        [
            ("chr1", "SVTYPE=DEL"),
            ("chr1", "SVTYPE=INS;OLDTYPE=INS"),
            ("chr1", "SVTYPE=INS;OLDTYPE=DUP"),
            ("chr1", "SVTYPE=DUP:TANDEM"),
            ("chr1", "SVTYPE=INV"),
            ("chr1", "SVTYPE=BND"),
            ("chr1", "."),
            ("chrX", "SVTYPE=DEL"),
        ],
    )
    final_vcf = tmp_path / "final.vcf"
    write_vcf(final_vcf, [])
    autosomes = tmp_path / "autosomes"
    autosomes.write_text("chr1\t1\t1000\n")
    out = tmp_path / "counts.csv"

    subprocess.run(
        [sys.executable, str(SCRIPT), "--sample", "S1", "--genome", "G1"]
        + ["--autosomes", str(autosomes)]
        + ["--callset", "minimap2", "svim", str(caller_vcf)]
        + ["--final", str(final_vcf), "--output", str(out)],
        check=True,
    )

    with out.open() as handle:
        caller, final = list(csv.DictReader(handle))
    assert caller["callset"] == "minimap2_svim"
    counts = {
        key: int(caller[key]) for key in ("total", "DEL", "DUP", "INS", "INV", "other")
    }
    assert counts == {"total": 7, "DEL": 1, "DUP": 2, "INS": 3, "INV": 1, "other": 2}
    assert final["callset"] == "final"
    assert final["total"] == "0"
