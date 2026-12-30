"""Test for workflow/scripts/light_vcf.py (rule light_vcf), on a tiny synthetic VCF.

It needs pysam, which the script imports, and is skipped without it.
"""

import subprocess
import sys
from pathlib import Path

import pytest

pytest.importorskip("pysam")

SCRIPT = Path(__file__).resolve().parent.parent / "workflow" / "scripts" / "light_vcf.py"

# Like the final VCF: deletions carry their full REF sequence, and no END is declared.
HEADER = [
    "##fileformat=VCFv4.2",
    "##contig=<ID=chr1,length=1000>",
    '##INFO=<ID=OLDTYPE,Number=.,Type=String,Description="Type before DUP to INS">',
    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO",
]


def record(pos, name, ref, alt, oldtype):
    return f"chr1\t{pos}\t{name}\t{ref}\t{alt}\t.\t.\tOLDTYPE={oldtype}"


def test_symbolic_alleles(tmp_path):
    vcf = tmp_path / "final.vcf"
    records = [
        record(10, "del", "ACGTACGTAC", "A", "DEL"),
        record(100, "ins", "G", "GTTTT", "INS"),
        record(200, "inv", "C", "<INV>", "INV"),
    ]
    vcf.write_text("\n".join(HEADER + records) + "\n")
    out = tmp_path / "light.vcf"

    subprocess.run([sys.executable, str(SCRIPT), str(vcf), str(out)], check=True)

    rows = {
        fields[2]: fields
        for fields in (
            line.split("\t")
            for line in out.read_text().splitlines()
            if not line.startswith("#")
        )
    }
    # The deletion keeps its anchor base as REF, and END (1-based, inclusive) is
    # POS + len(original REF) - 1.
    assert rows["del"][3:5] == ["A", "<DEL>"]
    assert rows["del"][7].split(";") == ["OLDTYPE=DEL", "END=19"]
    assert rows["ins"][3:5] == ["G", "<INS>"]
    # END is not asserted on these two: pysam 0.10 (the rule's pin) adds none, but newer
    # versions add one whenever alleles are replaced.
    assert rows["inv"][3:5] == ["C", "<INV>"]
    assert "##INFO=<ID=END," in out.read_text()
