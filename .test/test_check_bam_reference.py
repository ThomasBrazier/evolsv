"""Tests for workflow/scripts/check_bam_reference.py (rule stage_bam), on tiny synthetic BAMs.

They need pysam, which the script imports, and are skipped without it.
"""

import subprocess
import sys
from pathlib import Path

import pytest

pysam = pytest.importorskip("pysam")

SCRIPT = Path(__file__).resolve().parent.parent / "workflow" / "scripts" / "check_bam_reference.py"


def make_bam(path, read_groups=None, sort_order="coordinate", stale_tag=None):
    header = {"HD": {"VN": "1.6", "SO": sort_order}, "SQ": [{"SN": "chr1", "LN": 1000}]}
    if read_groups:
        header["RG"] = read_groups
    with pysam.AlignmentFile(str(path), "wb", header=header) as bam:
        for i, start in enumerate((10, 500)):  # 0-based
            read = pysam.AlignedSegment(bam.header)
            read.query_name = f"read{i}"
            read.query_sequence = "ACGTACGTAC"
            read.reference_id = 0
            read.reference_start = start
            read.cigarstring = "10M"
            if stale_tag:
                read.set_tag("RG", stale_tag)
            bam.write(read)
    pysam.index(str(path))


def stage(tmp_path, bam):
    fai = tmp_path / "ref.fna.fai"
    fai.write_text("chr1\t1000\t6\t60\t61\n")
    out = tmp_path / "staged.bam"
    result = subprocess.run(
        [
            sys.executable, str(SCRIPT),
            "--bam", str(bam), "--bai", f"{bam}.bai", "--fai", str(fai),
            "--sample-id", "SIM01", "--aligner", "minimap2",
            "--reads-source", "sample-sheet",
            "--report", str(tmp_path / "report.txt"),
            "--output-bam", str(out), "--output-bai", f"{out}.bai",
        ],
        capture_output=True,
        text=True,
        check=False,
    )  # fmt: skip
    return out, result


@pytest.mark.parametrize("stale_tag", [None, "undeclared"])
def test_missing_read_group_is_added_to_a_copy(tmp_path, stale_tag):
    source = tmp_path / "in.bam"
    make_bam(source, stale_tag=stale_tag)
    before = source.read_bytes()

    out, result = stage(tmp_path, source)

    assert result.returncode == 0, result.stderr
    assert source.read_bytes() == before
    assert not out.is_symlink()
    with pysam.AlignmentFile(str(out)) as bam:
        header = bam.header.to_dict()
        assert [(rg["ID"], rg["SM"]) for rg in header["RG"]] == [("SIM01", "SIM01")]
        assert header["HD"]["SO"] == "coordinate"
        assert [r.get_tag("RG") for r in bam.fetch(until_eof=True)] == ["SIM01", "SIM01"]
    # The new index matches the rewritten file.
    with pysam.AlignmentFile(str(out)) as bam:
        assert [r.query_name for r in bam.fetch("chr1", 400, 600)] == ["read1"]
    assert "added by the pipeline" in (tmp_path / "report.txt").read_text()


def test_tagged_bam_is_symlinked(tmp_path):
    source = tmp_path / "in.bam"
    make_bam(source, read_groups=[{"ID": "a", "SM": "SIM01"}])

    out, result = stage(tmp_path, source)

    assert result.returncode == 0, result.stderr
    assert out.is_symlink() and out.resolve() == source.resolve()
    assert Path(f"{out}.bai").resolve() == Path(f"{source}.bai").resolve()


def test_stale_link_is_replaced_without_writing_through_it(tmp_path):
    source = tmp_path / "in.bam"
    make_bam(source)
    other = tmp_path / "other.bam"
    other.write_bytes(b"untouched")
    (tmp_path / "staged.bam").symlink_to(other)

    out, result = stage(tmp_path, source)

    assert result.returncode == 0, result.stderr
    assert not out.is_symlink()
    assert other.read_bytes() == b"untouched"


@pytest.mark.parametrize(
    "kwargs",
    [
        {"read_groups": [{"ID": "a", "SM": "OTHER"}]},
        {"read_groups": [{"ID": "a"}]},
        {"sort_order": "unsorted"},
    ],
)
def test_rejected_bam_leaves_no_output(tmp_path, kwargs):
    source = tmp_path / "in.bam"
    make_bam(source, **kwargs)

    out, result = stage(tmp_path, source)

    assert result.returncode == 1
    assert not out.exists()
