"""Known-truth tests for workflow/scripts/annotate_tool_genotypes.py.

Synthetic VCFs only: they check the matching logic (SUPP_VEC gating, ID collisions across
callsets, position/type checks, failure on unmatched calls), not Jasmine's real output
format, which has not been inspected in this repository.
"""

import subprocess
import sys
from pathlib import Path

import pytest

SCRIPT = Path(__file__).resolve().parent.parent / "workflow" / "scripts" / "annotate_tool_genotypes.py"

FORMATS = (
    '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
    '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Depth">\n'
    '##FORMAT=<ID=AD,Number=R,Type=Integer,Description="Allelic depth">\n'
    '##FORMAT=<ID=PL,Number=G,Type=Integer,Description="Phred likelihoods">\n'
)


def callset_vcf(path, records):
    lines = ["##fileformat=VCFv4.2\n", FORMATS, "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ts\n"]
    for pos, svtype, id_, sample in records:
        lines.append(f"chr1\t{pos}\t{id_}\tN\t<{svtype}>\t.\tPASS\tSVTYPE={svtype}\tGT:DP:AD:PL\t{sample}\n")
    path.write_text("".join(lines))


def merged_vcf(path, records):
    lines = [
        "##fileformat=VCFv4.2\n",
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n',
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ta\tb\n",
    ]
    for pos, svtype, supp_vec, idlist, gts in records:
        info = f"SVTYPE={svtype};SUPP_VEC={supp_vec};IDLIST={idlist}"
        lines.append(f"chr1\t{pos}\t1\tN\t<{svtype}>\t.\tPASS\t{info}\tGT\t{gts[0]}\t{gts[1]}\n")
    path.write_text("".join(lines))


def run(tmp_path, merged, a, b, extra=()):
    out = tmp_path / "out.vcf"
    return out, subprocess.run(
        [
            sys.executable, "-I", str(SCRIPT), str(merged), str(out),
            "--callset", "a", str(a), "--callset", "b", str(b),
            "--max-dist", "100", *extra,
        ],
        capture_output=True, text=True, check=False,
    )


def sample_columns(out):
    rows = [line.split("\t") for line in out.read_text().splitlines() if not line.startswith("#")]
    return [(r[8], r[9], r[10]) for r in rows]


def test_fields_copied_only_for_supporting_callsets(tmp_path):
    a, b, merged = tmp_path / "a.vcf", tmp_path / "b.vcf", tmp_path / "m.vcf"
    callset_vcf(a, [(1000, "DEL", "x.1", "0/1:20:10,10:50,0,60")])
    callset_vcf(b, [(1000, "DEL", "x.1", "1/1:30:2,28:90,20,0")])
    merged_vcf(merged, [(1005, "DEL", "10", "x.1", ("0/1", "./."))])
    out, result = run(tmp_path, merged, a, b)
    assert result.returncode == 0, result.stderr
    (fmt, col_a, col_b), = sample_columns(out)
    assert fmt == "GT:DP:AD:PL"
    assert col_a == "0/1:20:10,10:50,0,60"
    # b is not in SUPP_VEC: left as Jasmine wrote it, never filled from a nearby record.
    assert col_b == "./.:.:.:."


def test_id_collision_across_callsets_resolved_by_position(tmp_path):
    # Two callsets reuse the ID "x.1" for different loci; the one in range must win.
    a, b, merged = tmp_path / "a.vcf", tmp_path / "b.vcf", tmp_path / "m.vcf"
    callset_vcf(a, [(1000, "DEL", "x.1", "0/1:20:10,10:50,0,60"), (5000, "DEL", "x.2", "1/1:9:0,9:99,9,0")])
    callset_vcf(b, [(5000, "DEL", "x.1", "0/0:7:7,0:0,9,99")])
    merged_vcf(merged, [(5000, "DEL", "01", "x.1", ("./.", "0/0"))])
    out, result = run(tmp_path, merged, a, b)
    assert result.returncode == 0, result.stderr
    (_, _, col_b), = sample_columns(out)
    assert col_b == "0/0:7:7,0:0,9,99"


def test_type_mismatch_is_unmatched_and_fails(tmp_path):
    a, b, merged = tmp_path / "a.vcf", tmp_path / "b.vcf", tmp_path / "m.vcf"
    callset_vcf(a, [(1000, "INS", "x.1", "0/1:20:10,10:50,0,60")])
    callset_vcf(b, [])
    merged_vcf(merged, [(1000, "DEL", "10", "x.1", ("0/1", "./."))])
    _, result = run(tmp_path, merged, a, b)
    assert result.returncode != 0
    assert "Unmatched fraction" in result.stderr


@pytest.mark.parametrize("supp_vec", ["1", "111"])
def test_supp_vec_length_must_match_callsets(tmp_path, supp_vec):
    a, b, merged = tmp_path / "a.vcf", tmp_path / "b.vcf", tmp_path / "m.vcf"
    callset_vcf(a, [])
    callset_vcf(b, [])
    merged_vcf(merged, [(1000, "DEL", supp_vec, "x.1", ("0/1", "0/1"))])
    _, result = run(tmp_path, merged, a, b)
    assert result.returncode != 0
    assert "SUPP_VEC" in result.stderr


def info_of(out):
    rows = [line.split("\t") for line in out.read_text().splitlines() if not line.startswith("#")]
    return [dict(f.split("=", 1) for f in r[7].split(";") if "=" in f) for r in rows]


def test_tool_svtype_and_dupsubtype_one_value_per_callset(tmp_path):
    # Both callsets saw a DUP, which vcf_sv_specification.py turned into SVTYPE=INS,
    # OLDTYPE=DUP. Only a has a subtype (SVIM-like); b is a plain-DUP caller.
    a, b, merged = tmp_path / "a.vcf", tmp_path / "b.vcf", tmp_path / "m.vcf"
    gt = "0/1:20:10,10:50,0,60"
    head = "##fileformat=VCFv4.2\n" + FORMATS + "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ts\n"
    a.write_text(head + f"chr1\t1000\tx.1\tN\t<INS>\t.\tPASS\tSVTYPE=INS;OLDTYPE=DUP;DUPSUBTYPE=INTERSPERSED\tGT:DP:AD:PL\t{gt}\n")
    b.write_text(head + f"chr1\t1000\tx.1\tN\t<INS>\t.\tPASS\tSVTYPE=INS;OLDTYPE=DUP;DUPSUBTYPE=UNKNOWN\tGT:DP:AD:PL\t{gt}\n")
    merged_vcf(merged, [(1000, "INS", "11", "x.1,x.1", ("0/1", "0/1")), (3000, "INS", "01", "x.2", ("./.", "0/1"))])
    b.write_text(b.read_text() + f"chr1\t3000\tx.2\tN\t<INS>\t.\tPASS\tSVTYPE=INS;OLDTYPE=INS\tGT:DP:AD:PL\t{gt}\n")
    out, result = run(tmp_path, merged, a, b)
    assert result.returncode == 0, result.stderr
    first, second = info_of(out)
    assert first["TOOL_SVTYPE"] == "DUP,DUP"
    assert first["TOOL_DUPSUBTYPE"] == "INTERSPERSED,UNKNOWN"
    # a does not support the second call: "." for it, not a guess.
    assert second["TOOL_SVTYPE"] == ".,INS"
    assert second["TOOL_DUPSUBTYPE"] == ".,."
    assert "##INFO=<ID=TOOL_SVTYPE" in out.read_text()


def test_ids_swapped_between_callsets_match_their_own_callset(tmp_path):
    # The two callsets use the same IDs for different SVs. The merged call is built from
    # a's DB13 and b's DB12, both DUPs, although an INS with the other ID is nearer.
    # INFO/DUPSUBTYPE, written by Jasmine, must come out unchanged.
    a, b, merged = tmp_path / "a.vcf", tmp_path / "b.vcf", tmp_path / "m.vcf"
    ins, dup = "SVTYPE=INS;OLDTYPE=INS", "SVTYPE=INS;OLDTYPE=DUP;DUPSUBTYPE=UNKNOWN"
    head = "##fileformat=VCFv4.2\n" + FORMATS + "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ts\n"
    wrong, gt_a, gt_b = "0/0:9:9,0:0,9,99", "0/1:20:10,10:50,0,60", "1/1:30:2,28:90,20,0"
    row = "chr1\t{}\t{}\tN\t<INS>\t.\tPASS\t{}\tGT:DP:AD:PL\t{}\n"
    a.write_text(head + row.format(1000, "DB12", ins, wrong) + row.format(1040, "DB13", dup, gt_a))
    b.write_text(head + row.format(1000, "DB13", ins, wrong) + row.format(1040, "DB12", dup, gt_b))
    merged_vcf(merged, [(1000, "INS", "11", "DB13,DB12;DUPSUBTYPE=UNKNOWN", ("0/1", "1/1"))])
    out, result = run(tmp_path, merged, a, b)
    assert result.returncode == 0, result.stderr
    info, = info_of(out)
    assert info["TOOL_SVTYPE"] == "DUP,DUP"
    assert info["TOOL_DUPSUBTYPE"] == "UNKNOWN,UNKNOWN"
    assert info["DUPSUBTYPE"] == "UNKNOWN"
    (_, col_a, col_b), = sample_columns(out)
    assert (col_a, col_b) == (gt_a, gt_b)
    assert "matched by position, not ID: 0;" in result.stderr


def test_unknown_id_falls_back_to_nearest_position_and_is_counted(tmp_path):
    a, b, merged = tmp_path / "a.vcf", tmp_path / "b.vcf", tmp_path / "m.vcf"
    callset_vcf(a, [(1000, "DEL", "x.1", "0/1:20:10,10:50,0,60"), (1050, "DEL", "x.2", "1/1:9:0,9:99,9,0")])
    callset_vcf(b, [])
    merged_vcf(merged, [(1010, "DEL", "10", "other", ("0/1", "./."))])
    out, result = run(tmp_path, merged, a, b)
    assert result.returncode == 0, result.stderr
    assert sample_columns(out)[0][1] == "0/1:20:10,10:50,0,60"
    assert "matched by position, not ID: 1;" in result.stderr


@pytest.mark.parametrize("idlist", ["", "x.1", "x.1,x.1,x.1"])
def test_idlist_must_have_one_id_per_supporting_callset(tmp_path, idlist):
    a, b, merged = tmp_path / "a.vcf", tmp_path / "b.vcf", tmp_path / "m.vcf"
    callset_vcf(a, [(1000, "DEL", "x.1", "0/1:20:10,10:50,0,60")])
    callset_vcf(b, [(1000, "DEL", "x.1", "0/1:20:10,10:50,0,60")])
    merged_vcf(merged, [(1000, "DEL", "11", idlist, ("0/1", "0/1"))])
    _, result = run(tmp_path, merged, a, b)
    assert result.returncode != 0
    assert "IDLIST" in result.stderr


def test_record_count_preserved(tmp_path):
    a, b, merged = tmp_path / "a.vcf", tmp_path / "b.vcf", tmp_path / "m.vcf"
    callset_vcf(a, [(1000, "DEL", "x.1", "0/1:20:10,10:50,0,60")])
    callset_vcf(b, [])
    merged_vcf(merged, [(1000, "DEL", "10", "x.1", ("0/1", "./.")), (9000, "DEL", "00", "", ("./.", "./."))])
    out, result = run(tmp_path, merged, a, b)
    assert result.returncode == 0, result.stderr
    n_in = sum(1 for l in merged.read_text().splitlines() if not l.startswith("#"))
    n_out = sum(1 for l in out.read_text().splitlines() if not l.startswith("#"))
    assert n_in == n_out == 2
