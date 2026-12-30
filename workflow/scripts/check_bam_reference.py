"""Validate a user-supplied, pre-aligned BAM and stage it for the workflow.

Used by rule stage_bam (start_from_bam mode). The checks below all guard against
failures that would otherwise surface much later, and far less legibly:

* an unsorted BAM is rejected by the SV callers;
* a missing BAI index makes every caller and mosdepth fail;
* contigs that disagree with the reference produce silent nonsense in
  `bcftools reheader --fai` (workflow/rules/merging.smk, workflow/rules/genotyping.smk)
  and raise KeyError inside workflow/scripts/vcf_sv_specification.py;
* an @RG SM tag that differs from sample_name makes samplot emit empty plots,
  because rule samplot_plot passes `--sample_ids {sample_id}`.

An accepted BAM is symlinked to --output-bam. The exception is a BAM whose header has no
@RG line at all: a copy carrying a read group named after the sample is written there
instead, and indexed. The input is never modified. An @RG line naming another sample is
rejected, not relabelled, because it may mean the wrong file was declared.

Every problem found is reported, not just the first, so that a mis-specified BAM
can be fixed in one pass.
"""

import argparse
import os
import sys

import pysam

# How the reads given to SVJedi-graph were obtained (--reads-source), as written to the
# report. "bam-derived" means the sample sheet left the `fastq` column blank and rule
# bam_to_fastq recovered the reads from one of this individual's BAMs; which aligner's is
# a run-level choice (--reads-aligner), so both texts below name it rather than assume it.
READS_SOURCES = {
    "sample-sheet": "declared in the sample sheet (rule stage_fastq)",
    "bam-derived": "extracted from the {aligner} BAM (rule bam_to_fastq)",
}

READS_CAVEATS = {
    "sample-sheet": (
        "The reads are the files declared in the `fastq` column of the sample sheet,\n"
        "used as supplied.\n"
    ),
    "bam-derived": (
        "CAVEAT: no `fastq` file was declared for this individual, so the reads were\n"
        "extracted from the {aligner} BAM with `samtools fastq -F 0x900`. They are not\n"
        "the sequenced reads: secondary and supplementary records are excluded (they\n"
        "would otherwise be counted as extra reads), reads the aligner never wrote\n"
        "(e.g. unmapped reads dropped by minimap2 --sam-hit-only) are absent, and bases\n"
        "removed by hard clipping cannot be recovered. Declare the reads in the sample\n"
        "sheet if the original FASTQ is available.\n"
    ),
}


def read_header(bam_path, bai_path=None):
    """Return the BAM header as a plain dict, and whether a BAI index is present.

    pysam exposes the header as a dict in old versions and as an AlignmentHeader
    object from 0.14 onwards; both are handled here.
    """
    with pysam.AlignmentFile(bam_path, "rb", index_filename=bai_path) as bam:
        header = bam.header
        header = header.to_dict() if hasattr(header, "to_dict") else dict(header)
        has_index = bam.has_index()
    return header, has_index


def read_fai(fai_path):
    """Parse a samtools faidx index into an ordered {contig: length} mapping."""
    lengths = {}
    with open(fai_path) as fai:
        for line in fai:
            if not line.strip():
                continue
            fields = line.split("\t")
            lengths[fields[0]] = int(fields[1])
    return lengths


def check_sorted(header):
    sort_order = header.get("HD", {}).get("SO")
    if sort_order != "coordinate":
        return [
            "BAM is not coordinate-sorted (@HD SO:{}). "
            "Sort it with `samtools sort` before running in start_from_bam mode.".format(
                sort_order or "absent"
            )
        ]
    return []


def check_index(has_index):
    if not has_index:
        return ["BAM index could not be opened. Create it with `samtools index`."]
    return []


def check_contigs(header, reference_lengths):
    """Every BAM contig must exist in the reference with an identical length."""
    problems = []
    bam_contigs = [(sq["SN"], int(sq["LN"])) for sq in header.get("SQ", [])]

    if not bam_contigs:
        return ["BAM header declares no @SQ contigs."]

    missing = [name for name, _ in bam_contigs if name not in reference_lengths]
    if missing:
        problems.append(
            "{} contig(s) in the BAM are absent from the reference: {}{}. "
            "The BAM was most likely aligned against a differently named copy of the "
            "assembly (RefSeq/UCSC vs GenBank naming). Set `reference_fasta` in "
            "config.yaml to the exact FASTA used for the alignment.".format(
                len(missing),
                ", ".join(missing[:10]),
                ", ..." if len(missing) > 10 else "",
            )
        )

    mismatched = [
        f"{name} (BAM {length} bp, reference {reference_lengths[name]} bp)"
        for name, length in bam_contigs
        if name in reference_lengths and reference_lengths[name] != length
    ]
    if mismatched:
        problems.append(
            "{} contig(s) have a different length in the BAM and in the reference: "
            "{}{}. These are different assemblies, not just different names.".format(
                len(mismatched),
                "; ".join(mismatched[:10]),
                "; ..." if len(mismatched) > 10 else "",
            )
        )

    return problems


def check_read_group(header, sample_id):
    """Any @RG SM tag must match the sample_name given in the sample sheet.

    A header without any @RG line passes: stage() adds one.
    """
    read_groups = header.get("RG", [])
    if not read_groups:
        return []

    wrong = sorted({rg.get("SM", "<absent>") for rg in read_groups} - {sample_id})
    if wrong:
        return [
            "@RG SM tag(s) {} do not match the sample_name '{}' from the sample sheet. "
            "rule samplot_plot selects reads by sample id and would produce empty "
            "plots. Fix the tag with `samtools addreplacerg`, or change sample_name "
            "to match the BAM.".format(
                ", ".join(f"'{s}'" for s in wrong), sample_id
            )
        ]
    return []


def stage(bam, bai, output_bam, output_bai, sample_id, add_read_group, threads=1):
    """Expose an accepted BAM and its index at the canonical paths.

    Without add_read_group both are symlinked. With it, a tagged copy is written and
    indexed: every read gets RG:Z:<sample_id>, replacing any tag that no @RG line
    declared.
    """
    # A previous run may have left a link to the user's file: never write through it.
    for path in (output_bam, output_bai):
        if os.path.lexists(path):
            os.remove(path)

    if not add_read_group:
        os.symlink(os.path.realpath(bam), output_bam)
        os.symlink(os.path.realpath(bai), output_bai)
        return

    # Written under a temporary name, so an interrupted job leaves no truncated BAM.
    tmp_bam = f"{output_bam}.tmp"
    pysam.addreplacerg(
        "-m", "overwrite_all",
        "-r", f"ID:{sample_id}",
        "-r", f"SM:{sample_id}",
        "-O", "BAM",
        "-@", str(threads - 1),
        "-o", tmp_bam,
        bam,
        catch_stdout=False,
    )  # fmt: skip
    os.replace(tmp_bam, output_bam)
    # The input index does not apply: the rewritten file has different offsets.
    pysam.index("-b", "-@", str(threads - 1), output_bam, output_bai, catch_stdout=False)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--bam", required=True, help="user-supplied pre-aligned BAM")
    parser.add_argument(
        "--bai",
        default=None,
        help="BAI index of the BAM, when it is not next to the BAM (generated index)",
    )
    parser.add_argument("--fai", required=True, help="samtools faidx index of the reference")
    parser.add_argument("--sample-id", required=True, help="sample_name from the sample sheet")
    parser.add_argument("--aligner", required=True, help="aligner the BAM was produced with")
    parser.add_argument(
        "--reads-source",
        required=True,
        choices=("sample-sheet", "bam-derived"),
        help="where the reads given to SVJedi-graph come from: the fastq column of the "
        "sample sheet, or extraction from a BAM (rule bam_to_fastq)",
    )
    parser.add_argument(
        "--reads-aligner",
        default="",
        help="with --reads-source bam-derived, the aligner whose BAM the reads were "
        "extracted from",
    )
    parser.add_argument("--report", required=True, help="path of the provenance report to write")
    parser.add_argument("--output-bam", required=True, help="canonical path of the staged BAM")
    parser.add_argument("--output-bai", required=True, help="canonical path of its index")
    parser.add_argument("--threads", type=int, default=1, help="threads to rewrite the BAM")
    args = parser.parse_args()

    header, has_index = read_header(args.bam, args.bai)
    reference_lengths = read_fai(args.fai)

    problems = (
        check_sorted(header)
        + check_index(has_index)
        + check_contigs(header, reference_lengths)
        + check_read_group(header, args.sample_id)
    )

    if problems:
        sys.stderr.write(
            f"\n{len(problems)} check(s) failed for the {args.aligner} BAM '{args.bam}':\n\n"
        )
        for problem in problems:
            sys.stderr.write(f"  * {problem}\n\n")
        sys.exit(1)

    add_read_group = not header.get("RG")
    if add_read_group:
        sys.stderr.write(
            f"No @RG line in '{args.bam}': writing a copy tagged SM:{args.sample_id} "
            f"to '{args.output_bam}'.\n"
        )
    stage(
        args.bam,
        args.bai,
        args.output_bam,
        args.output_bai,
        args.sample_id,
        add_read_group,
        args.threads,
    )

    bam_contigs = header.get("SQ", [])
    # Contigs present in the reference but not in the BAM are legitimate (the BAM may
    # have been aligned against a subset), but worth recording.
    absent_from_bam = len(reference_lengths) - len(bam_contigs)

    with open(args.report, "w") as report:
        report.write("Pre-aligned BAM accepted by EvolSV (start_from_bam mode)\n")
        report.write("=" * 56 + "\n\n")
        report.write(f"aligner:          {args.aligner}\n")
        report.write(f"source BAM:       {args.bam}\n")
        report.write(f"reference index:  {args.fai}\n")
        report.write(f"sample id:        {args.sample_id}\n")
        report.write(
            "read group:       {}\n".format(
                "added by the pipeline (the input header had no @RG line)"
                if add_read_group
                else "taken from the input"
            )
        )
        report.write(
            f"reads:            {READS_SOURCES[args.reads_source].format(aligner=args.reads_aligner)}\n"
        )
        report.write("sort order:       coordinate\n")
        report.write(f"BAM contigs:      {len(bam_contigs)}\n")
        report.write(f"reference contigs: {len(reference_lengths)}\n")
        report.write(
            f"reference contigs absent from the BAM: {absent_from_bam}\n\n"
        )
        report.write(
            "CAVEAT: in start_from_bam mode the chopper read filters\n"
            "(chopper_quality, chopper_minlength, chopper_maxlength, chopper_headcrop,\n"
            "chopper_tailcrop) are NOT applied. The alignment is used as supplied, and\n"
            "the reads passed to SVJedi-graph for genotyping are unfiltered.\n"
            "Read-level QC (FastQC, NanoPlot) is skipped; alignment QC is still\n"
            "produced in mapping_QC/ and callability/.\n"
        )
        report.write(
            "\n" + READS_CAVEATS[args.reads_source].format(aligner=args.reads_aligner)
        )


if __name__ == "__main__":
    main()
