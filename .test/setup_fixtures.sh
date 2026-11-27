#!/usr/bin/env bash
# Generate the placeholder fixtures used by the CI dry-run tests (.test/test_dryrun.py).
#
# These are NOT test data. `snakemake -n` never reads the content of an input file,
# and the start_from_bam validation in workflow/rules/common.smk:17-56 only checks
# that each declared BAM/BAI/FASTQ exists and is non-empty. A few bytes per file is
# therefore enough to build the BAM-mode DAG. Running the pipeline for real on these
# files would fail immediately, by design.
#
# Fixtures are generated rather than committed because .gitignore excludes *.tsv,
# *.fa and *.txt repo-wide, and .test/fixtures/ outright.
#
# The files under fixtures/bad/ are deliberately malformed: each one trips exactly one
# of the WorkflowError branches in workflow/rules/common.smk so the negative tests can
# assert that the pipeline still refuses bad input at DAG-construction time.
set -euo pipefail

fixtures="$(dirname "$0")/fixtures"
bad="$fixtures/bad"
mkdir -p "$fixtures" "$bad"

# Genome accession must match config/samples.tsv so both dry-run modes agree.
genome="GCA_947247005.1"
sample="SAMEA8724893"

# The first of the two SRA runs listed in config/samples.tsv. samples_single_run.tsv
# keeps only this one, so the tests can prove the sheet drives the download_sra count.
sra="ERR10287556"

printf '>chr1\nACGTACGTACGT\n' > "$fixtures/ref.fna"

# Local assembly metadata for ref.fna (config keys sequence_report, assembly_data_report).
# NCBI JSON Lines format, reduced to the fields the workflow reads. The contig name and
# length match ref.fna, so rule check_reference_names would accept it.
printf '{"assemblyAccession": "%s", "chrName": "1", "role": "assembled-molecule", "length": 12, "genbankAccession": "chr1", "assignedMoleculeLocationType": "Chromosome"}\n' \
    "$genome" > "$fixtures/sequence_report.jsonl"
printf '{"accession": "%s", "organism": {"organismName": "Fixture"}}\n' \
    "$genome" > "$fixtures/assembly_data_report.jsonl"

for aligner in minimap2 ngmlr; do
    printf 'placeholder\n' > "$fixtures/${sample}_${aligner}.bam"
    printf 'placeholder\n' > "$fixtures/${sample}_${aligner}.bam.bai"
done
printf 'placeholder\n' > "$fixtures/${sample}_reads.fastq.gz"

good_minimap2="$fixtures/${sample}_minimap2.bam"
good_ngmlr="$fixtures/${sample}_ngmlr.bam"
good_fastq="$fixtures/${sample}_reads.fastq.gz"

# ---------------------------------------------------------------------------
# Sample sheets for the FASTQ entry point
# ---------------------------------------------------------------------------

# A single SRA run. config/samples.tsv has two, so `download_sra` must drop to 1 here.
{
    printf 'sample_name\tsra\tgenome\n'
    printf '%s\t%s\t%s\n' "$sample" "$sra" "$genome"
} > "$fixtures/samples_single_run.tsv"

# ---------------------------------------------------------------------------
# Sample sheets for the pre-aligned BAM entry point
# ---------------------------------------------------------------------------

# Writes a start_from_bam sample sheet. Any argument may be the empty string, which is
# how the "column left blank" failure modes are expressed.
# usage: write_bam_sheet <path> <bam_minimap2> <bam_ngmlr> <fastq>
write_bam_sheet() {
    local path="$1" bam_minimap2="$2" bam_ngmlr="$3" fastq="$4"
    {
        printf 'sample_name\tsra\tgenome\tbam_minimap2\tbam_ngmlr\tfastq\n'
        # The sra column is intentionally empty: no SRA download happens in start_from_bam mode.
        printf '%s\t\t%s\t%s\t%s\t%s\n' \
            "$sample" "$genome" "$bam_minimap2" "$bam_ngmlr" "$fastq"
    } > "$path"
}

write_bam_sheet "$fixtures/samples_bam.tsv" "$good_minimap2" "$good_ngmlr" "$good_fastq"

# The fastq column left blank: a supported shape, not a failure. The reads are extracted
# from the minimap2 BAM by rule bam_to_fastq instead of rule stage_fastq.
write_bam_sheet "$fixtures/samples_bam_no_fastq.tsv" "$good_minimap2" "$good_ngmlr" ""

# The minimap2 alignment is a CRAM, which rule convert_cram_to_bam decodes before rule
# stage_bam sees it. Its .crai is required, like a BAM's .bai.
printf 'placeholder\n' > "$fixtures/${sample}_minimap2.cram"
printf 'placeholder\n' > "$fixtures/${sample}_minimap2.cram.crai"
write_bam_sheet "$fixtures/samples_bam_cram.tsv" \
    "$fixtures/${sample}_minimap2.cram" "$good_ngmlr" "$good_fastq"

# --- failure modes -----------------------------------------------------------

# check_readable_file: path does not exist.
write_bam_sheet "$bad/samples_missing_bam.tsv" \
    "$bad/does_not_exist_minimap2.bam" "$good_ngmlr" "$good_fastq"

# check_readable_file: path exists but is zero bytes.
: > "$bad/empty_minimap2.bam"
printf 'placeholder\n' > "$bad/empty_minimap2.bam.bai"
write_bam_sheet "$bad/samples_empty_bam.tsv" \
    "$bad/empty_minimap2.bam" "$good_ngmlr" "$good_fastq"

# resolve_alignment_index: a readable BAM with neither <bam>.bai nor <stem>.bai next to it.
printf 'placeholder\n' > "$bad/noindex_minimap2.bam"
rm -f "$bad/noindex_minimap2.bam.bai" "$bad/noindex_minimap2.bai"
write_bam_sheet "$bad/samples_no_index.tsv" \
    "$bad/noindex_minimap2.bam" "$good_ngmlr" "$good_fastq"

# resolve_alignment_index: a readable CRAM with neither <cram>.crai nor <stem>.crai.
printf 'placeholder\n' > "$bad/nocrai_minimap2.cram"
rm -f "$bad/nocrai_minimap2.cram.crai" "$bad/nocrai_minimap2.crai"
write_bam_sheet "$bad/samples_no_crai.tsv" \
    "$bad/nocrai_minimap2.cram" "$good_ngmlr" "$good_fastq"

# The bam_ngmlr column is blank: the ensemble needs one BAM per aligner.
write_bam_sheet "$bad/samples_no_ngmlr.tsv" "$good_minimap2" "" "$good_fastq"

# ---------------------------------------------------------------------------
# Several individuals in one sample sheet
# ---------------------------------------------------------------------------

# A second individual with one SRA run. The accession is a placeholder: a dry run never
# downloads it. The first individual keeps its two runs from config/samples.tsv, so the
# tests can check that runs are merged per individual and never across individuals.
sample2="SAMEA0000002"
sra2="ERR00000001"

{
    printf 'sample_name\tsra\tgenome\n'
    printf '%s\t%s\t%s\n' "$sample" "ERR10287556" "$genome"
    printf '%s\t%s\t%s\n' "$sample" "ERR10287555" "$genome"
    printf '%s\t%s\t%s\n' "$sample2" "$sra2" "$genome"
} > "$fixtures/samples_multi.tsv"

for aligner in minimap2 ngmlr; do
    printf 'placeholder\n' > "$fixtures/${sample2}_${aligner}.bam"
    printf 'placeholder\n' > "$fixtures/${sample2}_${aligner}.bam.bai"
done
printf 'placeholder\n' > "$fixtures/${sample2}_reads.fastq.gz"

{
    printf 'sample_name\tsra\tgenome\tbam_minimap2\tbam_ngmlr\tfastq\n'
    printf '%s\t\t%s\t%s\t%s\t%s\n' "$sample" "$genome" "$good_minimap2" "$good_ngmlr" "$good_fastq"
    printf '%s\t\t%s\t%s\t%s\t%s\n' "$sample2" "$genome" \
        "$fixtures/${sample2}_minimap2.bam" "$fixtures/${sample2}_ngmlr.bam" \
        "$fixtures/${sample2}_reads.fastq.gz"
} > "$fixtures/samples_bam_multi.tsv"

# Two individuals, only one of which declares its reads. Both rules that write
# {genome}_filtered.fastq.gz are then in the same DAG, which is what their
# wildcard_constraints have to keep unambiguous (see workflow/rules/bam_input.smk).
{
    printf 'sample_name\tsra\tgenome\tbam_minimap2\tbam_ngmlr\tfastq\n'
    printf '%s\t\t%s\t%s\t%s\t%s\n' "$sample" "$genome" "$good_minimap2" "$good_ngmlr" "$good_fastq"
    printf '%s\t\t%s\t%s\t%s\t\n' "$sample2" "$genome" \
        "$fixtures/${sample2}_minimap2.bam" "$fixtures/${sample2}_ngmlr.bam"
} > "$fixtures/samples_bam_mixed_fastq.tsv"

# --- failure modes -----------------------------------------------------------

# Two individuals on two different reference genomes.
{
    printf 'sample_name\tsra\tgenome\n'
    printf '%s\t%s\t%s\n' "$sample" "$sra" "$genome"
    printf '%s\t%s\t%s\n' "$sample2" "$sra2" "GCA_000000001.1"
} > "$bad/samples_two_genomes.tsv"

# One individual declares two bam_minimap2 files on two rows.
{
    printf 'sample_name\tsra\tgenome\tbam_minimap2\tbam_ngmlr\tfastq\n'
    printf '%s\t\t%s\t%s\t%s\t%s\n' "$sample" "$genome" "$good_minimap2" "$good_ngmlr" "$good_fastq"
    printf '%s\t\t%s\t%s\t\t\n' "$sample" "$genome" "$fixtures/${sample2}_minimap2.bam"
} > "$bad/samples_duplicate_bam.tsv"

# A sample_name that cannot be a directory name.
{
    printf 'sample_name\tsra\tgenome\n'
    printf '%s\t%s\t%s\n' "bad/name" "$sra" "$genome"
} > "$bad/samples_bad_name.tsv"

# ---------------------------------------------------------------------------
# Sample sheets for the FASTQ entry point with local reads (fastq column)
# ---------------------------------------------------------------------------

# A genuine (tiny) gzip, so rule stage_local_fastq's `gzip -t` would accept it.
printf '@r1\nACGT\n+\nIIII\n' | gzip -c > "$fixtures/${sample}_local_run1.fastq.gz"
printf '@r1\nACGT\n+\nIIII\n' | gzip -c > "$fixtures/${sample}_local_run2.fastq.gz"

# Both runs local: nothing is downloaded from SRA. The sra column is only a run label.
{
    printf 'sample_name\tsra\tgenome\tfastq\n'
    printf '%s\t%s\t%s\t%s\n' "$sample" "LOCAL1" "$genome" "$fixtures/${sample}_local_run1.fastq.gz"
    printf '%s\t%s\t%s\t%s\n' "$sample" "LOCAL2" "$genome" "$fixtures/${sample}_local_run2.fastq.gz"
} > "$fixtures/samples_local_fastq.tsv"

# One SRA run and one local run for the same individual.
{
    printf 'sample_name\tsra\tgenome\tfastq\n'
    printf '%s\t%s\t%s\t\n' "$sample" "$sra" "$genome"
    printf '%s\t%s\t%s\t%s\n' "$sample" "LOCAL1" "$genome" "$fixtures/${sample}_local_run1.fastq.gz"
} > "$fixtures/samples_local_fastq_mixed.tsv"

# --- failure modes -----------------------------------------------------------

# A local fastq that does not exist.
{
    printf 'sample_name\tsra\tgenome\tfastq\n'
    printf '%s\t%s\t%s\t%s\n' "$sample" "LOCAL1" "$genome" "$bad/does_not_exist_reads.fastq.gz"
} > "$bad/samples_missing_local_fastq.tsv"

# A local fastq with no run label in the sra column.
{
    printf 'sample_name\tsra\tgenome\tfastq\n'
    printf '%s\t\t%s\t%s\n' "$sample" "$genome" "$fixtures/${sample}_local_run1.fastq.gz"
} > "$bad/samples_local_fastq_no_run.tsv"

echo "Wrote fixtures to $fixtures"
