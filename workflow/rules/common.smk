import sys
import os
import tempfile
import random
import string

from pathlib import Path

from snakemake.exceptions import WorkflowError


def rows_of(sample):
    """Sample-sheet rows of one individual, always as a DataFrame.

    samples.loc[sample] is avoided on purpose: it returns a Series for an individual
    with one row and a DataFrame for an individual with several rows.
    """
    return samples[samples["sample_name"] == sample]


def runs_of(sample):
    """SRA runs of one individual. Empty cells are possible in start_from_bam mode."""
    return [run for run in rows_of(sample)["sra"] if run]


def run_qc_files(wildcards, pattern):
    """Per-run QC files of one individual, required before its reads are aligned."""
    return expand(
        f"{{wdir}}/{{sample}}/{pattern}",
        wdir=wildcards.wdir,
        sample=wildcards.sample,
        run=runs_of(wildcards.sample),
    )


def per_individual(pattern, **wildcards):
    """Expand a {wdir}/{sample}/ target for every individual in the sample sheet."""
    return expand(pattern, wdir=wdir, genome=genome, sample=individuals, **wildcards)


# Sequencing-technology presets. Each entry is an ordinary config key: the preset only
# supplies a default (config.setdefault below), so a value set explicitly in the config
# file still wins.
#
# cuteSV clustering values are the author's per-technology recommendations,
# https://github.com/tjiangHIT/cuteSV#recommendation-parameters
# Sniffles2, SVIM, DeBreak and SVJedi-graph publish no technology presets, so nothing
# else in the workflow is technology-dependent. chopper is deliberately absent too:
# chopper_quality: 10 suits HiFi and modern ONT alike (see README).
# longqc_preset is the LongQC -x preset. For ONT it assumes a ligation kit (SQK-LSK);
# set longqc_preset: ont-rapid for rapid kits.
TECH_PRESETS = {
    "hifi": {
        "minimap_ax": "map-hifi",
        "ngmlr_preset": "pacbio",
        "read_group_platform": "PACBIO",  # a SAM specification @RG PL value
        "max_cluster_bias_INS": 1000,
        "diff_ratio_merging_INS": 0.9,
        "max_cluster_bias_DEL": 1000,
        "diff_ratio_merging_DEL": 0.5,
        "longqc_preset": "pb-hifi",
    },
    "ont": {
        "minimap_ax": "map-ont",
        "ngmlr_preset": "ont",
        "read_group_platform": "ONT",
        "max_cluster_bias_INS": 100,
        "diff_ratio_merging_INS": 0.3,
        "max_cluster_bias_DEL": 100,
        "diff_ratio_merging_DEL": 0.3,
        "longqc_preset": "ont-ligation",
    },
}

# The -x choices of LongQC 1.2.0c (longQC.py). Checked here, so a typo stops the run
# before the DAG is built rather than when the first LongQC job starts.
LONGQC_PRESETS = (
    "pb-rs2",
    "pb-sequel",
    "pb-hifi",
    "ont-ligation",
    "ont-rapid",
    "ont-1dsq",
)

sequencing_technology = str(config.get("sequencing_technology", "hifi")).strip().lower()
if sequencing_technology not in TECH_PRESETS:
    raise WorkflowError(
        "Unknown sequencing_technology '{}'. Supported values are: {}.".format(
            config.get("sequencing_technology"), ", ".join(sorted(TECH_PRESETS))
        )
    )
for preset_key, preset_value in TECH_PRESETS[sequencing_technology].items():
    config.setdefault(preset_key, preset_value)

if config["longqc_preset"] not in LONGQC_PRESETS:
    raise WorkflowError(
        "Unknown longqc_preset '{}'. Supported values are: {}.".format(
            config["longqc_preset"], ", ".join(LONGQC_PRESETS)
        )
    )


def config_flag(key):
    """Read a boolean config key.

    `--config key=false` gives the string "false", which Python treats as true, so
    strings are parsed explicitly and any other value is rejected.
    """
    value = config[key]
    if isinstance(value, bool):
        return value
    if str(value).strip().lower() in ("true", "false"):
        return str(value).strip().lower() == "true"
    raise WorkflowError(
        "Config key '{}' must be true or false. Found: '{}'.".format(key, value)
    )


# Input mode. When True, the SRA download, read QC and alignment stages are replaced
# by staging user-supplied, pre-aligned BAM files (one per aligner) and their reads.
config.setdefault("start_from_bam", False)
bam_mode = config_flag("start_from_bam")

# Optional annotations of the final VCF (rules/annotate.smk). Off by default.
config.setdefault("truvari_grm", False)
config.setdefault("truvari_repeatmasker", False)
run_grm = config_flag("truvari_grm")
run_repeatmasker = config_flag("truvari_repeatmasker")

# RepeatMasker takes its repeats from a user FASTA or from a Dfam species. There is no
# default: Truvari's own is `-species human`, which would mislead for other organisms.
repeatmasker_library = str(config.get("repeatmasker_library") or "")
repeatmasker_species = str(config.get("repeatmasker_species") or "")
repeatmasker_famdb = str(config.get("repeatmasker_famdb") or "")
if run_repeatmasker:
    if bool(repeatmasker_library) == bool(repeatmasker_species):
        raise WorkflowError(
            "truvari_repeatmasker is true: set exactly one of the config keys "
            "'repeatmasker_library' or 'repeatmasker_species'."
        )
    if repeatmasker_species and not os.path.isdir(repeatmasker_famdb):
        raise WorkflowError(
            "Config key 'repeatmasker_species' needs 'repeatmasker_famdb' to be a "
            "directory of Dfam FamDB *.h5 files. Found: '{}'.".format(
                repeatmasker_famdb
            )
        )


def check_readable_file(path, description, declared_in=None):
    """Fail at DAG construction time rather than deep into an expensive run.

    declared_in names where the path comes from; it defaults to the sample sheet.
    """
    declared_in = declared_in or config["samples"]
    if not path:
        raise WorkflowError(
            "start_from_bam is set but no {} was declared in {}.".format(
                description, declared_in
            )
        )
    if not Path(path).is_file():
        raise WorkflowError(
            "The {} '{}' declared in {} does not exist.".format(
                description, path, declared_in
            )
        )
    if Path(path).stat().st_size == 0:
        raise WorkflowError(
            "The {} '{}' declared in {} is empty.".format(
                description, path, declared_in
            )
        )
    return path


# Source of the reference genome and of its assembly metadata. Only three combinations
# are valid, so the metadata always describes the FASTA it is used with:
#   ncbi         nothing local: FASTA and metadata downloaded from NCBI
#   local_fasta  reference_fasta only: local FASTA, metadata downloaded from NCBI
#   local        reference_fasta + sequence_report (+ optional assembly_data_report):
#                nothing is downloaded
reference_fasta = str(config.get("reference_fasta") or "")
sequence_report = str(config.get("sequence_report") or "")
assembly_data_report = str(config.get("assembly_data_report") or "")

if sequence_report and not reference_fasta:
    raise WorkflowError(
        "sequence_report is set but reference_fasta is not. A local sequence report "
        "must describe a local FASTA: set reference_fasta too, or remove sequence_report."
    )
if assembly_data_report and not sequence_report:
    raise WorkflowError(
        "assembly_data_report is set but sequence_report is not. Local assembly "
        "metadata needs both reference_fasta and sequence_report."
    )
for key, path in [
    ("reference_fasta", reference_fasta),
    ("sequence_report", sequence_report),
    ("assembly_data_report", assembly_data_report),
]:
    if path:
        check_readable_file(path, f"{key} file", declared_in="the config file")

if sequence_report:
    reference_source = "local"
elif reference_fasta:
    reference_source = "local_fasta"
else:
    reference_source = "ncbi"


def is_cram(path):
    """Whether a path declared in a bam_<aligner> column is a CRAM, by its extension."""
    return Path(path).suffix.lower() == ".cram"


def find_bam_index(path):
    """Locate the BAI of a user-supplied BAM, or return None when there is none.

    samtools writes the index either as <file>.bai or, with `samtools index -o`, as
    <file without extension>.bai. Both layouts are accepted (a CSI index is not). A BAM
    without a BAI is indexed by rule index_input_bam. A CRAM needs no index, because
    rule convert_cram_to_bam decodes it sequentially.
    """
    for candidate in (f"{path}.bai", str(Path(path).with_suffix(".bai"))):
        if Path(candidate).is_file():
            return candidate
    return None


if bam_mode:
    # Keyed by (individual, aligner). One pre-aligned BAM per aligner: the eight
    # callsets of the ensemble stay independent. Reusing a single alignment for both
    # aligners would make Jasmine count the same evidence twice (see rules/merging.smk).
    input_bams = {}
    input_bais = {}
    input_fastqs = {}
    # A CRAM declared in a bam_<aligner> column is decoded to BAM by rule
    # convert_cram_to_bam, and input_bams/input_bais point at that rule's output
    # instead, so rule stage_bam validates the converted BAM like any other.
    input_crams = {}
    # BAMs declared without a BAI: rule index_input_bam indexes them into wdir.
    input_unindexed = []
    for individual in individuals:
        rows = rows_of(individual)
        for aligner in aligners:
            declared = [bam for bam in rows[f"bam_{aligner}"] if bam]
            if len(declared) > 1:
                raise WorkflowError(
                    "Individual '{}' declares {} bam_{} files in {}. Declare exactly "
                    "one BAM per aligner per individual.".format(
                        individual, len(declared), aligner, config["samples"]
                    )
                )
            bam = check_readable_file(
                declared[0] if declared else "",
                f"bam_{aligner} file for individual '{individual}'",
            )
            if is_cram(bam):
                # The CRAI is not used; the BAI of the converted BAM is built by rule
                # convert_cram_to_bam.
                converted = (
                    f"{wdir}/{individual}/bam/cram/{genome}_{aligner}_from_cram.bam"
                )
                input_crams[(individual, aligner)] = bam
                input_bams[(individual, aligner)] = converted
                input_bais[(individual, aligner)] = f"{converted}.bai"
            else:
                input_bams[(individual, aligner)] = bam
                bai = find_bam_index(bam)
                if bai is None:
                    bai = f"{wdir}/{individual}/bam/index/{genome}_{aligner}_input.bam.bai"
                    input_unindexed.append((individual, aligner))
                input_bais[(individual, aligner)] = bai

        # Reads are still needed: SVJedi-graph genotypes by mapping reads onto a
        # variation graph, which a linear BAM cannot substitute for. The column is
        # optional: left blank, the reads are extracted back out of the minimap2 BAM
        # by rule bam_to_fastq (see rules/bam_input.smk).
        input_fastqs[individual] = [
            check_readable_file(f, f"fastq file for individual '{individual}'")
            for f in rows["fastq"]
            if f
        ]

    # Individuals whose reads come from the sample sheet, and those whose reads are
    # extracted from their minimap2 BAM. These two lists are the wildcard_constraints
    # of rules stage_fastq and bam_to_fastq, which both produce
    # {wdir}/{sample}/fastq/{genome}_filtered.fastq.gz: the split keeps their wildcard
    # domains disjoint, so the output is never ambiguous.
    fastq_individuals = [i for i in individuals if input_fastqs[i]]
    bam_fastq_individuals = [i for i in individuals if not input_fastqs[i]]

    # The alignment that bam_to_fastq extracts reads from. The first selected aligner:
    # with `aligners` in canonical order this is minimap2 whenever minimap2 is selected,
    # and hardcoding it would break an ngmlr-only run, whose minimap2 BAM never exists.
    reads_aligner = aligners[0]

    # Reads reconstructed from an alignment are not the reads that were sequenced (see
    # the caveats on rule bam_to_fastq), so the choice is logged rather than silent.
    if bam_fastq_individuals:
        logger.info(
            "start_from_bam: no 'fastq' declared in {} for {}. Their reads will be "
            "extracted from the {} BAM (rule bam_to_fastq).".format(
                config["samples"], ", ".join(bam_fastq_individuals), reads_aligner
            )
        )

    if input_unindexed:
        logger.info(
            "start_from_bam: no BAI found for {}. They will be indexed into {} "
            "(rule index_input_bam).".format(
                ", ".join(f"{i} ({a})" for i, a in sorted(input_unindexed)), wdir
            )
        )

    # Decoding depends on the reference the CRAM was encoded against, so the
    # conversion is logged rather than silent.
    if input_crams:
        logger.info(
            "start_from_bam: CRAM input declared in {} for {}. They will be decoded to "
            "BAM against the workflow reference (rule convert_cram_to_bam).".format(
                config["samples"],
                ", ".join(f"{i} ({a})" for i, a in sorted(input_crams)),
            )
        )


if not bam_mode:
    # FASTQ entry point. A row whose `fastq` column holds a path is a local run: rule
    # stage_local_fastq exposes that file instead of rule download_sra fetching the run
    # from SRA. The `sra` column stays the run ID (a label for a local run), so the
    # per-run QC directories are named the same way for both sources, and local and SRA
    # runs can be mixed in one sheet.
    local_run_fastqs = {}
    for _, row in samples.iterrows():
        if not row["fastq"]:
            continue
        if not row["sra"]:
            raise WorkflowError(
                "Individual '{}' declares the local fastq '{}' in {} with an empty sra "
                "column. In FASTQ mode the sra column is the run ID: give the local "
                "run a label there (any name made of letters, digits, '.', '_' or "
                "'-').".format(row["sample_name"], row["fastq"], config["samples"])
            )
        if not re.fullmatch(r"[A-Za-z0-9._-]+", row["sra"]):
            raise WorkflowError(
                "Invalid run ID '{}' in {}. Use only letters, digits, '.', '_' "
                "and '-'.".format(row["sra"], config["samples"])
            )
        path = check_readable_file(
            row["fastq"],
            f"fastq file for run '{row['sra']}'",
        )
        if local_run_fastqs.get(row["sra"], path) != path:
            raise WorkflowError(
                "Run '{}' is declared with two different fastq files in {}: '{}' and "
                "'{}'.".format(
                    row["sra"], config["samples"], local_run_fastqs[row["sra"]], path
                )
            )
        local_run_fastqs[row["sra"]] = path

    # A run must be either local or downloaded, never both: rule download_sra and rule
    # stage_local_fastq write the same path, so their `run` domains must be disjoint.
    downloaded_runs = [r for r in sra_runs if r not in local_run_fastqs]
    mixed = sorted(
        r
        for r in local_run_fastqs
        if any(not f for f in samples.loc[samples["sra"] == r, "fastq"])
    )
    if mixed:
        raise WorkflowError(
            "Run(s) {} appear in {} both with and without a local fastq. A run is "
            "either local or downloaded from SRA.".format(
                ", ".join("'{}'".format(r) for r in mixed), config["samples"]
            )
        )

    # Where the reads come from changes nothing downstream, but it is logged rather than
    # silent, so a run log says whether SRA was contacted.
    if local_run_fastqs:
        logger.info(
            "Local fastq declared in {} for run(s) {}. They are used instead of an SRA "
            "download (rule stage_local_fastq).".format(
                config["samples"], ", ".join(sorted(local_run_fastqs))
            )
        )


def run_constraint(runs):
    """A `run` wildcard regex matching exactly these runs (never empty)."""
    return "|".join(re.escape(r) for r in runs) if runs else "__no_run__"


def get_mean_cov(summary_file):

    if not Path(summary_file).exists():
        return -1

    with open(summary_file, "r") as f:
        for line in f:
            if line.startswith("total"):
                sample_mean = float(line.split("\t")[3])

    return sample_mean


def get_big_temp(wildcards):
    """Sets a temp dir for rules that need more temp space that is typical on some cluster environments. Defaults to system temp dir."""
    if config["bigtmp"]:
        if config["bigtmp"].endswith("/"):
            return (
                config["bigtmp"]
                + "".join(random.choices(string.ascii_uppercase, k=12))
                + "/"
            )
        else:
            return (
                config["bigtmp"]
                + "/"
                + "".join(random.choices(string.ascii_uppercase, k=12))
                + "/"
            )
    else:
        return tempfile.gettempdir()
