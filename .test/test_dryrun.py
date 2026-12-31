"""Dry-run tests for the EvolSV workflow.

Scope: these tests check that the DAG *builds* for a range of dataset shapes, and that
bad input is still rejected at DAG-construction time. They never execute a rule, so a
green run means "the workflow parses and the guards fire", not "the results are correct".

Run from the repo root with `pytest .test/`. CI runs exactly the same command.

Sibling suite: .test/test_profiles.py checks that the scheduler profiles under profiles/
and the rules defined in workflow/ agree about which rules exist. That one never invokes
snakemake; this one always does.
"""

import re
import subprocess
from pathlib import Path

import pytest

TEST_DIR = Path(__file__).resolve().parent
REPO_ROOT = TEST_DIR.parent

# Rules that only exist on the FASTQ entry point (rules/data_qc.smk + rules/mapping.smk).
# `filter_reads_chopper` is the real rule name; there is no rule called `chopper`.
FASTQ_ENTRY_RULES = (
    "download_sra",
    "longqc",
    "merge_fastq",
    "filter_reads_chopper",
    "minimap2",
    "ngmlr",
)

# One terminal rule behind each group of `rule all` inputs in workflow/Snakefile.
# If any of these disappears from the DAG, a target has silently stopped being built.
RULE_ALL_TERMINALS = (
    "final_vcf",  # {genome}_final.vcf.gz
    "light_vcf",  # {genome}_final_light.vcf.gz
    "final_report",  # {genome}_finalQC.html
    "samplot_plot",  # samplot/*/{DUP,INV,DEL}/index.html
    "callable_bed",  # callability/{genome}_{aligner}_callable_mappable.bed.gz
    "add_mappability",  # callability/{genome}_callable_mappable.bed.gz
    "count_sv",  # sv_counts/{genome}_sv_counts.csv
    "samtools_coverage",  # mapping_QC/{genome}_{aligner}_coverage.tsv
)


def run_dryrun(configfile=None):
    """Run `snakemake -n` from the repo root and return the CompletedProcess.

    Always invoked from REPO_ROOT: workflow/Snakefile hardcodes
    `configfile: "config/config.yaml"` and several rules hardcode workflow/scripts/...,
    so `--directory` must not be used.

    profiles/ci supplies `default-resources: cpus_per_task`, which many rules
    interpolate into shell: as {resources.cpus_per_task}. Without it, --printshellcmds
    fails to format those rules.
    """
    command = [
        "snakemake",
        "-s", "workflow/Snakefile",
        "-n",
        "-p",
        "--profile", "profiles/ci",
    ]
    # One path, or several stacked in order (later files override earlier ones).
    if isinstance(configfile, (list, tuple)):
        command += ["--configfile", *configfile]
    elif configfile is not None:
        command += ["--configfile", configfile]

    return subprocess.run(
        command, cwd=REPO_ROOT, capture_output=True, text=True, check=False
    )


def run_with_config(*overrides):
    """Dry run of the default config with `--config key=value` overrides."""
    command = [
        "snakemake", "-s", "workflow/Snakefile", "-n", "-p", "--profile", "profiles/ci",
    ]
    if overrides:
        command += ["--config", *overrides]
    return subprocess.run(
        command, cwd=REPO_ROOT, capture_output=True, text=True, check=False
    )


def parse_job_stats(output):
    """Parse snakemake's `Job stats:` table into {rule_name: count}.

    Reading the table rather than grepping the whole log means an assertion cannot be
    satisfied by the same word turning up in a file path or in the `Reasons:` section.

    Snakemake prints the table twice in a dry run (once up front, once at the end); the
    two are identical, so the first is used.
    """
    lines = output.splitlines()
    for index, line in enumerate(lines):
        if line.strip() == "Job stats:":
            break
    else:
        raise AssertionError("no 'Job stats:' table in snakemake output:\n" + output)

    counts = {}
    # Skip the "job    count" header and the dashed rule beneath it.
    for line in lines[index + 3:]:
        match = re.fullmatch(r"(\S+)\s+(\d+)", line.strip())
        if not match:
            break
        rule, count = match.groups()
        if rule == "total":
            break
        counts[rule] = int(count)

    assert counts, "parsed an empty 'Job stats:' table from:\n" + output
    return counts


def assert_succeeded(result):
    """Fail with the full snakemake output rather than a bare exit code."""
    assert result.returncode == 0, (
        f"snakemake dry run failed with exit code {result.returncode}\n"
        f"--- stdout ---\n{result.stdout}\n--- stderr ---\n{result.stderr}"
    )


# ---------------------------------------------------------------------------
# Positive cases: different dataset shapes must all build a DAG
# ---------------------------------------------------------------------------

# The end-to-end dataset's config, with datadir moved out of .test/e2e/results/ so the
# dry run does not depend on whether a real end-to-end run has been done in this checkout.
E2E_DRYRUN_CONFIG = (".test/e2e/config.yaml", ".test/config_e2e_dryrun_datadir.yaml")

POSITIVE_CASES = [
    # (case name, configfile or None for the repo default)
    ("default", None),
    ("single-run", ".test/config_single_run.yaml"),
    ("bam-mode", ".test/config_bam.yaml"),
    ("local-reference", ".test/config_local_ref.yaml"),
    ("local-metadata", ".test/config_local_metadata.yaml"),
    ("local-metadata-no-assembly-report", ".test/config_local_metadata_no_asm.yaml"),
    ("no-scaffold-exclusion", ".test/config_no_scaffold_exclusion.yaml"),
    ("bigtmp", ".test/config_bigtmp.yaml"),
    ("config-test", "config/config_test.yaml"),
    ("ont", ".test/config_ont.yaml"),
    ("multi-individual", ".test/config_multi.yaml"),
    ("bam-mode-multi-individual", ".test/config_bam_multi.yaml"),
    ("bam-mode-no-fastq", ".test/config_bam_no_fastq.yaml"),
    ("bam-mode-mixed-fastq", ".test/config_bam_mixed_fastq.yaml"),
    ("minimap2-only", ".test/config_minimap2_only.yaml"),
    ("ngmlr-only", ".test/config_ngmlr_only.yaml"),
    ("bam-mode-one-aligner", ".test/config_bam_one_aligner.yaml"),
    ("local-fastq", ".test/config_local_fastq.yaml"),
    ("local-fastq-mixed", ".test/config_local_fastq_mixed.yaml"),
    # The committed end-to-end dataset (.test/e2e/). Run for real by .test/e2e/run_e2e.sh;
    # dry-running it here catches a dataset that no longer builds a DAG on every push.
    ("e2e-dataset", E2E_DRYRUN_CONFIG),
]

# The callsets Jasmine merges, in the order that fixes its SUPP_VEC bit order (`callsets`
# in workflow/Snakefile). Both aligners, aligner-major.
DEFAULT_CALLSETS = (
    "minimap2_sniffles,minimap2_svim,minimap2_cutesv,minimap2_debreak,"
    "ngmlr_sniffles,ngmlr_svim,ngmlr_cutesv,ngmlr_debreak"
)


@pytest.mark.parametrize("name,configfile", POSITIVE_CASES, ids=[c[0] for c in POSITIVE_CASES])
def test_dag_builds(name, configfile):
    """Every supported dataset shape produces a complete DAG ending in rule all."""
    result = run_dryrun(configfile)
    assert_succeeded(result)
    assert "all" in parse_job_stats(result.stdout)


def test_default_uses_the_fastq_entry_point():
    """The default config downloads reads and aligns them with both aligners."""
    counts = parse_job_stats(run_dryrun().stdout)

    for rule in FASTQ_ENTRY_RULES:
        assert rule in counts, f"{rule} missing from the default DAG"
    # config/samples.tsv declares two SRA runs for the one individual.
    assert counts["download_sra"] == 2
    # One alignment per aligner, then the eight caller x aligner callsets are merged.
    assert counts["minimap2"] == 1
    assert counts["ngmlr"] == 1
    assert counts["jasmine"] == 1


def test_default_runs_both_aligners_over_every_callset():
    """The default `aligners` builds the full 8-callset ensemble.

    The per-callset counts are the ones that would silently halve if `aligners` stopped
    being honoured, or double if a rule kept enumerating the aligners itself.
    """
    counts = parse_job_stats(run_dryrun().stdout)

    for rule in ("svim", "cutesv", "sniffles", "debreak", "samtools_view"):
        assert counts[rule] == 2, f"{rule} should run once per aligner"
    for rule in ("removeBND", "vcf_sv_specification", "basic_filter"):
        assert counts[rule] == 8, f"{rule} should run once per aligner x caller"
    # 3 SV types x 2 aligners, and 3 plottable callers x 2 aligners (no DeBreak plot).
    assert counts["samplot_plot"] == 6
    assert counts["sniffles2plot"] == 6
    # One merge, over all of it.
    assert counts["jasmine"] == 1


@pytest.mark.parametrize(
    "configfile,selected,dropped",
    [
        (".test/config_minimap2_only.yaml", "minimap2", "ngmlr"),
        (".test/config_ngmlr_only.yaml", "ngmlr", "minimap2"),
    ],
    ids=["minimap2-only", "ngmlr-only"],
)
def test_one_aligner_halves_the_ensemble(configfile, selected, dropped):
    """`aligners` with a single entry drops that aligner's half of every stage."""
    result = run_dryrun(configfile)
    assert_succeeded(result)
    counts = parse_job_stats(result.stdout)

    assert counts[selected] == 1
    assert dropped not in counts, f"{dropped} must not be scheduled"
    for rule in ("svim", "cutesv", "sniffles", "debreak", "samtools_view"):
        assert counts[rule] == 1, f"{rule} should run once, for {selected} only"
    for rule in ("removeBND", "vcf_sv_specification", "basic_filter"):
        assert counts[rule] == 4, f"{rule} should run once per caller only"
    assert counts["samplot_plot"] == 3
    assert counts["sniffles2plot"] == 3
    # Still one merge and one genotyping run, now over 4 callsets.
    assert counts["jasmine"] == 1
    assert counts["svjedigraph"] == 1
    # Nothing may still be naming the aligner that was not selected.
    assert f"_{dropped}_" not in result.stdout, (
        f"a path or command still refers to {dropped}"
    )


def test_callset_order_reaching_vcf_to_tsv_is_aligner_major():
    """This argument is what makes Jasmine's SUPP_VEC decodable downstream.

    Jasmine numbers SUPP_VEC bits by the order of its file_list; vcf_to_tsv.sh names the
    VCF sample columns in the order given here; merging_qc.R and finalQC.Rmd then read
    bit i as column i. If the two orders ever diverge, every per-aligner and per-caller
    count in the report is silently mislabelled -- no rule fails.
    """
    result = run_dryrun()
    assert_succeeded(result)
    assert "vcf_to_tsv.sh " in result.stdout
    assert DEFAULT_CALLSETS in result.stdout, (
        "vcf_to_tsv.sh is not receiving the callsets aligner-major; expected "
        + DEFAULT_CALLSETS
    )

    # The same order must be what Jasmine is given, or the bits refer to something else.
    # The command that writes the list, not the `output:` line that merely names it.
    vcflist = [
        line
        for line in result.stdout.splitlines()
        if "_vcf_list.txt" in line and "filtered/" in line
    ]
    assert vcflist, "rule jasmine's vcf_list command not found"
    listed = re.findall(r"filtered/[^ ]*?_(\w+)_(\w+)_filtered\.vcf", vcflist[0])
    assert ",".join(f"{a}_{c}" for a, c in listed) == DEFAULT_CALLSETS


def test_one_aligner_keeps_the_callsets_of_that_aligner_only():
    """The 4 callsets handed to vcf_to_tsv.sh must be the selected aligner's, in order."""
    result = run_dryrun(".test/config_minimap2_only.yaml")
    assert_succeeded(result)
    assert (
        "minimap2_sniffles,minimap2_svim,minimap2_cutesv,minimap2_debreak"
        in result.stdout
    )


def test_bam_mode_one_aligner_stages_one_bam_and_extracts_its_reads():
    """With one aligner, only its BAM is read -- and it is the one reads come from.

    rule bam_to_fastq used to hardcode the minimap2 BAM, which does not exist here.
    """
    result = run_dryrun(".test/config_bam_one_aligner.yaml")
    assert_succeeded(result)
    counts = parse_job_stats(result.stdout)

    assert counts["stage_bam"] == 1
    assert counts["bam_to_fastq"] == 1
    assert "samtools fastq -F 0x900" in result.stdout
    assert "_ngmlr_sorted.bam" in result.stdout
    assert "_minimap2_sorted.bam" not in result.stdout


def test_sample_sheet_drives_the_download_count():
    """A one-run sheet yields one download_sra job, not a hardcoded two."""
    counts = parse_job_stats(run_dryrun(".test/config_single_run.yaml").stdout)
    assert counts["download_sra"] == 1


def test_local_fastq_replaces_the_sra_download():
    """Runs with a local fastq are staged, not downloaded; read QC and mapping still run."""
    counts = parse_job_stats(run_dryrun(".test/config_local_fastq.yaml").stdout)
    assert "download_sra" not in counts
    assert counts["stage_local_fastq"] == 2
    for rule in ("longqc", "merge_fastq", "filter_reads_chopper", "minimap2", "ngmlr"):
        assert rule in counts, f"{rule} missing from the local-fastq DAG"
    assert counts["longqc"] == 2


def test_e2e_dataset_needs_no_network():
    """The end-to-end dataset downloads nothing: reads, reference and metadata are local."""
    counts = parse_job_stats(run_dryrun(E2E_DRYRUN_CONFIG).stdout)
    assert "download_sra" not in counts
    assert "download_genome" not in counts
    assert counts["stage_local_fastq"] == 2
    assert counts["stage_genome"] == 1


def test_local_and_sra_runs_can_be_mixed():
    """One sheet may combine an SRA run and a local run for the same individual."""
    counts = parse_job_stats(run_dryrun(".test/config_local_fastq_mixed.yaml").stdout)
    assert counts["download_sra"] == 1
    assert counts["stage_local_fastq"] == 1
    assert counts["merge_fastq"] == 1


def test_bam_mode_stages_bams_and_skips_alignment():
    """start_from_bam replaces download/QC/alignment with staging, one BAM per aligner."""
    counts = parse_job_stats(run_dryrun(".test/config_bam.yaml").stdout)

    # One BAM per aligner: reusing a single alignment would make jasmine count the same
    # evidence twice (see rules/bam_input.smk).
    assert counts["stage_bam"] == 2
    assert counts["stage_fastq"] == 1
    for rule in FASTQ_ENTRY_RULES:
        assert rule not in counts, f"{rule} should be skipped in BAM mode"


def test_bam_mode_extracts_reads_when_no_fastq_is_declared():
    """A blank `fastq` column is supported: the reads come back out of the minimap2 BAM."""
    result = run_dryrun(".test/config_bam_no_fastq.yaml")
    assert_succeeded(result)
    counts = parse_job_stats(result.stdout)

    assert counts["bam_to_fastq"] == 1
    assert "stage_fastq" not in counts, "nothing was declared to stage"
    # The reads exist for the reason the rule exists.
    assert counts["svjedigraph"] == 1
    # Secondary and supplementary records must be excluded: if they were kept, every
    # clipped segment of a split long-read alignment would enter the callers as an extra
    # read. Losing the flag changes the science without breaking the DAG, so it is
    # asserted on here.
    assert "samtools fastq -F 0x900" in result.stdout


def test_bam_mode_converts_a_cram_before_staging_it():
    """A CRAM in a bam_<aligner> column is decoded to BAM, then staged like a BAM."""
    result = run_dryrun(".test/config_bam_cram.yaml")
    assert_succeeded(result)
    counts = parse_job_stats(result.stdout)

    # Only the minimap2 alignment is a CRAM; both alignments are still staged.
    assert counts["convert_cram_to_bam"] == 1
    assert counts["stage_bam"] == 2
    # Decoding must use the workflow reference, not whatever samtools finds itself.
    assert "--reference" in result.stdout
    assert "_minimap2_from_cram.bam" in result.stdout


def test_bam_mode_indexes_a_bam_without_bai():
    """A BAM with no BAI is indexed into wdir, and the index is handed to stage_bam."""
    result = run_dryrun(".test/config_bad_no_index.yaml")
    assert_succeeded(result)
    counts = parse_job_stats(result.stdout)
    assert counts["index_input_bam"] == 1
    assert "bam/index/" in result.stdout


def test_bam_mode_cram_without_crai_needs_no_index():
    """A CRAM is decoded sequentially: a missing CRAI is neither an error nor a job."""
    result = run_dryrun(".test/config_bad_no_crai.yaml")
    assert_succeeded(result)
    counts = parse_job_stats(result.stdout)
    assert counts["convert_cram_to_bam"] == 1
    assert "index_input_bam" not in counts


def test_bam_mode_with_bai_has_no_indexing():
    """An existing BAI is used as is."""
    assert "index_input_bam" not in parse_job_stats(run_dryrun(".test/config_bam.yaml").stdout)


def test_bam_mode_without_cram_has_no_conversion():
    """Plain BAM input must not gain a conversion step."""
    counts = parse_job_stats(run_dryrun(".test/config_bam.yaml").stdout)
    assert "convert_cram_to_bam" not in counts


def test_bam_mode_mixes_declared_and_extracted_reads():
    """Both producers of {genome}_filtered.fastq.gz can coexist in one DAG.

    stage_fastq and bam_to_fastq write the same path, so this is the case that raises
    AmbiguousRuleException if their wildcard_constraints stop being disjoint.
    """
    result = run_dryrun(".test/config_bam_mixed_fastq.yaml")
    assert_succeeded(result)
    counts = parse_job_stats(result.stdout)

    assert counts["stage_fastq"] == 1
    assert counts["bam_to_fastq"] == 1


def test_bam_mode_still_runs_alignment_qc_and_calling():
    """Skipping alignment must not skip anything downstream of it."""
    counts = parse_job_stats(run_dryrun(".test/config_bam.yaml").stdout)

    for rule in ("samtools_coverage", "mosdepth_summary", "svim", "sniffles", "cutesv", "debreak"):
        assert rule in counts, f"{rule} missing from the BAM-mode DAG"


def test_local_reference_reaches_the_shell_command():
    """reference_fasta only feeds a params:, so assert on the printed shell command."""
    result = run_dryrun(".test/config_local_ref.yaml")
    assert_succeeded(result)
    assert re.search(r"Using the local reference FASTA .*ref\.fna", result.stdout), (
        "the local reference FASTA never reached rule download_genome's shell command"
    )


def test_reference_names_are_checked_before_the_autosome_split():
    """The contig-name check runs in every reference mode, once for the shared genome."""
    for configfile in (None, ".test/config_local_ref.yaml", ".test/config_local_metadata.yaml"):
        result = run_dryrun(configfile)
        assert_succeeded(result)
        assert parse_job_stats(result.stdout)["check_reference_names"] == 1, configfile


def test_local_metadata_downloads_nothing_from_ncbi():
    """reference_fasta + sequence_report: rule stage_genome replaces download_genome."""
    result = run_dryrun(".test/config_local_metadata.yaml")
    assert_succeeded(result)
    counts = parse_job_stats(result.stdout)
    assert "download_genome" not in counts
    assert counts["stage_genome"] == 1
    assert counts["stage_assembly_data_report"] == 1
    assert "datasets download" not in result.stdout
    assert re.search(r"Using the local reference FASTA .*ref\.fna", result.stdout)

    # assembly_data_report is optional: no staging rule, and the report does not wait for it.
    result = run_dryrun(".test/config_local_metadata_no_asm.yaml")
    assert_succeeded(result)
    counts = parse_job_stats(result.stdout)
    assert counts["stage_genome"] == 1
    assert "stage_assembly_data_report" not in counts
    assert "download_genome" not in counts

    # A local FASTA alone still takes its metadata from NCBI.
    counts = parse_job_stats(run_dryrun(".test/config_local_ref.yaml").stdout)
    assert counts["download_genome"] == 1
    assert "stage_genome" not in counts


def test_default_technology_is_hifi():
    """The shipped default stays PacBio HiFi, so the preset table cannot flip it silently."""
    result = run_dryrun()
    assert_succeeded(result)
    for flag in ("-ax map-hifi", "--presets pacbio", "PL:PACBIO"):
        assert flag in result.stdout, f"{flag!r} missing from the default shell commands"


def test_adapter_filtering_matches_the_technology():
    """Each run goes through the adapter tool of its technology, then runs are merged."""
    # config/samples.tsv declares two SRA runs for the one individual.
    result = run_dryrun()
    assert_succeeded(result)
    counts = parse_job_stats(result.stdout)
    assert counts["hifiadapterfilt"] == 2
    assert "porechop_abi" not in counts
    assert "_sra.filt.fastq.gz" in result.stdout
    assert "_sra.porechop.fastq.gz" not in result.stdout

    result = run_dryrun(".test/config_ont.yaml")
    assert_succeeded(result)
    counts = parse_job_stats(result.stdout)
    assert counts["porechop_abi"] == 2
    assert "hifiadapterfilt" not in counts
    assert "_sra.porechop.fastq.gz" in result.stdout
    assert "_sra.filt.fastq.gz" not in result.stdout
    assert "--ab_initio" in result.stdout


def test_longqc_preset_follows_the_technology():
    """LongQC runs once per SRA run, with the -x preset of the sequencing technology."""
    result = run_dryrun()
    assert_succeeded(result)
    # config/samples.tsv declares two SRA runs for the one individual.
    assert parse_job_stats(result.stdout)["longqc"] == 2
    # The launcher from envs/longqc.post-deploy.sh, never bioconda's bin/longQC.py.
    assert "longqc sampleqc" in result.stdout
    assert "longQC.py" not in result.stdout
    assert "-x pb-hifi" in result.stdout
    # profiles/ci has 1 core; LongQC exits below 4 CPUs, so -p must be raised to 4.
    assert "-p $(( 1 < 4 ? 4 : 1 ))" in result.stdout

    result = run_dryrun(".test/config_ont.yaml")
    assert_succeeded(result)
    assert "-x ont-ligation" in result.stdout
    assert "-x pb-hifi" not in result.stdout

    result = subprocess.run(
        [
            "snakemake", "-s", "workflow/Snakefile", "-n", "-p",
            "--profile", "profiles/ci",
            "--configfile", ".test/config_ont.yaml",
            "--config", "longqc_preset=ont-rapid",
        ],
        cwd=REPO_ROOT, capture_output=True, text=True, check=False,
    )
    assert_succeeded(result)
    assert "-x ont-rapid" in result.stdout
    assert "-x ont-ligation" not in result.stdout


def test_porechop_ab_initio_can_be_disabled():
    """porechop_ab_initio: false keeps Porechop_ABI on its adapter database only.

    `--config key=false` passes the string "false", which is truthy in Python, so both
    spellings are checked. Any other value must stop the run.
    """

    def run_with(value):
        return subprocess.run(
            [
                "snakemake", "-s", "workflow/Snakefile", "-n", "-p",
                "--profile", "profiles/ci",
                "--configfile", ".test/config_ont.yaml",
                "--config", f"porechop_ab_initio={value}",
            ],
            cwd=REPO_ROOT, capture_output=True, text=True, check=False,
        )

    for value in ("false", "False"):
        result = run_with(value)
        assert_succeeded(result)
        assert "porechop_abi -i" in result.stdout
        assert "--ab_initio" not in result.stdout, f"--ab_initio still set with {value!r}"

    result = run_with("maybe")
    assert result.returncode != 0
    assert "must be true or false" in result.stdout + result.stderr


def test_basic_filter_is_off_by_default_and_can_be_enabled():
    """basic_filter: false (default) copies the genotyped VCFs; true runs bcftools filter.

    The rule runs either way, so the merge reads the same _filtered.vcf paths. Both
    spellings of the flag are checked, since `--config key=true` passes a string.
    """
    result = run_dryrun()
    assert_succeeded(result)
    assert 'if [ "False" = "True" ]' in result.stdout
    assert 'if [ "True" = "True" ]' not in result.stdout
    assert "MAX(FMT/DP) > 500" in result.stdout

    for value in ("true", "True"):
        result = subprocess.run(
            [
                "snakemake", "-s", "workflow/Snakefile", "-n", "-p",
                "--profile", "profiles/ci",
                "--config", f"basic_filter={value}",
            ],
            cwd=REPO_ROOT, capture_output=True, text=True, check=False,
        )
        assert_succeeded(result)
        assert 'if [ "True" = "True" ]' in result.stdout, f"filter off with {value!r}"


def test_ont_presets_reach_the_shell_commands():
    """Besides hifiadapterfilt, sequencing_technology only sets config defaults.

    So assert on the commands.

    One flag per tool the preset owns: minimap2, ngmlr and cuteSV. cuteSV is the one
    that would otherwise silently keep HiFi clustering on an ONT run.
    """
    result = run_dryrun(".test/config_ont.yaml")
    assert_succeeded(result)

    for flag in ("-ax map-ont", "--presets ont", "PL:ONT", "--max_cluster_bias_INS 100"):
        assert flag in result.stdout, f"{flag!r} missing from the ONT shell commands"

    # The HiFi values must be gone, not merely joined by the ONT ones.
    for flag in ("-ax map-hifi", "--presets pacbio", "--max_cluster_bias_INS 1000"):
        assert flag not in result.stdout, f"{flag!r} still present in an ONT run"


def test_explicit_config_key_overrides_the_preset():
    """A key set by hand wins over the technology preset (config.setdefault, not assignment)."""
    result = subprocess.run(
        [
            "snakemake", "-s", "workflow/Snakefile", "-n", "-p",
            "--profile", "profiles/ci",
            "--configfile", ".test/config_ont.yaml",
            "--config", "minimap_ax=asm20",
        ],
        cwd=REPO_ROOT, capture_output=True, text=True, check=False,
    )
    assert_succeeded(result)
    assert "-ax asm20" in result.stdout, "the explicit minimap_ax did not override the ont preset"
    # ngmlr is not overridden, so the rest of the preset must still apply.
    assert "--presets ont" in result.stdout


# The optional annotations, and the rules that only they pull into the DAG.
OPTIONAL_RULES = ("truvari_grm", "tabix_final_vcf", "bwa_index", "truvari_repeatmasker")


@pytest.mark.parametrize(
    "overrides, expected",
    [
        ((), ()),
        (("truvari_grm=false", "truvari_repeatmasker=false"), ()),
        (("truvari_grm=true",), ("truvari_grm", "tabix_final_vcf", "bwa_index")),
        (
            ("truvari_repeatmasker=true", "repeatmasker_library=config/config.yaml"),
            ("truvari_repeatmasker",),
        ),
        (
            (
                "truvari_repeatmasker=true",
                "repeatmasker_species=arabidopsis",
                "repeatmasker_famdb=config",
            ),
            ("truvari_repeatmasker",),
        ),
    ],
    ids=["default", "false-strings", "grm", "repmask-library", "repmask-species"],
)
def test_optional_annotations_run_only_when_asked(overrides, expected):
    result = run_with_config(*overrides)
    assert_succeeded(result)
    counts = parse_job_stats(result.stdout)
    assert {rule for rule in OPTIONAL_RULES if rule in counts} == set(expected)


@pytest.mark.parametrize(
    "overrides",
    [
        (),
        ("repeatmasker_library=config/config.yaml", "repeatmasker_species=arabidopsis"),
        ("repeatmasker_species=arabidopsis",),
    ],
    ids=["no-source", "two-sources", "species-without-famdb"],
)
def test_repeatmasker_needs_one_usable_repeat_source(overrides):
    result = run_with_config("truvari_repeatmasker=true", *overrides)
    assert result.returncode != 0
    assert "repeatmasker_species" in result.stdout + result.stderr


# Rules that run once per individual, and rules that run once for the shared reference.
PER_INDIVIDUAL_RULES = ("sample_ids", "jasmine", "svjedigraph", "final_vcf", "final_report", "count_sv")
SHARED_REFERENCE_RULES = (
    "download_genome",
    "genmap",
    "mappability_bed",
    "autosomes_sexchromosomes",
)
MULTI_WDIR = ".test/fixtures/data/GCA_947247005.1"
INDIVIDUALS = ("SAMEA8724893", "SAMEA0000002")


def test_multi_individual_fastq_mode_runs_each_individual_once():
    """Two individuals: one result set each, one copy of the shared reference work."""
    counts = parse_job_stats(run_dryrun(".test/config_multi.yaml").stdout)

    for rule in PER_INDIVIDUAL_RULES + ("merge_fastq", "minimap2", "ngmlr"):
        assert counts.get(rule) == 2, f"{rule} should run once per individual"
    for rule in SHARED_REFERENCE_RULES:
        assert counts.get(rule) == 1, f"{rule} should run once for all individuals"
    # Three SRA runs in total: two for the first individual, one for the second.
    assert counts["download_sra"] == 3
    assert counts["fastqc"] == 3


def test_multi_individual_bam_mode_runs_each_individual_once():
    """BAM mode stages one BAM per aligner per individual."""
    counts = parse_job_stats(run_dryrun(".test/config_bam_multi.yaml").stdout)

    assert counts["stage_bam"] == 4
    assert counts["stage_fastq"] == 2
    for rule in PER_INDIVIDUAL_RULES:
        assert counts.get(rule) == 2, f"{rule} should run once per individual"
    for rule in SHARED_REFERENCE_RULES:
        assert counts.get(rule) == 1, f"{rule} should run once for all individuals"


def test_reads_are_never_merged_across_individuals():
    """Each individual's merged FASTQ is built from its own SRA runs only."""
    result = run_dryrun(".test/config_multi.yaml")
    assert_succeeded(result)

    merges = [
        line.strip()
        for line in result.stdout.splitlines()
        if line.strip().startswith("cat ") and line.strip().endswith("/GCA_947247005.1.fastq.gz")
    ]
    first_dir = f"{MULTI_WDIR}/{INDIVIDUALS[0]}/fastq"
    second_dir = f"{MULTI_WDIR}/{INDIVIDUALS[1]}/fastq"
    # Runs are concatenated in sample-sheet order, after HiFiAdapterFilt (default hifi).
    first = (
        f"cat {first_dir}/ERR10287556_sra.filt.fastq.gz {first_dir}/ERR10287555_sra.filt.fastq.gz"
        f" > {first_dir}/GCA_947247005.1.fastq.gz"
    )
    second = (
        f"cat {second_dir}/ERR00000001_sra.filt.fastq.gz"
        f" > {second_dir}/GCA_947247005.1.fastq.gz"
    )
    assert first in merges, f"first individual's merge_fastq command not found in:\n{merges}"
    assert second in merges, f"second individual's merge_fastq command not found in:\n{merges}"


def test_svim_read_support_filter_uses_supporting_reads():
    """SVIM's FORMAT/DP is total read depth; supporting reads are in INFO/SUPPORT."""
    result = run_dryrun()
    assert result.returncode == 0, result.stdout + result.stderr
    assert "INFO/SUPPORT < " in result.stdout
    assert "MIN(DP)" not in result.stdout


def test_each_individual_gets_its_own_read_group_and_final_vcf():
    """Read groups and final outputs are named after the individual, not the first row."""
    result = run_dryrun(".test/config_multi.yaml")
    assert_succeeded(result)

    for individual in INDIVIDUALS:
        assert f"SM:{individual}" in result.stdout, f"minimap2 read group missing for {individual}"
        assert f"--rg-sm {individual}" in result.stdout, f"ngmlr read group missing for {individual}"
        final = f"{MULTI_WDIR}/{individual}/GCA_947247005.1_final.vcf.gz"
        assert final in result.stdout, f"{final} is not scheduled"


@pytest.mark.parametrize(
    "configfile",
    [None, ".test/config_bam.yaml", E2E_DRYRUN_CONFIG],
    ids=["default", "bam-mode", "e2e-dataset"],
)
def test_rule_all_targets_are_reachable(configfile):
    """Every group of `rule all` inputs has its terminal rule scheduled, in both modes."""
    counts = parse_job_stats(run_dryrun(configfile).stdout)

    missing = [rule for rule in RULE_ALL_TERMINALS if rule not in counts]
    assert not missing, f"rule all targets no longer reachable via: {missing}"


# ---------------------------------------------------------------------------
# Negative cases: bad input must fail at DAG construction, with a usable message
# ---------------------------------------------------------------------------

# The point of the guards in workflow/rules/common.smk is to fail before an expensive
# run starts. Each case asserts the specific message too, so a test cannot pass by
# failing for an unrelated reason.
NEGATIVE_CASES = [
    ("missing-bam", ".test/config_bad_missing_bam.yaml", "does not exist"),
    ("empty-bam", ".test/config_bad_empty_bam.yaml", "is empty"),
    (
        "no-ngmlr",
        ".test/config_bad_no_ngmlr.yaml",
        "no bam_ngmlr file for individual 'SAMEA8724893' was declared",
    ),
    ("bad-technology", ".test/config_bad_tech.yaml", "Unknown sequencing_technology"),
    ("bad-aligner", ".test/config_bad_aligner.yaml", "Unknown aligner(s) 'bwa'"),
    ("no-aligner", ".test/config_bad_no_aligner.yaml", "Config key 'aligners' is empty"),
    ("bad-longqc-preset", ".test/config_bad_longqc_preset.yaml", "Unknown longqc_preset 'pb-hifii'"),
    ("two-genomes", ".test/config_bad_two_genomes.yaml", "must use the same reference genome"),
    (
        "duplicate-bam",
        ".test/config_bad_duplicate_bam.yaml",
        "Individual 'SAMEA8724893' declares 2 bam_minimap2 files",
    ),
    ("bad-sample-name", ".test/config_bad_sample_name.yaml", "Invalid sample_name 'bad/name'"),
    (
        "report-without-fasta",
        ".test/config_bad_report_without_fasta.yaml",
        "sequence_report is set but reference_fasta is not",
    ),
    (
        "assembly-report-without-sequence-report",
        ".test/config_bad_asm_without_report.yaml",
        "assembly_data_report is set but sequence_report is not",
    ),
    (
        "missing-sequence-report",
        ".test/config_bad_missing_report.yaml",
        (
            "The sequence_report file '.test/fixtures/bad/does_not_exist_sequence_report.jsonl' "
            "declared in the config file does not exist"
        ),
    ),
    (
        "missing-local-fastq",
        ".test/config_bad_missing_local_fastq.yaml",
        "The fastq file for run 'LOCAL1'",
    ),
    (
        "local-fastq-without-run-id",
        ".test/config_bad_local_fastq_no_run.yaml",
        "with an empty sra column",
    ),
]


@pytest.mark.parametrize(
    "name,configfile,message", NEGATIVE_CASES, ids=[c[0] for c in NEGATIVE_CASES]
)
def test_bad_input_is_rejected(name, configfile, message):
    """Malformed input fails the dry run with an actionable message."""
    result = run_dryrun(configfile)

    assert result.returncode != 0, (
        f"expected the dry run to fail for '{name}' but it succeeded:\n{result.stdout}"
    )
    combined = result.stdout + result.stderr
    assert message in combined, (
        f"expected {message!r} in the failure output for '{name}', got:\n{combined}"
    )


def run_dryrun_with_config(*pairs, configfile=None):
    """Dry run with `--config key=value` overrides, as typed on the command line."""
    command = [
        "snakemake", "-s", "workflow/Snakefile", "-n", "-p",
        "--profile", "profiles/ci",
    ]
    if configfile is not None:
        command += ["--configfile", configfile]
    command += ["--config", *pairs]
    return subprocess.run(
        command, cwd=REPO_ROOT, capture_output=True, text=True, check=False
    )


@pytest.mark.parametrize("value", ["false", "False", '"false"'])
def test_start_from_bam_false_on_the_command_line_keeps_bam_mode_off(value):
    """`--config start_from_bam=false` arrives as the string "false", which is truthy."""
    result = run_dryrun_with_config(f"start_from_bam={value}")
    assert_succeeded(result)
    counts = parse_job_stats(result.stdout)
    assert "download_sra" in counts
    assert "stage_bam" not in counts


def test_start_from_bam_true_on_the_command_line_turns_bam_mode_on():
    result = run_dryrun_with_config(
        "start_from_bam=true", configfile=".test/config_bam.yaml"
    )
    assert_succeeded(result)
    assert parse_job_stats(result.stdout)["stage_bam"] == 2


def test_start_from_bam_rejects_a_value_that_is_not_a_boolean():
    result = run_dryrun_with_config("start_from_bam=maybe")
    assert result.returncode != 0
    assert "must be true or false" in result.stdout + result.stderr
