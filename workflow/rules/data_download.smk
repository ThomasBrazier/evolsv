if not bam_mode:

    rule download_sra:
        """
        Download the long read fastq from the SRA archive
        and the genome from the NCBI genome assembly database
        """
        output:
            fastq=temp("{wdir}/{sample}/fastq/{run}_sra.fastq.gz"),
        wildcard_constraints:
            # Runs with a local fastq are staged by rule stage_local_fastq instead.
            run=run_constraint(downloaded_runs),
        params:
            outdir=lambda wildcards, output: os.path.dirname(output.fastq),
        conda:
            "../envs/download.yaml"
        log:
            "{wdir}/{sample}/logs/download_sra/{run}.log",
        benchmark:
            "{wdir}/{sample}/benchmarks/{run}.download_sra.tsv"
        shell:
            """
            mkdir --parents {params.outdir}
            fastq-dump -v --gzip --outdir {params.outdir}/ {wildcards.run} &> {log}
            mv "{params.outdir}/{wildcards.run}.fastq.gz" "{output.fastq}" 2>> {log}
            """

    if local_run_fastqs:

        rule stage_local_fastq:
            """
            Expose a local fastq declared in the sample sheet (FASTQ mode, `fastq`
            column) where rule download_sra would have written the SRA download, so
            every downstream rule is unchanged.

            The file is symlinked rather than copied: read sets routinely reach tens of
            GB. temp() then removes the symlink only, never the user's file. `gzip -t`
            runs first, so a truncated or uncompressed file fails here rather than deep
            into read QC.
            """
            input:
                fastq=lambda wildcards: local_run_fastqs[wildcards.run],
            output:
                fastq=temp("{wdir}/{sample}/fastq/{run}_sra.fastq.gz"),
            wildcard_constraints:
                run=run_constraint(sorted(local_run_fastqs)),
            log:
                "{wdir}/{sample}/logs/stage_local_fastq/{run}.log",
            benchmark:
                "{wdir}/{sample}/benchmarks/{run}.stage_local_fastq.tsv"
            shell:
                """
                gzip -t {input.fastq} 2> {log}
                ln -sf $(realpath {input.fastq}) {output.fastq}
                """


if reference_source == "local":

    rule stage_genome:
        """
        Stage a local reference genome and its local sequence report. Nothing is
        downloaded from NCBI (config keys reference_fasta and sequence_report, see
        reference_source in rules/common.smk).

        The FASTA is symlinked (it can be several GB). The sequence report is copied,
        so the run keeps the exact version it used. Rule check_reference_names then
        checks that the report and the FASTA name the same contigs.
        """
        input:
            fasta=reference_fasta,
            sequence_report=sequence_report,
        output:
            fasta="{wdir}/genome/{genome}.fna",
            fai="{wdir}/genome/{genome}.fna.fai",
            sequence_report="{wdir}/genome/{genome}_sequence_report.jsonl",
        conda:
            "../envs/samtools.yaml"
        benchmark:
            "{wdir}/genome/benchmarks/{genome}.stage_genome.tsv"
        shell:
            """
            echo "Using the local reference FASTA {input.fasta} instead of the NCBI copy."
            ln -sf $(realpath {input.fasta}) {output.fasta}
            samtools faidx {output.fasta}
            cp {input.sequence_report} {output.sequence_report}
            """

    if assembly_data_report:

        rule stage_assembly_data_report:
            """
            Copy the local assembly_data_report.jsonl (config key assembly_data_report).
            Only the final report reads it.
            """
            input:
                assembly_data_report,
            output:
                "{wdir}/genome/{genome}_assembly_data_report.jsonl",
            benchmark:
                "{wdir}/genome/benchmarks/{genome}.stage_assembly_data_report.tsv"
            shell:
                """
                cp {input} {output}
                """

else:

    rule download_genome:
        """
        Download the reference genome and its metadata from the NCBI genome assembly
        database.

        The FASTA can be replaced by a local copy, via the `reference_fasta` config key:
        a pre-aligned BAM must be checked against the exact FASTA it was aligned to,
        which is not necessarily the NCBI GenBank copy. The metadata is then still
        downloaded; to use local metadata too, set sequence_report (rule stage_genome).
        """
        output:
            "{wdir}/genome/{genome}.fna",
            "{wdir}/genome/{genome}.fna.fai",
            temp("{wdir}/genome/{genome}.zip"),
            "{wdir}/genome/{genome}_assembly_data_report.jsonl",
            "{wdir}/genome/{genome}_sequence_report.jsonl",
        conda:
            "../envs/download.yaml"
        params:
            genome=genome,
            wdir=wdir,
            local_fasta=reference_fasta,
        log:
            "{wdir}/genome/logs/{genome}.download_genome.log",
        benchmark:
            "{wdir}/genome/benchmarks/{genome}.download_genome.tsv"
        shell:
            """
            datasets download genome accession {params.genome} --filename {params.wdir}/genome/{params.genome}.zip --include genome,gff3,seq-report
            unzip -o {params.wdir}/genome/{params.genome}.zip -d {params.wdir}/genome/

            if [ -n "{params.local_fasta}" ]
            then
            echo "Using the local reference FASTA {params.local_fasta} instead of the NCBI copy."
            ln -sf $(realpath {params.local_fasta}) {params.wdir}/genome/{params.genome}.fna
            else
            cp {params.wdir}/genome/ncbi_dataset/data/{params.genome}/*_genomic.fna {params.wdir}/genome/{params.genome}.fna
            fi
            samtools faidx {params.wdir}/genome/{params.genome}.fna

            if test -f {params.wdir}/genome/ncbi_dataset/data/{params.genome}/genomic.gff
            then
            echo "GFF annotation exists."
            cp {params.wdir}/genome/ncbi_dataset/data/{params.genome}/genomic.gff {params.wdir}/genome/{params.genome}.gff
            fi

            cp {params.wdir}/genome/ncbi_dataset/data/assembly_data_report.jsonl {params.wdir}/genome/{params.genome}_assembly_data_report.jsonl
            cp {params.wdir}/genome/ncbi_dataset/data/{params.genome}/sequence_report.jsonl {params.wdir}/genome/{params.genome}_sequence_report.jsonl
            """


rule save_config:
    """
    Record the configuration this run actually used, for provenance.

    This is the merged config dict as the workflow sees it: config/config.yaml, then
    every --configfile and --config override on top, plus the defaults filled in from
    the sequencing_technology preset (TECH_PRESETS in rules/common.smk). A plain copy
    of config/config.yaml, as was written before, missed all of those.

    The YAML is passed as a param, so a config change makes snakemake rewrite this
    file (params rerun trigger). Nothing reads it, so that rerun never cascades.
    """
    output:
        "{wdir}/genome/{genome}_config.yaml",
    params:
        configfiles=lambda wildcards: [str(f) for f in workflow.configfiles],
        effective=lambda wildcards: yaml.safe_dump(
            dict(config), sort_keys=False, default_flow_style=False
        ),
    run:
        with open(output[0], "w") as f:
            f.write(
                "# Effective configuration of this run, written by rule save_config.\n"
            )
            # workflow.configfiles does not list files in precedence order, so none is
            # claimed: --configfile files and --config values override config/config.yaml.
            f.write(
                "# Config files loaded (--configfile overrides config/config.yaml;\n"
            )
            f.write("# --config values override both):\n")
            for configfile in params.configfiles:
                f.write(f"#   {configfile}\n")
            f.write(params.effective)



rule sample_ids:
    """
    Create a file with sample ids

    Also keeps a copy of the sample sheet next to the results for provenance. That
    copy used to be made by rule download_sra, which does not run when starting from
    pre-aligned BAM files.
    """
    output:
        sampleids="{wdir}/{sample}/{genome}.samples",
        sheet="{wdir}/{sample}/{genome}_samples.tsv",
    conda:
        "../envs/bcftools.yaml"
    log:
        "{wdir}/{sample}/logs/{genome}_sample_ids.log",
    benchmark:
        "{wdir}/{sample}/benchmarks/{genome}.sample_ids.tsv"
    params:
        samples=config["samples"],
    shell:
        """
        echo {wildcards.sample} > {output.sampleids}
        cp {params.samples} {output.sheet}
        """


if not bam_mode:

    rule merge_fastq:
        """
        Merge the fastq files of one individual for mapping

        The runs are merged after adapter removal: rule hifiadapterfilt for
        sequencing_technology hifi, rule porechop_abi for ont.
        """
        input:
            fastq=lambda wildcards: expand(
                {
                    "hifi": "{wdir}/{sample}/fastq/{run}_sra.filt.fastq.gz",
                    "ont": "{wdir}/{sample}/fastq/{run}_sra.porechop.fastq.gz",
                }[sequencing_technology],
                wdir=wildcards.wdir,
                sample=wildcards.sample,
                run=runs_of(wildcards.sample),
            ),
        output:
            merged_fastq=temp("{wdir}/{sample}/fastq/{genome}.fastq.gz"),
        conda:
            "../envs/samtools.yaml"
        log:
            "{wdir}/{sample}/logs/{genome}.merge_fastq.log",
        benchmark:
            "{wdir}/{sample}/benchmarks/{genome}.merge_fastq.tsv"
        shell:
            """
            cat {input.fastq} > {output.merged_fastq}
            """
