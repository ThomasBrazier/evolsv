rule svjedigraph:
    """
    Use SVjedi-graph on the merged dataset to genotype SVs
    """
    input:
        merged="{wdir}/{sample}/merging/{genome}_merged.vcf",
        fasta="{wdir}/genome/{genome}.fna",
        merged_fastq="{wdir}/{sample}/fastq/{genome}_filtered.fastq.gz",
        sampleids="{wdir}/{sample}/{genome}.samples",
    output:
        vcf=temp("{wdir}/{sample}/genotype/{genome}_merged_genotype_tmp.vcf"),
        vcf_renamed=temp("{wdir}/{sample}/genotype/{genome}_merged_genotype.vcf"),
        gfa=temp("{wdir}/{sample}/genotype/{genome}_merged.gfa"),
        gaf=temp("{wdir}/{sample}/genotype/{genome}_merged.gaf"),
        aln="{wdir}/{sample}/genotype/{genome}_merged_informative_aln.json",
    conda:
        "../envs/svjedi-graph.yaml"
    log:
        "{wdir}/{sample}/logs/{genome}_svjedigraph.log",
    benchmark:
        "{wdir}/{sample}/benchmarks/{genome}.svjedigraph.tsv"
    params:
        svjedigraph_minsupport=config["svjedigraph_minsupport"],
        wdir=wdir,
        genome=genome,
    shell:
        """
        svjedi-graph.py -v {input.merged} -r {input.fasta} \
        -q {input.merged_fastq} -p {params.wdir}/{wildcards.sample}/genotype/{params.genome}_merged \
        -t {resources.cpus_per_task} --minsupport {params.svjedigraph_minsupport}
        mv {output.vcf_renamed} {output.vcf}
        # Consistent renaming of VCF header with sample id
        bcftools reheader --samples {input.sampleids} --output {output.vcf_renamed} {output.vcf}
        """


rule check_reference_names:
    """
    Check that the sequence report and the reference FASTA name the same contigs,
    with the same lengths. Otherwise the autosome and sex-chromosome BED files select
    nothing and the final VCF is empty, with no error.
    See workflow/scripts/check_reference_names.py.
    """
    input:
        seq="{wdir}/genome/{genome}_sequence_report.jsonl",
        fai="{wdir}/genome/{genome}.fna.fai",
    output:
        "{wdir}/genome/{genome}_reference_names_check.txt",
    conda:
        "../envs/bamcheck.yaml"
    log:
        "{wdir}/logs/check_reference_names/{genome}.log",
    benchmark:
        "{wdir}/genome/benchmarks/{genome}.check_reference_names.tsv"
    shell:
        """
        python workflow/scripts/check_reference_names.py \
        --sequence-report {input.seq} --fai {input.fai} \
        --report {output} 2> {log}
        """


rule autosomes_sexchromosomes:
    """
    Remove MT and Un chromosomes
    Get the names of sex chromosomes and autosomes to copy in separate vcf files
    """
    input:
        seq="{wdir}/genome/{genome}_sequence_report.jsonl",
        names_check="{wdir}/genome/{genome}_reference_names_check.txt",
    output:
        sexchromosomes="{wdir}/genome/{genome}.sexchromosomes",
        autosomes="{wdir}/genome/{genome}.autosomes",
        chromosome_names="{wdir}/genome/{genome}.chromosomes",
    conda:
        "../envs/Renv.yaml"
    params:
        seq=lambda w, input: input.seq,
        sexchromosomes="{wdir}/genome/{genome}.sexchromosomes",
        autosomes="{wdir}/genome/{genome}.autosomes",
        scaffolds_to_exclude=config["scaffolds_to_exclude"],
        chromosome_names="{wdir}/genome/{genome}.chromosomes",
    log:
        "{wdir}/genome/logs/{genome}.autosomes_sexchromosomes.log",
    benchmark:
        "{wdir}/genome/benchmarks/{genome}.autosomes_sexchromosomes.tsv"
    script:
        "../scripts/autosomes_sexchromosomes.R"


rule annotate_tool_genotypes:
    """
    Re-annotate the Jasmine-merged calls with the per-tool genotypes

    Jasmine --output_genotypes keeps only GT in the callset columns, while the filtered
    callset VCFs it merged carry GT:DP:AD:PL from SVjedi-graph (rules genotype_* and
    basic_filter). This copies those fields back, callset by callset, onto the calls each
    callset supports (SUPP_VEC). See workflow/scripts/annotate_tool_genotypes.py for how
    a merged call is matched to its source record.

    The callsets are listed in `callsets` order, which is Jasmine's SUPP_VEC bit order
    and its sample-column order (see rule jasmine).
    """
    input:
        merged="{wdir}/{sample}/merging/{genome}_merged.vcf",
        vcfs=expand(
            "{{wdir}}/{{sample}}/filtered/{{genome}}_{aligner}_{caller}_filtered.vcf",
            zip,
            aligner=[aligner for aligner, _ in callsets],
            caller=[caller for _, caller in callsets],
        ),
    output:
        vcf=temp("{wdir}/{sample}/merging/{genome}_merged_toolgt.vcf"),
    params:
        jasmine_max_dist=config["jasmine_max_dist"],
        callsets=lambda wildcards, input: " ".join(
            f"--callset {aligner}_{caller} {vcf}"
            for (aligner, caller), vcf in zip(callsets, input.vcfs)
        ),
    conda:
        "../envs/pysam_v2.yaml"
    log:
        "{wdir}/{sample}/logs/{genome}.annotate_tool_genotypes.log",
    benchmark:
        "{wdir}/{sample}/benchmarks/{genome}.annotate_tool_genotypes.tsv"
    shell:
        """
        python workflow/scripts/annotate_tool_genotypes.py {input.merged} {output.vcf} \
        {params.callsets} --max-dist {params.jasmine_max_dist} 2> {log}
        """


rule all_samples_vcf:
    """
    Merge samples from Jasmine (_merged_toolgt.vcf, the merged calls re-annotated by
    annotate_tool_genotypes) and SVjedi-graph (_merged_genotype.vcf)
    """
    input:
        jasmine="{wdir}/{sample}/merging/{genome}_merged_toolgt.vcf",
        svjedi="{wdir}/{sample}/genotype/{genome}_merged_genotype.vcf",
        genome_index="{wdir}/genome/{genome}.fna.fai",
    output:
        allsamples=temp("{wdir}/{sample}/{genome}_allsamples.vcf"),
        jasmine_reheadered=temp("{wdir}/{sample}/merging/{genome}_reheadered.vcf"),
        jasmine_gz=temp("{wdir}/{sample}/merging/{genome}_merged_sorted.vcf.gz"),
        svjedi_reheadered=temp(
            "{wdir}/{sample}/genotype/{genome}_merged_genotype_reheadered.vcf"
        ),
        svjedi_gz=temp("{wdir}/{sample}/genotype/{genome}_merged_genotype.vcf.gz"),
    conda:
        "../envs/bcftools.yaml"
    log:
        "{wdir}/{sample}/logs/{genome}.all_samples_vcf.log",
    benchmark:
        "{wdir}/{sample}/benchmarks/{genome}.all_samples_vcf.tsv"
    shell:
        """
        bcftools reheader --fai {input.genome_index} {input.jasmine} > {output.jasmine_reheadered}

        bcftools annotate --header-lines workflow/header/header.txt -Ou {output.jasmine_reheadered} | \
        bcftools sort -Ou | \
        bcftools view -Oz -o {output.jasmine_gz}

        bcftools index {output.jasmine_gz}

        bcftools reheader --fai {input.genome_index} {input.svjedi} > {output.svjedi_reheadered}

        bcftools annotate --header-lines workflow/header/header.txt -Ou {output.svjedi_reheadered} | \
        bcftools sort -Ou | \
        bcftools view -Oz -o {output.svjedi_gz}

        bcftools index {output.svjedi_gz}

        bcftools merge --output {output.allsamples} {output.jasmine_gz} {output.svjedi_gz}
        """


rule final_vcf:
    """
    Do a last filtering step on the merged genotyped dataset
    Separate autosomes and sex chromosomes
    """
    input:
        vcf="{wdir}/{sample}/{genome}_allsamples.vcf",
        sexchromosomes="{wdir}/genome/{genome}.sexchromosomes",
        autosomes="{wdir}/genome/{genome}.autosomes",
    output:
        final_tmp=temp("{wdir}/{sample}/{genome}_final_tmp.vcf"),
        final=temp("{wdir}/{sample}/{genome}_final.vcf"),
        final_sexchr=temp("{wdir}/{sample}/{genome}_final_sexchr.vcf"),
    conda:
        "../envs/bcftools.yaml"
    log:
        "{wdir}/{sample}/logs/{genome}_final_filtering.log",
    benchmark:
        "{wdir}/{sample}/benchmarks/{genome}.final_vcf.tsv"
    shell:
        """
        bcftools view -T {input.autosomes} -l 0 -o {output.final_tmp} {input.vcf}
        # Remove accessory INFO tags
        bcftools annotate --remove INFO/STRAND,INFO/STRANDS,INFO/AF,INFO/STDEV_POS,INFO/STDEV_LEN,INFO/COVERAGE,INFO/SUPPORT_INLINE,INFO/SUPPORT_LONG,INFO/CIPOS,INFO/CILEN,INFO/RE,INFO/PRECISE,INFO/IMPRECISE,INFO/REFINEDALT,INFO/MULTI,INFO/LARGEINS,INFO/STD_SPAN,INFO/STD_POS,INFO/STD_POS1,INFO/STD_POS2,INFO/CHR2,INFO/END,INFO/MAPQ,INFO/SUPPREAD,INFO/SUPPORT,INFO/READS,INFO/CUTPASTE,FILTER/MOSAIC_AF,FILTER/SVLEN_MIN,FILTER/STRAND,FILTER/ALN_NM,INFO/STARTVARIANCE,INFO/ENDVARIANCE,FILTER/COV_CHANGE_FRAC,FILTER/COV_CHANGE,FILTER/not_fully_covered,FILTER/hom_ref,INFO/SEQS,FILTER/q5,FILTER/STDEV_POS,FILTER/STDEV_LEN {output.final_tmp} > {output.final}

        # Filter sex chromosomes
        if [ $(wc -l < {input.sexchromosomes}) -eq 0 ]; then
        echo "No sex chr"
        cat {input.vcf} | grep "#" > {output.final_sexchr}
        else
        bcftools view -T {input.sexchromosomes} -l 0 -o {output.final_sexchr} {input.vcf}
        fi
        """


rule count_sv:
    """
    Table of SV counts by type: one row per genotyped caller callset, plus the final VCF.
    Autosomes only. See workflow/scripts/count_sv.py.
    """
    input:
        vcfs=expand(
            "{{wdir}}/{{sample}}/genotype/{{genome}}_{aligner}_{caller}_genotype.vcf.gz",
            zip,
            aligner=[aligner for aligner, _ in callsets],
            caller=[caller for _, caller in callsets],
        ),
        final="{wdir}/{sample}/{genome}_final.vcf.gz",
        autosomes="{wdir}/genome/{genome}.autosomes",
    output:
        csv="{wdir}/{sample}/sv_counts/{genome}_sv_counts.csv",
    params:
        callsets=lambda wildcards, input: " ".join(
            f"--callset {aligner} {caller} {vcf}"
            for (aligner, caller), vcf in zip(callsets, input.vcfs)
        ),
    conda:
        "../envs/pysam_v2.yaml"
    log:
        "{wdir}/{sample}/logs/{genome}.count_sv.log",
    benchmark:
        "{wdir}/{sample}/benchmarks/{genome}.count_sv.tsv"
    shell:
        """
        python workflow/scripts/count_sv.py --sample {wildcards.sample} \
        --genome {wildcards.genome} --autosomes {input.autosomes} \
        {params.callsets} --final {input.final} --output {output.csv} 2> {log}
        """
