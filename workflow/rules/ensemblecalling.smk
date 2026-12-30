rule svim:
    """
    SV calling with SVIM
    """
    input:
        bam="{wdir}/{sample}/bam/{genome}_{aligner}_sorted.bam",
        bai="{wdir}/{sample}/bam/{genome}_{aligner}_sorted.bam.bai",
        fasta="{wdir}/genome/{genome}.fna",
        sampleids="{wdir}/{sample}/{genome}.samples",
    output:
        svimvariants=temp(
            "{wdir}/{sample}/calling/{genome}_{aligner}_svim/variants.vcf"
        ),
        vcf=temp("{wdir}/{sample}/calling/{genome}_{aligner}_svim_tmp.vcf"),
        vcf_raw=temp("{wdir}/{sample}/calling/{genome}_{aligner}_svim_raw.vcf"),
        vcf_renamed=temp("{wdir}/{sample}/calling/{genome}_{aligner}_svim.vcf"),
    resources:
        tmpdir=get_big_temp,
    conda:
        "../envs/svim.yaml"
    log:
        "{wdir}/{sample}/logs/{genome}_{aligner}.svim.log",
    benchmark:
        "{wdir}/{sample}/benchmarks/{genome}_{aligner}.svim.tsv"
    params:
        min_sv_size=config["min_sv_size"],
        max_sv_size=config["max_sv_size"],
        minimum_depth=config["minimum_depth"],
        min_mapq=config["min_mapq"],
        segment_gap_tolerance=config["segment_gap_tolerance"],
        segment_overlap_tolerance=config["segment_overlap_tolerance"],
        svim_quality=config["svim_quality"],
        svim_min_read_support=config["svim_min_read_support"],
        wdir=wdir,
        genome=genome,
    shell:
        """
        svim alignment {params.wdir}/{wildcards.sample}/calling/{params.genome}_{wildcards.aligner}_svim {input.bam} {input.fasta} \
        --insertion_sequences --read_names \
        --min_sv_size {params.min_sv_size} \
        --max_sv_size {params.max_sv_size} \
        --minimum_depth {params.minimum_depth} \
        --min_mapq {params.min_mapq} \
        --segment_gap_tolerance {params.segment_gap_tolerance} \
        --segment_overlap_tolerance {params.segment_overlap_tolerance}

        # SVIM does not filter SV itself and outputs all variants
        echo "Filter SVIM output"
        bcftools filter -e "QUAL < {params.svim_quality} || INFO/SUPPORT < {params.svim_min_read_support}" -o {output.vcf} -O v {params.wdir}/{wildcards.sample}/calling/{params.genome}_{wildcards.aligner}_svim/variants.vcf
        
        echo "Keep the duplication subtype in INFO/DUPSUBTYPE before it is erased below"
        sed -i -E 's/(\\t|;)SVTYPE=DUP:TANDEM(;|\\t)/\\1DUPSUBTYPE=TANDEM;SVTYPE=DUP:TANDEM\\2/; s/(\\t|;)SVTYPE=DUP:INT(;|\\t)/\\1DUPSUBTYPE=INTERSPERSED;SVTYPE=DUP:INT\\2/' {output.vcf}

        echo "Correct the GT field for duplications (change DUP:INT ou DUP:TANDEM to DUP)"
        sed -i 's/DUP:INT/DUP/g' {output.vcf}
        sed -i 's/DUP:TANDEM/DUP/g' {output.vcf}

        echo "Declare INFO/DUPSUBTYPE in the header (vcf_renamed is reused as scratch, rewritten below)"
        bcftools annotate --header-lines <(grep "ID=DUPSUBTYPE" workflow/header/header.txt) --output {output.vcf_renamed} {output.vcf}

        echo "Consistent renaming of VCF header with sample id"
        bcftools reheader --samples {input.sampleids} --output {output.vcf_raw} {output.vcf_renamed}
        bcftools view -f PASS --output-file {output.vcf_renamed} {output.vcf_raw}
        """


rule sniffles:
    """
    SV calling with Sniffles

    --all-contigs: Sniffles 2 skips every contig shorter than 1 Mb by default, silently,
    so it contributed nothing on small chromosomes (MT, microchromosomes) while the other
    callers did. Found by the end-to-end test, whose contigs are all under 1 Mb.
    """
    input:
        bam="{wdir}/{sample}/bam/{genome}_{aligner}_sorted.bam",
        bai="{wdir}/{sample}/bam/{genome}_{aligner}_sorted.bam.bai",
        fasta="{wdir}/genome/{genome}.fna",
        sampleids="{wdir}/{sample}/{genome}.samples",
    output:
        vcf=temp("{wdir}/{sample}/calling/{genome}_{aligner}_sniffles_tmp.vcf"),
        vcf_raw=temp("{wdir}/{sample}/calling/{genome}_{aligner}_sniffles_raw.vcf"),
        vcf_renamed=temp("{wdir}/{sample}/calling/{genome}_{aligner}_sniffles.vcf"),
    resources:
        tmpdir=get_big_temp,
    conda:
        "../envs/sniffles.yaml"
    log:
        "{wdir}/{sample}/logs/{genome}_{aligner}.sniffles.log",
    benchmark:
        "{wdir}/{sample}/benchmarks/{genome}_{aligner}.sniffles.tsv"
    params:
        min_sv_size=config["min_sv_size"],
        sniffles_minsupport=config["sniffles_minsupport"],
        minsvlen_screen_ratio=config["minsvlen-screen-ratio"],
        mapq=config["mapq"],
        cluster_binsize=config["cluster-binsize"],
        min_coverage=config["min_coverage"],
    shell:
        """
        sniffles --input {input.bam} \
        --vcf {output.vcf} \
        --reference {input.fasta} \
        --threads {resources.cpus_per_task} \
        --allow-overwrite \
        --minsvlen {params.min_sv_size} \
        --minsupport {params.sniffles_minsupport} \
        --minsvlen-screen-ratio {params.minsvlen_screen_ratio} \
        --mapq {params.mapq} \
        --cluster-binsize {params.cluster_binsize} \
        --qc-coverage {params.min_coverage} \
        --output-rnames \
        --all-contigs
        # Consistent renaming of VCF header with sample id
        bcftools reheader --samples {input.sampleids} --output {output.vcf_raw} {output.vcf}
        bcftools view -f PASS --output-file {output.vcf_renamed} {output.vcf_raw}
        """


rule cutesv:
    """
    SV calling with CuteSV
    """
    input:
        bam="{wdir}/{sample}/bam/{genome}_{aligner}_sorted.bam",
        bai="{wdir}/{sample}/bam/{genome}_{aligner}_sorted.bam.bai",
        fasta="{wdir}/genome/{genome}.fna",
        sampleids="{wdir}/{sample}/{genome}.samples",
    output:
        vcf=temp("{wdir}/{sample}/calling/{genome}_{aligner}_cutesv_tmp.vcf"),
        vcf_raw=temp("{wdir}/{sample}/calling/{genome}_{aligner}_cutesv_raw.vcf"),
        vcf_renamed=temp("{wdir}/{sample}/calling/{genome}_{aligner}_cutesv.vcf"),
    resources:
        tmpdir=get_big_temp,
    conda:
        "../envs/cutesv.yaml"
    log:
        "{wdir}/{sample}/logs/{genome}_{aligner}.cutesv.log",
    benchmark:
        "{wdir}/{sample}/benchmarks/{genome}_{aligner}.cutesv.tsv"
    params:
        max_cluster_bias_INS=config["max_cluster_bias_INS"],
        diff_ratio_merging_INS=config["diff_ratio_merging_INS"],
        max_cluster_bias_DEL=config["max_cluster_bias_DEL"],
        diff_ratio_merging_DEL=config["diff_ratio_merging_DEL"],
        max_size=config["max_size"],
        min_coverage=config["min_coverage"],
        min_sv_size=config["min_sv_size"],
        min_siglength=config["min_siglength"],
        wdir=wdir,
    shell:
        """
        if [ -d "{params.wdir}/{wildcards.sample}/cutesv_{wildcards.aligner}" ]; then
        rm -rf {params.wdir}/{wildcards.sample}/cutesv_{wildcards.aligner}
          fi
        mkdir -p {params.wdir}/{wildcards.sample}/cutesv_{wildcards.aligner}
        cuteSV --max_cluster_bias_INS {params.max_cluster_bias_INS} \
        --diff_ratio_merging_INS {params.diff_ratio_merging_INS} \
        --max_cluster_bias_DEL {params.max_cluster_bias_DEL} \
        --genotype --report_readid \
        --diff_ratio_merging_DEL {params.diff_ratio_merging_DEL} \
        --max_size {params.max_size} \
        --min_support {params.min_coverage} \
        --min_size {params.min_sv_size} \
        --min_siglength {params.min_siglength} \
        --threads {threads} \
        {input.bam} {input.fasta} {output.vcf} {params.wdir}/{wildcards.sample}/cutesv_{wildcards.aligner}/
        # Consistent renaming of VCF header with sample id
        bcftools reheader --samples {input.sampleids} --output {output.vcf_raw} {output.vcf}
        bcftools view -f PASS --output-file {output.vcf_renamed} {output.vcf_raw}
        """


rule debreak:
    """
    SV calling with DeBreak

    -t is raised to 2 when fewer threads are allocated: DeBreak builds its worker pool
    as multiprocessing.Pool(threads // 2), so with 1 thread it asks for 0 processes and
    crashes ("Number of processes must be at least 1"). This happens with --cores 1, or
    with any profile that has no set-threads entry for debreak (profiles/ci).
    """
    input:
        bam="{wdir}/{sample}/bam/{genome}_{aligner}_sorted.bam",
        bai="{wdir}/{sample}/bam/{genome}_{aligner}_sorted.bam.bai",
        fasta="{wdir}/genome/{genome}.fna",
        sampleids="{wdir}/{sample}/{genome}.samples",
    output:
        vcf=temp("{wdir}/{sample}/calling/{genome}_{aligner}_debreak_tmp.vcf"),
        vcf_raw=temp("{wdir}/{sample}/calling/{genome}_{aligner}_debreak_raw.vcf"),
        vcf_renamed=temp("{wdir}/{sample}/calling/{genome}_{aligner}_debreak.vcf"),
    conda:
        "../envs/debreak.yaml"
    resources:
        tmpdir=get_big_temp,
    log:
        "{wdir}/{sample}/logs/{genome}_{aligner}.debreak.log",
    benchmark:
        "{wdir}/{sample}/benchmarks/{genome}_{aligner}.debreak.tsv"
    params:
        min_sv_size=config["min_sv_size"],
        min_coverage=config["min_coverage"],
        wdir=wdir,
    shell:
        """
        echo $PATH
        conda --version
        python --version
        python -c 'import sys; print(sys.prefix), print(sys.path)'

        debreak --bam {input.bam} \
        --outpath {params.wdir}/{wildcards.sample}/debreak_{wildcards.aligner}/ \
        --rescue_large_ins \
        --rescue_dup \
        -t $(( {resources.cpus_per_task} < 2 ? 2 : {resources.cpus_per_task} )) \
        --min_size {params.min_sv_size} \
        --min_support {params.min_coverage} --poa \
        --ref {input.fasta}
        mv {params.wdir}/{wildcards.sample}/debreak_{wildcards.aligner}/debreak.vcf {output.vcf}
        # Consistent renaming of VCF header with sample id
        bcftools reheader --samples {input.sampleids} --output {output.vcf_raw} {output.vcf}
        bcftools view -f PASS --output-file {output.vcf_renamed} {output.vcf_raw}
        """


rule removeBND:
    """
    Remove BND before merging - BND are difficult to treat in downstream analyses
    Remove TRANSLOCATION (TRA)

    One job per aligner + caller callset, so the rule follows the `aligners` config key.
    DeBreak needs a different filter from the other three: it writes the type in
    SVTYPE= only, while svim, cuteSV and Sniffles put BND in the ALT/ID fields as well,
    where the looser pattern catches it.
    """
    wildcard_constraints:
        caller="|".join(CALLERS),
    input:
        vcf="{wdir}/{sample}/calling/{genome}_{aligner}_{caller}.vcf",
    output:
        vcf=temp("{wdir}/{sample}/calling/{genome}_{aligner}_{caller}_noBND.vcf"),
    params:
        bnd_filter=lambda wildcards: (
            "grep -v 'SVTYPE=BND' | grep -v 'SVTYPE=TRA'"
            if wildcards.caller == "debreak"
            else "grep -v '[a-zA-Z]*.BND'"
        ),
    conda:
        "../envs/bcftools.yaml"
    log:
        "{wdir}/{sample}/logs/{genome}_{aligner}_{caller}.removeBND.log",
    benchmark:
        "{wdir}/{sample}/benchmarks/{genome}_{aligner}_{caller}.removeBND.tsv"
    shell:
        """
        cat {input.vcf} | {params.bnd_filter} > {output.vcf} 2> {log}
        """


rule vcf_sv_specification:
    """
    Combine all sorts of VCF correction steps for a consistent SV VCF specification
    REPLACE older dup_to_ins, fix_svlen_in_debreak_del and add_svlen_to_inv_svim rules
    """
    input:
        vcf="{wdir}/{sample}/calling/{genome}_{aligner}_{caller}_noBND.vcf",
        fasta="{wdir}/genome/{genome}.fna",
    output:
        vcf=temp(
            "{wdir}/{sample}/preprocess/{genome}_{aligner}_{caller}_preprocess.vcf"
        ),
        vcf_tmp=temp(
            "{wdir}/{sample}/preprocess/{genome}_{aligner}_{caller}_preprocess_temp.vcf"
        ),
    conda:
        "../envs/pysam_v2.yaml"
    log:
        "{wdir}/{sample}/logs/{genome}_{aligner}_{caller}.vcf_sv_specification.log",
    benchmark:
        "{wdir}/{sample}/benchmarks/{genome}_{aligner}_{caller}.vcf_sv_specification.tsv"
    params:
        filter_variant_positions=config["filter_variant_positions"],
        wdir=wdir,
    shell:
        """
        mkdir -p {params.wdir}/{wildcards.sample}/preprocess
        python workflow/scripts/vcf_sv_specification.py {input.vcf} {output.vcf_tmp} {input.fasta}
        if [ -f "{params.filter_variant_positions}" ]; then
        bcftools view -T ^{params.filter_variant_positions} {output.vcf_tmp} > {output.vcf}
        #vcftools --exclude-positions {params.filter_variant_positions} --vcf {output.vcf_tmp} --recode-INFO-all --stdout > {output.vcf}
        else
        cp {output.vcf_tmp} {output.vcf}
        fi
        """


rule sniffles2plot:
    """
    Run sniffles2-plot for each SV caller
    The sniffles2-plot package output a set of QC summary plots for a single VCF

    One job per aligner + caller, so the rule follows the `aligners` config key. DeBreak
    is absent on purpose: sniffles2_plot cannot read its VCF, which is why PLOT_CALLERS
    in workflow/Snakefile is a subset of CALLERS.
    """
    wildcard_constraints:
        caller="|".join(PLOT_CALLERS),
    input:
        vcf="{wdir}/{sample}/calling/{genome}_{aligner}_{caller}_noBND.vcf",
    output:
        plot="{wdir}/{sample}/calling_QC/{aligner}_{caller}_QC_{genome}/variant_count.jpg",
    conda:
        "../envs/sniffles.yaml"
    params:
        outdir="{wdir}/{sample}/calling_QC/{aligner}_{caller}_QC_{genome}",
    log:
        "{wdir}/{sample}/logs/{genome}_{aligner}_{caller}_sniffles2plot.log",
    benchmark:
        "{wdir}/{sample}/benchmarks/{genome}_{aligner}_{caller}.sniffles2plot.tsv"
    shell:
        """
        python3 -m sniffles2_plot -i {input.vcf} -o {params.outdir}/ 2> {log}
        """


rule genotype_svim:
    """
    Use SVjedigraph to genotype one callset
    used downstream to estimate uncertainty with ensemble methods
    """
    input:
        vcf="{wdir}/{sample}/preprocess/{genome}_{aligner}_svim_preprocess.vcf",
        fasta="{wdir}/genome/{genome}.fna",
        merged_fastq="{wdir}/{sample}/fastq/{genome}_filtered.fastq.gz",
        sampleids="{wdir}/{sample}/{genome}.samples",
    output:
        vcf_temp=temp(
            "{wdir}/{sample}/genotype/{genome}_{aligner}_svim_genotype_tmp.vcf"
        ),
        vcf_renamed=temp(
            "{wdir}/{sample}/genotype/{genome}_{aligner}_svim_genotype.vcf"
        ),
        gfa=temp("{wdir}/{sample}/genotype/{genome}_{aligner}_svim.gfa"),
        gaf=temp("{wdir}/{sample}/genotype/{genome}_{aligner}_svim.gaf"),
        aln="{wdir}/{sample}/genotype/{genome}_{aligner}_svim_informative_aln.json",
    conda:
        "../envs/svjedi-graph.yaml"
    log:
        "{wdir}/{sample}/logs/{genome}_{aligner}.genotype_svim.log",
    benchmark:
        "{wdir}/{sample}/benchmarks/{genome}_{aligner}.genotype_svim.tsv"
    params:
        svjedigraph_minsupport=config["svjedigraph_minsupport"],
        wdir=wdir,
        genome=genome,
    shell:
        """
        svjedi-graph.py -v {input.vcf} -r {input.fasta} \
        -q {input.merged_fastq} -p {params.wdir}/{wildcards.sample}/genotype/{params.genome}_{wildcards.aligner}_svim \
        -t {resources.cpus_per_task} \
        --minsupport {params.svjedigraph_minsupport}
        mv --force {params.wdir}/{wildcards.sample}/genotype/{params.genome}_{wildcards.aligner}_svim_genotype.vcf {output.vcf_temp}
        # Consistent renaming of VCF header with sample id
        bcftools reheader --samples {input.sampleids} --output {output.vcf_renamed} {output.vcf_temp}
        """


rule genotype_cutesv:
    """
    Use SVjedigraph to genotype one callset
    used downstream to estimate uncertainty with ensemble methods
    """
    input:
        vcf="{wdir}/{sample}/preprocess/{genome}_{aligner}_cutesv_preprocess.vcf",
        fasta="{wdir}/genome/{genome}.fna",
        merged_fastq="{wdir}/{sample}/fastq/{genome}_filtered.fastq.gz",
        sampleids="{wdir}/{sample}/{genome}.samples",
    output:
        vcf_temp=temp(
            "{wdir}/{sample}/genotype/{genome}_{aligner}_cutesv_genotype_tmp.vcf"
        ),
        vcf_renamed=temp(
            "{wdir}/{sample}/genotype/{genome}_{aligner}_cutesv_genotype.vcf"
        ),
        gfa=temp("{wdir}/{sample}/genotype/{genome}_{aligner}_cutesv.gfa"),
        gaf=temp("{wdir}/{sample}/genotype/{genome}_{aligner}_cutesv.gaf"),
        aln="{wdir}/{sample}/genotype/{genome}_{aligner}_cutesv_informative_aln.json",
    conda:
        "../envs/svjedi-graph.yaml"
    log:
        "{wdir}/{sample}/logs/{genome}_{aligner}.genotype_cutesv.log",
    benchmark:
        "{wdir}/{sample}/benchmarks/{genome}_{aligner}.genotype_cutesv.tsv"
    params:
        svjedigraph_minsupport=config["svjedigraph_minsupport"],
        wdir=wdir,
        genome=genome,
    shell:
        """
        svjedi-graph.py -v {input.vcf} -r {input.fasta} \
        -q {input.merged_fastq} -p {params.wdir}/{wildcards.sample}/genotype/{params.genome}_{wildcards.aligner}_cutesv \
        -t {resources.cpus_per_task} \
        --minsupport {params.svjedigraph_minsupport}
        mv {output.vcf_renamed} {output.vcf_temp}
        # Consistent renaming of VCF header with sample id
        bcftools reheader --samples {input.sampleids} --output {output.vcf_renamed} {output.vcf_temp}
        """


rule genotype_sniffles:
    """
    Use SVjedigraph to genotype one callset
    used downstream to estimate uncertainty with ensemble methods
    """
    input:
        vcf="{wdir}/{sample}/preprocess/{genome}_{aligner}_sniffles_preprocess.vcf",
        fasta="{wdir}/genome/{genome}.fna",
        merged_fastq="{wdir}/{sample}/fastq/{genome}_filtered.fastq.gz",
        sampleids="{wdir}/{sample}/{genome}.samples",
    output:
        vcf_temp=temp(
            "{wdir}/{sample}/genotype/{genome}_{aligner}_sniffles_genotype_tmp.vcf"
        ),
        vcf_renamed=temp(
            "{wdir}/{sample}/genotype/{genome}_{aligner}_sniffles_genotype.vcf"
        ),
        gfa=temp("{wdir}/{sample}/genotype/{genome}_{aligner}_sniffles.gfa"),
        gaf=temp("{wdir}/{sample}/genotype/{genome}_{aligner}_sniffles.gaf"),
        aln="{wdir}/{sample}/genotype/{genome}_{aligner}_sniffles_informative_aln.json",
    conda:
        "../envs/svjedi-graph.yaml"
    log:
        "{wdir}/{sample}/logs/{genome}_{aligner}.genotype_sniffles.log",
    benchmark:
        "{wdir}/{sample}/benchmarks/{genome}_{aligner}.genotype_sniffles.tsv"
    params:
        svjedigraph_minsupport=config["svjedigraph_minsupport"],
        wdir=wdir,
        genome=genome,
    shell:
        """
        svjedi-graph.py -v {input.vcf} -r {input.fasta} \
        -q {input.merged_fastq} -p {params.wdir}/{wildcards.sample}/genotype/{params.genome}_{wildcards.aligner}_sniffles \
        -t {resources.cpus_per_task} \
        --minsupport {params.svjedigraph_minsupport}
        mv {output.vcf_renamed} {output.vcf_temp}
        # Consistent renaming of VCF header with sample id
        bcftools reheader --samples {input.sampleids} --output {output.vcf_renamed} {output.vcf_temp}
        """


rule genotype_debreak:
    """
    Use SVjedigraph to genotype one callset
    used downstream to estimate uncertainty with ensemble methods
    """
    input:
        vcf="{wdir}/{sample}/preprocess/{genome}_{aligner}_debreak_preprocess.vcf",
        fasta="{wdir}/genome/{genome}.fna",
        merged_fastq="{wdir}/{sample}/fastq/{genome}_filtered.fastq.gz",
        sampleids="{wdir}/{sample}/{genome}.samples",
    output:
        vcf_temp=temp(
            "{wdir}/{sample}/genotype/{genome}_{aligner}_debreak_genotype_tmp.vcf"
        ),
        vcf_renamed=temp(
            "{wdir}/{sample}/genotype/{genome}_{aligner}_debreak_genotype.vcf"
        ),
        gfa=temp("{wdir}/{sample}/genotype/{genome}_{aligner}_debreak.gfa"),
        gaf=temp("{wdir}/{sample}/genotype/{genome}_{aligner}_debreak.gaf"),
        aln="{wdir}/{sample}/genotype/{genome}_{aligner}_debreak_informative_aln.json",
    conda:
        "../envs/svjedi-graph.yaml"
    log:
        "{wdir}/{sample}/logs/{genome}_{aligner}.genotype_debreak.log",
    benchmark:
        "{wdir}/{sample}/benchmarks/{genome}_{aligner}.genotype_debreak.tsv"
    params:
        svjedigraph_minsupport=config["svjedigraph_minsupport"],
        wdir=wdir,
        genome=genome,
    shell:
        """
        svjedi-graph.py -v {input.vcf} -r {input.fasta} \
        -q {input.merged_fastq} -p {params.wdir}/{wildcards.sample}/genotype/{params.genome}_{wildcards.aligner}_debreak \
        -t {resources.cpus_per_task} \
        --minsupport {params.svjedigraph_minsupport}
        mv {params.wdir}/{wildcards.sample}/genotype/{params.genome}_{wildcards.aligner}_debreak_genotype.vcf {output.vcf_temp}
        # Consistent renaming of VCF header with sample id
        bcftools reheader --samples {input.sampleids} --output {output.vcf_renamed} {output.vcf_temp}
        """


rule basic_filter:
    """
    After genotyping, apply basic filtering on the genotypes
    Filter DEPTH (min/max DEPTH DP and min AD)
    Filter max SV size

    min_alt_depth is tested on the ALT read count, FMT/AD[0:1] (sample 0, AD value 1).
    It used to be MIN(AD), the minimum over the REF and ALT counts, which removed every
    homozygous-alternative call: a correct 1/1 genotype has a REF count of ~0. Found by
    the end-to-end test (.test/e2e/), where all homozygous planted SVs were lost here.

    Optional, off by default (config key basic_filter). When off, the genotyped VCF is
    copied unchanged, so the rules downstream read the same _filtered.vcf path either
    way. A copy, not a symlink: rule jasmine rewrites these files in place.
    """
    input:
        vcf="{wdir}/{sample}/genotype/{genome}_{aligner}_{caller}_genotype.vcf",
    output:
        vcf=("{wdir}/{sample}/filtered/{genome}_{aligner}_{caller}_filtered.vcf"),
    conda:
        "../envs/bcftools.yaml"
    log:
        "{wdir}/{sample}/logs/{genome}_{aligner}_{caller}.basic_filter.log",
    benchmark:
        "{wdir}/{sample}/benchmarks/{genome}_{aligner}_{caller}.basic_filter.tsv"
    params:
        apply=config_flag("basic_filter"),
        max_sv_size=config["max_sv_size"],
        min_alt_depth=config["min_alt_depth"],
        min_depth=config["min_depth"],
        max_depth=config["max_depth"],
    shell:
        """
        if [ "{params.apply}" = "True" ]
        then
        bcftools filter -e "abs(SVLEN) > {params.max_sv_size} || MAX(FMT/AD[*:1]) < {params.min_alt_depth} || MIN(FMT/DP) < {params.min_depth} || MAX(FMT/DP) > {params.max_depth}" -o {output.vcf} -O v {input.vcf} 2> {log}
        else
        echo "basic_filter is false: {input.vcf} copied unfiltered." > {log}
        cp -f {input.vcf} {output.vcf}
        fi
        """


rule gzip_filtered:
    """
    """
    input:
        vcf="{wdir}/{sample}/filtered/{genome}_{aligner}_{caller}_filtered.vcf",
        final="{wdir}/{sample}/{genome}_final.vcf.gz",
    output:
        vcf="{wdir}/{sample}/filtered/{genome}_{aligner}_{caller}_filtered.vcf.gz",
        index="{wdir}/{sample}/filtered/{genome}_{aligner}_{caller}_filtered.vcf.gz.csi",
    conda:
        "../envs/bcftools.yaml"
    log:
        "{wdir}/{sample}/logs/{genome}_{aligner}_{caller}.gzip_filtered.log",
    benchmark:
        "{wdir}/{sample}/benchmarks/{genome}_{aligner}_{caller}.gzip_filtered.tsv"
    shell:
        """
        bgzip -f {input.vcf}
        tabix --csi -f {output.vcf}
        """


rule gzip_genotype:
    """
    """
    input:
        vcf="{wdir}/{sample}/genotype/{genome}_{aligner}_{caller}_genotype.vcf",
        final="{wdir}/{sample}/{genome}_final.vcf.gz",
    output:
        vcf="{wdir}/{sample}/genotype/{genome}_{aligner}_{caller}_genotype.vcf.gz",
        index="{wdir}/{sample}/genotype/{genome}_{aligner}_{caller}_genotype.vcf.gz.csi",
    conda:
        "../envs/bcftools.yaml"
    log:
        "{wdir}/{sample}/logs/{genome}_{aligner}_{caller}.gzip_genotype.log",
    benchmark:
        "{wdir}/{sample}/benchmarks/{genome}_{aligner}_{caller}.gzip_genotype.tsv"
    shell:
        """
        # The genotyper can emit records out of order (e.g. 6577241 before 6577240), which
        # tabix rejects: coordinate-sort while compressing.
        bcftools sort -T $(dirname {output.vcf})/bcftools_sort_ -O z --write-index=csi -o {output.vcf} {input.vcf} 2> {log}
        """
