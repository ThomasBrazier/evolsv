rule bwa_index:
    """
    BWA index of the shared reference, built once for all individuals.
    truvari anno grm remaps k-mers with BWA and needs this index next to the FASTA.
    """
    input:
        fasta="{wdir}/genome/{genome}.fna",
    output:
        amb=temp("{wdir}/genome/{genome}.fna.amb"),
        ann=temp("{wdir}/genome/{genome}.fna.ann"),
        bwt=temp("{wdir}/genome/{genome}.fna.bwt"),
        pac=temp("{wdir}/genome/{genome}.fna.pac"),
        sa=temp("{wdir}/genome/{genome}.fna.sa"),
    conda:
        "../envs/truvari.yaml"
    log:
        "{wdir}/logs/bwa_index/{genome}.txt",
    benchmark:
        "{wdir}/genome/benchmarks/{genome}.bwa_index.tsv"
    shell:
        """
        bwa index {input.fasta} 2> {log}
        """


rule tabix_final_vcf:
    """
    Tabix index of the final VCF. Kept out of rule truvari_grm so that the latter needs
    nothing but Truvari from its container.
    """
    input:
        vcf="{wdir}/{sample}/{genome}_final.vcf.gz",
    output:
        tbi="{wdir}/{sample}/{genome}_final.vcf.gz.tbi",
    conda:
        "../envs/truvari.yaml"
    log:
        "{wdir}/{sample}/logs/tabix_final_vcf/{genome}.txt",
    benchmark:
        "{wdir}/{sample}/benchmarks/{genome}.tabix_final_vcf.tsv"
    shell:
        """
        tabix {input.vcf} 2> {log}
        """


rule truvari_grm:
    """
    truvari anno grm
    For every SV, we create a kmer over the the upstream and downstream reference and alternate breakpoints.
    We then remap that kmer to the reference genome and report alignment information.
    This does not alter the VCF traditional annotations,
    but instead will create a pandas DataFrame and save it to a joblib object.
    """
    input:
        vcf="{wdir}/{sample}/{genome}_final.vcf.gz",
        tbi="{wdir}/{sample}/{genome}_final.vcf.gz.tbi",
        fasta="{wdir}/genome/{genome}.fna",
        bwa_index=multiext(
            "{wdir}/genome/{genome}.fna", ".amb", ".ann", ".bwt", ".pac", ".sa"
        ),
    output:
        grm_pandas="{wdir}/{sample}/annotate_grm/{genome}_grm.jl",
    # Needs `--use-singularity`. `truvari anno grm` is not in recent Truvari releases,
    # so this does not come from envs/truvari.yaml.
    container:
        "docker://tombrazier/truvari"
    params:
        wdir=wdir,
        genome=genome,
        kmersize=config["grm_kmersize"],
        min_sv_size=config["min_sv_size"],
    log:
        "{wdir}/{sample}/logs/truvari_grm/{genome}.txt",
    benchmark:
        "{wdir}/{sample}/benchmarks/{genome}.truvari_grm.tsv"
    shell:
        """
        # The VCF is gzipped. A plain assignment, so that a read failure stops the job
        # instead of counting as zero calls.
        nsv=$(gzip -cd {input.vcf} 2> {log} | {{ grep -vc '^#' || [ $? -eq 1 ]; }})

        if [[ $nsv -eq 0 ]]; then
            echo "No SV found." >> {log}
            touch {output.grm_pandas}
        else
            truvari anno grm \
            -i {input.vcf} -r {input.fasta} -o {output.grm_pandas} \
            -k {params.kmersize} -m {params.min_sv_size} -t {resources.cpus_per_task} 2>> {log}
        fi
        """


# rule truvari_repeatmasker:
#     """
#     truvari anno repmask
#     Wrapper around RepeatMasker to annotate insertion sequences in a VCF.
#     """
#     input:
#         vcf = "{params.wdir}/{sample}/{params.genome}_final.vcf",
#         fasta = "{params.wdir}/{sample}/{params.genome}.fna"
#     output:
#         vcf = "{params.wdir}/{sample}/{params.genome}_repmasked.vcf"
#     conda:
#         "../envs/truvari.yaml"
#     shell:
#         """
#         truvari anno repmask -i {input.vcf} -o {output.vcf} [-e EXECUTABLE] [-m MIN_LENGTH] [-M MAX_LENGTH] [-t THRESHOLD] [-p PARAMS] [-T THREADS]
#         """
