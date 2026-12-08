# =============================================================================
# Stage 6: variant calling, caller 1 - GATK HaplotypeCaller.
#
#   split_calling_regions   padded targets -> N chunks of similar size
#   haplotype_caller        one job per sample x chunk, gVCF mode
#   gather_gvcfs            chunks -> one gVCF per sample (reference order)
#   genotype_gvcf           gVCF -> raw VCF for that sample
#   hard_filter             GATK's recommended hard filters, SNPs and indels
#                           separately; failing calls are kept but marked
#
# A gVCF also records confidence at sites with no variant, so samples can be
# joint-genotyped later without re-calling. Scatter count comes from
# config["gatk"]["scatter_count"]; override with --set-scatter calling=N.
# =============================================================================


rule split_calling_regions:
    input:
        f"{RESULTS}/regions/calling.bed",
    output:
        scatter.calling(f"{RESULTS}/regions/scatter/{{scatteritem}}.bed"),
    log:
        f"{LOGS}/regions/split_calling_regions.log",
    localrule: True
    conda:
        "../envs/download.yaml"
    script:
        "../scripts/split_bed.py"


rule haplotype_caller:
    input:
        bam=f"{RESULTS}/bam/{{sample}}.bam",
        bai=f"{RESULTS}/bam/{{sample}}.bam.bai",
        ref=ref_files(ANALYSIS_REF),
        intervals=f"{RESULTS}/regions/scatter/{{scatteritem}}.bed",
    output:
        gvcf=temp(f"{RESULTS}/calls/gatk/chunks/{{sample}}/{{scatteritem}}.g.vcf.gz"),
        tbi=temp(f"{RESULTS}/calls/gatk/chunks/{{sample}}/{{scatteritem}}.g.vcf.gz.tbi"),
    params:
        java_mem=lambda w, resources: int(resources.mem_mb * 0.8),
    log:
        f"{LOGS}/haplotype_caller/{{sample}}.{{scatteritem}}.log",
    benchmark:
        f"{BENCH}/haplotype_caller/{{sample}}.{{scatteritem}}.tsv"
    conda:
        "../envs/gatk.yaml"
    threads: config["threads"]["call"]
    resources:
        mem_mb=lambda w: 4000 if is_test_run() else 8000,
        runtime=lambda w: 30 if is_test_run() else 240,
    shell:
        """
        gatk --java-options "-Xmx{params.java_mem}m -XX:ParallelGCThreads=1" \\
            HaplotypeCaller -R {input.ref[0]} -I {input.bam} -L {input.intervals} \\
            -O {output.gvcf} -ERC GVCF \\
            --native-pair-hmm-threads {threads} --tmp-dir {resources.tmpdir} \\
            > {log} 2>&1
        """


rule gather_gvcfs:
    input:
        lambda w: gather.calling(
            f"{RESULTS}/calls/gatk/chunks/{{sample}}/{{scatteritem}}.g.vcf.gz",
            sample=w.sample,
        ),
    output:
        gvcf=f"{RESULTS}/calls/gatk/{{sample}}.g.vcf.gz",
        tbi=f"{RESULTS}/calls/gatk/{{sample}}.g.vcf.gz.tbi",
    params:
        # Chunks arrive as 1-of-N ... N-of-N, which is reference order.
        inputs=lambda w, input: " ".join(f"-I {f}" for f in input),
    log:
        f"{LOGS}/gather_gvcfs/{{sample}}.log",
    benchmark:
        f"{BENCH}/gather_gvcfs/{{sample}}.tsv"
    conda:
        "../envs/gatk.yaml"
    resources:
        mem_mb=4000,
        runtime=30,
    shell:
        """
        (
        gatk --java-options "-Xmx3g" GatherVcfs {params.inputs} -O {output.gvcf}
        gatk IndexFeatureFile -I {output.gvcf}
        ) > {log} 2>&1
        """


rule genotype_gvcf:
    input:
        gvcf=f"{RESULTS}/calls/gatk/{{sample}}.g.vcf.gz",
        tbi=f"{RESULTS}/calls/gatk/{{sample}}.g.vcf.gz.tbi",
        ref=ref_files(ANALYSIS_REF),
        intervals=f"{RESULTS}/regions/calling.bed",
    output:
        vcf=temp(f"{RESULTS}/calls/gatk/{{sample}}.raw.vcf.gz"),
        tbi=temp(f"{RESULTS}/calls/gatk/{{sample}}.raw.vcf.gz.tbi"),
    params:
        java_mem=lambda w, resources: int(resources.mem_mb * 0.8),
    log:
        f"{LOGS}/genotype_gvcf/{{sample}}.log",
    benchmark:
        f"{BENCH}/genotype_gvcf/{{sample}}.tsv"
    conda:
        "../envs/gatk.yaml"
    resources:
        mem_mb=lambda w: 4000 if is_test_run() else 8000,
        runtime=lambda w: 30 if is_test_run() else 120,
    shell:
        """
        gatk --java-options "-Xmx{params.java_mem}m" GenotypeGVCFs \\
            -R {input.ref[0]} -V {input.gvcf} -L {input.intervals} -O {output.vcf} \\
            --tmp-dir {resources.tmpdir} > {log} 2>&1
        """


rule hard_filter:
    input:
        vcf=f"{RESULTS}/calls/gatk/{{sample}}.raw.vcf.gz",
        tbi=f"{RESULTS}/calls/gatk/{{sample}}.raw.vcf.gz.tbi",
        ref=ref_files(ANALYSIS_REF),
    output:
        vcf=f"{RESULTS}/calls/gatk/{{sample}}.vcf.gz",
        tbi=f"{RESULTS}/calls/gatk/{{sample}}.vcf.gz.tbi",
    params:
        filters=gatk_filter_args(),
    log:
        f"{LOGS}/hard_filter/{{sample}}.log",
    benchmark:
        f"{BENCH}/hard_filter/{{sample}}.tsv"
    conda:
        "../envs/gatk.yaml"
    resources:
        mem_mb=4000,
        runtime=30,
    shell:
        """
        gatk --java-options "-Xmx3g" VariantFiltration \\
            -R {input.ref[0]} -V {input.vcf} -O {output.vcf} \\
            {params.filters} > {log} 2>&1
        """
