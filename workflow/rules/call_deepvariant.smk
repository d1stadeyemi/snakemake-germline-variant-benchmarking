# =============================================================================
# Stage 7: variant calling, caller 2 - DeepVariant (Apptainer container).
#
# DeepVariant turns the reads around each candidate site into an image-like
# tensor and classifies the genotype with a convolutional neural network.
# It runs as one job per sample and parallelises internally (--num_shards),
# in contrast to GATK, which this pipeline scatters across many SLURM jobs.
#
# Sites DeepVariant judges non-variant are labelled RefCall in FILTER;
# benchmarking uses PASS calls only, as for GATK.
#
# Training data note (README): the v1.10 WES model was trained on HG001,
# HG002, HG004-HG007 exomes, never on HG003 and never on chr20-chr22. The
# chr20 test results are therefore held out for every sample.
# =============================================================================


rule deepvariant:
    input:
        bam=f"{RESULTS}/bam/{{sample}}.bam",
        bai=f"{RESULTS}/bam/{{sample}}.bam.bai",
        ref=ref_files(ANALYSIS_REF),
        regions=f"{RESULTS}/regions/calling.bed",
    output:
        vcf=f"{RESULTS}/calls/deepvariant/{{sample}}.vcf.gz",
        tbi=f"{RESULTS}/calls/deepvariant/{{sample}}.vcf.gz.tbi",
        gvcf=f"{RESULTS}/calls/deepvariant/{{sample}}.g.vcf.gz",
        gtbi=f"{RESULTS}/calls/deepvariant/{{sample}}.g.vcf.gz.tbi",
    params:
        # Inside the repository, so it is always visible in the container.
        workdir=f"{RESULTS}/calls/deepvariant/tmp_{{sample}}",
    log:
        f"{LOGS}/deepvariant/{{sample}}.log",
    benchmark:
        f"{BENCH}/deepvariant/{{sample}}.tsv"
    container:
        config["containers"]["deepvariant"]
    threads: config["threads"]["deepvariant"]
    resources:
        # call_variants loads the CNN and classifies examples in batches of
        # 1024, which needs well over 8 GB even for a small test. Memory grows
        # with each retry (attempt 2 gets twice as much) in case of OOM.
        mem_mb=lambda w, attempt: (16000 if is_test_run() else 48000) * attempt,
        runtime=lambda w: 60 if is_test_run() else 480,
    shell:
        """
        (
        rm -rf {params.workdir} && mkdir -p {params.workdir}
        /opt/deepvariant/bin/run_deepvariant \\
            --model_type=WES \\
            --ref={input.ref[0]} \\
            --reads={input.bam} \\
            --regions={input.regions} \\
            --output_vcf={output.vcf} \\
            --output_gvcf={output.gvcf} \\
            --num_shards={threads} \\
            --intermediate_results_dir={params.workdir}
        rm -rf {params.workdir}
        ) > {log} 2>&1
        """
