# =============================================================================
# Stage 3: alignment and coordinate sorting.
# Aligner is chosen in the config (bwa-mem2 or bwa). Each aligner keeps its
# index in its own folder next to the reference, so switching aligners never
# reuses the wrong index. The aligner streams straight into samtools sort, so
# no unsorted BAM is ever written.
# =============================================================================


rule bwa_mem2_index:
    input:
        f"{RESOURCES}/reference/{{ref}}/genome.fa",
    output:
        multiext(
            f"{RESOURCES}/reference/{{ref}}/bwa-mem2/genome.fa",
            *INDEX_EXT["bwa-mem2"],
        ),
    params:
        prefix=lambda w, output: output[0].removesuffix(INDEX_EXT["bwa-mem2"][0]),
    log:
        f"{LOGS_RES}/bwa_mem2_index_{{ref}}.log",
    benchmark:
        f"{BENCH_RES}/bwa_mem2_index_{{ref}}.tsv"
    conda:
        "../envs/align.yaml"
    resources:
        # BWA-MEM2 indexing needs roughly 28 bytes of RAM per reference base.
        mem_mb=lambda w, input: max(4000, int(input.size_mb * 30)),
        runtime=lambda w, input: 30 if input.size_mb < 500 else 240,
    shell:
        "bwa-mem2 index -p {params.prefix} {input} > {log} 2>&1"


rule bwa_index:
    input:
        f"{RESOURCES}/reference/{{ref}}/genome.fa",
    output:
        multiext(f"{RESOURCES}/reference/{{ref}}/bwa/genome.fa", *INDEX_EXT["bwa"]),
    params:
        prefix=lambda w, output: output[0].removesuffix(INDEX_EXT["bwa"][0]),
    log:
        f"{LOGS_RES}/bwa_index_{{ref}}.log",
    benchmark:
        f"{BENCH_RES}/bwa_index_{{ref}}.tsv"
    conda:
        "../envs/align.yaml"
    resources:
        mem_mb=lambda w, input: max(2000, int(input.size_mb * 3)),
        runtime=lambda w, input: 30 if input.size_mb < 500 else 180,
    shell:
        "bwa index -p {params.prefix} {input} > {log} 2>&1"


rule align:
    input:
        r1=f"{RESULTS}/trimmed/{{sample}}_R1.fastq.gz",
        r2=f"{RESULTS}/trimmed/{{sample}}_R2.fastq.gz",
        index=aligner_index(ANALYSIS_REF),
    output:
        temp(f"{RESULTS}/align/{{sample}}.sorted.bam"),
    params:
        aligner="bwa-mem2 mem" if ALIGNER == "bwa-mem2" else "bwa mem",
        prefix=lambda w, input: input.index[0].removesuffix(INDEX_EXT[ALIGNER][0]),
        # Read group: GATK needs SM; LB lets duplicate marking work per library.
        rg=lambda w: f"@RG\\tID:{w.sample}\\tSM:{w.sample}\\tLB:{w.sample}\\tPL:ILLUMINA",
        sort_threads=lambda w, threads: min(4, threads),
    log:
        f"{LOGS}/align/{{sample}}.log",
    benchmark:
        f"{BENCH}/align/{{sample}}.tsv"
    conda:
        "../envs/align.yaml"
    threads: config["threads"]["align"]
    resources:
        mem_mb=lambda w: 8000 if is_test_run() else 32000,
        runtime=lambda w: 30 if is_test_run() else 360,
    shell:
        """
        ( {params.aligner} -t {threads} -R '{params.rg}' {params.prefix} {input.r1} {input.r2} \\
            | samtools sort -@ {params.sort_threads} -m 1G \\
                -T {resources.tmpdir}/{wildcards.sample}.sort -o {output} - \\
        ) > {log} 2>&1
        """
