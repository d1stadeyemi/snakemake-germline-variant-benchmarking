# =============================================================================
# Stage 5: alignment QC.
#   mosdepth          depth over capture targets; % target bases >= 20x / 30x
#   samtools          flagstat (mapping, pairing) and stats (insert size, ...)
#   CollectHsMetrics  standard hybrid-capture metrics: on-target rate,
#                     mean target coverage, fold-80 base penalty (how evenly
#                     coverage is spread), % zero-coverage targets
# All use the unpadded capture targets within the run's scope.
# =============================================================================


rule mosdepth:
    input:
        bam=f"{RESULTS}/bam/{{sample}}.bam",
        bai=f"{RESULTS}/bam/{{sample}}.bam.bai",
        targets=TARGETS_SCOPE,
    output:
        summary=f"{RESULTS}/qc/mosdepth/{{sample}}.mosdepth.summary.txt",
        dist=f"{RESULTS}/qc/mosdepth/{{sample}}.mosdepth.region.dist.txt",
        regions=f"{RESULTS}/qc/mosdepth/{{sample}}.regions.bed.gz",
        thresholds=f"{RESULTS}/qc/mosdepth/{{sample}}.thresholds.bed.gz",
    params:
        prefix=f"{RESULTS}/qc/mosdepth/{{sample}}",
    log:
        f"{LOGS}/mosdepth/{{sample}}.log",
    benchmark:
        f"{BENCH}/mosdepth/{{sample}}.tsv"
    conda:
        "../envs/mosdepth.yaml"
    threads: 4
    resources:
        mem_mb=4000,
        runtime=lambda w: 15 if is_test_run() else 60,
    shell:
        # -n: skip per-base output; -Q 20: count only confidently mapped reads.
        # Duplicates, secondary and QC-fail reads are excluded by default.
        """
        mosdepth -t {threads} -n -Q 20 --by {input.targets} --thresholds 20,30 \\
            {params.prefix} {input.bam} > {log} 2>&1
        """


rule samtools_stats:
    input:
        bam=f"{RESULTS}/bam/{{sample}}.bam",
        bai=f"{RESULTS}/bam/{{sample}}.bam.bai",
    output:
        flagstat=f"{RESULTS}/qc/samtools/{{sample}}.flagstat.txt",
        stats=f"{RESULTS}/qc/samtools/{{sample}}.stats.txt",
    log:
        f"{LOGS}/samtools_stats/{{sample}}.log",
    benchmark:
        f"{BENCH}/samtools_stats/{{sample}}.tsv"
    conda:
        "../envs/align.yaml"
    threads: 2
    resources:
        mem_mb=2000,
        runtime=lambda w: 15 if is_test_run() else 60,
    shell:
        """
        (
        samtools flagstat -@ {threads} {input.bam} > {output.flagstat}
        samtools stats -@ {threads} {input.bam} > {output.stats}
        ) 2> {log}
        """


rule targets_interval_list:
    input:
        bed=TARGETS_SCOPE,
        dict=ANALYSIS_REF.removesuffix(".fa") + ".dict",
    output:
        f"{RESULTS}/regions/targets_scope.interval_list",
    log:
        f"{LOGS}/regions/targets_interval_list.log",
    conda:
        "../envs/picard.yaml"
    localrule: True
    shell:
        "picard BedToIntervalList --INPUT {input.bed} --OUTPUT {output} "
        "--SEQUENCE_DICTIONARY {input.dict} > {log} 2>&1"


rule hs_metrics:
    input:
        bam=f"{RESULTS}/bam/{{sample}}.bam",
        bai=f"{RESULTS}/bam/{{sample}}.bam.bai",
        intervals=f"{RESULTS}/regions/targets_scope.interval_list",
        ref=ref_files(ANALYSIS_REF),
    output:
        f"{RESULTS}/qc/picard/{{sample}}.hs_metrics.txt",
    params:
        java_mem=lambda w, resources: int(resources.mem_mb * 0.8),
    log:
        f"{LOGS}/hs_metrics/{{sample}}.log",
    benchmark:
        f"{BENCH}/hs_metrics/{{sample}}.tsv"
    conda:
        "../envs/picard.yaml"
    resources:
        mem_mb=8000,
        runtime=lambda w: 15 if is_test_run() else 90,
    shell:
        # Same list for baits and targets: the kit's BED holds target regions.
        """
        picard -Xmx{params.java_mem}m CollectHsMetrics \\
            --INPUT {input.bam} --OUTPUT {output} --REFERENCE_SEQUENCE {input.ref[0]} \\
            --BAIT_INTERVALS {input.intervals} --TARGET_INTERVALS {input.intervals} \\
            --TMP_DIR {resources.tmpdir} > {log} 2>&1
        """
