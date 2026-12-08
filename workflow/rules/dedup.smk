# =============================================================================
# Stage 4: duplicate marking -> analysis-ready BAM.
#
# Picard MarkDuplicates flags (does not remove) read pairs that start and end
# at the same positions, which are most likely PCR or optical copies of one
# DNA fragment. Callers then ignore them, so one fragment cannot look like
# several independent reads supporting a variant.
#
# No base quality score recalibration (BQSR): DeepVariant does not use it, and
# on modern NovaSeq data it changes accuracy little while adding run time.
# =============================================================================


rule mark_duplicates:
    input:
        f"{RESULTS}/align/{{sample}}.sorted.bam",
    output:
        bam=f"{RESULTS}/bam/{{sample}}.bam",
        bai=f"{RESULTS}/bam/{{sample}}.bam.bai",
        metrics=f"{RESULTS}/qc/picard/{{sample}}.dup_metrics.txt",
    params:
        # Leave headroom between the JVM heap and the SLURM memory limit.
        java_mem=lambda w, resources: int(resources.mem_mb * 0.8),
    log:
        f"{LOGS}/mark_duplicates/{{sample}}.log",
    benchmark:
        f"{BENCH}/mark_duplicates/{{sample}}.tsv"
    conda:
        "../envs/picard.yaml"
    resources:
        mem_mb=lambda w: 8000 if is_test_run() else 16000,
        runtime=lambda w: 30 if is_test_run() else 180,
    shell:
        """
        (
        picard -Xmx{params.java_mem}m MarkDuplicates \\
            --INPUT {input} --OUTPUT {output.bam} --METRICS_FILE {output.metrics} \\
            --ASSUME_SORT_ORDER coordinate --TMP_DIR {resources.tmpdir}
        samtools index {output.bam}
        ) > {log} 2>&1
        """
