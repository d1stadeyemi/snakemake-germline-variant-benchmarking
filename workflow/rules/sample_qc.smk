# =============================================================================
# Stage 9: sample-level QC with the germlineqc package (src/germlineqc).
#
# All logic lives in the package; these rules only call its CLI. The package
# source files are listed as inputs, so editing the code reruns QC.
#
#   sample_qc   one sample: parse every tool output into metrics, apply the
#               thresholds in config/qc_thresholds.yaml -> long TSV
#   qc_merge    all samples -> sample_qc.tsv (one row per sample, a status
#               column per metric, overall PASS/WARN/FAIL) + long table
# =============================================================================


rule sample_qc:
    input:
        fastp=f"{RESULTS}/qc/fastp/{{sample}}.fastp.json",
        samtools_stats=f"{RESULTS}/qc/samtools/{{sample}}.stats.txt",
        dup_metrics=f"{RESULTS}/qc/picard/{{sample}}.dup_metrics.txt",
        hs_metrics=f"{RESULTS}/qc/picard/{{sample}}.hs_metrics.txt",
        mosdepth_summary=f"{RESULTS}/qc/mosdepth/{{sample}}.mosdepth.summary.txt",
        mosdepth_thresholds=f"{RESULTS}/qc/mosdepth/{{sample}}.thresholds.bed.gz",
        mosdepth_regions=f"{RESULTS}/qc/mosdepth/{{sample}}.regions.bed.gz",
        # Variant metrics on PASS calls inside the unpadded capture targets.
        bcftools_stats=lambda w: f"{RESULTS}/qc/bcftools/{w.sample}.{QC_CALLER}.targets.stats.txt",
        thresholds=config["qc_thresholds"],
        package=QC_PACKAGE_SRC,
    output:
        f"{RESULTS}/qc/sample_qc/{{sample}}.tsv",
    params:
        sex=lambda w: samples.loc[w.sample, "sex"],
    log:
        f"{LOGS}/sample_qc/{{sample}}.log",
    localrule: True
    conda:
        "../envs/python.yaml"
    shell:
        """
        PYTHONPATH=src python -m germlineqc sample \\
            --sample {wildcards.sample} --expected-sex {params.sex} \\
            --thresholds {input.thresholds} \\
            --fastp {input.fastp} --samtools-stats {input.samtools_stats} \\
            --dup-metrics {input.dup_metrics} --hs-metrics {input.hs_metrics} \\
            --mosdepth-summary {input.mosdepth_summary} \\
            --mosdepth-thresholds {input.mosdepth_thresholds} \\
            --mosdepth-regions {input.mosdepth_regions} \\
            --bcftools-stats {input.bcftools_stats} \\
            --out {output} > {log} 2>&1
        """


rule qc_merge:
    input:
        tables=expand(f"{RESULTS}/qc/sample_qc/{{s}}.tsv", s=SAMPLES),
        package=QC_PACKAGE_SRC,
    output:
        wide=f"{RESULTS}/qc/sample_qc.tsv",
        long=f"{RESULTS}/qc/sample_qc_long.tsv",
    log:
        f"{LOGS}/qc_merge.log",
    localrule: True
    conda:
        "../envs/python.yaml"
    shell:
        """
        PYTHONPATH=src python -m germlineqc merge --inputs {input.tables} \\
            --wide {output.wide} --long {output.long} > {log} 2>&1
        """
