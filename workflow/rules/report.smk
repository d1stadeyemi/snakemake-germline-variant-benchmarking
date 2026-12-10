# =============================================================================
# Stage 11: reporting.
#
#   performance_table   time and memory per rule, from every benchmark: file
#   report_figures      benchmark, strata, QC dashboard, run-QC z-scores,
#                       performance (results/<run>/report/figures/)
#   multiqc_tables      germlineqc and benchmark tables as MultiQC sections
#   multiqc             one HTML report: fastp, samtools, Picard, mosdepth,
#                       bcftools and the custom sections
# =============================================================================
REPORT = f"{RESULTS}/report"


rule performance_table:
    input:
        # Everything else first, so the table covers every job of the run.
        benchmark_outputs(),
        run_qc_outputs(),
        calls_outputs(),
        alignment_qc_outputs(),
    output:
        f"{REPORT}/performance.tsv",
    params:
        bench_root="benchmarks",
        run=RUN,
        samples=SAMPLES,
        ref_tokens=[REF_NAME, f"{REF_NAME}_{'_'.join(scope_contigs())}"],
    log:
        f"{LOGS}/report/performance_table.log",
    localrule: True
    conda:
        "../envs/python.yaml"
    script:
        "../scripts/performance_table.py"


rule report_figures:
    input:
        summary=f"{RESULTS}/benchmark/benchmark_summary.tsv",
        strata=f"{RESULTS}/benchmark/benchmark_strata.tsv",
        sample_qc=f"{RESULTS}/qc/sample_qc_long.tsv",
        outliers=f"{RESULTS}/qc/run_qc_outliers.tsv",
        performance=f"{REPORT}/performance.tsv",
        thresholds=config["qc_thresholds"],
        package=QC_PACKAGE_SRC,
    output:
        overview=f"{REPORT}/figures/benchmark_overview.png",
        strata=f"{REPORT}/figures/benchmark_strata.png",
        qc=f"{REPORT}/figures/qc_dashboard.png",
        zscores=f"{REPORT}/figures/run_qc_zscores.png",
        performance=f"{REPORT}/figures/performance.png",
    params:
        holdout_samples=config["benchmark"]["deepvariant_holdout_samples"],
        min_truth=config["report"]["min_truth_variants"],
        z=config["qc"]["outlier_z"],
    log:
        f"{LOGS}/report/report_figures.log",
    localrule: True
    conda:
        "../envs/python.yaml"
    script:
        "../scripts/report_figures.py"


rule multiqc_tables:
    input:
        sample_qc=f"{RESULTS}/qc/sample_qc.tsv",
        benchmark=f"{RESULTS}/benchmark/benchmark_summary.tsv",
        run_qc=f"{RESULTS}/qc/run_qc_summary.tsv",
    output:
        sample_qc=f"{REPORT}/multiqc_tables/germlineqc_mqc.tsv",
        benchmark=f"{REPORT}/multiqc_tables/benchmark_mqc.tsv",
        run_qc=f"{REPORT}/multiqc_tables/run_qc_mqc.tsv",
    log:
        f"{LOGS}/report/multiqc_tables.log",
    localrule: True
    conda:
        "../envs/python.yaml"
    script:
        "../scripts/multiqc_tables.py"


rule multiqc:
    input:
        tools=expand(
            [
                f"{RESULTS}/qc/fastp/{{s}}.fastp.json",
                f"{RESULTS}/qc/samtools/{{s}}.stats.txt",
                f"{RESULTS}/qc/samtools/{{s}}.flagstat.txt",
                f"{RESULTS}/qc/picard/{{s}}.dup_metrics.txt",
                f"{RESULTS}/qc/picard/{{s}}.hs_metrics.txt",
                f"{RESULTS}/qc/mosdepth/{{s}}.mosdepth.summary.txt",
                f"{RESULTS}/qc/mosdepth/{{s}}.mosdepth.region.dist.txt",
                f"{RESULTS}/qc/bcftools/{{s}}.{QC_CALLER}.targets.stats.txt",
            ],
            s=SAMPLES,
        ),
        tables=rules.multiqc_tables.output,
        config="config/multiqc_config.yaml",
    output:
        f"{REPORT}/multiqc_report.html",
    params:
        outdir=lambda w, output: os.path.dirname(output[0]),
        filelist=lambda w, output: os.path.join(os.path.dirname(output[0]), "multiqc_files.txt"),
    log:
        f"{LOGS}/report/multiqc.log",
    localrule: True
    conda:
        "../envs/multiqc.yaml"
    shell:
        """
        printf '%s\\n' {input.tools} {input.tables} > {params.filelist}
        multiqc --force --no-data-dir --config {input.config} \\
            --file-list {params.filelist} --outdir {params.outdir} \\
            --filename multiqc_report.html > {log} 2>&1
        """


# -----------------------------------------------------------------------------
# Stage 12 (on demand, not part of `all`): scatter-gather before/after.
# Needs a baseline run of GATK calling in one chunk on the same BAMs, under
# run name <run>_scatter1 (see README, "Optimization"). Request the figure as
# a target, e.g.: ./run.sh full results/full/report/scatter_comparison.png
# -----------------------------------------------------------------------------
SCATTER_BASELINE = f"{RUN}_scatter1"


rule scatter_comparison:
    input:
        # Benchmark files of both runs; listed so a missing baseline fails early.
        lambda w: sorted(glob.glob(f"benchmarks/{SCATTER_BASELINE}/haplotype_caller/*.tsv"))
        or [f"benchmarks/{SCATTER_BASELINE}/haplotype_caller/MISSING_run_the_baseline_first"],
    output:
        table=f"{REPORT}/scatter_comparison.tsv",
        figure=f"{REPORT}/scatter_comparison.png",
    params:
        baseline_dir=f"benchmarks/{SCATTER_BASELINE}",
        scattered_dir=BENCH,
        samples=SAMPLES,
    log:
        f"{LOGS}/report/scatter_comparison.log",
    localrule: True
    conda:
        "../envs/python.yaml"
    script:
        "../scripts/compare_scatter.py"
