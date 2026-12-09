# =============================================================================
# Stage 8: benchmarking against GIAB truth sets with hap.py.
#
# hap.py (GA4GH benchmarking reference implementation, Krusche et al. 2019)
# compares each caller's PASS calls with the sample's GIAB v4.2.1 truth set,
# inside that sample's evaluation regions (truth-confident AND targeted AND in
# scope). The vcfeval engine matches variants as haplotypes, so the same
# variant written differently in two files (e.g. an indel shifted along a
# repeat) still counts as a match.
#
#   TP  true positive   truth variant found with the right genotype
#   FN  false negative  truth variant missed
#   FP  false positive  call not in the truth set (fp_gt: right site,
#                       wrong genotype)
#   recall = TP / (TP + FN)     precision = TP / (TP + FP)
#   F1 = harmonic mean of recall and precision
#
# Results are also split by GIAB stratification (Stage 1) and by a
# "DeepVariant training holdout" stratum (chromosomes the model never saw).
# =============================================================================


rule rtg_sdf:
    input:
        fa=FULL_REF,
        fai=f"{FULL_REF}.fai",
    output:
        directory(f"{RESOURCES}/reference/{REF_NAME}/genome.sdf"),
    log:
        f"{LOGS_RES}/rtg_sdf.log",
    benchmark:
        f"{BENCH_RES}/rtg_sdf.tsv"
    conda:
        "../envs/rtg.yaml"
    resources:
        mem_mb=8000,
        runtime=60,
    shell:
        # vcfeval needs the reference in RTG's SDF format; build it once here
        # instead of letting hap.py convert it again for every comparison.
        "rtg RTG_MEM=6G format -o {output} {input.fa} > {log} 2>&1"


rule holdout_stratum:
    input:
        fai=f"{FULL_REF}.fai",
    output:
        f"{STRAT_DIR}/{HOLDOUT_STRATUM}.bed.gz",
    params:
        contigs=" ".join(config["benchmark"]["deepvariant_holdout_contigs"]),
    log:
        f"{LOGS_RES}/holdout_stratum.log",
    localrule: True
    conda:
        "../envs/download.yaml"
    shell:
        """
        (
        for c in {params.contigs}; do
            awk -v c="$c" 'BEGIN{{OFS="\\t"}} $1==c {{print $1, 0, $2}}' {input.fai}
        done | bgzip > {output}
        ) 2> {log}
        """


rule happy:
    input:
        truth=lambda w: truth_files(w.sample)[:2],
        query=f"{RESULTS}/calls/{{caller}}/{{sample}}.vcf.gz",
        query_tbi=f"{RESULTS}/calls/{{caller}}/{{sample}}.vcf.gz.tbi",
        regions=f"{RESULTS}/regions/eval/{{sample}}.bed",
        ref=[FULL_REF, f"{FULL_REF}.fai"],
        sdf=f"{RESOURCES}/reference/{REF_NAME}/genome.sdf",
        strata=STRAT_TSV,
        strata_beds=STRAT_BEDS,
    output:
        summary=f"{RESULTS}/benchmark/happy/{{sample}}.{{caller}}.summary.csv",
        extended=f"{RESULTS}/benchmark/happy/{{sample}}.{{caller}}.extended.csv",
    params:
        prefix=lambda w, output: output.summary.removesuffix(".summary.csv"),
        # RTG (vcfeval) otherwise sizes its Java heap from the node's total RAM
        # and is killed by SLURM; cap it below the job's memory limit.
        rtg_mem=lambda w, resources: f"{int(resources.mem_mb * 0.7)}m",
    log:
        f"{LOGS}/happy/{{sample}}.{{caller}}.log",
    benchmark:
        f"{BENCH}/happy/{{sample}}.{{caller}}.tsv"
    container:
        config["containers"]["happy"]
    threads: 4
    resources:
        mem_mb=lambda w, attempt: (8000 if is_test_run() else 16000) * attempt,
        runtime=lambda w: 30 if is_test_run() else 120,
    shell:
        # -f: count only inside the evaluation regions; -T: also cut both VCFs
        # down to those regions before matching, so vcfeval never loads the
        # genome-wide truth set (much less memory and time, same result).
        """
        export RTG_MEM={params.rtg_mem}
        /opt/hap.py/bin/hap.py {input.truth[0]} {input.query} \\
            -f {input.regions} -T {input.regions} -r {input.ref[0]} -o {params.prefix} \\
            --engine=vcfeval --engine-vcfeval-template {input.sdf} \\
            --pass-only --stratification {input.strata} \\
            --threads {threads} > {log} 2>&1
        """


rule benchmark_summary:
    input:
        summaries=expand(
            f"{RESULTS}/benchmark/happy/{{s}}.{{c}}.summary.csv", s=SAMPLES, c=CALLERS
        ),
        extended=expand(
            f"{RESULTS}/benchmark/happy/{{s}}.{{c}}.extended.csv", s=SAMPLES, c=CALLERS
        ),
    output:
        summary=f"{RESULTS}/benchmark/benchmark_summary.tsv",
        strata=f"{RESULTS}/benchmark/benchmark_strata.tsv",
    params:
        run=RUN,
        samples=SAMPLES,
        callers=CALLERS,
        scope_contigs=scope_contigs(),
        holdout_samples=config["benchmark"]["deepvariant_holdout_samples"],
        holdout_contigs=config["benchmark"]["deepvariant_holdout_contigs"],
        holdout_stratum=HOLDOUT_STRATUM,
    log:
        f"{LOGS}/benchmark_summary.log",
    localrule: True
    conda:
        "../envs/python.yaml"
    script:
        "../scripts/benchmark_summary.py"
