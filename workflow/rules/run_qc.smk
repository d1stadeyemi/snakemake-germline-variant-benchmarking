# =============================================================================
# Stage 10: run-level QC.
#
# Trio Mendelian check (for every child whose parents are in the sheet):
#   trio_pedigree       PED file from the sample sheet
#   trio_joint_call     joint-genotype the trio from the per-sample GATK gVCFs
#                       (Stage 6), then apply the same hard filters
#   trio_eval_regions   regions confident in all three truth sets AND
#                       targeted AND in scope
#   mendelian           bcftools +mendelian2 on PASS biallelic sites there
#
# run_qc (germlineqc run): summary statistics per metric across samples,
# robust (median/MAD) outlier detection, run-level checks and run status.
# =============================================================================


rule trio_pedigree:
    output:
        f"{RESULTS}/qc/trio/{{child}}.ped",
    params:
        text=lambda w: "".join(pedigree_lines(w.child)),
    log:
        f"{LOGS}/trio/{{child}}.pedigree.log",
    localrule: True
    conda:
        "../envs/download.yaml"
    shell:
        "printf '%s' {params.text:q} > {output} && wc -l < {output} > {log}"


rule trio_joint_call:
    input:
        gvcfs=lambda w: [f"{RESULTS}/calls/gatk/{s}.g.vcf.gz" for s in TRIOS[w.child]],
        tbis=lambda w: [f"{RESULTS}/calls/gatk/{s}.g.vcf.gz.tbi" for s in TRIOS[w.child]],
        ref=ref_files(ANALYSIS_REF),
        intervals=f"{RESULTS}/regions/calling.bed",
    output:
        vcf=f"{RESULTS}/calls/gatk_trio/{{child}}.vcf.gz",
        tbi=f"{RESULTS}/calls/gatk_trio/{{child}}.vcf.gz.tbi",
    params:
        variants=lambda w, input: " ".join(f"-V {g}" for g in input.gvcfs),
        filters=gatk_filter_args(),
        tmp=lambda w: f"{RESULTS}/calls/gatk_trio/tmp_{w.child}",
    log:
        f"{LOGS}/trio/{{child}}.joint_call.log",
    benchmark:
        f"{BENCH}/trio/{{child}}.joint_call.tsv"
    conda:
        "../envs/gatk.yaml"
    resources:
        mem_mb=lambda w: 6000 if is_test_run() else 16000,
        runtime=lambda w: 30 if is_test_run() else 240,
    shell:
        """
        (
        set -euo pipefail
        mkdir -p {params.tmp}
        gatk --java-options "-Xmx4g" CombineGVCFs -R {input.ref[0]} {params.variants} \\
            -L {input.intervals} -O {params.tmp}/combined.g.vcf.gz
        gatk --java-options "-Xmx4g" GenotypeGVCFs -R {input.ref[0]} \\
            -V {params.tmp}/combined.g.vcf.gz -L {input.intervals} -O {params.tmp}/raw.vcf.gz
        gatk --java-options "-Xmx3g" VariantFiltration -R {input.ref[0]} \\
            -V {params.tmp}/raw.vcf.gz -O {output.vcf} {params.filters}
        rm -rf {params.tmp}
        ) > {log} 2>&1
        """


rule trio_eval_regions:
    input:
        beds=lambda w: [f"{RESULTS}/regions/eval/{s}.bed" for s in TRIOS[w.child]],
    output:
        f"{RESULTS}/qc/trio/{{child}}.eval.bed",
    log:
        f"{LOGS}/trio/{{child}}.eval_regions.log",
    localrule: True
    conda:
        "../envs/download.yaml"
    shell:
        """
        (
        set -euo pipefail
        bedtools intersect -a {input.beds[0]} -b {input.beds[1]} \\
          | bedtools intersect -a - -b {input.beds[2]} > {output}
        echo "trio evaluation region: $(awk '{{s+=$3-$2}} END{{print s}}' {output}) bp"
        ) > {log} 2>&1
        """


rule mendelian:
    input:
        vcf=f"{RESULTS}/calls/gatk_trio/{{child}}.vcf.gz",
        tbi=f"{RESULTS}/calls/gatk_trio/{{child}}.vcf.gz.tbi",
        ped=f"{RESULTS}/qc/trio/{{child}}.ped",
        regions=f"{RESULTS}/qc/trio/{{child}}.eval.bed",
    output:
        f"{RESULTS}/qc/trio/{{child}}.mendelian.txt",
    log:
        f"{LOGS}/trio/{{child}}.mendelian.log",
    localrule: True
    conda:
        "../envs/bcftools.yaml"
    shell:
        # PASS, biallelic sites inside the trio's evaluation regions only.
        """
        bcftools view -T {input.regions} -f PASS -m2 -M2 -Ou {input.vcf} \\
          | bcftools +mendelian2 - -P {input.ped} -m c > {output} 2> {log}
        """


rule run_qc:
    input:
        long=f"{RESULTS}/qc/sample_qc_long.tsv",
        mendelian=[f"{RESULTS}/qc/trio/{c}.mendelian.txt" for c in MENDELIAN_CHILDREN],
        thresholds=config["qc_thresholds"],
        package=QC_PACKAGE_SRC,
    output:
        summary=f"{RESULTS}/qc/run_qc_summary.tsv",
        metrics=f"{RESULTS}/qc/run_qc_metrics.tsv",
        outliers=f"{RESULTS}/qc/run_qc_outliers.tsv",
    params:
        prefix=lambda w, output: output.summary.removesuffix("_summary.tsv"),
        mendelian=lambda w, input: (
            f"--mendelian {' '.join(input.mendelian)}" if input.mendelian else ""
        ),
        z=config["qc"]["outlier_z"],
        mad_floor=config["qc"]["outlier_mad_floor"],
    log:
        f"{LOGS}/run_qc.log",
    localrule: True
    conda:
        "../envs/python.yaml"
    shell:
        """
        PYTHONPATH=src python -m germlineqc run --long {input.long} \\
            --thresholds {input.thresholds} {params.mendelian} \\
            --z {params.z} --mad-floor {params.mad_floor} \\
            --out-prefix {params.prefix} > {log} 2>&1
        """
