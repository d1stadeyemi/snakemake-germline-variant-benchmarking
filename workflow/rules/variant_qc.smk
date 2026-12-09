# =============================================================================
# Per-caller variant statistics (used from Stage 6 on, for every caller).
# bcftools stats on PASS calls: SNV/indel counts, Ti/Tv, and (with -s -)
# per-sample genotype counts for the het/hom-alt ratio.
# Ti/Tv (transitions A<->G, C<->T over transversions) is a quick sanity
# check: true exome SNVs give about 2.8 to 3.0, random errors about 0.5.
# =============================================================================


rule bcftools_stats:
    input:
        vcf=f"{RESULTS}/calls/{{caller}}/{{sample}}.vcf.gz",
        tbi=f"{RESULTS}/calls/{{caller}}/{{sample}}.vcf.gz.tbi",
    output:
        f"{RESULTS}/qc/bcftools/{{sample}}.{{caller}}.stats.txt",
    log:
        f"{LOGS}/bcftools_stats/{{sample}}.{{caller}}.log",
    conda:
        "../envs/bcftools.yaml"
    resources:
        mem_mb=2000,
        runtime=15,
    shell:
        "bcftools stats -f PASS -s - {input.vcf} > {output} 2> {log}"
