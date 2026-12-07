# =============================================================================
# Stage 1a: download and prepare everything the pipeline reads from outside.
#   reference genome (+ .fai, .dict), GIAB truth sets, capture targets,
#   GIAB stratifications, and the input reads.
# All downloads go through scripts/fetch.sh (retries, resume, atomic rename).
# =============================================================================


# ---- reference ---------------------------------------------------------------
rule download_reference:
    output:
        FULL_REF,
    params:
        url=config["reference"]["fasta_url"],
        fetch=FETCH,
    log:
        f"{LOGS_RES}/download_reference.log",
    benchmark:
        f"{BENCH_RES}/download_reference.tsv"
    conda:
        "../envs/download.yaml"
    resources:
        runtime=90,
        mem_mb=2000,
    shell:
        """
        (
        set -euo pipefail
        bash {params.fetch} {params.url} {output}.download
        # NCBI ships plain gzip; decompress so samtools/GATK can index it.
        if gzip -t {output}.download 2>/dev/null; then
            gzip -dc {output}.download > {output}.tmp
            rm {output}.download
        else
            mv {output}.download {output}.tmp
        fi
        mv {output}.tmp {output}
        grep -c '^>' {output} | sed 's/^/contigs: /'
        ) > {log} 2>&1
        """


rule faidx:
    input:
        f"{RESOURCES}/reference/{{ref}}/genome.fa",
    output:
        f"{RESOURCES}/reference/{{ref}}/genome.fa.fai",
    log:
        f"{LOGS_RES}/faidx_{{ref}}.log",
    conda:
        "../envs/download.yaml"
    resources:
        runtime=30,
    shell:
        "samtools faidx {input} > {log} 2>&1"


rule sequence_dict:
    input:
        f"{RESOURCES}/reference/{{ref}}/genome.fa",
    output:
        f"{RESOURCES}/reference/{{ref}}/genome.dict",
    log:
        f"{LOGS_RES}/sequence_dict_{{ref}}.log",
    conda:
        "../envs/download.yaml"
    resources:
        runtime=30,
    shell:
        "samtools dict --output {output} {input} > {log} 2>&1"


# Test runs align to the scope contigs only, so the aligner index builds in
# minutes instead of an hour.
rule subset_reference:
    input:
        fa=FULL_REF,
        fai=f"{FULL_REF}.fai",
    output:
        SUBSET_REF,
    params:
        contigs=" ".join(scope_contigs()),
    log:
        f"{LOGS_RES}/subset_reference.log",
    conda:
        "../envs/download.yaml"
    resources:
        runtime=30,
    shell:
        "samtools faidx {input.fa} {params.contigs} > {output} 2> {log}"


# ---- GIAB truth sets ---------------------------------------------------------
rule download_truth:
    output:
        vcf=f"{RESOURCES}/truth/{{sample}}/truth.vcf.gz",
        tbi=f"{RESOURCES}/truth/{{sample}}/truth.vcf.gz.tbi",
        bed=f"{RESOURCES}/truth/{{sample}}/truth.bed",
    params:
        vcf_url=lambda w: samples.loc[w.sample, "truth_vcf"],
        bed_url=lambda w: samples.loc[w.sample, "truth_bed"],
        fetch=FETCH,
    log:
        f"{LOGS_RES}/download_truth_{{sample}}.log",
    benchmark:
        f"{BENCH_RES}/download_truth_{{sample}}.tsv"
    conda:
        "../envs/download.yaml"
    resources:
        runtime=30,
    shell:
        """
        (
        set -euo pipefail
        bash {params.fetch} {params.vcf_url} {output.vcf}
        bash {params.fetch} {params.vcf_url}.tbi {output.tbi}
        bash {params.fetch} {params.bed_url} {output.bed}
        # Sanity checks: the VCF index is readable and the BED is not empty.
        echo "truth VCF contigs: $(tabix -l {output.vcf} | tr '\\n' ' ')"
        echo "truth VCF records: $(zcat {output.vcf} | grep -vc '^#')"
        echo "truth BED bp: $(awk '{{s+=$3-$2}} END{{print s}}' {output.bed})"
        test -s {output.bed}
        ) > {log} 2>&1
        """


# ---- exome capture targets ---------------------------------------------------
rule download_targets:
    input:
        fai=f"{FULL_REF}.fai",
    output:
        TARGETS,
    params:
        url=config["capture"]["url"],
        fetch=FETCH,
    log:
        f"{LOGS_RES}/download_targets.log",
    conda:
        "../envs/download.yaml"
    resources:
        runtime=30,
    shell:
        """
        (
        set -euo pipefail
        bash {params.fetch} {params.url} {output}.raw
        # Drop header lines, keep the first three columns.
        grep -vE '^(track|browser|#)' {output}.raw | cut -f1-3 > {output}.body
        # Every target contig must exist in the reference, otherwise the
        # BED and the reference use different naming (e.g. 1 vs chr1).
        unknown=$(cut -f1 {output}.body | sort -u | grep -vxF -f <(cut -f1 {input.fai}) || true)
        if [ -n "$unknown" ]; then
            echo "ERROR: target contigs not in reference: $unknown"; exit 1
        fi
        bedtools sort -faidx {input.fai} -i {output}.body | bedtools merge > {output}
        rm {output}.raw {output}.body
        echo "targets: $(wc -l < {output}) intervals, $(awk '{{s+=$3-$2}} END{{print s}}' {output}) bp"
        ) > {log} 2>&1
        """


# ---- GIAB stratifications ----------------------------------------------------
rule download_stratifications:
    output:
        index=f"{STRAT_DIR}/index.tsv",
        beds=expand(
            f"{STRAT_DIR}/{{name}}.bed.gz", name=config["stratifications"]["include"]
        ),
    params:
        base_url=config["stratifications"]["base_url"],
        index=config["stratifications"]["index"],
        include=config["stratifications"]["include"],
        fetch=FETCH,
    log:
        f"{LOGS_RES}/download_stratifications.log",
    benchmark:
        f"{BENCH_RES}/download_stratifications.tsv"
    conda:
        "../envs/download.yaml"
    resources:
        runtime=60,
    script:
        "../scripts/fetch_stratifications.py"


# hap.py strata table (name <tab> path relative to this file). Kept as its own
# rule so adding or removing a stratum in the config always updates it.
rule strata_table:
    input:
        expand(f"{STRAT_DIR}/{{name}}.bed.gz", name=config["stratifications"]["include"]),
    output:
        STRAT_TSV,
    params:
        names=" ".join(config["stratifications"]["include"]),
    log:
        f"{LOGS_RES}/strata_table.log",
    localrule: True
    conda:
        "../envs/download.yaml"
    shell:
        """
        printf '%s\\t%s.bed.gz\\n' $(for n in {params.names}; do echo "$n $n"; done) > {output}
        echo "$(wc -l < {output}) strata written to {output}" > {log}
        """


# ---- input reads -------------------------------------------------------------
rule download_fastq:
    output:
        f"{FULL_READS_DIR}/{{sample}}_R{{read}}.fastq.gz",
    params:
        url=lambda w: samples.loc[w.sample, f"fastq_{w.read}"],
        fetch=FETCH,
    log:
        f"{LOGS_RES}/download_fastq_{{sample}}_R{{read}}.log",
    benchmark:
        f"{BENCH_RES}/download_fastq_{{sample}}_R{{read}}.tsv"
    conda:
        "../envs/download.yaml"
    resources:
        runtime=240,
        mem_mb=1000,
    shell:
        """
        (
        set -euo pipefail
        bash {params.fetch} {params.url} {output}.dl
        gzip -t {output}.dl   # catches truncated downloads
        mv {output}.dl {output}
        ) > {log} 2>&1
        """


# Test reads: pull only the scope contigs from each sample's indexed BAM over
# HTTPS (htslib reads just the needed blocks), then turn the read pairs back
# into FASTQ. Duplicates stay in, so duplicate marking has work to do later.
rule make_test_fastq:
    output:
        r1=f"{TEST_READS_DIR}/{{sample}}_R1.fastq.gz",
        r2=f"{TEST_READS_DIR}/{{sample}}_R2.fastq.gz",
    params:
        bam=lambda w: (
            samples.loc[w.sample, "source_bam"]
            if is_url(samples.loc[w.sample, "source_bam"])
            else os.path.abspath(samples.loc[w.sample, "source_bam"])
        ),
        regions=" ".join(scope_contigs()),
        subsample=(
            ""
            if config["test_reads"]["fraction"] >= 1
            else f"--subsample {config['test_reads']['fraction']} --subsample-seed 42"
        ),
    log:
        f"{LOGS_RES}/make_test_fastq_{{sample}}.log",
    benchmark:
        f"{BENCH_RES}/make_test_fastq_{{sample}}.tsv"
    conda:
        "../envs/download.yaml"
    threads: 2
    resources:
        runtime=60,
        mem_mb=4000,
    shell:
        """
        (
        set -euo pipefail
        tmp=$(mktemp -d)
        trap 'rm -rf "$tmp"' EXIT
        out_r1=$(realpath -m {output.r1}); out_r2=$(realpath -m {output.r2})
        # Run inside $tmp because htslib caches the remote .bai in the cwd.
        # -F 0x900 drops secondary and supplementary alignments, so each read
        # appears once. Pairs with a mate outside the region are discarded.
        cd "$tmp"
        samtools view -u -F 0x900 {params.subsample} {params.bam} {params.regions} \\
          | samtools collate -u -O - "$tmp/collate" \\
          | samtools fastq -n -1 "$out_r1" -2 "$out_r2" -0 /dev/null -s /dev/null -
        echo "read pairs: $(( $(zcat "$out_r1" | wc -l) / 4 ))"
        ) > {log} 2>&1
        """
