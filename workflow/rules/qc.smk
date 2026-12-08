# =============================================================================
# Stage 2: read QC and trimming with fastp.
# Light trimming only: adapters (auto-detected from read overlap), bases below
# Q20 at either read end, and reads shorter than 50 bp after trimming.
# The JSON report feeds MultiQC and the QC package (Stage 9).
# =============================================================================


rule fastp:
    input:
        r1=lambda w: raw_fastq(w.sample, 1),
        r2=lambda w: raw_fastq(w.sample, 2),
    output:
        r1=temp(f"{RESULTS}/trimmed/{{sample}}_R1.fastq.gz"),
        r2=temp(f"{RESULTS}/trimmed/{{sample}}_R2.fastq.gz"),
        json=f"{RESULTS}/qc/fastp/{{sample}}.fastp.json",
        html=f"{RESULTS}/qc/fastp/{{sample}}.fastp.html",
    log:
        f"{LOGS}/fastp/{{sample}}.log",
    benchmark:
        f"{BENCH}/fastp/{{sample}}.tsv"
    conda:
        "../envs/fastp.yaml"
    threads: config["threads"]["fastp"]
    resources:
        mem_mb=4000,
        runtime=lambda w: 30 if is_test_run() else 120,
    shell:
        """
        fastp --in1 {input.r1} --in2 {input.r2} \\
              --out1 {output.r1} --out2 {output.r2} \\
              --detect_adapter_for_pe \\
              --cut_front --cut_tail --cut_mean_quality 20 \\
              --length_required 50 \\
              --thread {threads} \\
              --json {output.json} --html {output.html} \\
              --report_title "{wildcards.sample}" \\
              > {log} 2>&1
        """
