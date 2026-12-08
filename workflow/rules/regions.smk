# =============================================================================
# Stage 1b: build the genomic regions every later stage works in.
#
#   scope.bed        contigs this run covers (chr20 for test, all for exome)
#   targets_scope.bed  capture targets in scope, unpadded (coverage QC)
#   calling.bed      capture targets in scope, padded on each side. Callers
#                    look here: reads extend past target edges, and variants
#                    just outside a target are often still well covered.
#   eval/<s>.bed     GIAB confident regions AND capture targets AND scope.
#                    Benchmarking counts calls only here, so a caller is never
#                    scored on regions the assay did not target or where the
#                    truth set is not confident.
#   summary.tsv      size of each region set, for the README and QC report.
# =============================================================================


rule scope_bed:
    input:
        fai=f"{FULL_REF}.fai",
    output:
        f"{RESULTS}/regions/scope.bed",
    params:
        contigs=" ".join(scope_contigs()),
    log:
        f"{LOGS}/regions/scope_bed.log",
    localrule: True
    conda:
        "../envs/download.yaml"
    shell:
        """
        (
        set -euo pipefail
        for c in {params.contigs}; do
            awk -v c="$c" 'BEGIN{{OFS="\\t"; found=0}} $1==c {{print $1, 0, $2; found=1}}
                           END{{if (!found) {{print "contig not in reference: " c | "cat 1>&2"; exit 1}}}}' {input.fai}
        done > {output}
        ) 2> {log}
        """


rule targets_scope:
    input:
        targets=TARGETS,
        scope=f"{RESULTS}/regions/scope.bed",
        fai=f"{FULL_REF}.fai",
    output:
        TARGETS_SCOPE,
    log:
        f"{LOGS}/regions/targets_scope.log",
    localrule: True
    conda:
        "../envs/download.yaml"
    shell:
        """
        (
        set -euo pipefail
        bedtools intersect -a {input.targets} -b {input.scope} \\
          | bedtools sort -faidx {input.fai} | bedtools merge > {output}
        test -s {output} || {{ echo "ERROR: no targets inside the scope"; exit 1; }}
        ) 2> {log}
        """


rule calling_regions:
    input:
        targets=TARGETS,
        scope=f"{RESULTS}/regions/scope.bed",
        fai=f"{FULL_REF}.fai",
    output:
        f"{RESULTS}/regions/calling.bed",
    params:
        pad=config["capture"]["padding"],
    log:
        f"{LOGS}/regions/calling_regions.log",
    localrule: True
    conda:
        "../envs/download.yaml"
    shell:
        """
        (
        set -euo pipefail
        bedtools intersect -a {input.targets} -b {input.scope} \\
          | bedtools slop -b {params.pad} -g {input.fai} \\
          | bedtools sort -faidx {input.fai} \\
          | bedtools merge > {output}
        test -s {output} || {{ echo "ERROR: no targets inside the scope"; exit 1; }}
        ) 2> {log}
        """


rule eval_regions:
    input:
        truth_bed=f"{RESOURCES}/truth/{{sample}}/truth.bed",
        targets=TARGETS,
        scope=f"{RESULTS}/regions/scope.bed",
        fai=f"{FULL_REF}.fai",
    output:
        f"{RESULTS}/regions/eval/{{sample}}.bed",
    log:
        f"{LOGS}/regions/eval_regions_{{sample}}.log",
    localrule: True
    conda:
        "../envs/download.yaml"
    shell:
        """
        (
        set -euo pipefail
        bedtools sort -faidx {input.fai} -i {input.truth_bed} \\
          | bedtools intersect -a - -b {input.targets} \\
          | bedtools intersect -a - -b {input.scope} \\
          | bedtools sort -faidx {input.fai} \\
          | bedtools merge > {output}
        test -s {output} || {{ echo "ERROR: empty evaluation region"; exit 1; }}
        ) 2> {log}
        """


rule region_summary:
    input:
        targets=TARGETS,
        scope=f"{RESULTS}/regions/scope.bed",
        targets_scope=TARGETS_SCOPE,
        calling=f"{RESULTS}/regions/calling.bed",
        truth=[f"{RESOURCES}/truth/{s}/truth.bed" for s in SAMPLES],
        evals=[f"{RESULTS}/regions/eval/{s}.bed" for s in SAMPLES],
    output:
        f"{RESULTS}/regions/summary.tsv",
    params:
        samples=SAMPLES,
    log:
        f"{LOGS}/regions/region_summary.log",
    localrule: True
    conda:
        "../envs/download.yaml"
    shell:
        """
        (
        set -euo pipefail
        size() {{ awk -v n="$1" 'BEGIN{{OFS="\\t"}} {{k++; bp+=$3-$2}} END{{print n, k+0, bp+0}}' "$2"; }}
        {{
        printf "region\\tn_intervals\\tbp\\n"
        size scope {input.scope}
        size capture_targets_all {input.targets}
        size capture_targets_in_scope {input.targets_scope}
        size calling_padded {input.calling}
        truth=({input.truth}); evals=({input.evals}); names=({params.samples})
        for i in "${{!names[@]}}"; do
            size "truth_confident_${{names[$i]}}" "${{truth[$i]}}"
            size "evaluation_${{names[$i]}}" "${{evals[$i]}}"
        done
        }} > {output}
        ) 2> {log}
        """
