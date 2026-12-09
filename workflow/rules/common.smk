# =============================================================================
# Shared setup: config and sample sheet validation, paths, helper functions.
# No rules live here.
# =============================================================================
import glob
import os
import shlex

import pandas as pd
import yaml
from snakemake.utils import validate

# ---- config ------------------------------------------------------------------
validate(config, schema="../schemas/config.schema.yaml")
CONFIG_YAML = yaml.safe_dump(config, sort_keys=True)

RUN = config["run_name"]
RESULTS = f"results/{RUN}"
LOGS = f"logs/{RUN}"
BENCH = f"benchmarks/{RUN}"

# Downloaded references are shared by all runs, so they log separately.
RESOURCES = "resources"
LOGS_RES = "logs/resources"
BENCH_RES = "benchmarks/resources"

FETCH = f"{workflow.basedir}/scripts/fetch.sh"  # curl with retries and resume

# ---- sample sheet ------------------------------------------------------------
samples = (
    pd.read_csv(config["samples"], sep="\t", dtype=str, comment="#")
    .fillna("")
    .set_index("sample_id", drop=False)
)
validate(samples, schema="../schemas/samples.schema.yaml")

if samples.index.duplicated().any():
    dups = samples.index[samples.index.duplicated()].tolist()
    raise WorkflowError(f"Duplicate sample_id(s) in {config['samples']}: {dups}")

# Parents named in the sheet must themselves be samples in the sheet.
for col in ("paternal_id", "maternal_id"):
    missing = set(samples[col]) - set(samples.index) - {"0"}
    if missing:
        raise WorkflowError(f"{col} refers to unknown sample(s): {sorted(missing)}")

SAMPLES = samples.index.tolist()


wildcard_constraints:
    sample="|".join(SAMPLES),
    child="|".join(SAMPLES),
    read="1|2",
    caller="gatk|deepvariant|bcftools",


# Variant calling is scattered over chunks of the calling regions.
scattergather:
    calling=config["gatk"]["scatter_count"],


# ---- scope -------------------------------------------------------------------
def is_test_run():
    """True when the run is restricted to a few contigs (development mode)."""
    return config["scope"]["mode"] == "chr20"


def scope_contigs():
    """Contigs that variant calling and benchmarking are restricted to."""
    return config["scope"]["contigs"]


def is_url(path):
    return path.startswith(("http://", "https://", "ftp://", "file://"))


# ---- reference paths ---------------------------------------------------------
# FULL_REF is the whole GRCh38 analysis set. It is always downloaded, because
# benchmarking and region building need every contig.
# ANALYSIS_REF is what reads are aligned to: the full genome for exome runs,
# or only the scope contigs for test runs (so the aligner index builds fast).
REF_NAME = config["reference"]["name"]
FULL_REF = f"{RESOURCES}/reference/{REF_NAME}/genome.fa"
SUBSET_REF = f"{RESOURCES}/reference/{REF_NAME}_{'_'.join(scope_contigs())}/genome.fa"
ANALYSIS_REF = SUBSET_REF if is_test_run() else FULL_REF


def ref_files(fasta):
    """A FASTA with its samtools index and sequence dictionary."""
    return [fasta, f"{fasta}.fai", fasta.removesuffix(".fa") + ".dict"]


# ---- aligner index -----------------------------------------------------------
ALIGNER = config["aligner"]
INDEX_EXT = {
    "bwa-mem2": [".0123", ".amb", ".ann", ".bwt.2bit.64", ".pac"],
    "bwa": [".amb", ".ann", ".bwt", ".pac", ".sa"],
}


def aligner_prefix(fasta):
    """Index prefix for the configured aligner, e.g. .../bwa-mem2/genome.fa"""
    d, name = os.path.split(fasta)
    return f"{d}/{ALIGNER}/{name}"


def aligner_index(fasta):
    return [aligner_prefix(fasta) + ext for ext in INDEX_EXT[ALIGNER]]


# ---- other resource paths ----------------------------------------------------
TARGETS = f"{RESOURCES}/targets/{config['capture']['name']}.bed"
STRAT_DIR = f"{RESOURCES}/stratifications/{config['stratifications']['version']}"
STRAT_TSV = f"{STRAT_DIR}/selected.tsv"
# Extra stratum: chromosomes DeepVariant's model never trained on (Stage 8).
HOLDOUT_STRATUM = "deepvariant_training_holdout"
STRAT_NAMES = config["stratifications"]["include"] + [HOLDOUT_STRATUM]
STRAT_BEDS = [f"{STRAT_DIR}/{n}.bed.gz" for n in STRAT_NAMES]
TARGETS_SCOPE = f"{RESULTS}/regions/targets_scope.bed"  # unpadded, in scope


def truth_files(sample):
    d = f"{RESOURCES}/truth/{sample}"
    return [f"{d}/truth.vcf.gz", f"{d}/truth.vcf.gz.tbi", f"{d}/truth.bed"]


# ---- reads -------------------------------------------------------------------
# Test runs use small FASTQs cut from the scope contigs of each sample's
# aligned BAM. Full runs use the raw FASTQs (downloaded if given as URLs).
_frac = config["test_reads"]["fraction"]
TEST_READS_DIR = f"{RESOURCES}/reads/test_{'_'.join(scope_contigs())}_f{_frac}"
FULL_READS_DIR = f"{RESOURCES}/reads/full"


def raw_fastq(sample, read):
    """Path of the input FASTQ (read 1 or 2) that the pipeline starts from."""
    if is_test_run():
        return f"{TEST_READS_DIR}/{sample}_R{read}.fastq.gz"
    src = samples.loc[sample, f"fastq_{read}"]
    return f"{FULL_READS_DIR}/{sample}_R{read}.fastq.gz" if is_url(src) else src


# ---- variant calling ---------------------------------------------------------
IMPLEMENTED_CALLERS = ["gatk", "deepvariant"]  # grows as stages add callers
CALLERS = [c for c in config["callers"] if c in IMPLEMENTED_CALLERS]


def gatk_filter_args():
    """VariantFiltration arguments built from config["gatk"]["hard_filters"].

    Each threshold applies only to its variant type (vc.isSNP / vc.isIndel), so
    one pass filters both. Filter names look like SNP_QD or INDEL_FS.
    """
    args = []
    for vtype, test in (("snp", "vc.isSNP()"), ("indel", "vc.isIndel()")):
        for name, expr in config["gatk"]["hard_filters"][vtype].items():
            args += [
                "--filter-name", f"{vtype.upper()}_{name}",
                "--filter-expression", f"{test} && {expr}",
            ]
    return " ".join(shlex.quote(a) for a in args)


# ---- QC package (Stage 9) ----------------------------------------------------
QC_CALLER = config["qc"]["primary_caller"]
if QC_CALLER not in CALLERS:
    raise WorkflowError(f"qc.primary_caller '{QC_CALLER}' is not among the callers run: {CALLERS}")
QC_PACKAGE_SRC = sorted(glob.glob("src/germlineqc/*.py"))


# ---- family structure --------------------------------------------------------
def trios():
    """List of (child, father, mother) tuples where both parents are present."""
    out = []
    for s, row in samples.iterrows():
        if row.paternal_id != "0" and row.maternal_id != "0":
            out.append((s, row.paternal_id, row.maternal_id))
    return out


# child -> (child, father, mother). The Mendelian check needs GATK gVCFs.
TRIOS = {t[0]: t for t in trios()}
MENDELIAN_CHILDREN = list(TRIOS) if "gatk" in CALLERS else []


def pedigree_lines(child):
    """PED lines (family, id, father, mother, sex 1=male 2=female, phenotype 0)."""
    sexcode = {"male": "1", "female": "2"}
    lines = []
    for s in TRIOS[child]:
        row = samples.loc[s]
        lines.append(
            "\t".join([row.family_id, s, row.paternal_id, row.maternal_id, sexcode[row.sex], "0"])
            + "\n"
        )
    return lines


# ---- stage targets -----------------------------------------------------------
def run_info_outputs():
    """Stage 0 targets."""
    return [
        f"{RESULTS}/run_info/samples.validated.tsv",
        f"{RESULTS}/run_info/config.resolved.yaml",
    ]


def resources_outputs():
    """Stage 1 targets: references, truth sets, targets, strata, reads, regions."""
    out = ref_files(FULL_REF) + ref_files(ANALYSIS_REF)
    out += [TARGETS, STRAT_TSV]
    for s in SAMPLES:
        out += truth_files(s)
        out += [raw_fastq(s, 1), raw_fastq(s, 2)]
        out.append(f"{RESULTS}/regions/eval/{s}.bed")
    out += [f"{RESULTS}/regions/calling.bed", f"{RESULTS}/regions/summary.tsv"]
    return list(dict.fromkeys(out))  # drop duplicates, keep order


def reads_qc_outputs():
    """Stage 2 targets: fastp reports."""
    return expand(f"{RESULTS}/qc/fastp/{{s}}.fastp.json", s=SAMPLES)


def bam_outputs():
    """Stages 3-4 targets: analysis-ready, duplicate-marked BAMs."""
    return expand(f"{RESULTS}/bam/{{s}}.bam{{ext}}", s=SAMPLES, ext=["", ".bai"])


def alignment_qc_outputs():
    """Stage 5 targets: coverage and alignment metrics."""
    q = f"{RESULTS}/qc"
    return expand(
        [
            f"{q}/mosdepth/{{s}}.mosdepth.summary.txt",
            f"{q}/mosdepth/{{s}}.thresholds.bed.gz",
            f"{q}/samtools/{{s}}.flagstat.txt",
            f"{q}/samtools/{{s}}.stats.txt",
            f"{q}/picard/{{s}}.dup_metrics.txt",
            f"{q}/picard/{{s}}.hs_metrics.txt",
        ],
        s=SAMPLES,
    )


def calls_outputs():
    """Stage 6+ targets: filtered VCFs and their bcftools stats, per caller."""
    return expand(
        [
            f"{RESULTS}/calls/{{c}}/{{s}}.vcf.gz",
            f"{RESULTS}/qc/bcftools/{{s}}.{{c}}.stats.txt",
        ],
        c=CALLERS,
        s=SAMPLES,
    )


def benchmark_outputs():
    """Stage 8 targets: hap.py results and the combined tables."""
    return [
        f"{RESULTS}/benchmark/benchmark_summary.tsv",
        f"{RESULTS}/benchmark/benchmark_strata.tsv",
    ]


def sample_qc_outputs():
    """Stage 9 targets: per-sample QC table with PASS/WARN/FAIL flags."""
    return [f"{RESULTS}/qc/sample_qc.tsv", f"{RESULTS}/qc/sample_qc_long.tsv"]


def run_qc_outputs():
    """Stage 10 targets: run-level QC tables (and the trio Mendelian check)."""
    q = f"{RESULTS}/qc"
    return [f"{q}/run_qc_summary.tsv", f"{q}/run_qc_metrics.tsv", f"{q}/run_qc_outliers.tsv"]


def report_outputs():
    """Stage 11 targets: figures, performance table and MultiQC report."""
    r = f"{RESULTS}/report"
    figs = ["benchmark_overview", "benchmark_strata", "qc_dashboard", "run_qc_zscores", "performance"]
    return [f"{r}/figures/{f}.png" for f in figs] + [f"{r}/performance.tsv", f"{r}/multiqc_report.html"]
