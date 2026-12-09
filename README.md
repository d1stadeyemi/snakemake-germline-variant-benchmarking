# Reproducible germline variant calling with truth-set benchmarking and sample/run-level QC (GIAB)

A Snakemake pipeline that goes from raw exome reads to germline variant calls (SNVs and small indels), benchmarks the calls against Genome in a Bottle (GIAB) truth sets, and computes sample-level and run-level QC metrics, the way a clinical assay pipeline is validated.

**Status:** under construction, built stage by stage. Stages 0 to 9 (setup, reference data, read QC, alignment, duplicate marking, alignment QC, variant calling with GATK and DeepVariant, benchmarking against GIAB, sample-level QC) are in place.

## Reproduce it

The whole analysis runs from one command. Software is installed automatically (Snakemake into a private environment, each tool into its own per-rule conda environment, DeepVariant and hap.py as Apptainer containers), and all data are downloaded from public sources, so nothing needs to be prepared by hand.

**Requirements:** Linux with `bash` and `curl`, internet access, and Apptainer (or Singularity) for the two containerised tools. Conda is optional: if none is found, `run.sh` installs Miniforge inside the repository. For the full run, a SLURM cluster whose compute nodes can reach the internet.

1. Clone the repository.

   ```
   git clone https://github.com/d1stadeyemi/snakemake-germline-variant-benchmarking.git
   cd snakemake-germline-variant-benchmarking
   ```

2. Enter your cluster details (account, partition, QOS). They go in `hpc.env`, which is git-ignored, so they stay on your machine.

   ```
   cp hpc.env.example hpc.env
   nano hpc.env
   ```

3. Submit.

   ```
   ./run.sh full --submit
   ```

   This submits one small SLURM "head" job that runs Snakemake, which in turn submits every pipeline step as its own job. Progress goes to `logs/head-full-<jobid>.out`.

To check the setup first, the test configuration runs the same workflow on chromosome 20 only and finishes in minutes. It can run on any Linux machine without SLURM:

```
./run.sh test                # on this machine
./run.sh test --submit       # or on the cluster
```

Extra arguments pass straight to Snakemake, for example `./run.sh test -n` to list the planned jobs without running them. A stopped run resumes where it left off.

## Data

| Item | Source | Licence |
|---|---|---|
| Exome reads, HG001 to HG004 | Google Brain Genomics dataset (Baid et al. 2020): NovaSeq, IDT xGen exome capture, 2 x 151 bp, 100x | CC0 |
| Test reads (chr20) | The chr20 read pairs of the same samples, extracted from the dataset's aligned GRCh38 BAMs | CC0 |
| Truth sets | GIAB v4.2.1 small-variant benchmarks, GRCh38, chr1 to 22 | Public (NIST) |
| Reference | GRCh38 no-ALT analysis set (NCBI) | Public |
| Capture targets | IDT xGen exome targets on GRCh38, from the DeepVariant exome case study | Public |
| Stratifications | GIAB genome stratifications v3.6, GRCh38 | Public (NIST) |

Exact URLs are in `config/samples.tsv` and `config/config.yaml`.

**Why the test reads come from BAMs.** Downloading full FASTQs (about 5 GB per sample) only to keep chromosome 20 would make the test run slow. Instead, the pipeline reads just the chr20 part of each sample's indexed BAM over HTTPS and converts the read pairs back to FASTQ. The test run then goes through every step from FASTQ onwards. Pairs whose mate maps to another chromosome are left out, so test coverage is slightly lower than in the full data.

## Regions

The pipeline works in three nested sets of regions, built in Stage 1 (`results/<run>/regions/`):

- **Calling regions:** exome capture targets, padded by 100 bp on each side. Variant callers only look here.
- **Evaluation regions (per sample):** capture targets that also fall inside GIAB's confident regions for that sample. Precision and recall are counted only here, so a caller is never scored where the assay did not capture reads or where the truth set itself is uncertain.
- **Stratifications:** GIAB BED files for difficult contexts (low mappability, segmental duplications, tandem repeats and homopolymers, extreme GC) and for coding sequence, used to report accuracy per context.

`regions/summary.tsv` lists the size of each set.

## Pipeline steps so far

| Stage | Step | Tool | Main outputs |
|---|---|---|---|
| 1 | Reference, truth sets, targets, stratifications, input reads | curl, samtools, bedtools | `resources/`, `results/<run>/regions/` |
| 2 | Read QC and light trimming (adapters, Q20 ends, reads under 50 bp) | fastp 1.4.0 | `qc/fastp/` |
| 3 | Alignment and sorting | BWA-MEM2 2.3 (or BWA-MEM 0.7.19), samtools 1.25 | streamed into Stage 4 |
| 4 | Duplicate marking | Picard 3.5.0 MarkDuplicates | `bam/<sample>.bam` |
| 5 | Coverage and alignment QC | mosdepth 0.3.14, samtools, Picard CollectHsMetrics | `qc/mosdepth/`, `qc/samtools/`, `qc/picard/` |
| 6 | Variant calling (caller 1), scatter-gather over target chunks, hard filters | GATK 4.6.2.0 HaplotypeCaller, GenotypeGVCFs, VariantFiltration; bcftools 1.25 stats | `calls/gatk/<sample>.vcf.gz`, `qc/bcftools/` |
| 7 | Variant calling (caller 2), deep-learning caller, WES model | DeepVariant 1.10.0 (Apptainer) | `calls/deepvariant/<sample>.vcf.gz` |
| 8 | Benchmarking against GIAB v4.2.1, overall and per stratum | hap.py 0.3.12 with the vcfeval engine (Apptainer); RTG Tools 3.13 | `benchmark/benchmark_summary.tsv`, `benchmark/benchmark_strata.tsv` |
| 9 | Sample-level QC with PASS/WARN/FAIL flags | `germlineqc` (this repository, `src/germlineqc`) | `qc/sample_qc.tsv`, `qc/sample_qc_long.tsv` |

**Scatter-gather.** The padded target regions are split into chunks of similar total length (whole intervals only, so no variant can sit on a chunk boundary). Each sample is called chunk by chunk as separate jobs, and the chunks are joined in reference order. The number of chunks is `gatk: scatter_count` in the config, or `--set-scatter calling=N` on the command line.

**Filtering.** GATK's machine-learning filter (VQSR) needs dozens of exomes, so with four samples the pipeline applies GATK's recommended hard filters instead, with separate thresholds for SNVs and indels (listed in the config). Calls that fail are kept and labelled in the FILTER column; benchmarking uses PASS calls only.

**DeepVariant and its training data.** DeepVariant classifies each candidate site with a neural network trained on GIAB samples, so a fair comparison has to avoid scoring it on data it learned from. According to the DeepVariant documentation, the v1.10 exome model was trained on exomes of HG001, HG002 and HG004 to HG007; HG003 was excluded from training, and chromosomes 20 to 22 have always been excluded. Results on chr20 (the test configuration) are therefore held out for every sample, and HG003 is held out genome-wide. For HG001, HG002 and HG004, whole-exome DeepVariant results outside chr20 to 22 may be optimistic, and the results section reports held-out regions separately for that reason.

**Benchmarking.** hap.py, the GA4GH reference tool for comparing small-variant calls (Krusche et al. 2019), compares each caller's PASS calls with the GIAB truth set inside the evaluation regions. Its vcfeval engine matches variants as haplotypes, so the same variant written two different ways (for example an indel placed at different positions within a repeat) still counts as a match. A call counts as a true positive only with the correct genotype. The pipeline reports recall (the share of true variants found), precision (the share of calls that are real) and F1 (their harmonic mean), for SNVs and indels separately, overall and within each GIAB stratum. An extra stratum covers chromosomes 20 to 22, which DeepVariant never saw in training, and a `dv_training` column marks every DeepVariant result as `held_out` or `partly_seen`.

**No base quality recalibration (BQSR).** BQSR adjusts the quality score of each base using known variant sites. DeepVariant does not use it, and on recent NovaSeq data it usually changes accuracy very little while adding run time, so the pipeline skips it.

## Sample-level QC: the `germlineqc` package

QC logic lives in a small, installable Python package in `src/germlineqc`, not inside the Snakemake rules. The rules only call its command-line interface.

| Class | Role |
|---|---|
| `Parser` (abstract base class) | Common interface for reading one tool's output; one subclass each for fastp, samtools stats, Picard MarkDuplicates, Picard CollectHsMetrics, mosdepth and bcftools stats |
| `Metric` | One measurement: name, value, unit, category, source tool and QC status |
| `Threshold` | A PASS/WARN/FAIL rule (minimum, maximum or allowed range) loaded from `config/qc_thresholds.yaml` |
| `QCStatus` | PASS, WARN, FAIL or NA (not evaluated); a sample's overall status is its worst metric |
| `SexCheck` | Infers sex from chrX and chrY depth relative to the autosomes and flags a mismatch with the sample sheet (likely sample swap) |
| `SampleQC` | Gathers one sample's metrics from all parsers, applies the thresholds and exports the results |

Metrics cover reads (% Q30 bases, % reads kept after trimming), alignment (% mapped, % properly paired, % duplicates, median insert size), coverage on the capture targets (mean and median depth, % target bases at 20x and 30x or more, on/near-target rate, fold-80 penalty, % targets with no coverage), variants from the primary caller (SNV and indel counts, Ti/Tv, het/hom-alt ratio) and the sex check. The thresholds are reasonable defaults for a 100x exome, documented in the file, not limits from a validated clinical assay.

The package can also be used on its own:

```
pip install -e ".[test]"
germlineqc sample --help
pytest                      # 44 unit tests on real HG002 outputs in tests/data
```

## Licence

MIT
