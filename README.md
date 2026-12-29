# Germline variant calling and benchmarking on GIAB exomes

[![CI](https://github.com/d1stadeyemi/snakemake-germline-variant-benchmarking/actions/workflows/ci.yml/badge.svg)](https://github.com/d1stadeyemi/snakemake-germline-variant-benchmarking/actions/workflows/ci.yml)

**Question.** How accurate are two widely used germline variant callers, GATK HaplotypeCaller and the deep-learning caller DeepVariant, on exome data, and where do they fail? And can a pipeline flag problem samples the way a clinical lab does, before anyone looks at the variants?

**Approach.** One reproducible Snakemake pipeline takes raw reads from four Genome in a Bottle (GIAB) reference samples (HG001 and the HG002 to HG004 family trio; IDT exomes, about 100x) to SNV and indel calls with both callers. It benchmarks the calls against GIAB v4.2.1 truth sets with hap.py, overall and in difficult genomic regions, and runs sample-level and run-level QC through a tested Python package. Everything, including installation and data download, runs from one command.

**Key results** (whole exomes; PASS calls inside GIAB confident regions within the capture targets; range across the four samples)

| Caller | SNV F1 | Indel F1 | Indel precision in homopolymers |
|---|---|---|---|
| DeepVariant 1.10 | 0.993 to 0.995 | 0.972 to 0.989 | 0.97 to 1.00 |
| GATK 4.6, hard filters | 0.982 to 0.984 | 0.869 to 0.880 | 0.60 to 0.63 |

- DeepVariant was more accurate in every sample. The gap was largest for indels in homopolymers (runs of a single repeated base), where about 4 in 10 GATK indel calls were false.
- On HG003, which DeepVariant never saw in training, it still reached SNV F1 0.993 and indel F1 0.980, so its advantage is not explained by training data.
- QC: all four samples passed every sample-level check, with about 100x mean target depth, 97.9 to 98.2% of target bases at 20x or more, and the sex inferred from the data matching the sample sheet. The run passed as a whole: no outlier samples, and a trio Mendelian error rate of 0.16% (56 of 34,480 sites). A Ti/Tv warning in the first full run turned out to come from the regions the QC measured, not from the calls (see Reporting).

**Skills shown.** Workflow engineering: Snakemake, SLURM, conda, Apptainer, and GitHub Actions CI. NGS processing: fastp, BWA-MEM2, Picard, samtools, mosdepth, bcftools. Variant calling: GATK, DeepVariant. Benchmarking to GA4GH standards: hap.py, vcfeval, GIAB stratifications. Object-oriented Python with 55 unit tests. QC statistics: robust z-scores, trio Mendelian checks. Reporting: MultiQC, matplotlib.

![Accuracy by genomic context](docs/figures/benchmark_strata.png)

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

## Pipeline steps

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
| 10 | Run-level QC: robust outlier detection, trio Mendelian consistency, run status | `germlineqc`; GATK CombineGVCFs/GenotypeGVCFs; bcftools +mendelian2 | `qc/run_qc_summary.tsv`, `qc/run_qc_metrics.tsv`, `qc/run_qc_outliers.tsv` |
| 11 | Reporting: figures, performance table, MultiQC report | matplotlib 3.11, MultiQC 1.35 | `report/figures/`, `report/performance.tsv`, `report/multiqc_report.html` |

**Scatter-gather.** The padded target regions are split into chunks of similar total length (whole intervals only, so no variant can sit on a chunk boundary). Each sample is called chunk by chunk as separate jobs, and the chunks are joined in reference order. The number of chunks is `gatk: scatter_count` in the config, or `--set-scatter calling=N` on the command line.

**Filtering.** GATK's machine-learning filter (VQSR) needs dozens of exomes, so with four samples the pipeline applies GATK's recommended hard filters instead, with separate thresholds for SNVs and indels (listed in the config). Calls that fail are kept and labelled in the FILTER column; benchmarking uses PASS calls only.

**DeepVariant and its training data.** DeepVariant classifies each candidate site with a neural network trained on GIAB samples, so a fair comparison has to avoid scoring it on data it learned from. According to the DeepVariant documentation, the v1.10 exome model was trained on exomes of HG001, HG002 and HG004 to HG007; HG003 was excluded from training, and chromosomes 20 to 22 have always been excluded. Results on chr20 (the test configuration) are therefore held out for every sample, and HG003 is held out genome-wide. For HG001, HG002 and HG004, whole-exome DeepVariant results outside chr20 to 22 may be optimistic, so Key results reports HG003 separately, and benchmark_strata.tsv includes a chromosome 20 to 22 stratum.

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
| `RunQC` | Holds all samples of a run: summary statistics per metric, robust outlier detection, run-level checks and the run status |
| `MendelianParser` | Reads the trio Mendelian check and reports the error rate |

Metrics cover reads (% Q30 bases, % reads kept after trimming), alignment (% mapped, % properly paired, % duplicates, median insert size), coverage on the capture targets (mean and median depth, % target bases at 20x and 30x or more, on/near-target rate, fold-80 penalty, % targets with no coverage), variants from the primary caller (SNV and indel counts, Ti/Tv, het/hom-alt ratio) and the sex check. The thresholds are reasonable defaults for a 100x exome, documented in the file, not limits from a validated clinical assay.

The package can also be used on its own:

```
pip install -e ".[test]"
germlineqc sample --help
pytest                      # 55 unit tests, mostly on real HG002 outputs in tests/data
```

## Reporting

Each run ends with `results/<run>/report/`:

- `multiqc_report.html`: one interactive report with the standard tool modules (fastp, samtools, Picard, mosdepth, bcftools) and three custom sections: the `germlineqc` sample table, the run-level checks and the benchmark results.
- `figures/`: accuracy per caller (`benchmark_overview.png`), accuracy by genomic context (`benchmark_strata.png`), every thresholded metric against its warn and fail zones (`qc_dashboard.png`), the run-level robust z-scores (`run_qc_zscores.png`) and compute per pipeline step (`performance.png`).
- `performance.tsv`: job-hours, CPU-hours, longest job and peak memory per rule, collected from the `benchmark:` file that every heavy rule writes.

**A QC finding from the first full run.** The first whole-exome run flagged Ti/Tv (the transition to transversion ratio of SNVs) as WARN in all four samples, at 2.35 to 2.38 against an expected 2.8 to 3.0. The calls themselves were not the problem: their benchmarked SNV precision was 99.7 to 99.9%. The cause was the region used: Ti/Tv was computed over the calling regions, which add 100 bp of flanking sequence to each side of every target and so double the territory, and flanking intronic sequence has a much lower Ti/Tv than coding sequence. The expected range refers to the targeted sequence, so the metric is now computed on PASS calls inside the unpadded targets, and the thresholds were left unchanged.

## Run-level QC

A clinical lab judges each sequencing run as a whole as well as each sample. The run-level step adds three checks:

- **Outliers.** For every numeric metric, each sample is compared with the rest of the run using the modified z-score of Iglewicz and Hoaglin, z = 0.6745 × (value − median) / MAD, where MAD is the median absolute deviation. Median and MAD are robust: a single bad sample barely shifts them, so it stands out instead of pulling the reference towards itself, as it would with the mean and standard deviation. Values with |z| > 3.5 are flagged. Because very similar samples can have a tiny MAD, the MAD is floored at 1% of the median, so trivial differences are never flagged. With four samples this demonstrates the method; it is not a statistically powered test.
- **Trio Mendelian consistency.** HG002 (son), HG003 (father) and HG004 (mother) are genotyped jointly from their GATK gVCFs. At every PASS biallelic site inside all three samples' evaluation regions, the son's genotype must be explainable by one allele from each parent. The share of sites where it is not, the Mendelian error rate, measures genotyping accuracy without any truth set.
- **Run status.** The share of samples not failing, the number of outliers and the Mendelian error rate each have warn and fail limits (`run:` in `config/qc_thresholds.yaml`); the run status is the worst of them.

## Limitations

- Four samples, one capture kit, one sequencer. The numbers describe this dataset; this is not a clinically validated assay.
- Accuracy is measured only inside GIAB confident regions, which leave out the hardest parts of the exome, so accuracy over the whole exome is likely lower.
- DeepVariant's exome model was trained on HG001, HG002 and HG004, so its overall numbers for those samples may be optimistic. HG003 and chromosomes 20 to 22 are the held-out comparison.
- GATK used hard filters because four exomes are too few for VQSR. A tuned GATK setup with a learned filter would likely narrow the gap to DeepVariant.
- The trio Mendelian check uses GATK joint genotypes, so it tests GATK genotyping, not DeepVariant.
- With four samples, outlier detection demonstrates the method and is not a statistically powered test. QC thresholds are reasonable defaults for a 100x exome, not validated limits.

## References

- Zook JM et al. (2016) Extensive sequencing of seven human genomes to characterize benchmark reference materials. Sci Data 3:160025.
- Wagner J et al. (2022) Benchmarking challenging small variants with linked and long reads. Cell Genomics 2:100128. (GIAB v4.2.1 benchmarks)
- Dwarshuis N et al. (2024) The GIAB genomic stratifications resource for human reference genomes. Nat Commun 15:9029.
- Krusche P et al. (2019) Best practices for benchmarking germline small-variant calls in human genomes. Nat Biotechnol 37:555-560. (hap.py)
- Cleary JG et al. (2015) Comparing variant call files for performance benchmarking of next-generation sequencing variant calling pipelines. bioRxiv 023754. (vcfeval)
- Baid G et al. (2020) An extensive sequence dataset of gold-standard samples for benchmarking and development. bioRxiv 2020.12.11.422022. (input data)
- Poplin R et al. (2018) A universal SNP and small-indel variant caller using deep neural networks. Nat Biotechnol 36:983-987. (DeepVariant)
- McKenna A et al. (2010) The Genome Analysis Toolkit. Genome Res 20:1297-1303. (GATK)
- Moelder F et al. (2021) Sustainable data analysis with Snakemake. F1000Research 10:33.
- Chen S et al. (2018) fastp: an ultra-fast all-in-one FASTQ preprocessor. Bioinformatics 34:i884-i890.
- Vasimuddin M et al. (2019) Efficient architecture-aware acceleration of BWA-MEM for multicore systems. IEEE IPDPS, 314-324. (BWA-MEM2)
- Danecek P et al. (2021) Twelve years of SAMtools and BCFtools. GigaScience 10:giab008.
- Pedersen BS, Quinlan AR (2018) Mosdepth: quick coverage calculation for genomes and exomes. Bioinformatics 34:867-868.
- Quinlan AR, Hall IM (2010) BEDTools. Bioinformatics 26:841-842.
- Ewels P et al. (2016) MultiQC. Bioinformatics 32:3047-3048.
- Iglewicz B, Hoaglin DC (1993) How to Detect and Handle Outliers. ASQC Quality Press. (modified z-score)
- Broad Institute. Picard toolkit. https://broadinstitute.github.io/picard

## Licence

MIT
