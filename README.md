# Reproducible germline variant calling with truth-set benchmarking and sample/run-level QC (GIAB)

A Snakemake pipeline that goes from raw exome reads to germline variant calls (SNVs and small indels), benchmarks the calls against Genome in a Bottle (GIAB) truth sets, and computes sample-level and run-level QC metrics.

**Status:** under construction, built stage by stage. Stage 0 (skeleton) is in place.

## Quick start

The only requirements are Linux, `bash`, `curl`, and Apptainer for the two containerised tools (DeepVariant and hap.py). If conda is not installed, `run.sh` installs Miniforge inside the repository.

```bash
git clone https://github.com/d1stadeyemi/snakemake-germline-variant-benchmarking.git
cd snakemake-germline-variant-benchmarking

./run.sh test            # chr20 test run on this machine
./run.sh full --slurm    # whole exomes on a SLURM cluster (edit profiles/slurm/config.yaml first)
```

Any extra arguments go to Snakemake, for example `./run.sh test -n` for a dry run.

## Data

| Item | Source | Licence |
|---|---|---|
| Exome reads, HG001 to HG004 | Google Brain Genomics dataset (Baid et al. 2020), NovaSeq, IDT xGen capture, 2 x 151 bp, 100x | CC0 |
| Truth sets | GIAB v4.2.1 small-variant benchmarks, GRCh38 | Public (NIST) |

More detail, including the reference genome, capture targets and stratifications, will be added in Stage 1.

## Licence

MIT
