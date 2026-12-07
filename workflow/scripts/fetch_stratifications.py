"""Download selected GIAB stratification BEDs and write a hap.py strata table.

GIAB publishes an index TSV (name <tab> relative path) next to the BED files.
We download that index, look up each stratum named in the config and download
it. Rule strata_table then writes the table hap.py's --stratification reads.
A name that is not in the index stops the run and lists the valid names, so a
version change on the GIAB side fails loudly instead of silently.

Called by rule download_stratifications (Snakemake `script:` directive).
"""
import gzip
import subprocess
import sys
from pathlib import Path

snakemake = snakemake  # noqa: F821  (injected by Snakemake)


def fetch(url: str, out: Path) -> None:
    subprocess.run(
        ["bash", snakemake.params.fetch, url, str(out)],
        check=True,
        stdout=sys.stdout,
        stderr=sys.stderr,
    )


def read_index(path: Path) -> dict[str, str]:
    """Parse the GIAB index into {stratum name: relative path}."""
    entries = {}
    for line in path.read_text().splitlines():
        if not line.strip() or line.startswith("#"):
            continue
        name, rel = line.split("\t")[:2]
        entries[name] = rel
    return entries


def main() -> None:
    base = snakemake.params.base_url.rstrip("/")
    index_path = Path(snakemake.output.index)
    fetch(f"{base}/{snakemake.params.index}", index_path)
    index = read_index(index_path)
    print(f"index lists {len(index)} strata")

    wanted = snakemake.params.include
    missing = [n for n in wanted if n not in index]
    if missing:
        print(f"ERROR: strata not in the GIAB index: {missing}")
        print("Available names:\n  " + "\n  ".join(sorted(index)))
        sys.exit(1)

    out_dir = index_path.parent
    for name in wanted:
        bed = out_dir / f"{name}.bed.gz"
        fetch(f"{base}/{index[name].lstrip('./')}", bed)
        with gzip.open(bed, "rt") as fh:  # also proves the file is valid gzip
            n_lines = sum(1 for _ in fh)
        print(f"{name}: {n_lines} intervals")


with open(snakemake.log[0], "w") as log:
    sys.stdout = sys.stderr = log
    main()
