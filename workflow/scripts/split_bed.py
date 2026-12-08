"""Split a sorted BED into N chunks of roughly equal total length.

Used to scatter variant calling. Rules:
  * intervals are never cut, so a variant can never fall on a chunk boundary
    and be called twice or missed;
  * chunks stay contiguous and in reference order, so gathered outputs
    are already sorted;
  * each interval goes to the chunk its midpoint falls in, by cumulative bp.

Called by rule split_calling_regions (Snakemake `script:` directive).
"""
import sys
from pathlib import Path

snakemake = snakemake  # noqa: F821  (injected by Snakemake)


def split(intervals: list[tuple[str, int, int]], n: int) -> list[list[str]]:
    total = sum(end - start for _, start, end in intervals)
    chunks: list[list[str]] = [[] for _ in range(n)]
    cum = 0
    for chrom, start, end in intervals:
        length = end - start
        k = min(n - 1, int(n * (cum + length / 2) / total))
        chunks[k].append(f"{chrom}\t{start}\t{end}\n")
        cum += length
    return chunks


def main() -> None:
    intervals = []
    for line in Path(snakemake.input[0]).read_text().splitlines():
        chrom, start, end = line.split("\t")[:3]
        intervals.append((chrom, int(start), int(end)))

    n = len(snakemake.output)
    if n > len(intervals):
        print(f"ERROR: scatter count {n} exceeds the {len(intervals)} intervals.")
        sys.exit(1)

    chunks = split(intervals, n)
    empty = [i + 1 for i, c in enumerate(chunks) if not c]
    if empty:
        print(f"ERROR: chunk(s) {empty} would be empty; lower the scatter count.")
        sys.exit(1)

    for path, chunk in zip(snakemake.output, chunks):
        Path(path).write_text("".join(chunk))
        bp = sum(int(l.split("\t")[2]) - int(l.split("\t")[1]) for l in chunk)
        print(f"{Path(path).name}: {len(chunk)} intervals, {bp} bp")


with open(snakemake.log[0], "w") as log:
    sys.stdout = sys.stderr = log
    main()
