"""Write the validated sample sheet, the resolved config and a short run log.

Called by rule run_info through Snakemake's `script:` directive, which
provides the `snakemake` object.
"""
import sys

import pandas as pd

snakemake = snakemake  # noqa: F821  (injected by Snakemake)

with open(snakemake.log[0], "w") as log:
    sys.stderr = log

    sheet = pd.read_csv(snakemake.input.sheet, sep="\t", dtype=str, comment="#")
    sheet.to_csv(snakemake.output.samples, sep="\t", index=False)

    with open(snakemake.output.config, "w") as fh:
        fh.write(snakemake.params.config_yaml)

    cfg = snakemake.config
    log.write(f"run_name: {snakemake.params.run_name}\n")
    log.write(f"scope: {cfg['scope']['mode']} {cfg['scope']['contigs']}\n")
    log.write(f"samples ({len(sheet)}): {', '.join(sheet['sample_id'])}\n")
    log.write(f"trios (child, father, mother): {snakemake.params.trios}\n")
    log.write(f"callers: {cfg['callers']}\n")
