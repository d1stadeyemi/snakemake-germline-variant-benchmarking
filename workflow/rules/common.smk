# =============================================================================
# Shared setup: config and sample sheet validation, paths, helper functions.
# No rules live here.
# =============================================================================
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
RESOURCES = "resources"  # shared by all runs (references, truth sets)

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


# ---- helpers -----------------------------------------------------------------
def is_test_run():
    """True when the run is restricted to a few contigs (development mode)."""
    return config["scope"]["mode"] == "chr20"


def scope_contigs():
    """Contigs that variant calling and benchmarking are restricted to."""
    return config["scope"]["contigs"]


def run_info_outputs():
    """Stage 0 targets."""
    return [
        f"{RESULTS}/run_info/samples.validated.tsv",
        f"{RESULTS}/run_info/config.resolved.yaml",
    ]


def trios():
    """List of (child, father, mother) tuples where both parents are present."""
    out = []
    for s, row in samples.iterrows():
        if row.paternal_id != "0" and row.maternal_id != "0":
            out.append((s, row.paternal_id, row.maternal_id))
    return out
