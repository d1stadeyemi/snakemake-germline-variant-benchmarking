#!/usr/bin/env bash
# -----------------------------------------------------------------------------
# One-command entry point for the pipeline.
#
#   ./run.sh test                 # chr20 test run on this machine (4 cores)
#   ./run.sh full --slurm         # full exome run on a SLURM cluster
#   ./run.sh test --slurm -n      # any extra arguments go straight to snakemake
#
# What it does, in order:
#   1. Finds conda (or mamba). If none is found, installs Miniforge into
#      ./.env/miniforge3 (no admin rights needed).
#   2. Creates (or updates, if environment.yaml changed) a private Snakemake
#      environment in ./.env/snakemake. Your other conda envs are untouched.
#   3. Runs Snakemake with the right config file. Snakemake then builds every
#      tool environment (conda) and pulls every container (Apptainer) itself.
#
# Environment variables you can set:
#   CORES=8           cores for local runs (default 4)
#   SKIP_ENV_UPDATE=1 do not check environment.yaml for changes
# -----------------------------------------------------------------------------
set -euo pipefail

REPO="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cd "$REPO"

ENV_DIR="$REPO/.env"
SMK_ENV="$ENV_DIR/snakemake"
MINIFORGE="$ENV_DIR/miniforge3"
ENV_FILE="$REPO/environment.yaml"

usage() {
    sed -n '3,7p' "$0" | sed 's/^# \{0,1\}//'
    exit 1
}

log() { printf '[run.sh] %s\n' "$*" >&2; }

# ---- 1. arguments ------------------------------------------------------------
mode="${1:-}"
[[ -z "$mode" ]] && usage
shift
case "$mode" in
    test) configfile="config/test.yaml" ;;
    full) configfile="config/config.yaml" ;;
    *) usage ;;
esac

use_slurm=false
if [[ "${1:-}" == "--slurm" ]]; then
    use_slurm=true
    shift
fi

# ---- 2. find or install conda ------------------------------------------------
find_conda() {
    # CONDA_EXE is set by `conda init` / `source .../conda.sh`, including
    # cluster modules where `conda` is a shell function, not a file.
    if [[ -n "${CONDA_EXE:-}" && -x "${CONDA_EXE}" ]]; then
        echo "$CONDA_EXE"
    elif [[ -x "$(command -v conda 2>/dev/null || true)" ]]; then
        command -v conda
    elif [[ -x "$MINIFORGE/bin/conda" ]]; then
        echo "$MINIFORGE/bin/conda"
    fi
}

CONDA="$(find_conda)"
if [[ -z "$CONDA" ]]; then
    log "No conda found. Installing Miniforge into $MINIFORGE ..."
    mkdir -p "$ENV_DIR"
    installer="$ENV_DIR/miniforge.sh"
    curl -fsSL -o "$installer" \
        "https://github.com/conda-forge/miniforge/releases/latest/download/Miniforge3-$(uname)-$(uname -m).sh"
    bash "$installer" -b -p "$MINIFORGE"
    rm -f "$installer"
    CONDA="$MINIFORGE/bin/conda"
fi
log "Using conda: $CONDA ($("$CONDA" --version))"

# Strict channel priority avoids mixing builds from conda-forge and defaults.
export CONDA_CHANNEL_PRIORITY=strict

# ---- 3. create or update the Snakemake environment ---------------------------
env_hash="$(sha256sum "$ENV_FILE" | cut -d' ' -f1)"
stamp="$SMK_ENV/.environment.sha256"

if [[ ! -x "$SMK_ENV/bin/snakemake" ]]; then
    log "Creating Snakemake environment in $SMK_ENV (first run only) ..."
    "$CONDA" env create --yes -p "$SMK_ENV" -f "$ENV_FILE"
    echo "$env_hash" > "$stamp"
elif [[ "${SKIP_ENV_UPDATE:-0}" != "1" && "$(cat "$stamp" 2>/dev/null)" != "$env_hash" ]]; then
    log "environment.yaml changed; updating $SMK_ENV ..."
    "$CONDA" env update -p "$SMK_ENV" -f "$ENV_FILE" --prune
    echo "$env_hash" > "$stamp"
fi

# Snakemake needs `conda` on PATH to build per-rule environments.
export PATH="$SMK_ENV/bin:$(dirname "$CONDA"):$PATH"

# ---- 4. containers -----------------------------------------------------------
sdm=(conda)
if command -v apptainer >/dev/null 2>&1 || command -v singularity >/dev/null 2>&1; then
    sdm+=(apptainer)
else
    log "WARNING: Apptainer/Singularity not found. Rules that need containers"
    log "         (DeepVariant, hap.py) will fail. Everything else still runs."
fi

# ---- 5. run ------------------------------------------------------------------
if $use_slurm; then
    log "Running $mode on SLURM (profile: profiles/slurm)"
    exec snakemake --profile profiles/slurm --configfile "$configfile" \
        --software-deployment-method "${sdm[@]}" "$@"
else
    log "Running $mode locally with ${CORES:-4} cores"
    exec snakemake --cores "${CORES:-4}" --configfile "$configfile" \
        --software-deployment-method "${sdm[@]}" \
        --printshellcmds --rerun-incomplete "$@"
fi
