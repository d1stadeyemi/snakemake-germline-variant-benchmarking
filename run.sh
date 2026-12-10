#!/usr/bin/env bash
# -----------------------------------------------------------------------------
# One-command entry point for the pipeline.
#
#   ./run.sh test                 # chr20 test run on this machine (4 cores)
#   ./run.sh full --submit        # full run: submits a SLURM head job, returns
#   ./run.sh full --slurm         # same, but Snakemake runs in this shell
#   ./run.sh test --slurm -n      # any extra arguments go straight to snakemake
#
# --slurm and --submit read your cluster details from hpc.env (git-ignored).
# Create it once with:  cp hpc.env.example hpc.env  and edit it.
#
# What it does, in order:
#   1. Finds conda (or mamba). If none is found, installs Miniforge into
#      ./.env/miniforge3 (no admin rights needed).
#   2. Creates (or updates, if environment.yaml changed) a private Snakemake
#      environment in ./.env/snakemake. Your other conda envs are untouched.
#   3. Runs Snakemake with the right config file. Snakemake then builds every
#      tool environment (conda) and pulls every container (Apptainer) itself.
#
# Extra arguments (targets, --config, -n, ...) go first on the snakemake
# command line, so a multi-value option such as --config never swallows them.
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
    sed -n '3,12p' "$0" | sed 's/^# \{0,1\}//'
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
submit=false
case "${1:-}" in
    --slurm)  use_slurm=true; shift ;;
    --submit) use_slurm=true; submit=true; shift ;;
esac

# ---- HPC settings (only for --slurm / --submit) ------------------------------
if $use_slurm; then
    if [[ ! -f "$REPO/hpc.env" ]]; then
        log "Missing hpc.env with your cluster details. Create it with:"
        log "    cp hpc.env.example hpc.env    # then edit account, partition, QOS"
        exit 1
    fi
    set -a; source "$REPO/hpc.env"; set +a
    for var in HPC_ACCOUNT HPC_PARTITION; do
        if [[ -z "${!var:-}" || "${!var}" == your-* ]]; then
            log "Please set $var in hpc.env"; exit 1
        fi
    done
    # QOS goes through the plugin's own option, not slurm_extra.
    slurm_opts=()
    [[ -n "${HPC_QOS:-}" ]] && slurm_opts+=(--slurm-qos "$HPC_QOS")
fi

# --submit: hand the whole run to a small SLURM "head" job and return at once.
# The head job runs this same script with --slurm, so setup happens there.
if $submit; then
    mkdir -p "$REPO/logs"
    head_cmd="$(printf '%q ' "$REPO/run.sh" "$mode" --slurm "$@")"
    sbatch_args=(--account "$HPC_ACCOUNT" --partition "$HPC_PARTITION"
                 --time "${HPC_HEAD_TIME:-2-00:00:00}" --cpus-per-task 1 --mem 4G
                 --job-name "germline-$mode" --output "$REPO/logs/head-$mode-%j.out")
    [[ -n "${HPC_QOS:-}" ]] && sbatch_args+=(--qos "$HPC_QOS")
    log "Submitting head job; follow it with: tail -f logs/head-$mode-<jobid>.out"
    exec sbatch "${sbatch_args[@]}" --wrap "$head_cmd"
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
    exec snakemake "$@" --profile profiles/slurm --configfile "$configfile" \
        --software-deployment-method "${sdm[@]}" "${slurm_opts[@]}"
else
    log "Running $mode locally with ${CORES:-4} cores"
    exec snakemake "$@" --cores "${CORES:-4}" --configfile "$configfile" \
        --software-deployment-method "${sdm[@]}" \
        --printshellcmds --rerun-incomplete
fi
