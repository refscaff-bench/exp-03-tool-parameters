#!/usr/bin/env bash
set -euo pipefail

# Portable udocker launcher for RefScaff-Bench Exp 03 Part A (core-framework v1.0.1)
# Suites: partA_medusa_same | partA_multicsar_same | partA_multicsar_diff |
#         partA_ragout_same | partA_ragout_diff | all
# Modes : smoke | dry-run | prod (alias: production)

REPO_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"

ALL_SUITES=(
    "partA_medusa_same"
    "partA_multicsar_same"
    "partA_multicsar_diff"
    "partA_ragout_same"
    "partA_ragout_diff"
)

SUITE=""
MODE=""
CORES=8
DO_UNLOCK=0
USE_SYSTEMD=1

CORE_IMAGE="${CORE_IMAGE:-ghcr.io/refscaff-bench/core-framework:1.0.1}"
CORE_CONTAINER="${CORE_CONTAINER:-refscaff-core-v1-0-1}"

usage() {
    cat <<EOF
Usage: $(basename "$0") --suite <SUITE> --mode <MODE> [OPTIONS]

Required:
  --suite <name>   One of: partA_medusa_same, partA_multicsar_same,
                   partA_multicsar_diff, partA_ragout_same,
                   partA_ragout_diff, all
  --mode <mode>    One of: smoke, dry-run, prod (alias: production)

Options:
  --cores <N>      Total CPU cores passed to Snakemake (default: 8)
  --unlock         Unlock Snakemake workdir before running (or standalone)
  --no-systemd     Disable systemd-run --user --scope memory/nice wrapper
  -h, --help       Show this help message

Environment overrides:
  UDOCKER_DIR      udocker storage directory (default: <repo>/logs/.udocker)
  TMPDIR           Temporary scratch directory (default: <repo>/logs/tmp)
  CORE_IMAGE       Container image (default: ghcr.io/refscaff-bench/core-framework:1.0.1)
  CORE_CONTAINER   udocker container name (default: refscaff-core-v1-0-1)
EOF
}

while [[ $# -gt 0 ]]; do
    case "$1" in
        --suite)
            [[ $# -lt 2 ]] && { echo "ERROR: --suite requires a value." >&2; exit 2; }
            SUITE="$2"; shift 2 ;;
        --mode)
            [[ $# -lt 2 ]] && { echo "ERROR: --mode requires a value." >&2; exit 2; }
            MODE="$2"; shift 2 ;;
        --cores)
            [[ $# -lt 2 ]] && { echo "ERROR: --cores requires an integer." >&2; exit 2; }
            CORES="$2"; shift 2 ;;
        --unlock)
            DO_UNLOCK=1; shift ;;
        --no-systemd)
            USE_SYSTEMD=0; shift ;;
        -h|--help)
            usage; exit 0 ;;
        *)
            echo "ERROR: Unknown argument: $1" >&2; usage >&2; exit 2 ;;
    esac
done

if [[ "$MODE" == "production" ]]; then
    MODE="prod"
fi

if [[ -z "$SUITE" ]]; then
    echo "ERROR: --suite is required." >&2
    usage >&2; exit 2
fi

if [[ -z "$MODE" && "$DO_UNLOCK" -eq 0 ]]; then
    echo "ERROR: --mode is required (or pass --unlock standalone)." >&2
    usage >&2; exit 2
fi

if [[ -n "$MODE" && "$MODE" != "smoke" && "$MODE" != "dry-run" && "$MODE" != "prod" ]]; then
    echo "ERROR: Invalid --mode '$MODE'. Expected smoke, dry-run, or prod." >&2
    exit 2
fi

if ! [[ "$CORES" =~ ^[0-9]+$ ]] || [[ "$CORES" -lt 1 ]]; then
    echo "ERROR: --cores must be a positive integer (got '$CORES')." >&2
    exit 2
fi

SUITES=()
if [[ "$SUITE" == "all" ]]; then
    SUITES=("${ALL_SUITES[@]}")
else
    VALID_SUITE=0
    for s in "${ALL_SUITES[@]}"; do
        if [[ "$s" == "$SUITE" ]]; then
            VALID_SUITE=1
            break
        fi
    done
    if [[ "$VALID_SUITE" -ne 1 ]]; then
        echo "ERROR: Invalid --suite '$SUITE'." >&2
        usage >&2; exit 2
    fi
    SUITES=("$SUITE")
fi

# Resource & storage environment guards
UDOCKER_DIR="${UDOCKER_DIR:-$REPO_DIR/logs/.udocker}"
export UDOCKER_DIR

if [[ -z "${TMPDIR:-}" || "${TMPDIR}" == "/tmp" || "${TMPDIR}" == "${HOME}"* ]]; then
    TMPDIR="$REPO_DIR/logs/tmp"
fi
export TMPDIR
export XDG_CACHE_HOME="${XDG_CACHE_HOME:-$TMPDIR/xdg-cache}"

UDOCKER_BIN="$(command -v udocker)"
PYTHON_BIN="$(command -v python3)"

mkdir -p "$UDOCKER_DIR" "$TMPDIR" "$XDG_CACHE_HOME" "$REPO_DIR/logs" "$REPO_DIR/results"

RUN_TMP_ROOT="$TMPDIR/refscaff_exp03_partA_${MODE:-unlock}_$$"
DRYRUN_RESULTS_DIR=""
mkdir -p "$RUN_TMP_ROOT"
cleanup_tmp() {
    rm -rf "$RUN_TMP_ROOT"
    if [[ "$MODE" == "dry-run" && -n "$DRYRUN_RESULTS_DIR" && -d "$DRYRUN_RESULTS_DIR" ]]; then
        rm -rf "$DRYRUN_RESULTS_DIR"
    fi
}
trap cleanup_tmp EXIT

# Ensure frozen container exists in UDOCKER_DIR
if ! "$UDOCKER_BIN" inspect "$CORE_CONTAINER" >/dev/null 2>&1; then
    echo "ERROR: Frozen container '$CORE_CONTAINER' not found in UDOCKER_DIR=$UDOCKER_DIR." >&2
    exit 1
fi

DATA_DIR="$REPO_DIR/data"
CONFIG_DIR="$REPO_DIR/config"
if [[ ! -d "$DATA_DIR" ]]; then
    echo "ERROR: Staged data directory missing: $DATA_DIR" >&2
    exit 1
fi

# Resource guard wrapper for EVERY udocker execution
WRAPPER_CMD=()
if [[ "$USE_SYSTEMD" -eq 1 ]]; then
    if command -v systemd-run >/dev/null 2>&1 && systemd-run --user --scope true >/dev/null 2>&1; then
        WRAPPER_CMD=(systemd-run --user --scope -p MemoryHigh=20G -p MemoryMax=23G nice -n 19)
        GUARD_DESC="systemd-run --user --scope -p MemoryHigh=20G -p MemoryMax=23G nice -n 19"
    else
        WRAPPER_CMD=(nice -n 19)
        GUARD_DESC="nice -n 19 (systemd-run --user unavailable)"
    fi
else
    WRAPPER_CMD=()
    GUARD_DESC="disabled (--no-systemd)"
fi

# Prepare/verify configs and select /results bind mount
if [[ "$MODE" == "smoke" ]]; then
    echo "[exp-03 Part A] Generating/validating isolated smoke configs under config/smoke/..."
    "$PYTHON_BIN" "$REPO_DIR/scripts/prepare_partA_configs.py" --smoke
    RESULTS_MOUNT_DIR="$REPO_DIR/results"
    mkdir -p "$RESULTS_MOUNT_DIR/smoke"
elif [[ "$MODE" == "dry-run" ]]; then
    MISSING_CFG=0
    for s in "${ALL_SUITES[@]}"; do
        if [[ ! -f "$CONFIG_DIR/$s/config.yaml" ]]; then
            MISSING_CFG=1
            break
        fi
    done
    if [[ "$MISSING_CFG" -eq 1 ]]; then
        "$PYTHON_BIN" "$REPO_DIR/scripts/prepare_partA_configs.py"
    fi
    DRYRUN_RESULTS_DIR="$TMPDIR/refscaff_exp03_partA_dryrun_results_$$"
    RESULTS_MOUNT_DIR="$DRYRUN_RESULTS_DIR"
    mkdir -p "$RESULTS_MOUNT_DIR"
else
    MISSING_CFG=0
    for s in "${ALL_SUITES[@]}"; do
        if [[ ! -f "$CONFIG_DIR/$s/config.yaml" ]]; then
            MISSING_CFG=1
            break
        fi
    done
    if [[ "$MISSING_CFG" -eq 1 ]]; then
        "$PYTHON_BIN" "$REPO_DIR/scripts/prepare_partA_configs.py"
    fi
    RESULTS_MOUNT_DIR="$REPO_DIR/results"
    mkdir -p "$RESULTS_MOUNT_DIR"
fi

echo "[exp-03 Part A] Mode           : ${MODE:-unlock-only}"
echo "[exp-03 Part A] Suite(s)       : ${SUITES[*]}"
echo "[exp-03 Part A] Cores          : $CORES"
echo "[exp-03 Part A] UDOCKER_DIR    : $UDOCKER_DIR"
echo "[exp-03 Part A] TMPDIR         : $TMPDIR"
echo "[exp-03 Part A] Container      : $CORE_CONTAINER ($CORE_IMAGE)"
echo "[exp-03 Part A] Resource guard : $GUARD_DESC"
echo "[exp-03 Part A] Mount /config  : $CONFIG_DIR"
echo "[exp-03 Part A] Mount /data    : $DATA_DIR"
echo "[exp-03 Part A] Mount /results : $RESULTS_MOUNT_DIR"

for s in "${SUITES[@]}"; do
    echo ""
    echo "================================================================"
    echo "[exp-03 Part A] Suite: $s | Mode: ${MODE:-unlock-only}"
    echo "================================================================"

    SUITE_TMP="$RUN_TMP_ROOT/$s"
    mkdir -p "$SUITE_TMP/xdg-cache" "$SUITE_TMP/matplotlib"

    if [[ "$MODE" == "smoke" ]]; then
        CFG_FILE="/config/smoke/${s}/config.yaml"
        SUITE_RESULTS_HOST="$REPO_DIR/results/smoke/${s}"
        SUITE_RESULTS_CTR="/results/smoke/${s}"
        rm -rf "$SUITE_RESULTS_HOST"
        mkdir -p "$SUITE_RESULTS_HOST"
    elif [[ "$MODE" == "dry-run" ]]; then
        CFG_FILE="/config/${s}/config.yaml"
        SUITE_RESULTS_HOST="$RESULTS_MOUNT_DIR/${s}"
        SUITE_RESULTS_CTR="/results/${s}"
        mkdir -p "$SUITE_RESULTS_HOST"
    else
        CFG_FILE="/config/${s}/config.yaml"
        SUITE_RESULTS_HOST="$REPO_DIR/results/${s}"
        SUITE_RESULTS_CTR="/results/${s}"
        mkdir -p "$SUITE_RESULTS_HOST"
    fi

    COMMON_UDOCKER_ARGS=(
        -v "$CONFIG_DIR:/config"
        -v "$DATA_DIR:/data"
        -v "$RESULTS_MOUNT_DIR:/results"
        -v "$SUITE_TMP:/tmp"
        -e "JAVA_TOOL_OPTIONS=-Xmx8G"
        -e "TINI_SUBREAPER=true"
        -e "TMPDIR=/tmp"
        -e "XDG_CACHE_HOME=/tmp/xdg-cache"
        -e "MPLCONFIGDIR=/tmp/matplotlib"
        -e "REFSCFF_CONDA_PREFIX=/opt/snakemake_conda"
        -e "REFSCFF_TOOLS_DIR=/opt/refscaff-bench/tools"
    )

    if [[ "$DO_UNLOCK" -eq 1 ]]; then
        UNLOCK_CFG="$CFG_FILE"
        if [[ -f "$SUITE_RESULTS_HOST/provenance/resolved_config.yaml" ]]; then
            UNLOCK_CFG="${SUITE_RESULTS_CTR}/provenance/resolved_config.yaml"
        fi
        mkdir -p "$SUITE_RESULTS_HOST/work"
        echo "[exp-03 Part A] Unlocking ${SUITE_RESULTS_CTR}/work (config: $UNLOCK_CFG)..."
        "${WRAPPER_CMD[@]}" "$UDOCKER_BIN" run \
            "${COMMON_UDOCKER_ARGS[@]}" \
            --entrypoint=/opt/conda/envs/orchestrator/bin/snakemake \
            "$CORE_CONTAINER" \
            -s /opt/refscaff-bench/workflow/Snakefile \
            --configfile "$UNLOCK_CFG" \
            --directory "${SUITE_RESULTS_CTR}/work" \
            --unlock
        echo "[exp-03 Part A] Unlock completed for $s."
        if [[ -z "$MODE" ]]; then
            continue
        fi
    fi

    if [[ "$MODE" == "dry-run" ]]; then
        "${WRAPPER_CMD[@]}" "$UDOCKER_BIN" run \
            "${COMMON_UDOCKER_ARGS[@]}" \
            "$CORE_CONTAINER" \
            validate --config "$CFG_FILE" --no-dag
        "${WRAPPER_CMD[@]}" "$UDOCKER_BIN" run \
            "${COMMON_UDOCKER_ARGS[@]}" \
            "$CORE_CONTAINER" \
            run --config "$CFG_FILE" --conda-prefix /opt/snakemake_conda --cores "$CORES" --dry-run --keep-going
    else
        "${WRAPPER_CMD[@]}" "$UDOCKER_BIN" run \
            "${COMMON_UDOCKER_ARGS[@]}" \
            "$CORE_CONTAINER" \
            run --config "$CFG_FILE" --conda-prefix /opt/snakemake_conda --cores "$CORES" --keep-going
    fi
done

echo ""
echo "[exp-03 Part A] Completed suite(s): ${SUITES[*]} (mode=${MODE:-unlock-only})"
