#!/usr/bin/env bash
set -euo pipefail

# Portable udocker launcher for RefScaff-Bench Exp 03 Part B (N-gap padding sensitivity)
# Runs scripts/run_partB_gap_padding.py inside refscaff-core-v1-0-1.
# Modes: smoke | dry-run | prod (alias: production)

REPO_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
EXP02_WORK_DIR="${EXP02_WORK_DIR:-$REPO_DIR/../exp-02-phylogenetic-distance/results/03_scaffolding/work}"
EXP02_WORK_HOST="$EXP02_WORK_DIR"

MODE=""
INCLUDE_MEDUSA_DIST=0
CORES=8
USE_SYSTEMD=1

CORE_IMAGE="${CORE_IMAGE:-ghcr.io/refscaff-bench/core-framework:1.0.1}"
CORE_CONTAINER="${CORE_CONTAINER:-refscaff-core-v1-0-1}"

usage() {
    cat <<EOF
Usage: $(basename "$0") --mode <MODE> [OPTIONS]

Required:
  --mode <mode>          One of: smoke, dry-run, prod (alias: production)

Options:
  --include-medusa-dist  Include Part A1 MEDUSA_DIST (SAME_SP) scaffolds
  --cores <N>            Total CPU cores budget (default: 8 -> 2 jobs x 4 threads)
  --no-systemd           Disable systemd-run --user --scope memory/nice wrapper
  -h, --help             Show this help message

Environment overrides:
  UDOCKER_DIR      udocker storage directory (default: <repo>/logs/.udocker)
  TMPDIR           Temporary scratch directory (default: <repo>/logs/tmp)
  EXP02_WORK_DIR   Path to exp-02 K05_DEFAULT work directory (default: ../exp-02-phylogenetic-distance/results/03_scaffolding/work)
  CORE_IMAGE       Container image (default: ghcr.io/refscaff-bench/core-framework:1.0.1)
  CORE_CONTAINER   udocker container name (default: refscaff-core-v1-0-1)
EOF
}

while [[ $# -gt 0 ]]; do
    case "$1" in
        --mode)
            [[ $# -lt 2 ]] && { echo "ERROR: --mode requires a value." >&2; exit 2; }
            MODE="$2"; shift 2 ;;
        --include-medusa-dist)
            INCLUDE_MEDUSA_DIST=1; shift ;;
        --cores)
            [[ $# -lt 2 ]] && { echo "ERROR: --cores requires an integer." >&2; exit 2; }
            CORES="$2"; shift 2 ;;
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

if [[ "$MODE" != "smoke" && "$MODE" != "dry-run" && "$MODE" != "prod" ]]; then
    echo "ERROR: --mode is required and must be smoke, dry-run, or prod." >&2
    usage >&2; exit 2
fi

if ! [[ "$CORES" =~ ^[0-9]+$ ]] || [[ "$CORES" -lt 1 ]]; then
    echo "ERROR: --cores must be a positive integer (got '$CORES')." >&2
    exit 2
fi

if [[ "$CORES" -ge 4 ]]; then
    THREADS=4
    JOBS=$(( CORES / 4 ))
else
    THREADS="$CORES"
    JOBS=1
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

mkdir -p "$UDOCKER_DIR" "$TMPDIR" "$XDG_CACHE_HOME" "$REPO_DIR/logs" "$REPO_DIR/results"

CONTAINER_TMP="$TMPDIR/refscaff_exp03_partB_${MODE}_$$"
mkdir -p "$CONTAINER_TMP/xdg-cache" "$CONTAINER_TMP/matplotlib"
cleanup_tmp() {
    rm -rf "$CONTAINER_TMP"
}
trap cleanup_tmp EXIT

# Ensure frozen container exists in UDOCKER_DIR
if ! "$UDOCKER_BIN" inspect "$CORE_CONTAINER" >/dev/null 2>&1; then
    echo "ERROR: Frozen container '$CORE_CONTAINER' not found in UDOCKER_DIR=$UDOCKER_DIR." >&2
    exit 1
fi

if [[ ! -d "$EXP02_WORK_HOST" ]]; then
    echo "ERROR: exp-02 work directory not found: $EXP02_WORK_HOST" >&2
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

PY_ARGS=(
    "/exp03_scripts/run_partB_gap_padding.py"
    "--exp02-work-dir" "/exp02_work"
    "--threads" "$THREADS"
    "--jobs" "$JOBS"
)

if [[ "$MODE" == "smoke" ]]; then
    rm -rf "$REPO_DIR/results/smoke/partB_gap_padding"
    mkdir -p "$REPO_DIR/results/smoke/partB_gap_padding"
    PY_ARGS+=(
        "--smoke"
        "--output-dir" "/results/smoke/partB_gap_padding"
    )
    if [[ -d "$REPO_DIR/results/smoke/partA_medusa_same/work/MEDUSA_DIST" ]]; then
        PY_ARGS+=("--parta1-work-dir" "/results/smoke/partA_medusa_same/work/MEDUSA_DIST")
    fi
elif [[ "$MODE" == "dry-run" ]]; then
    PY_ARGS+=(
        "--dry-run"
        "--output-dir" "/results/partB_gap_padding"
        "--parta1-work-dir" "/results/partA_medusa_same/work/MEDUSA_DIST"
    )
else
    mkdir -p "$REPO_DIR/results/partB_gap_padding"
    PY_ARGS+=(
        "--output-dir" "/results/partB_gap_padding"
        "--parta1-work-dir" "/results/partA_medusa_same/work/MEDUSA_DIST"
        "--skip-existing"
    )
fi

if [[ "$INCLUDE_MEDUSA_DIST" -eq 1 ]]; then
    PY_ARGS+=("--include-medusa-dist")
fi

echo "[exp-03 Part B] Mode                : $MODE"
echo "[exp-03 Part B] Include MEDUSA_DIST : $INCLUDE_MEDUSA_DIST"
echo "[exp-03 Part B] Concurrency         : cores=$CORES (jobs=$JOBS, threads=$THREADS)"
echo "[exp-03 Part B] UDOCKER_DIR         : $UDOCKER_DIR"
echo "[exp-03 Part B] TMPDIR              : $TMPDIR"
echo "[exp-03 Part B] Container           : $CORE_CONTAINER ($CORE_IMAGE)"
echo "[exp-03 Part B] Resource guard      : $GUARD_DESC"
echo "[exp-03 Part B] Mount /data         : $REPO_DIR/data"
echo "[exp-03 Part B] Mount /results      : $REPO_DIR/results"
echo "[exp-03 Part B] Mount /exp03_scripts: $REPO_DIR/scripts"
echo "[exp-03 Part B] Mount /exp02_work   : $EXP02_WORK_HOST"
echo "[exp-03 Part B] Mount /config       : $REPO_DIR/config"

"${WRAPPER_CMD[@]}" "$UDOCKER_BIN" run \
    -v "$REPO_DIR/data:/data" \
    -v "$REPO_DIR/results:/results" \
    -v "$REPO_DIR/scripts:/exp03_scripts" \
    -v "$EXP02_WORK_HOST:/exp02_work" \
    -v "$REPO_DIR/config:/config" \
    -v "$CONTAINER_TMP:/tmp" \
    -e "JAVA_TOOL_OPTIONS=-Xmx8G" \
    -e "TINI_SUBREAPER=true" \
    -e "TMPDIR=/tmp" \
    -e "XDG_CACHE_HOME=/tmp/xdg-cache" \
    -e "MPLCONFIGDIR=/tmp/matplotlib" \
    -e "LC_ALL=C.UTF-8" \
    -e "LANG=C.UTF-8" \
    --entrypoint=/opt/conda/envs/orchestrator/bin/python3 \
    "$CORE_CONTAINER" \
    "${PY_ARGS[@]}"
