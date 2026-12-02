#!/bin/bash

#SBATCH --job-name=cuda-job
#SBATCH --partition=rtx2080
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --gres=gpu:rtx2080ti:1
#SBATCH --time=00:30:00
#SBATCH --output=slurm-%x-%j.out

set -euo pipefail

# ==========================================
# Project configuration
# ==========================================

PROJECT_DIR="${SLURM_SUBMIT_DIR}"
EXECUTABLE="${EXECUTABLE:?EXECUTABLE not specified}"
ARGS="${ARGS:-}"
PROFILE="${PROFILE:-none}"
NCU_SET="${NCU_SET:-basic}"

EXECUTABLE_PATH="$PROJECT_DIR/bin/$EXECUTABLE"

# ==========================================
# Apptainer configuration
# ==========================================

SCRATCH="/scratch.hpc/rocco.deieso/elaborazione-accelerata"

IMAGE="$SCRATCH/images/cuda-13.1.1-devel-ubuntu24.04.sif"
NSIGHT_SANDBOX="$SCRATCH/nsight-systems/sandbox"

NSYS_BIN="/opt/nvidia/nsight-systems-cli/2026.6.1/target-linux-x64/nsys"
NCU_BIN="/opt/nvidia/nsight-compute/2026.3.0/ncu"

# ==========================================
# Environment
# ==========================================

export APPTAINER_CACHEDIR="$SCRATCH/cache"
export APPTAINER_TMPDIR="$SCRATCH/tmp"

mkdir -p \
    "$PROJECT_DIR/results/output" \
    "$PROJECT_DIR/results/nsys" \
    "$PROJECT_DIR/results/ncu" \
    "$APPTAINER_CACHEDIR" \
    "$APPTAINER_TMPDIR"

cd "$PROJECT_DIR"

# ==========================================
# Validation
# ==========================================

echo "===== CUDA JOB ====="
echo "Node: $(hostname)"
echo "Job ID: $SLURM_JOB_ID"
echo "Project: $PROJECT_DIR"
echo "Executable: $EXECUTABLE"
echo "Arguments: ${ARGS:-none}"
echo "Profile: $PROFILE"

if [[ "$PROFILE" == "ncu" || "$PROFILE" == "all" ]]; then
    echo "NCU set: $NCU_SET"
fi

echo ""

if [[ ! -x "$EXECUTABLE_PATH" ]]; then
    echo "Error: executable not found: $EXECUTABLE_PATH"
    exit 1
fi

if [[ ! -f "$IMAGE" ]]; then
    echo "Error: CUDA image not found: $IMAGE"
    exit 1
fi

if [[ ! -d "$NSIGHT_SANDBOX" ]]; then
    echo "Error: Nsight sandbox not found: $NSIGHT_SANDBOX"
    exit 1
fi

case "$PROFILE" in
    none|nsys|ncu|all)
        ;;
    *)
        echo "Error: invalid PROFILE: $PROFILE"
        exit 1
        ;;
esac

# ==========================================
# Program arguments
# ==========================================

PROGRAM_ARGS=()

if [[ -n "$ARGS" ]]; then
    read -r -a PROGRAM_ARGS <<< "$ARGS"
fi

# ==========================================
# Apptainer wrappers
# ==========================================

apptainer_cuda() {
    apptainer exec --nv \
        --bind "$PROJECT_DIR:$PROJECT_DIR" \
        --pwd "$PROJECT_DIR" \
        "$IMAGE" "$@"
}

apptainer_nsight() {
    apptainer exec --nv \
        --bind "$PROJECT_DIR:$PROJECT_DIR" \
        --pwd "$PROJECT_DIR" \
        "$NSIGHT_SANDBOX" "$@"
}

# ==========================================
# Execution modes
# ==========================================

run_normal() {
    echo "===== NORMAL EXECUTION ====="

    apptainer_cuda \
        "$EXECUTABLE_PATH" "${PROGRAM_ARGS[@]}"
}

run_nsys() {
    local REPORT="$PROJECT_DIR/results/nsys/${EXECUTABLE}_${SLURM_JOB_ID}"

    echo "===== NSIGHT SYSTEMS ====="

    apptainer_nsight "$NSYS_BIN" profile \
        --trace=cuda,nvtx,osrt \
        --output="$REPORT" \
        "$EXECUTABLE_PATH" "${PROGRAM_ARGS[@]}"
}

run_ncu() {
    local REPORT="$PROJECT_DIR/results/ncu/${EXECUTABLE}_${SLURM_JOB_ID}"

    echo "===== NSIGHT COMPUTE ====="

    apptainer_nsight "$NCU_BIN" \
        --set "$NCU_SET" \
        -o "$REPORT" \
        "$EXECUTABLE_PATH" "${PROGRAM_ARGS[@]}"
}

# ==========================================
# Dispatch
# ==========================================

case "$PROFILE" in
    none)
        run_normal
        ;;
    nsys)
        run_nsys
        ;;
    ncu)
        run_ncu
        ;;
    all)
        run_nsys
        run_ncu
        ;;
esac

echo ""
echo "===== JOB COMPLETED ====="
