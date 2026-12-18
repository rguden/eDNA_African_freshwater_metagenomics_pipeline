#!/bin/bash
# ===============================================================================
# Write one SLURM job per pipeline step from config/resources.tsv.
# Every job calls the pipeline: bash eDNA_African_freshwater_metagenomics_pipeline.sh -s <step>
#
#   bash generate_slurm_jobs.sh                     all steps in config/resources.tsv
#   bash generate_slurm_jobs.sh -s depth_match,singlem
#
# Column `array` of resources.tsv: sample = one task per library in $METADATA,
# pair = one task per standard/reduced pair, none = a single job, a number = that many tasks.
# Existing job files are never overwritten unless FORCE_REGENERATE=1.
# ===============================================================================
set -euo pipefail

PIPELINE_HOME=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
SELECTED_STEPS=""
while getopts 's:' opt; do
    case "$opt" in s) SELECTED_STEPS="$OPTARG" ;; *) echo "Usage: $0 [-s step1,step2]" >&2; exit 2 ;; esac
done

BASE="${BASE:-/staging/leuven/stg_00100/Rodgee/caves_data}"
PIPELINE="${PIPELINE_SCRIPT:-$PIPELINE_HOME/eDNA_African_freshwater_metagenomics_pipeline.sh}"
METADATA="${METADATA:-$BASE/metadata/biological_metadata.tsv}"
READS_DIR="${READS_DIR:-$BASE/concatenated_raw_reads}"
OUTPUT_DIR="${OUTPUT_DIR:-$BASE/output}"
RESOURCES_FILE="${RESOURCES_FILE:-$PIPELINE_HOME/config/resources.tsv}"
JOBDIR="${JOBDIR:-$PIPELINE_HOME/jobs}"
LOGDIR="${LOGDIR:-$PIPELINE_HOME/logs}"
ACCOUNT="${ACCOUNT:-l_fishgenomics_at_kul}"
CLUSTER="${CLUSTER:-wice}"
PARTITION="${PARTITION:-batch}"
MAX_PARALLEL="${MAX_PARALLEL:-10}"
PYTHON="${PYTHON:-python3}"
STAGING_ROOT="${STAGING_ROOT:-/staging/leuven/stg_00100/Rodgee}"
CONDA_SH="${CONDA_SH:-$STAGING_ROOT/miniforge3/etc/profile.d/conda.sh}"
ENV_ROOT="${ENV_ROOT:-$STAGING_ROOT/conda_envs}"

[[ "$MAX_PARALLEL" =~ ^[1-9][0-9]*$ && "$CLUSTER" =~ ^[A-Za-z0-9_-]+$ && "$PARTITION" =~ ^[A-Za-z0-9_-]+$ ]] || { echo "Invalid CLUSTER, PARTITION or MAX_PARALLEL" >&2; exit 2; }
[[ -s "$METADATA" && -s "$RESOURCES_FILE" && -s "$PIPELINE" ]] || { echo "Missing metadata, resources or pipeline" >&2; exit 1; }
awk -F '\t' 'NR>1 && NF && NF!=6 {print "Malformed resource row " NR > "/dev/stderr"; bad=1} END{exit bad}' "$RESOURCES_FILE"

META_PY="$PIPELINE_HOME/scripts/pipeline_meta.py"
NSAMPLES=$("$PYTHON" "$META_PY" --metadata "$METADATA" samples | wc -l)
NPAIRS=$("$PYTHON" "$META_PY" --metadata "$METADATA" pairs | wc -l)
(( NSAMPLES > 0 )) || { echo "Metadata contains no libraries" >&2; exit 1; }
"$PYTHON" "$META_PY" --metadata "$METADATA" samples | while read -r s; do
    [[ "$s" =~ ^[A-Za-z0-9][A-Za-z0-9._-]*$ ]] || { echo "Invalid library ID: $s" >&2; exit 1; }
done

IFS=',' read -r -a FILTER <<< "$SELECTED_STEPS"
is_selected() {
    [[ -z "$SELECTED_STEPS" ]] && return 0
    local requested
    for requested in "${FILTER[@]}"; do [[ "$1" == "$requested" ]] && return 0; done
    return 1
}
step_exists() {   # a step label, alone or in an a|b|c) pattern, at the start of a line
    grep -Eq "^([A-Za-z0-9_]+\|)*${1}(\|[A-Za-z0-9_]+)*\)" "$PIPELINE"
}

mkdir -p "$JOBDIR" "$LOGDIR"
while IFS=$'\t' read -r STEP ARRAY_KIND MEM TIME CPUS SETUP; do
    [[ -z "$STEP" || "$STEP" == step || "$STEP" == \#* ]] && continue
    is_selected "$STEP" || continue
    step_exists "$STEP" || { echo "Unknown resource step: $STEP" >&2; exit 1; }
    MEM="${MEM_OVERRIDE:-$MEM}"; TIME="${TIME_OVERRIDE:-$TIME}"; CPUS="${CPUS_OVERRIDE:-$CPUS}"
    [[ "$MEM" =~ ^[1-9][0-9]*[KMGTP]?$ && "$TIME" =~ ^([0-9]+-)?[0-9]+:[0-9]{2}:[0-9]{2}$ && "$CPUS" =~ ^[1-9][0-9]*$ ]] || { echo "Invalid resources: $STEP" >&2; exit 1; }
    case "$ARRAY_KIND" in
        sample) N_TASKS=$NSAMPLES ;;
        pair) N_TASKS=$NPAIRS ;;
        none) N_TASKS=0 ;;
        *) [[ "$ARRAY_KIND" =~ ^[1-9][0-9]*$ ]] || { echo "Invalid array column for $STEP: $ARRAY_KIND" >&2; exit 1; }
           N_TASKS=$ARRAY_KIND ;;
    esac
    ARRAY=""; SUFFIX='%j'
    if (( N_TASKS > 0 )); then ARRAY="#SBATCH --array=1-${N_TASKS}%${MAX_PARALLEL}"; SUFFIX='%A_%a'; fi
    JOBFILE="$JOBDIR/edna_${STEP}.slurm"
    if [[ -e "$JOBFILE" && "${FORCE_REGENERATE:-0}" != 1 ]]; then
        echo "Refusing to overwrite $JOBFILE; set FORCE_REGENERATE=1" >&2; exit 1
    fi
    TEMP_JOB=$(mktemp "$JOBDIR/.${STEP}.XXXXXX")
    cat > "$TEMP_JOB" <<EOF
#!/bin/bash -l
#SBATCH --job-name=edna_${STEP}
#SBATCH --account=${ACCOUNT}
#SBATCH --clusters=${CLUSTER}
#SBATCH --partition=${PARTITION}
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=${CPUS}
#SBATCH --mem=${MEM}
#SBATCH --time=${TIME}
${ARRAY}
#SBATCH --output=${LOGDIR}/${STEP}_${SUFFIX}.out
#SBATCH --error=${LOGDIR}/${STEP}_${SUFFIX}.err
set -euo pipefail
module --force purge
module load cluster/${CLUSTER}/batch
export PIPELINE_HOME=$(printf '%q' "$PIPELINE_HOME")
export STAGING_ROOT=$(printf '%q' "$STAGING_ROOT")
export CONDA_SH=$(printf '%q' "$CONDA_SH")
export ENV_ROOT=$(printf '%q' "$ENV_ROOT")
export PYTHON=$(printf '%q' "$PYTHON")
${SETUP}
export READS_DIR=$(printf '%q' "$READS_DIR")
export OUTPUT_DIR=$(printf '%q' "$OUTPUT_DIR")
export METADATA=$(printf '%q' "$METADATA")
export THREADS="\${SLURM_CPUS_PER_TASK:-${CPUS}}"
export OMP_NUM_THREADS=1
bash $(printf '%q' "$PIPELINE") -s ${STEP}
EOF
    bash -n "$TEMP_JOB"
    mv -- "$TEMP_JOB" "$JOBFILE"
    echo "Generated $JOBFILE (${ARRAY_KIND}; tasks: ${N_TASKS:-0})"
done < "$RESOURCES_FILE"
echo "Libraries: $NSAMPLES  pairs: $NPAIRS  (submit with: sbatch $JOBDIR/edna_<step>.slurm)"
