#!/bin/bash -l
# One validation cohort as one Slurm job. Submitted by `run_validation.sh <cohort> submit`, which passes the
# resources on the sbatch line and VDIR / COHORT / PARAMS in the environment: do not sbatch this file directly.
set -uo pipefail
: "${VDIR:?submit with run_validation.sh}" "${COHORT:?}" "${PARAMS:?}"
source "${VALIDATION_SITE:-$VDIR/site.conf}"
source "$VDIR/cohorts/$COHORT.conf"
type module >/dev/null 2>&1 || source /usr/share/lmod/lmod/init/bash 2>/dev/null || source /etc/profile.d/modules.sh 2>/dev/null
for m in ${MODULES:-}; do module load "$m" 2>/dev/null || true; done
export NXF_JAVA_HOME="$JAVA17" NXF_SINGULARITY_CACHEDIR="$SINGULARITY_CACHE" NXF_OPTS='-Xms1g -Xmx4g'

# Apptainer assembles each image in a build dir under /run/user/$UID by default. systemd creates that for a
# login session but not for a batch job, and sbatch passes the submitting environment in, so the path points
# at a directory the node does not have: the first image pull downloads every layer and then fails with
# "failed to create build parent dir". Build in the job's own local scratch (--gres=tmpfs sets $TMPDIR) and
# keep the OCI blobs beside the .img files on Scratch rather than in the $HOME quota.
if [ -n "${XDG_RUNTIME_DIR:-}" ] && [ ! -d "${XDG_RUNTIME_DIR:-}" ]; then
    unset XDG_RUNTIME_DIR                         # inherited from the login node, absent in the job
fi
export APPTAINER_TMPDIR="${TMPDIR:-$RUN_DIR}/apptainer" APPTAINER_CACHEDIR="$SINGULARITY_CACHE/oci"
export SINGULARITY_TMPDIR="$APPTAINER_TMPDIR" SINGULARITY_CACHEDIR="$APPTAINER_CACHEDIR"
mkdir -p "$APPTAINER_TMPDIR" "$APPTAINER_CACHEDIR"

echo "validation: $COHORT ($TITLE), scripts $(git -C "$VDIR" rev-parse --short HEAD), pipeline ${REV:0:7}, $(date)"
echo "images: cache $NXF_SINGULARITY_CACHEDIR, apptainer build dir $APPTAINER_TMPDIR, blobs $APPTAINER_CACHEDIR"
nextflow run Julio92-C/pneuma -r "$REV" \
    -profile singularity -c "$VDIR/lib/node.config" \
    -params-file "$PARAMS" \
    -work-dir "$RUN_DIR/$WORK_DIR" \
    -resume
rc=$?
echo "nextflow exit code: $rc"

# PASS / FAIL table against cohorts/$COHORT.expect, also written to $RUN_DIR/validation/
bash "$VDIR/run_validation.sh" "$COHORT" verify --log "$RUN_DIR/pneuma_${COHORT}.o${SLURM_JOB_ID:-0}"
vrc=$?
[ $rc -ne 0 ] && exit $rc
exit $vrc
