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

echo "validation: $COHORT ($TITLE), scripts $(git -C "$VDIR" rev-parse --short HEAD), pipeline ${REV:0:7}, $(date)"
nextflow run Julio92-C/pneuma -r "$REV" \
    -profile singularity -c "$VDIR/lib/myriad_node.config" \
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
