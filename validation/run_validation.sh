#!/bin/bash
# PNEUMA v0.4.0 validation on a Slurm cluster. One entry point per cohort:
#
#   bash validation/run_validation.sh <cohort> check     login node: is everything in place? (seconds; changes nothing
#                                                         except writing the run's params file and, for hospital,
#                                                         rebuilding its samplesheet)
#   bash validation/run_validation.sh <cohort> submit    check, then sbatch one whole-node job (refuses if check fails)
#   bash validation/run_validation.sh <cohort> verify    PASS / FAIL against cohorts/<cohort>.expect (also run by the
#                                    [--log <job .o>]     job when the pipeline ends)
#   bash validation/run_validation.sh <cohort> table     the four-environment numbers for the write-up (aggregate only;
#                                                         split by TABLE_SPLIT of the cohort's .conf, if set)
#
# Cohorts: cohorts/*.conf (settings) + cohorts/*.expect (expected values). Paths: site.conf (git-ignored; copy
# site.conf.example). Every step adds a line to validation_log.tsv: date, cohort, step, scripts commit, pipeline
# revision, result, detail.
set -uo pipefail
VDIR=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
COHORT=${1:-}
STEP=${2:-}
shift 2 2>/dev/null || true

usage() {
    sed -n '2,15p' "$0" | sed 's/^# \{0,1\}//'
    echo "cohorts: $(cd "$VDIR/cohorts" && ls *.conf 2>/dev/null | sed 's/\.conf$//' | tr '\n' ' ')"
    exit 2
}
[ -n "$COHORT" ] && [ -f "$VDIR/cohorts/$COHORT.conf" ] || usage
case "$STEP" in check|submit|verify|table) ;; *) usage ;; esac
SITE=${VALIDATION_SITE:-$VDIR/site.conf}            # VALIDATION_SITE / VALIDATION_LOG: for tests
VLOG=${VALIDATION_LOG:-$VDIR/validation_log.tsv}
if [ ! -f "$SITE" ]; then
    echo "No $SITE: cp $VDIR/site.conf.example $VDIR/site.conf, then edit the paths and the email."
    exit 1
fi
source "$SITE"
source "$VDIR/cohorts/$COHORT.conf"

COMMIT=$(git -C "$VDIR" rev-parse --short HEAD 2>/dev/null || echo unknown)
[ -z "$(git -C "$VDIR" status --porcelain -- . 2>/dev/null)" ] || COMMIT="$COMMIT+local-edits"   # changed or new, uncommitted files
PARAMS="$RUN_DIR/validation/params_${COHORT}.yaml"
log_step() {   # result detail
    printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\n' "$(date '+%F %T')" "$COHORT" "$STEP" "$COMMIT" "${REV:0:7}" "$1" "$2" \
        >> "$VLOG"
}

write_params() {
    mkdir -p "$RUN_DIR/validation"
    cat > "$PARAMS" <<EOF
# Written by validation/run_validation.sh $COHORT ($COMMIT, $(date '+%F %T')): edit cohorts/$COHORT.conf or site.conf, not this file
input:                   "$SAMPLESHEET"
outdir:                  "$RUN_DIR/$OUTDIR"
db_dir:                  "$DB_DIR"
kraken2_db:              "$KRAKEN2_DB"
bracken_read_length:     300
host_index:              "$HOST_INDEX"
taxdump:                 "$TAXDUMP"
abricate_db:             "$ABRICATE_DB"
genomad_db:              "$GENOMAD_DB"
meridian_metadata:       "$METADATA"
$PARAMS_EXTRA
EOF
}

do_check() {
    local problems=()
    echo "== check: $COHORT ($TITLE), scripts $COMMIT, pipeline ${REV:0:7}"
    type module >/dev/null 2>&1 || source /usr/share/lmod/lmod/init/bash 2>/dev/null || source /etc/profile.d/modules.sh 2>/dev/null
    for m in ${MODULES:-}; do module load "$m" 2>/dev/null || true; done
    command -v sbatch >/dev/null || problems+=("no sbatch: not on a Slurm login node")
    command -v singularity >/dev/null || problems+=("no singularity command (expected after: module load ${MODULES:-apptainer})")
    command -v python3 >/dev/null || problems+=("no python3")
    command -v nextflow >/dev/null || problems+=("no nextflow on PATH (expected e.g. ~/bin/nextflow)")
    if [ -x "$JAVA17/bin/java" ]; then
        local jv; jv=$("$JAVA17/bin/java" -version 2>&1 | head -1)
        echo "$jv" | grep -Eq 'version "(1[7-9]|[2-9][0-9])' || problems+=("JAVA17=$JAVA17 is not Java 17+: $jv")
    else
        problems+=("no Java at $JAVA17/bin/java (expected OpenJDK 17+: conda create -y -p $JAVA17 -c conda-forge openjdk=17)")
    fi
    [ -d "$RUN_DIR" ] || problems+=("RUN_DIR $RUN_DIR does not exist (site.conf)")
    [ -n "${MAIL:-}" ] && [ "${MAIL:-}" != "you@example.org" ] || problems+=("MAIL not set in site.conf")

    if [ -n "${BUILD_SAMPLESHEET:-}" ] && [ -d "$RUN_DIR" ]; then
        echo "-- building the samplesheet"
        # eval, not plain expansion: a cohort's builder line carries quoted regexes (build_ena_samplesheet.py)
        eval "$BUILD_SAMPLESHEET" || problems+=("samplesheet builder failed (output above)")
    fi
    if [ -d "$RUN_DIR" ]; then
        write_params
        echo "-- inputs ($PARAMS)"
        python3 "$VDIR/lib/check_inputs.py" "$PARAMS" ${SAMPLESHEET_MD5:+--samplesheet-md5 "$SAMPLESHEET_MD5"} ${METADATA_MD5:+--metadata-md5 "$METADATA_MD5"} \
            || problems+=("inputs not ready (list above)")
    fi

    echo "-- pipeline revision ${REV:0:7}"
    if command -v nextflow >/dev/null && [ -x "$JAVA17/bin/java" ]; then
        if NXF_JAVA_HOME="$JAVA17" nextflow pull Julio92-C/pneuma -r "$REV" >/dev/null 2>&1; then
            echo "pulled (or already there)"
        elif [ -d "$HOME/.nextflow/assets/.repos/Julio92-C/pneuma/clones/$REV" ] \
             || git -C "$HOME/.nextflow/assets/Julio92-C/pneuma" cat-file -e "$REV^{commit}" 2>/dev/null; then
            echo "pull failed (no internet here?), but the revision is already downloaded"
        else
            problems+=("pipeline revision $REV not downloaded and nextflow pull failed: run check on a login node (internet)")
        fi
    fi

    if [ ${#problems[@]} -gt 0 ]; then
        echo "== NOT READY ($COHORT): ${#problems[@]} problem(s)"
        printf '  - %s\n' "${problems[@]}"
        log_step NOT_READY "${problems[0]}"
        return 1
    fi
    echo "== READY ($COHORT): bash $VDIR/run_validation.sh $COHORT submit"
    log_step READY "$PARAMS"
    return 0
}

do_submit() {
    do_check || { echo "Not submitted: fix the problems above."; exit 1; }
    STEP=submit
    if squeue -h -u "$USER" -n "pneuma_$COHORT" 2>/dev/null | grep -q .; then
        echo "A job named pneuma_$COHORT is already queued or running (squeue -u $USER): not submitting a second one."
        log_step REFUSED "already queued"
        exit 1
    fi
    local id
    id=$(sbatch --parsable \
        --job-name="pneuma_$COHORT" --nodes=1 --ntasks=1 --cpus-per-task="$CPUS" --mem="$MEM" --time="$TIME" \
        --gres="tmpfs:$TMPFS" --chdir="$RUN_DIR" --output="$RUN_DIR/pneuma_$COHORT.o%j" \
        --mail-type=BEGIN,END,FAIL --mail-user="$MAIL" \
        --export="ALL,VDIR=$VDIR,COHORT=$COHORT,PARAMS=$PARAMS,VALIDATION_SITE=$SITE,VALIDATION_LOG=$VLOG" "$VDIR/lib/job.sh") \
        || { log_step FAILED "sbatch refused"; echo "sbatch refused the job (message above)"; exit 1; }
    echo "submitted job $id: $RUN_DIR/pneuma_$COHORT.o$id"
    echo "  follow:  squeue -u $USER   |   tail -f $RUN_DIR/pneuma_$COHORT.o$id"
    echo "  the job runs verify at the end; the PASS / FAIL table goes to $RUN_DIR/validation/"
    log_step SUBMITTED "job $id"
}

do_verify() {
    local log=""
    if [ "${1:-}" = "--log" ]; then log=${2:-}; fi
    if [ -z "$log" ]; then
        for g in ${LOG_GLOB:-pneuma_$COHORT.o*}; do
            local newest; newest=$(cd "$RUN_DIR" && ls -t $g 2>/dev/null | head -1)
            [ -n "$newest" ] && { log="$RUN_DIR/$newest"; break; }
        done
    fi
    mkdir -p "$RUN_DIR/validation"
    local out="$RUN_DIR/validation/verify_${COHORT}_$(date +%F_%H%M).txt"
    {
        echo "validation: $COHORT ($TITLE) | scripts $COMMIT | pipeline ${REV:0:7} | $(date '+%F %T')"
        python3 "$VDIR/lib/verify.py" "$RUN_DIR/$OUTDIR" "$VDIR/cohorts/$COHORT.expect" ${log:+--log "$log"}
    } | tee "$out"
    local rc=${PIPESTATUS[0]}
    local verdict; verdict=$(grep -E '^VALIDATION (PASSED|FAILED)' "$out" | head -1)
    echo "written: $out"
    log_step "${verdict:-UNKNOWN}" "$out"
    return "$rc"
}

do_table() {
    mkdir -p "$RUN_DIR/validation"
    local out="$RUN_DIR/validation/environment_${COHORT}.tsv"
    python3 "$VDIR/lib/environment_table.py" "$RUN_DIR/$OUTDIR" "$COHORT" ${TABLE_SPLIT:+"$METADATA" "$TABLE_SPLIT"} | tee "$out"
    local rc=${PIPESTATUS[0]}
    echo "written: $out"
    log_step "$([ "$rc" = 0 ] && echo TABLE || echo ERROR)" "$out"
    return "$rc"
}

case "$STEP" in
    check) do_check ;;
    submit) do_submit ;;
    verify) do_verify "$@" ;;
    table) do_table ;;
esac
