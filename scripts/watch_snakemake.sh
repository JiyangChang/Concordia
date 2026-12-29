#!/usr/bin/env bash
# Watch a Snakemake main process on SLURM and warn when it seems stuck: its log has not changed for a while although
# none of its step jobs is running (seen once with Snakemake 8.18.2 + SLURM plugin 2.6.0: the main process hung for
# three days after a step job had finished, without any error; cause unknown).
#
#   bash scripts/watch_snakemake.sh <main-process log> [main job ID] [hours without change, default 6] [check every N min, default 30]
#   e.g. on the login node:  nohup bash concordia/scripts/watch_snakemake.sh logs/snakemake_123456.log 123456 > watch.log 2>&1 &
# Step jobs are recognised by their job name, which is the "SLURM run ID" in the main log; other jobs of the user do
# not count. If the log has no run ID, all jobs of the user except the main job ID are counted.
# The condition must hold in 3 checks in a row, WATCH_RECHECK seconds (default 300) apart: just after a long job has
# ended the log is old and no job is running until the main process registers the end (about a minute).
#
# It only reports (stdout, and mail to $WATCH_MAIL if set and `mail` exists); recovery is manual, see
# docs/deployment_guide.md (section 8): cancel the main job, check .snakemake/incomplete, --unlock, resubmit.
set -uo pipefail
LOG=${1:?"usage: watch_snakemake.sh <main-process log> [main job ID] [hours] [interval minutes]"}
MAIN=${2:-none}
HOURS=${3:-6}
EVERY=${4:-30}
RECHECK=${WATCH_RECHECK:-300}
warned=0
hits=0

count_jobs() {    # $1 = state; prints the number of step jobs, or "?" when squeue fails (then never warn)
    local id out
    id=$(grep -oE "SLURM run ID: [^ ]+" "$LOG" | tail -n 1 | awk '{print $4}')
    if [ -n "$id" ]; then out=$(squeue -u "$USER" -h -t "$1" --name="$id" -o "%i" 2>/dev/null) || { echo "?"; return; }
    else out=$(squeue -u "$USER" -h -t "$1" -o "%i" 2>/dev/null) || { echo "?"; return; }; fi
    printf '%s\n' "$out" | grep -v '^$' | grep -vxc "$MAIN" || true
}

while true; do
    if [ ! -e "$LOG" ]; then echo "[$(date '+%F %T')] $LOG does not exist"; exit 1; fi
    if tail -n 5 "$LOG" | grep -qE "steps \(100%\) done|Nothing to be done|^exit=|Exiting because"; then
        echo "[$(date '+%F %T')] the workflow has ended: $(tail -n 1 "$LOG")"; exit 0
    fi
    age=$(( $(date +%s) - $(stat -c %Y "$LOG") ))
    if [ "$age" -ge $(( HOURS * 3600 )) ] && [ "$(count_jobs RUNNING)" = 0 ]; then
        hits=$(( hits + 1 ))
        if [ "$hits" -ge 3 ]; then
            msg="[$(date '+%F %T')] WARNING: $LOG unchanged for $(( age / 3600 )) h and no step job is running (pending: $(count_jobs PENDING)). \
If nothing is pending either, the main process may be stuck: see docs/deployment_guide.md, section 8."
            echo "$msg"
            if [ "$warned" -eq 0 ] && [ -n "${WATCH_MAIL:-}" ] && command -v mail > /dev/null; then
                echo "$msg" | mail -s "Concordia: main process may be stuck" "$WATCH_MAIL"
            fi
            warned=1
        else
            sleep "$RECHECK"; continue
        fi
    else
        hits=0
        warned=0
    fi
    sleep $(( EVERY * 60 ))
done
