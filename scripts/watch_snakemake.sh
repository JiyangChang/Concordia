#!/usr/bin/env bash
# Watch a Snakemake main process on SLURM and warn when it seems stuck: its log has not changed for a while although
# none of its step jobs is running (seen once with Snakemake 8.18.2 + SLURM plugin 2.6.0: the main process hung for
# three days after a step job had finished, without any error; cause unknown).
#
#   bash scripts/watch_snakemake.sh <main-process log> [main job ID] [hours without change, default 6] [check every N min, default 30]
#   e.g. on the login node:  nohup bash concordia/scripts/watch_snakemake.sh logs/snakemake_123456.log 123456 > watch.log 2>&1 &
# The main job ID (when the main process itself runs as a SLURM job) is left out when counting running step jobs.
#
# It only reports (stdout, and mail to $WATCH_MAIL if set and `mail` exists); recovery is manual, see
# docs/deployment_guide.md (section 8): cancel the main job, check .snakemake/incomplete, --unlock, resubmit.
set -uo pipefail
LOG=${1:?"usage: watch_snakemake.sh <main-process log> [main job ID] [hours] [interval minutes]"}
MAIN=${2:-none}
HOURS=${3:-6}
EVERY=${4:-30}
warned=0
while true; do
    if [ ! -e "$LOG" ]; then echo "[$(date '+%F %T')] $LOG does not exist"; exit 1; fi
    if tail -n 5 "$LOG" | grep -qE "steps \(100%\) done|Nothing to be done|^exit=|Exiting because"; then
        echo "[$(date '+%F %T')] the workflow has ended: $(tail -n 1 "$LOG")"; exit 0
    fi
    age_h=$(( ( $(date +%s) - $(stat -c %Y "$LOG") ) / 3600 ))
    running=$(squeue -u "$USER" -h -t RUNNING -o "%i" 2>/dev/null | grep -vxc "$MAIN" || true)   # step jobs only
    pending=$(squeue -u "$USER" -h -t PENDING 2>/dev/null | wc -l)
    if [ "$age_h" -ge "$HOURS" ] && [ "$running" -eq 0 ]; then
        msg="[$(date '+%F %T')] WARNING: $LOG unchanged for ${age_h} h and no step job is running (pending: $pending). \
If nothing is pending either, the main process may be stuck: see docs/deployment_guide.md, section 8."
        echo "$msg"
        if [ "$warned" -eq 0 ] && [ -n "${WATCH_MAIL:-}" ] && command -v mail > /dev/null; then
            echo "$msg" | mail -s "Concordia: main process may be stuck" "$WATCH_MAIL"
        fi
        warned=1
    else
        warned=0
    fi
    sleep $(( EVERY * 60 ))
done
