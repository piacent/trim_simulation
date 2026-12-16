#!/bin/bash
# Runs the TRIM jobs listed in trim_runs/queue.txt (written by 02_make_trim_jobs.py), several at a time,
# each in its own container without network access.
#   trim_docker/run_queue.sh [JOBS_AT_A_TIME]        default 8; use about the number of CPU cores
# Each job reads trim_runs/<job>/TRIM.IN and leaves its output files in the same folder.
# Time under emulation on an 8-core ARM laptop: about 5 hours per 30,000 ions of each species (27 jobs).
B="$(cd "$(dirname "$0")/.." && pwd)"
run_one() {
  docker run --rm --init --name "trim_$1" --platform linux/386 --network none \
    -v "$2/trim_runs/$1:/out" -v "$2/trim_docker/run_trim.sh:/run_trim.sh:ro" srim-ready:1 bash /run_trim.sh \
    >/dev/null 2>"$2/trim_runs/$1/docker.err"
  echo "$(date +%H:%M:%S) $1 finished" >> "$2/trim_runs/queue.log"
}
export -f run_one
xargs -P "${1:-8}" -I{} bash -c 'run_one "$0" "$1"' {} "$B" < "$B/trim_runs/queue.txt"
