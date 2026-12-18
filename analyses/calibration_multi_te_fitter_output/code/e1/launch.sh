#!/bin/bash
# launch.sh <stdout_log> <script> [args]: starts an E1 job in its own session with the memory watcher (10 GB) and prints RSS after 20 s.
HERE="$(cd "$(dirname "$0")" && pwd)"; CAL="$(cd "$HERE/../.." && pwd)"
mkdir -p "$CAL/work/e1"; LOG="$1"; shift
setsid ${TIMEV:+/usr/bin/time -v} "$HERE/run_py.sh" "$@" > "$LOG" 2>&1 < /dev/null &
PID=$!
nohup <repo>/envs/reference/.venv/bin/python -I -B "$HERE/memwatch.py" "$PID" 10240 "$CAL/work/e1/mem.log" 30 > /dev/null 2>&1 &
echo "job pid $PID"; sleep 20
ps -o pid,ppid,ni,rss,etime,cmd --ppid $PID -p $PID | cut -c1-150
