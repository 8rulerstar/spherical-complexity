#!/bin/zsh
# [explicit-c2] portable job queue (MacBook version, 2026-12-10).
# usage:  PY=/path/to/python3 ./run_queue.sh      (PY default: python3; needs numpy, scipy)
# Reads ../queue.txt lines "TAG|ENV|SCRIPT C_LO C_HI NC Q E1 P" (ENV like SIGN=-1 or '-'; '#' lines are skipped).
# For each line, top to bottom:
#   * ../logs/TAG.log contains "# DONE"            -> done, skip.
#   * ../logs/TAG.log exists without "# DONE"      -> incomplete (killed). It is renamed to TAG.partN.log (its completed
#     cbox lines stay valid: check_cover_c2.py reads every p{P}_near*/p{P}_far* log), the last unfinished cbox is discarded,
#     and the job is restarted on the remaining c-range [C_LO+(C_HI-C_LO)k/NC, C_HI] with NC-k boxes (k = completed cboxes).
#     (a log written in the last 15 minutes is treated as running and left alone.)
#   * no log                                       -> start.
# Start rule: at most MAXOWN (default 3) own cert jobs (cwd = this folder), total python processes < MAXPY (default 8),
# 1-min load < MAXLOAD (default 10). After a start, wait until the job's python shows in ps.
# Stop condition: every queue line has a DONE log, or a job failed (FAIL/Traceback in its log: reported, not retried),
# and no own cert job runs. Stop everything: pkill -f run_queue.sh, then kill own cert jobs (see EXPLICIT-C2.md 5).
HERE="$(cd "$(dirname "$0")" && pwd)"; cd "$HERE"
PY=${PY:-python3}; MAXOWN=${MAXOWN:-3}; MAXPY=${MAXPY:-8}; MAXLOAD=${MAXLOAD:-10}
LOGS="$HERE/../logs"; QUEUE="$HERE/../queue.txt"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
typeset -A RUN   # TAG -> pid of jobs started by this runner
own_jobs() { local n=0 p; for p in $(pgrep -f 'cert(near|far)_c.py'); do
  [[ "$(lsof -a -p $p -d cwd -Fn 2>/dev/null | grep '^n')" == "n$HERE" ]] && n=$((n+1)); done; echo $n; }
remaining_args() {  # $1 = old log, $2.. = script args; prints new args for the unfinished part
  "$PY" - "$@" <<'EOF'
import sys,re
from fractions import Fraction as F
log=sys.argv[1]; a=sys.argv[2:]; script=a[0]; lo,hi,nc=F(a[1]),F(a[2]),int(a[3])
k=sum(1 for l in open(log) if re.match(r'^cbox \d+ ',l))
new_lo=lo+(hi-lo)*k/nc
print(' '.join([script,str(new_lo),str(hi),str(nc-k)]+a[4:]))
EOF
}
echo "$(date '+%F %T') runner start (PY=$PY MAXOWN=$MAXOWN MAXPY=$MAXPY MAXLOAD=$MAXLOAD)"
while true; do
  next=""; pending=0
  while IFS='|' read -r tag envs cmd; do
    [[ -z "$tag" || "$tag" == \#* ]] && continue
    f="$LOGS/$tag.log"
    if [[ -e "$f" ]]; then
      grep -q '^# DONE' "$f" && continue
      grep -qE '^FAIL|Traceback' "$f" && continue          # failed: keep the log, do not retry
      [[ -n "${RUN[$tag]}" ]] && kill -0 ${RUN[$tag]} 2>/dev/null && { pending=1; continue; }   # running now
      [[ -n "$(find "$f" -mmin -15 2>/dev/null)" ]] && { pending=1; continue; }   # written in the last 15 min: maybe run by another runner, leave it
    fi
    pending=1; [[ -z "$next" ]] && next="$tag|$envs|$cmd"
  done < "$QUEUE"
  nown=$(own_jobs)
  if [[ -z "$next" ]]; then
    [[ $pending -eq 0 && $nown -eq 0 ]] && { echo "$(date '+%F %T') queue done"; exit 0; }
    sleep 30; continue
  fi
  npy=$(ps -Ao comm | grep -ciE 'python')
  l=$(sysctl -n vm.loadavg | awk '{print $2}')
  if [[ $nown -lt $MAXOWN && $npy -lt $MAXPY && $(echo "$l < $MAXLOAD" | bc) == 1 ]]; then
    IFS='|' read -r tag envs cmd <<< "$next"
    f="$LOGS/$tag.log"
    if [[ -e "$f" ]]; then   # incomplete earlier run: keep it as a part log, restart on the remaining c-range
      i=1; while [[ -e "$LOGS/$tag.part$i.log" ]]; do i=$((i+1)); done
      mv "$f" "$LOGS/$tag.part$i.log"
      cmd=$(remaining_args "$LOGS/$tag.part$i.log" ${=cmd})
      echo "$(date '+%F %T') resume $tag from $tag.part$i.log: $cmd"
    fi
    e=(); [[ "$envs" != "-" ]] && e=(${=envs})
    echo "# cmd: cd $HERE; env ${e[*]} OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 nohup $PY -u -B $cmd > ../logs/$tag.log 2>&1   (started $(date '+%F %T'), load1=$l, python procs=$npy)" > "$f"
    env ${e[@]} nohup "$PY" -u -B ${=cmd} >> "$f" 2>&1 &
    jp=$!; RUN[$tag]=$jp; echo "$(date '+%F %T') start $tag pid $jp load=$l"
    for i in {1..60}; do ps -p $jp -o comm= 2>/dev/null | grep -qi python && break; sleep 1; done
    sleep 5
  else
    sleep 30
  fi
done
