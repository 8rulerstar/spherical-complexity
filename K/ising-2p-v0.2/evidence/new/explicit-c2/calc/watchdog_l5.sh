#!/bin/zsh
# [explicit-c2] watchdog for p4_far_l5 (pid given as $1): if logs/p4_far_l5.log has no cbox line by 12:30 KST 2026-12-10, kill it and note it in the log.
# Ends when the job ends or after the kill.
PID=$1; LOG=../logs/p4_far_l5.log
cd "$(dirname "$0")"
while kill -0 $PID 2>/dev/null; do
  if [[ $(date +%H%M) -ge 1230 ]]; then
    grep -q '^cbox 0' $LOG || { kill $PID; echo "# KILLED by watchdog_l5.sh $(date '+%F %T'): no cbox line by 12:30 (last strip did not finish). No certified result." >> $LOG; }
    exit 0
  fi
  sleep 60
done
