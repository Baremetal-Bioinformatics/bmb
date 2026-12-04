#!/usr/bin/env bash
# Lane wave: one studio_lane.sh run at a time, each under its own timeout; re-reads the plan per run.
# Plan line: <name> <stage> <arm> [KEY=VALUE ...]; lines starting with # are skipped.
# A run whose directory already exists is never re-run (the lane refuses it); stops if disk < 400 GiB.
set -uo pipefail
L=${L:-$HOME/omics/runs/lanes-20261202}; PLAN=${1:-$L/wave1.txt}
BEST=(NOMICS_GPU_SEED=1 NOMICS_GPU_EXTEND=fused NOMICS_FOLLOW_CHUNKS=3 NOMICS_GPU_EXTEND_CPU_LANES=2 NOMICS_GPU_RESCUE_SHARE=1.0)
echo "$(date "+%F %T") wave start $(basename $PLAN)" >> $L/wave.log
i=0
while :; do
  i=$((i+1)); line=$(grep -v "^#" $PLAN | grep . | sed -n "${i}p"); [[ -z $line ]] && break
  read -r name stage arm extra <<<"$line"
  if [[ -e $L/$name ]]; then echo "$(date "+%F %T") skip $name (exists)" >> $L/wave.log; continue; fi
  free=$(df -g "$HOME" | awk "NR==2{print \$4}")
  if (( free < 400 )); then echo "$(date "+%F %T") STOP: only ${free} GiB free before $name" >> $L/wave.log; exit 1; fi
  echo "$(date "+%F %T") start $name ($stage $arm ${extra:-})" >> $L/wave.log
  timeout 5400 env "${BEST[@]}" ${extra:-} POWER=1 bash $HOME/omics/bin/studio_lane.sh $stage $arm $L/$name > $L/$name.out 2>&1
  rc=$?
  echo "$(date "+%F %T") end $name exit=$rc :: $(head -1 $L/$name/summary.txt 2>/dev/null | cut -c1-260) :: $(tail -1 $L/$name/summary.txt 2>/dev/null)" >> $L/wave.log
done
echo "$(date "+%F %T") wave done $(basename $PLAN)" >> $L/wave.log
