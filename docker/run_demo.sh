#!/usr/bin/env bash
# Headless demo for pmm_uav_planner (RAL 2024, Teissing et al.).
#  1) upstream example: ./main config/planner/planner_config.yaml config/waypoints/race.yaml
#  2) upstream plotting scripts rendered to PNG (Agg backend) in /out
#  3) benchmark of the 5 paper maps (Table I PMMGD, Table II ablation) for the HEAD build and for the
#     paper-era build (commit 3b247c8), with an independent check of each sampled trajectory
#     (all waypoints passed, thrust norm |a-g| <= a_max, speed <= v_max)
#  4) comparison with the paper's tables
# PASS = upstream example runs, plots rendered, every HEAD trajectory passes the independent check,
#        and paper-era LTD durations are within 3 % of Table II.
set -u
cd /pmm
OUT=${OUT:-/out}; mkdir -p "$OUT" scripts/trajectory_data
AMAX=34.32; G=9.8066; VMAX=90.0
fail=0

echo "=============== [demo] 1) upstream example (race map) ==============="
./build/main config/planner/planner_config.yaml config/waypoints/race.yaml | tee "$OUT/main_race.log" || fail=1
grep -q "Optimized trajectory duration" "$OUT/main_race.log" || fail=1
cp scripts/trajectory_data/sampled_trajectory.csv "$OUT/race_sampled_trajectory.csv"

echo "=============== [demo] 2) upstream plots ==============="
python3 docker/plot_headless.py scripts/plot_trajectory.py "$OUT/race_trajectory.png" "$OUT/race_sampled_trajectory.csv" || fail=1
python3 docker/plot_headless.py scripts/plot_profiles.py "$OUT/race_profiles.png" "$OUT/race_sampled_trajectory.csv" || fail=1

bench_set() {  # $1 = repo root with build/bench, $2 = tag; returns 1 if any independent check fails
  local root=$1 tag=$2 rc=0
  printf "%-13s %-9s %-5s %9s %10s %s\n" map mode grav Ts[s] ct[ms] check | tee "$OUT/bench_$tag.txt"
  for map in race eight cuboid slalom hypotrochoid; do
    for v in "equal g0" "ltd g0" "equal g" "ltd g" "ltd_drag g"; do
      set -- $v; local mode=$1 grav=$2
      local csv="$OUT/${tag}_${map}_${mode}_${grav}.csv"
      local line; line=$($root/build/bench $root/config/planner/planner_config.yaml $root/config/waypoints/$map.yaml $mode $grav "$csv" | grep BENCH)
      local gval=$G; [ "$grav" = g0 ] && gval=0
      local dflag=""; [ "$mode" = ltd_drag ] && dflag=drag
      local chk; chk=$(python3 docker/check_traj.py "$csv" $root/config/waypoints/$map.yaml $AMAX $gval $VMAX $dflag) || rc=1
      local Ts ct ic; Ts=$(sed -n 's/.* Ts=\([0-9.]*\).*/\1/p' <<<"$line"); ct=$(sed -n 's/.* ct_ms=\([0-9.]*\).*/\1/p' <<<"$line")
      ic=$(sed -n 's/.* check=\([A-Za-z]*\).*/\1/p' <<<"$line")
      printf "%-13s %-9s %-5s %9.2f %10.3f internal=%s %s\n" $map $mode $grav $Ts $ct "$ic" "$(sed 's/^CHECK //' <<<"$chk")" | tee -a "$OUT/bench_$tag.txt"
      rm -f "$csv"
    done
  done
  return $rc
}

echo "=============== [demo] 3a) benchmark, upstream HEAD build ==============="
echo "[demo] host load: $(cat /proc/loadavg)"
bench_set /pmm head || fail=1
echo "=============== [demo] 3b) benchmark, paper-era build (commit 3b247c8) ==============="
echo "[demo] host load: $(cat /proc/loadavg)"
bench_set /pmm_paper paper || echo "[demo] note: paper-era build has independent-check failures (not counted)"

echo "=============== [demo] 4) comparison with paper (Table I PMMGD / Table II, Ts in s) ==============="
python3 docker/compare_paper.py "$OUT/bench_head.txt" "$OUT/bench_paper.txt" | tee "$OUT/compare.txt"
[ "${PIPESTATUS[0]}" -eq 0 ] || fail=1

if [ $fail -eq 0 ]; then echo "[demo] RESULT: PASS"; else echo "[demo] RESULT: FAIL"; fi
exit $fail
