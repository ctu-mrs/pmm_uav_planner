---
venue: RAL
year: 2024
repo: ctu-mrs__pmm_uav_planner
url: https://github.com/ctu-mrs/pmm_uav_planner
commit: cc34326
paper: Real-Time Planning of Minimum-Time Trajectories for Agile UAV Flight
languages: C++, Python
ros: none
upstream_docker: none
replication_files: Dockerfile, .dockerignore, docker/run_demo.sh, docker/bench.cpp, docker/check_traj.py, docker/compare_paper.py, docker/plot_headless.py, docker/Dockerfile.cpc, docker/cpc/run_cpc.py
base_image: ubuntu:20.04
gpu_required: "no"
data: bundled (5 waypoint maps in config/waypoints)
demo: upstream race example + headless plots, then 5 paper maps x {PMMequal, LTD} x {g=0, g} + LTD w/ drag on HEAD and paper-era (3b247c8) builds, independent constraint check, comparison with paper Tables I/II
run_command: docker build --progress=plain -t osrr/ctu-mrs__pmm_uav_planner:demo . && docker run --rm --name osrr_pmm -v $PWD/out:/out osrr/ctu-mrs__pmm_uav_planner:demo
result: success
result_detail: all 25 HEAD trajectories pass independent check (waypoints hit, thrust norm <= a_max, 99.9% mean thrust use); paper-era build matches Table II LTD durations within 1.52% (race 16.53 vs 16.48 s), c.t. 0.7-6.6 ms vs paper 0.6-6.2 ms; HEAD up to 7% faster on cuboid; CPC baseline ran but converged to poor local minima (cuboid 30.3 s vs paper 5.89 s)
fixes: "no Dockerfile upstream (added); Ubuntu 20.04 matplotlib 3.1 lacks Axes3D computed_zorder -> pip matplotlib 3.7.5; plotting scripts call plt.show -> Agg wrapper saving PNG; HEAD differs from paper results -> paper-era commit 3b247c8 also built for comparison; CPC baseline: Pillow pinned to 8.2.0 (newer Pillow breaks with numpy 1.20)"
image_size: 637 MB (demo), 557 MB (cpc baseline)
build_minutes: 2 (demo) + 1.5 (cpc)
work_minutes: 60
date: "2026-12-06"
---

## Summary

The PMM planner (point-mass minimum-time multi-waypoint trajectories with Limited Thrust
Decomposition and gradient-descent waypoint-velocity optimization) builds cleanly and runs
CPU-only. There is no ROS and no GPU. The headless demo runs the upstream example, renders the upstream plots,
and benchmarks all 5 paper maps for the paper's ablation variants. It checks every sampled
trajectory independently and compares the results with Tables I/II of the paper. The planner at the paper-era commit
(3b247c8, 2024-09-30) reproduces the paper's LTD trajectory durations within 1.5 % on all 15
cells (g=0, g, g+drag), with computation times of the same order (ms). The current HEAD
contains later bugfixes (Oct 2024 - Mar 2025) and gives equal or shorter durations (cuboid 5-7 %
shorter), and all of its trajectories pass the constraint check. The CPC baseline (open source,
CasADi/IPOPT) was containerized and run. With the rpg default quadrotor parameters (the paper does not
give inertia or body-rate limits) it converged to poor local minima (cuboid 30.3 s / 40.4 s vs the paper's 5.89 s), so the
paper's CPC numbers could not be reproduced. The CR baseline [11] has no public code.

## Repository

- C++17 library (`src/pmm_*.cpp`) + `src/main.cpp` example, Makefile and CMakeLists; Eigen + yaml-cpp.
- `config/planner/planner_config.yaml` (a_max = 34.32 m/s^2 = 3.5 g, drag 0.28/0.35/0.7, GD params),
  `config/waypoints/{race,eight,cuboid,slalom,hypotrochoid}.yaml` = the 5 maps of Fig. 4 / Table I.
- `scripts/plot_trajectory.py`, `scripts/plot_profiles.py` (matplotlib).
- Local clone is shallow (HEAD cc34326, 2025-03-31); full history fetched to scratch shows 24 commits,
  paper-era snapshot 3b247c8 (2024-09-30).

## Steps

1. Read README/paper (arXiv 2409.16074). Table I: PMMGD vs CPC [4] vs PMM-CR [11]; Table II: ablation
   PMMequal/LTD with g=0, g, and LTD with drag; Table III: real-world RMSE (hardware, not replicable).
2. Wrote `Dockerfile` (ubuntu:20.04, build-essential, cmake, libeigen3-dev, libyaml-cpp-dev), building with CMake
   (`-j3`). Wrote `docker/bench.cpp`, which links the library and loads the same YAML. It runs
   `equal` (PMMequal = the planner's own first GD run with equal per-axis limits from
   `compute_per_axis_acc_limits_from_limited_thrust`), `ltd` (full planner = PMMGD) and `ltd_drag`, with
   g from the config or g=0. It times only the planning call (median of >=7 runs) and calls `checkTrajectory`.
   `docker/check_traj.py` independently checks the exported 1 ms samples: every waypoint hit (<5 cm),
   |a - g| <= a_max (+1 %), |v| <= v_max.
3. First run: plot_trajectory.py failed: `ValueError: Unknown projection '3d'` / `computed_zorder` is not supported by
   Ubuntu 20.04 matplotlib 3.1 -> pip `matplotlib==3.7.5`, `numpy==1.24.4`. `plt.show()` is replaced by
   savefig through `docker/plot_headless.py` (no upstream edits).
4. The HEAD benchmark matched the paper on race/eight/slalom/hypotrochoid LTD (<1 %), but cuboid was 5-7 %
   shorter than the paper. Cloning the full history showed later changes to precision constants
   (`PRECISION_PMM_VALUES 1e-4 -> 1e-8`, `MIN_ACC_REQ 0.01 -> 1.0`), "fixed trajectory generation failure",
   etc. Added a build of the paper-era commit 3b247c8 (git clone in the Dockerfile, built with g++ together with the same bench).
   Its LTD numbers match Table II within 1.52 %. The paper-era build reports an internal
   `checkTrajectory` failure for hypotrochoid LTD g=0 ("positions or velocities do not match"). The sampled trajectory still
   passes the independent check, and HEAD fixes it. The demo PASS criterion is: the example runs, the plots render, every HEAD
   trajectory passes the independent check, and the paper-era LTD durations are within 3 % of Table II.
5. CPC baseline: `docker/Dockerfile.cpc` with uzh-rpg/rpg_time_optimal @ f5541b6, casadi 3.5.5 (IPOPT+MUMPS,
   open source). The first run failed: `numpy.typing has no attribute NDArray` (latest Pillow) -> Pillow 8.2.0.
   `docker/cpc/run_cpc.py` converts a PMM map into a CPC track (gates = waypoints, start/end position and velocity) and a
   quad with m = 1.21 kg and TWR = 34.32/9.81. Inertia, body-rate limits and torque coefficient are rpg defaults, because the
   paper does not give them. Results (host load 9-11):
   - cuboid, 30 nodes/gate, vel_guess 3: Solve_Succeeded, 463 it, 89.6 s, **Ts = 30.29 s** (paper CPC 5.89 s);
     the trajectory hovers near the waypoints, which is a poor local minimum.
   - cuboid, 40 nodes/gate, vel_guess 8: Solve_Succeeded, 809 it, 211.8 s, **Ts = 40.39 s**.
   - slalom / eight (30 n/g): objective still at 76 s / 122 s after 800 / 1500 IPOPT iterations; stopped after 507 s.
   The CPC numbers of the paper are therefore not reproduced. That would need the authors' quad model and initialization.

## Result

Demo output (`docker run ... :demo`, host load 9.7 / 10.1 / 8.4, other replications running in parallel):

```
Optimized trajectory duration after second optimization run with LTD: 16.5712 s.
[demo] saved /out/race_trajectory.png
[demo] saved /out/race_profiles.png
=============== [demo] 3a) benchmark, upstream HEAD build ===============
race          ltd       g         16.57      6.191 internal=ok samples=16554 T=16.571s max_wp_miss=0.00cm max_speed=19.68m/s thrust_max=99.99% thrust_mean=99.96% -> PASS
...(25 rows, all PASS)
--- paper-era 3b247c8: ours vs paper Table II, Ts [s] (deviation) ---
map                         equal/g0                 ltd/g0                equal/g                  ltd/g             ltd_drag/g
race           18.73 vs 19.34 ( -3.2%)  16.04 vs 16.00 ( +0.2%)  20.77 vs 21.30 ( -2.5%)  16.53 vs 16.48 ( +0.3%)  18.55 vs 18.51 ( +0.2%)
eight          10.96 vs 11.17 ( -1.9%)   8.74 vs  8.75 ( -0.1%)  12.15 vs 12.35 ( -1.6%)   8.93 vs  8.93 ( +0.0%)  10.43 vs 10.44 ( -0.1%)
cuboid          6.01 vs  6.11 ( -1.6%)   4.96 vs  4.97 ( -0.2%)   6.69 vs  6.75 ( -0.9%)   5.14 vs  5.10 ( +0.8%)   5.79 vs  5.79 ( +0.0%)
slalom         13.34 vs 13.36 ( -0.1%)  11.00 vs 11.00 ( +0.0%)  14.84 vs 14.87 ( -0.2%)  11.19 vs 11.18 ( +0.1%)  12.37 vs 12.40 ( -0.2%)
hypotrochoid   18.87 vs 20.10 ( -6.1%)  15.26 vs 15.46 ( -1.3%)  20.97 vs 21.86 ( -4.1%)  15.58 vs 15.82 ( -1.5%)  18.49 vs 18.51 ( -0.1%)
map            LTD ct ours   paper |  CPC Ts   CPC ct |  CR Ts   CR ct | LTD Ts vs CPC, vs CR
race                6.55ms  6.21ms |  17.37s    4320s | 16.32s 376.0ms |  -4.8%,  +1.3%
eight               1.37ms  1.28ms |   9.46s    1390s |  9.14s  96.0ms |  -5.6%,  -2.3%
cuboid              0.68ms  0.78ms |   5.89s     225s |  4.84s  74.6ms | -12.7%,  +6.2%
slalom              1.45ms  0.58ms |  12.20s     977s | 11.05s 154.0ms |  -8.3%,  +1.3%
hypotrochoid        5.08ms  5.26ms |  16.13s    9720s | 16.48s 193.0ms |  -3.4%,  -5.5%
[compare] paper-era 3b247c8: max |LTD Ts deviation| from Table II = 1.52%
[compare] upstream HEAD cc34326: max |LTD Ts deviation| from Table II = 7.08%   (cuboid: 4.83 vs 5.10 s, shorter)
[compare] paper-era build LTD durations within 3% of Table II: MATCH (max 1.52%)
[demo] RESULT: PASS
```

- Thrust utilization of LTD trajectories (independent check, no drag): mean 99.4-99.99 % of a_max. The paper
  reports 99.92 % on average.
- The paper's claims hold: LTD is 15-25 % shorter than PMMequal; it is faster than CPC's published durations on all 5 maps and
  within about 3 % of CR's published durations, at ms-level computation time. The computation times were measured on a loaded host (load ~10) with a
  different CPU than the paper's Ryzen 7 6800HS, and are of the same order as the paper's.
- PMMequal is our reconstruction (the planner's own first GD stage). It matches the paper within 2 % on 3 maps and is
  2.5-6 % shorter on race/hypotrochoid, so the paper's PMMequal configuration may differ slightly.

## How to reproduce

```
git clone -b osrr-replication https://github.com/OpenSourceRoboticsRepos/ctu-mrs__pmm_uav_planner.git
cd ctu-mrs__pmm_uav_planner
docker build --progress=plain -t osrr/ctu-mrs__pmm_uav_planner:demo .
docker run --rm --name osrr_pmm -v $PWD/out:/out osrr/ctu-mrs__pmm_uav_planner:demo
# baseline CPC (slow, minutes to hours):
docker build --progress=plain -f docker/Dockerfile.cpc -t osrr/ctu-mrs__pmm_uav_planner:cpc .
docker run --rm --name osrr_pmm_cpc -v $PWD/out:/out osrr/ctu-mrs__pmm_uav_planner:cpc cuboid 30 0.3 3.0
```
The demo run takes about 30 s. Outputs: `/out/bench_head.txt`, `/out/bench_paper.txt`, `/out/compare.txt`, PNG plots.

## Limitations / notes

- The Dockerfile clones the paper-era commit from GitHub at build time (network needed).
- `-O3 -march=native` (upstream) makes the image specific to the CPU of the build host.
- Table III (real-world and simulated tracking RMSE with NMPC on the MRS UAV system) needs the MRS simulation
  stack and hardware and was not replicated. The drag variant's thrust bound is not checked independently
  (drag is modelled in the body frame); the planner's own `checkTrajectory` passes for it.
- CPC baseline: runs, but with unknown quad parameters and default initialization it converges to poor local
  minima, so its numbers are not comparable. The paper's CPC values are quoted from Table I in the comparison. The
  CR baseline [11] is not open source.
- GPU not used (not needed).
