#!/usr/bin/env python3
"""Run CPC (rpg_time_optimal) on a PMM waypoint map and report trajectory time and solve time.
Usage: run_cpc.py <map> [nodes_per_gate=30] [tolerance=0.3] [vel_guess=3.0]"""
import sys, os, time, yaml
sys.path.insert(0, "/opt/rpg_time_optimal/src")
from track import Track
from quad import Quad
from integrator import RungeKutta4
from planner import Planner
from trajectory import Trajectory

mp = sys.argv[1] if len(sys.argv) > 1 else "cuboid"
npw = int(sys.argv[2]) if len(sys.argv) > 2 else 30
tol = float(sys.argv[3]) if len(sys.argv) > 3 else 0.3
vg = float(sys.argv[4]) if len(sys.argv) > 4 else 3.0
w = yaml.safe_load(open(f"/pmm/config/waypoints/{mp}.yaml"))
os.makedirs("/tmp/cpc", exist_ok=True)
track = {"gates": w["waypoints"],
         "initial": {"position": w["start"]["position"], "attitude": [1, 0, 0, 0],
                     "velocity": w["start"]["velocity"], "omega": [0, 0, 0]},
         "end": {"position": w["end"]["position"], "velocity": w["end"]["velocity"]}}
quad = {"mass": 1.21, "arm_length": 0.15,
        "inertia": [[0.001, 0, 0], [0, 0.001, 0], [0, 0, 0.0017]],   # rpg default (not in paper)
        "thrust_min": 0.0,
        "TWR_max": 34.32 / 9.81,        # CPC uses g = 9.81: max collective acc 34.32 m/s^2 = PMM a_max
        "omega_max_xy": 15.0, "omega_max_z": 0.3, "torque_coeff": 0.05}  # rpg defaults (not in paper)
yaml.safe_dump(track, open("/tmp/cpc/track.yaml", "w"))
yaml.safe_dump(quad, open("/tmp/cpc/quad.yaml", "w"))
planner = Planner(Quad("/tmp/cpc/quad.yaml"), Track("/tmp/cpc/track.yaml"), RungeKutta4,
                  {"tolerance": tol, "nodes_per_gate": npw, "vel_guess": vg})
planner.setup()
t0 = time.time()
x = planner.solve()
ct = time.time() - t0
stats = planner.solver.stats() if hasattr(planner, "solver") else {}
Ts = float(x[0])
traj = Trajectory(x, NPW=planner.NPW, wp=planner.wp)
os.makedirs("/out", exist_ok=True)
traj.save(f"/out/cpc_{mp}.csv", True)
print(f"CPC map={mp} waypoints={len(w['waypoints'])+2} nodes_per_gate={npw} tol={tol} "
      f"vel_guess={vg} Ts={Ts:.3f}s ct={ct:.1f}s status={stats.get('return_status', '?')} iters={stats.get('iter_count', '?')}")
