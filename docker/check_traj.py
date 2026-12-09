#!/usr/bin/env python3
"""Independent check of a sampled PMM trajectory CSV (t,p,v,a) exported by the planner.
Usage: check_traj.py traj.csv waypoints.yaml amax g vmax [drag]
Checks: passes every waypoint (min distance), thrust |a - g_vec| <= amax (skipped with drag),
speed <= vmax, monotonic time. Prints CHECK ... PASS|FAIL."""
import sys, numpy as np, yaml
csv, wpf, amax, g, vmax = sys.argv[1], sys.argv[2], *map(float, sys.argv[3:6])
drag = len(sys.argv) > 6 and sys.argv[6] == "drag"
d = np.loadtxt(csv, delimiter=",")
t, p, v, a = d[:, 0], d[:, 1:4], d[:, 4:7], d[:, 7:10]
w = yaml.safe_load(open(wpf))
wps = [w["start"]["position"]] + w["waypoints"] + [w["end"]["position"]]
dists = [np.min(np.linalg.norm(p - np.array(q), axis=1)) for q in wps]
thrust = np.linalg.norm(a - np.array([0, 0, -g]), axis=1)
speed = np.linalg.norm(v, axis=1)
ok = max(dists) < 0.05 and np.all(np.diff(t) > 0) and speed.max() <= vmax + 1e-6
if not drag:
    ok = ok and thrust.max() <= amax * 1.01
print(f"CHECK samples={len(t)} T={t[-1]:.3f}s max_wp_miss={max(dists)*100:.2f}cm "
      f"max_speed={speed.max():.2f}m/s thrust_max={thrust.max()/amax*100:.2f}% "
      f"thrust_mean={thrust.mean()/amax*100:.2f}%{' (drag: thrust not checked)' if drag else ''} "
      f"-> {'PASS' if ok else 'FAIL'}")
sys.exit(0 if ok else 1)
