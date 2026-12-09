#!/usr/bin/env python3
"""Compare benchmark durations with the paper's Table I/II (arXiv 2409.16074).
Usage: compare_paper.py bench_head.txt bench_paper.txt
Exit 0 if every LTD duration (g=0, g, drag) of the paper-era build is within 3 % of Table II.
PMMequal is our reconstruction (first GD run of the planner with equal per-axis limits), reported only."""
import sys
# Table II Ts [s]: (PMMequal g=0, LTD g=0, PMMequal, LTD, LTD w/ drag); c.t. [ms] of LTD (= Table I PMMGD)
paper = {
 "race":         ((19.34, 16.00, 21.30, 16.48, 18.51), 6.21),
 "eight":        ((11.17,  8.75, 12.35,  8.93, 10.44), 1.28),
 "cuboid":       (( 6.11,  4.97,  6.75,  5.10,  5.79), 0.78),
 "slalom":       ((13.36, 11.00, 14.87, 11.18, 12.40), 0.58),
 "hypotrochoid": ((20.10, 15.46, 21.86, 15.82, 18.51), 5.26),
}
# Table I baselines (no drag): CPC [4] Ts [s], c.t. [s]; PMM-CR [11] Ts [s], c.t. [ms]
base = {"race": (17.37, 4320, 16.32, 376), "eight": (9.46, 1390, 9.14, 96),
        "cuboid": (5.89, 225, 4.84, 74.6), "slalom": (12.20, 977, 11.05, 154),
        "hypotrochoid": (16.13, 9720, 16.48, 193)}
keys = [("equal", "g0"), ("ltd", "g0"), ("equal", "g"), ("ltd", "g"), ("ltd_drag", "g")]

def load(fn):
    r = {}
    for l in open(fn).read().splitlines()[1:]:
        f = l.split()
        r[(f[0], f[1], f[2])] = (float(f[3]), float(f[4]))
    return r

def table(rows):
    worst = 0.0
    print(f"{'map':13s} " + " ".join(f"{m+'/'+g:>22s}" for m, g in keys))
    for mp, (pt, _) in paper.items():
        cells = []
        for (m, g), p in zip(keys, pt):
            ts, _ = rows[(mp, m, g)]
            dev = (ts - p) / p * 100
            if m != "equal":
                worst = max(worst, abs(dev))
            cells.append(f"{ts:6.2f} vs {p:5.2f} ({dev:+5.1f}%)")
        print(f"{mp:13s} " + " ".join(f"{c:>22s}" for c in cells))
    print(f"{'map':13s} {'LTD ct ours':>12s} {'paper':>7s} | {'CPC Ts':>7s} {'CPC ct':>8s} | {'CR Ts':>6s} {'CR ct':>7s} | LTD Ts vs CPC, vs CR")
    for mp, (pt, pct) in paper.items():
        ts, ct = rows[(mp, "ltd", "g")]
        c_ts, c_ct, r_ts, r_ct = base[mp]
        print(f"{mp:13s} {ct:10.2f}ms {pct:5.2f}ms | {c_ts:6.2f}s {c_ct:7.0f}s | {r_ts:5.2f}s {r_ct:5.1f}ms | "
              f"{(ts-c_ts)/c_ts*100:+5.1f}%, {(ts-r_ts)/r_ts*100:+5.1f}%")
    return worst

res = {}
for label, fn in (("upstream HEAD cc34326", sys.argv[1]), ("paper-era 3b247c8", sys.argv[2])):
    print(f"\n--- {label}: ours vs paper Table II, Ts [s] (deviation) ---")
    res[label] = table(load(fn))
    print(f"[compare] {label}: max |LTD Ts deviation| from Table II = {res[label]:.2f}%")
w = res["paper-era 3b247c8"]
print(f"\n[compare] paper-era build LTD durations within 3% of Table II: {'MATCH' if w <= 3.0 else 'MISMATCH'} (max {w:.2f}%)")
sys.exit(0 if w <= 3.0 else 1)
