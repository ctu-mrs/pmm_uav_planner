#!/usr/bin/env python3
"""Run an upstream plotting script headless: replaces plt.show() with savefig(<out.png>).
Usage: plot_headless.py <upstream_script.py> <out.png> <script args...>"""
import sys, runpy, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
script, out = sys.argv[1], sys.argv[2]
plt.show = lambda *a, **k: plt.savefig(out, dpi=90, bbox_inches="tight")
sys.argv = [script] + sys.argv[3:]
runpy.run_path(script, run_name="__main__")
print(f"[demo] saved {out}")
