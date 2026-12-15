#!/usr/bin/env python3
"""g(r) from a LAMMPS 'fix ave/time ... c_rdf[*] file rdf.dat mode vector' file (last block = last average).
Usage: python3 plot_rdf.py rdf.dat [label1 label2 ...]   -> rdf.png, rdf_last.csv; prints first peak + coordination.
Columns per row: index, r, g1, coord1, g2, coord2, ... (pairs in the order of the compute rdf command)."""
import sys, numpy as np, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
LJ = "--lj" in sys.argv; sys.argv = [a for a in sys.argv if a != "--lj"]; RU = "sigma" if LJ else "A"
blocks, cur, n = [], [], 0
for line in open(sys.argv[1]):
    if line.startswith("#"): continue
    s = line.split()
    if len(s) == 2: n = int(s[1]); cur = []; continue
    cur.append([float(x) for x in s])
    if len(cur) == n: blocks.append(np.array(cur))
if not blocks: sys.exit("no complete block yet (run longer than Nfreq?)")
d = blocks[-1]; r = d[:, 1]; npair = (d.shape[1] - 2) // 2
labels = sys.argv[2:] + [f"pair {i+1}" for i in range(len(sys.argv[2:]), npair)]
np.savetxt("rdf_last.csv", d[:, 1:], delimiter=",", header="r_A," + ",".join(f"g_{l},coord_{l}" for l in labels[:npair]), comments="")
plt.figure(figsize=(6, 4))
for i in range(npair):
    g = d[:, 2 + 2*i]; k = np.argmax(g)
    # first minimum after the peak -> coordination number there
    j = k + np.argmin(g[k:k + max(3, len(g)//4)]) if k < len(g) - 3 else k
    print(f"{labels[i]}: highest peak g = {g[k]:.2f} at r = {r[k]:.2f} {RU}; first min at {r[j]:.2f} {RU}, coordination {d[j, 3+2*i]:.2f}; g at r_max = {g[-1]:.2f}")
    plt.plot(r, g, label=labels[i])
plt.axhline(1, color="k", lw=0.6, ls=":"); plt.xlabel(f"r ({RU})"); plt.ylabel("g(r)"); plt.legend(); plt.tight_layout()
plt.savefig("rdf.png", dpi=150); print(f"blocks in file: {len(blocks)} (plotted: the last; with 'ave running' it is the whole-run average); wrote rdf.png, rdf_last.csv")
