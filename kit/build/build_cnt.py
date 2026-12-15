#!/usr/bin/env python3
"""Carbon nanotube (n,m) as .xyz, numpy only (no ASE, no VMD).
Usage: python3 build_cnt.py n m length_A [out.xyz] [--center X Y]
  Axis along z, from z=0 to the length (rounded to whole repeat units), centred at (0,0) unless --center.
  Diameter d = 0.246 nm/pi * sqrt(n^2+nm+m^2): (4,4) 5.43 A, (5,5) 6.78, (10,10) 13.56, (6,0) 4.70.
  Prints the atom count, diameter, the real length and the periodic repeat T (use Lz = k*T for an infinite tube)."""
import sys, math
import numpy as np

a_cc = 1.42
args = [a for a in sys.argv[1:]]
cx = cy = 0.0
if "--center" in args:
    i = args.index("--center"); cx, cy = float(args[i + 1]), float(args[i + 2]); del args[i:i + 3]
n, m, L = int(args[0]), int(args[1]), float(args[2])
out = args[3] if len(args) > 3 else f"cnt_{n}_{m}.xyz"

a = a_cc * math.sqrt(3)                       # 2.46 A lattice constant
a1 = np.array([a, 0.0]); a2 = np.array([a / 2, a * math.sqrt(3) / 2])
Ch = n * a1 + m * a2; C = np.linalg.norm(Ch); R = C / (2 * math.pi)
dR = math.gcd(2 * n + m, 2 * m + n)
t1, t2 = (2 * m + n) // dR, -(2 * n + m) // dR
Tv = t1 * a1 + t2 * a2; T = np.linalg.norm(Tv)
nrep = max(1, round(L / T))
basis = [np.array([0.0, 0.0]), (a1 + a2) / 3]  # two atoms of graphene
ch_hat, t_hat = Ch / C, Tv / T
pts = []
span = 4 * (n + m + abs(t1) + abs(t2) + 2) * nrep
for i in range(-span, span):
    for j in range(-span, span):
        for b in basis:
            p = i * a1 + j * a2 + b
            u, v = p @ ch_hat, p @ t_hat
            if -1e-6 <= u < C - 1e-6 and -1e-6 <= v < nrep * T - 1e-6:
                ang = 2 * math.pi * u / C
                pts.append((R * math.cos(ang) + cx, R * math.sin(ang) + cy, v))
pts = np.array(pts)
# remove duplicates (numerical)
key = np.round(pts, 3); _, idx = np.unique(key, axis=0, return_index=True); pts = pts[np.sort(idx)]
with open(out, "w") as f:
    f.write(f"{len(pts)}\nCNT ({n},{m}) d={2*R:.3f} A, length {nrep*T:.3f} A = {nrep} x T={T:.4f} A\n")
    for x, y, z in pts:
        f.write(f"C {x:.4f} {y:.4f} {z:.4f}\n")
print(f"wrote {out}: {len(pts)} C atoms, diameter {2*R:.3f} A, length {nrep*T:.3f} A ({nrep} repeats of T = {T:.4f} A)")
print(f"expected atoms: {nrep * 4 * (n*n + n*m + m*m) // dR}")
