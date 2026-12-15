#!/usr/bin/env python3
"""Bond lengths (< 2 A) and angles from the LAST ATOMIC_POSITIONS block of a pw.x output (angstrom units)."""
import sys, re, itertools, numpy as np
txt = open(sys.argv[1]).read().split("ATOMIC_POSITIONS")
if len(txt) < 2: sys.exit("no ATOMIC_POSITIONS in output (scf run: geometry = input)")
lines = txt[-1].split("\n")[1:]
el, x = [], []
for l in lines:
    s = l.split()
    if len(s) < 4 or not re.match(r"^[A-Z][a-z]?\d*$", s[0]): break
    el.append(s[0]); x.append([float(v) for v in s[1:4]])
x = np.array(x); print("last geometry (A):")
for e, p in zip(el, x): print(f"  {e:3s} {p[0]:9.4f} {p[1]:9.4f} {p[2]:9.4f}")
B = [(i, j, np.linalg.norm(x[i]-x[j])) for i, j in itertools.combinations(range(len(x)), 2) if np.linalg.norm(x[i]-x[j]) < 2.0]
for i, j, d in B: print(f"  bond {el[i]}{i+1}-{el[j]}{j+1}: {d:.4f} A")
for c in range(len(x)):
    nb = [j for i, j, _ in B if i == c] + [i for i, j, _ in B if j == c]
    for a, b in itertools.combinations(nb, 2):
        u, v = x[a]-x[c], x[b]-x[c]; ang = np.degrees(np.arccos(np.clip(u@v/np.linalg.norm(u)/np.linalg.norm(v), -1, 1)))
        print(f"  angle {el[a]}{a+1}-{el[c]}{c+1}-{el[b]}{b+1}: {ang:.2f} deg")
