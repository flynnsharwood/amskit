#!/usr/bin/env python3
"""Packed .xyz (Packmol output) -> LAMMPS data file, atom_style full. Replaces VMD TopoTools.
Bonds are found by distance (per element pair), molecules = connected groups, angles from the bonds.

Usage:
  python3 xyz2lammps.py system.xyz system.data --box xlo xhi ylo yhi zlo zhi [options]
Options:
  --charge O=-0.8476 H=0.4238     charges per element (default 0)
  --nobond C-C                    element pairs never bonded (e.g. a frozen CNT: no C-C bonds needed)
  --noangles                      do not write angles
  --cut 1.25                      bond = distance < cut x (sum of covalent radii); default 1.25
Prints the type tables (atom, bond, angle types, numbered in order of first appearance) -> use them in pair_coeff / bond_coeff.
"""
import sys, itertools
import numpy as np

MASS = {"H": 1.008, "C": 12.011, "N": 14.007, "O": 15.999, "Ar": 39.948, "S": 32.06, "Si": 28.085, "F": 18.998,
        "Cl": 35.45, "Na": 22.990, "He": 4.0026, "Ne": 20.180, "Kr": 83.798, "Xe": 131.29, "P": 30.974}
RCOV = {"H": 0.31, "C": 0.76, "N": 0.71, "O": 0.66, "S": 1.05, "Si": 1.11, "F": 0.57, "Cl": 1.02, "P": 1.07}

a = sys.argv[1:]
if len(a) < 2 or "--box" not in a:
    print(__doc__); sys.exit(1)
src, dst = a[0], a[1]
i = a.index("--box"); box = [float(x) for x in a[i + 1:i + 7]]
charges, nobond, angles, cut = {}, set(), True, 1.25
k = 2
while k < len(a):
    if a[k] == "--box": k += 7; continue
    if a[k] == "--charge":
        k += 1
        while k < len(a) and "=" in a[k]:
            e, q = a[k].split("="); charges[e] = float(q); k += 1
        continue
    if a[k] == "--nobond":
        k += 1
        while k < len(a) and "-" in a[k] and not a[k].startswith("--"):
            p = tuple(sorted(a[k].split("-"))); nobond.add(p); k += 1
        continue
    if a[k] == "--noangles": angles = False; k += 1; continue
    if a[k] == "--cut": cut = float(a[k + 1]); k += 2; continue
    k += 1

lines = open(src).read().split("\n")
nat = int(lines[0].split()[0])
el, xyz = [], []
for ln in lines[2:2 + nat]:
    s = ln.split(); el.append(s[0].capitalize() if len(s[0]) > 1 else s[0].upper()); xyz.append([float(v) for v in s[1:4]])
xyz = np.array(xyz)
L = np.array([box[1] - box[0], box[3] - box[2], box[5] - box[4]])
lo = np.array([box[0], box[2], box[4]])
out_of_box = np.any((xyz < lo) | (xyz > lo + L), axis=1).sum()

# bonds by distance with cell list (minimum image)
bonds = []
maxr = 2 * max(RCOV.get(e, 0.0) for e in set(el)) * cut if any(e in RCOV for e in el) else 0
if maxr > 0:
    from collections import defaultdict
    nc = np.maximum((L // maxr).astype(int), 1)
    cell = defaultdict(list)
    ci = (((xyz - lo) / L * nc).astype(int)) % nc
    for idx, c in enumerate(map(tuple, ci)): cell[c].append(idx)
    for c, members in cell.items():
        neigh = set()
        for d in itertools.product((-1, 0, 1), repeat=3):
            neigh.add(tuple((np.array(c) + d) % nc))
        for nb in neigh:
            for p in members:
                for q in cell.get(nb, []):
                    if q <= p: continue
                    ep, eq = el[p], el[q]
                    if ep not in RCOV or eq not in RCOV or tuple(sorted((ep, eq))) in nobond: continue
                    dv = xyz[q] - xyz[p]; dv -= L * np.round(dv / L)
                    if np.linalg.norm(dv) < cut * (RCOV[ep] + RCOV[eq]):
                        bonds.append((p, q))
    bonds = sorted(set(bonds))

# molecules = connected components
parent = list(range(nat))
def find(x):
    while parent[x] != x: parent[x] = parent[parent[x]]; x = parent[x]
    return x
for p, q in bonds: parent[find(p)] = find(q)
molid, mol = {}, []
for p in range(nat):
    r = find(p); molid.setdefault(r, len(molid) + 1); mol.append(molid[r])

nbr = [[] for _ in range(nat)]
for p, q in bonds: nbr[p].append(q); nbr[q].append(p)
angs = []
if angles:
    for c in range(nat):
        for p, q in itertools.combinations(sorted(nbr[c]), 2): angs.append((p, c, q))

def order(seq):
    d = {}
    for s in seq: d.setdefault(s, len(d) + 1)
    return d
atype = order(el)
btype = order(tuple(sorted((el[p], el[q]))) for p, q in bonds)
akey = lambda p, c, q: (min(el[p], el[q]), el[c], max(el[p], el[q]))
antype = order(akey(*t) for t in angs)

with open(dst, "w") as f:
    f.write(f"LAMMPS data from {src} by xyz2lammps.py\n\n{nat} atoms\n{len(bonds)} bonds\n{len(angs)} angles\n\n")
    f.write(f"{len(atype)} atom types\n{max(len(btype),1) if bonds else 0} bond types\n{len(antype) if angs else 0} angle types\n\n")
    f.write(f"{box[0]} {box[1]} xlo xhi\n{box[2]} {box[3]} ylo yhi\n{box[4]} {box[5]} zlo zhi\n\nMasses\n\n")
    for e, t in atype.items(): f.write(f"{t} {MASS.get(e, 1.0)}  # {e}\n")
    f.write("\nAtoms # full\n\n")
    for p in range(nat):
        f.write(f"{p+1} {mol[p]} {atype[el[p]]} {charges.get(el[p], 0.0)} {xyz[p,0]:.4f} {xyz[p,1]:.4f} {xyz[p,2]:.4f}\n")
    if bonds:
        f.write("\nBonds\n\n")
        for k_, (p, q) in enumerate(bonds, 1): f.write(f"{k_} {btype[tuple(sorted((el[p], el[q])))]} {p+1} {q+1}\n")
    if angs:
        f.write("\nAngles\n\n")
        for k_, t in enumerate(angs, 1): f.write(f"{k_} {antype[akey(*t)]} {t[0]+1} {t[1]+1} {t[2]+1}\n")

qtot = sum(charges.get(e, 0.0) for e in el)
print(f"wrote {dst}: {nat} atoms, {len(molid)} molecules, {len(bonds)} bonds, {len(angs)} angles, total charge {qtot:+.4f}")
print("atom types :", ", ".join(f"{t}={e} (n={el.count(e)})" for e, t in atype.items()))
if bonds: print("bond types :", ", ".join(f"{t}={'-'.join(b)}" for b, t in btype.items()))
if angs: print("angle types:", ", ".join(f"{t}={'-'.join(x)}" for x, t in antype.items()))
if out_of_box: print(f"WARNING: {out_of_box} atoms lie outside the box: enlarge --box or pack inside it")
