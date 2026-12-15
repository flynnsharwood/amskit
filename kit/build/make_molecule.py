#!/usr/bin/env python3
"""Write a single-molecule .xyz (no Avogadro needed).
Usage: python3 make_molecule.py NAME [out.xyz]
NAME: O2 N2 H2 CO CO2 H2O(SPC/E geometry) CH4 Ar (or any element symbol = single atom)
Bond lengths (A): O2 1.208, N2 1.098, H2 0.741, CO 1.128, CO2 1.162, O-H 1.0 (SPC/E), C-H 1.09."""
import sys, math

def lin(a, b, r):
    return [(a, 0, 0, 0), (b, 0, 0, r)]

def mol(name):
    n = name.upper()
    if n == "O2":  return lin("O", "O", 1.208)
    if n == "N2":  return lin("N", "N", 1.098)
    if n == "H2":  return lin("H", "H", 0.741)
    if n == "CO":  return lin("C", "O", 1.128)
    if n == "CO2": return [("C", 0, 0, 0), ("O", 0, 0, 1.162), ("O", 0, 0, -1.162)]
    if n in ("H2O", "WATER", "SPCE"):
        th = math.radians(109.47)          # SPC/E; TIP3P: 0.9572 A, 104.52 deg
        return [("O", 0, 0, 0), ("H", 1.0, 0, 0), ("H", math.cos(th), math.sin(th), 0)]
    if n == "CH4":
        d = 1.09 / math.sqrt(3)
        return [("C", 0, 0, 0), ("H", d, d, d), ("H", -d, -d, d), ("H", -d, d, -d), ("H", d, -d, -d)]
    return [(name.capitalize(), 0, 0, 0)]  # single atom, e.g. Ar

atoms = mol(sys.argv[1])
out = sys.argv[2] if len(sys.argv) > 2 else sys.argv[1].lower() + ".xyz"
with open(out, "w") as f:
    f.write(f"{len(atoms)}\n{sys.argv[1]}\n")
    for e, x, y, z in atoms:
        f.write(f"{e} {x:.4f} {y:.4f} {z:.4f}\n")
print("wrote", out, len(atoms), "atoms")
