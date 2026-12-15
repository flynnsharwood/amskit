#!/usr/bin/env python3
"""MSD -> diffusion coefficient. File from 'fix ave/time N 1 N c_msd[4] file msd.dat' (columns: step, msd in A^2).
Usage: python3 plot_msd.py msd.dat [unused=100] [timestep_fs=1.0] [fit_from_fraction=0.2]
D = slope/6 (3D). Units: A^2/fs x 0.1 = cm^2/s ; A^2/ps x 1e-4 = cm^2/s. For 'units lj' the time is tau: set timestep_fs to dt."""
import sys, numpy as np, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
d = np.loadtxt(sys.argv[1], comments="#"); dt = float(sys.argv[3]) if len(sys.argv) > 3 else 1.0
f0 = float(sys.argv[4]) if len(sys.argv) > 4 else 0.2
t = (d[:, 0] - d[0, 0]) * dt; msd = d[:, 1]; i0 = int(len(t) * f0)
a, b = np.polyfit(t[i0:], msd[i0:], 1); D = a / 6
print(f"fit from t = {t[i0]/1000:.2f} ps: slope {a:.4e} A^2/fs -> D = {D:.4e} A^2/fs = {D*0.1:.4e} cm^2/s = {D*1e-5:.4e} m^2/s")
plt.figure(figsize=(6, 4)); plt.plot(t/1000, msd, label="MSD"); plt.plot(t[i0:]/1000, a*t[i0:]+b, "--", label=f"fit, D = {D*0.1:.2e} cm$^2$/s")
plt.xlabel("time (ps)"); plt.ylabel(r"MSD ($\AA^2$)"); plt.legend(); plt.tight_layout(); plt.savefig("msd.png", dpi=150); print("wrote msd.png")
