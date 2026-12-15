#!/usr/bin/env python3
"""MSD -> diffusion coefficient. File from 'fix ave/time N 1 N c_msd[4] file msd.dat' (columns: step, msd in A^2).
Usage: python3 plot_msd.py msd.dat [unused=100] [timestep_fs=1.0] [fit_from_fraction=0.2] [--lj]   (--lj: timestep in tau, D in sigma^2/tau)
D = slope/6 (3D). Units: A^2/fs x 0.1 = cm^2/s ; A^2/ps x 1e-4 = cm^2/s. For 'units lj' the time is tau: set timestep_fs to dt."""
import sys, numpy as np, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
LJ = "--lj" in sys.argv; sys.argv = [a for a in sys.argv if a != "--lj"]
d = np.loadtxt(sys.argv[1], comments="#"); dt = float(sys.argv[3]) if len(sys.argv) > 3 else 1.0
f0 = float(sys.argv[4]) if len(sys.argv) > 4 else 0.2
t = (d[:, 0] - d[0, 0]) * dt; msd = d[:, 1]; i0 = int(len(t) * f0)
a, b = np.polyfit(t[i0:], msd[i0:], 1); D = a / 6
if LJ: print(f"fit from t = {t[i0]:.2f} tau: slope {a:.4e} sigma^2/tau -> D = {D:.4e} sigma^2/tau (argon: x sigma^2/tau = 3.405e-8^2 cm^2 / 2.156e-12 s)")
else: print(f"fit from t = {t[i0]/1000:.2f} ps: slope {a:.4e} A^2/fs -> D = {D:.4e} A^2/fs = {D*0.1:.4e} cm^2/s = {D*1e-5:.4e} m^2/s")
f = 1.0 if LJ else 1000.0
plt.figure(figsize=(6, 4)); plt.plot(t/f, msd, label="MSD"); plt.plot(t[i0:]/f, a*t[i0:]+b, "--", label=(f"fit, D = {D:.3f} $\\sigma^2/\\tau$" if LJ else f"fit, D = {D*0.1:.2e} cm$^2$/s"))
plt.xlabel("time (tau)" if LJ else "time (ps)"); plt.ylabel(r"MSD ($\sigma^2$)" if LJ else r"MSD ($\AA^2$)"); plt.legend(); plt.tight_layout(); plt.savefig("msd.png", dpi=150); print("wrote msd.png")
