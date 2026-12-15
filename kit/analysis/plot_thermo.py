#!/usr/bin/env python3
"""Every thermo column of a LAMMPS log vs time, one PNG per column + thermo.csv + averages of the last half.
Usage: python3 plot_thermo.py log.lammps [timestep_fs=1.0] [--skip-min]
All thermo blocks (minimize, runs) are joined; blocks whose Step restarts at 0 are shifted to continue.
Time axis: step x timestep (fs) -> ps. Minimisation block drawn grey (its 'time' is iterations, not real)."""
import sys, numpy as np, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
path = sys.argv[1]
LJ = any(l.split()[:2] == ["units", "lj"] for l in open(path, errors="ignore"))   # reduced units?
dt = float(sys.argv[2]) if len(sys.argv) > 2 and not sys.argv[2].startswith("--") else 1.0
blocks, cur, head, ismin, nextmin = [], None, None, False, False
for line in open(path, errors="ignore"):
    s = line.split()
    if s[:1] == ["minimize"]: nextmin = True
    if s[:1] == ["Step"]: head, cur, ismin, nextmin = s, [], nextmin, False; continue
    if cur is not None:
        if line.startswith("Loop time") or line.startswith("ERROR"):
            if cur: blocks.append((head, np.array(cur), ismin))
            cur = None; continue
        try: cur.append([float(x) for x in s])
        except ValueError: pass
if cur: blocks.append((head, np.array(cur), ismin))          # run still going / crashed
if not blocks: sys.exit("no thermo blocks found in " + path)
if "--skip-min" in sys.argv: blocks = [b for b in blocks if not b[2]] or blocks
cols = [c for c in blocks[-1][0] if c != "Step"]
UNIT = {"Temp": "K", "PotEng": "kcal/mol", "KinEng": "kcal/mol", "TotEng": "kcal/mol", "E_pair": "kcal/mol",
        "Press": "atm", "Volume": "A^3", "Density": "g/cm^3", "Enthalpy": "kcal/mol", "Lx": "A", "Ly": "A", "Lz": "A",
        "Temp_gas": "K", "c_tgas": "K"}
offset, rows = 0.0, []
for h, d, m in blocks:
    if d.ndim != 2 or len(d) == 0: continue
    st = d[:, h.index("Step")]
    if rows and st[0] <= rows[-1][0]: st = st - st[0] + rows[-1][0]
    for k, r in enumerate(d):
        rows.append((st[k], m, {c: r[h.index(c)] for c in h if c in cols}))
t = np.array([r[0] for r in rows]) * dt / (1.0 if LJ else 1000.0)   # lj: tau ; real: fs -> ps
TU = "tau" if LJ else "ps"
if LJ: UNIT = {k: v for k, v in {"Temp": "T* = kT/eps", "PotEng": "eps", "KinEng": "eps", "TotEng": "eps", "E_pair": "eps", "Press": "eps/sigma^3", "Volume": "sigma^3", "Density": "sigma^-3"}.items()}
ism = np.array([r[1] for r in rows])
with open("thermo.csv", "w") as f:
    f.write("time_ps," + ",".join(cols) + "\n")
    for ti, r in zip(t, rows): f.write(f"{ti:.4f}," + ",".join(str(r[2].get(c, "")) for c in cols) + "\n")
md = ~ism; half = np.where(md)[0]; half = half[len(half)//2:] if len(half) else np.arange(len(t)//2, len(t))
print(f"{len(blocks)} thermo blocks, {len(rows)} rows; averages over the last half of the MD ({t[half[0]]:.2f}-{t[-1]:.2f} {TU}){" [LJ reduced units]" if LJ else ""}:")
for c in cols:
    y = np.array([r[2].get(c, np.nan) for r in rows], float)
    print(f"  {c:10s} {np.nanmean(y[half]):12.4f} +/- {np.nanstd(y[half]):.4f} {UNIT.get(c,'')}")
    plt.figure(figsize=(6, 3.6))
    if ism.any(): plt.plot(t[ism], y[ism], color="0.6", lw=1, label="minimisation")
    plt.plot(t[md], y[md], lw=1, label="MD")
    plt.axhline(np.nanmean(y[half]), ls="--", color="k", lw=0.8, label="mean, last half")
    plt.xlabel(f"time ({TU})"); plt.ylabel(f"{c} ({UNIT.get(c,'LAMMPS units')})"); plt.legend(fontsize=8); plt.tight_layout()
    plt.savefig(f"thermo_{c}.png", dpi=150); plt.close()
print("wrote thermo.csv and thermo_<column>.png")
