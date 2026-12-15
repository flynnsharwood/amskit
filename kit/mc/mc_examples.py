#!/usr/bin/env python3
"""Monte Carlo examples for Part B (numpy only). Run all: python3 mc_examples.py ; one: python3 mc_examples.py pi
  pi        hit-and-miss estimate of pi, error ~ 1/sqrt(N)
  integral  sample-mean integration of f(x) on [a,b] + importance sampling, with the error bar
  metro     Metropolis for one particle in U(x) = x^2/2 at kT: <x^2> -> kT, acceptance ratio, step-size tuning
  table     discrete distribution (e.g. 'car ferry'): probability table -> cumulative -> random-number ranges -> simulate
  lj        Metropolis NVT for N LJ atoms in a periodic box (reduced units): <U>/N vs steps, acceptance
Edit the parameters in each function (they are at the top of each one)."""
import sys, numpy as np
rng = np.random.default_rng(12345)

def pi():
    for N in (100, 10_000, 1_000_000):
        x, y = rng.random((2, N)); hit = (x*x + y*y <= 1)
        est = 4*hit.mean(); err = 4*hit.std()/np.sqrt(N)
        print(f"pi  N={N:>8}: {est:.5f} +/- {err:.5f}   (true 3.14159)")

def integral():
    f = lambda x: np.exp(-x**2); a, b, N = 0.0, 2.0, 100_000          # exact 0.882081
    x = rng.uniform(a, b, N); g = (b-a)*f(x)
    print(f"sample mean: I = {g.mean():.5f} +/- {g.std()/np.sqrt(N):.5f}  (exact 0.882081)")
    # importance sampling with w(x) = exp(-x)/(1-exp(-2)) on [0,2]
    u = rng.random(N); x = -np.log(1 - u*(1-np.exp(-2))); w = np.exp(-x)/(1-np.exp(-2)); h = f(x)/w
    print(f"importance : I = {h.mean():.5f} +/- {h.std()/np.sqrt(N):.5f}  (smaller error: w follows f)")

def metro():
    U = lambda x: 0.5*x**2; kT = 1.0
    for d in (0.1, 1.0, 3.0, 10.0):
        x, acc, xs = 0.0, 0, []
        for i in range(100_000):
            xn = x + d*(2*rng.random() - 1); dU = U(xn) - U(x)
            if dU <= 0 or rng.random() < np.exp(-dU/kT): x = xn; acc += 1
            xs.append(x)                                             # rejected -> old x counted again
        xs = np.array(xs[10_000:])
        print(f"step {d:5.1f}: acceptance {acc/1e5:.2f}, <x^2> = {np.mean(xs**2):.3f} (exact kT = {kT})")
    print("aim for 30-50 % acceptance: too small a step = slow exploration, too large = most moves rejected")

def table():
    values = np.array([0, 1, 2, 3, 4, 5]); p = np.array([0.10, 0.15, 0.25, 0.25, 0.15, 0.10])  # edit: must sum to 1
    p = p/p.sum(); c = np.rint(np.cumsum(p)*100).astype(int); lo = np.r_[0, c[:-1]]   # integer bounds: no 30.000000000000004
    print("value  p     cumulative  random numbers (00-99)")
    for v, pi_, ci, l in zip(values, p, c, lo): print(f"{v:5d} {pi_:.2f}  {ci/100:.2f}        {l:02d}-{ci-1:02d}")
    r = rng.integers(0, 100, 20); sim = values[np.searchsorted(c, r, side="right")]
    print("20 random numbers:", r.tolist()); print("-> values        :", sim.tolist(), " mean", sim.mean(), " expected", (values*p).sum())

def lj():
    N, rho, T, steps, d = 108, 0.8, 1.2, 200, 0.15          # reduced units; steps = sweeps (N trial moves each)
    L = (N/rho)**(1/3); n = int(np.ceil(N**(1/3))); g = (np.arange(n)+0.5)*L/n
    x = np.array([[i, j, k] for i in g for j in g for k in g])[:N]; rc = 2.5
    def e_i(i, xi):
        dr = x - xi; dr -= L*np.round(dr/L); r2 = (dr*dr).sum(1); r2[i] = np.inf; r2 = r2[r2 < rc*rc]
        s6 = 1/r2**3; return np.sum(4*(s6*s6 - s6))
    U = 0.5*sum(e_i(i, x[i]) for i in range(N)); acc = 0
    for s in range(steps):
        for _ in range(N):
            i = rng.integers(N); xn = (x[i] + d*(2*rng.random(3)-1)) % L
            dU = e_i(i, xn) - e_i(i, x[i])
            if dU <= 0 or rng.random() < np.exp(-dU/T): x[i] = xn; U += dU; acc += 1
        if s % 20 == 0 or s == steps-1: print(f"sweep {s:4d}: U/N = {U/N:8.4f}, acceptance {acc/((s+1)*N):.2f}")

ALL = {"pi": pi, "integral": integral, "metro": metro, "table": table, "lj": lj}
for k in (sys.argv[1:] or ALL):
    print(f"===== {k}"); ALL[k]()
