"""For the real solutions in a submitted solutions file, convert to OUR angle variables (system.py),
check OUR critical equations there, and report area and largest corner distance.
usage: realpts.py our_repo h sols.txt amin amax"""
import sys, itertools
import numpy as np
import sympy as sp
sys.path.insert(0, sys.argv[1])
from system import build
h, fin, amin, amax = int(sys.argv[2]), sys.argv[3], float(sys.argv[4]), float(sys.argv[5])
vs, eqs, F = build(h)
s, c, L, A = vs[:h], vs[h:2 * h], vs[2 * h], vs[2 * h + 1]
f_eqs = sp.lambdify(vs, eqs, "numpy")
f_area = sp.lambdify(list(s) + list(c), F, "numpy")
sigma = -(-1) ** h
nreal = 0; rows = []
for ln in open(fin).read().split("\n")[1:]:
    if not ln.strip(): continue
    v = np.array([float(t) for t in ln.split()]); z = v[0::2] + 1j * v[1::2]
    if np.max(np.abs(z.imag)) > 1e-8: continue
    nreal += 1
    x = z.real; y0 = x[0]; xs = np.concatenate([[0.0], x[1:h + 1]]); ys = np.concatenate([[y0], x[h + 1:]])
    sj = np.array([(-1) ** j * sigma * (xs[j + 1] - xs[j]) for j in range(h)])
    cj = np.array([(-1) ** j * (ys[j + 1] - ys[j]) for j in range(h)])
    area = float(f_area(*sj, *cj))
    # multiplier from the least-squares fit of the h multiplier equations (linear in L)
    r0 = np.array(f_eqs(*sj, *cj, 0.0, area), dtype=float)
    r1 = np.array(f_eqs(*sj, *cj, 1.0, area), dtype=float)
    d = r1 - r0
    Lv = -float(d @ r0) / float(d @ d)
    res = float(np.max(np.abs(np.array(f_eqs(*sj, *cj, Lv, area), dtype=float))))
    if not amin < area < amax: continue
    # full polygon in our coordinates: p_0 = (0,0), p_k, mirrors, and q = (0,1)
    p = [(0.0, 0.0)]
    for j in range(h):
        p.append((p[-1][0] + (-1) ** j * sj[j], p[-1][1] + (-1) ** j * cj[j]))
    pts = np.array([(0.0, 1.0)] + p + [(-a, b) for a, b in p[1:]])
    D = np.sqrt(((pts[:, None] - pts[None]) ** 2).sum(-1))
    rows.append((area, D.max(), res, len(pts)))
print("real solutions in file:", nreal)
for area, dmax, res, m in sorted(rows):
    print(f"area {area:.12f}  corners {m}  largest distance {dmax:.6f}  residual of our equations {res:.1e}")
