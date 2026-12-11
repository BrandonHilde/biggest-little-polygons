"""For each real solution of the local system (h given), print the area, the largest distance between corners,
and whether the corners form a strictly convex polygon.  usage: python feasible.py h sols.txt amin amax"""
import sys, numpy as np
h, fin, amin, amax = int(sys.argv[1]), sys.argv[2], float(sys.argv[3]), float(sys.argv[4])
cr = lambda a, b: a[0] * b[1] - a[1] * b[0]
for ln in open(fin).read().split("\n")[1:]:
    if not ln.strip(): continue
    v = np.array([float(t) for t in ln.split()]); z = v[0::2] + 1j * v[1::2]
    if np.max(np.abs(z.imag)) > 1e-8: continue
    x = z.real; y0 = x[0]; xs = x[1:h + 1]; ys = x[h + 1:]
    v = {0: (0.0, y0)}
    for i in range(1, h + 1): v[i] = (xs[i - 1], ys[i - 1])
    V = lambda k: v[k] if k <= h else (-v[2 * h + 1 - k][0], v[2 * h + 1 - k][1])
    pts = [(0.0, y0 + 1)] + [V(k) for k in range(1, 2 * h, 2)] + [V(0)]
    A = (-1) ** h * sum(cr(a, b) for a, b in zip(pts, pts[1:] + pts[:1]))
    if not amin < A < amax: continue
    P = np.array([(0.0, y0 + 1)] + [V(k) for k in range(2 * h + 1)])
    D = np.sqrt(((P[:, None] - P[None]) ** 2).sum(-1))
    c = P.mean(0); Q = P[np.argsort(np.arctan2(P[:, 1] - c[1], P[:, 0] - c[0]))]; m = len(Q)
    t = [cr(Q[(i + 1) % m] - Q[i], Q[(i + 2) % m] - Q[(i + 1) % m]) for i in range(m)]
    convex = all(s > 1e-12 for s in t) or all(s < -1e-12 for s in t)
    hull = 0.5 * abs(sum(cr(Q[i], Q[(i + 1) % m]) for i in range(m)))
    print(f"area {A:.12f}  largest distance {D.max():.6f}  strictly convex {convex}  area of corners in angular order {hull:.6f}")
