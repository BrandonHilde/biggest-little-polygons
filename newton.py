"""Compare the known degrees with the generic count of critical points predicted by Newton polytopes.
With z_j = exp(i b_j), the area F and the closure condition g are Laurent polynomials in z.  For generic
coefficients, the number of critical points of F on g = 0 is  sum_{i=1..h} MV(P_g [i times], P_F [h-i times])."""
import sys, itertools, math
import numpy as np, sympy as sp
from scipy.spatial import ConvexHull
from fractions import Fraction
from system import build

def supports(h):
    vs, eqs, F = build(h)
    s, c = vs[:h], vs[h:2 * h]
    z = sp.symbols(f"z0:{h}")
    sub = {s[j]: (z[j] - 1 / z[j]) / (2 * sp.I) for j in range(h)}; sub.update({c[j]: (z[j] + 1 / z[j]) / 2 for j in range(h)})
    def supp(expr):
        e = sp.expand(expr.subs(sub)); pts = set()
        for term in sp.Add.make_args(e):
            pw = term.as_powers_dict(); pts.add(tuple(int(pw.get(zj, 0)) for zj in z))
        return sorted(pts)
    g = eqs[-2]
    return supp(F), supp(g)

def vol(points):
    P = np.array(sorted(set(points)), float)
    return ConvexHull(P).volume

for h in range(2, int(sys.argv[1]) + 1):
    PF, Pg = supports(h)
    if h <= 3: print(f"h={h}: support of F {PF}\n      support of g {Pg}")
    # vol(l*Pg + m*PF) = sum_i C(h,i) V_i l^i m^(h-i);  MV_i = h! V_i
    rows, rhs = [], []
    for l in range(0, h + 1):
        m = h + 1 - l if l else 1
        l_, m_ = (l, m) if l else (0, 1)
        pts = [tuple(l_ * a + m_ * b for a, b in zip(p, q)) for p in Pg for q in PF]
        rows.append([math.comb(h, i) * l_ ** i * m_ ** (h - i) for i in range(h + 1)]); rhs.append(vol(pts))
    V = np.linalg.solve(np.array(rows, float), np.array(rhs))
    MV = [round(math.factorial(h) * v) for v in V]
    err = max(abs(math.factorial(h) * v - r) for v, r in zip(V, MV))
    print(f"h={h} sides={2*h+2}: |P_F|={len(PF)} |P_g|={len(Pg)}  MV(P_g[i],P_F[h-i]) for i=0..h: {MV}  (rounding error {err:.1e})  generic count = {sum(MV[1:])}")
