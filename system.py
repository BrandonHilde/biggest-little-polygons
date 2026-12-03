"""Write the critical-point equations of the largest small n-gon (n = 2h + 2) as an msolve input file.

Usage:  python system.py h out.ms [characteristic]

Unknowns: s_j = sin b_j, c_j = cos b_j (j < h), a multiplier L, and the area A (last, so that msolve
eliminates towards it).
"""
import sys
import sympy as sp


def build(h):
    s = sp.symbols(f"s0:{h}")
    c = sp.symbols(f"c0:{h}")
    L, A = sp.symbols("L A")
    p = [(sp.Integer(0), sp.Integer(0))]
    for j in range(h):
        sg = (-1) ** j
        p.append((p[-1][0] + sg * s[j], p[-1][1] + sg * c[j]))
    pts = [(sp.Integer(0), sp.Integer(1))]
    for k in range(1, 2 * h, 2):
        pts.append(p[k] if k <= h else (-p[2 * h + 1 - k][0], p[2 * h + 1 - k][1]))
    pts.append(p[0])
    F = sp.expand(sum(x1 * y2 - x2 * y1 for (x1, y1), (x2, y2) in zip(pts, pts[1:] + pts[:1])))
    F = -F                                             # the corners run clockwise
    g = 2 * sum((-1) ** j * s[j] for j in range(h)) + (-1) ** h
    eqs = [s[j] ** 2 + c[j] ** 2 - 1 for j in range(h)]
    for j in range(h):
        eqs.append(sp.expand(sp.diff(F, s[j]) * c[j] - sp.diff(F, c[j]) * s[j] - L * (-1) ** j * c[j]))
    eqs.append(g)
    eqs.append(A - F)
    return list(s) + list(c) + [L, A], eqs, F


if __name__ == "__main__":
    h, out = int(sys.argv[1]), sys.argv[2]
    char = sys.argv[3] if len(sys.argv) > 3 else "0"
    vs, eqs, F = build(h)
    with open(out, "w") as f:
        f.write(",".join(str(v) for v in vs) + "\n" + char + "\n")
        f.write(",\n".join(str(e).replace("**", "^") for e in eqs) + "\n")
    print("area =", F)
