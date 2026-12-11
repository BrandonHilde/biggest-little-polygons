"""Refine every numerical solution of the local critical-point system to high precision and write its area.

usage: python refine.py h sols.txt digits out_areas.txt [workers]

Reads the solutions written by hc_dump.jl. Each solution is polished with Newton's method in python-flint
ball arithmetic (on midpoints, doubling the precision each step), then its area is computed from the
polygon's corners. The areas are written one per line as "re im" decimal strings.
"""
import sys
from pathlib import Path
from multiprocessing import Pool
import sympy as sp
from flint import acb, acb_mat, arb, ctx

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from count_local import build  # noqa: E402


def area_expr(h, vs):
    """Area of the polygon in the local coordinates, signed so that the optimum is positive (the local x-axis is mirrored relative to system.py for even h)."""
    y0 = vs[0]
    xs, ys = vs[1:h + 1], vs[h + 1:]
    v = {0: (sp.Integer(0), y0)}
    for i in range(1, h + 1):
        v[i] = (xs[i - 1], ys[i - 1])
    V = lambda k: v[k] if k <= h else (-v[2 * h + 1 - k][0], v[2 * h + 1 - k][1])
    pts = [(sp.Integer(0), y0 + 1)] + [V(k) for k in range(1, 2 * h, 2)] + [V(0)]
    return sp.expand((-1) ** h * sum(x1 * y2 - x2 * y1 for (x1, y1), (x2, y2) in zip(pts, pts[1:] + pts[:1])))


def setup(h):
    vs, eqs = build(h)
    J = [[sp.diff(e, x) for x in vs] for e in eqs]
    names = [str(x) for x in vs]
    mk = lambda expr: eval("lambda " + ",".join(names) + ": " + str(expr))
    return [mk(e) for e in eqs], [[mk(e) for e in row] for row in J], mk(area_expr(h, vs))


G = {}


def init(h):
    G["F"], G["J"], G["A"] = setup(h)


def refine(args):
    x, digits = args
    F, J, A = G["F"], G["J"], G["A"]
    n = len(x)
    target = int(digits * 3.33) + 64
    prec = 53
    x = [acb(complex(*z)) for z in x]
    extra = 2
    while True:
        prec = min(2 * prec, target)
        ctx.prec = prec + 32
        Fx = acb_mat([[f(*x)] for f in F])
        Jx = acb_mat([[d(*x) for d in row] for row in J])
        dx = Jx.solve(Fx)
        x = [(x[i] - dx[i, 0]).mid() for i in range(n)]
        if prec == target:
            extra -= 1
            if extra == 0:
                break
    ctx.prec = target + 32
    tiny = arb(10) ** (-3 * digits)
    res = max(float(((abs(f(*x)).mid() + tiny).log() / arb(10).log()).mid()) for f in F)
    a = A(*x)
    ctx.dps = digits + 10
    return a.real.mid().str(digits + 5, radius=False), a.imag.mid().str(digits + 5, radius=False), res


if __name__ == "__main__":
    h, fin, digits, fout = int(sys.argv[1]), sys.argv[2], int(sys.argv[3]), sys.argv[4]
    workers = int(sys.argv[5]) if len(sys.argv) > 5 else 8
    lines = open(fin).read().split("\n")
    sols = []
    for ln in lines[1:]:
        if ln.strip():
            v = [float(t) for t in ln.split()]
            sols.append([(v[2 * i], v[2 * i + 1]) for i in range(len(v) // 2)])
    print(len(sols), "solutions", flush=True)
    worst = -1e9
    with Pool(workers, initializer=init, initargs=(h,)) as pool, open(fout, "w") as f:
        for i, (re, im, r) in enumerate(pool.imap(refine, [(s, digits) for s in sols], chunksize=2)):
            f.write(re + " " + im + "\n")
            worst = max(worst, r)
            if (i + 1) % 1000 == 0:
                print(f"{i + 1} done, worst residual so far 10^{worst:.0f}", flush=True)
    print("worst residual (log10):", worst, flush=True)
