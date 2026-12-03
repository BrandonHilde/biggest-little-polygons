"""Check that the optimal area is a root of the stored polynomial, and how isolated that root is.

Usage:  python check_root.py n
"""
import sys
import mpmath as mp
from flint import fmpz_poly, fmpq, arb, ctx
import optimum

n = int(sys.argv[1])
c = [int(x) for x in open(f"area{n}.txt").read().split()]
deg = len(c) - 1
digits = max(200, 3 * max(len(str(abs(v))) for v in c))
A, b, lam = optimum.solve(n, digits)
mp.mp.dps = digits + 30
val = mp.polyval(c[::-1], A)
der = mp.polyval([k * c[k] for k in range(deg, 0, -1)], A)
print(f"n = {n}: degree {deg}")
print("  area              ", mp.nstr(A, 50))
print("  |p(area)/p'(area)|", mp.nstr(abs(val / der), 5), f"(working precision {digits} digits)")
# exact sign change around the area
p = fmpz_poly(c)
lo = fmpq(int(mp.floor(A * 10 ** 40)), 10 ** 40)
hi = lo + fmpq(1, 10 ** 40)


def sign_at(q):
    num, den = int(q.p), int(q.q)
    v = sum(ck * num ** k * den ** (deg - k) for k, ck in enumerate(c))
    return (v > 0) - (v < 0)


print("  exact signs at the ends of a 1e-40 interval:", sign_at(lo), sign_at(hi))
