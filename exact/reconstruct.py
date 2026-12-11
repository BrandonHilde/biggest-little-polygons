"""Rebuild the integer polynomial of the area from all of its (numerical, high-precision) roots.

usage: python reconstruct.py areas.txt digits out_poly.txt [compare.txt]

The monic polynomial prod (A - A_i) is formed in real ball arithmetic (conjugate pairs of roots become
real quadratic factors, multiplied in a product tree). Its coefficients are rationals with a common
denominator D, the leading coefficient of the primitive integer polynomial. Each coefficient is turned
into a fixed-point integer M_k ~ c_k 2^B; D is grown with continued fractions until D * c_k is near an
integer for every k; the report gives the largest distance from an integer.
"""
import sys
if hasattr(sys, "set_int_max_str_digits"): sys.set_int_max_str_digits(0)
import time
from fractions import Fraction
from math import gcd
from flint import arb, arb_poly, ctx

fin, digits, fout = sys.argv[1], int(sys.argv[2]), sys.argv[3]
t0 = time.time()
ctx.dps = digits + 20
cut = arb(10) ** (-(digits // 2))
real, upper, nlower = [], [], 0
for ln in open(fin):
    re, im = ln.split()
    re, im = arb(re), arb(im)
    if abs(im) < cut:
        real.append(re)
    elif im > 0:
        upper.append((re, im))
    else:
        nlower += 1
d = len(real) + 2 * len(upper)
print(f"{len(real)} real roots, {len(upper)} conjugate pairs ({nlower} below the axis); degree {d}", flush=True)
assert nlower == len(upper), "the roots are not closed under conjugation"
factors = [arb_poly([-r, 1]) for r in real] + [arb_poly([re * re + im * im, -2 * re, 1]) for re, im in upper]
del real, upper
while len(factors) > 1:
    factors = [factors[i] * factors[i + 1] if i + 1 < len(factors) else factors[i] for i in range(0, len(factors), 2)]
P = factors[0]
assert P.degree() == d
print(f"product formed ({time.time() - t0:.0f} s)", flush=True)

B = int(digits * 3.3219)                       # fixed-point bits
ONE = 1 << B
M = []
worst_rad = None
for k in range(d + 1):
    c = P[k]
    man, e = c.mid().man_exp()
    man, e = int(man), int(e)
    M.append(man << (e + B) if e + B >= 0 else man >> -(e + B))
    r = c.rad()
    worst_rad = r if worst_rad is None or r > worst_rad else worst_rad
del P, factors
ctx.dps = 10
print("largest ball radius of a coefficient:", worst_rad.str(3, radius=False), flush=True)


def dist(x):                                    # distance of x / 2^B from the nearest integer, times 2^B
    r = x & (ONE - 1)
    return min(r, ONE - r)


bound = 10 ** (digits // 2 - 50)
tolbits = B // 4
D = 1
for k in range(d - 1, -1, -1):
    x = D * M[k]
    if dist(x).bit_length() < B - tolbits:
        continue
    D *= Fraction(x, ONE).limit_denominator(bound).denominator
print(f"common denominator D has {len(str(D))} digits ({time.time() - t0:.0f} s)", flush=True)
ints, worst = [], 0
for m in M:
    x = D * m
    q = (x + (ONE >> 1)) >> B
    ints.append(q)
    worst = max(worst, dist(x))
g = 0
for i in ints:
    g = gcd(g, i)
ints = [i // g for i in ints]
if ints[-1] < 0:
    ints = [-i for i in ints]
print("max distance of D*c_k from an integer: about 2^%d = 10^%.0f" % (worst.bit_length() - B, (worst.bit_length() - B) * 0.30103))
print("largest coefficient:", max(len(str(abs(i))) for i in ints), "digits; leading:", len(str(ints[-1])), "digits; content removed:", g)
with open(fout, "w") as f:
    f.write("\n".join(map(str, ints)) + "\n")
if len(sys.argv) > 4:
    ref = [int(l) for l in open(sys.argv[4]) if l.strip()]
    if ref[-1] < 0:
        ref = [-r for r in ref]
    print("identical to", sys.argv[4], ":", ref == ints)
print(f"total {time.time() - t0:.0f} s")
