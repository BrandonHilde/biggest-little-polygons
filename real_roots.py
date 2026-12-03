"""List the real roots of the stored polynomial.   Usage:  python real_roots.py n"""
import sys, time
from flint import fmpz_poly

n = int(sys.argv[1])
c = [int(x) for x in open(f"area{n}.txt").read().split()]
p = fmpz_poly(c)
t = time.time()
roots = p.complex_roots()
real = sorted(float(r.real.mid()) for r, m in roots if r.imag.contains(0) and r.imag.rad() < 1e-30
              and (r.imag.mid() == 0 or abs(float(r.imag.mid())) < 1e-30))
print(f"n = {n}: {len(roots)} roots, {len(real)} real [{time.time() - t:.1f} s]")
print("  real roots between 0.5 and 1:", [f"{x:.12f}" for x in real if 0.5 < x < 1])
print("  largest real root:", max(real), " smallest:", min(real))
