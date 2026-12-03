"""Factor the stored polynomial over the integers.   Usage:  python irreducible.py n"""
import sys, time
from flint import fmpz_poly

n = int(sys.argv[1])
c = [int(x) for x in open(f"area{n}.txt").read().split()]
p = fmpz_poly(c)
t = time.time()
content, factors = p.factor()
print(f"n = {n}: degree {p.degree()}, content {content}, factors (degree, multiplicity):",
      [(f.degree(), m) for f, m in factors], f"[{time.time() - t:.1f} s]")
