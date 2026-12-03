"""Take the eliminating polynomial for the area out of an msolve parametrization.

Usage:  python extract.py h5.out area12.txt
Writes the coefficients, constant term first, one per line, made primitive with a positive leading one.
"""
import sys, ast
from math import gcd
from functools import reduce

d = ast.literal_eval(open(sys.argv[1]).read().strip().rstrip(':'))
par = d[1]
assert par[4][-1] == 1 and not any(par[4][:-1]), "the area is not the eliminated variable"
deg, c = par[5][1][0]
g = reduce(gcd, c)
c = [v // g for v in c]
if c[-1] < 0:
    c = [-v for v in c]
assert len(c) == deg + 1
open(sys.argv[2], "w").write("\n".join(str(v) for v in c) + "\n")
print("degree", deg, "leading", str(c[-1])[:30], "digits", max(len(str(abs(v))) for v in c))
