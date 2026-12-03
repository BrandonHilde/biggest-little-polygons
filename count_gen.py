"""Write the critical-point system WITHOUT the area variable, modulo a prime, for counting solutions only.
usage: python count_gen.py h out.ms prime"""
import sys, sympy as sp
from system import build
h, out, p = int(sys.argv[1]), sys.argv[2], sys.argv[3]
vs, eqs, F = build(h)
vs, eqs = vs[:-1], eqs[:-1]            # drop A and the equation A - F: the number of solutions is unchanged
with open(out, "w") as f:
    f.write(",".join(map(str, vs)) + "\n" + p + "\n")
    f.write(",\n".join(str(e).replace("**", "^") for e in eqs) + "\n")
