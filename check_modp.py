"""Compare the stored polynomial with msolve run again over a prime field (a separate computation).

Usage:  python check_modp.py n prime [prime ...]
"""
import ast, subprocess, sys
if hasattr(sys, "set_int_max_str_digits"): sys.set_int_max_str_digits(0)   # coefficients of up to 8,048 digits (16 sides); older Pythons have no limit
import sympy as sp
from system import build

n = int(sys.argv[1])
h = n // 2 - 1
c = [int(x) for x in open(f"area{n}.txt").read().split()]
vs, eqs, F = build(h)
for prime in [int(a) for a in sys.argv[2:]]:
    with open(f"modp_{n}.ms", "w") as f:
        f.write(",".join(str(v) for v in vs) + f"\n{prime}\n")
        f.write(",\n".join(str(e).replace("**", "^") for e in eqs) + "\n")
    subprocess.run(["msolve", "-f", f"modp_{n}.ms", "-o", f"modp_{n}.out", "-t", "4"], check=True)
    d = ast.literal_eval(open(f"modp_{n}.out").read().strip().rstrip(":"))
    par = d[1] if isinstance(d[1], list) and len(d) == 2 else d
    assert par[4][-1] == 1 and not any(par[4][:-1]), "the area was not the eliminated variable"
    deg, w = par[5][1][0]
    lead = pow(w[-1], -1, prime)
    mine_lead = pow(c[-1] % prime, -1, prime)
    same = deg == len(c) - 1 and all((a * lead - b * mine_lead) % prime == 0 for a, b in zip(w, c))
    print(f"n = {n}, prime {prime}: degree {deg}, agrees with the stored polynomial: {same}")
