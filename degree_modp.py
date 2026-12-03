"""The degree of the area's polynomial, without computing the polynomial.

Usage:  python degree_modp.py n prime [prime ...]        (primes below 2^30)

msolve eliminates the equations modulo each prime. The result is the true polynomial reduced modulo
that prime, so a factor over the whole numbers would show up, modulo every prime, as a product of
some of the factors found there. If the only degrees that can be formed this way for all the primes
at once are 0 and the full degree, the polynomial does not factor.
"""
import ast, subprocess, sys
from flint import nmod_poly
from system import build

n = int(sys.argv[1])
h = n // 2 - 1
vs, eqs, F = build(h)
patterns = []
for prime in [int(a) for a in sys.argv[2:]]:
    with open(f"deg_{n}.ms", "w") as f:
        f.write(",".join(str(v) for v in vs) + f"\n{prime}\n")
        f.write(",\n".join(str(e).replace("**", "^") for e in eqs) + "\n")
    subprocess.run(["msolve", "-f", f"deg_{n}.ms", "-o", f"deg_{n}.out", "-t", "4"], check=True,
                   stderr=subprocess.DEVNULL)
    d = ast.literal_eval(open(f"deg_{n}.out").read().strip().rstrip(":"))
    par = d[1] if isinstance(d[1], list) and len(d) == 2 else d
    assert par[4][-1] == 1 and not any(par[4][:-1]), "the area was not the eliminated variable"
    deg, w = par[5][1][0]
    degs = sorted(f.degree() for f, mult in nmod_poly(w, prime).factor()[1] for _ in range(mult))
    patterns.append(degs)
    print(f"n = {n}, prime {prime}: degree {deg}, factor degrees {degs}")


def sums(ds):
    s = {0}
    for x in ds:
        s |= {y + x for y in s}
    return s


print("degrees a factor over the whole numbers could have:",
      sorted(set.intersection(*[sums(p) for p in patterns])))
