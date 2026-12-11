"""Checks of a submitted high-degree area polynomial using OUR equations.
usage: check18.py our_repo h poly(.txt | binary stem) sols.txt digits_file [prime ...]"""
import sys, hashlib, math, random, time, glob
if hasattr(sys, "set_int_max_str_digits"): sys.set_int_max_str_digits(0)
import sympy as sp
sys.path.insert(0, sys.argv[1])
from count_local import build as build_local
from system import build as build_sys
from flint import acb, acb_mat, arb, ctx, fmpz_poly, acb_poly, nmod_poly

h, src, solsf, digf = int(sys.argv[2]), sys.argv[3], sys.argv[4], sys.argv[5]
primes = [int(a) for a in sys.argv[6:]]
t0 = time.time()
if src.endswith(".txt"):
    c = [int(x) for x in open(src).read().split()]
else:
    parts = sorted(glob.glob(src + ".part*"), key=lambda p: int(p.rsplit("part", 1)[1]))
    data = b"".join(open(p, "rb").read() for p in parts)
    MAGIC = b"POLYCOEF2\n"; assert data.startswith(MAGIC)
    pos = len(MAGIC); n = int.from_bytes(data[pos:pos + 8], "big"); pos += 8; c = []
    for _ in range(n):
        neg = data[pos]; e = int.from_bytes(data[pos + 1:pos + 5], "big"); L = int.from_bytes(data[pos + 5:pos + 9], "big"); pos += 9
        v = int.from_bytes(data[pos:pos + L], "big") << e; pos += L
        c.append(-v if neg else v)
    assert pos == len(data)
    del data
    hsh = hashlib.sha256()
    for v in c: hsh.update((str(v) + "\n").encode())
    print("SHA-256 of the text form:", hsh.hexdigest())
print("degree", len(c) - 1, "| largest coefficient digits", max(len(str(abs(v))) for v in c), f"({time.time()-t0:.0f} s)", flush=True)
g = 0
for v in c: g = math.gcd(g, v)
lead = abs(c[-1]); fac = {}
for p in [2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47]:
    while lead % p == 0: lead //= p; fac[p] = fac.get(p, 0) + 1
print("content", g, "| leading coefficient", fac, "cofactor", lead, "digits", len(str(abs(c[-1]))), flush=True)

# --- our own refinement of a few of their solutions, with our equations
vs, eqs = build_local(h)
names = [str(v) for v in vs]
mk = lambda e: eval("lambda " + ",".join(names) + ": " + str(e))
Fl = [mk(e) for e in eqs]; Jl = [[mk(sp.diff(e, v)) for v in vs] for e in eqs]
svs, seqs, Fsys = build_sys(h)
sigma = -(-1) ** h
xs = [sp.Integer(0)] + list(vs[1:h + 1]); ys = [vs[0]] + list(vs[h + 1:])
sub = {}
for j in range(h):
    sub[svs[j]] = (-1) ** j * sigma * (xs[j + 1] - xs[j]); sub[svs[h + j]] = (-1) ** j * (ys[j + 1] - ys[j])
Al = mk(sp.expand(Fsys.subs(sub)))

def refine(z, digits):
    target = int(digits * 3.33) + 64; prec = 53
    x = [acb(complex(w)) for w in z]; extra = 2
    while True:
        prec = min(2 * prec, target); ctx.prec = prec + 32
        dx = acb_mat([[d(*x) for d in row] for row in Jl]).solve(acb_mat([[f(*x)] for f in Fl]))
        x = [(x[i] - dx[i, 0]).mid() for i in range(len(x))]
        if prec == target:
            extra -= 1
            if extra == 0: break
    return Al(*x)

lines = [ln for ln in open(solsf).read().split("\n")[1:] if ln.strip()]
Z = []
for ln in lines:
    v = [float(t) for t in ln.split()]; Z.append([complex(v[2 * i], v[2 * i + 1]) for i in range(len(v) // 2)])
random.seed(20261211)
pick = random.sample(range(len(Z)), 8)
DG = 1500
P = fmpz_poly(c); maxdig = max(len(str(abs(v))) for v in c)
bits = int((maxdig + 4 * DG) * 3.33) + 20000
print("\nour refinement of 8 randomly chosen solutions; log10 of |P(a)| and of |P(a + 1e-1000)|:")
for i in pick:
    a = refine(Z[i], DG)
    ctx.prec = bits
    a = acb(a.real.mid(), a.imag.mid())          # exact midpoint, so the ball of P(a) is rounding only
    PA = acb_poly(P)
    v0 = PA(a); v1 = PA(a + arb(10) ** (-1000))
    l0 = float((abs(v0).upper().log() / arb(10).log()).mid()) if not (abs(v0).upper() == 0) else float("-inf")
    l1 = float((abs(v1).lower().log() / arb(10).log()).mid())
    print(f"  solution {i}: area ~ {complex(a.real.mid(), a.imag.mid()):.10f}   {l0:.0f}   {l1:.0f}", flush=True)

# --- the optimum: the real solution with all corners within distance 1 and the largest area
import numpy as np
best = None
for z in Z:
    if max(abs(w.imag) for w in z) > 1e-8: continue
    a = complex(Al(*[acb(w) for w in z]).real.mid()).real
    x = [0.0] + [w.real for w in z[1:h + 1]]; y = [z[0].real] + [w.real for w in z[h + 1:]]
    pts = np.array([(0.0, y[0] + 1)] + list(zip(x, y)) + [(-p, q) for p, q in zip(x[1:], y[1:])])
    if np.sqrt(((pts[:, None] - pts[None]) ** 2).sum(-1)).max() < 1 + 1e-9 and (best is None or a > best[0]): best = (a, z)
a = refine(best[1], DG)
ctx.prec = bits
ar = a.real.mid()
mine = ar.str(1005, radius=False)
theirs = open(digf).read().strip()
k = 0
while k < min(len(mine), len(theirs)) and mine[k] == theirs[k]: k += 1
print("\nour optimum:", mine[:45], "... agrees with their digits file for", k, "characters of", len(theirs))
from flint import arb_poly
PR = arb_poly(P); eps = arb(10) ** (-1400)
sl, sr = PR(ar - eps), PR(ar + eps)
print("signs of P at our optimum -/+ 1e-1400:", "+" if sl > 0 else "-" if sl < 0 else "?", "+" if sr > 0 else "-" if sr < 0 else "?", flush=True)

# --- factor degrees modulo primes of our choosing
def sums(ds):
    s = {0}
    for x in ds: s |= {y + x for y in s}
    return s
pats = []
for p in primes:
    t1 = time.time()
    fs = nmod_poly([v % p for v in c], p).factor()[1]
    degs = sorted(f.degree() for f, m in fs for _ in range(m))
    pats.append(degs); print(f"prime {p}: factor degrees {degs} ({time.time()-t1:.0f} s)", flush=True)
if pats: print("degrees a whole-number factor could have:", sorted(set.intersection(*[sums(p) for p in pats])))
