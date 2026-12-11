"""Check every line of a submitted solutions file against OUR local equations (count_local.py):
residuals, distinctness, closure under conjugation, number of real ones.
usage: allsols.py our_repo h sols.txt"""
import sys
import numpy as np
import sympy as sp
sys.path.insert(0, sys.argv[1])
from count_local import build
h, fin = int(sys.argv[2]), sys.argv[3]
vs, eqs = build(h)
f = sp.lambdify(vs, eqs, "numpy")
Z = []
for ln in open(fin).read().split("\n")[1:]:
    if ln.strip():
        v = np.array([float(t) for t in ln.split()]); Z.append(v[0::2] + 1j * v[1::2])
Z = np.array(Z)
print("solutions:", Z.shape)
R = np.array([np.max(np.abs(np.array(f(*z), dtype=complex))) / (1 + np.max(np.abs(z)) ** 2) for z in Z])
print("largest scaled residual of our equations:", R.max(), " count above 1e-8:", int((R > 1e-8).sum()))
real = np.max(np.abs(Z.imag), axis=1) < 1e-8
print("real:", int(real.sum()))
# distinctness: nearest-neighbour distance via sorting on a random projection
rng = np.random.default_rng(0)
w = rng.normal(size=Z.shape[1]) + 1j * rng.normal(size=Z.shape[1])
key = Z @ w
order = np.argsort(key.real)
mind = np.inf
for a in range(len(order)):
    i = order[a]
    for b in range(a + 1, min(a + 40, len(order))):
        j = order[b]
        if key.real[j] - key.real[i] > 1e-3: break
        mind = min(mind, np.max(np.abs(Z[i] - Z[j])))
print("smallest distance found between two solutions (close in projection):", mind)
# conjugation closure
keyc = np.conj(Z) @ w
ks = np.sort_complex(np.round(key, 6)); kc = np.sort_complex(np.round(keyc, 6))
print("closed under conjugation (projection test):", bool(np.allclose(ks, kc, atol=1e-5)))
