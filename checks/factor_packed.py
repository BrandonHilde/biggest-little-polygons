"""Factor degrees of a packed polynomial modulo several primes. usage: factor18.py stem prime..."""
import sys, glob, time
from flint import nmod_poly
src = sys.argv[1]
parts = sorted(glob.glob(src + ".part*"), key=lambda p: int(p.rsplit("part", 1)[1]))
data = b"".join(open(p, "rb").read() for p in parts)
MAGIC = b"POLYCOEF2\n"; assert data.startswith(MAGIC)
pos = len(MAGIC); n = int.from_bytes(data[pos:pos + 8], "big"); pos += 8; c = []
for _ in range(n):
    neg = data[pos]; e = int.from_bytes(data[pos + 1:pos + 5], "big"); L = int.from_bytes(data[pos + 5:pos + 9], "big"); pos += 9
    v = int.from_bytes(data[pos:pos + L], "big") << e; pos += L
    c.append(-v if neg else v)
assert pos == len(data); del data
def sums(ds):
    s = {0}
    for x in ds: s |= {y + x for y in s}
    return s
common = None
for p in [int(a) for a in sys.argv[2:]]:
    t = time.time()
    assert c[-1] % p
    degs = sorted(f.degree() for f, m in nmod_poly([v % p for v in c], p).factor()[1] for _ in range(m))
    common = sums(degs) if common is None else common & sums(degs)
    print(f"prime {p}: factor degrees {degs} ({time.time()-t:.0f} s); possible factor degrees so far: {len(common)}", flush=True)
print("degrees a whole-number factor could have:", sorted(common))
