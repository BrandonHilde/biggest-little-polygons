"""Number of solutions (with multiplicity) of a zero-dimensional system = number of monomials that are
not divisible by any leading monomial of a Groebner basis.  Reads msolve's `-g 1` output.
usage: python count_std.py leading_ideal.gb"""
import re, sys
t = open(sys.argv[1]).read()
vs = re.search(r"#variable order:\s*(.*)", t).group(1).replace(" ", "").split(",")
body = t[t.index("["):t.rindex("]")].strip("[")
lead = []
for mono in body.replace("\n", "").split(","):
    e = [0] * len(vs)
    for f in mono.split("*"):
        v, _, k = f.partition("^"); e[vs.index(v.strip())] = int(k or 1)
    lead.append(tuple(e))
n = len(vs)
# every variable must have a pure power among the leading monomials, otherwise the count is infinite
cap = [None] * n
for e in lead:
    nz = [i for i in range(n) if e[i]]
    if len(nz) == 1: cap[nz[0]] = min(cap[nz[0]] or 10**9, e[nz[0]])
assert all(c is not None for c in cap), "not zero-dimensional"
sys.setrecursionlimit(10000)
def count(i, cur, alive):
    # alive: leading monomials whose exponents in variables < i are all <= the chosen ones
    if i == n: return 1
    tot = 0
    for k in range(cap[i]):
        cur[i] = k
        if any(all(e[j] <= (cur[j] if j <= i else 0) for j in range(n)) for e in alive): break   # divisible already; larger k too
        nxt = [e for e in alive if e[i] <= k]
        tot += count(i + 1, cur, nxt)
    cur[i] = 0
    return tot
print(count(0, [0] * n, lead))
