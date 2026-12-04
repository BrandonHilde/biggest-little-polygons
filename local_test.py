"""Check the local (chain) form of the critical-point equations on the known optimal polygons.
Cycle vertices v_0..v_2h with v_{2h+1-k} = mirror(v_k), unit edges d_i = v_{i+1} - v_i, pendant above v_0.
Claim (from Trela's conserved momentum): after a vertical shift, for every edge i not touching v_0
    (v_{i-1} + v_i + v_{i+1} + v_{i+2}) . d_i = 0,
and for edge 0:  (v_{-1} + v_0 + v_1 + v_2) . d_0 = sign * (1 - t)(1 + 2t),  t = y_1 - y_0."""
import sys, mpmath as mp
from optimum import solve
mp.mp.dps = 40
for n in (8, 10, 12, 14):
    h = n // 2 - 1; res = solve(n, 40); b = res[1]
    b = [mp.mpf(x) for x in list(b)[:h]]
    p = [(mp.mpf(0), mp.mpf(0))]
    for j in range(h): p.append((p[-1][0] + (-1) ** j * mp.sin(b[j]), p[-1][1] + (-1) ** j * mp.cos(b[j])))
    N = 2 * h + 1
    v = [p[k] if k <= h else (-p[N - k][0], p[N - k][1]) for k in range(N)]
    V = lambda i, s: (v[i % N][0], v[i % N][1] + s)
    def S_dot_d(i, s):
        S = [sum(V(i + k, s)[c] for k in (-1, 0, 1, 2)) for c in (0, 1)]
        d = [V(i + 1, s)[c] - V(i, s)[c] for c in (0, 1)]
        return S[0] * d[0] + S[1] * d[1]
    # the shift s is fixed by one bulk edge (the equation is linear in s); then every other one must hold
    i0 = 1; a0 = S_dot_d(i0, 0); a1 = S_dot_d(i0, 1) - a0; s = -a0 / a1
    bulk = [abs(S_dot_d(i, s)) for i in range(1, h)]
    t = v[1][1] - v[0][1]; lhs = S_dot_d(0, s); rhs = (1 - t) * (1 + 2 * t)
    print(f"n={n}: shift {mp.nstr(s, 12)}; bulk residuals max {mp.nstr(max(bulk), 3)}; edge 0: S.d = {mp.nstr(lhs, 12)}, (1-t)(1+2t) = {mp.nstr(rhs, 12)}, ratio {mp.nstr(lhs / rhs, 12)}; unit check {mp.nstr(abs(mp.hypot(v[1][0]-v[0][0], v[1][1]-v[0][1]) - 1), 3)}")
