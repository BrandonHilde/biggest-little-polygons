"""Critical-point equations in LOCAL form, for counting solutions.  usage: python count_local.py h out.ms prime

Unknowns: the corners v_0 = (0, y0), v_1 .. v_h of the cycle of unit diagonals (v_{2h+1-k} is the mirror
image of v_k), in coordinates centred so that the conserved momentum of Trela's preprint vanishes.
Equations, all quadratic and each touching at most four consecutive corners:
  |v_{i+1} - v_i|^2 = 1                                   (unit diagonals; the middle one gives x_h = 1/2)
  (v_{i-1} + v_i + v_{i+1} + v_{i+2}) . (v_{i+1} - v_i) = 0     for the diagonals not touching v_0
  (v_{-1} + v_0 + v_1 + v_2) . (v_1 - v_0) = -(1 - t)(1 + 2t),  t = y_1 - y_0   (the pendant corner is above v_0)"""
import sys, sympy as sp

def build(h):
    y0 = sp.Symbol("y0"); xs = sp.symbols(f"x1:{h + 1}"); ys = sp.symbols(f"y1:{h + 1}")
    v = {0: (sp.Integer(0), y0)}
    for i in range(1, h + 1): v[i] = (xs[i - 1], ys[i - 1])
    V = lambda i: v[i] if 0 <= i <= h else ((-v[2 * h + 1 - i][0], v[2 * h + 1 - i][1]) if i > h else (-v[-i][0], v[-i][1]))
    dot = lambda a, b: a[0] * b[0] + a[1] * b[1]
    d = lambda i: (V(i + 1)[0] - V(i)[0], V(i + 1)[1] - V(i)[1])
    S = lambda i: tuple(sum(V(i + k)[c] for k in (-1, 0, 1, 2)) for c in (0, 1))
    eqs = [dot(d(i), d(i)) - 1 for i in range(h)] + [2 * xs[h - 1] - 1]
    t = ys[0] - y0
    eqs.append(dot(S(0), d(0)) + (1 - t) * (1 + 2 * t))
    eqs += [dot(S(i), d(i)) for i in range(1, h)]
    return [y0] + list(xs) + list(ys), [sp.expand(e) for e in eqs]

if __name__ == "__main__":
    h, out, p = int(sys.argv[1]), sys.argv[2], sys.argv[3]
    vs, eqs = build(h)
    assert len(vs) == len(eqs) == 2 * h + 1
    with open(out, "w") as f:
        f.write(",".join(map(str, vs)) + "\n" + p + "\n" + ",\n".join(str(e).replace("**", "^") for e in eqs) + "\n")
