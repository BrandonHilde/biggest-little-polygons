"""The best n-gon to high precision, by Newton's method on the critical-point equations.

Usage:  python optimum.py n digits        (prints the area and the angles)
"""
import sys
import mpmath as mp
import shape

START = {
    6: [0.35093018569879547, 1.0042719612706217],
    8: [0.2652408774355318, 0.7358723065862953, 1.141099938709494],
    10: [0.21261019722553756, 0.5807416186734669, 0.8993530201821608, 1.2384900479676726],
    12: [0.17708546603911446, 0.4796899745852676, 0.7426366058540911, 1.0220974950646768,
         1.2953874178065297],
    14: [0.15158273207183734, 0.4086089903445187, 0.6325129208029242, 0.8701411806830974,
         1.1025851657105674, 1.3370268588256913],
    16: [0.13242809847000936, 0.35587570905469595, 0.5508423807910672, 0.7575583537856184,
         0.9598435338978305, 1.1638569216665946, 1.3672163192850422],
}


def solve(n, digits, start=None):
    h = n // 2 - 1
    mp.mp.dps = digits + 30
    b0 = [mp.mpf(v) for v in (start or START[n])]

    def grad(b):
        return [mp.diff(lambda t, j=j: shape.area(b[:j] + [t] + b[j + 1:]), b[j]) for j in range(h)]

    # a starting multiplier from the first equation, at working precision of the start values
    mp.mp.dps = 30
    g = grad(b0)
    lam0 = g[0] / mp.cos(b0[0])
    mp.mp.dps = digits + 30

    def F(*v):
        b, lam = list(v[:h]), v[h]
        out = []
        for j in range(h):
            out.append(dA(b, j) - lam * (-1) ** j * mp.cos(b[j]))
        out.append(shape.closure(b))
        return out

    def dA(b, j):
        # exact derivative: the area is a quadratic form in sines and cosines
        eps = None
        s = [mp.sin(x) for x in b]
        c = [mp.cos(x) for x in b]
        return area_ds(s, c, j) * c[j] - area_dc(s, c, j) * s[j]

    # partial derivatives of the area form, from sympy once
    import sympy as sp
    from system import build
    vs, eqs, Fsym = build(h)
    S, C = vs[:h], vs[h:2 * h]
    dS = [sp.lambdify(S + C, sp.diff(Fsym, S[j]), "mpmath") for j in range(h)]
    dC = [sp.lambdify(S + C, sp.diff(Fsym, C[j]), "mpmath") for j in range(h)]

    def area_ds(s, c, j):
        return dS[j](*s, *c)

    def area_dc(s, c, j):
        return dC[j](*s, *c)

    sol = mp.findroot(F, b0 + [lam0], tol=mp.mpf(10) ** (-digits), maxsteps=200)
    b = [sol[j] for j in range(h)]
    return shape.area(b), b, sol[h]


if __name__ == "__main__":
    n, digits = int(sys.argv[1]), int(sys.argv[2])
    A, b, lam = solve(n, digits)
    mp.mp.dps = digits
    print("area", mp.nstr(A, min(digits, 60)))
    for x in b:
        print("angle", mp.nstr(x, 40))
