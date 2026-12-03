"""Turn msolve's exact description of the best small n-gon into a Lean file that proves, with Lean's
kernel doing the arithmetic, that a strictly convex small n-gon with that exact area exists.

Usage (from the repository root):  python lean/gen_polygon.py 12

Reads h5.out (msolve's output for n = 2*5 + 2) and area12.txt, writes
lean/LittlePolygons/Exact12.lean. Every check the Lean file asks of the kernel is first repeated
here by the same procedure, so a file is only written if its checks are going to pass.

msolve gives each unknown as  -v(A) / (c * w'(A)),  with v a polynomial, c a whole number and w the
polynomial for the area A. So every corner is (cx(A) / D(A), cy(A) / D(A)) for whole-number
polynomials cx, cy and one common D.
"""
import ast
import sys
from fractions import Fraction
from math import lcm

import mpmath as mp

sys.path.insert(0, ".")
import optimum  # noqa: E402

n = int(sys.argv[1])
h = n // 2 - 1
SIG = 30                      # significant digits kept in the brackets
CHUNK = 40                    # coefficients per Lean definition


# ---------- the same arithmetic as lean/LittlePolygons/Basic.lean ----------
def padd(p, q):
    m = min(len(p), len(q))
    return [p[k] + q[k] for k in range(m)] + (p[m:] if len(p) > m else q[m:])


def evZ(l, b):
    total = 0
    for c in reversed(l):
        total = c + b * total
    return total


def l1(l):
    return sum(abs(c) for c in l)


def lip(l):
    total, tail = 0, 0
    for c in reversed(l):                 # lip (c :: l) = l1 l + lip l
        total, tail = tail + total, tail + abs(c)
    return total


def evG(m, w, l):
    g, p = 0, 1
    for c in reversed(l):
        g, p = c * (p * w) + m * g, p * w
    return g, p


def unpack(b, fuel, z):
    digits = []
    for _ in range(fuel):
        dgt = (z + b // 2) % b - b // 2
        digits.append(dgt)
        z = (z - dgt) // b
    return digits


def vanishes(b, fuel, P, value, norm):
    pb = evZ(P, b)
    q = unpack(b, fuel, value // pb)
    return value == evZ(q, b) * pb and norm + l1(q) * l1(P) < b


def diff(p, q):
    return p[0] - q[1], p[1] - q[0]


def sq_low(b):
    return b[0] * b[0] if b[0] > 0 else b[1] * b[1] if b[1] < 0 else Fraction(0)


def sq_high(b):
    return max(b[0] * b[0], b[1] * b[1])


def mul_low(a, b):
    return min(a[0] * b[0], a[0] * b[1], a[1] * b[0], a[1] * b[1])


def mul_high(a, b):
    return max(a[0] * b[0], a[0] * b[1], a[1] * b[0], a[1] * b[1])


def dist_far(p1, q1, p2, q2, D):
    return sq_high(diff(p1, q1)) + sq_high(diff(p2, q2)) <= sq_low(D)


def cross_far(px, py, qx, qy, rx, ry):
    return 0 < mul_low(diff(qx, px), diff(ry, py)) - mul_high(diff(qy, py), diff(rx, px))


def trim(p):
    p = list(p)
    while p and p[-1] == 0:
        p.pop()
    return p


# ---------- the exact description ----------
P = [int(x) for x in open(f"area{n}.txt").read().split()]
d = len(P) - 1
par = ast.literal_eval(open(f"h{h}.out").read().strip().rstrip(":"))[1]
names = par[3]
w_poly = par[5][1][0][1]
dw = par[5][1][1][1]
params = par[5][1][2]
assert names[-1] == "A" and len(params) == len(names) - 1
common = 1
for v, c in params:
    common = lcm(common, c)
D = [common * c for c in dw]
num = {name: [-(common // c) * coef for coef in v[1]] for name, (v, c) in zip(names, params)}

DIGITS = 2 * max(len(str(abs(c))) for c in D) + 100       # enough to see through the cancellation
A_num, b_num, _ = optimum.solve(n, DIGITS)
mp.mp.dps = DIGITS
if mp.polyval(D[::-1], A_num) < 0:
    D = [-c for c in D]
    num = {k: [-c for c in v] for k, v in num.items()}

# corners p_0 .. p_h on the cycle, then the polygon in counterclockwise order
px, py = [[]], [[]]
for j in range(h):
    sg = (-1) ** j
    px.append(padd(px[-1], [sg * c for c in num[f"s{j}"]]))
    py.append(padd(py[-1], [sg * c for c in num[f"c{j}"]]))


def cyc(k):
    """Corner p_k for any k in 0..2h: (name of x polynomial, sign, name of y polynomial)."""
    return (k, 1) if k <= h else (2 * h + 1 - k, -1)


corners = [("q", 1)]                                     # (which, sign of x)
for k in range(1, 2 * h, 2):                             # left side, top to bottom: mirrors
    j, sg = cyc(k)
    corners.append((j, -sg))
corners.append((0, 1))
for k in range(2 * h - 1, 0, -2):                        # right side, bottom to top
    corners.append(cyc(k))
assert len(corners) == n


def poly_x(c):
    which, sg = c
    if which == "q":
        return []
    return trim([sg * v for v in px[which]])


def poly_y(c):
    which, _ = c
    return list(D) if which == "q" else trim(py[which])


CX = [poly_x(c) for c in corners]
CY = [poly_y(c) for c in corners]
Dn = mp.polyval(D[::-1], A_num)
pts = [(mp.polyval(CX[i][::-1], A_num) / Dn if CX[i] else mp.mpf(0),
        mp.polyval(CY[i][::-1], A_num) / Dn if CY[i] else mp.mpf(0)) for i in range(n)]
shoe = sum(pts[i][0] * pts[(i + 1) % n][1] - pts[(i + 1) % n][0] * pts[i][1] for i in range(n)) / 2
assert abs(shoe - A_num) < mp.mpf(10) ** -40, (shoe, A_num)
unit = []
for i in range(n):
    for j in range(i + 1, n):
        dist = mp.sqrt((pts[i][0] - pts[j][0]) ** 2 + (pts[i][1] - pts[j][1]) ** 2)
        assert dist < 1 + mp.mpf(10) ** -30
        if abs(dist - 1) < mp.mpf(10) ** -30:
            unit.append((i, j))
assert len(unit) == n, unit

# ---------- exact identities: pick the base ----------
FUEL = 2 * d + 4
norms_x = [l1(p) for p in CX]
norms_y = [l1(p) for p in CY]
lD = l1(D)


def exact_ok(B):
    PB = evZ(P, B)
    vx = [evZ(p, B) for p in CX]
    vy = [evZ(p, B) for p in CY]
    vD = evZ(D, B)
    for i, j in unit:
        value = (vx[i] - vx[j]) ** 2 + (vy[i] - vy[j]) ** 2 - vD * vD
        norm = (norms_x[i] + norms_x[j]) ** 2 + (norms_y[i] + norms_y[j]) ** 2 + lD * lD
        if not vanishes(B, FUEL, P, value, norm):
            return False
    value = sum(vx[i] * vy[(i + 1) % n] - vx[(i + 1) % n] * vy[i] for i in range(n)) - 2 * B * vD * vD
    norm = sum(norms_x[i] * norms_y[(i + 1) % n] + norms_x[(i + 1) % n] * norms_y[i]
               for i in range(n)) + 2 * (lD * lD)
    return vanishes(B, FUEL, P, value, norm)


power = 50
while not exact_ok(10 ** power):
    power += 50 if power < 500 else 250
    assert power < 40000
B = 10 ** power
print(f"n = {n}: degree {d}, exact identities pass with base 10^{power}")


# ---------- brackets: pick the interval ----------
def round_out(lo, hi):
    """Fractions a <= lo and b >= hi with about SIG significant digits."""
    scale = max(abs(lo), abs(hi))
    if scale == 0:
        return Fraction(0), Fraction(0)
    e = len(str(abs(scale.numerator))) - len(str(scale.denominator)) - SIG
    unit_ = Fraction(10) ** e
    a = (lo / unit_).__floor__() * unit_
    b = -((-hi / unit_).__floor__()) * unit_
    return a, b


def brackets(m, w, l):
    g, p = evG(m, w, l)
    L = lip(l)
    lo = Fraction(g * w - L * p, p * w)
    hi = Fraction(g * w + L * p, p * w)
    a, b = round_out(lo, hi)
    assert a * (p * w) <= g * w - L * p and g * w + L * p <= b * (p * w)
    return a, b


def try_width(W):
    w = 10 ** W
    mp.mp.dps = W + 30
    A_hi, _, _ = optimum.solve(n, W + 10)
    mp.mp.dps = W + 30
    m = int(mp.floor(A_hi * w))
    g0, _ = evG(m, w, P)
    g1, _ = evG(m + 1, w, P)
    if g0 * g1 > 0:
        return None
    bX = [brackets(m, w, p) for p in CX]
    bY = [brackets(m, w, p) for p in CY]
    bD = brackets(m, w, D)
    if bD[0] <= 0:
        return None
    uset = set(unit)
    for i in range(n):
        for j in range(n):
            if (i, j) in uset or (j, i) in uset:
                continue
            if not dist_far(bX[i], bX[j], bY[i], bY[j], bD):
                return None
    for i in range(n):
        i1 = (i + 1) % n
        for j in range(n):
            if j == i or j == i1:
                continue
            if not cross_far(bX[i], bY[i], bX[i1], bY[i1], bX[j], bY[j]):
                return None
    return m, w, bX, bY, bD


W = 40
while True:
    got = try_width(W)
    if got:
        break
    W += 20 if W < 200 else 100
    assert W < 20000
m, w, bX, bY, bD = got
print(f"         brackets pass with an interval of width 10^-{W}")


# ---------- write the Lean file ----------
def lean_int(c):
    return str(c) if c >= 0 else f"({c})"


def lean_list_defs(name, coeffs, doc):
    """One or more definitions; long lists are split so that Lean reads them quickly."""
    if len(coeffs) <= CHUNK:
        return f"/-- {doc} -/\ndef {name} : List ℤ := [{', '.join(map(str, coeffs))}]\n"
    parts = [coeffs[k:k + CHUNK] for k in range(0, len(coeffs), CHUNK)]
    out = []
    for k, part in enumerate(parts):
        out.append(f"def {name}_{k} : List ℤ := [{', '.join(map(str, part))}]\n")
    out.append(f"/-- {doc} -/\ndef {name} : List ℤ := "
               + " ++ ".join(f"{name}_{k}" for k in range(len(parts))) + "\n")
    return "\n".join(out)


def lean_q(fr):
    if fr.denominator == 1:
        return f"({fr.numerator} : ℚ)" if fr.numerator >= 0 else f"(({fr.numerator}) : ℚ)"
    return f"(({fr.numerator}) / {fr.denominator} : ℚ)"


def lean_pair(b):
    return f"({lean_q(b[0])}, {lean_q(b[1])})"


L = []
add = L.append
add("import LittlePolygons.Basic\n")
add(f"""/-!
# A small {n}-gon whose area is an exact algebraic number

Generated by `lean/gen_polygon.py {n}`. The polynomial `P` has degree {d}. Corner `i` of the polygon
is `(cx i (x) / D(x), cy i (x) / D(x))` for the root `x` of `P` near
{mp.nstr(A_num, 20)}.

`small_{n}` says: there is a real number `x` in a stated interval of width `10⁻¹²` with `P(x) = 0`
such that some strictly convex polygon with {n} corners, no two more than 1 apart, has area `x`.
It does not say that no small {n}-gon has a larger area.
-/

namespace LittlePolygons.Exact{n}
""")
add(lean_list_defs("P", P, "The polynomial for the area, constant term first."))
add(lean_list_defs("D", D, "The common denominator of the coordinates."))
# distinct coordinate polynomials
defs = {}


def name_of(poly, prefix):
    key = tuple(poly)
    if key not in defs:
        neg = tuple(-c for c in poly)
        if poly and neg in defs:
            nm = f"{prefix}{len(defs)}"
            defs[key] = nm
            add(f"def {nm} : List ℤ := psmul (-1) {defs[neg]}\n")
        elif key == tuple(D):
            defs[key] = "D"
        elif not poly:
            defs[key] = "([] : List ℤ)"
        else:
            nm = f"{prefix}{len(defs)}"
            defs[key] = nm
            add(lean_list_defs(nm, poly, "A coordinate polynomial."))
    return defs[key]


nx = [name_of(p, "c") for p in CX]
ny = [name_of(p, "c") for p in CY]
add(f"/-- Numerators of the first coordinates, corners in counterclockwise order. -/\n"
    f"def cx : Fin {n} → List ℤ := ![{', '.join(nx)}]\n")
add(f"/-- Numerators of the second coordinates. -/\n"
    f"def cy : Fin {n} → List ℤ := ![{', '.join(ny)}]\n")
add(f"def m : ℤ := {m}\n")
add(f"def w : ℤ := 10 ^ {W}\n")
add(f"def B : ℤ := 10 ^ {power}\n")
add(f"def bx : Fin {n} → ℚ × ℚ := ![{', '.join(lean_pair(b) for b in bX)}]\n")
add(f"def bY : Fin {n} → ℚ × ℚ := ![{', '.join(lean_pair(b) for b in bY)}]\n")
add(f"def bD : ℚ × ℚ := {lean_pair(bD)}\n")
add(f"/-- The pairs of corners exactly 1 apart. -/\n"
    f"def unit : List (Fin {n} × Fin {n}) := [{', '.join(f'({i}, {j})' for i, j in unit)}]\n")
add("""/-- `x` is a root of `P` in the chosen short interval. -/
def Root (x : ℝ) : Prop := (m : ℝ) / w ≤ x ∧ x ≤ ((m : ℝ) + 1) / w ∧ ev P x = 0

theorem w_pos : 0 < w := by decide +kernel

theorem m_nonneg : 0 ≤ m := by decide +kernel

theorem m_le : m + 1 ≤ w := by decide +kernel

theorem root_exists : ∃ x : ℝ, Root x :=
  exists_root_int P m w w_pos (by decide +kernel)

theorem within_D {x : ℝ} (hx : Root x) : Within (ev D x) bD :=
  within_of_br m w w_pos m_nonneg m_le x hx.1 hx.2.1 D bD (by decide +kernel)
""")
for i in range(n):
    add(f"theorem within_x{i} {{x : ℝ}} (hx : Root x) : Within (ev (cx {i}) x) (bx {i}) :=\n"
        f"  within_of_br m w w_pos m_nonneg m_le x hx.1 hx.2.1 _ _ (by decide +kernel)\n")
    add(f"theorem within_y{i} {{x : ℝ}} (hx : Root x) : Within (ev (cy {i}) x) (bY {i}) :=\n"
        f"  within_of_br m w w_pos m_nonneg m_le x hx.1 hx.2.1 _ _ (by decide +kernel)\n")
add(f"theorem within_x {{x : ℝ}} (hx : Root x) : ∀ i, Within (ev (cx i) x) (bx i) := by\n"
    f"  intro i\n  fin_cases i\n  exacts [{', '.join(f'within_x{i} hx' for i in range(n))}]\n")
add(f"theorem within_y {{x : ℝ}} (hx : Root x) : ∀ i, Within (ev (cy i) x) (bY i) := by\n"
    f"  intro i\n  fin_cases i\n  exacts [{', '.join(f'within_y{i} hx' for i in range(n))}]\n")
add(f"theorem convex_checks : ∀ i j : Fin {n}, j ≠ i → j ≠ i + 1 →\n"
    f"    crossFar (bx i) (bY i) (bx (i + 1)) (bY (i + 1)) (bx j) (bY j) = true := by\n"
    f"  decide +kernel\n")
add(f"theorem far_checks : ∀ i j : Fin {n}, (i, j) ∈ unit ∨ (j, i) ∈ unit ∨\n"
    f"    distFar (bx i) (bx j) (bY i) (bY j) bD = true := by\n  decide +kernel\n")
for k, (i, j) in enumerate(unit):
    add(f"theorem unit_{k} : vanishes B {FUEL} P (distExpr D (cx {i}) (cy {i}) (cx {j}) (cy {j})) = true := by\n"
        f"  decide +kernel\n")
chain = "forall_nil"
for k in reversed(range(len(unit))):
    chain = f"forall_cons unit_{k} ({chain})"
add(f"theorem unit_checks : ∀ p ∈ unit,\n"
    f"    vanishes B {FUEL} P (distExpr D (cx p.1) (cy p.1) (cx p.2) (cy p.2)) = true :=\n  {chain}\n")
add(f"theorem area_check : vanishes B {FUEL} P (areaExpr D cx cy) = true := by\n  decide +kernel\n")
add(f"""theorem small_at_root (x : ℝ) (hx : Root x) : SmallPolygon {n} x :=
  small_of_cert x P D cx cy bx bY bD unit B {FUEL} hx.2.2 (within_D hx) (by decide +kernel)
    (within_x hx) (within_y hx) convex_checks far_checks unit_checks area_check
""")
lo12 = int(mp.floor(A_num * 10 ** 12))
lo_txt = f"0.{lo12:012d}"
hi_txt = f"0.{lo12 + 1:012d}"
add(f"""/-- **There is a strictly convex small {n}-gon whose area is a root of `P`, between {lo_txt}
and {hi_txt}.** -/
theorem small_{n} :
    ∃ x : ℝ, {lo_txt} < x ∧ x < {hi_txt} ∧ ev P x = 0 ∧ SmallPolygon {n} x := by
  obtain ⟨x, hx⟩ := root_exists
  refine ⟨x, ?_, ?_, hx.2.2, small_at_root x hx⟩
  · refine lt_of_lt_of_le ?_ hx.1
    simp only [m, w]
    norm_num
  · refine lt_of_le_of_lt hx.2.1 ?_
    simp only [m, w]
    norm_num

end LittlePolygons.Exact{n}
""")
path = f"lean/LittlePolygons/Exact{n}.lean"
open(path, "w").write("\n".join(L))
print(f"         wrote {path}")
