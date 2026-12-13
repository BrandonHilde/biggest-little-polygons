# Exact areas of the biggest little polygons

A polygon is *small* when no two of its corners are more than 1 apart. For each number of sides
n, which small n-gon has the largest area? For odd n the regular polygon wins. For even n it does
not, and the best area is an awkward algebraic number: a root of a polynomial with whole-number
coefficients.

| sides  | best area                   | degree of its polynomial | largest coefficient | exact value first given by         |
| ------ | --------------------------- | ------------------------ | ------------------- | ---------------------------------- |
| 6      | 0.67498144293010470368…     | 10                       | 6 digits            | Graham, 1975                       |
| 8      | 0.72686848275162676683…     | 42                       | 32 digits           | Audet, Hansen and Svrtan, 2021     |
| 10     | 0.74913734587783027062…     | 152                      | 146 digits          | Hurst, 2025                        |
| **12** | **0.76072987344879621517…** | **526**                  | 587 digits          | **this repository** ([OEIS A403175](https://oeis.org/A403175)) |
| **14** | **0.76753101112075220295…** | **1762**                 | 2,226 digits        | **this repository**                |
| **16** | **0.77186132198057087157…** | **5806**                 | 8,048 digits        | **[shankarsivarajan](https://github.com/shankarsivarajan)** ([pull request 1](https://github.com/BrandonHilde/biggest-little-polygons/pull/1), see `exact/`) |
| **18** | **0.77478816507449425709…** | **18884**                | 28,314 digits       | **[shankarsivarajan](https://github.com/shankarsivarajan)** ([pull request 2](https://github.com/BrandonHilde/biggest-little-polygons/pull/2), see `exact/`) |

The polynomials are in `area6.txt`, `area8.txt`, `area10.txt`, `area12.txt`, `area14.txt` and `area16.txt`: one
coefficient per line, constant term first. `area12_digits.txt`, `area14_digits.txt` and
`area16_digits.txt` and `area18_digits.txt` give the new areas to 1,000 decimal places.

The 18-sided polynomial is too large for a text file on GitHub (463 MB), so it is stored in binary in
`area18.bin.part1` and `area18.bin.part2` (162 MB together). `python coeffs_bin.py unpack area18.bin area18.txt`
rebuilds the text file in the same format as the others, in about 45 seconds; its SHA-256 is
`af4b495a6460c6b3a8977196b3210ef4ff1fa46fed6fda47ae12872f5b804fcc`.

## What is new and what is not

The rows for 6, 8 and 10 sides reproduce published results. They are here as a test of the method:
the 6-sided polynomial is Graham's, and the 10-sided one equals, coefficient for coefficient, the
polynomial in OEIS entry A383173.

The rows for 12, 14 and 16 sides are, as far as I could find on 3 December 2026, not in the literature.
MathWorld's table (updated 2 December 2026) stops at 10 sides, the OEIS has no entry for the digits
of the 12-sided area, and the papers I found give these areas only as decimals.

Since then the digits of the 12-sided area have been entered in the OEIS as
[A403175](https://oeis.org/A403175), approved on 11 December 2026, which links back to this repository.

The 16- and 18-sided polynomials were contributed by GitHub user [shankarsivarajan](https://github.com/shankarsivarajan) on 11 December 2026
(pull requests [#1](https://github.com/BrandonHilde/biggest-little-polygons/pull/1) and [#2](https://github.com/BrandonHilde/biggest-little-polygons/pull/2)), who rebuilt them from numerical roots on a larger machine; this repository
had only the degree 5806 and the count 18,884. The literature search above was not repeated for 18 sides.

**Statement for 12 sides.** The area 0.760729873448796215170014472741962403644…
is a root of the polynomial in `area12.txt`. That polynomial is irreducible, so the area is an
algebraic number of degree 526. It is the polynomial's only real root between 0.75 and 1.

**Statement for 14 sides.** The area 0.767531011120752202950024971116108083629…
is a root of the polynomial in `area14.txt`, which is irreducible of degree 1762.

**Statement for 16 sides.** The area 0.771861321980570871575459416227772197444… is a root of the
polynomial in `area16.txt`, which is irreducible of degree 5806 (coefficients up to 8,048 digits). The
degree was first found by `degree_modp.py`: the equations have 5806 solutions modulo each of four primes, and
the ways the polynomial splits modulo those primes (1073741789, 998244353, 754974721, 469762049)
leave no possible degree for a factor other than 0 and 5806. A rational elimination with msolve would
need about a thousand primes at 11 minutes each, so the polynomial was instead rebuilt from all 5806
numerical solutions (see "How the 16-sided polynomial was computed" below, and `exact/` for the
scripts) and checked against msolve modulo two primes. Unlike 12 and 14 sides, the regular-17-gon bound does not isolate the root: a second
real root, 0.773262, lies below it and is ruled out because its critical point is not a small polygon.

**Statement for 18 sides.** The area 0.774788165074494257094912747818149462866… is a root of the
polynomial in `area18.bin.part1` and `.part2`, which is irreducible of degree 18884 (coefficients up to 28,314
digits). It was computed in the same way as the 16-sided one, from all 18,884 certified numerical
solutions refined to 60,000 digits. An msolve elimination modulo a prime would need about 24 GB, more
than the machine used here, so unlike 16 sides there is no modular cross-check; the evidence is the
integrality of the rebuilt coefficients (within 10⁻³¹⁶⁸⁹), irreducibility, and the optimum computed
separately being a root. The regular-19-gon bound isolates the root again: the only real critical point
with area between 0.774788 and the regular 19-gon (0.776456) is the optimum.

**The degrees by a second method.** `count_gen.py` writes the same equations without the area, and
`count_std.py` counts their solutions from the leading terms of a Gröbner basis modulo one prime
(`msolve -g 1`). This gives 10, 42, 152, 526, 1762 and 5806 again, far more cheaply: 6 seconds for
14 sides and 6 minutes (2 GB) for 16. By my estimate 18 sides would need about 24 GB, more than
this machine has. `newton.py` computes what Newton-polytope theory predicts for equations of this
shape with generic coefficients: 2^h (2^h − 1) solutions for n = 2h + 2 sides, that is 12, 56, 240,
992, 4032, 16256. The true degrees are much smaller, so these equations are far from generic. I
found no formula for the six degrees: none among sums of up to four standard sequences (powers,
binomial, central trinomial and Motzkin numbers), and no short recurrence.

## Beyond 16 sides: counting the solutions numerically

**A local form of the equations.** Trela's preprint shows that the critical equations have a conserved
"momentum". Writing the corners of the cycle of unit diagonals as v_0, …, v_2h (v_0 on the mirror line)
in coordinates where that momentum is zero, the equations become short and local (`count_local.py`):

    |v_{i+1} − v_i|² = 1
    (v_{i−1} + v_i + v_{i+1} + v_{i+2}) · (v_{i+1} − v_i) = 0            for diagonals not touching v_0
    (v_{−1} + v_0 + v_1 + v_2) · (v_1 − v_0) = −(1 − t)(1 + 2t),  t = y_1 − y_0

`local_test.py` checks these on the known optimal polygons (residuals below 10⁻⁶⁰), and the Gröbner
count of this system gives 10, 42, 152, 526, 1762 again. It is no cheaper for a Gröbner basis, but it
suits numerical path tracking.

**Path tracking.** `count_hc.jl` solves the local system with HomotopyContinuation.jl (polyhedral
homotopy, 4^h paths) and certifies every solution found with interval arithmetic. For 6 to 16 sides
it returns exactly the known degrees, and its counts of real solutions for 12 and 14 sides (78 and
172) agree with the real roots of our polynomials. 16 sides takes 36 seconds.

| sides  | solutions of the critical equations | of which real | how obtained                                                                            |
| ------ | ----------------------------------- | ------------- | --------------------------------------------------------------------------------------- |
| 4      | 2                                   |               | Gröbner basis                                                                           |
| 6      | 10                                  | 6             | Gröbner basis and path tracking                                                         |
| 8      | 42                                  | 14            | Gröbner basis and path tracking                                                         |
| 10     | 152                                 | 34            | Gröbner basis and path tracking                                                         |
| 12     | 526                                 | 78            | Gröbner basis and path tracking                                                         |
| 14     | 1762                                | 172           | Gröbner basis and path tracking                                                         |
| 16     | 5806                                | 370           | Gröbner basis and path tracking                                                         |
| **18** | **18,884**                          | 816           | path tracking, five runs, all 18,884; equal to the degree of the irreducible polynomial |
| **20** | **at least 60,846**                 | 1704          | path tracking, pooled over four runs                                                    |
| **22** | **at least 194,482**                | 3694          | path tracking, one run                                                                  |

What the last two rows mean, and do not mean (the 18-sided count is confirmed by the degree of its polynomial):

- Each counted solution is certified and distinct, so each number is a proved **lower bound** for the
  number of solutions. It is not a proved exact count: a path can fail, and for 20 sides three of
  four runs found 60,845 and one found 60,846. `count_hc_union.jl` pools several runs for that reason.
  The 22-sided number comes from a single run in which 2% of the paths failed, so it may be low.
- They count solutions of the critical equations. That this equals the degree of the area's polynomial
  is proved up to 16 sides, where the polynomial or its factor pattern was computed, and holds for 18
  sides as far as the reconstructed polynomial is trusted.
- With these terms there is still no formula: no recurrence with constant coefficients up to order 4,
  none with polynomial coefficients of order 1 or 2 and low degree, and no combination of up to four
  sequences from a library of 67 (powers, binomial and trinomial coefficients with polynomial factors).
  The ratio of consecutive terms falls steadily (4.2, 3.62, 3.46, 3.35, 3.30, 3.25, 3.22, 3.20) and
  appears to tend to 3.

Logs are in `logs/`.

## What the statement rests on

- **The shape of the best polygon.** Foster and Szabó (2007) proved that in a best small n-gon with
  n even, the pairs of corners at distance exactly 1 form a cycle through n − 1 corners plus one
  extra pair. The equations here also assume the polygon is mirror-symmetric. For 12, 14 and 16 sides
  that rests on Trela's preprint (arXiv 2608.15666, August 2026), which proves the best polygon is
  unique and therefore symmetric. Without that preprint, the statement is about the best
  mirror-symmetric polygon with that pattern of unit distances.
- **A computer algebra system.** The polynomial comes from `msolve` 0.11.0, which eliminates all
  unknowns except the area from the equations that a best polygon must satisfy.
- **Why this root.** The best area must be a root of the polynomial. It cannot be below the area of
  the polygon found here. It cannot exceed the area of the regular polygon with one more side
  (0.76631 for 13 sides, 0.77106 for 15), because a polygon with n corners is a degenerate polygon
  with n + 1 corners and the regular one is best for odd numbers of sides (Reinhardt, 1922). Only
  one real root lies in that range. For 14 sides this sharper bound is needed: the polynomial has
  another real root at 0.77424, below the cruder bound π/4 = 0.78540.
- **Why this root, 16 sides.** Here the range from 0.771861 to the regular 17-gon (0.774230) holds two
  real roots, 0.7718613… and 0.7732617…. The second comes from a real critical point whose corners are
  1.947 apart, so it is not a small polygon. All 5806 critical points are known (5806 certified
  solutions, equal to the degree), so no other small polygon has a critical area in that range. The
  same check shows the 14-sided root at 0.77424 also belongs to a configuration with corners 1.92 apart.

## How the 16- and 18-sided polynomials were computed

The polynomial in `area16.txt` was not obtained by a rational elimination. Instead:

1. **All the solutions.** HomotopyContinuation.jl solves the local critical-point system
   (`count_hc_gen.py 7`, as in `count_hc.jl`); three runs with different seeds were pooled and every
   solution certified with interval arithmetic. Each run gives the same 5806 distinct certified
   solutions (370 real), equal to the degree found modulo primes, so none is missing.
2. **High precision.** Every solution is polished with Newton's method in python-flint ball arithmetic to
   20,000 digits (residuals below 10⁻²⁰⁰⁷²), and the area is evaluated at each: about 7 minutes on 24 cores.
3. **The polynomial.** The product of (A − A_i) over all 5806 areas is multiplied out; the common
   denominator of its coefficients is found with continued fractions, and the coefficients are rounded.
   Every coefficient times the denominator lies within 10⁻¹¹⁹⁵⁵ of an integer. About 2 minutes.

The result has coefficients of up to 8,048 digits, and leading coefficient
2^13773 · 3^2140 · 5^212 · 7^8 · 13^4 · 17^2 · 37^2 (5,333 digits). For comparison, the leading
coefficients for 10, 12 and 14 sides are 2^277 · 3^18, 2^1063 · 3^110 · 5^7 and 2^3915 · 3^528 · 5^44.

The same procedure, run on 14 sides at 6,000 digits, returns `area14.txt` coefficient for coefficient.

For 18 sides the same three steps were run on the 18,884 solutions (816 real) at 60,000 digits: 2
minutes of path tracking, 77 minutes of refinement on 28 cores and 20 minutes of reconstruction. Every
coefficient times the denominator lies within 10⁻³¹⁶⁸⁹ of an integer. The coefficients have up to 28,314
digits; the leading coefficient is 2^47546 · 3^8358 · 5^863 · 7^72 · 13^24 · 17^6 · 37^6 · 41^4 (19,015 digits).

The scripts are in `exact/` (`hc_dump.jl`, `refine.py`, `reconstruct.py`, plus `modp16.py` for the
modular check and `feasible.py` for the real critical points), with the commands in `exact/README.md`.
`exact/sols16.txt` and `exact/sols18.txt` hold the certified solutions, so the reconstructions can be repeated
without Julia.

The reconstruction is not a proof in the sense of the Lean files. The coefficients are recovered by
rounding numbers known to 10⁻¹¹⁹⁵⁵, and two exact computations modulo primes confirm them; a full
rational elimination does not. The statement also assumes, as for 12 and 14 sides, that the solutions
of the critical equations are in bijection with the roots of the area's polynomial. For 16 sides,
both have 5806 elements, and for 18 sides 18,884.

## Checks made

| check                                                       | script                 | 12 sides                              | 14 sides                                                           | 16 sides                                                                                                                                  |
| ----------------------------------------------------------- | ---------------------- | ------------------------------------- | ------------------------------------------------------------------ | ----------------------------------------------------------------------------------------------------------------------------------------- |
| The optimum, found separately by Newton's method, is a root | `check_root.py`        | agrees to 1,761 digits                | agrees to 6,624 digits                                             | agrees to 1,000 digits (`optimum.py` at 1,100 digits)                                                                                     |
| Exact sign change across an interval around the area        | `check_root.py`        | yes (width 10⁻⁴⁰)                     | yes (width 10⁻⁴⁰)                                                  | yes (width 10⁻¹⁰⁰⁰)                                                                                                                       |
| The polynomial does not factor                              | `irreducible.py`       | one factor of degree 526              | one factor of degree 1762                                          | factor degrees modulo 1073741789, 998244353, 754974721 leave only 0 and 5806 possible; content 1                                          |
| The same elimination redone modulo single primes            | `check_modp.py`        | agrees for 3 primes                   | agrees for 2 primes                                                | agrees for 1073741789 and 998244353 (8 and 4.5 min, 2.2 GB each)                                                                          |
| Real roots                                                  | `real_roots_msolve.py` | 78 real roots, one between 0.75 and 1 | 172 real roots, one between 0.7675 and 0.7711 (the regular 15-gon) | 370 real roots (equal to the real certified solutions); two between 0.7718 and 0.7742 (the regular 17-gon), see "Why this root, 16 sides" |

Checks for 18 sides:

| check                                                                                                               | result                                                                                            |
| ------------------------------------------------------------------------------------------------------------------- | ------------------------------------------------------------------------------------------------- |
| The optimum, computed separately by Newton's method on the angle form (`optimum.py` from `numeric.py 8`), is a root | exact sign change across an interval of width 10⁻¹⁰⁰⁰; the 1,000 digits agree                     |
| The polynomial does not factor                                                                                      | factor degrees modulo 1073741789, 998244353, 754974721 leave only 0 and 18884 possible; content 1 |
| Integrality of the rebuilt coefficients                                                                             | every coefficient times the denominator within 10⁻³¹⁶⁸⁹ of an integer                             |
| Real roots                                                                                                          | 816 real certified solutions from path tracking; an exact isolation with msolve ran out of memory |
| Elimination modulo a prime                                                                                          | not done (about 24 GB)                                                                            |

For 16 and 18 sides the coefficients exceed the limit of 4,300 digits that newer Pythons put on reading
integers; the scripts lift it with `sys.set_int_max_str_digits(0)` where that function exists.

**Checks repeated by the maintainer before merging the two contributions** (11 December 2026, on a
separate machine; scripts in `checks/`, each takes the repository folder as its first argument):

| check | result |
| --- | --- |
| `area16.txt` against the four msolve eliminants computed here on 3 December for `degree_modp.py` | agrees coefficient for coefficient, up to scale, modulo 1073741789, 998244353, 469762049 and 754974721 |
| the contributed method run from scratch on 14 sides (`exact/README.md`) | returns `area14.txt` exactly |
| every line of `exact/sols16.txt` and `exact/sols18.txt` in the equations of `count_local.py` (`checks/all_solutions.py`) | 5806 and 18,884 distinct solutions, 370 and 816 real, residuals below 10⁻¹⁴ |
| the real critical points near the optimum, rebuilt in the angle variables of `system.py` (`checks/real_points.py`) | 16 sides: 0.773262 has corners 1.947 apart; 18 sides: nothing between the optimum and the regular 19-gon |
| eight randomly chosen solutions and the optimum, refined separately to 1,500 digits (`checks/check_poly.py`) | both polynomials vanish at all of them to that precision; the optimum agrees with the 1,000 published digits |
| factor degrees of the 18-sided polynomial modulo six primes (`checks/factor_packed.py`) | only 0 and 18884 remain possible |

None of this replaces the missing exact check for 18 sides (an elimination modulo a prime, about 24 GB).

The same scripts give the published degrees 10, 42 and 152 for 6, 8 and 10 sides.

## Checked in Lean

The folder `lean/` holds Lean 4 proofs (with Mathlib) of the part that can be checked completely:
that a polygon with the stated exact area exists. For 12 sides:

```lean
theorem small_12 :
    ∃ x : ℝ, 0.760729873448 < x ∧ x < 0.760729873449 ∧ ev P x = 0 ∧ SmallPolygon 12 x
```

Here `P` is the degree-526 polynomial, `ev P x` is its value at `x`, and `SmallPolygon n a` says
there is a strictly convex polygon with `n` corners, no two more than 1 apart, whose area (by the
shoelace formula) is `a`. The same theorem is proved for 6, 8 and 10 sides (`small_6`, `small_8`,
`small_10`). The proofs use only Lean's three standard axioms.

How the proof works: msolve's output gives every corner as a fraction of polynomials in the area.
Lean checks the equalities (pairs of corners exactly 1 apart, and area = x) as polynomial identities
modulo `P`, and the strict inequalities (convexity, all other distances below 1) with fractions that
bracket each value. `lean/gen_polygon.py` writes the Lean file and repeats every check in Python
first.

What the Lean theorems do **not** say:

- that no small polygon has a larger area (optimality rests on the papers cited above);
- that `P` is irreducible, or that it has only one root in the stated interval (`irreducible.py`
  and `real_roots.py` check these outside Lean);
- anything about 14 sides: that case is not in Lean, because its data would make a file of
  roughly 100 MB.

```
cd lean
lake exe cache get      # download the prebuilt Mathlib
lake build              # about 2 minutes for each of the small cases; about 6 minutes for 12 sides
```

## Run it

```
brew install msolve
python3 -m venv .venv && .venv/bin/pip install sympy mpmath python-flint scipy numpy
.venv/bin/python system.py 5 h5.ms            # equations for n = 2*5 + 2 = 12 sides
msolve -f h5.ms -o h5.out -P 2 -t 4           # about 4 seconds (14 sides: h = 6, about 8 minutes)
.venv/bin/python extract.py h5.out area12.txt
.venv/bin/python check_root.py 12
.venv/bin/python irreducible.py 12
.venv/bin/python real_roots_msolve.py 12
.venv/bin/python check_modp.py 12 1073741789 998244353 754974721
.venv/bin/python lean/gen_polygon.py 12    # writes lean/LittlePolygons/Exact12.lean
.venv/bin/python count_gen.py 6 c6.ms 1073741789 && msolve -f c6.ms -g 1 -t 4 -o c6.gb && .venv/bin/python count_std.py c6.gb   # 1762
.venv/bin/python count_hc_gen.py 8 hc8.jl && julia -t 6 count_hc.jl hc8.jl           # 18 sides: 18884 (needs Julia with HomotopyContinuation.jl)
julia -t 6 count_hc_union.jl hc8.jl 1 2 3                                          # the same, pooled over three runs
```

## The equations

Put corner p₀ at (0, 0) and the last corner q at (0, 1), on the mirror line. With n = 2h + 2 and
angles 0 < b₀ < … < b₍h−1₎ < π/2, the corners on the cycle are

    p_k = Σ_{j<k} (−1)^j (sin b_j, cos b_j)        for k = 0 … h,

and the rest are mirror images. The cycle closes when Σ_{j<h} (−1)^j sin b_j + (−1)^h / 2 = 0. The
area is a quadratic expression in the sines and cosines. `system.py` writes down "the area cannot
be improved by a small change that keeps the cycle closed" as polynomial equations in
s_j = sin b_j, c_j = cos b_j, one multiplier and the area.

This work was done with an AI assistant (Claude).
