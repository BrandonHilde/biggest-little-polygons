# The 16-sided polynomial, from numerical roots

`../area16.txt` is the minimal polynomial of the area of the best small 16-gon: degree 5806, integer
coefficients of up to 8,048 digits, leading coefficient 2^13773 · 3^2140 · 5^212 · 7^8 · 13^4 · 17^2 · 37^2
(5,333 digits). It was obtained without a Gröbner basis over the rationals:

1. **All the solutions.** `hc_dump.jl` solves the local critical-point system (`../count_local.py`, h = 7)
   with HomotopyContinuation.jl, pools three runs, certifies every solution with interval arithmetic and
   writes them out (`sols16.txt`, one solution per line: real and imaginary parts of y0, x1..x7, y1..y7).
   All three runs give 5806 distinct certified solutions (370 real), which equals the degree found
   modulo primes, so none is missing (log: `hc16.log`).
2. **High precision.** `refine.py` polishes every solution with Newton's method in python-flint ball
   arithmetic to 20,000 digits (residuals below 10^-20072) and evaluates the area at each one. About 7
   minutes on 24 cores.
3. **The polynomial.** `reconstruct.py` multiplies out prod (A − A_i) in real ball arithmetic (conjugate
   pairs become real quadratic factors, multiplied in a product tree), finds the common denominator of
   the coefficients with continued fractions, and rounds. Every coefficient times the denominator lies
   within 10^-11955 of an integer. About 2 minutes.

Run from the top of the repository (Python with sympy and python-flint, Julia with HomotopyContinuation.jl):

```
python count_hc_gen.py 7 exact/hc7.jl
julia -t 16 exact/hc_dump.jl exact/hc7.jl exact/sols16.txt 1 2 3      # about 1.5 minutes; sols16.txt is included
python exact/refine.py 7 exact/sols16.txt 20000 areas16.txt 24         # writes 225 MB; about 7 minutes
python exact/reconstruct.py areas16.txt 20000 area16.txt
python exact/modp16.py 1073741789          # msolve on system.py modulo a prime (8 min, 2.2 GB); writes w16_<prime>.txt
python exact/feasible.py 7 exact/sols16.txt 0.765 0.80                  # the real critical points near the optimum
```

`refine.py` writes progress every 1000 solutions and makes two Newton steps at the final precision.
`modp16.py` saves msolve's eliminant modulo the prime; `check_modp.py 16 <prime>` runs the same elimination and compares it with
`area16.txt` in one step.

**The method was tested on 14 sides first.** At 6,000 digits it returns `area14.txt` coefficient for
coefficient, in under a minute:

```
python count_hc_gen.py 6 exact/hc6.jl && julia -t 16 exact/hc_dump.jl exact/hc6.jl sols14.txt 1 2
python exact/refine.py 6 sols14.txt 6000 areas14.txt 16
python exact/reconstruct.py areas14.txt 6000 poly14.txt area14.txt       # prints "identical to area14.txt : True"
```

## Checks

| check | result |
|---|---|
| msolve elimination of the *original* system (`../system.py`) modulo a prime, a separate computation by a separate method (`modp16.py`) | agrees, coefficient for coefficient up to scale, for 1073741789 and 998244353 (8 and 4.5 min, 2.2 GB each) |
| irreducible: factor degrees modulo 1073741789, 998244353, 754974721 leave no possible factor degree but 0 and 5806 | yes (content 1) |
| the optimum, computed separately by Newton's method on the angle form (`../optimum.py`), is a root | exact sign change across an interval of width 10^-1000 at the 1,000 digits in `../area16_digits.txt` |
| real roots (`real_roots_msolve.py 16`, 172 s) | 370, matching the 370 real certified solutions; two between 0.7718 and 0.7742 |

## 18 sides

The same pipeline gives `../area18.bin.part1` and `.part2` (unpack with `python coeffs_bin.py unpack area18.bin
area18.txt`): degree 18884, coefficients up to 28,314 digits, leading coefficient
2^47546 · 3^8358 · 5^863 · 7^72 · 13^24 · 17^6 · 37^6 · 41^4 (19,015 digits).

```
python count_hc_gen.py 8 exact/hc8.jl
julia -t 24 exact/hc_dump.jl exact/hc8.jl exact/sols18.txt 1 2        # 2 minutes; sols18.txt is included
python exact/refine.py 8 exact/sols18.txt 60000 areas18.txt 28        # 77 minutes on 28 cores; writes 2.3 GB
python exact/reconstruct.py areas18.txt 60000 area18.txt              # 20 minutes, about 4 GB of memory
```

| check | result |
|---|---|
| path tracking | two runs, each 18,884 distinct certified solutions (816 real), as in the five earlier runs (`hc18.log`) |
| refinement | residuals below 10^-60168 |
| integrality | every coefficient times the denominator within 10^-31689 of an integer |
| irreducible | factor degrees modulo 1073741789, 998244353, 754974721 leave only 0 and 18884 |
| the optimum is a root | `numeric.py 8` then `optimum.py` at 1,100 digits (start angles from SLSQP): exact sign change across 10^-1000; the 1,000 digits agree with `../area18_digits.txt` |
| which root | `feasible.py 8 exact/sols18.txt 0.77 0.80`: the only real critical point between 0.774788 and the regular 19-gon (0.776456) is the optimum |
| real roots (`real_roots_msolve.py 18`) | 816 real certified solutions from path tracking; an exact isolation with msolve ran out of memory |
| elimination modulo a prime | not done: msolve would need about 24 GB |

Precision: the denominator search by continued fractions needs about twice the digits of the leading
coefficient plus the excess of the largest coefficient over it (here about 2 × 19,015 + 9,300), hence 60,000.
`refine.py` makes two Newton steps at the final precision; with one, the residuals stop at about 10^-45000.

## Which root: the regular-17-gon bound is not enough for 16 sides

For 12 and 14 sides the README picks the root as the only real one between the polygon found and the
area of the regular (n+1)-gon. **For 16 sides that interval [0.771861, 0.774230] contains two real
roots**: the area 0.7718613219… and 0.7732617671…. The second must be excluded another way.
`feasible.py` builds the polygon at every real critical point:

| area | largest distance between corners | strictly convex |
|---|---|---|
| 0.766213 | 1.0217 | yes |
| **0.771861** | **1.000000** | **yes** |
| 0.773262 | 1.9472 | no |
| 0.786026 | 1.9333 | no |

The critical point with area 0.773262 has corners 1.95 apart, so it is not a small polygon. Every
critical point is among the 5806 certified solutions, because the count equals the degree. So the
optimum, which must be a small polygon at one of these critical points with area at least 0.771861,
has area 0.7718613219805708715754594162….

The same table for 14 sides shows the root at 0.774241 that the README mentions also belongs to a
non-small configuration (largest distance 1.92).

## What this rests on

The same assumptions as the 12- and 14-sided statements (Foster–Szabó's diameter graph, Trela's
symmetry and uniqueness), and in addition:

- that the local system and `system.py` have the same solutions in bijection with the roots of the
  area polynomial. Both have 5806 solutions, and the msolve eliminant of `system.py` equals the
  polynomial built from the local system's areas modulo two primes.
- that the count 5806 is exact over the complex numbers: the Gröbner count modulo a prime gives it, and
  5806 certified distinct solutions match it.

The reconstruction is not a proof in the sense of the Lean files: the coefficients are recovered by
rounding numbers known to 10^-11955. They are confirmed by two exact computations modulo primes, not by
a full rational elimination.
