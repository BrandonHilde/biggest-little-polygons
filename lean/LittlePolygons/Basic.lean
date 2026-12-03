import Mathlib

/-!
# Small polygons: checking a polygon whose corners are algebraic numbers

A polygon is *small* when no two of its corners are more than 1 apart. `SmallPolygon n a` says that
there is a strictly convex small polygon with `n` corners and area `a`.

`small_of_cert` proves `SmallPolygon n x` for a root `x` of a whole-number polynomial `P`, when
corner `i` is the point `(cx_i(x) / D(x), cy_i(x) / D(x))` for whole-number polynomials `cx_i`,
`cy_i`, `D`. Each condition is one of two kinds. Equalities (two corners exactly 1 apart; the area
equals `x`) are proved by showing that a polynomial is a multiple of `P` (`vanishes`). Strict
inequalities (convexity; corners less than 1 apart) are proved from fractions that bracket each
value (`brOK`).

No axioms beyond Lean's standard three are used (`decide +kernel` runs in the kernel).
-/

namespace LittlePolygons

/-- The shoelace formula for the area of the polygon with corners `(X i, Y i)` in order. -/
noncomputable def shoelace {n : ℕ} [NeZero n] (X Y : Fin n → ℝ) : ℝ :=
  (∑ i, (X i * Y (i + 1) - X (i + 1) * Y i)) / 2

/-- Strictly convex, corners in counterclockwise order: every corner other than the two ends of a
side lies strictly to the left of that side. -/
def ConvexCCW {n : ℕ} [NeZero n] (X Y : Fin n → ℝ) : Prop :=
  ∀ i j, j ≠ i → j ≠ i + 1 →
    0 < (X (i + 1) - X i) * (Y j - Y i) - (Y (i + 1) - Y i) * (X j - X i)

/-- There is a strictly convex polygon with `n` corners, no two of them more than 1 apart, whose
area is `a`. -/
def SmallPolygon (n : ℕ) [NeZero n] (a : ℝ) : Prop :=
  ∃ v : Fin n → EuclideanSpace ℝ (Fin 2),
    ConvexCCW (fun i => v i 0) (fun i => v i 1) ∧ (∀ i j, dist (v i) (v j) ≤ 1) ∧
      shoelace (fun i => v i 0) (fun i => v i 1) = a

/-- Corners given by coordinates. -/
theorem small_of_coords {n : ℕ} [NeZero n] (X Y : Fin n → ℝ) (a : ℝ) (hconv : ConvexCCW X Y)
    (hdist : ∀ i j, (X i - X j) ^ 2 + (Y i - Y j) ^ 2 ≤ 1) (harea : shoelace X Y = a) :
    SmallPolygon n a := by
  refine ⟨fun i => !₂[X i, Y i], ?_, ?_, ?_⟩
  · simpa using hconv
  · intro i j
    rw [EuclideanSpace.dist_eq, Fin.sum_univ_two]
    simp only [Real.dist_eq, sq_abs]
    calc √((X i - X j) ^ 2 + (Y i - Y j) ^ 2) ≤ √1 := Real.sqrt_le_sqrt (hdist i j)
      _ = 1 := Real.sqrt_one
  · simpa using harea

/-! Two small tools for assembling a statement about every item of an explicit list. -/

theorem forall_nil {α : Type} {p : α → Prop} : ∀ x ∈ ([] : List α), p x := by simp

theorem forall_cons {α : Type} {p : α → Prop} {a : α} {l : List α} (h : p a)
    (hl : ∀ x ∈ l, p x) : ∀ x ∈ a :: l, p x := by
  intro x hx
  rcases List.mem_cons.mp hx with rfl | hx
  · exact h
  · exact hl x hx

/-! ## Polynomials as lists of whole numbers -/

/-- Value at `x`, in any commutative ring, of the polynomial whose coefficients are listed constant
term first. -/
def ev {R : Type*} [CommRing R] : List ℤ → R → R
  | [], _ => 0
  | c :: l, x => (c : R) + x * ev l x

def padd : List ℤ → List ℤ → List ℤ
  | [], q => q
  | p, [] => p
  | a :: p, b :: q => (a + b) :: padd p q

def psmul (c : ℤ) : List ℤ → List ℤ
  | [] => []
  | a :: p => (c * a) :: psmul c p

def psub (p q : List ℤ) : List ℤ := padd p (psmul (-1) q)

def pmul : List ℤ → List ℤ → List ℤ
  | [], _ => []
  | a :: p, q => padd (psmul a q) (0 :: pmul p q)

section
variable {R : Type*} [CommRing R]

theorem ev_padd (p q : List ℤ) (x : R) : ev (padd p q) x = ev p x + ev q x := by
  induction p generalizing q with
  | nil => simp [padd, ev]
  | cons a p ih =>
    cases q with
    | nil => simp [padd, ev]
    | cons b q => simp [padd, ev, ih]; ring

theorem ev_psmul (c : ℤ) (p : List ℤ) (x : R) : ev (psmul c p) x = c * ev p x := by
  induction p with
  | nil => simp [psmul, ev]
  | cons a p ih => simp [psmul, ev, ih]; ring

theorem ev_psub (p q : List ℤ) (x : R) : ev (psub p q) x = ev p x - ev q x := by
  simp [psub, ev_padd, ev_psmul]; ring

theorem ev_pmul (p q : List ℤ) (x : R) : ev (pmul p q) x = ev p x * ev q x := by
  induction p with
  | nil => simp [pmul, ev]
  | cons a p ih => simp [pmul, ev, ev_padd, ev_psmul, ih]; ring

theorem ev_of_all_zero (l : List ℤ) (h : ∀ c ∈ l, c = 0) (x : R) : ev l x = 0 := by
  induction l with
  | nil => rfl
  | cons c l ih =>
    have hc : c = 0 := h c (by simp)
    have hl : ev l x = 0 := ih (fun d hd => h d (by simp [hd]))
    simp [ev, hc, hl]

end

theorem continuous_ev (l : List ℤ) : Continuous (fun x : ℝ => ev l x) := by
  induction l with
  | nil => exact continuous_const
  | cons c l ih => exact continuous_const.add (continuous_id.mul ih)

/-- The same value for a whole-number argument, written with the basic operations only so that the
kernel evaluates it quickly. -/
def evZ : List ℤ → ℤ → ℤ
  | [], _ => 0
  | c :: l, b => c + b * evZ l b

theorem evZ_eq (l : List ℤ) (b : ℤ) : evZ l b = ev l b := by
  induction l with
  | nil => rfl
  | cons c l ih => simp [evZ, ev, ih]

/-! ## Size of a polynomial: the sum of the absolute values of its coefficients -/

def l1 : List ℤ → ℤ
  | [] => 0
  | c :: l => (c.natAbs : ℤ) + l1 l

theorem l1_nonneg (l : List ℤ) : 0 ≤ l1 l := by
  induction l with
  | nil => simp [l1]
  | cons c l ih => simp only [l1]; positivity

theorem l1_padd_le (p q : List ℤ) : l1 (padd p q) ≤ l1 p + l1 q := by
  induction p generalizing q with
  | nil => simp [padd, l1]
  | cons a p ih =>
    cases q with
    | nil => simp [padd, l1]
    | cons b q =>
      have h := ih q
      have h' : |a + b| ≤ |a| + |b| := abs_add_le a b
      simp only [padd, l1, Int.natCast_natAbs]
      linarith

theorem l1_psmul (c : ℤ) (p : List ℤ) : l1 (psmul c p) = |c| * l1 p := by
  induction p with
  | nil => simp [psmul, l1]
  | cons a p ih => simp only [psmul, l1, Int.natCast_natAbs, ih, abs_mul]; ring

theorem l1_psub_le (p q : List ℤ) : l1 (psub p q) ≤ l1 p + l1 q := by
  have h := l1_padd_le p (psmul (-1) q)
  rw [l1_psmul] at h
  simpa [psub] using h

theorem l1_pmul_le (p q : List ℤ) : l1 (pmul p q) ≤ l1 p * l1 q := by
  induction p with
  | nil => simp [pmul, l1]
  | cons a p ih =>
    have h := l1_padd_le (psmul a q) (0 :: pmul p q)
    rw [l1_psmul] at h
    simp only [pmul, l1, Int.natCast_natAbs, Int.natAbs_zero, Int.natCast_zero, zero_add] at h ⊢
    nlinarith

/-- A polynomial whose size is below `b` and whose value at `b` is zero has all coefficients zero. -/
theorem zero_of_small (b : ℤ) (l : List ℤ) (hl : l1 l < b) (h : ev l b = 0) : ∀ c ∈ l, c = 0 := by
  induction l with
  | nil => simp
  | cons c l ih =>
    simp only [ev, Int.cast_id] at h
    simp only [l1, Int.natCast_natAbs] at hl
    have hnn := l1_nonneg l
    have hc : c = 0 :=
      Int.eq_zero_of_abs_lt_dvd (m := b) ⟨-ev l b, by linarith⟩ (by linarith)
    have hb : 0 < b := by have := abs_nonneg c; linarith
    have hev : ev l b = 0 := by
      rw [hc] at h
      rcases mul_eq_zero.mp (by linarith : b * ev l b = 0) with h' | h'
      · exact absurd h' hb.ne'
      · exact h'
    intro d hd
    rcases List.mem_cons.mp hd with rfl | hd
    · exact hc
    · exact ih (by linarith [abs_nonneg c]) hev d hd

/-! ## Expressions built from polynomials

An expression can be evaluated at a real number, or at a large whole number `b`. The second is
quick, and by `zero_of_small` it decides whether the expression is the zero polynomial. -/

inductive PExpr
  | lit (l : List ℤ)
  | add (a b : PExpr)
  | sub (a b : PExpr)
  | mul (a b : PExpr)

namespace PExpr

def toList : PExpr → List ℤ
  | lit l => l
  | add a b => padd a.toList b.toList
  | sub a b => psub a.toList b.toList
  | mul a b => pmul a.toList b.toList

def eval {R : Type*} [CommRing R] (x : R) : PExpr → R
  | lit l => ev l x
  | add a b => a.eval x + b.eval x
  | sub a b => a.eval x - b.eval x
  | mul a b => a.eval x * b.eval x

def evalZ (x : ℤ) : PExpr → ℤ
  | lit l => evZ l x
  | add a b => a.evalZ x + b.evalZ x
  | sub a b => a.evalZ x - b.evalZ x
  | mul a b => a.evalZ x * b.evalZ x

/-- An upper bound for the size of the expanded polynomial. -/
def norm : PExpr → ℤ
  | lit l => l1 l
  | add a b => a.norm + b.norm
  | sub a b => a.norm + b.norm
  | mul a b => a.norm * b.norm

theorem ev_toList {R : Type*} [CommRing R] (e : PExpr) (x : R) : ev e.toList x = e.eval x := by
  induction e with
  | lit l => rfl
  | add a b iha ihb => simp [toList, eval, ev_padd, iha, ihb]
  | sub a b iha ihb => simp [toList, eval, ev_psub, iha, ihb]
  | mul a b iha ihb => simp [toList, eval, ev_pmul, iha, ihb]

theorem evalZ_eq (e : PExpr) (x : ℤ) : e.evalZ x = e.eval x := by
  induction e with
  | lit l => exact evZ_eq l x
  | add a b iha ihb => simp [evalZ, eval, iha, ihb]
  | sub a b iha ihb => simp [evalZ, eval, iha, ihb]
  | mul a b iha ihb => simp [evalZ, eval, iha, ihb]

theorem l1_toList_le (e : PExpr) : l1 e.toList ≤ e.norm := by
  induction e with
  | lit l => exact le_refl _
  | add a b iha ihb => exact (l1_padd_le _ _).trans (add_le_add iha ihb)
  | sub a b iha ihb => exact (l1_psub_le _ _).trans (add_le_add iha ihb)
  | mul a b iha ihb =>
    exact (l1_pmul_le _ _).trans
      (mul_le_mul iha ihb (l1_nonneg _) ((l1_nonneg _).trans iha))

end PExpr

/-- The digits of `z` in base `b`, each between `-b/2` and `b/2`, lowest first. -/
def unpack (b : ℤ) : ℕ → ℤ → List ℤ
  | 0, _ => []
  | k + 1, z => ((z + b / 2) % b - b / 2) :: unpack b k ((z - ((z + b / 2) % b - b / 2)) / b)

/-- The check that the expression `e` is a multiple of the polynomial `P`. The values at `b` are
divided, the quotient is read as a polynomial `q` (its digits in base `b`), and then `e = q * P` is
confirmed at `b` together with the size condition that makes this an identity of polynomials. -/
def vanishes (b : ℤ) (fuel : ℕ) (P : List ℤ) (e : PExpr) : Bool :=
  decide (e.evalZ b = evZ (unpack b fuel (e.evalZ b / evZ P b)) b * evZ P b) &&
    decide (e.norm + l1 (unpack b fuel (e.evalZ b / evZ P b)) * l1 P < b)

theorem vanishes_spec (b : ℤ) (fuel : ℕ) (P : List ℤ) (e : PExpr) (x : ℝ) (hroot : ev P x = 0)
    (h : vanishes b fuel P e = true) : e.eval x = 0 := by
  simp only [vanishes, Bool.and_eq_true, decide_eq_true_eq] at h
  obtain ⟨h1, h2⟩ := h
  generalize unpack b fuel (e.evalZ b / evZ P b) = q at h1 h2
  have hz : ev (PExpr.sub e (PExpr.mul (PExpr.lit q) (PExpr.lit P))).toList b = 0 := by
    rw [PExpr.ev_toList]
    simp only [PExpr.eval, ← PExpr.evalZ_eq, ← evZ_eq]
    linarith
  have hn : l1 (PExpr.sub e (PExpr.mul (PExpr.lit q) (PExpr.lit P))).toList < b :=
    lt_of_le_of_lt (PExpr.l1_toList_le _) (by simpa [PExpr.norm] using h2)
  have hall := zero_of_small b _ hn hz
  have hx := ev_of_all_zero _ hall x
  rw [PExpr.ev_toList] at hx
  simp only [PExpr.eval, hroot, mul_zero, sub_zero] at hx
  exact hx

/-! ## Bracketing a polynomial's value between two fractions -/

/-- For `lo ≤ x ≤ hi` with `0 ≤ lo`, the value of `l` at `x` lies between the two returned numbers. -/
def ivq (lo hi : ℚ) : List ℤ → ℚ × ℚ
  | [] => (0, 0)
  | c :: l => ((c : ℚ) + min (lo * (ivq lo hi l).1) (hi * (ivq lo hi l).1),
      (c : ℚ) + max (lo * (ivq lo hi l).2) (hi * (ivq lo hi l).2))

theorem ivq_spec (lo hi : ℚ) (x : ℝ) (h0 : 0 ≤ lo) (h1 : (lo : ℝ) ≤ x) (h2 : x ≤ (hi : ℝ))
    (l : List ℤ) : ((ivq lo hi l).1 : ℝ) ≤ ev l x ∧ ev l x ≤ ((ivq lo hi l).2 : ℝ) := by
  induction l with
  | nil => simp [ivq, ev]
  | cons c l ih =>
    obtain ⟨ihA, ihB⟩ := ih
    have h0' : (0 : ℝ) ≤ lo := by exact_mod_cast h0
    have hx : 0 ≤ x := h0'.trans h1
    simp only [ivq, ev]
    push_cast
    constructor
    · have : min ((lo : ℝ) * (ivq lo hi l).1) (hi * (ivq lo hi l).1) ≤ x * ev l x := by
        rcases le_total 0 ((ivq lo hi l).1 : ℝ) with h | h
        · exact (min_le_left _ _).trans (by nlinarith)
        · exact (min_le_right _ _).trans (by nlinarith)
      linarith
    · have : x * ev l x ≤ max ((lo : ℝ) * (ivq lo hi l).2) (hi * (ivq lo hi l).2) := by
        rcases le_total 0 ((ivq lo hi l).2 : ℝ) with h | h
        · exact le_trans (by nlinarith) (le_max_right _ _)
        · exact le_trans (by nlinarith) (le_max_left _ _)
      linarith

/-- The real number `v` lies between the two fractions. -/
def Within (v : ℝ) (b : ℚ × ℚ) : Prop := (b.1 : ℝ) ≤ v ∧ v ≤ (b.2 : ℝ)

theorem within_of_ivq (lo hi : ℚ) (x : ℝ) (h0 : 0 ≤ lo) (h1 : (lo : ℝ) ≤ x) (h2 : x ≤ (hi : ℝ))
    (l : List ℤ) (b : ℚ × ℚ) (hb : b.1 ≤ (ivq lo hi l).1 ∧ (ivq lo hi l).2 ≤ b.2) :
    Within (ev l x) b := by
  obtain ⟨hA, hB⟩ := ivq_spec lo hi x h0 h1 h2 l
  have hb1 : (b.1 : ℝ) ≤ (ivq lo hi l).1 := by exact_mod_cast hb.1
  have hb2 : ((ivq lo hi l).2 : ℝ) ≤ b.2 := by exact_mod_cast hb.2
  exact ⟨hb1.trans hA, hB.trans hb2⟩

theorem pos_of_within {v : ℝ} {b : ℚ × ℚ} (h : Within v b) (hb : 0 < b.1) : 0 < v := by
  have : (0 : ℝ) < b.1 := by exact_mod_cast hb
  exact this.trans_le h.1

/-- Bracket for a difference. -/
def diff (p q : ℚ × ℚ) : ℚ × ℚ := (p.1 - q.2, p.2 - q.1)

theorem within_diff {u v : ℝ} {p q : ℚ × ℚ} (hu : Within u p) (hv : Within v q) :
    Within (u - v) (diff p q) := by
  obtain ⟨hu1, hu2⟩ := hu
  obtain ⟨hv1, hv2⟩ := hv
  constructor <;> simp only [diff] <;> push_cast <;> linarith

/-- A lower bound for a square. -/
def sqLow (b : ℚ × ℚ) : ℚ := if 0 < b.1 then b.1 * b.1 else if b.2 < 0 then b.2 * b.2 else 0

/-- An upper bound for a square. -/
def sqHigh (b : ℚ × ℚ) : ℚ := max (b.1 * b.1) (b.2 * b.2)

theorem sqLow_nonneg (b : ℚ × ℚ) : 0 ≤ sqLow b := by
  unfold sqLow
  split_ifs <;> first | exact mul_self_nonneg _ | exact le_refl _

theorem sqLow_le {v : ℝ} {b : ℚ × ℚ} (h : Within v b) : (sqLow b : ℝ) ≤ v ^ 2 := by
  obtain ⟨h1, h2⟩ := h
  unfold sqLow
  split_ifs with ha hb
  · have : (0 : ℝ) < b.1 := by exact_mod_cast ha
    push_cast; nlinarith
  · have : (b.2 : ℝ) < 0 := by exact_mod_cast hb
    push_cast; nlinarith
  · push_cast; positivity

theorem le_sqHigh {v : ℝ} {b : ℚ × ℚ} (h : Within v b) : v ^ 2 ≤ (sqHigh b : ℝ) := by
  obtain ⟨h1, h2⟩ := h
  unfold sqHigh
  push_cast
  rcases le_total 0 v with hv | hv
  · exact le_trans (by nlinarith) (le_max_right _ _)
  · exact le_trans (by nlinarith) (le_max_left _ _)


/-! ## Bracketing a polynomial's value near a fraction `m / w`

The value at the fraction `m / w` is computed with whole numbers only. The value at a nearby `x` is
then within a known distance, because the polynomial cannot change faster than `lip`. -/

theorem abs_ev_le (l : List ℤ) (x : ℝ) (hx : |x| ≤ 1) : |ev l x| ≤ (l1 l : ℝ) := by
  induction l with
  | nil => simp [ev, l1]
  | cons c l ih =>
    have hnn : (0 : ℝ) ≤ (l1 l : ℝ) := by exact_mod_cast l1_nonneg l
    have h1 : |x * ev l x| ≤ (l1 l : ℝ) := by
      rw [abs_mul]
      calc |x| * |ev l x| ≤ 1 * (l1 l : ℝ) := mul_le_mul hx ih (abs_nonneg _) zero_le_one
        _ = (l1 l : ℝ) := one_mul _
    have h2 : |(c : ℝ) + x * ev l x| ≤ |(c : ℝ)| + |x * ev l x| := abs_add_le _ _
    simp only [ev, l1, Int.natCast_natAbs]
    push_cast
    linarith

/-- A bound for how fast the polynomial changes on `[-1, 1]`. -/
def lip : List ℤ → ℤ
  | [] => 0
  | _ :: l => l1 l + lip l

theorem lip_nonneg (l : List ℤ) : 0 ≤ lip l := by
  induction l with
  | nil => simp [lip]
  | cons c l ih => have := l1_nonneg l; simp only [lip]; linarith

theorem ev_lipschitz (l : List ℤ) (x y : ℝ) (hx : |x| ≤ 1) (hy : |y| ≤ 1) :
    |ev l x - ev l y| ≤ |x - y| * (lip l : ℝ) := by
  induction l with
  | nil => simp [ev, lip]
  | cons c l ih =>
    have e : (c : ℝ) + x * ev l x - (c + y * ev l y) =
        (x - y) * ev l x + y * (ev l x - ev l y) := by ring
    have h1 := abs_ev_le l x hx
    simp only [ev, lip]
    push_cast
    rw [e]
    calc |(x - y) * ev l x + y * (ev l x - ev l y)|
        ≤ |(x - y) * ev l x| + |y * (ev l x - ev l y)| := abs_add_le _ _
      _ = |x - y| * |ev l x| + |y| * |ev l x - ev l y| := by rw [abs_mul, abs_mul]
      _ ≤ |x - y| * (l1 l : ℝ) + 1 * (|x - y| * (lip l : ℝ)) :=
          add_le_add (mul_le_mul_of_nonneg_left h1 (abs_nonneg _))
            (mul_le_mul hy ih (abs_nonneg _) zero_le_one)
      _ = |x - y| * ((l1 l : ℝ) + (lip l : ℝ)) := by ring

/-- The pair `(w ^ k * value at m / w, w ^ k)`, where `k` is the number of coefficients. -/
def evG (m w : ℤ) : List ℤ → ℤ × ℤ
  | [] => (0, 1)
  | c :: l => (c * ((evG m w l).2 * w) + m * (evG m w l).1, (evG m w l).2 * w)

theorem evG_spec (m w : ℤ) (hw : (w : ℝ) ≠ 0) (l : List ℤ) :
    ((evG m w l).1 : ℝ) = (w : ℝ) ^ l.length * ev l ((m : ℝ) / w) ∧
      ((evG m w l).2 : ℝ) = (w : ℝ) ^ l.length := by
  induction l with
  | nil => simp [evG, ev]
  | cons c l ih =>
    obtain ⟨ih1, ih2⟩ := ih
    simp only [evG, ev, List.length_cons]
    push_cast
    rw [ih1, ih2]
    constructor
    · field_simp
      ring
    · ring

/-- The check that the fractions `b.1`, `b.2` bracket the value of `l` at every `x` between
`m / w` and `(m + 1) / w`. -/
def brOK (m w : ℤ) (l : List ℤ) (b : ℚ × ℚ) : Bool :=
  decide (b.1 * (((evG m w l).2 * w : ℤ) : ℚ) ≤
      (((evG m w l).1 * w - lip l * (evG m w l).2 : ℤ) : ℚ)) &&
    decide ((((evG m w l).1 * w + lip l * (evG m w l).2 : ℤ) : ℚ) ≤
      b.2 * (((evG m w l).2 * w : ℤ) : ℚ))

theorem within_of_br (m w : ℤ) (hw : 0 < w) (hm : 0 ≤ m) (hm1 : m + 1 ≤ w) (x : ℝ)
    (h1 : (m : ℝ) / w ≤ x) (h2 : x ≤ ((m : ℝ) + 1) / w) (l : List ℤ) (b : ℚ × ℚ)
    (h : brOK m w l b = true) : Within (ev l x) b := by
  have hw' : (0 : ℝ) < w := by exact_mod_cast hw
  have hm' : (0 : ℝ) ≤ m := by exact_mod_cast hm
  have hm1' : (m : ℝ) + 1 ≤ w := by exact_mod_cast hm1
  obtain ⟨hg, hp⟩ := evG_spec m w hw'.ne' l
  simp only [brOK, Bool.and_eq_true, decide_eq_true_eq] at h
  obtain ⟨hlo, hhi⟩ := h
  have hlo' : (b.1 : ℝ) * (((evG m w l).2 : ℝ) * w) ≤
      ((evG m w l).1 : ℝ) * w - (lip l : ℝ) * (evG m w l).2 := by exact_mod_cast hlo
  have hhi' : ((evG m w l).1 : ℝ) * w + (lip l : ℝ) * (evG m w l).2 ≤
      (b.2 : ℝ) * (((evG m w l).2 : ℝ) * w) := by exact_mod_cast hhi
  have hy0 : (0 : ℝ) ≤ (m : ℝ) / w := div_nonneg hm' hw'.le
  have hy1 : (m : ℝ) / w ≤ 1 := by rw [div_le_one hw']; linarith
  have hx0 : 0 ≤ x := hy0.trans h1
  have hx1 : x ≤ 1 := h2.trans (by rw [div_le_one hw']; exact hm1')
  have hxy : |x - (m : ℝ) / w| ≤ 1 / w := by
    rw [abs_of_nonneg (by linarith)]
    have : ((m : ℝ) + 1) / w = (m : ℝ) / w + 1 / w := by ring
    linarith
  have hL := ev_lipschitz l x ((m : ℝ) / w) (by rw [abs_of_nonneg hx0]; exact hx1)
    (by rw [abs_of_nonneg hy0]; exact hy1)
  have hlipnn : (0 : ℝ) ≤ (lip l : ℝ) := by exact_mod_cast lip_nonneg l
  have hL' : |ev l x - ev l ((m : ℝ) / w)| ≤ (lip l : ℝ) / w := by
    calc |ev l x - ev l ((m : ℝ) / w)| ≤ |x - (m : ℝ) / w| * (lip l : ℝ) := hL
      _ ≤ 1 / w * (lip l : ℝ) := mul_le_mul_of_nonneg_right hxy hlipnn
      _ = (lip l : ℝ) / w := by ring
  obtain ⟨hL1, hL2⟩ := abs_le.mp hL'
  have hpp : (0 : ℝ) < (w : ℝ) ^ l.length := pow_pos hw' _
  have hpw : (0 : ℝ) < (w : ℝ) ^ l.length * w := mul_pos hpp hw'
  rw [hg, hp] at hlo' hhi'
  have e1 : (lip l : ℝ) * (w : ℝ) ^ l.length = (lip l : ℝ) / w * ((w : ℝ) ^ l.length * w) := by
    field_simp
  constructor
  · have : (b.1 : ℝ) * ((w : ℝ) ^ l.length * w) ≤ ev l x * ((w : ℝ) ^ l.length * w) := by
      have : (w : ℝ) ^ l.length * ev l ((m : ℝ) / w) * w - (lip l : ℝ) * (w : ℝ) ^ l.length ≤
          ev l x * ((w : ℝ) ^ l.length * w) := by
        rw [e1]
        nlinarith
      linarith
    exact le_of_mul_le_mul_right this hpw
  · have : ev l x * ((w : ℝ) ^ l.length * w) ≤ (b.2 : ℝ) * ((w : ℝ) ^ l.length * w) := by
      have : ev l x * ((w : ℝ) ^ l.length * w) ≤
          (w : ℝ) ^ l.length * ev l ((m : ℝ) / w) * w + (lip l : ℝ) * (w : ℝ) ^ l.length := by
        rw [e1]
        nlinarith
      linarith
    exact le_of_mul_le_mul_right this hpw

/-- If the polynomial's values at `m / w` and `(m + 1) / w` do not have the same sign, it has a root
in between. -/
theorem exists_root_int (P : List ℤ) (m w : ℤ) (hw : 0 < w)
    (hs : (evG m w P).1 * (evG (m + 1) w P).1 ≤ 0) :
    ∃ x : ℝ, (m : ℝ) / w ≤ x ∧ x ≤ ((m : ℝ) + 1) / w ∧ ev P x = 0 := by
  have hw' : (0 : ℝ) < w := by exact_mod_cast hw
  obtain ⟨hg1, -⟩ := evG_spec m w hw'.ne' P
  obtain ⟨hg2, -⟩ := evG_spec (m + 1) w hw'.ne' P
  push_cast at hg2
  have hs' : ((evG m w P).1 : ℝ) * ((evG (m + 1) w P).1 : ℝ) ≤ 0 := by exact_mod_cast hs
  rw [hg1, hg2] at hs'
  have hpp : (0 : ℝ) < (w : ℝ) ^ P.length := pow_pos hw' _
  have hprod : ev P ((m : ℝ) / w) * ev P (((m : ℝ) + 1) / w) ≤ 0 := by
    by_contra hcon
    push Not at hcon
    have : 0 < (w : ℝ) ^ P.length * ev P ((m : ℝ) / w) *
        ((w : ℝ) ^ P.length * ev P (((m : ℝ) + 1) / w)) := by
      have := mul_pos (mul_pos hpp hpp) hcon
      nlinarith
    linarith
  have hle : (m : ℝ) / w ≤ ((m : ℝ) + 1) / w := by
    apply div_le_div_of_nonneg_right _ hw'.le
    linarith
  have hmem : (0 : ℝ) ∈ Set.uIcc (ev P ((m : ℝ) / w)) (ev P (((m : ℝ) + 1) / w)) := by
    rcases eq_or_ne (ev P ((m : ℝ) / w)) 0 with h0 | h0
    · rw [h0]; exact Set.left_mem_uIcc
    · rcases lt_or_gt_of_ne h0 with h | h
      · have h' : 0 ≤ ev P (((m : ℝ) + 1) / w) := by
          by_contra hc
          push Not at hc
          nlinarith
        rw [Set.mem_uIcc]; exact Or.inl ⟨h.le, h'⟩
      · have h' : ev P (((m : ℝ) + 1) / w) ≤ 0 := by
          by_contra hc
          push Not at hc
          nlinarith
        rw [Set.mem_uIcc]; exact Or.inr ⟨h', h.le⟩
  obtain ⟨x, hx, hfx⟩ := intermediate_value_uIcc (continuous_ev P).continuousOn hmem
  rw [Set.uIcc_of_le hle] at hx
  exact ⟨x, hx.1, hx.2, hfx⟩

/-! ## Brackets for products -/

def mulLow (a b : ℚ × ℚ) : ℚ := min (min (a.1 * b.1) (a.1 * b.2)) (min (a.2 * b.1) (a.2 * b.2))

def mulHigh (a b : ℚ × ℚ) : ℚ := max (max (a.1 * b.1) (a.1 * b.2)) (max (a.2 * b.1) (a.2 * b.2))

theorem mul_between {u v p q : ℝ} (h1 : p ≤ u) (h2 : u ≤ q) :
    min (p * v) (q * v) ≤ u * v ∧ u * v ≤ max (p * v) (q * v) := by
  rcases le_total 0 v with hv | hv
  · exact ⟨(min_le_left _ _).trans (by nlinarith), le_trans (by nlinarith) (le_max_right _ _)⟩
  · exact ⟨(min_le_right _ _).trans (by nlinarith), le_trans (by nlinarith) (le_max_left _ _)⟩

theorem within_mul {u v : ℝ} {a b : ℚ × ℚ} (hu : Within u a) (hv : Within v b) :
    (mulLow a b : ℝ) ≤ u * v ∧ u * v ≤ (mulHigh a b : ℝ) := by
  obtain ⟨hu1, hu2⟩ := hu
  obtain ⟨hv1, hv2⟩ := hv
  obtain ⟨A1, A2⟩ := mul_between (v := v) hu1 hu2
  obtain ⟨B1, B2⟩ := mul_between (v := (a.1 : ℝ)) hv1 hv2
  obtain ⟨C1, C2⟩ := mul_between (v := (a.2 : ℝ)) hv1 hv2
  have L1 : (mulLow a b : ℝ) ≤ (a.1 : ℝ) * v := by
    have B1' : min ((a.1 : ℝ) * b.1) ((a.1 : ℝ) * b.2) ≤ (a.1 : ℝ) * v := by
      simpa [mul_comm] using B1
    simp only [mulLow]
    push_cast
    exact (min_le_left _ _).trans B1'
  have L2 : (mulLow a b : ℝ) ≤ (a.2 : ℝ) * v := by
    have C1' : min ((a.2 : ℝ) * b.1) ((a.2 : ℝ) * b.2) ≤ (a.2 : ℝ) * v := by
      simpa [mul_comm] using C1
    simp only [mulLow]
    push_cast
    exact (min_le_right _ _).trans C1'
  have H1 : (a.1 : ℝ) * v ≤ (mulHigh a b : ℝ) := by
    have B2' : (a.1 : ℝ) * v ≤ max ((a.1 : ℝ) * b.1) ((a.1 : ℝ) * b.2) := by
      simpa [mul_comm] using B2
    simp only [mulHigh]
    push_cast
    exact B2'.trans (le_max_left _ _)
  have H2 : (a.2 : ℝ) * v ≤ (mulHigh a b : ℝ) := by
    have C2' : (a.2 : ℝ) * v ≤ max ((a.2 : ℝ) * b.1) ((a.2 : ℝ) * b.2) := by
      simpa [mul_comm] using C2
    simp only [mulHigh]
    push_cast
    exact C2'.trans (le_max_right _ _)
  exact ⟨(le_min L1 L2).trans A1, A2.trans (max_le H1 H2)⟩

/-! ## The conditions on the corners -/

/-- Check that two corners are less than 1 apart, from brackets. -/
def distFar (p1 q1 p2 q2 D : ℚ × ℚ) : Bool :=
  decide (sqHigh (diff p1 q1) + sqHigh (diff p2 q2) ≤ sqLow D)

theorem distFar_spec {u1 u2 v1 v2 d : ℝ} {p1 q1 p2 q2 D : ℚ × ℚ} (h1 : Within u1 p1)
    (h2 : Within u2 q1) (h3 : Within v1 p2) (h4 : Within v2 q2) (hD : Within d D)
    (h : distFar p1 q1 p2 q2 D = true) : (u1 - u2) ^ 2 + (v1 - v2) ^ 2 ≤ d ^ 2 := by
  simp only [distFar, decide_eq_true_eq] at h
  have h' : (sqHigh (diff p1 q1) : ℝ) + sqHigh (diff p2 q2) ≤ sqLow D := by exact_mod_cast h
  have a := le_sqHigh (within_diff h1 h2)
  have b := le_sqHigh (within_diff h3 h4)
  have c := sqLow_le hD
  linarith

/-- Check that corner `r` is strictly to the left of the side from `p` to `q`, from brackets. -/
def crossFar (px py qx qy rx ry : ℚ × ℚ) : Bool :=
  decide (0 < mulLow (diff qx px) (diff ry py) - mulHigh (diff qy py) (diff rx px))

theorem crossFar_spec {a1 a2 b1 b2 c1 c2 : ℝ} {px py qx qy rx ry : ℚ × ℚ}
    (hpx : Within a1 px) (hpy : Within a2 py) (hqx : Within b1 qx) (hqy : Within b2 qy)
    (hrx : Within c1 rx) (hry : Within c2 ry) (h : crossFar px py qx qy rx ry = true) :
    0 < (b1 - a1) * (c2 - a2) - (b2 - a2) * (c1 - a1) := by
  simp only [crossFar, decide_eq_true_eq] at h
  have h' : (0 : ℝ) < (mulLow (diff qx px) (diff ry py) : ℝ) - mulHigh (diff qy py) (diff rx px) := by
    exact_mod_cast h
  have A := (within_mul (within_diff hqx hpx) (within_diff hry hpy)).1
  have B := (within_mul (within_diff hqy hpy) (within_diff hrx hpx)).2
  linarith

/-- "Corners `(p1, p2)` and `(q1, q2)` are exactly 1 apart", as an expression that should vanish. -/
def distExpr (D p1 p2 q1 q2 : List ℤ) : PExpr :=
  .sub (.add (.mul (.sub (.lit p1) (.lit q1)) (.sub (.lit p1) (.lit q1)))
      (.mul (.sub (.lit p2) (.lit q2)) (.sub (.lit p2) (.lit q2))))
    (.mul (.lit D) (.lit D))

def sumExpr : List PExpr → PExpr
  | [] => .lit []
  | e :: l => .add e (sumExpr l)

theorem eval_sumExpr (l : List PExpr) (x : ℝ) :
    (sumExpr l).eval x = (l.map (PExpr.eval x)).sum := by
  induction l with
  | nil => simp [sumExpr, PExpr.eval, ev]
  | cons e l ih => simp [sumExpr, PExpr.eval, ih]

/-- "The shoelace area equals `x`", as an expression that should vanish. -/
def areaExpr {n : ℕ} [NeZero n] (D : List ℤ) (cx cy : Fin n → List ℤ) : PExpr :=
  .sub (sumExpr (List.ofFn fun i : Fin n =>
      .sub (.mul (.lit (cx i)) (.lit (cy (i + 1)))) (.mul (.lit (cx (i + 1))) (.lit (cy i)))))
    (.mul (.lit [0, 2]) (.mul (.lit D) (.lit D)))

theorem eval_areaExpr {n : ℕ} [NeZero n] (D : List ℤ) (cx cy : Fin n → List ℤ) (x : ℝ) :
    (areaExpr D cx cy).eval x =
      (∑ i, (ev (cx i) x * ev (cy (i + 1)) x - ev (cx (i + 1)) x * ev (cy i) x)) -
        2 * x * (ev D x * ev D x) := by
  simp only [areaExpr, PExpr.eval, eval_sumExpr, List.map_ofFn, List.sum_ofFn,
    Function.comp_apply, ev]
  push_cast
  ring

/-- **A small polygon from a certificate.** Corner `i` is `(cx_i(x) / D(x), cy_i(x) / D(x))`. -/
theorem small_of_cert {n : ℕ} [NeZero n] (x : ℝ) (P D : List ℤ) (cx cy : Fin n → List ℤ)
    (bx bY : Fin n → ℚ × ℚ) (bD : ℚ × ℚ) (unit : List (Fin n × Fin n)) (b : ℤ) (fuel : ℕ)
    (hroot : ev P x = 0) (hD : Within (ev D x) bD) (hDpos : 0 < bD.1)
    (hbx : ∀ i, Within (ev (cx i) x) (bx i)) (hby : ∀ i, Within (ev (cy i) x) (bY i))
    (hconv : ∀ i j, j ≠ i → j ≠ i + 1 →
      crossFar (bx i) (bY i) (bx (i + 1)) (bY (i + 1)) (bx j) (bY j) = true)
    (hfar : ∀ i j, (i, j) ∈ unit ∨ (j, i) ∈ unit ∨
      distFar (bx i) (bx j) (bY i) (bY j) bD = true)
    (hunit : ∀ p ∈ unit,
      vanishes b fuel P (distExpr D (cx p.1) (cy p.1) (cx p.2) (cy p.2)) = true)
    (harea : vanishes b fuel P (areaExpr D cx cy) = true) :
    SmallPolygon n x := by
  have hd : 0 < ev D x := pos_of_within hD hDpos
  have hd2 : 0 < ev D x ^ 2 := by positivity
  apply small_of_coords (fun i => ev (cx i) x / ev D x) (fun i => ev (cy i) x / ev D x)
  · intro i j hji hji1
    have h := crossFar_spec (hbx i) (hby i) (hbx (i + 1)) (hby (i + 1)) (hbx j) (hby j)
      (hconv i j hji hji1)
    have e : (ev (cx (i + 1)) x / ev D x - ev (cx i) x / ev D x) *
          (ev (cy j) x / ev D x - ev (cy i) x / ev D x) -
        (ev (cy (i + 1)) x / ev D x - ev (cy i) x / ev D x) *
          (ev (cx j) x / ev D x - ev (cx i) x / ev D x) =
        ((ev (cx (i + 1)) x - ev (cx i) x) * (ev (cy j) x - ev (cy i) x) -
          (ev (cy (i + 1)) x - ev (cy i) x) * (ev (cx j) x - ev (cx i) x)) / ev D x ^ 2 := by
      field_simp
    show 0 < (ev (cx (i + 1)) x / ev D x - ev (cx i) x / ev D x) *
          (ev (cy j) x / ev D x - ev (cy i) x / ev D x) -
        (ev (cy (i + 1)) x / ev D x - ev (cy i) x / ev D x) *
          (ev (cx j) x / ev D x - ev (cx i) x / ev D x)
    rw [e]
    exact div_pos h hd2
  · have unitcase : ∀ p ∈ unit, (ev (cx p.1) x - ev (cx p.2) x) ^ 2 +
        (ev (cy p.1) x - ev (cy p.2) x) ^ 2 = ev D x ^ 2 := by
      intro p hp
      have h := vanishes_spec b fuel P _ x hroot (hunit p hp)
      simp only [distExpr, PExpr.eval] at h
      linear_combination h
    have key : ∀ i j, (ev (cx i) x - ev (cx j) x) ^ 2 + (ev (cy i) x - ev (cy j) x) ^ 2 ≤
        ev D x ^ 2 := by
      intro i j
      rcases hfar i j with h | h | h
      · exact (unitcase _ h).le
      · have h' := unitcase _ h
        exact le_of_eq (by linear_combination h')
      · exact distFar_spec (hbx i) (hbx j) (hby i) (hby j) hD h
    intro i j
    have e : (ev (cx i) x / ev D x - ev (cx j) x / ev D x) ^ 2 +
        (ev (cy i) x / ev D x - ev (cy j) x / ev D x) ^ 2 =
        ((ev (cx i) x - ev (cx j) x) ^ 2 + (ev (cy i) x - ev (cy j) x) ^ 2) / ev D x ^ 2 := by
      field_simp
    show (ev (cx i) x / ev D x - ev (cx j) x / ev D x) ^ 2 +
        (ev (cy i) x / ev D x - ev (cy j) x / ev D x) ^ 2 ≤ 1
    rw [e, div_le_one hd2]
    exact key i j
  · have h := vanishes_spec b fuel P _ x hroot harea
    rw [eval_areaExpr] at h
    have e : ∑ i, (ev (cx i) x / ev D x * (ev (cy (i + 1)) x / ev D x) -
        ev (cx (i + 1)) x / ev D x * (ev (cy i) x / ev D x)) =
        (∑ i, (ev (cx i) x * ev (cy (i + 1)) x - ev (cx (i + 1)) x * ev (cy i) x)) /
          ev D x ^ 2 := by
      rw [Finset.sum_div]
      apply Finset.sum_congr rfl
      intro i _
      field_simp
    show (∑ i, (ev (cx i) x / ev D x * (ev (cy (i + 1)) x / ev D x) -
        ev (cx (i + 1)) x / ev D x * (ev (cy i) x / ev D x))) / 2 = x
    rw [e, div_div, div_eq_iff (by positivity)]
    linear_combination h

end LittlePolygons
