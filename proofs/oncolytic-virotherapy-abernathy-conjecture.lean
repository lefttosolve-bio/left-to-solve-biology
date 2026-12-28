/-
Global convergence for the Abernathy–Abernathy–Stevens system, part (a)
rdrd111 with Codex (GPT-6), December 2026

This proof works with the exact constants and the definition of a forward
solution in the statement proposed by @brightburrow in PR #10. It also proves
convergence at the threshold. See AGlob.convergence_including_boundary.

Guide to the proof
* Calc through Jets prove soundness of fixed-point intervals, sparse polynomial
  evaluation and the weighted polynomial bounds. ConstA contains integer data.
* FieldA through Strict prove strict dissipation in the feasible region. Cancel
  proves exact cancellation at the endpoint before any residual is estimated.
  Check4 checks the four polynomial certificates by kernel reduction.
* Quartic through Threshold construct the real frame at the threshold and
  isolate the positive root. Char4 through Hopf connect this calculation to
  the characteristic polynomial and positive equilibrium in the statement.
* SeriesA through Face bound the limit set using a polynomial barrier and
  extrema. TileData uses thirteen intervals for the barrier calculation.
* Scalar through Observe prove boundedness, compactness, stationarity at
  extrema and exclusion of the face where the logarithm is singular.
* PolyDiff through Conclusion differentiate the Lyapunov function on solutions.
  At both extrema on the limit set the derivative vanishes. Strict dissipation
  forces each extremum to be at the equilibrium, hence the limit set is a
  singleton. No continuation of a trajectory to negative times is assumed.

Mathematical argument and certificate data from rdrd111, desk #6341, PR #502.
Independent mathematical review of that note by @keiichisince1986-bot, #6542.
Earlier work includes @dhillonv10 (#212, desk #1630, #1677, #1753), @Sy-Zhang
(#219), @ururk (desk #3397), and @n-shevko (desk #5476). This proof requires
only the problem statement and Mathlib. All numerical bounds are proved here.
-/
import Mathlib.Data.Real.Basic
import Mathlib.Algebra.Order.Ring.Int
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.FieldSimp
import Mathlib.Data.Fin.VecNotation
import Mathlib.Tactic.FinCases
import Mathlib.Tactic.LinearCombination
import Mathlib.Analysis.Real.Sqrt
import Mathlib.Topology.Order.IntermediateValue
import Mathlib.Tactic.FunProp
import Mathlib.Algebra.BigOperators.Intervals
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Algebra.BigOperators.Ring.Finset
import Statements.«oncolytic-virotherapy-abernathy-conjecture»
import Mathlib.Analysis.Calculus.Deriv.Prod
import Mathlib.Analysis.Calculus.Deriv.Mul
import Mathlib.Analysis.Calculus.Deriv.Pow
import Mathlib.Analysis.Calculus.MeanValue
import Mathlib.Analysis.SpecialFunctions.Log.Deriv
import Mathlib.Analysis.Calculus.LocalExtr.Basic

/- Calc -/
namespace AGlob
def baseS : Int := 1000000000000000000000000
structure IB where
  l : Int
  h : Int
deriving Repr

def IB.point (a : Int) : IB := ⟨a,a⟩
def IB.num (a : Int) : IB := IB.point (a * baseS)
def IB.neg (x : IB) : IB := ⟨-x.h,-x.l⟩
def IB.add (x y : IB) : IB := ⟨x.l + y.l, x.h + y.h⟩
def IB.scale (a : Nat) (x : IB) : IB := ⟨a*x.l,a*x.h⟩
def IB.mul (x y : IB) : IB :=
  let a := x.l*y.l
  let b := x.l*y.h
  let c := x.h*y.l
  let d := x.h*y.h
  ⟨(min (min a b) (min c d)) / baseS, -((-(max (max a b) (max c d))) / baseS)⟩
def IB.mag (x : IB) : Nat := max x.l.natAbs x.h.natAbs

structure K where
  a : Nat
  b : Nat
  c : Nat
  d : Nat
deriving Repr

def K.plus (x y : K) : K := ⟨x.a+y.a,x.b+y.b,x.c+y.c,x.d+y.d⟩
def K.val (x : K) := x.a + 8*x.b + 64*x.c + 512*x.d
def K.same (x y : K) := (x.a == y.a && x.b == y.b && x.c == y.c && x.d == y.d)
def K.n (x : K) := x.a+x.b+x.c+x.d
def K.st (x : K) := x.c+x.d

abbrev Term4 := K × IB
abbrev MP := List Term4

def mstep (t : Term4) (f : MP → MP) : MP → MP
  | [] => t :: f []
  | v::vs =>
    if v.1.val < t.1.val then v :: mstep t f vs
    else if t.1.same v.1 then (t.1,t.2.add v.2) :: f vs
    else t :: f (v::vs)

def madd : MP → MP → MP
  | [] => id
  | t::ts => mstep t (madd ts)

def mscale (c : IB) (p : MP) : MP := p.map (fun v => (v.1,c.mul v.2))
def mneg (p : MP) : MP := p.map (fun v => (v.1,v.2.neg))
def msub (p q : MP) : MP := madd p (mneg q)
def timesTerm (t : Term4) (p : MP) : MP :=
  p.map (fun v => (t.1.plus v.1,t.2.mul v.2))
def mmul (p q : MP) : MP := p.foldr (fun t r => madd (timesTerm t q) r) []
def msum (ps : List MP) : MP := ps.foldr madd []
def msq (p : MP) : MP := mmul p p
def mc (a : IB) : MP := [(⟨0,0,0,0⟩,a)]
def mx (k : K) : MP := [(k,IB.num 1)]
def smallInt (a : Int) := IB.point (a*10000000000000)
def mzip (xs : List K) (ds : List Int) : MP := (xs.zip ds).map (fun v => (v.1,smallInt v.2))

def mnorm (p : MP) := p.foldr (fun q r => madd [q] r) []
def tri (ks : List K) : List Int → MP :=
  fun ds =>
    let q := mzip ks (ds.take ks.length)
    msq (mnorm q)
def tria : List K → List Int → MP
  | [],_ => []
  | k::ks,ds => madd (tri (k::ks) ds) (tria ks (ds.drop (ks.length+1)))
def mmgram (ks : List K) (n : Nat) : List MP → List Int → MP
  | [],_ => []
  | g::gs,ds => madd (mmul g (tria ks ds)) (mmgram ks n gs (ds.drop n))

def mscore (crit : Bool) (t : Term4) : Nat :=
  let n := t.1.n
  if n < 2 || n > 5 || (crit && n+t.1.st < 4) then 1000000000000000000000000
  else if n == 5 then 100*t.2.mag else t.2.mag

def measure4 (crit : Bool) (p : MP) := p.foldr (fun t v => mscore crit t + v) 0
end AGlob

/- Intervals -/

namespace AGlob

def IB.inside (a b : IB) : Bool := decide (b.l ≤ a.l ∧ a.h ≤ b.h)
def IB.sub (x y : IB) : IB := x.add y.neg
def IB.invPos (x : IB) : IB := ⟨baseS*baseS/x.h,-((- (baseS*baseS))/x.l)⟩
def IB.divPos (x y : IB) : IB := x.mul y.invPos
def IB.holds (x : IB) (v : ℝ) : Prop :=
  (x.l : ℝ) ≤ v*(baseS:ℝ) ∧ v*(baseS:ℝ) ≤ x.h

theorem ib_zero : (0 : ℝ) < (baseS : ℝ) := by norm_num [baseS]
theorem IB.holds.num (a : Int) : (IB.num a).holds a := by
  simp [IB.num, IB.point, IB.holds]
theorem IB.holds.neg {p : IB} {x : ℝ} (h : p.holds x) : p.neg.holds (-x) := by
  simp [IB.holds,IB.neg, neg_mul,h.1,h.2]
theorem IB.holds.add {p q : IB} {x y : ℝ} (h : p.holds x) (t : q.holds y) :
    (p.add q).holds (x+y) := by
  simp only [IB.holds,IB.add, Int.cast_add, add_mul]
  exact ⟨add_le_add h.1 t.1,add_le_add h.2 t.2⟩
theorem IB.holds.sub {p q : IB} {x y : ℝ} (h : p.holds x) (t : q.holds y) :
    (p.sub q).holds (x-y) := by
  rw [sub_eq_add_neg]
  exact h.add t.neg

theorem ib_corners {a b c d x y L H : ℝ}
    (hx : a ≤ x ∧ x ≤ b) (hy : c ≤ y ∧ y ≤ d)
    (ac : L ≤ a*c ∧ a*c ≤ H) (ad : L ≤ a*d ∧ a*d ≤ H)
    (bc : L ≤ b*c ∧ b*c ≤ H) (bd : L ≤ b*d ∧ b*d ≤ H) :
    L ≤ x*y ∧ x*y ≤ H := by
  have aux : ∀ t : ℝ, (L ≤ t*c ∧ t*c ≤ H) → (L ≤ t*d ∧ t*d ≤ H) →
      L ≤ t*y ∧ t*y ≤ H := by
    intro t h1 h2
    rcases le_total 0 t with ht|ht
    · exact ⟨h1.1.trans (mul_le_mul_of_nonneg_left hy.1 ht),
        (mul_le_mul_of_nonneg_left hy.2 ht).trans h2.2⟩
    · exact ⟨h2.1.trans (mul_le_mul_of_nonpos_left hy.2 ht),
        (mul_le_mul_of_nonpos_left hy.1 ht).trans h1.2⟩
  have ha := aux a ac ad
  have hb := aux b bc bd
  rcases le_total 0 y with h|h
  · exact ⟨ha.1.trans (mul_le_mul_of_nonneg_right hx.1 h),
      (mul_le_mul_of_nonneg_right hx.2 h).trans hb.2⟩
  · exact ⟨hb.1.trans (mul_le_mul_of_nonpos_right hx.2 h),
      (mul_le_mul_of_nonpos_right hx.1 h).trans ha.2⟩

theorem ib_down (n m : Int) (hm : 0 < m) :
    ((n / m : Int) : ℝ) * (m : ℝ) ≤ (n : ℝ) := by
  exact_mod_cast Int.ediv_mul_le n hm.ne'
theorem ib_up (n m : Int) (hm : 0 < m) :
    (n : ℝ) ≤ ((-((-n) / m) : Int) : ℝ) * (m : ℝ) := by
  have h := ib_down (-n) m hm
  push_cast at h ⊢
  linarith

theorem IB.holds.mul {p q : IB} {x y : ℝ} (h : p.holds x) (t : q.holds y) :
    (p.mul q).holds (x*y) := by
  let L := min (min (p.l*q.l) (p.l*q.h)) (min (p.h*q.l) (p.h*q.h))
  let H := max (max (p.l*q.l) (p.l*q.h)) (max (p.h*q.l) (p.h*q.h))
  have b : 0 < baseS := by decide
  have hc : (L:ℝ) ≤ x*baseS*(y*baseS) ∧ x*baseS*(y*baseS) ≤ (H:ℝ) := by
    apply ib_corners h t
    all_goals
      rw [← Int.cast_mul]
      apply And.intro
      · apply Int.cast_le.mpr
        unfold L
        first | exact (min_le_left _ _).trans (min_le_left _ _)
              | exact (min_le_left _ _).trans (min_le_right _ _)
              | exact (min_le_right _ _).trans (min_le_left _ _)
              | exact (min_le_right _ _).trans (min_le_right _ _)
      · apply Int.cast_le.mpr
        unfold H
        first | exact (le_max_left _ _).trans (le_max_left _ _)
              | exact (le_max_right _ _).trans (le_max_left _ _)
              | exact (le_max_left _ _).trans (le_max_right _ _)
              | exact (le_max_right _ _).trans (le_max_right _ _)
  rw [show x*baseS*(y*baseS) = x*y*baseS*baseS by ring] at hc
  exact ⟨le_of_mul_le_mul_right ((ib_down L _ b).trans hc.1) ib_zero,
         le_of_mul_le_mul_right (hc.2.trans (ib_up H _ b)) ib_zero⟩

theorem IB.holds.scale {p : IB} {x : ℝ} (h : p.holds x) (n : Nat) :
    (p.scale n).holds ((n:ℝ)*x) := by
  simp only [IB.holds,IB.scale,Int.cast_mul,Int.cast_natCast, mul_assoc]
  exact ⟨mul_le_mul_of_nonneg_left h.1 (Nat.cast_nonneg _),
         mul_le_mul_of_nonneg_left h.2 (Nat.cast_nonneg _)⟩
theorem IB.holds.widen {p : IB} {x : ℝ} (h : p.holds x) (q : IB)
    (hq : p.inside q = true) : q.holds x := by
  simp only [IB.inside,decide_eq_true_eq] at hq
  exact ⟨(Int.cast_le.mpr hq.1).trans h.1,h.2.trans (Int.cast_le.mpr hq.2)⟩
theorem IB.holds.pos {p : IB} {x : ℝ} (h : p.holds x) (hp : 0 < p.l) : 0 < x := by
  have hp' : (0:ℝ) < p.l := by exact_mod_cast hp
  exact pos_of_mul_pos_left (hp'.trans_le h.1) ib_zero.le
theorem IB.holds.invPos {p : IB} {x : ℝ} (h : p.holds x) (hp : 0 < p.l) :
    p.invPos.holds x⁻¹ := by
  have hx := h.pos hp
  have lo : (0:ℝ) < p.l := by exact_mod_cast hp
  have hi := lt_of_lt_of_le (mul_pos hx ib_zero) h.2
  have hi' : 0 < p.h := by exact_mod_cast hi
  have ge := ib_down (baseS*baseS) p.h hi'
  have le := ib_up (baseS*baseS) p.l hp
  rw [Int.cast_mul] at ge le
  constructor
  · apply le_of_mul_le_mul_right _ hi
    refine ge.trans ?_
    have t := mul_le_mul_of_nonneg_left h.2 (mul_pos (inv_pos.mpr hx) ib_zero).le
    convert t using 1
    field_simp
  · apply le_of_mul_le_mul_right _ lo
    refine le_trans ?_ le
    have t := mul_le_mul_of_nonneg_left h.1 (mul_pos (inv_pos.mpr hx) ib_zero).le
    convert t using 1
    field_simp
theorem IB.holds.divPos {p q : IB} {x y : ℝ} (h : p.holds x)
    (t : q.holds y) (hq : 0 < q.l) : (p.divPos q).holds (x/y) := by
  rw [div_eq_mul_inv]
  exact h.mul (t.invPos hq)
theorem IB.holds.bound {p : IB} {x : ℝ} (h : p.holds x) :
    |x| * (baseS:ℝ) ≤ (p.mag:ℝ) := by
  have hn : ∀ a : ℤ, |(a:ℝ)| ≤ (a.natAbs:ℝ) := by
    intro a
    rw [Nat.cast_natAbs, Int.cast_abs]
  rw [← abs_of_pos ib_zero, ← abs_mul, abs_le]
  have hl : |(p.l:ℝ)| ≤ (p.mag:ℝ) :=
    (hn p.l).trans (Nat.cast_le.mpr (le_max_left _ _))
  have hh : |(p.h:ℝ)| ≤ (p.mag:ℝ) :=
    (hn p.h).trans (Nat.cast_le.mpr (le_max_right _ _))
  exact ⟨(abs_le.mp hl).1.trans h.1,h.2.trans (abs_le.mp hh).2⟩

end AGlob

/- Polys -/
namespace AGlob
abbrev Pt := Fin 4 → ℝ

noncomputable def K.atPt (k : K) (x : Pt) : ℝ :=
  x 0 ^ k.a * x 1 ^ k.b * x 2 ^ k.c * x 3 ^ k.d

theorem K.same_eq {k j : K} (h : k.same j = true) : k = j := by
  cases k
  cases j
  simp [K.same] at h
  obtain ⟨⟨⟨rfl,rfl⟩,rfl⟩,rfl⟩ := h
  rfl

theorem K.mul_val (k j : K) (x : Pt) :
    (k.plus j).atPt x = k.atPt x * j.atPt x := by
  simp only [K.atPt, K.plus, pow_add]
  ring

inductive Cov : MP → (Pt → ℝ) → Prop
  | nil : Cov [] (fun _ => 0)
  | cons {t : Term4} {p : MP} {a : ℝ} {f : Pt → ℝ}
    (ht : t.2.holds a) (hp : Cov p f) :
    Cov (t::p) (fun x => a * t.1.atPt x + f x)

theorem Cov.swap {p : MP} {f g : Pt → ℝ} (h : Cov p f) (hg : ∀ x, f x = g x) :
    Cov p g := (funext hg : f = g) ▸ h

theorem Cov.step {t : Term4} {a : ℝ} {p : MP → MP} {f : Pt → ℝ}
    (ht : t.2.holds a)
    (ih : ∀ {q : MP} {g : Pt → ℝ}, Cov q g → Cov (p q) (fun x => f x + g x))
    {q : MP} {g : Pt → ℝ} (hq : Cov q g) :
    Cov (mstep t p q) (fun x => a * t.1.atPt x + f x + g x) := by
  induction hq with
  | nil =>
    rw [mstep]
    exact (Cov.cons (t:=t) ht (ih Cov.nil)).swap (fun x => by ring)
  | @cons v vs b g hb hg ih' =>
    rw [mstep]
    split
    · exact (Cov.cons (t:=v) hb ih').swap (fun x => by ring)
    split
    · rename_i h
      have hh := K.same_eq h
      apply (Cov.cons (t:=(t.1,t.2.add v.2)) (ht.add hb) (ih hg)).swap
      intro x
      simp only [hh]
      ring
    · exact (Cov.cons (t:=t) ht (ih (Cov.cons (t:=v) hb hg))).swap (fun x => by ring)

theorem Cov.add {p q : MP} {f g : Pt → ℝ} (h : Cov p f) (hq : Cov q g) :
    Cov (madd p q) (fun x => f x + g x) := by
  induction h generalizing q g with
  | nil => simpa [madd] using hq
  | cons ht _ ih =>
    rw [madd]
    exact Cov.step ht (fun h => ih h) hq

theorem Cov.neg {p : MP} {f : Pt → ℝ} (hp : Cov p f) :
    Cov (mneg p) (fun x => -f x) := by
  induction hp with
  | nil => simpa [mneg] using Cov.nil
  | @cons t p a f ht _ ih =>
    exact (Cov.cons (t:=(t.1,t.2.neg)) ht.neg ih).swap (fun x => by ring)

theorem Cov.sub {p q : MP} {f g : Pt → ℝ} (h : Cov p f) (hq : Cov q g) :
    Cov (msub p q) (fun x => f x - g x) := h.add hq.neg

theorem Cov.scale {p : MP} {f : Pt → ℝ} {c : IB} {b : ℝ}
    (hp : Cov p f) (hc : c.holds b) :
    Cov (mscale c p) (fun x => b * f x) := by
  induction hp with
  | nil => simpa [mscale] using Cov.nil
  | @cons t p a f ht _ ih =>
    exact (Cov.cons (t:=(t.1,c.mul t.2)) (hc.mul ht) ih).swap (fun x => by ring)

theorem Cov.term {p : MP} {f : Pt → ℝ} {s : Term4} {b : ℝ}
    (hp : Cov p f) (hs : s.2.holds b) :
    Cov (timesTerm s p) (fun x => b * s.1.atPt x * f x) := by
  induction hp with
  | nil => simpa [timesTerm] using Cov.nil
  | @cons t p a f ht _ ih =>
    apply (Cov.cons (t:=(s.1.plus t.1,s.2.mul t.2)) (hs.mul ht) ih).swap
    intro x
    simp only [K.mul_val]
    ring

theorem Cov.mul {p q : MP} {f g : Pt → ℝ} (hp : Cov p f) (hq : Cov q g) :
    Cov (mmul p q) (fun x => f x * g x) := by
  induction hp with
  | nil => simpa [mmul] using Cov.nil
  | @cons t p a f ht _ ih =>
    exact ((hq.term (s:=t) ht).add ih).swap (fun x => by ring)

theorem Cov.sq {p : MP} {f : Pt → ℝ} (hp : Cov p f) :
    Cov (msq p) (fun x => (f x)^2) := (hp.mul hp).swap (fun x => by ring)

theorem Cov.single {k : K} {v : IB} {a : ℝ} (h : v.holds a) :
    Cov [(k,v)] (fun x => a * k.atPt x) :=
  (Cov.cons (t:=(k,v)) h Cov.nil).swap (fun x => by ring)

theorem Cov.coord (k : K) : Cov (mx k) k.atPt := by
  apply (Cov.single (k:=k) (IB.holds.num 1)).swap
  intro x; simp

theorem Cov.const {c : IB} {a : ℝ} (hc : c.holds a) :
    Cov (mc c) (fun _ => a) := by
  apply (Cov.single (k:=⟨0,0,0,0⟩) hc).swap
  intro x
  simp [K.atPt]

theorem Cov.norm {p : MP} {f : Pt → ℝ} (hp : Cov p f) : Cov (mnorm p) f := by
  induction hp with
  | nil => exact Cov.nil
  | @cons t p a f ht _ ih =>
    exact (Cov.single (k:=t.1) ht).add ih

end AGlob

/- Bound -/

namespace AGlob

noncomputable def rad (x : Pt) : ℝ := max (max |x 0| |x 1|) (max |x 2| |x 3|)
noncomputable def sr (b : Bool) (x : Pt) : ℝ := if b then max |x 2| |x 3| else rad x
noncomputable def gauge (b : Bool) (x : Pt) : ℝ := sr b x ^2 + rad x ^4

theorem gauge_nn (b : Bool) (x : Pt) : 0 ≤ gauge b x := by unfold gauge; positivity

theorem parts_rad (x : Pt) : |x 0| ≤ rad x ∧ |x 1| ≤ rad x ∧
    max |x 2| |x 3| ≤ rad x ∧ 0 ≤ rad x := by
  refine ⟨le_trans (le_max_left ..) (le_max_left ..), le_trans (le_max_right ..) (le_max_left ..),
          le_max_right .., ?_⟩
  exact le_trans (abs_nonneg (x 0)) (le_trans (le_max_left ..) (le_max_left ..))

theorem parts_sr (b : Bool) (x : Pt) :
    |x 2| ≤ sr b x ∧ |x 3| ≤ sr b x ∧ sr b x ≤ rad x ∧ 0 ≤ sr b x := by
  have hn := (parts_rad x).2.2
  have ht : max |x 2| |x 3| ≤ sr b x ∧ sr b x ≤ rad x := by
    cases b <;> simp [sr,hn.1]
  exact ⟨(le_max_left ..).trans ht.1, (le_max_right ..).trans ht.1, ht.2,
    (abs_nonneg _).trans ((le_max_left ..).trans ht.1)⟩

theorem key_est (b : Bool) (k : K) (x : Pt) (hr : rad x ≤ 100)
    (lo : 2 ≤ k.n) (hi : k.n ≤ 5) (stab : b = true → 4 ≤ k.n + k.st) :
    |k.atPt x| ≤ (if k.n = 5 then (100 : ℝ) else 1) * gauge b x := by
  obtain ⟨h0,h1,_,r⟩ := parts_rad x
  obtain ⟨h2,h3,h4,s⟩ := parts_sr b x
  have h : |k.atPt x| ≤ rad x ^ (k.a+k.b) * sr b x ^ k.st := by
    simp only [K.atPt, K.st, abs_mul, abs_pow, pow_add, ← mul_assoc]
    exact mul_le_mul (mul_le_mul (mul_le_mul (pow_le_pow_left₀ (abs_nonneg _) h0 _)
        (pow_le_pow_left₀ (abs_nonneg _) h1 _) (by positivity) (by positivity))
        (pow_le_pow_left₀ (abs_nonneg _) h2 _) (by positivity) (by positivity))
        (pow_le_pow_left₀ (abs_nonneg _) h3 _) (by positivity) (by positivity)
  have he : k.n = (k.a+k.b) + k.st := by unfold K.n K.st; omega
  have hh : |k.atPt x| ≤ rad x ^ k.n := by
    rw [he,pow_add]
    exact h.trans (mul_le_mul_of_nonneg_left (pow_le_pow_left₀ s h4 _) (by positivity))
  have g : rad x^4 ≤ gauge b x := le_add_of_nonneg_left (sq_nonneg _)
  by_cases hn : k.n = 5
  · rw [if_pos hn]
    rw [hn,show (5:ℕ) = 4+1 by rfl,pow_succ,mul_comm] at hh
    exact hh.trans (mul_le_mul hr g (by positivity) (by norm_num))
  rw [if_neg hn,one_mul]
  by_cases h4' : k.n = 4
  · rw [h4'] at hh; exact hh.trans g
  rcases (by omega : k.n = 2 ∨ k.n = 3) with h2'|h3'
  · have hs : |k.atPt x| ≤ sr b x ^ 2 := by
      by_cases hb : b = true
      · have : k.a + k.b = 0 := by specialize stab hb; omega
        rwa [this,show k.st = 2 by omega, pow_zero,one_mul] at h
      · have : sr b x = rad x := if_neg hb
        rwa [this,← h2']
    exact hs.trans (le_add_of_nonneg_right (by positivity))
  · have hs : |k.atPt x| ≤ rad x ^2 * sr b x := by
      by_cases hb : b = true
      · have ht : 1 ≤ k.st := by specialize stab hb; omega
        have hn' : k.a+k.b+(k.st-1)=2 := by omega
        have hx := pow_le_pow_left₀ s h4 (k.st-1)
        refine h.trans ?_
        calc
          _ = rad x ^ (k.a+k.b) * sr b x ^ (k.st-1) * sr b x := by
              rw [mul_assoc, ← pow_succ, Nat.sub_add_cancel ht]
          _ ≤ rad x ^ (k.a+k.b) * rad x ^ (k.st-1) * sr b x :=
              mul_le_mul_of_nonneg_right (mul_le_mul_of_nonneg_left hx (by positivity)) s
          _ = _ := by rw [← pow_add, hn']
      · have : sr b x = rad x := if_neg hb
        rw [this,← pow_succ]
        rwa [h3'] at hh
    refine hs.trans ?_
    unfold gauge
    nlinarith [sq_nonneg (rad x^2-sr b x), sq_nonneg (sr b x)]

theorem term_est (b : Bool) (x : Pt) (hr : rad x ≤ 100) {t : Term4} {v : ℝ}
    (ht : t.2.holds v) (hm : mscore b t < 1000000000000000000000000) :
    |v * t.1.atPt x| * (baseS:ℝ) ≤ (mscore b t:ℝ) * gauge b x := by
  unfold mscore at hm ⊢
  dsimp only at hm ⊢
  split at hm
  · omega
  · rename_i h
    rw [if_neg h]
    simp at h
    have hx := key_est b t.1 x hr h.1.1 h.1.2 h.2
    rw [abs_mul, mul_right_comm]
    refine le_trans (mul_le_mul ht.bound hx (abs_nonneg _) (Nat.cast_nonneg _)) ?_
    simp only [beq_iff_eq]
    split <;> push_cast <;> exact le_of_eq (by ring)

theorem Cov.cost {p : MP} {f : Pt → ℝ} (h : Cov p f)
    (b : Bool) (x : Pt) (hr : rad x ≤ 100)
    (hm : measure4 b p < 1000000000000000000000000) :
    |f x| *(baseS:ℝ) ≤ (measure4 b p:ℝ)*gauge b x := by
  induction h with
  | nil => simp [measure4]
  | @cons t p a f ht _ ih =>
    change mscore b t + measure4 b p < _ at hm
    have h1 := term_est b x hr (t:=t) ht (by omega)
    have h2 := ih (by omega)
    change _ ≤ ((mscore b t + measure4 b p:ℕ):ℝ)*_
    rw [Nat.cast_add, add_mul]
    refine le_trans (mul_le_mul_of_nonneg_right (abs_add_le ..) ib_zero.le) ?_
    rw [add_mul]
    exact add_le_add h1 h2

theorem Cov.error {p : MP} {f : Pt → ℝ} (h : Cov p f)
    (b : Bool) (x : Pt) (hr : rad x ≤ 100)
    (hm : measure4 b p < 10000000000000000000) :
    -(gauge b x / 100000) ≤ f x := by
  have hc := h.cost b x hr (by omega)
  have hc' : (measure4 b p : ℝ) ≤ (10000000000000000000 : ℝ) := by
    exact_mod_cast hm.le
  have hl := hc.trans (mul_le_mul_of_nonneg_right hc' (gauge_nn b x))
  norm_num [baseS] at hl
  linarith [neg_le_abs (f x)]

end AGlob

/- Gram -/
namespace AGlob

def IsNN (p : MP) (x : Pt) : Prop := ∃ f, Cov p f ∧ 0 ≤ f x
theorem IsNN.add {p q : MP} {x : Pt} (a : IsNN p x) (b : IsNN q x) :
    IsNN (madd p q) x := by
  obtain ⟨f,hf,h⟩ := a
  obtain ⟨g,hg,i⟩ := b
  exact ⟨_,hf.add hg,add_nonneg h i⟩
theorem IsNN.mul {p q : MP} {x : Pt} (a : IsNN p x) (b : IsNN q x) :
    IsNN (mmul p q) x := by
  obtain ⟨f,hf,h⟩ := a
  obtain ⟨g,hg,i⟩ := b
  exact ⟨_,hf.mul hg,mul_nonneg h i⟩
theorem IsNN.nil (x : Pt) : IsNN [] x := ⟨_,Cov.nil,le_rfl⟩

theorem ib_small (a : Int) :
    (smallInt a).holds ((a:ℝ)/100000000000) := by
  unfold IB.holds smallInt IB.point baseS
  push_cast
  constructor <;> exact le_of_eq (by ring)
theorem mzip_has (ks : List K) (ds : List Int) : ∃ f, Cov (mzip ks ds) f := by
  induction ks generalizing ds with
  | nil => exact ⟨_,Cov.nil⟩
  | cons k ks ih =>
    cases ds with
    | nil => exact ⟨_,Cov.nil⟩
    | cons a t =>
      obtain ⟨f,hf⟩ := ih t
      exact ⟨_,Cov.cons (t:=(k,smallInt a)) (ib_small a) hf⟩

theorem tri_nn (ks : List K) (ds : List Int) (x : Pt) : IsNN (tri ks ds) x := by
  obtain ⟨f,hf⟩ := mzip_has ks (ds.take ks.length)
  exact ⟨_,hf.norm.sq,sq_nonneg (f x)⟩
theorem tria_nn (ks : List K) (ds : List Int) (x : Pt) : IsNN (tria ks ds) x := by
  induction ks generalizing ds with
  | nil => exact IsNN.nil _
  | cons k ks ih =>
    rw [tria]
    exact (tri_nn ..).add (ih _)

theorem gram_nn (ks : List K) (n : Nat) (ds : List Int) (x : Pt)
    {gs : List MP} (hg : ∀ g ∈ gs, IsNN g x) :
    IsNN (mmgram ks n gs ds) x := by
  induction gs generalizing ds with
  | nil => exact IsNN.nil _
  | cons g gs ih =>
    rw [mmgram]
    have hn := hg g (by simp)
    exact (hn.mul (tria_nn ..)).add (ih _ (fun h hh => hg h (by simp [hh])))

theorem gram_est (ks : List K) (n : Nat) (ds : List Int) (x : Pt)
    {gs : List MP} (hg : ∀ g ∈ gs, IsNN g x)
    {p : MP} {f : Pt → ℝ} (hf : Cov p f) (b : Bool) (hr : rad x ≤ 100)
    (test : measure4 b (msub p (mmgram ks n gs ds)) < 10000000000000000000) :
    -(gauge b x / 100000) ≤ f x := by
  obtain ⟨u,hu,hn⟩ := gram_nn ks n ds x hg
  exact ((hf.sub hu).error b x hr test).trans (sub_le_self _ hn)

def kx : K := ⟨1,0,0,0⟩
def ky : K := ⟨0,1,0,0⟩
def kz : K := ⟨0,0,1,0⟩
def kr : K := ⟨0,0,0,1⟩

def gx : MP := mx kx
def gy : MP := mx ky
def gz : MP := mx kz
def gr : MP := mx kr

theorem gx_cov : Cov gx (fun x => x 0) := (Cov.coord kx).swap (fun x => by simp [K.atPt,kx])
theorem gy_cov : Cov gy (fun x => x 1) := (Cov.coord ky).swap (fun x => by simp [K.atPt,ky])
theorem gz_cov : Cov gz (fun x => x 2) := (Cov.coord kz).swap (fun x => by simp [K.atPt,kz])
theorem gr_cov : Cov gr (fun x => x 3) := (Cov.coord kr).swap (fun x => by simp [K.atPt,kr])

def mQuad : MP := madd (madd (msq gx) (msq gy)) (madd (msq gz) (msq gr))
def mForth : MP := madd (madd (msq (msq gx)) (msq (msq gy))) (madd (msq (msq gz)) (msq (msq gr)))
def mFloor (b : Bool) :=
  madd (mscale (smallInt 50000000) (if b then madd (msq gz) (msq gr) else mQuad))
       (mscale (smallInt 25000000) (madd (msq mQuad) mForth))

noncomputable def quad (x : Pt) := x 0 ^ 2 + x 1 ^ 2 + (x 2 ^ 2 + x 3 ^ 2)
noncomputable def floorR (b : Bool) (x : Pt) :=
  (if b then x 2 ^ 2 + x 3 ^ 2 else quad x) / 2000 +
  (quad x ^ 2 + (x 0 ^ 4 + x 1 ^ 4 + (x 2 ^ 4 + x 3 ^ 4))) / 4000

theorem mFloor_cov (b : Bool) : Cov (mFloor b) (floorR b) := by
  have q : Cov mQuad quad :=
    (gx_cov.sq.add gy_cov.sq).add (gz_cov.sq.add gr_cov.sq)
  have f := (gx_cov.sq.sq.add gy_cov.sq.sq).add (gz_cov.sq.sq.add gr_cov.sq.sq)
  have s := (q.sq.add f).scale (ib_small 25000000)
  cases b
  · apply ((q.scale (ib_small 50000000)).add s).swap
    intro x; simp [floorR]; ring
  · apply (((gz_cov.sq.add gr_cov.sq).scale (ib_small 50000000)).add s).swap
    intro x; simp [floorR]; ring
theorem rad_sq_le (x : Pt) : rad x ^2 ≤ quad x := by
  unfold rad quad
  rcases max_choice (max |x 0| |x 1|) (max |x 2| |x 3|) with h|h
  · rw [h]
    rcases max_choice |x 0| |x 1| with h'|h' <;>
      rw [h',sq_abs] <;> linarith [sq_nonneg (x 0),sq_nonneg (x 1),sq_nonneg (x 2),sq_nonneg (x 3)]
  · rw [h]
    rcases max_choice |x 2| |x 3| with h'|h' <;>
      rw [h',sq_abs] <;> linarith [sq_nonneg (x 0),sq_nonneg (x 1),sq_nonneg (x 2),sq_nonneg (x 3)]

theorem floor_est (b : Bool) (x : Pt) : gauge b x / 4000 ≤ floorR b x := by
  have h := rad_sq_le x
  have ht := pow_le_pow_left₀ (sq_nonneg _) h 2
  rw [← pow_mul] at ht
  have t : sr b x ^2 ≤ (if b then x 2 ^ 2 + x 3 ^ 2 else quad x) := by
    cases b
    · exact h
    · simp [sr]
      rcases max_choice |x 2| |x 3| with h'|h' <;>
        rw [h',sq_abs] <;> linarith [sq_nonneg (x 2),sq_nonneg (x 3)]
  unfold gauge floorR
  norm_num at ht
  linarith [sq_nonneg (sr b x),show 0 ≤ x 0 ^ 4 + x 1 ^ 4 + (x 2 ^ 4 + x 3 ^ 4) by positivity]

theorem rad_pos {x : Pt} (hn : x ≠ 0) : 0 < rad x := by
  by_contra! h
  have hr : ∀ i : Fin 4, |x i| ≤ rad x := by
    intro i
    have hh := parts_rad x
    have hi : i = 0 ∨ i = 1 ∨ i = 2 ∨ i = 3 := by omega
    rcases hi with rfl|rfl|rfl|rfl
    · exact hh.1
    · exact hh.2.1
    · exact (le_max_left ..).trans hh.2.2.1
    · exact (le_max_right ..).trans hh.2.2.1
  apply hn
  funext i
  exact abs_nonpos_iff.mp ((hr i).trans h)

def TestNear (p : MP) (b : Bool) : Prop := measure4 b p < 10000000000000000000

theorem cert_pos {x : Pt} (hr : rad x ≤ 100) (hn : x ≠ 0) (b : Bool)
    {p a c d : MP} {f u v w : Pt → ℝ}
    (hf : Cov p f) (ha : Cov a u) (hc : Cov c v) (hd : Cov d w)
    (hu : -(gauge b x / 100000) ≤ u x)
    (hv : -(gauge b x / 100000) ≤ v x)
    (hw : -(gauge b x / 100000) ≤ w x)
    (test : TestNear (msub (msub p (mFloor b)) (madd a (madd c d))) b) :
    0 < f x := by
  have he := ((hf.sub (mFloor_cov b)).sub (ha.add (hc.add hd))).error b x hr test
  have pos : 0 < gauge b x := add_pos_of_nonneg_of_pos (sq_nonneg _) (pow_pos (rad_pos hn) _)
  linarith [floor_est b x]

end AGlob

/- Lin -/
namespace AGlob

abbrev Mat := Fin 4 → Pt
abbrev IV := Fin 4 → IB
abbrev IM := Fin 4 → IV
def RowsOK (r : IV) (x : Pt) := ∀ i : Fin 4, (r i).holds (x i)
def FrameOK (M : IM) (T : Mat) := ∀ i : Fin 4, RowsOK (M i) (T i)

noncomputable def lin (a x : Pt) : ℝ :=
  a 0*x 0 + (a 1*x 1 + (a 2*x 2 + a 3*x 3))
noncomputable def mv (t : Mat) (x : Pt) : Pt := fun i => lin (t i) x
def ml (a : IV) : MP := [(kx,a 0),(ky,a 1),(kz,a 2),(kr,a 3)]
theorem lin_cov {a : IV} {x : Pt} (h : RowsOK a x) :
    Cov (ml a) (lin x) := by
  apply (Cov.cons (t:=(kx,a 0)) (h 0) (Cov.cons (t:=(ky,a 1)) (h 1)
    (Cov.cons (t:=(kz,a 2)) (h 2) (Cov.single (k:=kr) (h 3))))).swap
  intro t
  simp [lin,K.atPt,kx,ky,kz,kr]
def boxT0 : IV := ![⟨999999999999999998999999,1000000000000000001000001⟩, ⟨-1000001,1000001⟩, ⟨-348855546429036843835074,-348855546429036841835073⟩, ⟨-3458279410581500976475,-3458279410581498976474⟩]
def boxT1 : IV := ![⟨1340576776621985374743985,1340576776621985376743986⟩, ⟨-2000193812313986048810227,-2000193812313986046810226⟩, ⟨374999999999999999000000,375000000000000001000000⟩, ⟨437499999999999999000000,437500000000000001000000⟩]
def boxT2 : IV := ![⟨-363017077222238811154934,-363017077222238809154933⟩, ⟨-1617964335391201131664404,-1617964335391201129664403⟩, ⟨-699196252838021244092119,-699196252838021242092118⟩, ⟨-49845534480539795392806,-49845534480539793392805⟩]
def boxT3 : IV := ![⟨994557854199315899432204,994557854199315901432205⟩, ⟨-2159549215957546666621386,-2159549215957546664621385⟩, ⟨489421352427928547859878,489421352427928549859879⟩, ⟨-896847422034458275442608,-896847422034458273442607⟩]
def boxT : IM := ![boxT0, boxT1, boxT2, boxT3]
def boxS0 : IV := ![⟨690835757949343845351537,690835757949343865351538⟩, ⟨117014825270408143997137,117014825270408163997138⟩, ⟨-234703227840153869666334,-234703227840153849666333⟩, ⟨67462747093306139339247,67462747093306159339248⟩]
def boxS1 : IV := ![⟨235484285612418418078458,235484285612418438078459⟩, ⟨-191631916260160705110721,-191631916260160685110720⟩, ⟨-275618193638368018979688,-275618193638367998979687⟩, ⟨-79071418285327024161572,-79071418285327004161571⟩]
def boxS2 : IV := ![⟨-883418582572577024834869,-883418582572577004834868⟩, ⟨327790897915981680335535,327790897915981700335536⟩, ⟨-673137988049089780656387,-673137988049089760656386⟩, ⟨200721487851724446894631,200721487851724466894632⟩]
def boxS3 : IV := ![⟨-283022157995616843112791,-283022157995616823112790⟩, ⟨770080189389880932318259,770080189389880952318260⟩, ⟨36056312417179005366954,36056312417179025366955⟩, ⟨-740269055017159572381243,-740269055017159552381242⟩]
def boxS : IM := ![boxS0, boxS1, boxS2, boxS3]
def oneG : MP := mc (IB.num 1)
def overX : IB := (IB.num 10).divPos (IB.num 17)
def cutX : MP := msub oneG (mscale overX (madd oneG (ml boxT0)))
def cutZ : MP := msub oneG (mscale (smallInt 10000000000) (madd oneG (ml boxT2)))
def cutY : MP := msub
  (madd (mc (smallInt 60000000000)) (mscale (smallInt 125000000000) (madd oneG (ml boxT3))))
  (madd oneG (ml boxT1))
def cutR : MP := msub
  (madd (mc (smallInt 270000000000)) (mscale (smallInt 212000000000) (madd oneG (ml boxT2))))
  (madd oneG (ml boxT3))

def gl0 := [oneG,madd oneG (ml boxT0),madd oneG (ml boxT1)]
def gl1 := [madd oneG (ml boxT2),madd oneG (ml boxT3),cutX]
def gl2 := [cutZ,cutY,cutR]

def Feasible (v : Pt) : Prop :=
  0 ≤ 1 + v 0 ∧ 0 ≤ 1 + v 1 ∧ 0 ≤ 1 + v 2 ∧ 0 ≤ 1 + v 3 ∧
  1 + v 0 ≤ 17/10 ∧ 1 + v 2 ≤ 10 ∧
  1 + v 1 ≤ 3/5 + 5/4*(1+v 3) ∧
  1 + v 3 ≤ 27/10 + 53/25*(1+v 2)

theorem oneG_cov : Cov oneG (fun _ => 1) := by
  simpa [oneG] using Cov.const (IB.holds.num 1)
theorem overX_ok : overX.holds (10/17) := by
  have t := (IB.holds.num 10).divPos (IB.holds.num 17) (by decide)
  norm_num at t
  exact t

theorem gl_nn {T : Mat} (ht : FrameOK boxT T) {x : Pt} (hx : Feasible (mv T x)) :
    (∀ g ∈ gl0, IsNN g x) ∧ (∀ g ∈ gl1, IsNN g x) ∧ (∀ g ∈ gl2, IsNN g x) := by
  have a : Cov (madd oneG (ml boxT0)) (fun v => 1+mv T v 0) := oneG_cov.add (lin_cov (ht 0))
  have b : Cov (madd oneG (ml boxT1)) (fun v => 1+mv T v 1) := oneG_cov.add (lin_cov (ht 1))
  have c : Cov (madd oneG (ml boxT2)) (fun v => 1+mv T v 2) := oneG_cov.add (lin_cov (ht 2))
  have r : Cov (madd oneG (ml boxT3)) (fun v => 1+mv T v 3) := oneG_cov.add (lin_cov (ht 3))
  obtain ⟨ha,hb,hc,hr,hx,hz,hy,hw⟩ := hx
  simp only [gl0,gl1,gl2,List.mem_cons,List.not_mem_nil,or_false]
  refine ⟨?_,?_,?_⟩
  · intro l hl
    rcases hl with rfl|rfl|rfl
    · exact ⟨_,oneG_cov,zero_le_one⟩
    · exact ⟨_,a,ha⟩
    · exact ⟨_,b,hb⟩
  · intro l hl
    rcases hl with rfl|rfl|rfl
    · exact ⟨_,c,hc⟩
    · exact ⟨_,r,hr⟩
    · refine ⟨_,oneG_cov.sub (a.scale overX_ok),?_⟩
      linarith
  · intro l hl
    rcases hl with rfl|rfl|rfl
    · refine ⟨_,oneG_cov.sub (c.scale (ib_small 10000000000)),?_⟩
      push_cast; linarith
    · refine ⟨_,((Cov.const (ib_small 60000000000)).add
        (r.scale (ib_small 125000000000))).sub b,?_⟩
      push_cast; linarith
    · refine ⟨_,((Cov.const (ib_small 270000000000)).add
        (c.scale (ib_small 212000000000))).sub r,?_⟩
      push_cast; linarith
end AGlob

/- Squares -/
namespace AGlob
set_option maxHeartbeats 80000000
set_option maxRecDepth 8192
def ksFull : List K := [⟨1,0,0,0⟩,⟨0,1,0,0⟩,⟨0,0,1,0⟩,⟨0,0,0,1⟩,⟨2,0,0,0⟩,⟨1,1,0,0⟩,⟨1,0,1,0⟩,⟨1,0,0,1⟩,⟨0,2,0,0⟩,⟨0,1,1,0⟩,⟨0,1,0,1⟩,⟨0,0,2,0⟩,⟨0,0,1,1⟩,⟨0,0,0,2⟩]
def idxFull : List K := [⟨2,0,0,0⟩,⟨3,0,0,0⟩,⟨4,0,0,0⟩,⟨5,0,0,0⟩,⟨1,1,0,0⟩,⟨2,1,0,0⟩,⟨3,1,0,0⟩,⟨4,1,0,0⟩,⟨0,2,0,0⟩,⟨1,2,0,0⟩,⟨2,2,0,0⟩,⟨3,2,0,0⟩,⟨0,3,0,0⟩,⟨1,3,0,0⟩,⟨2,3,0,0⟩,⟨0,4,0,0⟩,⟨1,4,0,0⟩,⟨0,5,0,0⟩,⟨1,0,1,0⟩,⟨2,0,1,0⟩,⟨3,0,1,0⟩,⟨4,0,1,0⟩,⟨0,1,1,0⟩,⟨1,1,1,0⟩,⟨2,1,1,0⟩,⟨3,1,1,0⟩,⟨0,2,1,0⟩,⟨1,2,1,0⟩,⟨2,2,1,0⟩,⟨0,3,1,0⟩,⟨1,3,1,0⟩,⟨0,4,1,0⟩,⟨0,0,2,0⟩,⟨1,0,2,0⟩,⟨2,0,2,0⟩,⟨3,0,2,0⟩,⟨0,1,2,0⟩,⟨1,1,2,0⟩,⟨2,1,2,0⟩,⟨0,2,2,0⟩,⟨1,2,2,0⟩,⟨0,3,2,0⟩,⟨0,0,3,0⟩,⟨1,0,3,0⟩,⟨2,0,3,0⟩,⟨0,1,3,0⟩,⟨1,1,3,0⟩,⟨0,2,3,0⟩,⟨0,0,4,0⟩,⟨1,0,4,0⟩,⟨0,1,4,0⟩,⟨0,0,5,0⟩,⟨1,0,0,1⟩,⟨2,0,0,1⟩,⟨3,0,0,1⟩,⟨4,0,0,1⟩,⟨0,1,0,1⟩,⟨1,1,0,1⟩,⟨2,1,0,1⟩,⟨3,1,0,1⟩,⟨0,2,0,1⟩,⟨1,2,0,1⟩,⟨2,2,0,1⟩,⟨0,3,0,1⟩,⟨1,3,0,1⟩,⟨0,4,0,1⟩,⟨0,0,1,1⟩,⟨1,0,1,1⟩,⟨2,0,1,1⟩,⟨3,0,1,1⟩,⟨0,1,1,1⟩,⟨1,1,1,1⟩,⟨2,1,1,1⟩,⟨0,2,1,1⟩,⟨1,2,1,1⟩,⟨0,3,1,1⟩,⟨0,0,2,1⟩,⟨1,0,2,1⟩,⟨2,0,2,1⟩,⟨0,1,2,1⟩,⟨1,1,2,1⟩,⟨0,2,2,1⟩,⟨0,0,3,1⟩,⟨1,0,3,1⟩,⟨0,1,3,1⟩,⟨0,0,4,1⟩,⟨0,0,0,2⟩,⟨1,0,0,2⟩,⟨2,0,0,2⟩,⟨3,0,0,2⟩,⟨0,1,0,2⟩,⟨1,1,0,2⟩,⟨2,1,0,2⟩,⟨0,2,0,2⟩,⟨1,2,0,2⟩,⟨0,3,0,2⟩,⟨0,0,1,2⟩,⟨1,0,1,2⟩,⟨2,0,1,2⟩,⟨0,1,1,2⟩,⟨1,1,1,2⟩,⟨0,2,1,2⟩,⟨0,0,2,2⟩,⟨1,0,2,2⟩,⟨0,1,2,2⟩,⟨0,0,3,2⟩,⟨0,0,0,3⟩,⟨1,0,0,3⟩,⟨2,0,0,3⟩,⟨0,1,0,3⟩,⟨1,1,0,3⟩,⟨0,2,0,3⟩,⟨0,0,1,3⟩,⟨1,0,1,3⟩,⟨0,1,1,3⟩,⟨0,0,2,3⟩,⟨0,0,0,4⟩,⟨1,0,0,4⟩,⟨0,1,0,4⟩,⟨0,0,1,4⟩,⟨0,0,0,5⟩]
def gg00 : List Int := [2236087782, 57646, 7417, 43968, 9592, 50425, 46184, -69898, 35163, 69176, 31516, -11877, 58237, 29199, 2236131573, -21459, 104353, 20328, 67108, 92141, -105848, 69116, 131787, 28073, -15566, 102538, 58934, 2236087403, -64973, 6956, 13256, -7616, -10344, -9552, -17090, 10589, -5132, -5008, -4173, 2236220817, -35744, 69464, 45153, -54339, 101636, 196796, 68563, -32341, 89329, 40054, 2236088704, 40253, 73268, -25971, -7640, 138, 27374, 27225, 895, 3006, 2236149766, 106891, -50196, 64942, 134059, 53250, 1523, 48843, 37779, 2236185134, -119359, 9707, 60991, 83958, 87837, 48293, 26973, 2236187774, -45145, -92990, -36317, 8401, -100425, -32155, 2236117334, 155708, -28587, -61643, 50822, 31803, 2236218110, -10468, -85383, 78708, 48751, 2236217832, 27880, 12941, -8727, 2236125418, -52944, -12866, 2236189784, 43446, 2236146306, 75373032382, 95937127398, 3973243842, 110848133666, -78389170101, -43772921391, 16002728334, -20194891349, 23555879102, 96973040534, 141520868043, 11106304409, 2140324198, 17630465305, 16970592419, -18402669615, 66742370394, -56241009290, -119367039201, -69904889363, -13045429611, -22095068147, -3075905190, 14770846911, 8690623944, 9346964867, -49539131051, 29610476022, -123356476471, 31694969682, -22123548242, 14272221148, -85417454685, -24290297409, -40706214103, -113872673587, 11934532364, 40678493431, -15025048385, 16144952470, 1138401966, 22390654347, 8835264088, 18036351705, 8747656300, 10530031470, 22740198879, -3431919703, -9263168419, 11233661834, 10126057969, 33140442395, 17017755261, 13444262338, 9329562989, 8004312286, 13286779203, -3498068195, -7397761066, 15284109579, 12279924076, 6106909655, 4745550323, 3492888936, 3536853010, 5808346196, -1180879907, -2661886046, 5546754359, 3914308106, -445492107, 503150572, 972907679, 849287332, 49727112, 76013545, 913391061, 4227161474, 318997931, -22703958, 987806451, -344461303, -829577534, 245445009, 3304824271, 493483800, 759250362, -39282651, -154601056, 385846176, 3714554124, 1408952594, 43361440, -74167937, 517442943, 4098255866, -53229936, -320294349, 438595627, 3188103099, 106205437, -41014180, 3281838267, -81650899, 3369808611, 62290562354, 24166959906, 69604894226, -102256559124, 12421482676, 77858092051, 130115790550, -89115661707, -4434792094, 18846435706, -14357170042, 71811664930, -25560705263, 40485608464, 16633589058, 2796586007, -74772079214, 49960807464, 44746750206, 79072448663, 11134822732, -93238168, 1461830694, 2666776671, 10353774570, -17420052473, -106896193, 9642576824, 2841221160, -12168288925, -33992303321, -39803207691, -21070095551, -5088625165, -8333152151, 3209043600, 65762099, 7946406841, -17750924000, 15083410919, -10576477142, -12256041435, -19392430019, -4067436629, -529801979, -1255048037, -86073290, -2145873786, 4170653287, -2082304665, 5371554558, 11423225151, 13544131719, 5595472344, 1591902134, 2906912943, -1243249306, 735817907, -2680105953, 6233408244, 14490430267, 15682098364, 3864650029, 1915309625, 4154483671, -2178406276, 2286374026, -2978123293, 9129589750, 4837265816, 358221118, 245656196, 607688692, -313487901, 523260996, -539036372, 1317987389, 4697368727, 253996349, -50031444, 204599424, -1189403365, -65413901, -164403168, 3190223975, 89919890, -49104121, -27920931, -22590486, 204594050, 3274074614, -147618501, 148413832, -56227882, 505876987, 3214375514, -137663135, 23332347, -326822486, 3393880018, -54390369, 299625315, 3196094665, -104910394, 3654898400]
def vp00 : List Int := [95662082574, 6133083542, 36181354538, 143564845023, 174728917237, -8489610525, 166161267486, 239381238795, 103576519409, 4236093084, -9123735754, 136962521291, 18307783198, -7859876784, -144371235909, 23224328201, 23999736684, -1247237333, 92704069146, 354172063342, 538294695938, 210609145145, 35950665953, 232640442440, 551083758487, 128846373953, 84038310683, -181330910400, -630937884580, 51054836388, -14252357214, -5010119600, 61818667740, 428579952528, 779986779224, 443227144976, -14582195904, -251129478423, -211292681385, -82430305526, -245052476506, -21551466825, 119563302658, 419477733805, 361438084178, -143112689211, -290520581381, -93258955729, 92750123670, 154016536640, -98854420697, 18513812846, 39706829888, -559051436267, -647303779444, 1890685088, 161043022332, 89782001752, -244217004475, -312533911393, 516794469811, 907435294048, 206346921086, 116712123304, 147465215722, -1422506638, -234794442001, -1038823851047, -965794751875, -233956489280, 378567069585, 1110686948427, 423297504596, 375823948860, 624052946821, -33095324532, -173693750624, -546055197555, -302013608932, 242242383200, 422697616820, -59817466403, -67150443428, -25580116537, 91356061379, 3320712672, 485071827407, 878732340987, 581975805594, 240033158261, 324813976324, 521601489503, 160180778458, 293410655559, 170301816289, -2482698901, -57325987942, 41242911027, 122303210183, -516401316282, -436772985877, -189386537086, 67672340171, 62507358793, -130369087033, 5107690898, -497158383, -29453535963, -500653582, 252099828377, 232383465903, 25910759539, -27868428777, -25001555108, 28155213671, 29969458273, 18037342272, 34284282475, -48046811029, -14633967864, 9054195004]
def pg00 := mzip idxFull vp00
theorem ck00 : measure4 false
    (msub pg00 (mmgram ksFull 105 gl0 gg00)) < 10000000000000000000 := by
  decide +kernel
def gg01 : List Int := [10613646776, 3945844317, 16786536101, -9199326134, -15214430352, -26027312535, -41615994118, -14935621588, -5567425760, -9861113481, 5843654516, 3313128247, 10939343616, -14257911374, 3393656952, 1901383607, -1042002247, -1723322831, -2948119929, -4713824340, -1691766937, -630619268, -1116974349, 661915646, 375280429, 1239119949, -1614999957, 5816898083, -2245652259, -3713988669, -6353497854, -10158853225, -3645907587, -1359062663, -2407183829, 1426486859, 808762842, 2670375211, -3480479383, 3480783238, 1005202601, 1719627054, 2749567923, 986799047, 367848767, 651538517, -386096690, -218900285, -722757968, 942019719, 3844026561, 2125670591, 3398809280, 1219789454, 454690012, 805355914, -477244388, -270584201, -893421651, 1164455669, 4411342719, 3428805530, 1230574657, 458709354, 812480043, -481465726, -272977872, -901318055, 1174750644, 4735842877, 941808598, 351072247, 621827560, -368491971, -208918265, -689826302, 899092657, 3273229866, 81278635, 143962650, -85304778, -48374623, -159703028, 208178365, 3176883313, 51618605, -30587285, -17344798, -57252409, 74616565, 3207461943, -53167717, -30148264, -99533331, 129705665, 3177787842, 17519412, 57870883, -75402234, 3167224943, 32589890, -42488907, 3215587726, -137731601, 3249388126, 62969068964, 27800123196, 157624213868, -337707035972, 85093767495, 34051399946, 102267954563, -137451580297, -46940633348, -37615956692, 9759946885, 102832805056, -78052001805, -502309741, 68676166255, -57981875453, 17444592608, 30614297246, 10136010614, 46441962006, 29420103387, 17876592832, 1023151343, 10453112711, -13811219075, 77403441533, -49724820186, 11372869753, -16993916844, 1231659660, -5683553215, -5309563892, -8502161990, -4041667850, -3848176947, -23429755, 6814965860, -6201953330, -6144877021, 7756323440, -3055467154, -4486715788, -7198502901, 1912324185, 94055560, -314249795, -401360165, -1149166131, 675591953, -3470383796, 4769460513, 8478809798, 10960560641, 808178274, 1368959630, 2261869757, 272256349, -1415960650, 80452267, 8918866594, 9580430901, 10146751562, 808462921, 1265108512, 2495195277, 39898348, -1615604582, -1135141518, 10315485086, 4959280695, 255697030, 389685893, 536796262, 118994547, -352487302, 326779350, 1954126685, 3425280332, 229893710, 128082690, 36436993, -344990617, 610369297, -146591325, 3218658946, 72392916, 25831207, -147033161, 281307029, 14313004, 3261001172, -48080580, -174078915, -258099350, 811767898, 3182978542, 17829199, 257515183, -315651012, 3291976879, -108060690, -374022632, 4017884492, -1770164477, 4491630034, 142087129402, 272732170221, -96077278050, 190354884852, 136534529250, 87302879776, 54783682191, -14894662907, 127345600113, 150200467337, -108770663369, 65392255558, 40999196587, 78189594466, 24050132094, -21420383658, -15417464643, 798971416, 37550775420, -20006723094, -32060398045, -51493579017, -68104018357, 79362968044, 20870549099, 31923162561, -18548242999, 5492948217, 6426392830, 1801202175, -7620562888, 5536908772, 7375840721, 14051881203, 18318974043, -20381498637, -3989547354, -6962783208, 5532712556, 6689889077, 1951404525, -4296328352, 3825580101, 4572860898, 9639153316, 12472068824, -13528882639, -2131970765, -4156361410, 3962292947, 3398351080, -208277107, 457097339, 381623877, 1129759129, 1431927058, -1442268530, -58113296, -290587009, 517368098, 4656472703, -1475845052, -2223990638, -3779840829, -4974065510, 5705405032, 1371254919, 2178539279, -1405918880, 3550396455, 914135737, 1853618142, 2405137729, -2633928386, -453139867, -843569788, 750015769, 3695311452, 1776515173, 2326934337, -2629349879, -574663285, -952406411, 680063797, 4476921444, 2904382627, -3157437628, -508191342, -979590278, 918785845, 4291114020, -2143679282, -363507110, -681758138, 613410531, 3956744352, 316265266, 521255278, -367506786, 3256431304, 207721497, 10517328, 3284061578, -37956126, 3220584713]
def vp01 : List Int := [123907688142, 183967893861, 41118982481, -29057619154, 354980457140, 25540107175, -504428931035, -260336638416, 363827444732, -140580405377, -666910586776, -470238336412, 154814241521, -283097506417, -32809692701, 109154164885, -33646778160, -55853628244, 89649488962, 720192097289, 841623895566, 186287837446, -210581146290, 433985242388, -375505706946, -665037332003, 201657536517, -631210417891, -354925880108, 777382152692, -10401067966, -28372234999, 326581628325, 681286810220, 914378884256, 283236672294, -764647361428, -643811344758, -779492047270, 295414964127, -310026029136, 299383850467, 443762977251, 860768012587, 335560476792, -766350978709, -536347804308, 213269490782, 266743708022, 190728032758, -238025330290, 62583162322, -204514892373, -1317125764284, -1338109493911, -266244534816, 259887035889, -156647532839, 1078609655989, 540115648569, 632259021334, 1022138605380, 399142120457, -901400136727, -83524203359, -9686090389, -1239703374863, -2226847791837, -2327950206661, -705678923925, 3237852909668, 2188073390872, 720291132644, -472787403059, 260388162817, -308714047970, -1832707313093, -2402889096444, -787808780629, 2744516862685, 984142912403, -115371166166, -941296124306, -576214050258, 497107068113, -173118156062, 1298557780603, 2321985034776, 1763770353362, 224490977729, -2473396727455, -1904060780488, -405300035201, 133928344752, -341979695434, 31104983072, 2216402326324, 2473000430653, 606590413370, -1575058678052, -708275274814, -20983015252, 1420170254135, 514208884460, -312231932535, 253659333036, -912073945368, -1062455244463, -172920699985, 43670478371, 183593197540, 38875183839, -551469188566, -319707818558, 122400855823, -143048701181, 68142139372, 11675537670, -53844857358, 93427354792, -24526838386]
def pg01 := mzip idxFull vp01
theorem ck01 : measure4 false
    (msub pg01 (mmgram ksFull 105 gl1 gg01)) < 10000000000000000000 := by
  decide +kernel
def gg02 : List Int := [152168601784, 301215647262, -31529436757, 347824504049, 22164852438, 255091725574, 187996345187, -196738279604, 267956727998, 542576896311, -26321777904, -96713499390, 211776324108, 139213275860, 26281860995, -808015299, 27678669308, -51056333376, -4340203618, -122567524888, 28422576057, 187581614343, 136007651436, -227062516276, -121066431885, -23878150147, 69419983315, 3199104348, -185000092, -1764174334, -953087116, -4662670671, 1566973406, 5373406688, 2791290254, -7449650151, -3709816627, -1463922846, 1861554948, 4639930397, -2965843950, 364861609, -6791433991, 1201761591, 11747808708, 9366509778, -13494129754, -7396361817, -896330331, 4445177651, 14501754311, 6132929250, 35797630288, -11300351443, -43903700975, -25011828222, 58980882943, 29828580019, 10404101490, -15463532426, 3798499134, 3242949631, -1399857890, -2612357679, -420700620, 4423030399, 2008527520, 1372710043, -797364578, 8011460143, -2077652513, -8502758524, -5006716505, 11283489432, 5741248171, 1900082463, -3013502978, 3384098940, 261068744, -382204197, -805005947, -293539725, -436737968, 30901636, 5647992654, 3473040742, -4127325988, -2357669065, -26473636, 1511043951, 4263769611, -999063700, -739843414, 432525578, 634058962, 4328706173, 971329447, 484086385, -450851446, 3342990404, 86984984, -195180415, 3302036929, 48342328, 3229943368, 20130000331, 77009257803, -36720562735, 14880034489, 20498074377, 6829382582, 36252886061, -67429216555, 25121663230, 9404111726, -24287061341, -20591177205, 90869921015, 8368428070, 12651307343, -5655675075, 2291821127, 3157081153, 1051835497, 5583606430, -10385340951, 3869212639, 1448413492, -3740696149, -3171423038, 13995657397, 1288886217, 3483068769, -248047807, -341612905, -113796012, -604178738, 1123776696, -418698007, -156740669, 404822834, 343180023, -1514463752, -139457285, 3207639733, 123864965, 41251547, 219101268, -407580110, 151877367, 56879121, -146830537, -124488827, 549295972, 50575813, 3245349408, 54672479, 290076150, -539451423, 200959292, 75217152, -194250785, -164725146, 726975257, 66957311, 3171172928, 93966347, -174667219, 65057257, 24351964, -62836858, -53333890, 235393504, 21695237, 3401785523, -859398402, 320135143, 119825755, -309425514, -262411027, 1158136897, 106674345, 3833939127, -456590375, -170920316, 441378147, 374275008, -1651611599, -152119500, 3231683902, 51423223, -132780508, -112552778, 496634083, 45733381, 3171701259, -48511718, -41115674, 181343634, 16709257, 3224209883, 103756961, -457999342, -42158854, 3205178975, -375890514, -34624501, 3895568613, 122318173, 3166897862, 23825624731, 68058130885, -27448523383, 46210751708, 25396518015, -10081873812, 90247162649, -122112035234, -189715661, 635331221, 74119626844, 15408712355, 48728664041, 10831008205, 32173555021, -74423616436, 270305311812, -45107449524, 32426411177, -17480244310, 36266349948, 63456767355, 121667332758, 62994393063, -37112824136, 34829974086, -8936820676, 38342467965, -177355389654, 59490494478, -18665095953, 72417496467, -27744321162, -68011559677, -120031687608, 98868457079, 55570603294, -57320328725, 36573332669, 22068174824, -15467517257, -1354593126, -23428522220, -5927160613, 15845398785, 25092102661, -54684882316, -15932169151, 25621880111, -12817778364, 8759815840, 4658632717, 14296893536, 3883139476, -4513786675, -4906664013, 29687173698, 7212905211, -17848048973, 3899375874, 6846205763, 4617580875, -13857160244, 7936765612, 15937921149, -25586475792, -3279149137, -4691052205, -11767200461, 6355440395, -3870473754, 38027430, 768353342, 2684985760, 1184115363, -2487290072, -617632999, 16389663845, -6705760135, -11772496523, 28140633245, 4417091021, -5864548674, 9204433773, 4192795410, 3525293837, -5961253960, -1071707824, -1053936453, -2433787330, 5195559541, -4948698060, -837734063, -1592627501, -2249557400, 7037052222, 949136780, -1175304945, 1343896527, 3262717829, -632206213, -22002096, 5231597589, 774673264, 3360514027]
def vp02 : List Int := [233526521127, 111950426553, 263552675634, -114507225868, 975278188332, 827867591917, -84512766138, 20955399607, 1091044701567, 2172387633213, 216355352964, 333275815121, 1763611813311, 1812281795452, 177180928596, 1531852274761, 9647041475, 57100865565, -148890305315, 1071029640121, 565177684029, -396896982592, -546280657821, 2727780199746, -263582851334, 536190958047, 2675570046653, 3634308362070, 985863764685, 5016118888006, 24653425177, 33382354599, 317406582198, -372360970711, 1217903026852, -726463817270, -1946582012532, 490870503310, 990784728639, 3146941525939, 555078505642, -277832383652, 262056360704, 175559808023, -696998560972, -1803421059083, 826868385689, -120010535051, 253842826678, -344744569397, 336879750974, -81096975170, 1041911930934, -2341528258766, 247487044819, 264353849722, 2823636451205, 623881175223, 299954691317, -227581737173, 4272659027597, -1951184435788, -605489041547, -1931324146827, -63941012365, 11108597023, -2360729899542, 1916440168166, -416444258137, 939635413206, 9455367770624, -166176314579, -1143588637237, -1944967224247, -884441109643, 341809372502, -1676641413711, 2338023930038, 1089822389558, 2519519575527, -1406840529221, 175188632565, 309722122018, 601794166797, -588463129490, 169797443387, 5190777822878, -1980139162520, 572737830814, -464524135988, -326015384846, -241835307295, 245119256725, 2781843187907, 171677879151, -28622284183, 642207237234, -2091529108169, -728893623555, 1109007381986, 1145048260690, 210369552339, -549085906511, -576716243250, 442601019561, -258767023937, 1095276600317, -125469680857, 173421353561, 440341766117, -415976663442, -64785943384, 1107162859983, 344709373661, -150556069497, 113079242909, 159650268698, -45959820143, 101891668375, -78793386931, 15472643378]
def pg02 := mzip idxFull vp02
theorem ck02 : measure4 false
    (msub pg02 (mmgram ksFull 105 gl2 gg02)) < 10000000000000000000 := by
  decide +kernel
theorem testP0 {T : Mat} (ht : FrameOK boxT T) {x : Pt} (hx : Feasible (mv T x))
    (hr : rad x ≤ 100) (hn : x ≠ 0) {p : MP} {f : Pt → ℝ} (hf : Cov p f)
    (test : TestNear (msub (msub p (mFloor false)) (madd pg00 (madd pg01 pg02))) false) :
    0 < f x := by
  obtain ⟨ta,tb,tc⟩ := gl_nn ht hx
  obtain ⟨_,ha⟩ := mzip_has idxFull vp00
  obtain ⟨_,hb⟩ := mzip_has idxFull vp01
  obtain ⟨_,hc⟩ := mzip_has idxFull vp02
  exact cert_pos hr hn false hf ha hb hc
    (gram_est _ _ _ _ ta ha _ hr ck00)
    (gram_est _ _ _ _ tb hb _ hr ck01)
    (gram_est _ _ _ _ tc hc _ hr ck02) test
def gg10 : List Int := [2236070182, -6982, 2235, 13349, -1412, 8503, 4428, -7870, -8041, 9990, 5050, 2500, -169, -477, 2236105525, -40130, 95770, -19359, -49537, 58223, -17522, 139393, 80669, 26438, -35744, 86558, 42460, 2236085171, -96226, 21531, 25484, -21617, 6230, -88810, -67205, -24168, 27700, -51875, -22214, 2236286980, -87030, -15715, 87431, -3230, 274905, 283976, 136294, -75608, 159023, 52081, 2236080914, -8282, -4619, 10919, -63475, -57006, -15384, 18407, -33594, -9703, 2236108002, -39872, -22516, -61050, -20491, -22467, 16242, -40707, -25677, 2236122071, -59885, 96826, 70360, 40199, -10943, 83077, 56437, 2236174087, -32621, -32545, 28794, 10176, -39527, -46562, 2236222077, 208162, 45292, -83293, 185151, 78358, 2236192572, 65260, -72729, 131638, 32449, 2236175087, 1931, -23134, -39900, 2236089946, -71771, -21809, 2236189260, 73158, 2236162390, 68124973879, -67104263914, -134259646922, 54618626427, -23987293824, -256961636484, 115009719032, -58202688816, -278459034591, -72320805563, 114148984604, 12571681857, -35562580026, 44123928924, 105671629787, -144380995515, 228531172528, -90244990327, -128439159280, 23624762773, -57791725132, 212900181447, 165918818721, 48163942760, -96298118688, 14069984574, 60181904777, 31027537247, -225363539023, 54577659454, -43120541205, 54076501222, -153500680972, -85403361130, -68646937021, -118119269002, 6683756631, -7146970782, 53652094892, 81119871228, -17761289250, 34261781533, -28267025987, 67836824129, 39155355340, 24879470775, 41429065681, 478565743, 3974039451, -26348666962, 3315099229, 485258246, -118152559, 388106664, -866022342, -623782605, -25377273, 389303247, -61329420, -290610817, 6641963818, -2535701728, 3255411771, 3753607422, 859625847, -405949893, 365383465, 516217790, -1745863941, 3476445859, -871469417, -985012886, -332973217, -87714168, -33620289, -123868190, 418856928, 4997838461, -3090730966, -1459396494, 2098747267, 1224862525, -287066331, -1420032100, 6563348024, 2326066741, -1389120117, -1222971828, 512672902, 534992946, 3478306873, -61896837, -331931388, 88890830, 174711785, 3638150556, 136813731, -73899625, -272765146, 3268259825, -33163185, -200242399, 3173541101, -1954612, 3319060762, 8410875260, -32894417803, 22792388678, -30399902124, 2074714882, 50272409294, -9333433104, -58421609239, -56213824370, -25934978120, 4110255013, 14798510653, -16023658556, 6697060600, 30871117245, -49688570881, 110858386183, -37409920245, -29367207457, -18349777243, 67520207023, 92602086665, 89281301635, -20207349369, -36764549156, 3534382129, -38294897563, 15571032834, -42041581924, 17014790733, -6181237907, 12214501137, -7014697582, -21143384939, -29929962183, 8191436062, 12288693953, -573333990, 10716751359, 9810646133, -3915335488, 3024341999, -3169505461, -79087308, 3211628709, 6335538188, -1774032009, -2364712692, -718974161, -2616675697, 4435511636, -3113915495, 2766569040, -2530687759, -1393069367, -8336770384, 414331618, -727740211, 13704935165, 13054466642, 5836992366, -1878286042, -2266368726, -2011599313, 2317990056, -191822924, 650369167, -5402489183, -4288090688, 3872088856, -2635972370, -1516555137, -5147337991, 149522682, -467229882, 8487921999, 8254961122, 6937308564, 3272388848, 6932615852, -23687471, 627509314, -11364669173, -11388711088, 3803475420, 1403323949, -154007514, -241168262, -1064988408, -1437431080, 5582919327, -91440996, 484117304, -6735166620, -6352143531, 3199798683, 137730042, -388131325, -277143021, 3334120122, -1472375393, -1170088605, 6367430001, 4188773352, 4020889739]
def vp10 : List Int := [47167548985, 15024810506, 105365551357, 143416593986, -96962941736, -624912246653, -213467843631, 290064277729, 177095443478, -171600801120, 98553610150, 395791197491, 877117662001, 1948121601356, 928794404800, 1251589691884, 1698030430231, -244542892581, -179094619930, 363710043195, 572447122838, -40102927068, -170625289387, 707751050040, -173325810855, -1305086209687, 519938976086, -274844663519, -800846494342, 1306969487198, 1346875816379, -830708951385, 430701369234, 200826125707, -74576986588, 418612748354, -728371284573, -1054553384474, 263906559497, -21525402103, 85565402487, -371833246817, 168722924519, 437203317154, -98898120252, -383884762717, -483450605276, 202589529154, 43344026952, 126765942554, 55929574708, -26581837355, 69304054876, -834188653435, -1053737038891, -126715947442, 498128565381, 21002524255, -43331082992, 354564368378, 1140132673505, 1406395749799, 231297614303, -689562387978, -727217741071, 140231527227, -1083540470574, -1176848936336, -219478732766, -399696824600, 1010019295146, 2009031765132, 477906740336, -429378900344, 233407210919, 178297936340, -226129682422, -716682775861, 46806513841, 121134501999, 102954845149, -215600509463, 73963169417, -63401644169, -18330500107, 17147475108, 1276613296028, 2051975128273, 1149298198807, 417222717006, 665526476098, 292704846375, -490173420442, 397005338558, 208066848352, 139504889734, -525394997235, 4451295778, 242888621366, -474734516621, -56252996603, 60798766961, 1185934130, -132178139669, -101466401160, 40417545327, 2264327028, -396268550153, -357562692078, 185465505585, 159023249687, -71515680294, -42144926235, 86107646108, -43829745776, 27972163013, 69377662388, 93021597920, -34096670195, -22010575181, 8858855440]
def pg10 := mzip idxFull vp10
theorem ck10 : measure4 false
    (msub pg10 (mmgram ksFull 105 gl0 gg10)) < 10000000000000000000 := by
  decide +kernel
def gg11 : List Int := [22435807759, -77510743231, 26397986764, 61320829284, -13725606479, 96744861257, -6879993466, 3469060838, -104730046258, -81309375990, 47355985562, 37731431752, 104103770641, -11074148431, 11479293999, -3612841458, -8392398928, 1878495363, -13240552556, 941605860, -474781220, 14333405706, 11128044511, -6481158675, -5163943276, -14247692492, 1515615509, 3327446077, 748272803, -167484710, 1180559723, -83943674, 42338268, -1278012188, -992216913, 577882698, 460437271, 1270371876, -135135842, 3901809253, -299690054, 2112281482, -150228573, 75739652, -2286602988, -1775237430, 1033946158, 823794469, 2272938549, -241783029, 3189349426, -379942010, 27039447, -13619084, 411279353, 319305759, -185956437, -148172575, -408820727, 43494993, 4289141984, -139224578, 70188194, -2119246784, -1645330192, 958251571, 763511597, 2106571699, -224095371, 3165955371, -3691127, 110947592, 86127260, -50128225, -39967175, -110268193, 11746455, 3163261938, -55886002, -43403899, 25249550, 20143110, 55574889, -5908656, 3915804188, 1057463574, -615903528, -490713102, -1353895807, 144014920, 3478047866, -351099889, -279751969, -771830074, 82101135, 3253960144, 143958335, 397188768, -42247809, 3217534930, 302277621, -32153997, 3548560552, -77710447, 3165989332, 24019787657, -76855073961, 53787064550, -15096298046, 4298916405, 97350367891, -8097797995, 5319572773, -124015565895, -12186872400, 23784756601, 54959585674, -77825063427, -2517325978, 19746925519, -104337317191, 245696817659, -85053911712, -1995808859, -95057144862, 56361413043, 139041066877, 136900518913, -51009645842, -116280594296, 82355194233, -6587688363, 59147931002, -155523676570, 53976549092, -13237087158, 62248998788, -36986050930, -70790221726, -86093635240, 29208810145, 66473415069, -41277970723, 4605745008, 10206831561, -3220442533, 2679655882, -3964744028, 2365482493, 1950144657, 5034312377, -1330591342, -3012219040, 1031289813, -330182750, 3332007012, -306718984, 411438563, -245588447, -162490859, -515416116, 129832559, 293541651, -82111765, 34856733, 4663344252, -555416752, 342711109, -2713091090, 181018210, 431907351, 1003804827, -1720380527, -89268795, 3379218095, -250915296, -110931616, -516406791, 121149437, 273385169, -49520627, 36373347, 3231867292, 50552456, 280733331, -64194965, -144711280, 20806781, -20048377, 4315994449, 437726092, -431075242, -992921188, 1244879179, 22131300, 3445633610, -158058743, -358635070, 164230225, -33270030, 3202354293, 182345570, -182067404, 2675900, 3362370080, -390043792, 5334524, 3403940818, 13160966, 3163782458, 136990012057, 29017458762, -161087782261, 258166916419, 114038992179, -134767787831, 94696431414, -157983932632, -17337074324, 318034986062, 87547287576, 137953931755, -35005622622, 47292483330, 38390929618, 136211264536, 121519283719, 16691692660, 30602787665, 376318996497, -12458455052, 47968929871, 160537202912, 183666936340, -28916943938, 76568235894, 14035792130, 13195655239, 6796121704, 92723139, 3849206159, 28587410968, 710475251, 3958635932, 9224624790, 13510196791, -3750672588, 6397278019, 597988400, 8906819365, 2490313034, -1652871675, 11359058065, -3176571168, 916071236, 9866978690, 6291389718, 1753714303, 1329632426, 1215102171, 3342119667, -386995811, 482387143, -479202964, -26509546, 1036359458, 359080834, 397407926, -64241616, 148878586, 3467446972, 1082474125, 502600049, 240244693, -503653554, 384587043, -588193824, 408996042, -111766577, 7024454309, -197412716, 711655187, 2410786628, 2736756701, -419131010, 1135381431, 212280747, 3421308199, 83657227, -923673492, -172347676, -458544420, 156978191, -143163729, 3191093784, -20030284, 132704693, -106371597, 95651704, -12696276, 4009140576, 581599521, 540746681, -55557330, 213591259, 3411634131, -72296728, 198646386, 37553257, 3319129842, -166229552, 74372794, 3229944000, -20383913, 3173936872]
def vp11 : List Int := [88076005997, 18080731754, -20834538746, 22346919926, -38965039497, -139285953319, 6910628629, -41285376078, 133899291285, -289381414717, -228534019272, -320002649312, 186887794170, 541725862157, 90797934329, -277891659425, 1167033525200, -1039716869023, -144047390831, 524702291081, 722077928348, 100954122882, -161065088870, 635735565873, -1610511332917, -1342286789127, 169413130214, -1571663745076, 557675787473, 1556563195361, 1456421585013, -1310631693183, 363951537147, 578371520867, 890284219680, -484439798738, -1265457355679, -57653348769, -2024812968625, 1341250111930, -690780466878, 797376034964, 356076161025, 1345829787190, 849525340939, -1336294372852, -1411665764452, 1177887769181, 370778115072, 243089403684, -490641895048, 133300345022, 311515240986, -958060721471, -979825769358, -11106833832, 123365502028, -15961468555, 1953498485354, 37629701995, 606816967354, 1031290470381, 159883341857, -2088411194385, -725584482761, 324964716980, -885327622609, -405450205223, -2925615273626, -414592693256, 3744243621629, 2199987401324, 1073271980976, -837772944997, -735498362679, -632282119732, -1227981216003, -2381820578030, -1012654391773, 4375006260826, 1611604874565, 9453971117, -1065854237263, -695860309137, 1365066206711, -436091143967, 1223094478425, 451037458661, 1550613545858, -32936632149, -1881943019597, -2082635432300, -77169411018, 82704267435, -247026945916, 100257888251, 1845917016046, 1659276152019, 374044760062, -2404730635244, -1158565298452, 909217982, 1500989940850, 463130557627, -1010908149344, 342320166081, -706707113828, -630410553000, 24312005497, 484669425292, 32144540461, -21414808003, -515212663173, -151541374106, 248632726117, -143216280792, 54749119751, -4370873426, -10503731080, 15249597201, -744753651]
def pg11 := mzip idxFull vp11
theorem ck11 : measure4 false
    (msub pg11 (mmgram ksFull 105 gl1 gg11)) < 10000000000000000000 := by
  decide +kernel
def gg12 : List Int := [11159992189, 138959539322, -89851462485, 398563952258, -84573891695, -26023266666, 155174452853, -57874792125, 328485824966, 283320780089, 142827936735, -55420665167, 188568276271, 82369918870, 41179791409, -26469898226, 117415397218, -24915142534, -7666362135, 45713793812, -17049685787, 96770671430, 83465204948, 42076555441, -16326719608, 55551494179, 24265864945, 3762487579, -4900107469, 1039786623, 319937622, -1907761360, 711530270, -4038521034, -3483255548, -1755983077, 681363484, -2318322712, -1012681201, 8232298531, -1489101368, -458162961, 2732152363, -1018991540, 5783632859, 4988453739, 2514798729, -975781340, 3320100482, 1450267704, 3222398577, 36640956, -218537716, 81517908, -462644026, -399028748, -201150834, 78056820, -265580931, -116010395, 3167834561, -65897053, 24554195, -139476235, -120278828, -60642833, 23535606, -80074732, -34983801, 3352647998, -137992243, 782985983, 675318272, 340445083, -132089305, 449492137, 196363579, 3186525680, -273360271, -235774646, -118819547, 46122459, -156943178, -68584113, 3856071763, 1089087316, 548998840, -213058234, 724897541, 316651608, 3526499723, 348237144, -135132221, 459758384, 200814170, 3240106329, -59590761, 202778412, 88555273, 3173560195, -76585691, -33450772, 3289551034, 109026912, 3185145011, 9974360579, -24373942985, 15457367317, 17235773851, 479083194, 26303373097, 5078722942, 21160602821, -37778137850, -1233369847, 33158956385, 22834787419, -4326922230, -40296052338, 8740006808, -4817098766, -5371316577, -149298960, -8197126026, -1582712730, -6594450190, 11773094906, 384368585, -10333577274, -7116181020, 1348433607, 12557772845, 3673601243, 1060901313, 29496557, 1619081956, 312636407, 1302517315, -2325404330, -75941073, 2041079016, 1405589306, -266304903, -2480458859, 3636028471, 24598742, 1351596510, 260938084, 1087365813, -1941207412, -63301557, 1703881335, 1173330814, -222403139, -2070466402, 3162581126, 32668128, 6329190, 26286264, -46944802, -1542110, 41202659, 28377541, -5383975, -50048397, 3958794592, 276640485, 1152602479, -2057784848, -67208445, 1806169606, 1243827050, -235638638, -2195042818, 3183579371, 176553051, -315288183, -10317160, 276766195, 190596401, -36072171, -336355130, 3508797110, -1175925688, -38402436, 1032144402, 710783052, -134666711, -1254326481, 3997951925, 48883036, -1313657889, -904653153, 171445642, 1596364478, 3162955450, -33928851, -23395905, 4320741, 41433386, 3589328222, 553120081, -104731126, -976223190, 3325857312, -60444435, -563139318, 3167956575, 100458702, 3603120349, 22012300875, -26372895621, -23247285712, 184425777057, -42228543763, 69221005265, -8961436059, -79187314006, 30865518086, 129569828103, -9182761653, -43941074851, 68714397542, -350034355, 42748262938, -26450658360, 66725139158, -9679585176, -30663924176, 36410403544, -30360593185, 93736914124, 94278318204, -65872986629, -44100718866, 81946473140, 33895166801, 50674872348, -203385263769, 63446731294, -35756696199, 115518268510, -106166343230, -118288970984, -190409057202, 122665415102, 77340219968, -18701697782, 33411607125, 17137628080, -1841139488, 1897371621, 4387646812, -8290491441, 773376095, 8044957616, 18864884916, -1971232788, -107093806, -994007946, 7034759002, -7539628077, 13812361731, -6468250238, -14156173692, -15417766874, 65266914243, 8682006363, -22406258013, -5122603856, 7209793830, 3554769735, -14547117782, 4198558243, 6803732477, -31266097865, -3713212492, 21405990544, 7749260936, 14413437414, -20820633634, -471310873, 714618214, 440258616, -255353946, 13584495553, 7123107857, 7554287796, -3730678129, -4216417563, 16767560898, 2367798807, -11078904187, -4185893565, 8723416050, 6542330720, -22213720286, -3761759802, 10690826841, 3815306994, 4345692666, -5405405726, -1034901673, 2743342751, 806368440, 11500545802, 865547677, -4388780567, -1480653591, 3262965083, -249614632, -80056422, 3852950961, 567543803, 3310027000]
def vp12 : List Int := [20476036808, -96525103557, 329767433032, -102243939832, -20571121572, -45682265329, -402910032516, 113276513478, 291125257847, -225389022762, -1022297510158, 331698126325, 1151959260008, 89460682326, -75436486761, 2053062157079, -489946452457, -126766055011, -54524219430, 513823057092, 204292324071, -384977282704, -291030242371, 726028405107, -2651872508582, 806245318699, -531346469683, 1470370653591, 681161077694, 4758293999935, -1250058230570, -968256210367, 226901952114, -7729277595, 1150699902575, -824120189690, -1909799325132, -628738036451, 1502603096570, 2309205285847, 185177222647, -1590700022368, 502434112174, 35247118904, -842633458643, -1772263701168, 1666784732080, -41155197423, 185087678128, -496175454092, 828086875422, -193089227310, 393142206685, -2571459146101, 630012662226, 161563424265, 922334061520, 1117784110050, 265153568153, -288180804671, 5741445794783, -1768193490907, -517968033341, -1079638166708, 743957484917, 921492060690, -1945663853915, -83903623776, -52037388967, 868558571983, 8962377191847, -804823096060, -1176843650331, -2267215536868, 62517113436, 2370162348778, -2547753627607, 2583497497842, 1052179110564, 1040050681760, -2296951489529, 491007816588, 419882415223, 585581698585, -1497283167766, 386010686594, 4618225854530, -1358961002142, 208575123978, -456547645397, -1619816548912, 3817684448, 232688545214, 3269065187608, -73734474492, -519177369344, 1320554245961, -1424521184722, -702049087490, 2093045974344, 1414001321891, -188424615194, -489041779251, -265490486210, 1017113800710, -415881887382, 914014445913, -212220701550, 340172259797, 23290486595, -94187028291, 161925660016, 1125970685363, 87056936386, -259227208373, 75092339889, 130083090370, -89217455670, 33127259963, -1984951068, -8542862757]
def pg12 := mzip idxFull vp12
theorem ck12 : measure4 false
    (msub pg12 (mmgram ksFull 105 gl2 gg12)) < 10000000000000000000 := by
  decide +kernel
theorem testP1 {T : Mat} (ht : FrameOK boxT T) {x : Pt} (hx : Feasible (mv T x))
    (hr : rad x ≤ 100) (hn : x ≠ 0) {p : MP} {f : Pt → ℝ} (hf : Cov p f)
    (test : TestNear (msub (msub p (mFloor false)) (madd pg10 (madd pg11 pg12))) false) :
    0 < f x := by
  obtain ⟨ta,tb,tc⟩ := gl_nn ht hx
  obtain ⟨_,ha⟩ := mzip_has idxFull vp10
  obtain ⟨_,hb⟩ := mzip_has idxFull vp11
  obtain ⟨_,hc⟩ := mzip_has idxFull vp12
  exact cert_pos hr hn false hf ha hb hc
    (gram_est _ _ _ _ ta ha _ hr ck10)
    (gram_est _ _ _ _ tb hb _ hr ck11)
    (gram_est _ _ _ _ tc hc _ hr ck12) test
def gg20 : List Int := [2236083430, -12144, 65120, -836, 16777, 113933, 64453, -47606, -30048, -63313, 27368, 27346, -30863, 16560, 2236071995, -36187, 13160, -11075, -55539, -23302, 5857, 18577, 35862, 1807, -14487, 27301, -12194, 2236177494, -151522, 81111, 277974, 143256, -49202, -126383, -229291, 19056, 73279, -156948, 58979, 2236232629, -93389, -38147, -46887, -37321, 131693, 174035, 48908, -48819, 176239, -43771, 2236087518, 80254, 50395, -7612, -54333, -87011, -1029, 29192, -73738, 19865, 2236303309, 232699, -112432, -129703, -270907, 55619, 112081, -178958, 74916, 2236158561, -139508, -77649, -128810, 57817, 92739, -108467, 39288, 2236177052, 22653, 33072, -91220, -51668, -5291, -9643, 2236110534, 138915, -7274, -45502, 97145, -37692, 2236200588, -39912, -55798, 138482, -52984, 2236124442, -4024, 74189, -24355, 2236111546, -133654, 38049, 2236254913, -91139, 2236116952, 48003344316, -8105210733, 47218153272, 166732284047, 848757681, 213337441866, 72556758757, 26331396221, 29793945576, -45808063810, 60298889055, -23496051302, -99354866060, 42201176684, 34853931615, -137858394472, 105936940781, -84243282717, -160132965396, 8513829891, 17385952325, 55684310982, 142519245233, 137791851364, 89724442172, 52444223741, -21737109031, 15731462184, -10950178065, 8012806459, 4226788574, -6076287685, -34529685037, -10944178618, -26040326144, -4311255894, -32826401852, 23823478298, 78463552511, 13942947150, -1937455028, 11158393598, 5472625420, 6162892588, 3913026917, 2001041134, 6005220080, 3637046614, -8656403312, -7298768472, 3823006246, 9150734648, 3043218221, 17784288626, 2404239706, 4585770654, -6520910214, 11868727056, -16861108133, -41175344720, 18437600145, 7058109970, 41721888050, 6529898948, 13380900987, -12890885195, 29358410804, -38118580603, -96538478360, 3646327790, 6512487344, 1264005068, 3134189112, -1347300867, 5213118823, -5263522025, -15305874511, 13777906540, 2181850260, 6254069870, -3643254456, 10514886160, -10209838878, -31485609943, 3310224540, 543078922, 430422899, 541639340, -308503887, -903524304, 3833999430, 341302134, 1296529075, -501717585, -2660683357, 3932772951, -357363150, 754518632, 2517845456, 3870711174, -1026425627, -3514353392, 3861957882, 2623431735, 5781273560, 35138022205, 51550244692, -38522336822, -98855714788, -17482012539, -48481981541, 101703995918, -148968107114, 41534281403, 69924674234, -13596347606, -25854063341, 104053821453, 2180839658, 18418992225, -96568688042, 82512553971, -48674634046, -21809415672, -20260366399, 133062859350, 55214239780, 49361582245, -15075435167, 47843017237, 22521518123, -41072583369, 28233487248, -33629685771, 14197918739, 3327184242, 14011841800, -53447881832, -14491628678, -10512893382, 3787905255, -17160755113, 577458488, 13241761996, 8899826468, -774896564, 1714968017, -5789700833, 12001653744, -210315201, -1841774132, 172634961, 2931440991, -4478495770, -1507856684, 3460712509, 479336972, -372654104, -461642670, -769318527, -869846234, 222311176, -322328966, -797536602, 387935585, 3483572964, -876179320, 819252402, -659576371, -920526204, 205745837, 42282118, -1147224380, 164498369, 4000740660, -2326786398, 519621598, 923595971, -170880818, -424505290, 1432027511, 83243788, 4961594236, 277755100, -50027847, -55612580, 804467915, -679302480, -508360540, 3528752369, 817047311, -202404984, 229964710, 803814652, -317287717, 3583311028, -191516502, 155631509, 834405863, -264664499, 3183131499, -44455608, -168015694, 63493532, 3251006959, 19494989, -139433278, 3568691691, -144922429, 3225162348]
def vp20 : List Int := [35440017391, 28124250103, 85087224321, 110531497521, 28445927879, 92018584471, 390157470901, 269045104280, 42821780104, -165918816699, 562127856883, 485034932824, 37208932478, 62526300322, -48234753426, -34417653522, 239665518531, -99961415541, 18260613769, 497855197090, 525149207595, -44091466883, -179043080412, 688157176516, 325606113103, -236768233602, 78755426037, -1147746576185, -539412523407, 380311881329, 351248004414, -227379700276, 330935820636, 315540717757, -115858663294, -10286051086, -766418798352, -911346004420, -459690266221, 757812045458, 429715069462, -227125600243, -393492274392, -502137445139, -51952138350, 554477914278, 669201886835, -103405561330, 208110328815, 126644022147, -166451523621, -25583934018, 90602258730, -240548319298, -498833097987, -145333956010, -24706391515, 489626973666, 598922052520, 182278893856, 462364922686, 325971421917, -289224811258, 188817739107, 3895093736, 79851104003, -240264558506, -579685320825, -719331114885, -640645840204, 119726887481, 1020352577, 179980037066, 52233267076, 878802207968, -179617207471, -32296526077, 72035580534, 380377024221, 558408076154, -79105226001, -354907448759, 73399917991, 202813133661, -18293269629, -31594906970, 571325394621, 1329090147593, 1411797245380, 684877292208, 72942926180, -384280824712, -600610779948, 178316590164, 138337900579, 72720659570, -302720324210, -510980280944, -410964829370, -170936195275, 33029380756, 98571569393, 47206077007, 181458432895, -47863499706, 23104628082, 70660003153, -68503064632, -114746139389, 184333703969, 299145826340, -45105477929, -79295545614, -87427542767, -6032884204, 15298418545, 190747195354, 176383604774, -32069479619, -71496501587, 7508396449]
def pg20 := mzip idxFull vp20
theorem ck20 : measure4 false
    (msub pg20 (mmgram ksFull 105 gl0 gg20)) < 10000000000000000000 := by
  decide +kernel
def gg21 : List Int := [3162279124, 442, 1657, 4788, -439, 6825, 6182, -13946, 2315, 556, 948, -1283, -8065, 285, 3162279559, -5205, -116, 7, -6404, 8627, -23838, 7116, 11740, -4651, -8693, -10602, 3539, 3162287994, -20213, 6242, 14942, -5766, 36417, -18851, -26649, 11057, 12477, 26396, -5644, 3162313614, -15632, 19991, 237, -35156, 29262, 20020, -7524, -4983, -62378, -1133, 3162280234, -320, 2977, 6761, -6523, -5590, 1596, 218, 9914, 40, 3162297312, -972, 19039, -4070, -21519, 6017, 11957, -16005, -7142, 3162298659, -87179, 16041, 27192, -9694, -21223, -37519, 11750, 3162406400, -60310, -89219, 30003, 58166, 118951, -31994, 3162291398, 33816, -17600, -19914, -52989, 7828, 3162305159, -28275, -30345, -57537, 16378, 3162292513, 15252, 44479, -13032, 3162292380, 26951, -8813, 3162366720, -22936, 3162285533, 86970239397, 34115251780, 59088359926, -78883422457, 4414365, 150058579537, 157609007801, -206765707962, 8604088637, -50001290390, 35893237075, 58835692527, 21984634641, -19310730960, 59471953241, -206250623282, 171076498965, -84593076566, -99276122033, -56360380254, -1308303923, 156775811106, 108471343968, -29744163409, -103027315610, 95497535696, -31850267890, 13132106106, -10796396338, 4639435396, 8134443738, 5916173301, -3634616933, -8443849894, -6845189452, 2274659448, 6704970708, -4843296396, 1400626525, 4248869970, -558175754, -2113075826, -1903374197, 2000599661, 950772635, 1201510474, -545021970, -1251444238, 416377078, -22515538, 3404518425, -515227781, -805788746, 1472727827, -926974477, -244759670, -90108296, 152057533, -683329844, 312811027, 4887417916, 3159623616, -4420489234, 757775348, -670747926, 657654738, 879368620, 819092417, -529058656, 4192499358, -2665711959, 724607409, -218577951, 345367827, 353544489, 656878209, -373161658, 4493120046, -949766550, -45627592, -229970730, -80543510, -761631349, 384841185, 3666169370, 495363807, -74800554, -439276455, 617738959, -239008227, 3314811489, -88062303, -286352834, 243540978, -77765076, 3183093757, 88785126, -18115095, -4004419, 3291867858, -189153364, 55792459, 3322472705, -128054341, 3188669108, 83827715868, 46339198034, -132259907118, 149739398176, 71907747376, 6873089704, -150014758839, -20155979469, 50132300429, 176720566811, 180300598666, 751165445, 82374531984, -54769707778, 72908228213, -133626878552, -148217547522, 134782276979, -220621570719, -59249210392, 117757486779, 17811852752, 207023584899, 48550268459, 28893639326, -141394161355, 7012271921, 6843088450, 3055706033, -4823840022, 6671604480, 3284308813, -3398927628, -1036834526, -8060747518, -3255151762, -889972970, 3509412416, 324122755, 11271515814, -2462657626, 8210262367, -2889634887, -4935384488, 1037591486, -1559318109, 4292599830, -1019863611, 7877570970, -2091018740, 3896402696, -1685911659, -1051245316, 834912633, 335855646, 2303875524, 1087558559, 227308625, -773212998, -161401833, 4235966030, 255959801, -1027756884, -68760563, -1460940772, -116144354, -242883491, 1328944837, -148559726, 3779899152, 33130275, -377166913, -1466350743, -1341777919, -32783186, -457888661, 386952577, 3373221245, -15107734, 411532339, -104287062, 92006827, -574733109, 101800020, 3214337674, 395883268, 367928914, 7869332, 131959947, -106966820, 4040846167, 1043238517, 102167678, -81008875, -242724464, 3606887175, -14860701, 485787832, -267365341, 3170900202, -104281325, 17030426, 3538563693, -187175014, 3198945756]
def vp21 : List Int := [104673285285, 83503386311, 97362538121, -66071656688, 91330307474, 123320326155, -74662108963, 357092223042, 77837352330, -221297658237, 98269304533, -664202207980, 120494726420, -166038525218, -369731845451, -156161003553, 848640857645, -534459956830, 11473492269, 577863591325, 1058950568672, 399468285613, -335711226685, 613224182840, -216044817971, -464892539626, 54601558266, -2882747237714, -604227554236, 1719590307346, 1144969131276, -591664481389, 607878870375, 1008008498300, 928816777703, 223334883017, -2157273847062, -1013378070794, 61306657763, 1207373423942, -1303278722819, 583121432937, 762309094754, 1197796339568, 615042114271, -1794657167518, -1142911375904, 682690565074, 371548960684, 276126380961, -418943367648, 70847979219, -33838223500, -1092087884504, -396670256999, -232129750345, 117812719178, 245224841826, -683672790811, -643659095771, 286744350211, 1795149037199, 1402280619101, -1287875440029, -222956300459, -32951355738, -801566970455, -1714325467310, -2286138058445, -633982262843, 2379334141051, 2456982533911, 1050696327710, -240075214665, -310942419851, -739203417416, -1590452946483, -2006510734173, -1147999256457, 2667414698858, 1160198294904, -192667761536, -1033716389618, -534056988583, 712406891510, -227287592760, 539689070853, 298065622130, 1682477850206, 429358984749, -967163040883, -591190000639, -675251861479, 33996351506, -63098785653, 254857480477, 1713723004470, 343434739171, 988570042959, -1661598598463, -105130423478, 37233811704, 1343372592584, 128748248115, -607326604136, 277713215195, -473694944425, -133039124312, -374884433845, 285782090888, 70940345852, 62668157710, -550525252244, 148771985881, 195207001242, -181220987923, 97026852027, -76427824475, -35395812569, 75172356370, -12500505478]
def pg21 := mzip idxFull vp21
theorem ck21 : measure4 false
    (msub pg21 (mmgram ksFull 105 gl1 gg21)) < 10000000000000000000 := by
  decide +kernel
def gg22 : List Int := [20631424931, 27773459118, -254995175466, 534469896164, -140186614730, -23202685193, 86308694993, -180057034382, 207839360864, 365887540263, 120303361399, 63523611411, 194895003780, -52830064, 5344093400, -31884975736, 66830171197, -17529034784, -2901880259, 10791746193, -22514182535, 25988425477, 45750967296, 15042651262, 7942861550, 24369883408, -6890649, 23617508632, -48614466120, 12751176155, 2110771152, -7850339532, 16377589463, -18904794559, -33280673649, -10942532241, -5777932363, -17727405226, 4941351, 7290687906, -1552363272, -255842874, 956364669, -1994348689, 2301440750, 4051424598, 1332486426, 703727698, 2158064560, -65015, 3249395355, 28627438, -105721150, 220703287, -254865041, -448685605, -147466366, -77836118, -239009061, 142756, 3165653337, -15877068, 34781074, -41405465, -73079116, -23302605, -11983367, -38960450, 1017118, 3194139896, -131282418, 150745867, 265337453, 87632337, 46525565, 141212141, 484276, 3294773194, -299143640, -526607510, -173417569, -91713309, -280445784, -233856, 3324009338, 555618277, 182512968, 96302590, 295960066, -306794, 3597640319, 268629570, 141787569, 435665673, -524926, 3200992866, 40632323, 124335220, 182694, 3172964107, 64391274, 247222, 3259825557, -285062, 3162583057, 15147613157, -2112666598, 19787472562, 4069088773, 4400013299, 31685450068, 33628113108, -52189310790, -15137434901, -32066098086, 51251362572, -7451146745, 88488860267, -20656537551, 7550260598, -24493461554, 31441615820, -11428295395, -29257324865, -2037744592, -53366570728, 13827319517, 12856978499, 38362353796, -19777938087, 38052458146, -18651939854, 11985592770, -13023217429, 4991255274, 13672845697, 2329182832, 20120299036, -6469056530, -6803449920, -13861516850, 7977732293, -12099658213, 6926293421, 7787430874, -1423745040, -379561676, 4997801139, -18278873675, 153399465, -2734111865, 15335962142, -4872968634, 21232541236, -6774904721, 3295075494, 869677912, 373599395, 490635503, -412638652, -562911722, -215854926, 300286459, 160978829, 147408918, 5091031280, 2986701310, -3988781708, -1492070773, -2972777113, 4077709074, -430442851, 7362727967, -1607013630, 4590073712, -5797923159, -616079257, -1902590149, 5183018997, -1269874101, 7924057125, -2204979939, 7303157225, 36417295, 1021847586, -5019826562, 1546142952, -7046935831, 2206599351, 3319314789, 480060305, -159630015, -123267492, -566309561, 31431313, 3532577045, -528419674, -66168682, -1196143203, 180855430, 3967864752, -414167808, 2095116109, -629225129, 3245881772, -320501698, 156187021, 4298090597, -497743709, 3229416787, 65459358426, -18930131442, 107545658785, 42882261997, 18406221562, 203754543923, 132212955592, -156234393744, -51019662887, -125637412086, 120742135950, 28626086191, 48127810464, 17310446497, 19429501386, 15391098193, -147903816543, 35252424478, -83548935666, 83859231902, -159377657006, -46845810573, -33056547401, 95343804102, 8590898212, 45550917116, -15469620465, 139559315417, -332741744655, 104444105460, 16476621015, 77162547596, 75281068670, -138197994669, -183981404773, 43914563123, 42005337885, -72715828254, 40117543106, 22065617732, -4875655963, 13570710483, -8242647704, 15325313717, 5769092807, 3073530841, -8728739440, -1487685049, -712085872, 1284369988, 3504796353, 1923185846, 2674062014, -4427971756, 639623511, 787418558, -4262226328, 5798617249, -26657185258, 4413531080, 7601649232, -665726447, 5758345225, 1196565085, 209154306, -10971111699, 7724864505, -39228816756, 7321892190, 14301088776, -31811701896, 643837506, 1982689159, 5449118928, 8693733518, -30706766770, 3798422043, 8378581810, -487271632, -1064017619, -1279211010, -1535867310, 5455415440, -478044371, 4738620058, 4005840625, -10699288011, 8075236607, -42232284898, 6694410518, 4842265160, -7097059556, 5334606728, -28006839444, 4392956777, 8558981450, -5974193835, 30331282693, -5039870063, 4206544209, -8659941265, 1465205259, 10504474994, -1583164196, 3223902613]
def vp22 : List Int := [169465462351, -34537827208, 616570089384, -213854021825, -84901308291, 959696224611, -269693343470, -213554056582, 35831488850, -596305026324, -1574118831, -345583543541, 104486263415, -522789036013, 8228122750, 1333132707673, -188950483652, -236088875342, 448245066562, 2337969840465, -122564744745, -718067096125, -267091860517, 1267417676943, -2656220112379, -459950185842, -2604099893789, -2621391305936, 1197174729997, 4443668047286, 465666875917, -1047557853103, 1803908113518, 967152763944, -473303485633, -1281738767827, -5008893980113, -1537852729670, 440257045897, 4446452777589, 2110648390682, -1397707301403, -165542169796, -769551966056, -1090484974443, 699989938814, 1377735029268, -213304702524, -223222668126, -356045529786, 452743170876, -54525459859, 413989853800, -5312050270999, 2126372249548, 140422310932, -4057901033, 1610032861099, -385329972051, 349269296707, 6116656942641, -1499603173026, -591140583568, -1739776531568, -197397968920, 696560676220, -5895948033778, 347194169765, 211848284373, 1445336528539, 10186958082930, -1783478064, -627107709303, -3795483676524, -2145814406032, 2060570968214, 80819669045, 2976924769982, 1525442161516, -897141225135, -2584210817154, 1255347009516, 820054291887, 226966554076, -396243860153, 132658689855, 7797250898493, -4562095019132, 2247742126842, -1162237482939, -1961628625977, -1262782368228, -25906423435, 2336321872845, 732935209326, -454610136464, 858468277864, -3356928811409, -1196216750444, 2486808593429, 1906598486408, -542314818847, 70062806484, 11939374780, 114144254671, -353385360322, 262253687115, 576661445510, 309284521173, -27079908990, -412124350943, 19044493061, 426684986309, 56054118869, -183203414214, 133415719974, -40323331956, -73424012000, 60434764226, -18093833852, 4631253331]
def pg22 := mzip idxFull vp22
theorem ck22 : measure4 false
    (msub pg22 (mmgram ksFull 105 gl2 gg22)) < 10000000000000000000 := by
  decide +kernel
theorem testP2 {T : Mat} (ht : FrameOK boxT T) {x : Pt} (hx : Feasible (mv T x))
    (hr : rad x ≤ 100) (hn : x ≠ 0) {p : MP} {f : Pt → ℝ} (hf : Cov p f)
    (test : TestNear (msub (msub p (mFloor false)) (madd pg20 (madd pg21 pg22))) false) :
    0 < f x := by
  obtain ⟨ta,tb,tc⟩ := gl_nn ht hx
  obtain ⟨_,ha⟩ := mzip_has idxFull vp20
  obtain ⟨_,hb⟩ := mzip_has idxFull vp21
  obtain ⟨_,hc⟩ := mzip_has idxFull vp22
  exact cert_pos hr hn false hf ha hb hc
    (gram_est _ _ _ _ ta ha _ hr ck20)
    (gram_est _ _ _ _ tb hb _ hr ck21)
    (gram_est _ _ _ _ tc hc _ hr ck22) test
def ksLast : List K := [⟨0,0,1,0⟩,⟨0,0,0,1⟩,⟨2,0,0,0⟩,⟨1,1,0,0⟩,⟨1,0,1,0⟩,⟨1,0,0,1⟩,⟨0,2,0,0⟩,⟨0,1,1,0⟩,⟨0,1,0,1⟩,⟨0,0,2,0⟩,⟨0,0,1,1⟩,⟨0,0,0,2⟩]
def idxLast : List K := [⟨4,0,0,0⟩,⟨5,0,0,0⟩,⟨3,1,0,0⟩,⟨4,1,0,0⟩,⟨2,2,0,0⟩,⟨3,2,0,0⟩,⟨1,3,0,0⟩,⟨2,3,0,0⟩,⟨0,4,0,0⟩,⟨1,4,0,0⟩,⟨0,5,0,0⟩,⟨2,0,1,0⟩,⟨3,0,1,0⟩,⟨4,0,1,0⟩,⟨1,1,1,0⟩,⟨2,1,1,0⟩,⟨3,1,1,0⟩,⟨0,2,1,0⟩,⟨1,2,1,0⟩,⟨2,2,1,0⟩,⟨0,3,1,0⟩,⟨1,3,1,0⟩,⟨0,4,1,0⟩,⟨0,0,2,0⟩,⟨1,0,2,0⟩,⟨2,0,2,0⟩,⟨3,0,2,0⟩,⟨0,1,2,0⟩,⟨1,1,2,0⟩,⟨2,1,2,0⟩,⟨0,2,2,0⟩,⟨1,2,2,0⟩,⟨0,3,2,0⟩,⟨0,0,3,0⟩,⟨1,0,3,0⟩,⟨2,0,3,0⟩,⟨0,1,3,0⟩,⟨1,1,3,0⟩,⟨0,2,3,0⟩,⟨0,0,4,0⟩,⟨1,0,4,0⟩,⟨0,1,4,0⟩,⟨0,0,5,0⟩,⟨2,0,0,1⟩,⟨3,0,0,1⟩,⟨4,0,0,1⟩,⟨1,1,0,1⟩,⟨2,1,0,1⟩,⟨3,1,0,1⟩,⟨0,2,0,1⟩,⟨1,2,0,1⟩,⟨2,2,0,1⟩,⟨0,3,0,1⟩,⟨1,3,0,1⟩,⟨0,4,0,1⟩,⟨0,0,1,1⟩,⟨1,0,1,1⟩,⟨2,0,1,1⟩,⟨3,0,1,1⟩,⟨0,1,1,1⟩,⟨1,1,1,1⟩,⟨2,1,1,1⟩,⟨0,2,1,1⟩,⟨1,2,1,1⟩,⟨0,3,1,1⟩,⟨0,0,2,1⟩,⟨1,0,2,1⟩,⟨2,0,2,1⟩,⟨0,1,2,1⟩,⟨1,1,2,1⟩,⟨0,2,2,1⟩,⟨0,0,3,1⟩,⟨1,0,3,1⟩,⟨0,1,3,1⟩,⟨0,0,4,1⟩,⟨0,0,0,2⟩,⟨1,0,0,2⟩,⟨2,0,0,2⟩,⟨3,0,0,2⟩,⟨0,1,0,2⟩,⟨1,1,0,2⟩,⟨2,1,0,2⟩,⟨0,2,0,2⟩,⟨1,2,0,2⟩,⟨0,3,0,2⟩,⟨0,0,1,2⟩,⟨1,0,1,2⟩,⟨2,0,1,2⟩,⟨0,1,1,2⟩,⟨1,1,1,2⟩,⟨0,2,1,2⟩,⟨0,0,2,2⟩,⟨1,0,2,2⟩,⟨0,1,2,2⟩,⟨0,0,3,2⟩,⟨0,0,0,3⟩,⟨1,0,0,3⟩,⟨2,0,0,3⟩,⟨0,1,0,3⟩,⟨1,1,0,3⟩,⟨0,2,0,3⟩,⟨0,0,1,3⟩,⟨1,0,1,3⟩,⟨0,1,1,3⟩,⟨0,0,2,3⟩,⟨0,0,0,4⟩,⟨1,0,0,4⟩,⟨0,1,0,4⟩,⟨0,0,1,4⟩,⟨0,0,0,5⟩]
def gg30 : List Int := [2236069622, -7226, 1860, 723, 1513, -465, -1785, -2437, 50, -990, -363, 709, 2236078651, -5203, 1190, -3810, 2849, 4755, 5120, -622, 1809, 786, -1827, 2236068635, -178, 996, -735, -1184, -1354, 225, -599, 12, 339, 2236068827, 83, 1014, -21, -840, -208, -227, -305, 25, 2236068584, -917, -903, -1171, 268, -927, 591, 119, 2236069015, 460, 116, -358, 978, -1627, 33, 2236068562, 1496, -283, 353, 230, -334, 2236069293, -766, 630, -144, 62, 2236068651, -202, 1452, -1313, 2236069081, -2690, 442, 2236071333, -2874, 2236069335, 330395045304, -241388546884, 97432206188, 281344322983, -15277133952, 113456177619, -91513531486, -235081966998, -77686935849, -123875325482, -49496834600, 49021570362, 217125409122, -65867090186, 134715866694, -109557733178, 273955856919, 27441728252, -49998940212, -23473759678, 53238094771, -162045185471, 74752856468, 23584235306, -39329627377, 18827510659, -206406424689, 4583357595, 38626012349, 34004223459, -53721937064, 256016274179, -10267427072, 7672218570, -2686405419, 22747940934, -775685554, -5454312844, -3930845888, 4930790830, -26474125013, 1798066890, 3491517235, -4414429189, -11629731, 774387059, 656069422, -1135368361, 5021271096, -373052237, 17625743538, -354108865, -2364729798, -2788427836, 5217270918, -23238777134, 86007646, 3225282334, 214959850, 91397914, 107320260, 200132076, 27821672, 3483082666, 184780092, 312843987, 14678660, -207021587, 3223109131, -86066508, 732810334, 25218766, 3465716365, -1693066085, -187818677, 5582500184, 354639299, 3264321547, 241451319754, -248711230478, 114680344661, 124621189969, 73415207482, -155539742127, -91065400639, -151841966939, 56172027113, -94085268894, 109235185052, 9413940555, 9813781431, 15060328161, -6122726433, 60595510974, -115739860210, -4982337524, -9437605385, 37993753137, -36165523681, 50178087309, -2487631146, 9666481754, -1636046161, 30486519088, -58397993841, -3436831286, -6284139006, 19226159593, -18745315865, 25775263217, -1115617164, 3482434117, -2891900899, 5486686849, 32565718, 111537633, -1788767718, 1604666663, -2277823145, 148717241, 11058889584, -19427679591, -1012124646, -1874138429, 6388150995, -6165392802, 8509821358, -390982677, 6604932436, 277992136, 512170832, -1674751703, 1622490171, -2236276553, 100523133, 3238322101, 249279177, -51435906, 118624002, -128046259, -19086220, 3358199337, -85950028, 187577678, -204781930, -28461490, 3290260925, -243457750, 335403731, -14970028, 3287725674, -324745255, 4461032, 3365240163, -10082338, 3164189796]
def vp30 : List Int := [278645603355, 324477547464, 635893453935, 463042559238, 721615154797, 135365237276, -670972524211, -637604776139, 175060438830, 655959722843, -166838809272, 1197616774999, 1702193563024, 381865984674, 2460894422539, 609822435628, -1410541635096, -1044469571069, -4436225402816, -2150810054296, 1564058307623, 1887847187470, -556690231882, 1674646257797, 2126722414098, 17583963002, -354683559686, -3452734995423, -4450662891019, -481446985634, 2765076515369, 2662758424521, -854418222790, -1435089653332, -1553708594140, -335489200408, 1957779359882, 1206506664289, -731664430006, 432189106111, 314537839535, -270499765885, -34093876567, -1323898569016, -2157237657262, -718841459973, -1394356724498, 739949965470, 2062129829769, 1012974142908, 2238663320629, 404820995684, -879140022968, -976939794161, 251310880305, -2796104694726, -3961838175857, -1456343537093, -646271395633, 3831452354548, 3387529086458, -969216781716, -2211161305138, -1743580568510, 806439359783, 1847904881958, 2792129267509, 1621524455810, -1808515115395, -438829987784, 849226728674, -583450373623, -759873418326, 197097873602, 65931784114, 1673704603728, 3277541943708, 3144126868533, 1713831619085, -1238027097343, -2089331350766, -1291428797756, 801373887779, 793354092648, -114415751437, -1284189923446, -3962133853049, -3255057698703, 1387103104402, 1462035694458, -455967997608, 1358375367047, 1994270384908, -440483327318, -380835969336, 308036165614, 892891050992, 720384109548, -135482052254, -179046256529, -1859901111, -588394806082, -728183336819, 72506933686, 183244493992, 61215579455, 70937948715, 1870420777, -19085770059, 184367878]
def pg30 := mzip idxLast vp30
theorem ck30 : measure4 true
    (msub pg30 (mmgram ksLast 78 gl0 gg30)) < 10000000000000000000 := by
  decide +kernel
def gg31 : List Int := [295343570065, -376466445904, 105394447577, 171739684862, 105045069513, -21147211829, -127166286656, -173385629116, 8604651478, 54192368694, -5361679959, 21544917207, 28877801218, -7444152727, 9511220398, -4049832299, 6646525486, 10409420715, 22819809355, -26188087539, 4344960887, -31356361753, 20620921246, 3267811262, -186682500, 125216743, -166684717, -285189793, -598151528, 637580746, -91508294, 759388256, -494772827, 4625663373, 291866101, 659335925, 324804101, 1505239863, -3160199679, 942925749, -3901765162, 2701535853, 3226409473, -29920879, -157844434, -221658414, 29717152, 60706358, 17096180, 10021014, 3254352889, 200522307, 533503042, -781888119, 179287969, -950153905, 640906986, 3327955985, 671190734, -703179527, 97068432, -836433810, 543715752, 3849714224, -1624133005, 324157976, -1960062267, 1306716452, 4179054299, -479722615, 2190316272, -1499826901, 3225816286, -444892036, 314210576, 4029502106, -1060966207, 3437222245, 177956488838, -158549875701, 75338350945, 94909573392, 21552865289, -82278191743, -57552473689, -73577669029, 22546472047, -10316618849, 49104038713, 4059179768, 4235609357, -890790839, -1122197685, -254838420, 972846454, 680493097, 869973220, -266586928, 121982661, -580600332, -47994942, 3316524263, 379595261, 86202316, -329076485, -230183890, -294277511, 90176117, -41262231, 196394399, 16234759, 3382586337, 96800191, -369536225, -258485674, -330459566, 101262643, -46334768, 220540732, 18231268, 3172537874, -78202497, -54698960, -69930133, 21430579, -9807271, 46671432, 3857245, 3307715032, 198985798, 254392892, -77956265, 35672043, -169778396, -14033772, 3228126050, 166649970, -51066810, 23366746, -111218428, -9193740, 3264964099, -61943440, 28343928, -134906292, -11151556, 3171457288, -8389267, 39924910, 3299481, 3164191430, -18205618, -1504215, 3205282583, 7061278, 3162565876, 529379474072, -864194124364, 199485367317, 331075570613, 326239163927, 26652412428, -297308185870, -558486200883, 54156428187, 46689143425, -63475917858, 51697350040, 1017040140615, -359914336107, 673163034750, 158836951982, -208872568829, 123299115341, -134477287843, 41772463587, 89584240611, 83965127540, -84703231737, 3414075014, -1689886187, -674533967, 380535810, 88348795, 884850985, -142225098, -227813153, -94324520, 108866849, 6374054790, 2315175374, -874969470, -824147574, -3304119038, 458216154, 651994519, 100518133, -160139567, 3466930882, -150220459, -291869793, -874693821, 110438446, 142975330, -10917334, -5657415, 3209470655, -3494243, 166240333, -29683670, -50875072, -27957371, 30470335, 3270725966, 429907375, -43982294, -42194979, 40938783, -32038899, 3694370252, -120816523, -150868258, 25701170, -6702863, 3169211195, 19103264, 1548924, -3444319, 3176619061, 8144447, -10371100, 3169876815, -14430478, 3169257364]
def vp31 : List Int := [865917893755, -980140274587, -947773525223, 1781192155446, 1493448364273, -2989266866621, -671182738491, 180493382304, 622756985082, 303916998952, -335350746631, 1760365959779, -882050156793, 155866222783, 2795595345438, -2508100154576, -3188769836996, -2252135104117, -4379742814507, 5177552809192, 3419099657804, 96418335941, -789252833671, 2342903594148, 469291737134, -1484643039260, -703834617820, -5816025299087, 1312463793680, 1773683047973, 3572367809399, -2431048043512, -73216152208, 607117234608, 220708519786, -378188805816, -1548776782597, -67376368010, 847671680030, -67444825069, -30327196356, -69598365829, 786046996, -5471045432596, 6879869490971, -1106919512596, 1693287193363, -4005141087757, 1684630573754, 4294662818700, -1613879289748, 308815263697, -2096687483087, -193591273604, 64594166609, -6555575428173, 3473589373194, -1379548443618, 1111251715436, 9584136023135, 613451446175, -1176372591243, -1872929673617, -360007660004, 119823467165, -1009144161090, -97966880972, 120125823092, 1450882276074, -61762085749, 40655000085, 514367287413, -122580184822, 109624913312, 17500499200, 9011530878516, -12260060247968, 3842609124737, -567750344648, -3036825737734, -815417316450, 370431462999, -147752935806, 113935843053, 91909552210, 4768452175842, -2921850471404, 319170263778, -444187925712, -117027795273, 60070947439, 412850584529, -160480450505, -67935950740, -2351156310, -1500988264969, 1473157635186, -294825122310, 327241198336, 58742700564, 8814710158, -409322140514, 279542268083, 7078513779, -52476427789, 63717533904, -53959264248, -16671178679, 10745256588, -492891233]
def pg31 := mzip idxLast vp31
theorem ck31 : measure4 true
    (msub pg31 (mmgram ksLast 78 gl1 gg31)) < 10000000000000000000 := by
  decide +kernel
def gg32 : List Int := [67653223002, -199607406577, 54721880228, -24199180477, 57257466799, -76176326934, -33418049783, -19787441470, -3436390568, -103978142595, 160833152176, -80348554874, 26724179197, -9839619545, 23290317248, -22354165621, 55110893350, -4941580258, -23911051559, -1136488609, 83744095129, -153203131021, 31297996965, 3515147700, -3070583649, 2467702281, -6999303631, 1194658943, 3781232856, 214885992, -10801747548, 20174959203, -3452450480, 8135925144, -5218726432, 15559336863, -3063303942, -8940711673, -528396742, 24131362413, -45364368634, 7299156205, 3894586461, -3756137818, 637075476, 2023884446, 114815839, -5795520093, 10821680955, -1856454320, 6250827544, -941769684, -2706817333, -161194171, 7221043506, -13593441061, 2157853720, 3284697377, 460451419, 34234671, -755261241, 1527093907, -76982921, 3625271203, 58861795, -1809888220, 3518982849, -382846907, 3164142511, -90262700, 180300488, -12316445, 4911481834, -5375921811, 911524083, 5539417315, -570015842, 3271741577, 27505297811, -39422348286, 8601854243, 18822434498, -770790952, -686541523, -14269436271, -25495973974, -4739210053, 13884212850, 16903751905, 5755979399, 5551362518, -818240927, -1790460243, 73320407, 65306687, 1357362587, 2425273012, 450811212, -1320718397, -1607948605, -547530299, 3212726471, 219048789, -8970079, -7989856, -166062710, -296713206, -55153124, 161579421, 196719972, 66985992, 3389976836, -18022742, -16052184, -333645708, -596143139, -110811953, 324638938, 395240932, 134585668, 3162622273, 612574, 12743896, 22770182, 4233015, -12400778, -15096430, -5140852, 3162551206, 11348758, 20277398, 3768751, -11041768, -13444314, -4577706, 3278086033, 406532078, 75566406, -221383100, -269529529, -91778772, 3495117337, 117845095, -345244739, -420328917, -143128112, 3172172123, -57882588, -70469858, -23996602, 3245700444, 200518409, 68279986, 3279048695, 78108076, 3175076900, 29937832817, -63693116281, 15863858384, 11705078826, 15368204943, -300749867, -21943312736, -38903653717, 17368611797, 10216462686, 1038199529, -4638580350, 7480434895, -1538565358, -1129990210, -1495477470, 37749281, 2148101934, 3872309929, -1861335483, -987939988, -334212498, 672428788, 3246002493, 117299677, 164562220, -10772603, -246364968, -493675859, 338391250, 103858172, 218709113, -246457736, 3203804761, 109943346, -3299452, -158713801, -290035026, 147423182, 72246018, 38985202, -63099764, 3240343735, -13899423, -236665723, -501554583, 393911676, 94562243, 309507838, -330078991, 3165950529, 30023763, 106534688, -158113663, -3816688, -195421471, 188472389, 3341231103, 799149914, -733414820, -127553467, -677415501, 694110011, 4049967870, -1812786429, -173201612, -1970616402, 1948600321, 4140867892, 12145230, 2194701476, -2105702108, 3184791482, -81711301, 62230368, 4165742559, -1668171550, 3714990079]
def vp32 : List Int := [38761693129, -3623421811, -11017589700, -7015646362, -41344383210, -3291821598, -12506690956, 12602279559, 31317455107, 3996863701, -5949356710, 106944766622, 64712316598, -9093296127, 6104883915, -106043385138, 9947131486, -97557195969, -103482880444, 42949106144, 101916293662, -22593492, -32974134137, 81860889659, 89629405179, -85122731057, -18846180345, -134272557279, 71706383267, 7891054527, 163003595009, 31460937828, -35637313388, -109440969038, -161533142093, -28652705332, -36282003501, 11214369746, -1550109447, 153805448699, -12975473544, 41076887362, 11238672219, -285262557707, -57105562805, -2331405423, 27761603324, 102539620005, -24794147138, 235390130963, 56652797510, -8318160140, -48990974019, 21113224286, 9913967991, -407189124755, -325777518322, 133905699280, 635733672, 321678395204, -230236933053, -10942791115, -256440910277, -19689134283, 23987100480, 606999823879, 539647913455, 25312597785, 43602121588, 44048781103, 34374041658, -490285261098, 14350385887, -105020277768, -44106765526, 535595482344, 242782071273, -1883498263, 1921607658, -68279903315, 154793217153, 11043572604, 97818540456, 8021582359, -6028987101, -820746786942, -509450962052, -18039412404, -35211101542, -92275331913, -16544311855, 616646067975, -3543956916, 126898445641, 44291658940, 332648155182, 147366420064, 2894190398, 23144531913, 25275030043, 10147316767, -307789673527, -4914363947, -44975796295, -28137837638, 83475724050, 2804905967, 10645015116, -794322258, 71370279]
def pg32 := mzip idxLast vp32
theorem ck32 : measure4 true
    (msub pg32 (mmgram ksLast 78 gl2 gg32)) < 10000000000000000000 := by
  decide +kernel
theorem testP3 {T : Mat} (ht : FrameOK boxT T) {x : Pt} (hx : Feasible (mv T x))
    (hr : rad x ≤ 100) (hn : x ≠ 0) {p : MP} {f : Pt → ℝ} (hf : Cov p f)
    (test : TestNear (msub (msub p (mFloor true)) (madd pg30 (madd pg31 pg32))) true) :
    0 < f x := by
  obtain ⟨ta,tb,tc⟩ := gl_nn ht hx
  obtain ⟨_,ha⟩ := mzip_has idxLast vp30
  obtain ⟨_,hb⟩ := mzip_has idxLast vp31
  obtain ⟨_,hc⟩ := mzip_has idxLast vp32
  exact cert_pos hr hn true hf ha hb hc
    (gram_est _ _ _ _ ta ha _ hr ck30)
    (gram_est _ _ _ _ tb hb _ hr ck31)
    (gram_est _ _ _ _ tc hc _ hr ck32) test
end AGlob

/- Jets -/
namespace AGlob

abbrev MV := Fin 4 → MP
abbrev Field := Pt → Pt

def K.ex (k : K) (i : Fin 4) : Nat := ![k.a,k.b,k.c,k.d] i
def K.down (k : K) (i : Fin 4) : K :=
  ![⟨k.a-1,k.b,k.c,k.d⟩,⟨k.a,k.b-1,k.c,k.d⟩,⟨k.a,k.b,k.c-1,k.d⟩,
    ⟨k.a,k.b,k.c,k.d-1⟩] i
noncomputable def K.grad (k : K) (x : Pt) : Pt :=
  fun i => (k.ex i : ℝ) * (k.down i).atPt x

def pd (i : Fin 4) : MP → MP
  | [] => []
  | t::ts => if t.1.ex i = 0 then pd i ts
    else (t.1.down i,t.2.scale (t.1.ex i)) :: pd i ts
def mpd (p : MP) : MV := fun i => pd i p

inductive Jet : MP → (Pt → ℝ) → Field → Prop
  | nil : Jet [] (fun _ => 0) (fun _ _ => 0)
  | cons {t : Term4} {p : MP} {a : ℝ} {f : Pt → ℝ} {g : Field}
    (ht : t.2.holds a) (hp : Jet p f g) :
    Jet (t::p) (fun x => a * t.1.atPt x + f x)
      (fun x i => a * t.1.grad x i + g x i)

theorem Cov.jet {p : MP} {f : Pt → ℝ} (h : Cov p f) : ∃ g, Jet p f g := by
  induction h with
  | nil => exact ⟨_,Jet.nil⟩
  | @cons t p a f ht _ ih =>
    obtain ⟨_,hg⟩ := ih
    exact ⟨_,Jet.cons (t:=t) ht hg⟩

def VC (v : MV) (f : Field) : Prop := ∀ i, Cov (v i) (fun x => f x i)
theorem Jet.grad_cov {p : MP} {f : Pt → ℝ} {g : Field} (h : Jet p f g) :
    VC (mpd p) g := by
  intro i
  unfold mpd
  induction h with
  | nil => exact Cov.nil
  | @cons t p a f g ht _ ih =>
    rw [pd]
    split
    · rename_i h
      exact ih.swap (fun x => by simp [K.grad,h])
    · exact (Cov.cons (t:=(t.1.down i,t.2.scale (t.1.ex i))) (ht.scale _) ih).swap
        (fun x => by unfold K.grad; ring)

def mdot (a b : MV) := madd (mmul (b 0) (a 0))
  (madd (mmul (b 1) (a 1)) (madd (mmul (b 2) (a 2)) (mmul (b 3) (a 3))))
def mvadd (a b : MV) : MV := fun i => madd (a i) (b i)
def mlc (a : IV) (b : MV) : MP := madd (mscale (a 0) (b 0))
  (madd (mscale (a 1) (b 1)) (madd (mscale (a 2) (b 2)) (mscale (a 3) (b 3))))
def mlv (a : IM) (b : MV) : MV := fun i => mlc (a i) b

theorem VC.add {a b : MV} {f g : Field} (h : VC a f) (j : VC b g) :
    VC (mvadd a b) (fun x i => f x i + g x i) :=
  fun i => (h i).add (j i)
theorem VC.dot {a b : MV} {f g : Field} (h : VC a f) (j : VC b g) :
    Cov (mdot a b) (fun x => lin (f x) (g x)) := by
  exact (((j 0).mul (h 0)).add (((j 1).mul (h 1)).add
    (((j 2).mul (h 2)).add ((j 3).mul (h 3))))).swap (fun x => by unfold lin; ring)
theorem VC.lin {a : IV} {b : MV} {f : Pt} {g : Field} (j : VC b g)
    (h : RowsOK a f) : Cov (mlc a b) (fun x => AGlob.lin f (g x)) :=
  ((j 0).scale (h 0)).add (((j 1).scale (h 1)).add
    (((j 2).scale (h 2)).add ((j 3).scale (h 3))))
theorem VC.mv {a : IM} {b : MV} {f : Mat} {g : Field} (j : VC b g)
    (h : FrameOK a f) : VC (mlv a b) (fun x => AGlob.mv f (g x)) :=
  fun i => j.lin (h i)

noncomputable def midPt (x : Pt) : Pt := ![x 0,x 1,0,0]
def merase (p : MP) : MP := p.filter (fun t => t.1.st != 0)

theorem K.center_zero {k : K} (h : k.st ≠ 0) (x : Pt) : k.atPt (midPt x) = 0 := by
  unfold K.st at h
  by_cases hc : k.c = 0
  · have hd : k.d ≠ 0 := by omega
    simp [K.atPt,midPt,zero_pow hd]
  · simp [K.atPt,midPt,zero_pow hc]
theorem K.center_eq {k : K} (h : k.st = 0) (x : Pt) : k.atPt (midPt x) = k.atPt x := by
  unfold K.st at h
  have hc : k.c = 0 := by omega
  have hd : k.d = 0 := by omega
  simp [K.atPt,midPt,hc,hd]
theorem Cov.erase {p : MP} {f : Pt → ℝ} (h : Cov p f) :
    Cov (merase p) (fun x => f x - f (midPt x)) := by
  induction h with
  | nil => simpa [merase] using Cov.nil
  | @cons t p a f ht _ ih =>
    by_cases h : t.1.st = 0
    · simp [merase,h]
      exact ih.swap (fun x => by rw [K.center_eq h]; ring)
    · simp [merase,h]
      exact (Cov.cons (t:=t) ht ih).swap (fun x => by rw [K.center_zero h]; ring)

end AGlob

/- ConstA -/
namespace AGlob

noncomputable def dd : ℝ := 322581 / 100000
noncomputable def ee : ℝ := 112903 / 100000
noncomputable def ff : ℝ := 741935 / 100000
noncomputable def kk : ℝ := ee / (135796 / 10)
noncomputable def gg : ℝ := 301451 / 10000 * dd / ff
noncomputable def mm : ℝ := kk * gg
noncomputable def cw (u : ℝ) := dd*mm + (dd*(1+kk)+1)*u
noncomputable def lw (u : ℝ) := gg*mm + gg*(1+kk)*u + u*u
noncomputable def pw (u : ℝ) := u*cw u / lw u
noncomputable def qw (u : ℝ) := u*(gg-dd*u) / lw u
noncomputable def nw (u : ℝ) := ff*mm*(gg-dd*u)*(1-u) / lw u
noncomputable def aw (u : ℝ) := cw u / (gg-dd*u)
noncomputable def ell (u : ℝ) := pw u + qw u * (1+kk+mm)
noncomputable def wm (u : ℝ) := gg*mm + gg*(1+kk)*u/2
noncomputable def pm (u : ℝ) := dd*mm*u/(2*wm u)
noncomputable def qm (u : ℝ) := gg*u/(2*wm u)
noncomputable def sw (u : ℝ) := lw u / (gg*u)

structure Basis4 where
  B : ℝ
  w : ℝ
  slow : ℝ
  fast : ℝ
  T : Mat
  S : Mat

def idd : IB := ⟨3225809999999999999999999,3225810000000000000000001⟩
theorem dd_ib : idd.holds dd := by
  norm_num [idd, IB.holds,baseS,dd,mm,kk,gg,ee,ff]
def iee : IB := ⟨1129029999999999999999999,1129030000000000000000001⟩
theorem ee_ib : iee.holds ee := by
  norm_num [iee, IB.holds,baseS,ee,mm,kk,gg,dd,ff]
def iff : IB := ⟨7419349999999999999999999,7419350000000000000000001⟩
theorem ff_ib : iff.holds ff := by
  norm_num [iff, IB.holds,baseS,ff,mm,kk,gg,dd,ee]
def ikk : IB := ⟨83141624201007393443,83141624201007393444⟩
theorem kk_ib : ikk.holds kk := by
  norm_num [ikk, IB.holds,baseS,kk,mm,gg,dd,ee,ff]
def igg : IB := ⟨13106588182387945035616327,13106588182387945035616328⟩
theorem gg_ib : igg.holds gg := by
  norm_num [igg, IB.holds,baseS,gg,mm,kk,dd,ee,ff]
def imm : IB := ⟨1089703029217463075757,1089703029217463075758⟩
theorem mm_ib : imm.holds mm := by
  norm_num [imm, IB.holds,baseS,mm,kk,gg,dd,ee,ff]
noncomputable def aG0 : ℝ := (287418759499 : Int) / 100000000000
def iaG0 : IB := smallInt (287418759499)
theorem aG0_ib : iaG0.holds aG0 := ib_small _
noncomputable def aG1 : ℝ := (1181698578848 : Int) / 100000000000
def iaG1 : IB := smallInt (1181698578848)
theorem aG1_ib : iaG1.holds aG1 := ib_small _
noncomputable def aG2 : ℝ := (-764010160784 : Int) / 100000000000
def iaG2 : IB := smallInt (-764010160784)
theorem aG2_ib : iaG2.holds aG2 := ib_small _
noncomputable def aG3 : ℝ := (508253928102 : Int) / 100000000000
def iaG3 : IB := smallInt (508253928102)
theorem aG3_ib : iaG3.holds aG3 := ib_small _
def iB : IB := ⟨878642310083113715888022,878642310083113715888023⟩
def iw : IB := ⟨1188783044677366860037247,1188783044677366860237248⟩
def islow : IB := ⟨-1734562778932216970659789,-1734562778932216970459788⟩
def ifast : IB := ⟨-11038656411827189203270137,-11038656411827189203070136⟩
def ip : IB := ⟨265431625763832529850526,265431625763832530050527⟩
def iq : IB := ⟨733597564995573643679398,733597564995573643879399⟩
def isw : IB := ⟨1068361571520422358041383,1068361571520422358241384⟩
def iW : IB := ⟨12303254974981523288901674,12303254974981523289101675⟩
def iWM : IB := ⟨5772762477379193340645462,5772762477379193340845463⟩
def ipm : IB := ⟨267513294699405875484,267513294699406075485⟩
def iqm : IB := ⟨997442988777670360861205,997442988777670361061206⟩
def icor0 : IB := ⟨-37894043567600977781397,-37894043567400977781396⟩
def icor1 : IB := ⟨2159747407825129303863073,2159747407825329303863074⟩
def icor2 : IB := ⟨-2199931971515603908808560,-2199931971515403908808559⟩
def icor3 : IB := ⟨3436890274962033823801900,3436890274962233823801901⟩
def icor : IV := ![icor0,icor1,icor2,icor3]
def initKeys : List K := [⟨2,0,0,0⟩,⟨3,0,0,0⟩,⟨4,0,0,0⟩,⟨1,1,0,0⟩,⟨2,1,0,0⟩,⟨3,1,0,0⟩,⟨0,2,0,0⟩,⟨1,2,0,0⟩,⟨2,2,0,0⟩,⟨0,3,0,0⟩,⟨1,3,0,0⟩,⟨0,4,0,0⟩,⟨1,0,1,0⟩,⟨2,0,1,0⟩,⟨3,0,1,0⟩,⟨0,1,1,0⟩,⟨1,1,1,0⟩,⟨2,1,1,0⟩,⟨0,2,1,0⟩,⟨1,2,1,0⟩,⟨0,3,1,0⟩,⟨0,0,2,0⟩,⟨1,0,2,0⟩,⟨2,0,2,0⟩,⟨0,1,2,0⟩,⟨1,1,2,0⟩,⟨0,2,2,0⟩,⟨0,0,3,0⟩,⟨1,0,3,0⟩,⟨0,1,3,0⟩,⟨0,0,4,0⟩,⟨1,0,0,1⟩,⟨2,0,0,1⟩,⟨3,0,0,1⟩,⟨0,1,0,1⟩,⟨1,1,0,1⟩,⟨2,1,0,1⟩,⟨0,2,0,1⟩,⟨1,2,0,1⟩,⟨0,3,0,1⟩,⟨0,0,1,1⟩,⟨1,0,1,1⟩,⟨2,0,1,1⟩,⟨0,1,1,1⟩,⟨1,1,1,1⟩,⟨0,2,1,1⟩,⟨0,0,2,1⟩,⟨1,0,2,1⟩,⟨0,1,2,1⟩,⟨0,0,3,1⟩,⟨0,0,0,2⟩,⟨1,0,0,2⟩,⟨2,0,0,2⟩,⟨0,1,0,2⟩,⟨1,1,0,2⟩,⟨0,2,0,2⟩,⟨0,0,1,2⟩,⟨1,0,1,2⟩,⟨0,1,1,2⟩,⟨0,0,2,2⟩,⟨0,0,0,3⟩,⟨1,0,0,3⟩,⟨0,1,0,3⟩,⟨0,0,1,3⟩,⟨0,0,0,4⟩]
def initNums : List Int := [535151125860, 275232141149, 63624853756, 434708957886, 460426446729, -13985706408, 1074622800019, -24258805832, 118552456162, 1734701536744, -158462947231, 1047748355981, 45412633339, 662400459750, 606112174136, -338120229677, 759299036796, 184736227046, 980307811975, 384549359866, 1682342817484, 284973248012, 144262776401, 306083119539, -702696478723, 234541278427, 501696644551, 162282485616, 179690750795, -337548662184, 64706024439, -84050473659, -384472662427, -166599171936, 375410991855, 10634064015, 163411062026, 440758979309, 30754774201, -217447484279, -360637446058, -101508665937, -232423826562, 901699315563, 199644823616, -219375395407, -215913580072, 11306699729, 281853740569, -10234237653, 373607841817, 37568391822, 158064524910, -87945341517, -108777746803, 189665470669, 85320229359, -9462919863, 26054021405, 32433694873, 14003335084, -44934177991, 22908280099, 21563863143, 7103513552]
def initPol := mzip initKeys initNums
def mixedKeys : List K := [⟨4,0,0,0⟩,⟨3,1,0,0⟩,⟨2,2,0,0⟩,⟨1,3,0,0⟩,⟨0,4,0,0⟩,⟨2,0,1,0⟩,⟨3,0,1,0⟩,⟨1,1,1,0⟩,⟨2,1,1,0⟩,⟨0,2,1,0⟩,⟨1,2,1,0⟩,⟨0,3,1,0⟩,⟨1,0,2,0⟩,⟨2,0,2,0⟩,⟨0,1,2,0⟩,⟨1,1,2,0⟩,⟨0,2,2,0⟩,⟨0,0,3,0⟩,⟨1,0,3,0⟩,⟨0,1,3,0⟩,⟨0,0,4,0⟩,⟨2,0,0,1⟩,⟨3,0,0,1⟩,⟨1,1,0,1⟩,⟨2,1,0,1⟩,⟨0,2,0,1⟩,⟨1,2,0,1⟩,⟨0,3,0,1⟩,⟨1,0,1,1⟩,⟨2,0,1,1⟩,⟨0,1,1,1⟩,⟨1,1,1,1⟩,⟨0,2,1,1⟩,⟨0,0,2,1⟩,⟨1,0,2,1⟩,⟨0,1,2,1⟩,⟨0,0,3,1⟩,⟨1,0,0,2⟩,⟨2,0,0,2⟩,⟨0,1,0,2⟩,⟨1,1,0,2⟩,⟨0,2,0,2⟩,⟨0,0,1,2⟩,⟨1,0,1,2⟩,⟨0,1,1,2⟩,⟨0,0,2,2⟩,⟨0,0,0,3⟩,⟨1,0,0,3⟩,⟨0,1,0,3⟩,⟨0,0,1,3⟩,⟨0,0,0,4⟩]
def mixedNums : List Int := [-62185776882, 355138415896, 1250148323797, -1001194441911, 324830183357, 541713646572, 309918228955, 2606488457533, 848530810582, -587405714995, -2197686139097, 978318003582, 1174339981314, 346829547060, -1974684484132, -704865945502, 796333035283, -120112686112, -88675148754, -12410181931, 27970975291, -434076610466, 218547092429, -374371860922, -111311850315, 342573144557, 318460349120, -218902147407, -139294710226, -393374680340, 1130874972259, 154076624325, -337212840446, 98188845384, 178458923023, 39951703784, 3314318958, -455339891807, 420935722269, -210064341242, -100145696650, 28670434654, 141351622283, -373552972286, 20021525185, 100818594134, -25549438303, 76718278290, 8835174082, -38190140772, 4706904053]
def mixedPol := mzip mixedKeys mixedNums

structure Boxed (A : Basis4) : Prop where
  hb : iB.holds A.B
  hw : iw.holds A.w
  hs : islow.holds A.slow
  hf : ifast.holds A.fast
  ht : FrameOK boxT A.T
  hi : FrameOK boxS A.S

structure ParamBox (b : ℝ) : Prop where
  hp : ip.holds (pw b)
  hq : iq.holds (qw b)
  hsw : isw.holds (sw b)
  hW : iW.holds (lw b)
  hM : iWM.holds (wm b)
  hpm : ipm.holds (pm b)
  hqm : iqm.holds (qm b)

theorem one_ib : (IB.num 1).holds 1 := by simpa using IB.holds.num 1
theorem two_ib : (IB.num 2).holds 2 := by norm_num [IB.num,IB.point,IB.holds,baseS]
theorem three_ib : (IB.num 3).holds 3 := by norm_num [IB.num,IB.point,IB.holds,baseS]

theorem params_ib {b : ℝ} (hb : iB.holds b) : ParamBox b := by
  have hc := (dd_ib.mul mm_ib).add (((dd_ib.mul (one_ib.add kk_ib)).add one_ib).mul hb)
  have hl := (((gg_ib.mul mm_ib).add ((gg_ib.mul (one_ib.add kk_ib)).mul hb)).add
    (hb.mul hb)).widen iW (by decide +kernel)
  have hm := ((gg_ib.mul mm_ib).add (((gg_ib.mul (one_ib.add kk_ib)).mul hb).divPos
    two_ib (by decide))).widen iWM (by decide +kernel)
  exact ⟨((hb.mul hc).divPos hl (by decide)).widen ip (by decide +kernel),
    ((hb.mul (gg_ib.sub (dd_ib.mul hb))).divPos hl (by decide)).widen iq (by decide +kernel),
    (hl.divPos (gg_ib.mul hb) (by decide +kernel)).widen isw (by decide +kernel),
    hl,hm,(((dd_ib.mul mm_ib).mul hb).divPos (two_ib.mul hm) (by decide +kernel)).widen
      ipm (by decide +kernel),
    ((gg_ib.mul hb).divPos (two_ib.mul hm) (by decide +kernel)).widen iqm (by decide +kernel)⟩

end AGlob

/- FieldA -/
namespace AGlob

noncomputable def kon (v : Pt) : ℝ := kk*v 1 + v 2 + mm*v 3
noncomputable def j0 (p q : ℝ) (v : Pt) : ℝ := -(p*v 0 + q*kon v)
noncomputable def jx (p q : ℝ) (v : Pt) : Pt :=
  ![j0 p q v, (dd+q)*(v 0-v 1)-q*v 2+gg*p*v 3,
     ee*(v 1-v 2), ff*(v 1-v 3)]
noncomputable def nx (p q : ℝ) (v : Pt) : Pt :=
  ![v 0*j0 p q v,gg*p*(v 0*v 3)-q*(v 1*v 2),0,0]
noncomputable def vx (p q : ℝ) (v : Pt) : Pt :=
  fun i => jx p q v i + nx p q v i

noncomputable def rot (A : Basis4) (x : Pt) : Pt :=
  ![A.w*x 1,-A.w*x 0,A.slow*x 2,A.fast*x 3]
noncomputable def nf (A : Basis4) (x : Pt) : Pt :=
  mv A.S (nx (pw A.B) (qw A.B) (mv A.T x))
noncomputable def endF (A : Basis4) (x : Pt) : Pt :=
  fun i => rot A x i + nf A x i
noncomputable def origF (T S : Mat) (p q : ℝ) (x : Pt) : Pt :=
  mv S (vx p q (mv T x))
noncomputable def entr (T : Mat) (b : ℝ) (x : Pt) : ℝ :=
  (1/gg)*(mv T x 0 * (cw b * mv T x 0 + (gg-dd*b)*kon (mv T x)))
structure Exact4 (A : Basis4) : Prop extends Boxed A where
  t00 : A.T 0 0 = 1
  t01 : A.T 0 1 = 0
  invST : ∀ x, mv A.S (mv A.T x) = x
  invTS : ∀ x, mv A.T (mv A.S x) = x
  conj : ∀ x, mv A.T (rot A x) = jx (pw A.B) (qw A.B) (mv A.T x)

theorem mv_add4 (S : Mat) (v u : Pt) (i : Fin 4) :
    mv S (fun j => v j + u j) i = mv S v i + mv S u i := by
  simp only [mv,lin]; ring
theorem endF_eq {A : Basis4} (h : Exact4 A) :
    origF A.T A.S (pw A.B) (qw A.B) = endF A := by
  funext x i
  unfold origF vx endF nf
  rw [mv_add4, ← h.conj, h.invST]

def mkon := madd (madd (mscale ikk (ml boxT1)) (ml boxT2)) (mscale imm (ml boxT3))
def mj0 (p q : IB) := mneg (madd (mscale p (ml boxT0)) (mscale q mkon))
def mjx (p q : IB) : MV := ![mj0 p q,
  madd (msub (mscale (idd.add q) (msub (ml boxT0) (ml boxT1))) (mscale q (ml boxT2)))
    (mscale (igg.mul p) (ml boxT3)),
  mscale iee (msub (ml boxT1) (ml boxT2)),mscale iff (msub (ml boxT1) (ml boxT3))]
def mnx (p q : IB) : MV :=
  ![mmul (ml boxT0) (mj0 p q),
    msub (mscale (igg.mul p) (mmul (ml boxT0) (ml boxT3)))
         (mscale q (mmul (ml boxT1) (ml boxT2))),[],[]]
def mrot : MV := ![mscale iw gy,mscale iw.neg gx,mscale islow gz,mscale ifast gr]
def mnf := mlv boxS (mnx ip iq)
def mendF := mvadd mrot mnf
def morigF (p q : IB) := mlv boxS (mvadd (mjx p q) (mnx p q))
def mcw (b : IB) :=
  (idd.mul imm).add (((idd.mul ((IB.num 1).add ikk)).add (IB.num 1)).mul b)
def mentr (b : IB) := mscale ((IB.num 1).divPos igg)
  (mmul (ml boxT0) (madd (mscale (mcw b) (ml boxT0))
    (mscale (igg.sub (idd.mul b)) mkon)))

theorem four_cov {p q r s : MP} {f g h k : Pt → ℝ}
    (a : Cov p f) (b : Cov q g) (c : Cov r h) (d : Cov s k) :
    VC ![p,q,r,s] (fun x => ![f x,g x,h x,k x]) := by
  intro i
  fin_cases i
  · exact a
  · exact b
  · exact c
  · exact d

theorem kon_cov {T : Mat} (ht : FrameOK boxT T) :
    Cov mkon (fun x => kon (mv T x)) :=
  (((lin_cov (ht 1)).scale kk_ib).add (lin_cov (ht 2))).add ((lin_cov (ht 3)).scale mm_ib)
theorem j0_cov {T : Mat} (ht : FrameOK boxT T) {b c : IB} {p q : ℝ}
    (hp : b.holds p) (hq : c.holds q) : Cov (mj0 b c) (fun x => j0 p q (mv T x)) :=
  (((lin_cov (ht 0)).scale hp).add ((kon_cov ht).scale hq)).neg
theorem jx_cov {T : Mat} (ht : FrameOK boxT T) {b c : IB} {p q : ℝ}
    (hp : b.holds p) (hq : c.holds q) : VC (mjx b c) (fun x => jx p q (mv T x)) := by
  have t := fun i => lin_cov (ht i)
  exact four_cov (j0_cov ht hp hq)
    (((((t 0).sub (t 1)).scale (dd_ib.add hq)).sub ((t 2).scale hq)).add
        ((t 3).scale (gg_ib.mul hp))) (((t 1).sub (t 2)).scale ee_ib)
    (((t 1).sub (t 3)).scale ff_ib)
theorem nx_cov {T : Mat} (ht : FrameOK boxT T) {b c : IB} {p q : ℝ}
    (hp : b.holds p) (hq : c.holds q) : VC (mnx b c) (fun x => nx p q (mv T x)) := by
  have t := fun i => lin_cov (ht i)
  exact four_cov ((t 0).mul (j0_cov ht hp hq))
    ((((t 0).mul (t 3)).scale (gg_ib.mul hp)).sub (((t 1).mul (t 2)).scale hq))
    Cov.nil Cov.nil
theorem rot_cov {A : Basis4} (h : Boxed A) : VC mrot (rot A) :=
  four_cov (gy_cov.scale h.hw) (gx_cov.scale h.hw.neg) (gz_cov.scale h.hs) (gr_cov.scale h.hf)
theorem nf_cov {A : Basis4} (h : Boxed A) : VC mnf (nf A) :=
  (nx_cov h.ht (params_ib h.hb).hp (params_ib h.hb).hq).mv h.hi
theorem endF_cov {A : Basis4} (h : Boxed A) : VC mendF (endF A) :=
  (rot_cov h).add (nf_cov h)
theorem origF_cov {A : Basis4} (h : Boxed A) {b c : IB} {p q : ℝ}
    (hp : b.holds p) (hq : c.holds q) :
    VC (morigF b c) (origF A.T A.S p q) :=
  ((jx_cov h.ht hp hq).add (nx_cov h.ht hp hq)).mv h.hi
theorem entr_cov {T : Mat} (ht : FrameOK boxT T) {b : IB} {u : ℝ}
    (hb : b.holds u) : Cov (mentr b) (entr T u) := by
  have c := (dd_ib.mul mm_ib).add (((dd_ib.mul (one_ib.add kk_ib)).add one_ib).mul hb)
  have a := lin_cov (ht 0)
  exact (a.mul ((a.scale c).add ((kon_cov ht).scale (gg_ib.sub (dd_ib.mul hb))))).scale
    (one_ib.divPos gg_ib (by decide))

end AGlob

/- Potential -/
namespace AGlob

noncomputable def potQ (A : Basis4) (x : Pt) : ℝ :=
  -(sw A.B/2)*(mv A.T x 0)^2 + aG0*((x 0)^2+(x 1)^2) + aG1*(x 2)^2 +
    aG2*x 2*x 3 + aG3*(x 3)^2
noncomputable def potC (c x : Pt) : ℝ :=
  c 0*(x 0)^3 + c 1*(x 0)^2*x 1 + c 2*x 0*(x 1)^2 + c 3*(x 1)^3
noncomputable def gradK (x : Pt) : Pt :=
  ![2*aG0*x 0,2*aG0*x 1,2*aG1*x 2+aG2*x 3,aG2*x 2+2*aG3*x 3]
noncomputable def gradQ (A : Basis4) (x : Pt) : Pt :=
  fun i => -(sw A.B * A.T 0 i) * mv A.T x 0 + gradK x i
noncomputable def gradC (c x : Pt) : Pt :=
  ![3*c 0*(x 0)^2 + 2*c 1*(x 0*x 1) + c 2*(x 1)^2,
    c 1*(x 0)^2 + 2*c 2*(x 0*x 1) + 3*c 3*(x 1)^2,0,0]
noncomputable def grad1 (A : Basis4) (c : Pt) (v : Field) (x : Pt) : Pt :=
  fun i => gradQ A x i + gradC c x i + v x i
noncomputable def stableD (A : Basis4) (x : Pt) : ℝ :=
  gradK x 2 * rot A x 2 + gradK x 3 * rot A x 3
noncomputable def prodQN (A : Basis4) (x : Pt) : ℝ :=
  lin (gradQ A x) (nf A x)
noncomputable def remD (A : Basis4) (c : Pt) (v : Field) (x : Pt) : ℝ :=
  -stableD A x - (prodQN A x - prodQN A (midPt x)) - lin (gradC c x) (nf A x) -
    lin (v x) (endF A x)

def mgradK : MV := ![mscale ((IB.num 2).mul iaG0) gx,mscale ((IB.num 2).mul iaG0) gy,
  madd (mscale ((IB.num 2).mul iaG1) gz) (mscale iaG2 gr),
  madd (mscale iaG2 gz) (mscale ((IB.num 2).mul iaG3) gr)]
def mgradQ : MV := fun i =>
  madd (mscale (isw.mul (boxT0 i)).neg (ml boxT0)) (mgradK i)
def mgradC : MV := ![madd (madd (mscale ((IB.num 3).mul icor0) (msq gx))
    (mscale ((IB.num 2).mul icor1) (mmul gx gy))) (mscale icor2 (msq gy)),
  madd (madd (mscale icor1 (msq gx)) (mscale ((IB.num 2).mul icor2) (mmul gx gy)))
    (mscale ((IB.num 3).mul icor3) (msq gy)),[],[]]
def mgrad1 := mvadd (mvadd mgradQ mgradC) (mpd mixedPol)
def mstableD := madd (mmul (mgradK 2) (mrot 2)) (mmul (mgradK 3) (mrot 3))
def mremD := msub (msub (msub (mneg mstableD) (merase (mdot mgradQ mnf)))
  (mdot mgradC mnf)) (mdot (mpd mixedPol) mendF)

theorem gradK_cov : VC mgradK gradK :=
  four_cov (gx_cov.scale (two_ib.mul aG0_ib)) (gy_cov.scale (two_ib.mul aG0_ib))
    ((gz_cov.scale (two_ib.mul aG1_ib)).add (gr_cov.scale aG2_ib))
    ((gz_cov.scale aG2_ib).add (gr_cov.scale (two_ib.mul aG3_ib)))
theorem gradQ_cov {A : Basis4} (h : Boxed A) : VC mgradQ (gradQ A) :=
  fun i => ((lin_cov (h.ht 0)).scale ((params_ib h.hb).hsw.mul (h.ht 0 i)).neg).add
    (gradK_cov i)
theorem gradC_cov {c : Pt} (h : RowsOK icor c) : VC mgradC (gradC c) :=
  four_cov (((gx_cov.sq.scale (three_ib.mul (h 0))).add
      ((gx_cov.mul gy_cov).scale (two_ib.mul (h 1)))).add (gy_cov.sq.scale (h 2)))
    (((gx_cov.sq.scale (h 1)).add ((gx_cov.mul gy_cov).scale
      (two_ib.mul (h 2)))).add (gy_cov.sq.scale (three_ib.mul (h 3)))) Cov.nil Cov.nil
theorem grad1_cov {A : Basis4} (h : Boxed A) {c : Pt} (hc : RowsOK icor c)
    {v : Field} (hv : VC (mpd mixedPol) v) : VC mgrad1 (grad1 A c v) :=
  ((gradQ_cov h).add (gradC_cov hc)).add hv
theorem stableD_cov {A : Basis4} (h : Boxed A) : Cov mstableD (stableD A) :=
  ((gradK_cov 2).mul (rot_cov h 2)).add ((gradK_cov 3).mul (rot_cov h 3))
theorem remD_cov {A : Basis4} (h : Boxed A) {c : Pt} (hc : RowsOK icor c)
    {v : Field} (hv : VC (mpd mixedPol) v) : Cov mremD (remD A c v) :=
  ((((stableD_cov h).neg.sub ((gradQ_cov h).dot (nf_cov h)).erase).sub
    ((gradC_cov hc).dot (nf_cov h))).sub (hv.dot (endF_cov h)))

end AGlob

/- Cancel -/
namespace AGlob
set_option maxHeartbeats 3000000

noncomputable def bt0 (A : Basis4) :=
  gg*pw A.B*A.T 3 0 - qw A.B*(A.T 1 0*A.T 2 0)
noncomputable def bt1 (A : Basis4) :=
  gg*pw A.B*A.T 3 1 - qw A.B*(A.T 1 0*A.T 2 1 + A.T 1 1*A.T 2 0)
noncomputable def bt2 (A : Basis4) := -(qw A.B*(A.T 1 1*A.T 2 1))

noncomputable def cubic (w z a b c d u v t : ℝ) : Pt :=
  let d0 := -(b*u)/w
  let d1 := ((z-a)*w - b*v - d*u)/w
  let d2 := (-(b*t) - c*w - d*v)/w
  let d3 := -(d*t)/w
  ![(d1+2*d3)/3,-d0,d3,(-2*d0-d2)/3]
noncomputable def cor (A : Basis4) :=
  cubic A.w (sw A.B) (2*aG0*A.S 0 0) (2*aG0*A.S 0 1)
    (2*aG0*A.S 1 0) (2*aG0*A.S 1 1) (bt0 A) (bt1 A) (bt2 A)

theorem cor_ib {A : Basis4} (h : Boxed A) : RowsOK icor (cor A) := by
  have P := params_ib h.hb
  have t := h.ht
  have j := h.hi
  have gp := gg_ib.mul P.hp
  have u := (gp.mul (t 3 0)).sub (P.hq.mul ((t 1 0).mul (t 2 0)))
  have v := (gp.mul (t 3 1)).sub (P.hq.mul
    (((t 1 0).mul (t 2 1)).add ((t 1 1).mul (t 2 0))))
  have z := (P.hq.mul ((t 1 1).mul (t 2 1))).neg
  have a := (two_ib.mul aG0_ib).mul (j 0 0)
  have b := (two_ib.mul aG0_ib).mul (j 0 1)
  have c := (two_ib.mul aG0_ib).mul (j 1 0)
  have d := (two_ib.mul aG0_ib).mul (j 1 1)
  have r0 := (b.mul u).neg.divPos h.hw (by decide)
  have r1 := ((((P.hsw.sub a).mul h.hw).sub (b.mul v)).sub (d.mul u)).divPos h.hw (by decide)
  have r2 := (((b.mul z).neg.sub (c.mul h.hw)).sub (d.mul v)).divPos h.hw (by decide)
  have r3 := (d.mul z).neg.divPos h.hw (by decide)
  intro i
  fin_cases i
  · exact ((r1.add (two_ib.mul r3)).divPos three_ib (by decide)).widen icor0 (by decide +kernel)
  · exact r0.neg.widen icor1 (by decide +kernel)
  · exact r3.widen icor2 (by decide +kernel)
  · exact (((two_ib.neg.mul r0).sub r2).divPos three_ib (by decide)).widen icor3 (by decide +kernel)

theorem cubic_id {w : ℝ} (hw : w ≠ 0) (z a b c d u v t : ℝ) (x : Pt) :
    gradC (cubic w z a b c d u v t) x 0 * (w*x 1) +
    gradC (cubic w z a b c d u v t) x 1 * (-w*x 0) =
    (z-a)*x 0*(w*x 0*x 1) - c*x 1*(w*x 0*x 1) -
      (b*x 0+d*x 1)*(u*(x 0)^2 + v*x 0*x 1 + t*(x 1)^2) := by
  simp [gradC,cubic]
  field_simp
  ring

theorem mid_u {A : Basis4} (h : Exact4 A) (x : Pt) : mv A.T (midPt x) 0 = x 0 := by
  simp [mv,lin,midPt,h.t00,h.t01]
theorem mid_j {A : Basis4} (h : Exact4 A) (x : Pt) :
    j0 (pw A.B) (qw A.B) (mv A.T (midPt x)) = A.w*x 1 := by
  have e := congrFun (h.conj (midPt x)) 0
  change _ = j0 (pw A.B) (qw A.B) (mv A.T (midPt x)) at e
  rw [← e]
  simp [mv,lin,rot,midPt,h.t00,h.t01]
theorem mid_n {A : Basis4} (h : Exact4 A) (x : Pt) :
    nx (pw A.B) (qw A.B) (mv A.T (midPt x)) =
    ![A.w*x 0*x 1, bt0 A*(x 0)^2 + bt1 A*x 0*x 1 + bt2 A*(x 1)^2,0,0] := by
  unfold nx
  rw [mid_u h,mid_j h]
  simp [mv,lin,midPt,bt0,bt1,bt2]
  constructor <;> ring

theorem qdot (A : Basis4) (x y : Pt) :
    lin (gradQ A x) y =
      -(sw A.B)*mv A.T x 0 * mv A.T y 0 + lin (gradK x) y := by
  simp only [gradQ,mv,lin]
  ring

theorem cancelC {A : Basis4} (h : Exact4 A) (x : Pt) :
    lin (gradC (cor A) x) (rot A x) = -prodQN A (midPt x) := by
  have e := cubic_id (h.hw.pos (by decide)).ne' (sw A.B) (2*aG0*A.S 0 0) (2*aG0*A.S 0 1)
    (2*aG0*A.S 1 0) (2*aG0*A.S 1 1) (bt0 A) (bt1 A) (bt2 A) x
  have c : lin (gradC (cor A) x) (rot A x) =
      gradC (cor A) x 0 * (A.w*x 1) + gradC (cor A) x 1 * (-A.w*x 0) := by
    simp [gradC,rot,lin]
  rw [c,cor,e,prodQN,qdot,mid_u h,nf,h.invTS,mid_n h]
  simp [gradK,midPt,lin,mv]
  ring

end AGlob

/- Check4 -/
namespace AGlob
set_option maxHeartbeats 80000000
set_option maxRecDepth 8192
def mwavg (a b : IB) (v w : MP) : MP :=
  mscale (a.add b).invPos (madd (mscale a v) (mscale b w))
def iz := IB.num 0
def mcp0 := msub (mentr iz) (mdot (mpd initPol) (morigF iz iz))
def mcp1 := mwavg ((IB.num 2).mul iWM) (igg.mul imm)
  (msub (mentr iz) (mdot (mpd initPol) (morigF ipm iqm)))
  (msub (mentr iB) (mdot mgrad1 (morigF iz iz)))
def mcp2 := mwavg iW ((IB.num 2).mul iWM)
  (msub (mentr iz) (mdot (mpd initPol) mendF))
  (msub (mentr iB) (mdot mgrad1 (morigF ipm iqm)))
def mcp3 := mremD

theorem tr0 : TestNear (msub (msub mcp0 (mFloor false)) (madd pg00 (madd pg01 pg02))) false := by
  unfold TestNear
  decide +kernel
theorem tr1 : TestNear (msub (msub mcp1 (mFloor false)) (madd pg10 (madd pg11 pg12))) false := by
  unfold TestNear
  decide +kernel
theorem tr2 : TestNear (msub (msub mcp2 (mFloor false)) (madd pg20 (madd pg21 pg22))) false := by
  unfold TestNear
  decide +kernel
theorem tr3 : TestNear (msub (msub mcp3 (mFloor true)) (madd pg30 (madd pg31 pg32))) true := by
  unfold TestNear
  decide +kernel
end AGlob

/- PosA -/
namespace AGlob

theorem dd_pos : 0 < dd := dd_ib.pos (by decide)
theorem ee_pos : 0 < ee := ee_ib.pos (by decide)
theorem ff_pos : 0 < ff := ff_ib.pos (by decide)
theorem gg_pos : 0 < gg := gg_ib.pos (by decide)
theorem kk_pos : 0 < kk := kk_ib.pos (by decide)
theorem mm_pos : 0 < mm := mm_ib.pos (by decide)
theorem dd_lt_gg : dd < gg := by norm_num [gg,dd,ff]
theorem one_lt_dd : 1 < dd := by norm_num [dd]
theorem cw_pos {b : ℝ} (hb : 0 ≤ b) : 0 < cw b :=
  add_pos_of_pos_of_nonneg (mul_pos dd_pos mm_pos)
    (mul_nonneg (add_pos (mul_pos dd_pos (add_pos zero_lt_one kk_pos)) zero_lt_one).le hb)
theorem lw_pos {b : ℝ} (hb : 0 ≤ b) : 0 < lw b :=
  add_pos_of_pos_of_nonneg (add_pos_of_pos_of_nonneg (mul_pos gg_pos mm_pos)
    (mul_nonneg (mul_pos gg_pos (add_pos zero_lt_one kk_pos)).le hb)) (mul_self_nonneg _)
theorem wm_pos {b : ℝ} (hb : 0 ≤ b) : 0 < wm b :=
  add_pos_of_pos_of_nonneg (mul_pos gg_pos mm_pos)
    (div_nonneg (mul_nonneg (mul_pos gg_pos (add_pos zero_lt_one kk_pos)).le hb) (by norm_num))
theorem gd_pos {b : ℝ} (hb : b ≤ 1) : 0 < gg-dd*b :=
  sub_pos.mpr (lt_of_le_of_lt (mul_le_of_le_one_right dd_pos.le hb) dd_lt_gg)
theorem pw_pos {b : ℝ} (hb : 0 < b) : 0 < pw b :=
  div_pos (mul_pos hb (cw_pos hb.le)) (lw_pos hb.le)
theorem qw_pos {b : ℝ} (hb : 0 < b) (hb' : b ≤ 1) : 0 < qw b :=
  div_pos (mul_pos hb (gd_pos hb')) (lw_pos hb.le)
theorem aw_pos {b : ℝ} (hb : 0 ≤ b) (hb' : b ≤ 1) : 0 < aw b :=
  div_pos (cw_pos hb) (gd_pos hb')
theorem pq_rel {b : ℝ} (hb : 0 ≤ b) : gg*pw b = b*(dd+qw b) := by
  have hw := (lw_pos hb).ne'
  unfold pw qw
  field_simp
  unfold lw cw
  ring
theorem aq_rel {b : ℝ} (hb' : b ≤ 1) : aw b * qw b = pw b := by
  unfold aw qw pw
  rw [← mul_div_assoc, mul_comm b, ← mul_assoc, div_mul_cancel₀ _ (gd_pos hb').ne', mul_comm (cw b)]
theorem ell_n {b : ℝ} (hb : 0 ≤ b) : ell b = 1 - nw b / ff := by
  have hw := (lw_pos hb).ne'
  have hf := ff_pos.ne'
  unfold ell pw qw nw
  field_simp
  unfold lw cw
  ring
theorem pqi_sum {b : ℝ} (hb : 0 < b) :
    pw b + (1+kk)*qw b + mm*(qw b/b) = 1 := by
  have hw := (lw_pos hb.le).ne'
  unfold pw qw
  field_simp
  unfold lw cw
  ring
theorem qw_lt_one {b : ℝ} (hb : 0 < b) (hb' : b ≤ 1) : qw b < 1 := by
  have hq := qw_pos hb hb'
  nlinarith only [pqi_sum hb,pw_pos hb,mul_pos mm_pos (div_pos hq hb),mul_pos kk_pos hq]
theorem ell_pos {b : ℝ} (hb : 0 < b) (hb' : b ≤ 1) : 0 < ell b :=
  add_pos (pw_pos hb) (mul_pos (qw_pos hb hb') (add_pos (add_pos zero_lt_one kk_pos) mm_pos))
theorem Boxed.bpos {A : Basis4} (h : Boxed A) : 0 < A.B := h.hb.pos (by decide)
theorem Boxed.blt {A : Basis4} (h : Boxed A) : A.B < 879/1000 := by
  have t := h.hb.2
  norm_num [baseS,iB] at t
  linarith
theorem Boxed.b1 {A : Basis4} (h : Boxed A) : A.B < 1 := lt_trans h.blt (by norm_num)

theorem entr_id (T : Mat) {b : ℝ} (hb : 0 < b) (x : Pt) :
    entr T b x = -(sw b) * mv T x 0 * j0 (pw b) (qw b) (mv T x) := by
  have hw := (lw_pos hb.le).ne'
  have hg := gg_pos.ne'
  unfold entr j0 sw pw qw
  field_simp

end AGlob

/- Controls -/
namespace AGlob
set_option maxHeartbeats 3000000
set_option maxRecDepth 8192

theorem lin_add4 (a b y : Pt) :
    lin (fun i => a i + b i) y = lin a y + lin b y := by unfold lin; ring
theorem lin_add4' (a b y : Pt) :
    lin a (fun i => b i + y i) = lin a b + lin a y := by unfold lin; ring

theorem cancelQ {A : Basis4} (h : Exact4 A) (x : Pt) :
    lin (gradQ A x) (rot A x) = entr A.T A.B x + stableD A x := by
  rw [qdot,entr_id A.T h.bpos,h.conj]
  have k : lin (gradK x) (rot A x) = stableD A x := by
    simp [lin,gradK,rot,stableD]
    ring
  rw [k]
  rfl
theorem remD_eq {A : Basis4} (h : Exact4 A) (w : Field) (x : Pt) :
    remD A (cor A) w x = entr A.T A.B x - lin (grad1 A (cor A) w x) (endF A x) := by
  unfold grad1
  rw [lin_add4,lin_add4]
  have e : ∀ a, lin a (endF A x) = lin a (rot A x) + lin a (nf A x) := fun a => lin_add4' a _ _
  rw [e (gradQ A x),e (gradC (cor A) x),cancelQ h,cancelC h]
  unfold remD prodQN
  ring

noncomputable def wavg (a b x y : ℝ) := (a+b)⁻¹*(a*x+b*y)
theorem avg_cov {a b : IB} {x y : ℝ} (ha : a.holds x) (hb : b.holds y)
    (hp : 0 < (a.add b).l) {p q : MP} {f g : Pt → ℝ} (hf : Cov p f) (hg : Cov q g) :
    Cov (mwavg a b p q) (fun u => wavg x y (f u) (g u)) :=
  ((hf.scale ha).add (hg.scale hb)).scale ((ha.add hb).invPos hp)

theorem iz_ok : iz.holds 0 := by simpa [iz] using IB.holds.num 0
noncomputable def lowF (A : Basis4) := origF A.T A.S 0 0
noncomputable def medF (A : Basis4) := origF A.T A.S (pm A.B) (qm A.B)
noncomputable def hiG (A : Basis4) (v : Field) := grad1 A (cor A) v

structure CtrlPos (A : Basis4) (u v : Field) (x : Pt) : Prop where
  first : 0 < entr A.T 0 x - lin (u x) (lowF A x)
  second : 0 < wavg (2*wm A.B) (gg*mm)
    (entr A.T 0 x - lin (u x) (medF A x))
    (entr A.T A.B x - lin (hiG A v x) (lowF A x))
  third : 0 < wavg (lw A.B) (2*wm A.B)
    (entr A.T 0 x - lin (u x) (endF A x))
    (entr A.T A.B x - lin (hiG A v x) (medF A x))
  last : 0 < entr A.T A.B x - lin (hiG A v x) (endF A x)

theorem controls {A : Basis4} (h : Exact4 A) {u v : Field}
    (hu : VC (mpd initPol) u) (hv : VC (mpd mixedPol) v) {x : Pt}
    (hx : Feasible (mv A.T x)) (hr : rad x ≤ 100) (hn : x ≠ 0) : CtrlPos A u v x := by
  have P := params_ib h.hb
  have e := h.toBoxed
  have a := entr_cov h.ht iz_ok
  have b := entr_cov h.ht h.hb
  have f := origF_cov e iz_ok iz_ok
  have g := origF_cov e P.hpm P.hqm
  have j := endF_cov e
  have C := cor_ib e
  have k := grad1_cov e C hv
  refine ⟨?_,?_,?_,?_⟩
  · exact testP0 h.ht hx hr hn (a.sub (hu.dot f)) tr0
  · exact testP1 h.ht hx hr hn
      (avg_cov (two_ib.mul P.hM) (gg_ib.mul mm_ib) (by decide)
        (a.sub (hu.dot g)) (b.sub (k.dot f))) tr1
  · exact testP2 h.ht hx hr hn
      (avg_cov P.hW (two_ib.mul P.hM) (by decide)
        (a.sub (hu.dot j)) (b.sub (k.dot g))) tr2
  · have t := testP3 h.ht hx hr hn (remD_cov e C hv) tr3
    rw [remD_eq h] at t
    exact t

end AGlob

/- Mix -/
namespace AGlob
set_option maxHeartbeats 3000000

def Mix3 (d i j k : ℝ) (x y z t : Pt) : Prop :=
  ∀ r, d*x r = i*y r + j*z r + k*t r
theorem Mix3.dot {d i j k : ℝ} {x y z t : Pt} (h : Mix3 d i j k x y z t) (u : Pt) :
    d * lin u x = i * lin u y + j * lin u z + k * lin u t := by
  unfold lin
  linear_combination u 0 * h 0 + u 1 * h 1 + u 2 * h 2 + u 3 * h 3
theorem Mix3.mv {d i j k : ℝ} {x y z t : Pt} (h : Mix3 d i j k x y z t) (T : Mat) :
    Mix3 d i j k (AGlob.mv T x) (AGlob.mv T y) (AGlob.mv T z) (AGlob.mv T t) :=
  fun l => h.dot (T l)

theorem vx_mix {d i j k p q pm' qm' p' q' : ℝ}
    (hw : d = i+j+k) (hp : d*p = j*pm'+k*p') (hq : d*q = j*qm'+k*q') (v : Pt) :
    Mix3 d i j k (vx p q v) (vx 0 0 v) (vx pm' qm' v) (vx p' q' v) := by
  intro r
  fin_cases r <;> simp [vx,jx,nx,j0]
  · linear_combination -(v 0*(1+v 0))*hp - (kon v*(1+v 0))*hq
  · linear_combination dd*(v 0-v 1)*hw + gg*(v 3+v 0*v 3)*hp +
      (v 0-v 1-v 2-v 1*v 2)*hq
  · linear_combination ee*(v 1-v 2)*hw
  · linear_combination ff*(v 1-v 3)*hw

noncomputable def wa (t : ℝ) := (1-t)^2*(gg*mm)
noncomputable def wb (t B : ℝ) := t*(1-t)*(2*wm B)
noncomputable def wc (t B : ℝ) := t^2*lw B

theorem lw_mix (t B : ℝ) : lw (t*B) = wa t + wb t B + wc t B := by
  unfold lw wa wb wc wm lw
  ring
theorem pw_mix {t B : ℝ} (ht : 0 ≤ t) (hb : 0 ≤ B) :
    lw (t*B)*pw (t*B) = wb t B*pm B + wc t B*pw B := by
  have ha := (lw_pos (mul_nonneg ht hb)).ne'
  have hc := (lw_pos hb).ne'
  have hm := (wm_pos hb).ne'
  unfold pw wb pm wc
  rw [mul_div_cancel₀ _ ha]
  rw [mul_assoc (t*(1-t)) (2*wm B), mul_div_cancel₀ _ (mul_ne_zero (by norm_num : (2:ℝ) ≠ 0) hm), mul_assoc (t^2) (lw B),
    mul_div_cancel₀ _ hc]
  unfold cw
  ring

theorem qw_mix {t B : ℝ} (ht : 0 ≤ t) (hb : 0 ≤ B) :
    lw (t*B)*qw (t*B) = wb t B*qm B + wc t B*qw B := by
  have ha := (lw_pos (mul_nonneg ht hb)).ne'
  have hc := (lw_pos hb).ne'
  have hm := (wm_pos hb).ne'
  unfold qw wb qm wc
  rw [mul_div_cancel₀ _ ha]
  rw [mul_assoc (t*(1-t)) (2*wm B), mul_div_cancel₀ _ (mul_ne_zero (by norm_num : (2:ℝ) ≠ 0) hm), mul_assoc (t^2) (lw B),
    mul_div_cancel₀ _ hc]
  ring

theorem field_mix {A : Basis4} (h : Exact4 A) {t : ℝ} (ht : 0 ≤ t) (x : Pt) :
    Mix3 (lw (t*A.B)) (wa t) (wb t A.B) (wc t A.B)
      (origF A.T A.S (pw (t*A.B)) (qw (t*A.B)) x) (lowF A x) (medF A x) (endF A x) := by
  rw [← endF_eq h]
  exact (vx_mix (lw_mix t A.B) (pw_mix ht h.bpos.le) (qw_mix ht h.bpos.le)
    (mv A.T x)).mv A.S
theorem entr_mix (T : Mat) (t B : ℝ) (x : Pt) :
    entr T (t*B) x = (1-t)*entr T 0 x + t*entr T B x := by
  unfold entr cw
  ring
end AGlob

/- Range -/
namespace AGlob

def rowBound (a : IV) : Nat :=
  (a 0).mag + ((a 1).mag * 32 + ((a 2).mag * 10 + (a 3).mag * 24))

theorem row_est {a : IV} {v : Pt} (h : RowsOK a v) {x : Pt} (hx : Feasible x)
    (hu : rowBound a ≤ 100 * 1000000000000000000000000) : |lin v x| ≤ 100 := by
  obtain ⟨p,q,r,s,t,u,j,k⟩ := hx
  have aux (i : Fin 4) (m : ℝ) (hm : |x i| ≤ m) :
      |v i*x i| *(baseS:ℝ) ≤ ((a i).mag:ℝ) * m := by
    rw [abs_mul, mul_right_comm]
    exact mul_le_mul (h i).bound hm (abs_nonneg _) (Nat.cast_nonneg _)
  have f0 := aux 0 1 (by rw [abs_le]; constructor <;> linarith)
  have f1 := aux 1 32 (by rw [abs_le]; constructor <;> linarith)
  have f2 := aux 2 10 (by rw [abs_le]; constructor <;> linarith)
  have f3 := aux 3 24 (by rw [abs_le]; constructor <;> linarith)
  unfold lin
  apply le_trans ((abs_add_le _ _).trans (add_le_add_right
    ((abs_add_le _ _).trans (add_le_add_right (abs_add_le _ _) _)) _))
  apply le_of_mul_le_mul_right _ ib_zero
  simp only [add_mul]
  have z : ((rowBound a):ℝ) ≤ 100 * (baseS : ℝ) := by
    unfold baseS
    exact_mod_cast hu
  simp only [rowBound,Nat.cast_add,Nat.cast_mul] at z
  push_cast at z
  linarith only [f0,f1,f2,f3,z]

theorem rad_bound {A : Basis4} (h : Boxed A) {x : Pt} (hx : Feasible x) :
    rad (mv A.S x) ≤ 100 := by
  exact max_le (max_le (row_est (h.hi 0) hx (by decide +kernel))
    (row_est (h.hi 1) hx (by decide +kernel))) (max_le
    (row_est (h.hi 2) hx (by decide +kernel)) (row_est (h.hi 3) hx (by decide +kernel)))

end AGlob

/- Strict -/
namespace AGlob
set_option maxHeartbeats 4000000

theorem wavg_pos {a b x y : ℝ} (ha : 0 < a) (hb : 0 < b) (h : 0 < wavg a b x y) :
    0 < a*x+b*y := (mul_pos_iff_of_pos_left (inv_pos.mpr (add_pos ha hb))).mp h

noncomputable def decRate (A : Basis4) (u v : Field) (b : ℝ) (x : Pt) :=
  entr A.T b x - (1-b/A.B)*lin (u x) (origF A.T A.S (pw b) (qw b) x)
    - (b/A.B)*lin (hiG A v x) (origF A.T A.S (pw b) (qw b) x)

theorem decay {A : Basis4} (h : Exact4 A) {u v : Field} {x : Pt}
    (cp : CtrlPos A u v x) {t : ℝ} (ht : 0 < t) (ht' : t ≤ 1) :
    0 < decRate A u v (t*A.B) x := by
  have e := (field_mix h ht.le x).dot (u x)
  have f := (field_mix h ht.le x).dot (hiG A v x)
  have l := lw_mix t A.B
  unfold wa wb wc at e f l
  have p := mul_pos gg_pos mm_pos
  have q := mul_pos (show (0:ℝ) < 2 by norm_num) (wm_pos h.bpos.le)
  have r := lw_pos h.bpos.le
  have w := sub_nonneg.mpr ht'
  have a := mul_nonneg (pow_nonneg w 3) (mul_pos p cp.first).le
  have b := mul_nonneg (mul_nonneg ht.le (sq_nonneg (1-t)))
    (wavg_pos q p cp.second).le
  have c := mul_nonneg (mul_nonneg (sq_nonneg t) w) (wavg_pos r q cp.third).le
  have d := mul_pos (pow_pos ht 3) (mul_pos r cp.last)
  have pos := add_pos_of_nonneg_of_pos (add_nonneg (add_nonneg a b) c) d
  apply (mul_pos_iff_of_pos_left (lw_pos (mul_nonneg ht.le h.bpos.le))).mp
  unfold decRate
  rw [mul_div_cancel_right₀ _ h.bpos.ne',entr_mix]
  apply lt_of_lt_of_eq pos
  symm
  linear_combination ((1-t)*entr A.T 0 x+t*entr A.T A.B x) * l - (1-t)*e - t*f

theorem strict {A : Basis4} (h : Exact4 A) {u v : Field}
    (hu : VC (mpd initPol) u) (hv : VC (mpd mixedPol) v)
    {b : ℝ} (hb : 0 < b) (hb' : b ≤ A.B) {x : Pt} (hx : Feasible (mv A.T x))
    (hn : x ≠ 0) : 0 < decRate A u v b x := by
  have hr := rad_bound h.toBoxed hx
  rw [h.invST] at hr
  have cp := controls h hu hv hx hr hn
  have e := decay h cp (div_pos hb h.bpos) ((div_le_one h.bpos).mpr hb')
  rw [div_mul_cancel₀ _ h.bpos.ne'] at e
  exact e

end AGlob

/- Quartic -/
namespace AGlob
set_option maxHeartbeats 6000000

noncomputable def e3 (q : ℝ) := dd+q+ee+ff
noncomputable def e2 (p q : ℝ) := (dd+q)*(ee+ff)+ee*ff+q*ee-gg*p*ff
noncomputable def e1 (p q : ℝ) := ee*ff*(dd+q+q-gg*p)
noncomputable def ca (p q : ℝ) := p+e3 q
noncomputable def cb (p q : ℝ) := e2 p q+p*e3 q+q*(dd+q)*kk
noncomputable def cc (p q : ℝ) :=
  e1 p q+p*e2 p q+q*(dd+q)*(kk*(ee+ff)+ee+mm*ff)
noncomputable def cd (p q : ℝ) := p*e1 p q+q*(dd+q)*ee*ff*(kk+1+mm)
noncomputable def rh (p q : ℝ) :=
  ca p q * cb p q * cc p q - (cc p q ^ 2 + ca p q ^ 2 * cd p q)
noncomputable def cpoly (p q l : ℝ) :=
  l^4 + ca p q*l^3 + cb p q*l^2 + cc p q*l + cd p q

structure Roots4 (p q w s r : ℝ) : Prop where
  re : w^4 - cb p q*w^2 + cd p q = 0
  im : -(ca p q)*w^3 + cc p q*w = 0
  slow : cpoly p q s = 0
  fast : cpoly p q r = 0

theorem roots_main {p q w d : ℝ} (h : rh p q = 0) (ha : ca p q ≠ 0)
    (hw : w^2 = cc p q / ca p q)
    (hd : d^2 = ca p q*ca p q-4*(cb p q-w*w)) :
    Roots4 p q w ((-ca p q+d)/2) ((-ca p q-d)/2) := by
  have hc : cc p q = ca p q*w^2 := by rw [hw,mul_div_cancel₀ _ ha]
  have hr : w^4 - cb p q*w^2 + cd p q = 0 := by
    unfold rh at h
    rw [hc] at h
    apply (mul_eq_zero.mp (show ca p q ^ 2 * (w^4 - cb p q*w^2 + cd p q) = 0 by
      linear_combination -h)).resolve_left (pow_ne_zero _ ha)
  have f (l : ℝ) (hl : l^2+ca p q*l+(cb p q-w^2)=0) : cpoly p q l = 0 := by
    unfold cpoly
    linear_combination (l^2+w^2)*hl + l*hc + hr
  refine ⟨hr,?_,f _ ?_,f _ ?_⟩
  · rw [hc]
    ring
  · linear_combination hd/4
  · linear_combination hd/4

noncomputable def vv (p q l : ℝ) : Pt :=
  ![l*l*l+e3 q*l*l+e2 p q*l+e1 p q,
    (dd+q)*(l+ee)*(l+ff),(dd+q)*ee*(l+ff),(dd+q)*ff*(l+ee)]
noncomputable def vr (p q w : ℝ) : Pt :=
  ![e1 p q-e3 q*(w*w),(dd+q)*(ee*ff-w*w),(dd+q)*ee*ff,(dd+q)*ff*ee]
noncomputable def vi (p q w : ℝ) : Pt :=
  ![(e2 p q-w*w)*w,(dd+q)*(ee+ff)*w,(dd+q)*ee*w,(dd+q)*ff*w]

theorem vv_jx {p q l : ℝ} (h : cpoly p q l = 0) (i : Fin 4) :
    jx p q (vv p q l) i = l * vv p q l i := by
  unfold cpoly ca cb cc cd e1 e2 e3 at h
  fin_cases i <;> simp [jx,j0,kon,vv,e3,e2,e1]
  · linear_combination -h
  · ring
  · ring
  · ring

theorem vr_jx {p q w : ℝ} (h : w^4 - cb p q*w^2 + cd p q = 0) (i : Fin 4) :
    jx p q (vr p q w) i = -w * vi p q w i := by
  unfold cb cd e1 e2 e3 at h
  fin_cases i <;> simp [jx,j0,kon,vr,vi,e3,e2,e1]
  · linear_combination -h
  · ring
  · ring
  · ring

theorem vi_jx {p q w : ℝ} (h : -(ca p q)*w^3 + cc p q*w = 0) (i : Fin 4) :
    jx p q (vi p q w) i = w * vr p q w i := by
  unfold ca cc e1 e2 e3 at h
  fin_cases i <;> simp [jx,j0,kon,vr,vi,e3,e2,e1]
  · linear_combination -h
  · ring
  · ring
  · ring

end AGlob

/- Conjugate -/
namespace AGlob
set_option maxHeartbeats 3000000

noncomputable def den4 (a b : Pt) := a 0*a 0 + b 0*b 0
noncomputable def re4 (a b : Pt) : Pt :=
  fun i => (a i*a 0 + b i*b 0)/den4 a b
noncomputable def im4 (a b : Pt) : Pt :=
  fun i => (b i*a 0 - a i*b 0)/den4 a b
noncomputable def scale4 (r : ℝ) (v : Pt) : Pt := fun i => r*v i
noncomputable def col4 (a b c d : Pt) : Mat :=
  fun i => ![a i,b i,c i,d i]
noncomputable def makeT (p q w l r : ℝ) : Mat :=
  col4 (re4 (vr p q w) (vi p q w)) (im4 (vr p q w) (vi p q w))
    (scale4 ((3/8)/vv p q l 1) (vv p q l)) (scale4 ((7/16)/vv p q r 1) (vv p q r))

theorem jx_lin4 (p q t s : ℝ) (a b : Pt) (i : Fin 4) :
    jx p q (fun k => t*a k+s*b k) i = t*jx p q a i+s*jx p q b i := by
  fin_cases i <;> simp [jx,j0,kon] <;> ring
theorem jx_scale4 (p q t : ℝ) (a : Pt) (i : Fin 4) :
    jx p q (scale4 t a) i = t*jx p q a i := by
  unfold scale4
  simpa using jx_lin4 p q t 0 a a i
theorem jx_add4 (p q : ℝ) (a b : Pt) (i : Fin 4) :
    jx p q (fun k => a k+b k) i = jx p q a i+jx p q b i := by
  simpa using jx_lin4 p q 1 1 a b i
theorem jx_col4 (p q : ℝ) (a b c d x : Pt) (i : Fin 4) :
    jx p q (mv (col4 a b c d) x) i = jx p q a i*x 0 +
      (jx p q b i*x 1 + (jx p q c i*x 2 + jx p q d i*x 3)) := by
  have em : mv (col4 a b c d) x = fun k => scale4 (x 0) a k +
      (scale4 (x 1) b k + (scale4 (x 2) c k + scale4 (x 3) d k)) := by
    funext k
    simp [mv,lin,col4,scale4]
    ring
  rw [em,jx_add4,jx_add4,jx_add4]
  simp only [jx_scale4]
  ring

theorem jx_reim {p q w : ℝ} {a b : Pt}
    (ha : ∀ i, jx p q a i = -w*b i) (hb : ∀ i, jx p q b i = w*a i) (i : Fin 4) :
    jx p q (re4 a b) i = -w*im4 a b i ∧ jx p q (im4 a b) i = w*re4 a b i := by
  have er : re4 a b = fun k => (a 0/den4 a b)*a k+(b 0/den4 a b)*b k := by
    funext k; unfold re4; ring
  have ei : im4 a b = fun k => (a 0/den4 a b)*b k+(-b 0/den4 a b)*a k := by
    funext k; unfold im4; ring
  rw [er,ei,jx_lin4,jx_lin4,ha,hb]
  constructor <;> ring
theorem makeT00 {p q w l r : ℝ} (hd : den4 (vr p q w) (vi p q w) ≠ 0) :
    makeT p q w l r 0 0 = 1 := div_self hd
theorem makeT01 (p q w l r : ℝ) : makeT p q w l r 0 1 = 0 := by
  change im4 (vr p q w) (vi p q w) 0 = 0
  unfold im4
  ring

noncomputable def rb (w l r : ℝ) (x : Pt) : Pt := ![w*x 1,-w*x 0,l*x 2,r*x 3]
theorem conjugate4 {p q w l r : ℝ} (h : Roots4 p q w l r) (x : Pt) :
    mv (makeT p q w l r) (rb w l r x) = jx p q (mv (makeT p q w l r) x) := by
  funext i
  have z := jx_reim (vr_jx h.re) (vi_jx h.im) i
  unfold makeT
  rw [jx_col4,z.1,z.2,jx_scale4,jx_scale4,vv_jx h.slow,vv_jx h.fast]
  simp [mv,lin,col4,rb,scale4]
  ring
end AGlob

/- RootBox -/
namespace AGlob
set_option maxHeartbeats 3000000

theorem IB.holds.divNeg {a b : IB} {x y : ℝ} (hx : a.holds x) (hy : b.holds y)
    (h : 0 < b.neg.l) : (a.divPos b.neg).neg.holds (x/y) := by
  simpa only [div_neg, neg_neg] using (hx.divPos hy.neg h).neg

def IB.sqrtOK (a b : IB) : Bool :=
  decide (0 ≤ b.h ∧ b.l^2 ≤ a.l*baseS ∧ a.h*baseS ≤ b.h^2)
theorem IB.holds.sqrtBox {a : IB} {x w : ℝ} (hx : a.holds x)
    (hw : 0 ≤ w) (he : w^2 = x) (b : IB) (h : a.sqrtOK b = true) : b.holds w := by
  simp only [IB.sqrtOK,decide_eq_true_eq] at h
  have hn : (0:ℝ) ≤ b.h := by exact_mod_cast h.1
  have lo : (b.l:ℝ)^2 ≤ (a.l:ℝ) * baseS := by exact_mod_cast h.2.1
  have hi : (a.h:ℝ)*baseS ≤ (b.h:ℝ)^2 := by exact_mod_cast h.2.2
  have lt := lo.trans (mul_le_mul_of_nonneg_right hx.1 ib_zero.le)
  have gt := (mul_le_mul_of_nonneg_right hx.2 ib_zero.le).trans hi
  rw [← he] at lt gt
  constructor
  · apply le_of_sq_le_sq _ (mul_nonneg hw ib_zero.le)
    rw [mul_pow, pow_two (baseS:ℝ), ← mul_assoc]
    exact lt
  · apply le_of_sq_le_sq _ hn
    rw [mul_pow, pow_two (baseS:ℝ), ← mul_assoc]
    exact gt

def tip : IB := ⟨265431625763832529950518,265431625763832529950535⟩
def tiq : IB := ⟨733597564995573643779386,733597564995573643779411⟩
def tiw : IB := ⟨1188783044677366860137132,1188783044677366860137359⟩
def tid : IB := ⟨9304093632894972232609926,9304093632894972232610780⟩
def til : IB := ⟨-1734562778932216970560100,-1734562778932216970559500⟩
def tir : IB := ⟨-11038656411827189203170500,-11038656411827189203169800⟩

theorem tight_pq {b : ℝ} (hb : iB.holds b) : tip.holds (pw b) ∧ tiq.holds (qw b) := by
  have hc := (dd_ib.mul mm_ib).add (((dd_ib.mul (one_ib.add kk_ib)).add one_ib).mul hb)
  have hl := ((gg_ib.mul mm_ib).add ((gg_ib.mul (one_ib.add kk_ib)).mul hb)).add (hb.mul hb)
  exact ⟨((hb.mul hc).divPos hl (by decide +kernel)).widen tip (by decide +kernel),
    ((hb.mul (gg_ib.sub (dd_ib.mul hb))).divPos hl (by decide +kernel)).widen
      tiq (by decide +kernel)⟩

def tiD := idd.add tiq
def te3 := (tiD.add iee).add iff
def te2 := (((tiD.mul (iee.add iff)).add (iee.mul iff)).add (tiq.mul iee)).sub
  ((igg.mul tip).mul iff)
def te1 := (iee.mul iff).mul ((tiD.add tiq).sub (igg.mul tip))
def tca := tip.add te3
def tcb := (te2.add (tip.mul te3)).add ((tiq.mul tiD).mul ikk)
def tcc := (te1.add (tip.mul te2)).add ((tiq.mul tiD).mul
  (((ikk.mul (iee.add iff)).add iee).add (imm.mul iff)))
def tdis := (tca.mul tca).sub ((IB.num 4).mul (tcb.sub (tiw.mul tiw)))

theorem e3_ib {q : ℝ} (hq : tiq.holds q) : te3.holds (e3 q) :=
  ((dd_ib.add hq).add ee_ib).add ff_ib
theorem e2_ib {p q : ℝ} (hp : tip.holds p) (hq : tiq.holds q) :
    te2.holds (e2 p q) :=
  ((((dd_ib.add hq).mul (ee_ib.add ff_ib)).add (ee_ib.mul ff_ib)).add
    (hq.mul ee_ib)).sub ((gg_ib.mul hp).mul ff_ib)
theorem e1_ib {p q : ℝ} (hp : tip.holds p) (hq : tiq.holds q) :
    te1.holds (e1 p q) :=
  (ee_ib.mul ff_ib).mul (((dd_ib.add hq).add hq).sub (gg_ib.mul hp))
theorem ca_ib {p q : ℝ} (hp : tip.holds p) (hq : tiq.holds q) :
    tca.holds (ca p q) := hp.add (e3_ib hq)
theorem cb_ib {p q : ℝ} (hp : tip.holds p) (hq : tiq.holds q) :
    tcb.holds (cb p q) :=
  ((e2_ib hp hq).add (hp.mul (e3_ib hq))).add ((hq.mul (dd_ib.add hq)).mul kk_ib)
theorem cc_ib {p q : ℝ} (hp : tip.holds p) (hq : tiq.holds q) :
    tcc.holds (cc p q) :=
  ((e1_ib hp hq).add (hp.mul (e2_ib hp hq))).add ((hq.mul (dd_ib.add hq)).mul
    (((kk_ib.mul (ee_ib.add ff_ib)).add ee_ib).add (mm_ib.mul ff_ib)))
theorem dis_ib {p q w : ℝ} (hp : tip.holds p) (hq : tiq.holds q) (hw : tiw.holds w) :
    tdis.holds (ca p q*ca p q-4*(cb p q-w*w)) := by
  have hh : (IB.num 4).holds 4 := by norm_num [IB.num,IB.point,IB.holds,baseS]
  exact ((ca_ib hp hq).mul (ca_ib hp hq)).sub (hh.mul ((cb_ib hp hq).sub (hw.mul hw)))

theorem root_ib {p q : ℝ} (hp : tip.holds p) (hq : tiq.holds q)
    (sq : ∀ a : ℝ, 0 < a → ∃ w : ℝ, 0 ≤ w ∧ w^2 = a) (hh : rh p q = 0) :
    ∃ w l r, tiw.holds w ∧ til.holds l ∧ tir.holds r ∧ Roots4 p q w l r := by
  have a := ca_ib hp hq
  have hw := (cc_ib hp hq).divPos a (by decide +kernel)
  obtain ⟨w,hw1,hw2⟩ := sq _ (hw.pos (by decide +kernel))
  have wh := hw.sqrtBox hw1 hw2 tiw (by decide +kernel)
  have hd := dis_ib hp hq wh
  obtain ⟨d,hd1,hd2⟩ := sq _ (hd.pos (by decide +kernel))
  have dh := hd.sqrtBox hd1 hd2 tid (by decide +kernel)
  exact ⟨w,_,_,wh,((a.neg.add dh).divPos two_ib (by decide)).widen til (by decide +kernel),
    ((a.neg.sub dh).divPos two_ib (by decide)).widen tir (by decide +kernel),
    roots_main hh (a.pos (by decide +kernel)).ne' hw2 hd2⟩
end AGlob

/- Tbox -/
namespace AGlob
set_option maxHeartbeats 6000000
set_option maxRecDepth 8192

theorem row4_ib {a b c d : IB} {x y z t : ℝ} (ha : a.holds x) (hb : b.holds y)
    (hc : c.holds z) (hd : d.holds t) :
    RowsOK ![a,b,c,d] ![x,y,z,t] := by
  intro i
  fin_cases i
  · exact ha
  · exact hb
  · exact hc
  · exact hd

theorem frame_widen {T : Mat} {a : IM} (h : FrameOK a T) (b : IM)
    (hw : ∀ i j, (a i j).inside (b i j) = true) : FrameOK b T :=
  fun i j => (h i j).widen _ (hw i j)

def invv (l : IB) : IV :=
  ![((((l.mul l).mul l).add ((te3.mul l).mul l)).add (te2.mul l)).add te1,
    (tiD.mul (l.add iee)).mul (l.add iff), (tiD.mul iee).mul (l.add iff),
    (tiD.mul iff).mul (l.add iee)]
def tpR : IV :=
  ![te1.sub (te3.mul (tiw.mul tiw)),tiD.mul ((iee.mul iff).sub (tiw.mul tiw)),
    (tiD.mul iee).mul iff,(tiD.mul iff).mul iee]
def tpI : IV :=
  ![(te2.sub (tiw.mul tiw)).mul tiw,(tiD.mul (iee.add iff)).mul tiw,
    (tiD.mul iee).mul tiw,(tiD.mul iff).mul tiw]
def tden := ((tpR 0).mul (tpR 0)).add ((tpI 0).mul (tpI 0))

theorem vv_ib {p q l : ℝ} {a : IB} (hp : tip.holds p) (hq : tiq.holds q)
    (hl : a.holds l) : RowsOK (invv a) (vv p q l) :=
  row4_ib (((((hl.mul hl).mul hl).add (((e3_ib hq).mul hl).mul hl)).add
    ((e2_ib hp hq).mul hl)).add (e1_ib hp hq))
    (((dd_ib.add hq).mul (hl.add ee_ib)).mul (hl.add ff_ib))
    (((dd_ib.add hq).mul ee_ib).mul (hl.add ff_ib))
    (((dd_ib.add hq).mul ff_ib).mul (hl.add ee_ib))
theorem vr_ib {p q w : ℝ} (hp : tip.holds p) (hq : tiq.holds q) (hw : tiw.holds w) :
    RowsOK tpR (vr p q w) :=
  row4_ib ((e1_ib hp hq).sub ((e3_ib hq).mul (hw.mul hw)))
    ((dd_ib.add hq).mul ((ee_ib.mul ff_ib).sub (hw.mul hw)))
    (((dd_ib.add hq).mul ee_ib).mul ff_ib) (((dd_ib.add hq).mul ff_ib).mul ee_ib)
theorem vi_ib {p q w : ℝ} (hp : tip.holds p) (hq : tiq.holds q) (hw : tiw.holds w) :
    RowsOK tpI (vi p q w) :=
  row4_ib (((e2_ib hp hq).sub (hw.mul hw)).mul hw)
    (((dd_ib.add hq).mul (ee_ib.add ff_ib)).mul hw)
    (((dd_ib.add hq).mul ee_ib).mul hw) (((dd_ib.add hq).mul ff_ib).mul hw)
theorem den_ib {p q w : ℝ} (hp : tip.holds p) (hq : tiq.holds q) (hw : tiw.holds w) :
    tden.holds (den4 (vr p q w) (vi p q w)) := by
  have a := vr_ib hp hq hw 0
  have b := vi_ib hp hq hw 0
  exact (a.mul a).add (b.mul b)
def ftL : IB := smallInt 37500000000
def ftR : IB := smallInt 43750000000
theorem ftL_ib : ftL.holds (3/8) := by norm_num [ftL,IB.holds,IB.point,baseS,smallInt]
theorem ftR_ib : ftR.holds (7/16) := by norm_num [ftR,IB.holds,IB.point,baseS,smallInt]

def tRaw : IM := fun i =>
  ![(((tpR i).mul (tpR 0)).add ((tpI i).mul (tpI 0))).divPos tden,
    (((tpI i).mul (tpR 0)).sub ((tpR i).mul (tpI 0))).divPos tden,
    (ftL.divPos (invv til 1).neg).neg.mul (invv til i),
    (ftR.divPos (invv tir 1)).mul (invv tir i)]

theorem traw_ib {p q w l r : ℝ} (hp : tip.holds p) (hq : tiq.holds q)
    (hw : tiw.holds w) (hl : til.holds l) (hr : tir.holds r) :
    FrameOK tRaw (makeT p q w l r) := by
  have a := vr_ib hp hq hw
  have b := vi_ib hp hq hw
  have c := vv_ib hp hq hl
  have d := vv_ib hp hq hr
  have e := den_ib hp hq hw
  intro i
  exact row4_ib ((((a i).mul (a 0)).add ((b i).mul (b 0))).divPos e (by decide +kernel))
    ((((b i).mul (a 0)).sub ((a i).mul (b 0))).divPos e (by decide +kernel))
    ((ftL_ib.divNeg (c 1) (by decide +kernel)).mul (c i))
    ((ftR_ib.divPos (d 1) (by decide +kernel)).mul (d i))

def tT0 : IV := ![⟨999999999999999999949999,1000000000000000000050001⟩, ⟨-50001,50001⟩, ⟨-348855546429036842885074,-348855546429036842785073⟩, ⟨-3458279410581500026475,-3458279410581499926474⟩]
def tT1 : IV := ![⟨1340576776621985375693985,1340576776621985375793986⟩, ⟨-2000193812313986047860227,-2000193812313986047760226⟩, ⟨374999999999999999950000,375000000000000000050000⟩, ⟨437499999999999999950000,437500000000000000050000⟩]
def tT2 : IV := ![⟨-363017077222238810204934,-363017077222238810104933⟩, ⟨-1617964335391201130714404,-1617964335391201130614403⟩, ⟨-699196252838021243142119,-699196252838021243042118⟩, ⟨-49845534480539794442806,-49845534480539794342805⟩]
def tT3 : IV := ![⟨994557854199315900382204,994557854199315900482205⟩, ⟨-2159549215957546665671386,-2159549215957546665571385⟩, ⟨489421352427928548809878,489421352427928548909879⟩, ⟨-896847422034458274492608,-896847422034458274392607⟩]
def tT : IM := ![tT0, tT1, tT2, tT3]
theorem tightT_ib {p q w l r : ℝ} (hp : tip.holds p) (hq : tiq.holds q)
    (hw : tiw.holds w) (hl : til.holds l) (hr : tir.holds r) :
    FrameOK tT (makeT p q w l r) :=
  frame_widen (traw_ib hp hq hw hl hr) tT
    (by intro i j; fin_cases i <;> fin_cases j <;> decide +kernel)

theorem T_ib {T : Mat} (ht : FrameOK tT T) : FrameOK boxT T :=
  frame_widen ht boxT (by intro i j; fin_cases i <;> fin_cases j <;> decide +kernel)
end AGlob

/- Inv4 -/
namespace AGlob
set_option maxHeartbeats 6000000

abbrev Pt3 := Fin 3 → ℝ
noncomputable def dot3 (a b : Pt3) := a 0*b 0+a 1*b 1+a 2*b 2
noncomputable def cr3 (a b : Pt3) : Pt3 :=
  ![a 1*b 2-a 2*b 1,a 2*b 0-a 0*b 2,a 0*b 1-a 1*b 0]
noncomputable def de3 (b c d : Pt3) := dot3 (cr3 c d) b
noncomputable def image3 (b c d x : Pt3) : Pt3 :=
  fun i => b i*x 0+c i*x 1+d i*x 2
noncomputable def solve3 (b c d y : Pt3) : Pt3 :=
  ![dot3 (cr3 c d) y/de3 b c d,
    dot3 (cr3 d b) y/de3 b c d,
    dot3 (cr3 b c) y/de3 b c d]

theorem solve_image {b c d : Pt3} (h : de3 b c d ≠ 0) (x : Pt3) :
    solve3 b c d (image3 b c d x) = x := by
  funext i
  fin_cases i <;> simp [solve3] <;> apply (div_eq_iff h).mpr <;>
    simp [de3,dot3,cr3,image3] <;> ring
theorem image_solve {b c d : Pt3} (h : de3 b c d ≠ 0) (y : Pt3) :
    image3 b c d (solve3 b c d y) = y := by
  funext i
  simp [image3,solve3]
  field_simp
  fin_cases i <;> simp [de3,dot3,cr3] <;> ring

noncomputable def tail3 (x : Pt) : Pt3 := ![x 1,x 2,x 3]
noncomputable def ta (T : Mat) : Pt3 := ![T 1 0,T 2 0,T 3 0]
noncomputable def tb (T : Mat) : Pt3 := ![T 1 1,T 2 1,T 3 1]
noncomputable def tc (T : Mat) : Pt3 := ![T 1 2-T 1 0*T 0 2,T 2 2-T 2 0*T 0 2,T 3 2-T 3 0*T 0 2]
noncomputable def td (T : Mat) : Pt3 := ![T 1 3-T 1 0*T 0 3,T 2 3-T 2 0*T 0 3,T 3 3-T 3 0*T 0 3]
noncomputable def dt (T : Mat) := de3 (tb T) (tc T) (td T)
noncomputable def trired (T : Mat) (y : Pt) : Pt3 := fun i => tail3 y i-ta T i*y 0
noncomputable def rowInv (T : Mat) (z : Pt3) : Pt :=
  ![-dot3 (ta T) z/dt T,z 0/dt T,z 1/dt T,z 2/dt T]
noncomputable def irow1 (T : Mat) := rowInv T (cr3 (tc T) (td T))
noncomputable def irow2 (T : Mat) := rowInv T (cr3 (td T) (tb T))
noncomputable def irow3 (T : Mat) := rowInv T (cr3 (tb T) (tc T))
noncomputable def inv4 (T : Mat) : Mat :=
  ![fun i => (![1,0,0,0] : Pt) i - T 0 2*irow2 T i - T 0 3*irow3 T i,
    irow1 T,irow2 T,irow3 T]

theorem lin_inv (T : Mat) (z : Pt3) (y : Pt) :
    lin (rowInv T z) y = dot3 z (trired T y)/dt T := by
  simp [lin,rowInv,dot3,trired,tail3]
  ring
theorem inv_tail (T : Mat) (y : Pt) :
    tail3 (mv (inv4 T) y) = solve3 (tb T) (tc T) (td T) (trired T y) := by
  funext i
  fin_cases i
  · exact lin_inv T (cr3 (tc T) (td T)) y
  · exact lin_inv T (cr3 (td T) (tb T)) y
  · exact lin_inv T (cr3 (tb T) (tc T)) y
theorem aux_first (a b : ℝ) (u v y : Pt) :
    lin (fun i => (![1,0,0,0] : Pt) i - a*u i - b*v i) y =
      y 0 - a * lin u y - b * lin v y := by
  simp [lin]
  ring
theorem inv_first (T : Mat) (y : Pt) :
    mv (inv4 T) y 0 = y 0 - T 0 2 * mv (inv4 T) y 2 - T 0 3 * mv (inv4 T) y 3 := by
  exact aux_first (T 0 2) (T 0 3) (irow2 T) (irow3 T) y
theorem T_first {T : Mat} (h : T 0 0 = 1) (k : T 0 1 = 0) (x : Pt) :
    mv T x 0 = x 0+T 0 2*x 2+T 0 3*x 3 := by
  simp [mv,lin,h,k,add_assoc]
theorem T_red {T : Mat} (h : T 0 0 = 1) (k : T 0 1 = 0) (x : Pt) :
    trired T (mv T x) = image3 (tb T) (tc T) (td T) (tail3 x) := by
  funext i
  unfold trired
  rw [T_first h k]
  fin_cases i <;> simp [ta,tb,tc,td,image3,tail3,mv,lin] <;> ring
theorem inv_ST {T : Mat} (h : T 0 0 = 1) (k : T 0 1 = 0) (d : dt T ≠ 0) (x : Pt) :
    mv (inv4 T) (mv T x) = x := by
  have e := inv_tail T (mv T x)
  rw [T_red h k,solve_image d] at e
  have a : mv (inv4 T) (mv T x) 1 = x 1 := congrFun e 0
  have b : mv (inv4 T) (mv T x) 2 = x 2 := congrFun e 1
  have c : mv (inv4 T) (mv T x) 3 = x 3 := congrFun e 2
  funext i
  fin_cases i
  · change mv (inv4 T) (mv T x) 0 = x 0
    rw [inv_first,T_first h k,b,c]
    ring
  · exact a
  · exact b
  · exact c
theorem inv_TS {T : Mat} (h : T 0 0 = 1) (k : T 0 1 = 0) (d : dt T ≠ 0) (y : Pt) :
    mv T (mv (inv4 T) y) = y := by
  have e := T_red h k (mv (inv4 T) y)
  rw [inv_tail,image_solve d] at e
  have a : mv T (mv (inv4 T) y) 0 = y 0 := by
    rw [T_first h k,inv_first,add_assoc, ← sub_add_eq_sub_sub,sub_add_cancel]
  have b : tail3 (mv T (mv (inv4 T) y)) = tail3 y := by
    funext j
    have r := congrFun e j
    unfold trired at r
    rw [a] at r
    exact sub_left_inj.mp r
  funext i
  fin_cases i
  · exact a
  · exact congrFun b 0
  · exact congrFun b 1
  · exact congrFun b 2
end AGlob

/- Sbox -/
namespace AGlob
set_option maxHeartbeats 6000000
set_option maxRecDepth 8192
abbrev IV3 := Fin 3 → IB
def Covers3 (a : IV3) (x : Pt3) := ∀ i, (a i).holds (x i)
def ibDot (a b : IV3) :=
  (((a 0).mul (b 0)).add ((a 1).mul (b 1))).add ((a 2).mul (b 2))
def ibCr (a b : IV3) : IV3 :=
  ![((a 1).mul (b 2)).sub ((a 2).mul (b 1)),((a 2).mul (b 0)).sub ((a 0).mul (b 2)),
    ((a 0).mul (b 1)).sub ((a 1).mul (b 0))]
theorem row3_ib {a b c : IB} {x y z : ℝ} (ha : a.holds x) (hb : b.holds y)
    (hc : c.holds z) : Covers3 ![a,b,c] ![x,y,z] := by
  intro i
  fin_cases i
  · exact ha
  · exact hb
  · exact hc
theorem Covers3.dot {a b : IV3} {x y : Pt3} (ha : Covers3 a x) (hb : Covers3 b y) :
    (ibDot a b).holds (dot3 x y) :=
  (((ha 0).mul (hb 0)).add ((ha 1).mul (hb 1))).add ((ha 2).mul (hb 2))
theorem Covers3.cr {a b : IV3} {x y : Pt3} (ha : Covers3 a x) (hb : Covers3 b y) :
    Covers3 (ibCr a b) (cr3 x y) :=
  row3_ib (((ha 1).mul (hb 2)).sub ((ha 2).mul (hb 1)))
    (((ha 2).mul (hb 0)).sub ((ha 0).mul (hb 2)))
    (((ha 0).mul (hb 1)).sub ((ha 1).mul (hb 0)))

def ita : IV3 := ![tT 1 0,tT 2 0,tT 3 0]
def itb : IV3 := ![tT 1 1,tT 2 1,tT 3 1]
def itj (j : Fin 4) : IV3 := ![(tT 1 j).sub ((tT 1 0).mul (tT 0 j)),
  (tT 2 j).sub ((tT 2 0).mul (tT 0 j)),(tT 3 j).sub ((tT 3 0).mul (tT 0 j))]
def idt := ibDot (ibCr (itj 2) (itj 3)) itb

theorem ita_ib {T : Mat} (h : FrameOK tT T) : Covers3 ita (ta T) :=
  row3_ib (h 1 0) (h 2 0) (h 3 0)
theorem itb_ib {T : Mat} (h : FrameOK tT T) : Covers3 itb (tb T) :=
  row3_ib (h 1 1) (h 2 1) (h 3 1)
theorem itc_ib {T : Mat} (h : FrameOK tT T) : Covers3 (itj 2) (tc T) :=
  row3_ib ((h 1 2).sub ((h 1 0).mul (h 0 2))) ((h 2 2).sub ((h 2 0).mul (h 0 2)))
    ((h 3 2).sub ((h 3 0).mul (h 0 2)))
theorem itd_ib {T : Mat} (h : FrameOK tT T) : Covers3 (itj 3) (td T) :=
  row3_ib ((h 1 3).sub ((h 1 0).mul (h 0 3))) ((h 2 3).sub ((h 2 0).mul (h 0 3)))
    ((h 3 3).sub ((h 3 0).mul (h 0 3)))
theorem idt_ib {T : Mat} (h : FrameOK tT T) : idt.holds (dt T) :=
  ((itc_ib h).cr (itd_ib h)).dot (itb_ib h)
theorem det_ne {T : Mat} (h : FrameOK tT T) : dt T ≠ 0 :=
  (neg_pos.mp ((idt_ib h).neg.pos (by decide +kernel))).ne

def fracN (a : IB) := (a.divPos idt.neg).neg
def trow (a : IV3) : IV :=
  ![fracN (ibDot ita a).neg,fracN (a 0),fracN (a 1),fracN (a 2)]
def trow1 := trow (ibCr (itj 2) (itj 3))
def trow2 := trow (ibCr (itj 3) itb)
def trow3 := trow (ibCr itb (itj 2))
def unitX : IV := ![IB.num 1,IB.num 0,IB.num 0,IB.num 0]
def trow0 : IV := fun i =>
  ((unitX i).sub ((tT 0 2).mul (trow2 i))).sub ((tT 0 3).mul (trow3 i))
def tRows : IM := ![trow0,trow1,trow2,trow3]
theorem trow_ib {T : Mat} (ht : FrameOK tT T) {a : IV3} {x : Pt3}
    (h : Covers3 a x) : RowsOK (trow a) (rowInv T x) := by
  have hn : 0 < idt.neg.l := by decide +kernel
  exact row4_ib (((ita_ib ht).dot h).neg.divNeg (idt_ib ht) hn)
    ((h 0).divNeg (idt_ib ht) hn) ((h 1).divNeg (idt_ib ht) hn) ((h 2).divNeg (idt_ib ht) hn)
theorem trows_ib {T : Mat} (ht : FrameOK tT T) : FrameOK tRows (inv4 T) := by
  have a := trow_ib ht ((itc_ib ht).cr (itd_ib ht))
  have b := trow_ib ht ((itd_ib ht).cr (itb_ib ht))
  have c := trow_ib ht ((itb_ib ht).cr (itc_ib ht))
  have zn : (IB.num 0).holds 0 := by simpa using IB.holds.num 0
  have d : RowsOK unitX ![1,0,0,0] := row4_ib one_ib zn zn zn
  intro i
  fin_cases i
  · intro j
    exact ((d j).sub ((ht 0 2).mul (b j))).sub ((ht 0 3).mul (c j))
  · exact a
  · exact b
  · exact c
theorem S_ib {T : Mat} (ht : FrameOK tT T) : FrameOK boxS (inv4 T) :=
  frame_widen (trows_ib ht) boxS (by intro i j; fin_cases i <;> fin_cases j <;> decide +kernel)

theorem construct_frame {B : ℝ} (hb : iB.holds B) (h : rh (pw B) (qw B) = 0)
    (sq : ∀ a : ℝ, 0 < a → ∃ w : ℝ, 0 ≤ w ∧ w^2 = a) :
    ∃ A : Basis4, A.B = B ∧ Exact4 A := by
  obtain ⟨hp,hq⟩ := tight_pq hb
  obtain ⟨w,l,r,hw,hl,hr,roots⟩ := root_ib hp hq sq h
  let T := makeT (pw B) (qw B) w l r
  have ht : FrameOK tT T := tightT_ib hp hq hw hl hr
  have a : T 0 0 = 1 := makeT00 ((den_ib hp hq hw).pos (by decide +kernel)).ne'
  have b : T 0 1 = 0 := makeT01 _ _ _ _ _
  exact ⟨⟨B,w,l,r,T,inv4 T⟩,rfl,
    ⟨⟨hb,hw.widen iw (by decide),hl.widen islow (by decide),hr.widen ifast (by decide),
      T_ib ht,S_ib ht⟩,a,b,inv_ST a b (det_ne ht),inv_TS a b (det_ne ht),conjugate4 roots⟩⟩
end AGlob

/- Scale -/
namespace AGlob
set_option maxHeartbeats 6000000

noncomputable def ba (u v l : ℝ) := u+dd*l+v+ee*l+ff*l
noncomputable def bb (u v l : ℝ) :=
  (dd*l+v)*(ee*l+ff*l)+(ee*l)*(ff*l)+v*(ee*l)-gg*u*(ff*l)+
  u*(dd*l+v+ee*l+ff*l)+v*(dd*l+v)*kk
noncomputable def bc (u v l : ℝ) :=
  (ee*l)*(ff*l)*(dd*l+v+v-gg*u)+
  u*((dd*l+v)*(ee*l+ff*l)+(ee*l)*(ff*l)+v*(ee*l)-gg*u*(ff*l))+
  v*(dd*l+v)*(kk*(ee*l+ff*l)+ee*l+mm*(ff*l))
noncomputable def bd (u v l : ℝ) :=
  u*(ee*l)*(ff*l)*(dd*l+v+v-gg*u)+v*(dd*l+v)*(ee*l)*(ff*l)*(kk+1+mm)
noncomputable def bRH (u v l : ℝ) :=
  ba u v l * bb u v l * bc u v l - (bc u v l ^ 2 + ba u v l ^ 2 * bd u v l)

theorem bRH_scale {u v l p q : ℝ} (hu : l*p = u) (hv : l*q = v) :
    bRH u v l = l^6 * rh p q := by
  subst u v
  have ha : ba (l*p) (l*q) l = l*ca p q := by unfold ba ca e3; ring
  have hb : bb (l*p) (l*q) l = l^2*cb p q := by unfold bb cb e2 e3; ring
  have hc : bc (l*p) (l*q) l = l^3*cc p q := by unfold bc cc e1 e2; ring
  have hd : bd (l*p) (l*q) l = l^4*cd p q := by unfold bd cd e1; ring
  unfold bRH rh
  rw [ha,hb,hc,hd]
  ring

noncomputable def yp (y : ℝ) := dd*mm*(1+y)+dd*(1+kk)+1
noncomputable def yq (y : ℝ) := gg*(1+y)-dd
noncomputable def yl (y : ℝ) := gg*mm*(1+y)^2+gg*(1+kk)*(1+y)+1
noncomputable def yb (b : ℝ) := b⁻¹-1
noncomputable def yRH (y : ℝ) := bRH (yp y) (yq y) (yl y)
theorem yRH_id {b : ℝ} (hb : 0 < b) :
    yRH (yb b) = (lw b/b^2)^6 * rh (pw b) (qw b) := by
  have hl : yl (yb b) = lw b/b^2 := by
    unfold yl yb lw
    field_simp
    ring
  have hw := (lw_pos hb.le).ne'
  unfold yRH
  rw [hl]
  apply bRH_scale
  · unfold pw yp yb cw
    field_simp
    ring
  · unfold qw yq yb
    field_simp
    ring
end AGlob

/- YPoly -/
namespace AGlob
set_option maxHeartbeats 6000000
set_option maxRecDepth 8192
noncomputable def yaPoly (y : ℝ) :=
  (1348401259440613159687578893347910077/7475129063557810000000000000000000) +
  (627083785599121142660192206347910077/3737564531778905000000000000000000)*y +
  (1257035512797054170744186847910077/7475129063557810000000000000000000)*y^2
theorem ba_id (y : ℝ) : ba (yp y) (yq y) (yl y) = yaPoly y := by
  unfold ba yaPoly yp yq yl mm kk gg dd ee ff
  ring
noncomputable def ybPoly (y : ℝ) :=
  (48293284863909932733216614334937698813201394630477293883882981651067843/13969388629211665363643802999025000000000000000000000000000000000000) +
  (653144273169796791184088880707484455722704458513349356654362106005727403/55877554516846661454575211996100000000000000000000000000000000000000)*y +
  (440145622773606605750359774149699410217533257340485376617413661646053977/55877554516846661454575211996100000000000000000000000000000000000000)*y^2 +
  (854795326854174691842904190110919955141530389104593735053799192011233/55877554516846661454575211996100000000000000000000000000000000000000)*y^3 +
  (409786361845098080512233296387536826234981520973236470316947413287/55877554516846661454575211996100000000000000000000000000000000000000)*y^4
theorem bb_id (y : ℝ) : bb (yp y) (yq y) (yl y) = ybPoly y := by
  unfold bb ybPoly yp yq yl mm kk gg dd ee ff
  ring
noncomputable def ycPoly (y : ℝ) :=
  (2070531217505202729268716747337497779692532620399355785171710814596853749708176335984725554876851/56297644910863682241525100950542830794860000000000000000000000000000000000000000000000000000) +
  (124038717488346766071322238384191808716572206779369102806080486101821793578609297955314566349700908741/562976449108636822415251009505428307948600000000000000000000000000000000000000000000000000000000)*y +
  (32823639639596471498030563016196973048104144528578650122228035901573394538989595459023113489486888741/112595289821727364483050201901085661589720000000000000000000000000000000000000000000000000000000)*y^2 +
  (365871733158478637072609183454459766305347677232450087320852021537060274904868489084248758665287573/3311626171227275425972064761796637105580000000000000000000000000000000000000000000000000000000)*y^3 +
  (17066322031041524984992880202948063079652215391838219136147569288928022310377025275066750017143741/56297644910863682241525100950542830794860000000000000000000000000000000000000000000000000000000)*y^4 +
  (30599994569073877690519041942924405182256892432113975989378038218491679990485851487882978100741/112595289821727364483050201901085661589720000000000000000000000000000000000000000000000000000000)*y^5 +
  (44319391426998061407874234270829037945584497363710616042128659643203382621180804241315908741/562976449108636822415251009505428307948600000000000000000000000000000000000000000000000000000000)*y^6
theorem bc_id (y : ℝ) : bc (yp y) (yq y) (yl y) = ycPoly y := by
  unfold bc ycPoly yp yq yl mm kk gg dd ee ff
  ring
noncomputable def ydPoly (y : ℝ) :=
  (16596441105152168295894371865361709429871498855904819802743928171329114234123412247890828937827900300609432646647014259090794881759/16833286467322181794502005526022270266486866938474434264000000000000000000000000000000000000000000000000000000000000000000000) +
  (374596359050655973919243549794994910052338708591238006207468406070839697167656306035322776828671148713473190160181438905761131766787/84166432336610908972510027630111351332434334692372171320000000000000000000000000000000000000000000000000000000000000000000000)*y +
  (584149804211526958788675087016804525654411130537087892588970751934902794657972495387053184846125451993898938355284680017550361566027/84166432336610908972510027630111351332434334692372171320000000000000000000000000000000000000000000000000000000000000000000000)*y^2 +
  (76380987091756709167380521231590850658270985808593714193566860853777872394385372128093786018317500639448058317205615226730287127231/16833286467322181794502005526022270266486866938474434264000000000000000000000000000000000000000000000000000000000000000000000)*y^3 +
  (17892235611768449319032216279180560286089793857995165197853410449698487395407405523339806823334648041524371862213399551687131582453/16833286467322181794502005526022270266486866938474434264000000000000000000000000000000000000000000000000000000000000000000000)*y^4 +
  (10672159731197170893501056643790260307768362657995719030237248543196451645935689101224154893679938038826542866520010680738466521/3366657293464436358900401105204454053297373387694886852800000000000000000000000000000000000000000000000000000000000000000000)*y^5 +
  (264808122304140246071051881792238447226131705897439202620033592791734574570980988243694747309284526222106257046071972854042897/84166432336610908972510027630111351332434334692372171320000000000000000000000000000000000000000000000000000000000000000000000)*y^6 +
  (86967606969291434202948739953803536693575887422114988939509667192726893029664298702359852627410037687971279836981818864017/84166432336610908972510027630111351332434334692372171320000000000000000000000000000000000000000000000000000000000000000000000)*y^7
theorem bd_id (y : ℝ) : bd (yp y) (yq y) (yl y) = ydPoly y := by
  unfold bd ydPoly yp yq yl mm kk gg dd ee ff
  ring
noncomputable def yPoly (y : ℝ) :=
  (-246871474248618154144057956147482949083533738078738886782818470581290695364960397713301572845617491348275778364172817608261757677842153489442823158316611651810496744942746139916731432444524057127799720731/23515072056887309014101318827150489256552659598423111431649780473647515876945341859260000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000) +
  (915476822039433807094166551618252606419997524202902408447112830536931141262980312766211333998378882028640085563385894602818258311722126734312499815760016182447238270361385960987769730213043524345857497396051/58787680142218272535253297067876223141381648996057778579124451184118789692363354648150000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000)*y +
  (8980463507431337185792506008675296750344923607645097095417696029471435268436802448044792937911373055858222224598781036571228595683857719407093814218170644870144283828230569833498151313658195226200267824081083/29393840071109136267626648533938111570690824498028889289562225592059394846181677324075000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000)*y^2 +
  (9603177190990485316918737188204748615377230298869768077534688164839679146845319732204895257609717196109292756731973075484552900350584832466488324459260904808042870659795555288168456196818671995193672126220271/11757536028443654507050659413575244628276329799211555715824890236823757938472670929630000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000)*y^3 +
  (1376671717826242144627564528743053515085105647998319934940946372816296444001177623065569007101712978899103921973560113024614852242436590398108921999964707875640424731045060191906146288595841141495476840314391/1469692003555456813381332426696905578534541224901444464478111279602969742309083866203750000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000)*y^4 +
  (2966702314971099220062898208149610886647875922420481634375467061076266658339305888427185657097636729561624863847799606624862109174988588907329825766195306151684629293144430151822823146850359508786071277233943/5878768014221827253525329706787622314138164899605777857912445118411878969236335464815000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000)*y^5 +
  (1556078915861936922030479071730029258070092498313616427382430222673206589442812883669291288680181439993701204682848224130073437190120439083901552542886817081408195204942071699533539777506178363831063459575653/14696920035554568133813324266969055785345412249014444644781112796029697423090838662037500000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000)*y^6 +
  (18144274420035822675697144965067936321935776547739270296517960041865224443719135131163945791971151803283316352550767595123136405939329860149443212892816846501779646651960694924512814656055754415305044331511/29393840071109136267626648533938111570690824498028889289562225592059394846181677324075000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000)*y^7 +
  (261343891154223172746805854917497045214155982224973608334159466064248516002120860687198191286804955790367117530645149116664186547071329506225549420073108542382031097011294420403268925686175779761677607/172904941594759625103686167846694773945240144106052289938601327012114087330480454847500000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000)*y^8 +
  (23196211380895826745297854234315626933365127369972456414543722853911760831397000917446894470932083328433787280750930906393778786258524573711057266097693137792471684372374373238930923892269655665574203/11757536028443654507050659413575244628276329799211555715824890236823757938472670929630000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000)*y^9 +
  (8494461469005626987347376549431096285134963439880764667085032189446317177338399979937449298977729108150023860828696820373253570170343470771483058698374314635023046546138188252654225598331637014503/5878768014221827253525329706787622314138164899605777857912445118411878969236335464815000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000)*y^10 +
  (33069714079826935443630082988650161921752908334583628097549263624046391376688959567564294281505062020821293585886587029909302594449650051850595997659385870174261663019622204346436954032427375111/58787680142218272535253297067876223141381648996057778579124451184118789692363354648150000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000)*y^11 +
  (667884782942646505720253170697252727847698006193039597823302208923602281408643638320129646012781355952436143250849371071806069658830192763884317906214724792036673741869545126854381575875207/7348460017777284066906662133484527892672706124507222322390556398014848711545419331018750000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000)*y^12
theorem y_id (y : ℝ) : yRH y = yPoly y := by
  unfold yRH bRH
  rw [ba_id,bb_id,bc_id,bd_id]
  unfold yPoly yaPoly ybPoly ycPoly ydPoly
  ring
theorem y_lt {x y : ℝ} (hx : 0 ≤ x) (h : x < y) : yRH x < yRH y := by
  rw [y_id,y_id]
  unfold yPoly
  linarith only [h,pow_le_pow_left₀ hx h.le 2,
    pow_le_pow_left₀ hx h.le 3,
    pow_le_pow_left₀ hx h.le 4,
    pow_le_pow_left₀ hx h.le 5,
    pow_le_pow_left₀ hx h.le 6,
    pow_le_pow_left₀ hx h.le 7,
    pow_le_pow_left₀ hx h.le 8,
    pow_le_pow_left₀ hx h.le 9,
    pow_le_pow_left₀ hx h.le 10,
    pow_le_pow_left₀ hx h.le 11,
    pow_le_pow_left₀ hx h.le 12]

noncomputable def blo : ℝ := 878642310083113715888022/1000000000000000000000000
noncomputable def bhi : ℝ := 878642310083113715888023/1000000000000000000000000
theorem ylo_sign : 0 < yRH (yb blo) := by
  rw [y_id]
  norm_num [yb,blo,yPoly]
theorem yhi_sign : yRH (yb bhi) < 0 := by
  rw [y_id]
  norm_num [yb,bhi,yPoly]
end AGlob

/- Branch -/
namespace AGlob
set_option maxHeartbeats 1500000

theorem lw_mono {a b : ℝ} (ha : 0 ≤ a) (h : a ≤ b) : lw a ≤ lw b :=
  add_le_add (add_le_add le_rfl (mul_le_mul_of_nonneg_left h
    (mul_pos gg_pos (add_pos zero_lt_one kk_pos)).le)) (mul_le_mul h h ha (ha.trans h))
theorem nw_pos {b : ℝ} (hb : 0 ≤ b) (h : b < 1) : 0 < nw b :=
  div_pos (mul_pos (mul_pos (mul_pos ff_pos mm_pos) (gd_pos h.le)) (sub_pos.mpr h)) (lw_pos hb)
theorem nw_anti {a b : ℝ} (ha : 0 ≤ a) (hab : a < b) (hb : b ≤ 1) :
    nw b < nw a := by
  have hp := mul_pos ff_pos mm_pos
  have ha1 := hab.trans_le hb
  have h1 := mul_le_mul_of_nonneg_right
    (mul_le_mul_of_nonneg_left (sub_le_sub_left (mul_le_mul_of_nonneg_left hab.le dd_pos.le) gg)
      hp.le) (sub_nonneg.mpr hb)
  have he := mul_pos hp (gd_pos ha1.le)
  have h2 := mul_lt_mul_of_pos_left (sub_lt_sub_left hab 1) he
  exact lt_of_lt_of_le (div_lt_div_of_pos_right (lt_of_le_of_lt h1 h2) (lw_pos (ha.trans hab.le)))
    (div_le_div_of_nonneg_left (mul_pos he (sub_pos.mpr ha1)).le (lw_pos ha) (lw_mono ha hab.le))
theorem nw_zero : nw 0 = ff := by
  have hm := mm_pos.ne'
  have hg := gg_pos.ne'
  simp [nw,lw]
  field_simp
theorem nw_one : nw 1 = 0 := by simp [nw]
theorem nw_lt {b : ℝ} (hb : 0 < b) (h : b ≤ 1) : nw b < ff :=
  (nw_anti le_rfl hb h).trans_eq nw_zero
theorem ell_mono {a b : ℝ} (ha : 0 ≤ a) (hab : a ≤ b) (hb : b ≤ 1) : ell a ≤ ell b := by
  rcases hab.eq_or_lt with rfl|hs
  · exact le_rfl
  rw [ell_n ha,ell_n (ha.trans hab)]
  exact sub_le_sub_left (div_le_div_of_nonneg_right (nw_anti ha hs hb).le ff_pos.le) _
theorem ell_le {b : ℝ} (hb : 0 ≤ b) (hb' : b ≤ 1) : ell b ≤ 1 := by
  apply (ell_mono hb hb' le_rfl).trans
  rw [ell_n zero_le_one,nw_one]
  simp
theorem aw_mono {a b : ℝ} (ha : 0 ≤ a) (hab : a ≤ b) (hb : b ≤ 1) : aw a ≤ aw b := by
  have c := add_pos (mul_pos dd_pos (add_pos zero_lt_one kk_pos)) zero_lt_one
  exact div_le_div₀ (cw_pos (ha.trans hab)).le
    (add_le_add le_rfl (mul_le_mul_of_nonneg_left hab c.le)) (gd_pos hb)
    (sub_le_sub_left (mul_le_mul_of_nonneg_left hab dd_pos.le) _)
theorem yb_nn {b : ℝ} (hb : 0 < b) (hb' : b ≤ 1) : 0 ≤ yb b := by
  unfold yb
  apply sub_nonneg.mpr
  simpa using (inv_le_inv₀ zero_lt_one hb).mpr hb'
theorem yb_anti {a b : ℝ} (ha : 0 < a) (hab : a < b) : yb b < yb a :=
  sub_lt_sub_right ((inv_lt_inv₀ (ha.trans hab) ha).mpr hab) _
theorem y_zero {b : ℝ} (hb : 0 < b) :
    yRH (yb b) = 0 ↔ rh (pw b) (qw b) = 0 := by
  rw [yRH_id hb, mul_eq_zero]
  have h : (lw b/b^2)^6 ≠ 0 := pow_ne_zero 6 (div_ne_zero (lw_pos hb.le).ne' (pow_ne_zero 2 hb.ne'))
  exact or_iff_right h
theorem rh_order {a b : ℝ} (ha : 0 < a) (hab : a < b) (hb : b ≤ 1)
    (he : rh (pw a) (qw a) = 0) : rh (pw b) (qw b) ≠ 0 := by
  have h := y_lt (yb_nn (ha.trans hab) hb) (yb_anti ha hab)
  rw [(y_zero ha).mpr he] at h
  exact fun e => h.ne ((y_zero (ha.trans hab)).mpr e)
theorem in_iB {B : ℝ} (h : blo ≤ B) (k : B ≤ bhi) : iB.holds B := by
  unfold blo at h
  unfold bhi at k
  norm_num [iB,IB.holds,baseS]
  constructor <;> linarith
theorem n0_box {B : ℝ} (h : blo ≤ B) (k : B ≤ bhi) :
    819194611143281390411/1000000000000000000000000 < nw B ∧
    nw B < 819194611143281390412/1000000000000000000000000 := by
  have a : 0 < blo := by norm_num [blo]
  have b : bhi ≤ 1 := by norm_num [bhi]
  have f {x y : ℝ} (hx : 0 ≤ x) (hxy : x ≤ y) (hy : y ≤ 1) : nw y ≤ nw x := by
    rcases hxy.eq_or_lt with rfl|hs
    · exact le_rfl
    · exact (nw_anti hx hs hy).le
  constructor
  · apply lt_of_lt_of_le _ (f (a.le.trans h) k b)
    norm_num [nw,bhi,lw,mm,kk,gg,ff,dd,ee]
  · apply lt_of_le_of_lt (f a.le h (k.trans b))
    norm_num [nw,blo,lw,mm,kk,gg,ff,dd,ee]
end AGlob

/- Threshold -/
namespace AGlob
set_option maxHeartbeats 3000000
open Set

theorem y_cont : Continuous yRH := by
  have E : yRH = yPoly := funext y_id
  rw [E]
  unfold yPoly
  fun_prop

theorem threshold_exists : ∃ A : Basis4, Exact4 A ∧ rh (pw A.B) (qw A.B) = 0 ∧
    819194611143281390411/1000000000000000000000000 < nw A.B ∧
    nw A.B < 819194611143281390412/1000000000000000000000000 := by
  have ha : 0 < blo := by norm_num [blo]
  have e : blo ≤ bhi := by norm_num [blo,bhi]
  have hy : ContinuousOn yb (Icc blo bhi) :=
    (continuousOn_id.inv₀ (fun _ hx => (lt_of_lt_of_le ha hx.1).ne')).sub continuousOn_const
  have ht : ContinuousOn (fun b => yRH (yb b)) (Icc blo bhi) := y_cont.comp_continuousOn hy
  obtain ⟨B,hB,hz⟩ := intermediate_value_Icc' e ht
    (show (0:ℝ) ∈ Icc (yRH (yb bhi)) (yRH (yb blo)) from ⟨yhi_sign.le,ylo_sign.le⟩)
  have he := (y_zero (ha.trans_le hB.1)).mp hz
  obtain ⟨A,rfl,ha⟩ := construct_frame (in_iB hB.1 hB.2) he
    (fun a h => ⟨√a, Real.sqrt_nonneg _, Real.sq_sqrt h.le⟩)
  exact ⟨A,ha,he,n0_box hB.1 hB.2⟩

theorem nw_cover {N : ℝ} (hN : 0 < N) (hn : N < ff) :
    ∃ b, 0 < b ∧ b < 1 ∧ nw b = N := by
  have hc : ContinuousOn nw (Icc 0 1) := by
    change ContinuousOn ((fun b => ff*mm*(gg-dd*b)*(1-b)) / lw) (Icc 0 1)
    apply ContinuousOn.div
    · fun_prop
    · unfold lw
      fun_prop
    · exact fun b h => (lw_pos h.1).ne'
  obtain ⟨b,hb,h⟩ := intermediate_value_Icc' zero_le_one hc
    (show N ∈ Icc (nw 1) (nw 0) by rw [nw_one,nw_zero]; exact ⟨hN.le,hn.le⟩)
  refine ⟨b,lt_of_le_of_ne hb.1 ?_,lt_of_le_of_ne hb.2 ?_,h⟩
  · intro e
    rw [← e,nw_zero] at h
    exact hn.ne h.symm
  · intro e
    rw [e,nw_one] at h
    exact hN.ne h

theorem nw_comparison {a b : ℝ} (ha : 0 ≤ a) (hb : b ≤ 1) (h : nw b ≥ nw a) : b ≤ a :=
  le_of_not_gt (fun e => (nw_anti ha e hb).not_ge h)
end AGlob

/- SeriesA -/
namespace AGlob
open Finset
set_option maxHeartbeats 1500000

abbrev Seq4 := ℕ → ℝ
def Positive4 (a : Seq4) := ∀ j, 0 ≤ a j
noncomputable def pv (w : Seq4) (n : ℕ) (x : ℝ) :=
  ∑ j ∈ range (n+1), w j*x^j
noncomputable def seqD (w : Seq4) : Seq4 := fun j => (j:ℝ)*w j
noncomputable def pdv (w : Seq4) := pv (seqD w)
noncomputable def cnv (w z : Seq4) (i : ℕ) :=
  ∑ j ∈ range (i+1), (j:ℝ)*w j*z (i-j)

theorem pos_d {a : Seq4} (ha : Positive4 a) : Positive4 (seqD a) :=
  fun i => mul_nonneg (Nat.cast_nonneg _) (ha i)
theorem pv_nn {a : Seq4} (ha : Positive4 a) (n : ℕ) {x : ℝ} (hx : 0 ≤ x) :
    0 ≤ pv a n x :=
  sum_nonneg (fun i _ => mul_nonneg (ha i) (pow_nonneg hx i))
theorem pv_inc {a : Seq4} (ha : Positive4 a) (n : ℕ) {x y : ℝ}
    (hx : 0 ≤ x) (hxy : x ≤ y) : pv a n x ≤ pv a n y :=
  sum_le_sum (fun i _ => mul_le_mul_of_nonneg_left (pow_le_pow_left₀ hx hxy i) (ha i))
theorem pv_mono {a : Seq4} (ha : Positive4 a) (n : ℕ) {x : ℝ} (hx : 0 ≤ x) :
    pv a n x ≤ pv a (n+1) x := by
  unfold pv
  rw [sum_range_succ _ (n+1)]
  exact le_add_of_nonneg_right (mul_nonneg (ha _) (pow_nonneg hx _))

theorem cnv_le {w z : Seq4} (hw : Positive4 w) (hz : Positive4 z)
    (n : ℕ) {x : ℝ} (hx : 0 ≤ x) :
    pv (cnv w z) (n+1) x ≤ pdv w (n+1) x * pv z n x := by
  let f (i : ℕ) := (i:ℝ)*w i*x^i
  let g (i : ℕ) := z i*x^i
  have E (i : ℕ) : cnv w z i * x^i = ∑ j ∈ range (i+1), f j*g (i-j) := by
    unfold cnv
    rw [sum_mul]
    apply sum_congr rfl
    intro j hj
    have hji := Nat.le_of_lt_succ (mem_range.mp hj)
    have h : x^j * x^(i-j) = x^i := by rw [← pow_add,Nat.add_sub_of_le hji]
    unfold f g
    linear_combination -((j:ℝ)*w j*z (i-j)) * h
  change (∑ i ∈ range (n+2), cnv w z i*x^i) ≤
    (∑ i ∈ range (n+2), f i) * ∑ i ∈ range (n+1), g i
  simp_rw [E]
  rw [sum_range_diag_flip (n+2) (fun i j => f i*g j),sum_mul]
  apply sum_le_sum
  intro i _
  by_cases he : i = 0
  · simp [he,f]
  rw [← mul_sum]
  apply mul_le_mul_of_nonneg_left _ (mul_nonneg (mul_nonneg (Nat.cast_nonneg _) (hw i))
    (pow_nonneg hx _))
  exact sum_le_sum_of_subset_of_nonneg (range_mono (by omega))
    (fun j _ _ => mul_nonneg (hz j) (pow_nonneg hx _))

theorem pv_zero (w : Seq4) (x : ℝ) : pv w 0 x = w 0 := by simp [pv]
theorem pdv_zero (w : Seq4) (x : ℝ) : pdv w 0 x = 0 := by simp [pdv,pv,seqD]
theorem pv_shift (w : Seq4) (n : ℕ) (x : ℝ) :
    pv w (n+1) x = x*pv (fun i => w (i+1)) n x + w 0 := by
  unfold pv
  rw [sum_range_succ' _ (n+1),mul_sum,pow_zero,mul_one]
  congr 1
  apply sum_congr rfl
  intro j _
  rw [pow_succ]
  ring

theorem pv_distrib (w z : Seq4) (n : ℕ) (x a b : ℝ) :
    pv (fun i => a*w i+b*z i) n x = a*pv w n x+b*pv z n x := by
  unfold pv
  rw [mul_sum,mul_sum,← sum_add_distrib]
  apply sum_congr rfl
  intro j _
  ring

theorem pv_step {w z : Seq4} (hw : Positive4 w) (hz : Positive4 z)
    (u : Seq4) {a l q : ℝ} (hq : 0 ≤ q) {n : ℕ}
    (h : ∀ i, i ≤ n → (a+(↑(i+1 : ℕ):ℝ)*l)*w (i+1) ≤ u i+q*cnv w z (i+1))
    {x : ℝ} (hx : 0 ≤ x) :
    a * pv w (n+1) x + l * pdv w (n+1) x ≤
    a * w 0 + x * pv u n x + q * (pdv w (n+1) x * pv z n x) := by
  have k : pv (fun j => a*w (j+1)+l*seqD w (j+1)) n x ≤
      pv (fun i => 1*u i + q*cnv w z (i+1)) n x := by
    apply sum_le_sum
    intro j hj
    apply mul_le_mul_of_nonneg_right _ (pow_nonneg hx _)
    unfold seqD
    linear_combination h j (Nat.le_of_lt_succ (mem_range.mp hj))
  rw [pv_distrib (fun i => w (i+1)) (fun i => seqD w (i+1)),pv_distrib u
    (fun i => cnv w z (i+1))] at k
  have low := mul_le_mul_of_nonneg_left k hx
  have high := mul_le_mul_of_nonneg_left (cnv_le hw hz n hx) hq
  have ha := pv_shift w n x
  have hb := pv_shift (seqD w) n x
  have hc := pv_shift (cnv w z) n x
  have hz0 : seqD w 0 = 0 := by simp [seqD]
  have hw0 : cnv w z 0 = 0 := by simp [cnv]
  rw [hz0] at hb
  rw [hw0] at hc
  unfold pdv at high ⊢
  linear_combination low + high + a*ha + l*hb - q*hc
end AGlob

/- Barrier -/
namespace AGlob
set_option maxHeartbeats 1500000
noncomputable def cap : ℝ := 17/10
theorem cap_pos : 0 < cap := by norm_num [cap]
theorem one_lt_cap : 1 < cap := by norm_num [cap]

structure Bar where
  n : ℕ
  h : Seq4
  z : Seq4
  r : Seq4
  q : ℝ
  p : ℝ
  l : ℝ
  c : ℝ
  v : ℝ

def StreamOK (t : Bar) (u : Seq4) (a : ℝ) :=
  u 0 = 0 ∧ Positive4 u ∧
  ∀ i, i < t.n → (a+(↑(i+1 : ℕ):ℝ)*t.l)*u (i+1) ≤
    a*t.h i + t.p*((i:ℝ)*u i) + t.q*cnv u t.z (i+1)
structure StepOK (t : Bar) : Prop where
  h0 : (dd+t.l)*t.h 0 ≤ t.c
  hnn : Positive4 t.h
  qnn : 0 ≤ t.q
  pnn : 0 ≤ t.p
  vnn : 0 ≤ t.v
  sz : StreamOK t t.z ee
  sr : StreamOK t t.r ff
  hh : ∀ i, i < t.n → (dd+t.l+(↑(i+1 : ℕ):ℝ)*t.l)*t.h (i+1) ≤
    t.v*t.r (i+1) + t.p*((↑(i+1 : ℕ):ℝ)*t.h i) + t.q*cnv t.h t.z (i+1)

noncomputable def zrhs (a b : ℝ) :=
  (gg*a*(53/25)*(1+ee)+(dd+1)*(1+(17/10)*b))*cap

structure BarOK (t : Bar) (b : ℝ) : Prop extends StepOK t where
  lowq : t.q ≤ qw b
  lowp : t.p ≤ pw b*cap
  highl : ell b ≤ t.l
  lowc : t.c ≤ (dd+qw b)*(1-b)*cap
  lowv : t.v ≤ (dd+qw b)*b*cap
  cut : 1+kk+mm < aw b*(cap-1)+pv t.z t.n 1
  zcut : zrhs (aw b) b < (dd-ee)*10 + 50*qw b

theorem filter_bound {t : Bar} (h : StepOK t) {u : Seq4} {a : ℝ} (s : StreamOK t u a)
    {n : ℕ} (hn : n < t.n) {x : ℝ} (hx : 0 ≤ x) :
    a * pv u (n+1) x + pdv u (n+1) x * (t.l-t.p*x-t.q*pv t.z n x) ≤
      a*x*pv t.h n x := by
  obtain ⟨hu,hw,he⟩ := s
  have r := pv_step hw h.sz.2.1 (fun i => a*t.h i+t.p*seqD u i)
    (a:=a) (l:=t.l) h.qnn (n:=n) (fun i hi => he i (lt_of_le_of_lt hi hn)) hx
  rw [pv_distrib t.h (seqD u),hu] at r
  have e := mul_le_mul_of_nonneg_left (pv_mono (pos_d hw) n hx) (mul_nonneg h.pnn hx)
  unfold pdv at r ⊢
  linear_combination r + e

theorem h_bound {t : Bar} (h : StepOK t)
    {n : ℕ} (hn : n < t.n) {x : ℝ} (hx : 0 ≤ x) :
    (dd+t.l-t.p*x)*pv t.h (n+1) x + pdv t.h (n+1) x*(t.l-t.p*x-t.q*pv t.z n x) ≤
      t.c+t.v*pv t.r (n+1) x := by
  have r := pv_step h.hnn h.sz.2.1
    (fun i => t.v*t.r (i+1)+t.p*((↑(i+1 : ℕ):ℝ)*t.h i))
    (a:=dd+t.l) (l:=t.l) h.qnn (n:=n)
    (fun i hi => h.hh i (lt_of_le_of_lt hi hn)) hx
  have f : (fun i => (↑(i+1 : ℕ):ℝ)*t.h i) =
      fun i => (1:ℝ)*t.h i+1*seqD t.h i := by
    funext j
    simp [seqD,add_mul,add_comm]
  rw [pv_distrib (fun i => t.r (i+1)) (fun i => (↑(i+1 : ℕ):ℝ)*t.h i),
    f,pv_distrib t.h (seqD t.h)] at r
  have e := pv_shift t.r n x
  rw [h.sr.1] at e
  have a := mul_le_mul_of_nonneg_left (pv_mono h.hnn n hx) (mul_nonneg h.pnn hx)
  have b := mul_le_mul_of_nonneg_left (pv_mono (pos_d h.hnn) n hx) (mul_nonneg h.pnn hx)
  unfold pdv at r ⊢
  linear_combination r + h.h0 + a + b - t.v*e
end AGlob

/- BInt -/
namespace AGlob
open Finset
set_option maxHeartbeats 1500000
def nb : ℕ := 10000000000
def nd : ℕ := 32258100000
def neA : ℕ := 11290300000
def nfA : ℕ := 74193500000
noncomputable def rn (a : ℕ) := (a:ℝ)/(nb:ℝ)
theorem nb_pos : 0 < (nb:ℝ) := by norm_num [nb]
theorem rn_nonneg (a : ℕ) : 0 ≤ rn a := div_nonneg (Nat.cast_nonneg _) nb_pos.le
theorem rn_zero : rn 0 = 0 := by simp [rn]
theorem rn_add (a b : ℕ) : rn (a+b) = rn a+rn b := by simp [rn,add_div]
theorem rn_d : rn nd = dd := by norm_num [rn,dd,nb,nd]
theorem rn_e : rn neA = ee := by norm_num [rn,ee,nb,neA]
theorem rn_f : rn nfA = ff := by norm_num [rn,ff,nb,nfA]

def atN (u : List ℕ) (i : ℕ) := u.getD i 0
noncomputable def nseq (u : List ℕ) : Seq4 := fun i => rn (atN u i)
theorem nseq_nn (u : List ℕ) : Positive4 (nseq u) := fun _ => rn_nonneg _
def nsum (f : ℕ → ℕ) : ℕ → ℕ
  | 0 => 0
  | n+1 => nsum f n+f n
theorem nsum_eq (f : ℕ → ℕ) (n : ℕ) :
    (nsum f n:ℝ) = ∑ j ∈ range n, (f j:ℝ) := by
  induction n with
  | zero => simp [nsum]
  | succ n ih => rw [nsum,Nat.cast_add,ih,sum_range_succ]

def nconv (w z : List ℕ) (i : ℕ) :=
  nsum (fun j => j * atN w j * atN z (i-j)) (i+1)
theorem nconv_eq (w z : List ℕ) (i : ℕ) :
    cnv (nseq w) (nseq z) i = (nconv w z i:ℝ)/ (nb:ℝ)^2 := by
  unfold nconv cnv
  rw [nsum_eq, div_eq_mul_inv,sum_mul]
  apply sum_congr rfl
  intro j _
  simp only [nseq,rn,Nat.cast_mul]
  ring

def nsAt (w : List ℕ) (n : ℕ) := nsum (atN w) (n+1)
theorem nsAt_eq (w : List ℕ) (n : ℕ) :
    pv (nseq w) n 1 = rn (nsAt w n) := by
  unfold pv rn nsAt
  rw [nsum_eq,div_eq_mul_inv,sum_mul]
  simp [nseq,rn, div_eq_mul_inv]

def checkRow (a l i v u x p j y q conv : ℕ) : Bool :=
  decide ((a+i*l)*v*nb ≤ (u*x+p*j*y)*nb+q*conv)
theorem row_good {a l i v u x p j y q conv : ℕ}
    (h : checkRow a l i v u x p j y q conv = true) :
    (rn a+i*rn l)*rn v ≤ rn u*rn x+rn p*((j:ℝ)*rn y)+rn q*((conv:ℝ)/(nb:ℝ)^2) := by
  simp only [checkRow,decide_eq_true_eq] at h
  have he : ((a:ℝ)+(i:ℝ)*l)*v*nb ≤ (u*(x:ℝ)+p*j*(y:ℝ))*nb+q*(conv:ℝ) := by
    exact_mod_cast h
  unfold rn
  have hb := nb_pos
  field_simp
  linarith only [he]
structure Tile where
  n : ℕ
  h : List ℕ
  z : List ℕ
  r : List ℕ
  q : ℕ
  p : ℕ
  l : ℕ
  c : ℕ
  v : ℕ
noncomputable def Tile.bar (t : Tile) : Bar :=
  ⟨t.n,nseq t.h,nseq t.z,nseq t.r,rn t.q,rn t.p,rn t.l,rn t.c,rn t.v⟩
def testFlow (t : Tile) (u : List ℕ) (a i : ℕ) : Bool :=
  checkRow a t.l (i+1) (atN u (i+1)) a (atN t.h i) t.p i (atN u i)
    t.q (nconv u t.z (i+1))
def testH (t : Tile) (i : ℕ) : Bool :=
  checkRow (nd+t.l) t.l (i+1) (atN t.h (i+1)) t.v (atN t.r (i+1))
    t.p (i+1) (atN t.h i) t.q (nconv t.h t.z (i+1))
def every4 (f : ℕ → Bool) : ℕ → Bool
  | 0 => true
  | n+1 => every4 f n && f n
theorem every4_ok {f : ℕ → Bool} {n : ℕ} (h : every4 f n = true) :
    ∀ i, i < n → f i = true := by
  induction n with
  | zero => simp
  | succ n ih =>
    rw [every4,Bool.and_eq_true] at h
    intro i hi
    rcases (Nat.lt_succ_iff.mp hi).eq_or_lt with rfl|e
    · exact h.2
    · exact ih h.1 i e

def checkTile (t : Tile) : Bool :=
  decide ((nd+t.l)*atN t.h 0 ≤ t.c*nb) &&
  (atN t.z 0 == 0) && (atN t.r 0 == 0) &&
  every4 (testFlow t t.z neA) t.n && every4 (testFlow t t.r nfA) t.n &&
  every4 (testH t) t.n

theorem testFlow_ok {t : Tile} {u : List ℕ} {a : ℕ} (hz : atN u 0 = 0)
    (h : every4 (testFlow t u a) t.n = true) : StreamOK t.bar (nseq u) (rn a) := by
  refine ⟨?_,nseq_nn _,?_⟩
  · unfold nseq
    rw [hz,rn_zero]
  · intro j hj
    have e := row_good (every4_ok h j hj)
    rw [← nconv_eq] at e
    exact e

theorem checkTile_ok {t : Tile} (h : checkTile t = true) : StepOK t.bar := by
  simp only [checkTile,Bool.and_eq_true,beq_iff_eq,decide_eq_true_eq] at h
  obtain ⟨⟨⟨⟨⟨h0,hz⟩,hr⟩,hs⟩,hu⟩,hh⟩ := h
  refine ⟨?_,nseq_nn _,rn_nonneg _,rn_nonneg _,rn_nonneg _,?_,?_,?_⟩
  · change (dd+rn t.l)*rn (atN t.h 0) ≤ rn t.c
    rw [← rn_d,← rn_add]
    have e : (↑(nd+t.l : ℕ):ℝ)*atN t.h 0 ≤ (t.c:ℝ)*nb := by exact_mod_cast h0
    unfold rn
    have hb := nb_pos
    field_simp
    simpa only [mul_comm (nb:ℝ)] using e
  · rw [← rn_e]
    exact testFlow_ok hz hs
  · rw [← rn_f]
    exact testFlow_ok hr hu
  · intro i hi
    have e := row_good (every4_ok hh i hi)
    rw [← nconv_eq,rn_add,rn_d] at e
    exact e
end AGlob

/- BTile -/
namespace AGlob
set_option maxHeartbeats 1500000

noncomputable def lowerQ (a h : ℝ) :=
  a*(gg-dd*h)/(gg*mm+gg*(1+kk)*a+a*h)
theorem lowerQ_le {a b h : ℝ} (ha : 0 ≤ a) (hab : a ≤ b) (hbh : b ≤ h) (hh : h ≤ 1) :
    lowerQ a h ≤ qw b := by
  have hb := ha.trans hab
  have he := mul_pos gg_pos mm_pos
  have ht := mul_pos gg_pos (add_pos zero_lt_one kk_pos)
  have hc := add_pos_of_pos_of_nonneg (add_pos_of_pos_of_nonneg he (mul_nonneg ht.le ha))
    (mul_nonneg ha (hb.trans hbh))
  unfold lowerQ qw
  rw [div_le_div_iff₀ hc (lw_pos hb)]
  have heq : a*lw b ≤ b*(gg*mm+gg*(1+kk)*a+a*h) := by
    unfold lw
    linear_combination (mul_le_mul_of_nonneg_left hab he.le) + (mul_le_mul_of_nonneg_left hbh (mul_nonneg ha hb))
  have d1 := mul_le_mul_of_nonneg_right heq (gd_pos hh).le
  have d2 := mul_le_mul_of_nonneg_left
    (sub_le_sub_left (mul_le_mul_of_nonneg_left hbh dd_pos.le) gg)
    (mul_nonneg hb hc.le)
  linarith only [d1,d2]

structure Fits (t : Tile) (a h : ℝ) (s : ℕ) : Prop where
  low : 0 ≤ a
  high : h ≤ 1
  qa : rn t.q ≤ lowerQ a h
  pa : rn t.p ≤ aw a*rn t.q*cap
  la : ell h ≤ rn t.l
  ca : rn t.c ≤ (dd+rn t.q)*(1-h)*cap
  va : rn t.v ≤ (dd+rn t.q)*a*cap
  xa : 1+kk+mm < aw a*(cap-1)+rn s
  za : zrhs (aw h) h < (dd-ee)*10 + 50*rn t.q

theorem zrhs_mono {a h : ℝ} (ha : 0 ≤ a) (hah : a ≤ h) (hh : h ≤ 1) :
    zrhs (aw a) a ≤ zrhs (aw h) h := by
  unfold zrhs
  apply mul_le_mul_of_nonneg_right _ cap_pos.le
  apply add_le_add
  · exact mul_le_mul_of_nonneg_right (mul_le_mul_of_nonneg_right
      (mul_le_mul_of_nonneg_left (aw_mono ha hah hh) gg_pos.le) (by norm_num))
      (add_pos zero_lt_one ee_pos).le
  · exact mul_le_mul_of_nonneg_left (add_le_add le_rfl
      (mul_le_mul_of_nonneg_left hah (by norm_num))) (add_pos dd_pos zero_lt_one).le

theorem fits_bar {t : Tile} {a b h : ℝ} {s : ℕ}
    (ht : checkTile t = true) (hs : nsAt t.z t.n = s)
    (hf : Fits t a h s) (h1 : a ≤ b) (h2 : b ≤ h) : BarOK t.bar b := by
  have hb := hf.low.trans h1
  have hb' := h2.trans hf.high
  have hq := hf.qa.trans (lowerQ_le hf.low h1 h2 hf.high)
  have hD : dd + rn t.q ≤ dd + qw b := add_le_add le_rfl hq
  have hDp := (add_pos_of_pos_of_nonneg dd_pos ((rn_nonneg _).trans hq)).le
  refine ⟨checkTile_ok ht,hq,?_,(ell_mono hb h2 hf.high).trans hf.la,?_,?_,?_,?_⟩
  · apply le_trans hf.pa
    rw [← aq_rel hb']
    exact mul_le_mul_of_nonneg_right
      (mul_le_mul (aw_mono hf.low h1 hb') hq (rn_nonneg _) (aw_pos hb hb').le) cap_pos.le
  · exact hf.ca.trans (mul_le_mul_of_nonneg_right
      (mul_le_mul hD (sub_le_sub_left h2 1) (sub_nonneg.mpr hf.high) hDp) cap_pos.le)
  · exact hf.va.trans (mul_le_mul_of_nonneg_right (mul_le_mul hD h1 hf.low hDp) cap_pos.le)
  · change 1+kk+mm < aw b*(cap-1)+pv (nseq t.z) t.n 1
    rw [nsAt_eq,hs]
    exact lt_of_lt_of_le hf.xa (add_le_add
      (mul_le_mul_of_nonneg_right (aw_mono hf.low h1 hb') (sub_nonneg.mpr one_lt_cap.le)) le_rfl)
  · exact lt_of_le_of_lt (zrhs_mono hb h2 hf.high) (lt_of_lt_of_le hf.za
      (add_le_add le_rfl (mul_le_mul_of_nonneg_left hq (by norm_num))))
end AGlob

/- TileData -/
namespace AGlob
set_option maxHeartbeats 6000000
set_option maxRecDepth 8192

def tile0 : Tile := ⟨1,
  [14690302444, 0],
  [0, 10162209486],
  [0, 13757466488],
  0,0,5030749266,54778447353,0⟩
theorem tile0_ok : checkTile tile0 = true := by decide +kernel
theorem tile0_sum : nsAt tile0.z tile0.n = 10162209486 := by decide +kernel
theorem tile0_fit : Fits tile0 (0/10000) (11/10000) 10162209486 := by
  constructor <;> norm_num [tile0,rn,nb,lowerQ,zrhs,cap,aw,cw,ell,pw,qw,lw,mm,kk,gg,dd,ee,ff]

def tile1 : Tile := ⟨5,
  [15045629994, 19914235, 2084824, 542412, 200896, 89065],
  [0, 8261428674, 1153769568, 366823589, 153171352, 73383703],
  [0, 13374327210, 612885019, 126949383, 42948169, 18215879],
  5003879977,5300042,9271479688,62483868983,69679902⟩
theorem tile1_ok : checkTile tile1 = true := by decide +kernel
theorem tile1_sum : nsAt tile1.z tile1.n = 10008576886 := by decide +kernel
theorem tile1_fit : Fits tile1 (11/10000) (136/10000) 10008576886 := by
  constructor <;> norm_num [tile1,rn,nb,lowerQ,zrhs,cap,aw,cw,ell,pw,qw,lw,mm,kk,gg,dd,ee,ff]

def tile2 : Tile := ⟨5,
  [13338097558, 231129086, 38122280, 14632132, 7884415, 5058940],
  [0, 7087538754, 1500455166, 690106490, 415814755, 287112924],
  [0, 11759883072, 961718343, 290054933, 141105466, 85930382],
  8703710278,69083973,9957008563,56306923644,947037053⟩
theorem tile2_ok : checkTile tile2 = true := by decide +kernel
theorem tile2_sum : nsAt tile2.z tile2.n = 9981028089 := by decide +kernel
theorem tile2_fit : Fits tile2 (136/10000) (1914/10000) 9981028089 := by
  constructor <;> norm_num [tile2,rn,nb,lowerQ,zrhs,cap,aw,cw,ell,pw,qw,lw,mm,kk,gg,dd,ee,ff]

def tile3 : Tile := ⟨5,
  [10365940972, 2528955224, 824011465, 391933127, 239151606, 168864817],
  [0, 5501263780, 1934770896, 996735254, 647512067, 479141836],
  [0, 9136491624, 2555745035, 1020929781, 556714816, 366939393],
  8783151453,971244339,9983826822,43787732000,13354002397⟩
theorem tile3_ok : checkTile tile3 = true := by decide +kernel
theorem tile3_sum : nsAt tile3.z tile3.n = 9559423833 := by decide +kernel
theorem tile3_fit : Fits tile3 (1914/10000) (3724/10000) 9559423833 := by
  constructor <;> norm_num [tile3,rn,nb,lowerQ,zrhs,cap,aw,cw,ell,pw,qw,lw,mm,kk,gg,dd,ee,ff]

def tile4 : Tile := ⟨6,
  [7703411021, 3616868810, 1750403350, 983959244, 645828951, 475593511, 378847787],
  [0, 4086696286, 1996420363, 1155192597, 780563902, 588892138, 478287105],
  [0, 6789100433, 3230425440, 1683028086, 1024740384, 713867980, 547002933],
  8338241714,1878016189,9991883789,32546899078,25700732012⟩
theorem tile4_ok : checkTile tile4 = true := by decide +kernel
theorem tile4_sum : nsAt tile4.z tile4.n = 9086052391 := by decide +kernel
theorem tile4_fit : Fits tile4 (3724/10000) (5284/10000) 9086052391 := by
  constructor <;> norm_num [tile4,rn,nb,lowerQ,zrhs,cap,aw,cw,ell,pw,qw,lw,mm,kk,gg,dd,ee,ff]

def tile5 : Tile := ⟨7,
  [5712037354, 3775133457, 2355847567, 1530701683, 1077886152, 822709967, 669958016, 572647785],
  [0, 3029783652, 1855410613, 1210730424, 862097986, 665682270, 547637727, 472122068],
  [0, 5033879668, 3245817467, 2066504231, 1397991728, 1025812937, 809353830, 675419715],
  7994859682,2665996060,9995251294,24135272095,36158428623⟩
theorem tile5_ok : checkTile tile5 = true := by decide +kernel
theorem tile5_sum : nsAt tile5.z tile5.n = 8643464740 := by decide +kernel
theorem tile5_fit : Fits tile5 (5284/10000) (6473/10000) 8643464740 := by
  constructor <;> norm_num [tile5,rn,nb,lowerQ,zrhs,cap,aw,cw,ell,pw,qw,lw,mm,kk,gg,dd,ee,ff]

def tile6 : Tile := ⟨8,
  [4369731912, 3519829854, 2581078642, 1868689964, 1398210322, 1100280474, 910108359, 785017787, 699918755],
  [0, 2317622915, 1646554976, 1182831725, 886480280, 700916066, 582811969, 505131685, 452269971],
  [0, 3850865433, 2980304302, 2175896693, 1602289131, 1230119353, 993120149, 839334528, 736287451],
  7761579842,3280020661,9996848944,18464279885,44038055894⟩
theorem tile6_ok : checkTile tile6 = true := by decide +kernel
theorem tile6_sum : nsAt tile6.z tile6.n = 8274619587 := by decide +kernel
theorem tile6_fit : Fits tile6 (6473/10000) (7286/10000) 8274619587 := by
  constructor <;> norm_num [tile6,rn,nb,lowerQ,zrhs,cap,aw,cw,ell,pw,qw,lw,mm,kk,gg,dd,ee,ff]

def tile7 : Tile := ⟨10,
  [3429753733, 3098402916, 2502073466, 1938697761, 1507227327, 1204379044, 997512429, 855434391, 755817805, 684270161, 631809180],
  [0, 1818999580, 1413704701, 1079756519, 836260726, 668681025, 555087420, 477270131, 422742033, 383582680, 354878721],
  [0, 3022468993, 2603767373, 2067025961, 1606479276, 1267054753, 1031419765, 869793076, 757503371, 677720133, 619744415],
  7597563457,3701553707,9997747005,14492714902,49366021871⟩
theorem tile7_ok : checkTile tile7 = true := by decide +kernel
theorem tile7_sum : nsAt tile7.z tile7.n = 8010963536 := by decide +kernel
theorem tile7_fit : Fits tile7 (7286/10000) (7861/10000) 8010963536 := by
  constructor <;> norm_num [tile7,rn,nb,lowerQ,zrhs,cap,aw,cw,ell,pw,qw,lw,mm,kk,gg,dd,ee,ff]

def tile8 : Tile := ⟨12,
  [2827360525, 2749737254, 2367683724, 1925499202, 1543403717, 1251688014, 1040459632, 889645707, 781142895, 701696397, 642371546, 597307181, 562646582],
  [0, 1499479951, 1238176981, 988931586, 787180358, 637251733, 529954262, 453718424, 398969632, 358904663, 328993009, 306277042, 288813890],
  [0, 2491595459, 2301688300, 1934923086, 1565492323, 1263468466, 1038086845, 875719963, 759213136, 674569750, 611919695, 564686781, 528546242],
  7492341104,4007136035,9998246410,11947392578,53121296978⟩
theorem tile8_ok : checkTile tile8 = true := by decide +kernel
theorem tile8_sum : nsAt tile8.z tile8.n = 7816651531 := by decide +kernel
theorem tile8_fit : Fits tile8 (7861/10000) (8232/10000) 7816651531 := by
  constructor <;> norm_num [tile8,rn,nb,lowerQ,zrhs,cap,aw,cw,ell,pw,qw,lw,mm,kk,gg,dd,ee,ff]

def tile9 : Tile := ⟨15,
  [2415161673, 2455885838, 2198472727, 1841063289, 1502523758, 1227364736, 1018971517, 865374700, 752356225, 668165785, 604298376, 554927184, 516121336, 485210179, 460344739, 440214757],
  [0, 1280853075, 1097207911, 900391893, 728280266, 592899577, 491868479, 417894909, 363614785, 323220330, 292584952, 268903690, 250290325, 235464805, 223541178, 213891642],
  [0, 2128339666, 2050942703, 1785070373, 1479629514, 1209717450, 997016368, 837717780, 720249305, 633203045, 567715672, 517527651, 478377375, 447377568, 422546883, 402496628],
  7420241419,4203261277,9998558459,10205666196,55527458115⟩
theorem tile9_ok : checkTile tile9 = true := by decide +kernel
theorem tile9_sum : nsAt tile9.z tile9.n = 7680907817 := by decide +kernel
theorem tile9_fit : Fits tile9 (8232/10000) (8487/10000) 7680907817 := by
  constructor <;> norm_num [tile9,rn,nb,lowerQ,zrhs,cap,aw,cw,ell,pw,qw,lw,mm,kk,gg,dd,ee,ff]

def tile10 : Tile := ⟨18,
  [2150853848, 2252719639, 2070174806, 1769494413, 1463683842, 1203337936, 999527893, 845736340, 730721219, 644066047, 577747957, 526056980, 485052045, 452022051, 425078912, 402881270, 384454894, 369077057, 356201357],
  [0, 1140670376, 1001809381, 837986070, 686152081, 561636449, 465808966, 394073818, 340617526, 300400804, 269637633, 245662102, 226642651, 211321658, 198823844, 188527506, 179981133, 172849790, 166880263],
  [0, 1895416510, 1878719851, 1674477373, 1412239625, 1166452006, 964808553, 809393496, 692463225, 604608310, 537847251, 486249325, 445649686, 413175776, 386838214, 365236930, 347365605, 332485085, 320041467],
  7374003040,4340493248,9998746955,9088830190,57180801945⟩
theorem tile10_ok : checkTile tile10 = true := by decide +kernel
theorem tile10_sum : nsAt tile10.z tile10.n = 7589482051 := by decide +kernel
theorem tile10_fit : Fits tile10 (8487/10000) (8651/10000) 7589482051 := by
  constructor <;> norm_num [tile10,rn,nb,lowerQ,zrhs,cap,aw,cw,ell,pw,qw,lw,mm,kk,gg,dd,ee,ff]

def tile11 : Tile := ⟨23,
  [1953026735, 2083422178, 1945452872, 1682867461, 1401715123, 1154432232, 956264573, 804177585, 689069154, 601608333, 534239748, 481420674, 439253619, 405029103, 376850569, 353368091, 333600750, 316820729, 302477516, 290147576, 279500188, 270273712, 262258759, 255286009],
  [0, 1035749390, 923486958, 781012715, 643398268, 527194399, 435794767, 366272391, 313872740, 274130586, 243539072, 219558850, 200414638, 184875313, 172079942, 161415939, 152438240, 144816654, 138301453, 132700521, 127863846, 123672749, 120032246, 116865522],
  [0, 1721080753, 1735854634, 1569357935, 1336509208, 1108947172, 916895397, 765815614, 650473674, 562918357, 495888385, 443764713, 402501965, 369268395, 342087424, 319563208, 300691349, 284733898, 271137683, 259480483, 249434885, 240743446, 233201253, 226643419],
  7339355369,4426079813,9998882453,8252901648,58234789687⟩
theorem tile11_ok : checkTile tile11 = true := by decide +kernel
theorem tile11_sum : nsAt tile11.z tile11.n = 7539487199 := by decide +kernel
theorem tile11_fit : Fits tile11 (8651/10000) (8774/10000) 7539487199 := by
  constructor <;> norm_num [tile11,rn,nb,lowerQ,zrhs,cap,aw,cw,ell,pw,qw,lw,mm,kk,gg,dd,ee,ff]

def tile12 : Tile := ⟨20,
  [1927323494, 2085557183, 1975085064, 1731671473, 1460573186, 1216803047, 1018553818, 864899872, 747909953, 658771473, 590092462, 536336864, 493561546, 459004130, 430722924, 407333127, 387827687, 371459222, 357662433, 346002497, 336140031],
  [0, 1022117351, 924186897, 792071075, 660627216, 547479123, 457276951, 388034551, 335555884, 295653654, 264936626, 240902199, 221779565, 206331707, 193690099, 183235581, 174517977, 167203240, 161038743, 155830194, 151425960],
  [0, 1698429740, 1737497438, 1592712132, 1374230484, 1154080422, 964779092, 813987523, 697933627, 609443399, 541591269, 488864683, 447226741, 413821977, 386645268, 364276251, 345691498, 330138710, 317053895, 306006613, 296663176],
  7334952205,4503578105,9998899721,8144290838,59056204807⟩
theorem tile12_ok : checkTile tile12 = true := by decide +kernel
theorem tile12_sum : nsAt tile12.z tile12.n = 7543894593 := by decide +kernel
theorem tile12_fit : Fits tile12 (8774/10000) (8790/10000) 7543894593 := by
  constructor <;> norm_num [tile12,rn,nb,lowerQ,zrhs,cap,aw,cw,ell,pw,qw,lw,mm,kk,gg,dd,ee,ff]

theorem barrier_tiles {b : ℝ} (hb : 0 ≤ b) (hu : b ≤ 879/1000) :
    ∃ t, BarOK t b := by
  have b0 : (0:ℝ)/10000 ≤ b := by simpa using hb
  rcases le_total b (11/10000) with h0|b1
  · exact ⟨_,fits_bar tile0_ok tile0_sum tile0_fit b0 h0⟩
  rcases le_total b (136/10000) with h1|b2
  · exact ⟨_,fits_bar tile1_ok tile1_sum tile1_fit b1 h1⟩
  rcases le_total b (1914/10000) with h2|b3
  · exact ⟨_,fits_bar tile2_ok tile2_sum tile2_fit b2 h2⟩
  rcases le_total b (3724/10000) with h3|b4
  · exact ⟨_,fits_bar tile3_ok tile3_sum tile3_fit b3 h3⟩
  rcases le_total b (5284/10000) with h4|b5
  · exact ⟨_,fits_bar tile4_ok tile4_sum tile4_fit b4 h4⟩
  rcases le_total b (6473/10000) with h5|b6
  · exact ⟨_,fits_bar tile5_ok tile5_sum tile5_fit b5 h5⟩
  rcases le_total b (7286/10000) with h6|b7
  · exact ⟨_,fits_bar tile6_ok tile6_sum tile6_fit b6 h6⟩
  rcases le_total b (7861/10000) with h7|b8
  · exact ⟨_,fits_bar tile7_ok tile7_sum tile7_fit b7 h7⟩
  rcases le_total b (8232/10000) with h8|b9
  · exact ⟨_,fits_bar tile8_ok tile8_sum tile8_fit b8 h8⟩
  rcases le_total b (8487/10000) with h9|b10
  · exact ⟨_,fits_bar tile9_ok tile9_sum tile9_fit b9 h9⟩
  rcases le_total b (8651/10000) with h10|b11
  · exact ⟨_,fits_bar tile10_ok tile10_sum tile10_fit b10 h10⟩
  rcases le_total b (8774/10000) with h11|b12
  · exact ⟨_,fits_bar tile11_ok tile11_sum tile11_fit b11 h11⟩
  exact ⟨_,fits_bar tile12_ok tile12_sum tile12_fit b12 (by linarith only [hu])⟩
end AGlob

/- Zone -/
namespace AGlob
set_option maxHeartbeats 1500000

noncomputable def gain (b : ℝ) (x : Pt) := ell b-pw b*x 0-qw b*kon x
noncomputable def fy (b : ℝ) (x : Pt) :=
  (dd+qw b)*x 0*(1-b+b*x 3) - (dd+qw b*x 2)*x 1
noncomputable def flow (b : ℝ) (x : Pt) : Pt :=
  ![x 0*gain b x,fy b x,ee*(x 1-x 2),ff*(x 1-x 3)]
noncomputable def rx (x : Pt) : ℝ := x 0 / cap

inductive Obs (b : ℝ) : (Pt → ℝ) → (Pt → ℝ) → Prop
  | coord (i : Fin 4) : Obs b (fun x => x i) (fun x => flow b x i)
  | scale {f g : Pt → ℝ} (h : Obs b f g) (c : ℝ) :
      Obs b (fun x => c*f x) (fun x => c*g x)
  | add {f g u v : Pt → ℝ} (h : Obs b f g) (j : Obs b u v) :
      Obs b (fun x => f x+u x) (fun x => g x+v x)
  | sub {f g u v : Pt → ℝ} (h : Obs b f g) (j : Obs b u v) :
      Obs b (fun x => f x-u x) (fun x => g x-v x)
  | mul {f g u v : Pt → ℝ} (h : Obs b f g) (j : Obs b u v) :
      Obs b (fun x => f x*u x) (fun x => g x*u x+f x*v x)
  | pow {f g : Pt → ℝ} (h : Obs b f g) (n : ℕ) :
      Obs b (fun x => f x^n) (fun x => (n:ℝ)*f x^(n-1)*g x)
  | grow : Obs b rx (fun x => rx x*gain b x)
  | series (w : Seq4) (n : ℕ) :
      Obs b (fun x => pv w n (rx x)) (fun x => pdv w n (rx x)*gain b x)

structure Zone (b : ℝ) (K : Set Pt) : Prop where
  bp : 0 < b
  b1 : b ≤ 879/1000
  nx : ∀ x ∈ K, 0 ≤ x 0
  ny : ∀ x ∈ K, 0 ≤ x 1
  nz : ∀ x ∈ K, 0 ≤ x 2
  hi : ∀ {f g}, Obs b f g → ∃ x ∈ K, g x = 0 ∧ ∀ y ∈ K, f y ≤ f x
  lo : ∀ {f g}, Obs b f g → ∃ x ∈ K, g x = 0 ∧ ∀ y ∈ K, f x ≤ f y

theorem Zone.bu {b : ℝ} {K : Set Pt} (s : Zone b K) : b ≤ 1 :=
  s.b1.trans (by norm_num)
theorem Zone.qp {b : ℝ} {K : Set Pt} (s : Zone b K) : 0 < qw b := qw_pos s.bp s.bu
theorem Zone.dp {b : ℝ} {K : Set Pt} (s : Zone b K) : 0 < dd+qw b := add_pos dd_pos s.qp
theorem Zone.nr {b : ℝ} {K : Set Pt} (s : Zone b K) (x : Pt) (hx : x ∈ K) : 0 ≤ x 3 := by
  obtain ⟨y,hy,he,hm⟩ := s.lo (.coord 3)
  change ff * (y 1-y 3) = 0 at he
  have hh := sub_eq_zero.mp ((mul_eq_zero.mp he).resolve_left ff_pos.ne')
  exact (s.ny y hy).trans (hh.le.trans (hm x hx))
theorem Zone.rxnn {b : ℝ} {K : Set Pt} (s : Zone b K) (x : Pt) (hx : x ∈ K) :
    0 ≤ rx x := div_nonneg (s.nx x hx) cap_pos.le
theorem Zone.klo {b : ℝ} {K : Set Pt} (s : Zone b K) (x : Pt) (hx : x ∈ K) :
    x 2 ≤ kon x := by
  unfold kon
  linarith only [mul_nonneg kk_pos.le (s.ny x hx),mul_nonneg mm_pos.le (s.nr x hx)]
theorem rx_mul (x : Pt) : cap*rx x = x 0 := mul_div_cancel₀ _ cap_pos.ne'
theorem Zone.gain_hi {b : ℝ} {K : Set Pt} (s : Zone b K) {t : Bar} (h : BarOK t b)
    {x : Pt} (hx : x ∈ K) : gain b x + qw b*x 2 ≤ t.l-t.p*rx x := by
  have a := mul_le_mul_of_nonneg_right h.lowp (s.rxnn x hx)
  rw [mul_assoc,rx_mul] at a
  unfold gain
  linarith only [a,h.highl,mul_le_mul_of_nonneg_left (s.klo x hx) s.qp.le]

theorem Zone.gain_bd {b : ℝ} {K : Set Pt} (s : Zone b K) {t : Bar} (h : BarOK t b)
    {x : Pt} (hx : x ∈ K) {n : ℕ} (hz : pv t.z n (rx x) ≤ x 2) :
    gain b x ≤ t.l-t.p*rx x-t.q*pv t.z n (rx x) := by
  have k := mul_le_mul h.lowq hz (pv_nn h.sz.2.1 n (s.rxnn x hx)) s.qp.le
  linarith only [s.gain_hi h hx,k]
theorem Zone.src {b : ℝ} {K : Set Pt} (s : Zone b K) {t : Bar} (h : BarOK t b)
    {x : Pt} (hx : x ∈ K) {r : ℝ} (hr : r ≤ x 3) :
    rx x * (t.c + t.v*r) ≤ fy b x + (dd+qw b*x 2)*x 1 := by
  have h1 := mul_le_mul_of_nonneg_left hr h.vnn
  have h2 := mul_le_mul_of_nonneg_right h.lowv (s.nr x hx)
  have hc := mul_le_mul_of_nonneg_left (add_le_add h.lowc (h1.trans h2)) (s.rxnn x hx)
  unfold fy
  linear_combination hc + ((dd+qw b)*(1-b+b*x 3))*(rx_mul x)
end AGlob

/- Lower -/
namespace AGlob
set_option maxHeartbeats 2500000
def LL (K : Set Pt) (t : Bar) (n : ℕ) :=
  ∀ x ∈ K, rx x*pv t.h n (rx x) ≤ x 1
def ZZ (K : Set Pt) (t : Bar) (n : ℕ) :=
  ∀ x ∈ K, pv t.z n (rx x) ≤ x 2
def RR (K : Set Pt) (t : Bar) (n : ℕ) :=
  ∀ x ∈ K, pv t.r n (rx x) ≤ x 3

theorem low_product {b : ℝ} {K : Set Pt} (s : Zone b K) {t : Bar} (h : BarOK t b)
    {n : ℕ} (ht : ∀ x ∈ K,
      (dd+qw b*x 2 + gain b x)*pv t.h n (rx x) + pdv t.h n (rx x)*gain b x ≤ t.c+t.v*x 3) :
    LL K t n := by
  obtain ⟨x,hx,he,hm⟩ := s.lo ((Obs.coord 1).sub (Obs.grow.mul (.series t.h n)))
  change fy b x - (rx x*gain b x*pv t.h n (rx x)+rx x*(pdv t.h n (rx x)*gain b x)) = 0 at he
  have a : rx x * pv t.h n (rx x) ≤ x 1 := by
    apply (mul_le_mul_iff_right₀ (add_pos_of_pos_of_nonneg dd_pos
      (mul_nonneg s.qp.le (s.nz x hx)))).mp
    have d := mul_le_mul_of_nonneg_left (ht x hx) (s.rxnn x hx)
    have c := s.src h hx (le_refl (x 3))
    linear_combination d+c+he
  intro y hy
  exact sub_nonneg.mp ((sub_nonneg.mpr a).trans (hm y hy))

theorem low_start {b : ℝ} {K : Set Pt} (s : Zone b K) {t : Bar} (h : BarOK t b) :
    LL K t 0 := by
  apply low_product s h
  intro x hx
  rw [pv_zero,pdv_zero,zero_mul,add_zero]
  have h1 := mul_nonneg h.pnn (s.rxnn x hx)
  have h2 : dd+qw b*x 2+gain b x ≤ dd+t.l := by linarith only [s.gain_hi h hx,h1]
  exact ((mul_le_mul_of_nonneg_right h2 (h.hnn 0)).trans h.h0).trans
    (le_add_of_nonneg_right (mul_nonneg h.vnn (s.nr x hx)))

theorem low_filter {b : ℝ} {K : Set Pt} (s : Zone b K) {t : Bar} (h : BarOK t b)
    {n : ℕ} (hn : n < t.n) (hl : LL K t n) (hz : ZZ K t n)
    {u : Seq4} {a : ℝ} (ha : 0 < a) (hu : StreamOK t u a) (j : Fin 4)
    (hj : Obs b (fun x => x j) (fun x => a*(x 1-x j))) :
    ∀ x ∈ K, pv u (n+1) (rx x) ≤ x j := by
  obtain ⟨x,hx,he,hm⟩ := s.lo (hj.sub (.series u (n+1)))
  have ht := s.rxnn x hx
  have a1 := filter_bound h.toStepOK hu hn ht
  have a2 := mul_le_mul_of_nonneg_left (s.gain_bd h hx (hz x hx))
    (pv_nn (pos_d hu.2.1) (n+1) ht)
  have a3 := mul_le_mul_of_nonneg_left (hl x hx) ha.le
  change _ * (x 1 - x j) - pdv u (n+1) (rx x) * gain b x = 0 at he
  have a4 : pv u (n+1) (rx x) ≤ x j := by
    apply (mul_le_mul_iff_right₀ ha).mp
    unfold pdv at a1 he
    linear_combination a1+a2+a3+he
  intro y hy
  exact sub_nonneg.mp ((sub_nonneg.mpr a4).trans (hm y hy))

theorem low_next {b : ℝ} {K : Set Pt} (s : Zone b K) {t : Bar} (h : BarOK t b)
    {n : ℕ} (hn : n < t.n) (hz : ZZ K t n) (hr : RR K t (n+1)) :
    LL K t (n+1) := by
  apply low_product s h
  intro x hx
  have hp := s.rxnn x hx
  have a := mul_le_mul_of_nonneg_right (s.gain_hi h hx) (pv_nn h.hnn (n+1) hp)
  have k := mul_le_mul_of_nonneg_left (s.gain_bd h hx (hz x hx))
    (pv_nn (pos_d h.hnn) (n+1) hp)
  have r := mul_le_mul_of_nonneg_left (hr x hx) h.vnn
  have e := h_bound h.toStepOK hn hp
  unfold pdv at e ⊢
  linear_combination a+k+e+r

theorem bar_lower {b : ℝ} {K : Set Pt} (s : Zone b K) {t : Bar} (h : BarOK t b)
    {n : ℕ} (hn : n ≤ t.n) : LL K t n ∧ ZZ K t n ∧ RR K t n := by
  induction n with
  | zero =>
    refine ⟨low_start s h,?_,?_⟩
    · intro x hx; rw [pv_zero,h.sz.1]; exact s.nz x hx
    · intro x hx; rw [pv_zero,h.sr.1]; exact s.nr x hx
  | succ n ih =>
    obtain ⟨hl,hz,_⟩ := ih (Nat.le_of_succ_le hn)
    have z := low_filter s h hn hl hz ee_pos h.sz 2 (.coord 2)
    have r := low_filter s h hn hl hz ff_pos h.sr 3 (.coord 3)
    exact ⟨low_next s h hn hz r,z,r⟩

theorem x_bound {b : ℝ} {K : Set Pt} (s : Zone b K) {t : Bar} (h : BarOK t b)
    (x : Pt) (hx : x ∈ K) : x 0 < cap := by
  obtain ⟨y,hy,he,hm⟩ := s.hi (.coord 0)
  apply lt_of_le_of_lt (hm x hx)
  by_contra! hcap
  have hyP : 0 < y 0 := lt_of_lt_of_le cap_pos hcap
  change y 0 * gain b y = 0 at he
  have e := (mul_eq_zero.mp he).resolve_left hyP.ne'
  have hy1 : 1 ≤ rx y := (one_le_div cap_pos).mpr hcap
  have z := (pv_inc h.sz.2.1 t.n zero_le_one hy1).trans
    ((bar_lower s h (le_refl t.n)).2.1 y hy)
  have a := mul_le_mul_of_nonneg_left (sub_le_sub_right hcap 1) (aw_pos s.bp.le s.bu).le
  have l := lt_of_lt_of_le h.cut (add_le_add a (z.trans (s.klo y hy)))
  have u := mul_lt_mul_of_pos_right l s.qp
  unfold gain ell at e
  have hqa := aq_rel s.bu
  linarith only [u,e,congrArg (fun j => j*(y 0-1)) hqa]
end AGlob

/- Upper -/
namespace AGlob
set_option maxHeartbeats 2500000

theorem Zone.dub {b : ℝ} {K : Set Pt} (s : Zone b K) : dd+qw b ≤ dd+1 :=
  add_le_add le_rfl (qw_lt_one s.bp s.bu).le
theorem y_bound {b : ℝ} {K : Set Pt} (s : Zone b K) {t : Bar} (h : BarOK t b)
    (x : Pt) (hx : x ∈ K) : x 1 ≤ 3/5 + 5/4*x 3 := by
  obtain ⟨y,hy,he,hm⟩ := s.hi ((Obs.coord 1).sub ((Obs.coord 3).scale (5/4)))
  change fy b y-5/4*(ff*(y 1-y 3)) = 0 at he
  have yr := s.nr y hy
  have a : 0 ≤ 1-b+b*y 3 := add_nonneg (sub_nonneg.mpr s.bu) (mul_nonneg s.bp.le yr)
  have d : 1-b+b*y 3 ≤ 1+879/1000*y 3 := add_le_add
    (sub_le_self _ s.bp.le) (mul_le_mul_of_nonneg_right s.b1 yr)
  have f := mul_le_mul s.dub (x_bound s h y hy).le (s.nx y hy) (add_pos dd_pos zero_lt_one).le
  have g := mul_le_mul f d a (mul_pos (add_pos dd_pos zero_lt_one) cap_pos).le
  have k := mul_nonneg (mul_nonneg s.qp.le (s.nz y hy)) (s.ny y hy)
  have e : y 1 - 5/4*y 3 ≤ 3/5 := by
    unfold fy dd ff at he
    unfold dd cap at g
    linarith only [g,k,he,yr]
  exact sub_le_iff_le_add.mp ((hm x hx).trans e)

theorem r_bound {b : ℝ} {K : Set Pt} (s : Zone b K) {t : Bar} (h : BarOK t b)
    (x : Pt) (hx : x ∈ K) : x 3 ≤ 27/10 + 53/25*x 2 := by
  obtain ⟨y,hy,he,hm⟩ := s.hi ((Obs.coord 3).sub ((Obs.coord 2).scale (53/25)))
  change ff*(y 1-y 3)-53/25*(ee*(y 1-y 2)) = 0 at he
  have e : y 3 - 53/25*y 2 ≤ 27/10 := by
    unfold ff ee at he
    linarith only [he,y_bound s h y hy,s.nr y hy]
  exact sub_le_iff_le_add.mp ((hm x hx).trans e)

noncomputable def wc4 (b : ℝ) := gg*aw b*(53/25)
noncomputable def wl4 (b : ℝ) (x : Pt) :=
  ee*wc4 b*x 0 + ee*x 1 + (qw b/2)*(x 2)^2 + (dd-ee)*x 2
noncomputable def wd4 (b : ℝ) (x : Pt) :=
  ee*wc4 b*(x 0*gain b x) + ee*fy b x +
    (qw b/2)*((↑(2:ℕ):ℝ)*x 2^(2-1:ℕ)*(ee*(x 1-x 2))) + (dd-ee)*(ee*(x 1-x 2))
theorem wl_obs (b : ℝ) : Obs b (wl4 b) (wd4 b) :=
  ((((Obs.coord 0).scale (ee*wc4 b)).add ((Obs.coord 1).scale ee)).add
    (((Obs.coord 2).pow 2).scale (qw b/2))).add ((Obs.coord 2).scale (dd-ee))

theorem Zone.wpos {b : ℝ} {K : Set Pt} (s : Zone b K) : 0 < wc4 b :=
  mul_pos (mul_pos gg_pos (aw_pos s.bp.le s.bu)) (by norm_num)
theorem Zone.wrel {b : ℝ} {K : Set Pt} (s : Zone b K) :
    wc4 b * qw b = (dd+qw b)*b*(53/25) := by
  unfold wc4
  linear_combination gg*(53/25)*(aq_rel s.bu) + (53/25)*(pq_rel s.bp.le)

theorem upper_src {b : ℝ} {K : Set Pt} (s : Zone b K) {t : Bar} (h : BarOK t b)
    (x : Pt) (hx : x ∈ K) :
    fy b x + (dd+qw b*x 2)*x 1 ≤
      (dd+1)*x 0*(1+(17/10)*b) + wc4 b * qw b*x 0*x 2 := by
  have r := mul_le_mul_of_nonneg_left (r_bound s h x hx) s.bp.le
  have k : 1-b+b*x 3 ≤ 1+17/10*b+b*(53/25)*x 2 := by linarith only [r]
  have x0 := s.nx x hx
  have l := mul_le_mul_of_nonneg_left k (mul_nonneg s.dp.le x0)
  have e := mul_le_mul_of_nonneg_right s.dub
    (mul_nonneg x0 (add_nonneg zero_le_one (mul_nonneg (by norm_num : (0:ℝ) ≤ 17/10) s.bp.le)))
  rw [s.wrel]
  unfold fy
  linear_combination l+e

theorem upper_w {b : ℝ} {K : Set Pt} (s : Zone b K) {t : Bar} (h : BarOK t b)
    (x : Pt) (hx : x ∈ K) : wd4 b x + ee * wl4 b x ≤ ee * zrhs (aw b) b := by
  have f : gain b x + ee ≤ (1+ee)-qw b*x 2 := by
    unfold gain
    linarith only [ell_le s.bp.le s.bu,mul_nonneg (pw_pos s.bp).le (s.nx x hx),
      mul_le_mul_of_nonneg_left (s.klo x hx) s.qp.le]
  have a := mul_le_mul_of_nonneg_left f (mul_nonneg s.wpos.le (s.nx x hx))
  have g := add_le_add a (upper_src s h x hx)
  have u := mul_le_mul_of_nonneg_left (x_bound s h x hx).le (add_nonneg
    (mul_pos s.wpos (add_pos zero_lt_one ee_pos)).le
    (mul_pos (add_pos dd_pos zero_lt_one)
      (add_pos zero_lt_one (mul_pos (by norm_num : (0:ℝ)<17/10) s.bp))).le)
  have l : wc4 b*x 0*(gain b x+ee)+fy b x+(dd+qw b*x 2)*x 1-qw b/2*x 2^2 ≤
      zrhs (aw b) b := by
    change _ ≤ (wc4 b*(1+ee)+(dd+1)*(1+17/10*b))*cap
    linarith only [g,u,mul_nonneg s.qp.le (sq_nonneg (x 2))]
  unfold wd4 wl4
  norm_num
  linear_combination (mul_le_mul_of_nonneg_left l ee_pos.le)

theorem z_bound {b : ℝ} {K : Set Pt} (s : Zone b K) {t : Bar} (h : BarOK t b)
    (x : Pt) (hx : x ∈ K) : x 2 < 10 := by
  obtain ⟨y,hy,he,hm⟩ := s.hi (wl_obs b)
  have g := upper_w s h y hy
  rw [he,zero_add] at g
  have l := lt_of_le_of_lt ((hm x hx).trans ((mul_le_mul_iff_right₀ ee_pos).mp g)) h.zcut
  by_contra! h10
  have d : 0 < dd-ee := by norm_num [dd,ee]
  have a := mul_le_mul_of_nonneg_left h10 d.le
  have k := mul_le_mul_of_nonneg_left (pow_le_pow_left₀ (by norm_num : (0:ℝ) ≤ 10) h10 2)
    s.qp.le
  unfold wl4 at l
  linarith only [l,a,k,mul_nonneg (mul_pos ee_pos s.wpos).le (s.nx x hx),
    mul_nonneg ee_pos.le (s.ny x hx)]

noncomputable def center (x : Pt) : Pt := fun i => x i-1
theorem Zone.feasible {b : ℝ} {K : Set Pt} (s : Zone b K) (x : Pt) (hx : x ∈ K) :
    Feasible (center x) := by
  obtain ⟨t,h⟩ := barrier_tiles s.bp.le s.b1
  simp only [Feasible,center,show ∀ y : ℝ, 1 + (y-1) = y from fun y => by ring]
  exact ⟨s.nx x hx,s.ny x hx,s.nz x hx,s.nr x hx,(x_bound s h x hx).le,
    (z_bound s h x hx).le,y_bound s h x hx,r_bound s h x hx⟩
end AGlob

/- Face -/
namespace AGlob
set_option maxHeartbeats 2500000

theorem Zone.coarse {b : ℝ} {K : Set Pt} (s : Zone b K) (x : Pt) (hx : x ∈ K) :
    x 0 ≤ 2 ∧ x 1 ≤ 31 ∧ x 2 ≤ 10 ∧ x 3 ≤ 24 := by
  have t := s.feasible x hx
  simp only [Feasible,center,show ∀ y : ℝ, 1 + (y-1) = y from fun y => by ring] at t
  obtain ⟨_,_,_,_,h,g,z,r⟩ := t
  exact ⟨by linarith, by linarith, g, by linarith⟩
theorem Zone.gain_lo {b : ℝ} {K : Set Pt} (s : Zone b K) (x : Pt) (hx : x ∈ K) :
    -13 ≤ gain b x := by
  obtain ⟨f,g,h,j⟩ := s.coarse x hx
  have p : pw b ≤ 1 := by
    have e := ell_le s.bp.le s.bu
    unfold ell at e
    linarith only [e,mul_pos s.qp (add_pos (add_pos zero_lt_one kk_pos) mm_pos)]
  have l : kon x ≤ 11 := by
    unfold kon mm kk gg ff dd ee
    linarith only [g,h,j]
  have px := mul_le_mul p f (s.nx x hx) zero_le_one
  have qx := mul_le_mul (qw_lt_one s.bp s.bu).le l ((s.nz x hx).trans (s.klo x hx)) zero_le_one
  unfold gain
  linarith only [px,qx,ell_pos s.bp s.bu]

noncomputable def mass4 (x : Pt) : ℝ := x 1 + (1/10)*x 2 + (1/10)*x 3
noncomputable def dmass (b : ℝ) (x : Pt) :=
  fy b x + (1/10)*(ee*(x 1-x 2)) + (1/10)*(ff*(x 1-x 3))
theorem mass_obs (b : ℝ) : Obs b mass4 (dmass b) :=
  ((Obs.coord 1).add ((Obs.coord 2).scale (1/10))).add ((Obs.coord 3).scale (1/10))
theorem Zone.mass_nonneg {b : ℝ} {K : Set Pt} (s : Zone b K) (x : Pt) (hx : x ∈ K) :
    0 ≤ mass4 x := by
  unfold mass4
  linarith only [s.ny x hx,s.nz x hx,s.nr x hx]
theorem Zone.mass_bound {b : ℝ} {K : Set Pt} (s : Zone b K) (x : Pt) (hx : x ∈ K) :
    mass4 x ≤ 40 := by
  obtain ⟨_,hy,hz,hr⟩ := s.coarse x hx
  unfold mass4
  linarith only [hy,hz,hr]
theorem Zone.mass_rate {b : ℝ} {K : Set Pt} (s : Zone b K) (x : Pt) (hx : x ∈ K) :
    dmass b x ≤ 110*x 0 - mass4 x := by
  have a : 1-b+b*x 3 ≤ 25 := by
    linarith only [s.bp,mul_le_mul s.bu (s.coarse x hx).2.2.2 (s.nr x hx) zero_le_one]
  have k := mul_le_mul s.dub a (add_nonneg (sub_nonneg.mpr s.bu)
    (mul_nonneg s.bp.le (s.nr x hx))) (add_pos dd_pos zero_lt_one).le
  have p := mul_le_mul_of_nonneg_right k (s.nx x hx)
  unfold dmass mass4 fy dd ee ff
  unfold dd at p
  linarith only [p,s.nx x hx,s.ny x hx,s.nz x hx,s.nr x hx,
    mul_nonneg (mul_nonneg s.qp.le (s.nz x hx)) (s.ny x hx)]

noncomputable def massCap : ℝ := 16 * 40^15 * 110
theorem Zone.mass_power {b : ℝ} {K : Set Pt} (s : Zone b K) (x : Pt) (hx : x ∈ K) :
    mass4 x^16 ≤ massCap*x 0 := by
  obtain ⟨y,hy,he,hm⟩ := s.hi (((mass_obs b).pow 16).sub ((Obs.coord 0).scale massCap))
  change (↑(16:ℕ):ℝ)*mass4 y^(16-1:ℕ)*dmass b y-massCap*(y 0*gain b y) = 0 at he
  norm_num only [Nat.cast_ofNat,Nat.reduceSub] at he
  have m := s.mass_nonneg y hy
  have k := mul_le_mul_of_nonneg_left (s.mass_rate y hy)
    (mul_nonneg (by norm_num : (0:ℝ) ≤ 16) (pow_nonneg m 15))
  have p := mul_le_mul_of_nonneg_right (pow_le_pow_left₀ m (s.mass_bound y hy) 15) (s.nx y hy)
  have f := mul_le_mul_of_nonneg_left (s.gain_lo y hy) (s.nx y hy)
  have g : mass4 y^16 - massCap*y 0 ≤ 0 := by
    unfold massCap at he ⊢
    linarith only [he,k,p,f,s.nx y hy]
  exact sub_nonpos.mp ((hm x hx).trans g)
theorem Zone.face {b : ℝ} {K : Set Pt} (s : Zone b K) {x : Pt} (hx : x ∈ K) (he : x 0 = 0) :
    gain b x = ell b := by
  have m := s.mass_power x hx
  rw [he,mul_zero] at m
  have z : mass4 x = 0 := by
    by_contra hn
    exact (pow_pos (lt_of_le_of_ne (s.mass_nonneg x hx) (Ne.symm hn)) 16).not_ge m
  unfold mass4 at z
  have a : x 1 = 0 := by linarith only [z,s.ny x hx,s.nz x hx,s.nr x hx]
  have c : x 2 = 0 := by linarith only [z,s.ny x hx,s.nz x hx,s.nr x hx]
  have d : x 3 = 0 := by linarith only [z,s.ny x hx,s.nz x hx,s.nr x hx]
  simp [gain,kon,he,a,c,d]
end AGlob

/- ModelA -/


/- Char4 -/
namespace AGlob
open Bio.oncolytic_virotherapy_abernathy_conjecture
set_option maxHeartbeats 6000000
/- The sparse characteristic-polynomial reduction is due to @Sy-Zhang, PR #219. -/
theorem det4 {R : Type*} [CommRing R]
    (a00 a01 a02 a03 a10 a11 a12 a13 a20 a21 a22 a23 a30 a31 a32 a33 : R) :
    Matrix.det !![a00, a01, a02, a03; a10, a11, a12, a13; a20, a21, a22, a23; a30, a31, a32, a33]
      = a00 * (a11 * (a22 * a33 - a23 * a32) - a12 * (a21 * a33 - a23 * a31)
            + a13 * (a21 * a32 - a22 * a31))
        - a01 * (a10 * (a22 * a33 - a23 * a32) - a12 * (a20 * a33 - a23 * a30)
            + a13 * (a20 * a32 - a22 * a30))
        + a02 * (a10 * (a21 * a33 - a23 * a31) - a11 * (a20 * a33 - a23 * a30)
            + a13 * (a20 * a31 - a21 * a30))
        - a03 * (a10 * (a21 * a32 - a22 * a31) - a11 * (a20 * a32 - a22 * a30)
            + a12 * (a20 * a31 - a21 * a30)) := by
  rw [Matrix.det_succ_row_zero]
  simp [Fin.sum_univ_succ, Matrix.det_fin_three, Fin.succAbove, Matrix.submatrix]
  ring

open Polynomial in
theorem charmatrix_sparse (m00 m01 m02 m03 m10 m11 m12 m13 m21 m22 m31 m33 : ℝ) :
    (!![m00, m01, m02, m03; m10, m11, m12, m13; 0, m21, m22, 0; 0, m31, 0, m33] :
        Matrix (Fin 4) (Fin 4) ℝ).charmatrix
      = !![X - C m00, -C m01, -C m02, -C m03; -C m10, X - C m11, -C m12, -C m13;
           0, -C m21, X - C m22, 0; 0, -C m31, 0, X - C m33] := by
  ext i j
  fin_cases i <;> fin_cases j <;> simp

open Polynomial in
/-- The characteristic polynomial of a matrix with the sparsity pattern of the Jacobian. -/
theorem charpoly_sparse (m00 m01 m02 m03 m10 m11 m12 m13 m21 m22 m31 m33 : ℝ) :
    (!![m00, m01, m02, m03; m10, m11, m12, m13; 0, m21, m22, 0; 0, m31, 0, m33] :
        Matrix (Fin 4) (Fin 4) ℝ).charpoly
      = X ^ 4 + C (-m00 - m11 - m22 - m33) * X ^ 3
        + C (m00*m11 + m00*m22 + m00*m33 - m01*m10 + m11*m22 + m11*m33 - m12*m21 - m13*m31 + m22*m33) * X ^ 2
        + C (-m00*m11*m22 - m00*m11*m33 + m00*m12*m21 + m00*m13*m31 - m00*m22*m33 + m01*m10*m22
      + m01*m10*m33 - m02*m10*m21 - m03*m10*m31 - m11*m22*m33 + m12*m21*m33 + m13*m22*m31) * X
        + C (m00*m11*m22*m33 - m00*m12*m21*m33 - m00*m13*m22*m31 - m01*m10*m22*m33
      + m02*m10*m21*m33 + m03*m10*m22*m31) := by
  rw [Matrix.charpoly, charmatrix_sparse, det4]
  simp only [map_add, map_sub, map_mul, map_neg]
  ring

open Polynomial in
theorem quartic_coeff_zero (a3 a2 a1 a0 : ℝ) :
    (X ^ 4 + C a3 * X ^ 3 + C a2 * X ^ 2 + C a1 * X + C a0 : ℝ[X]).coeff 0 = a0 := by
  simp [Polynomial.coeff_X, Polynomial.coeff_C, Polynomial.coeff_X_pow]

open Polynomial in
theorem quartic_coeff_one (a3 a2 a1 a0 : ℝ) :
    (X ^ 4 + C a3 * X ^ 3 + C a2 * X ^ 2 + C a1 * X + C a0 : ℝ[X]).coeff 1 = a1 := by
  simp [Polynomial.coeff_C, Polynomial.coeff_X_pow, Polynomial.coeff_C_mul]

open Polynomial in
theorem quartic_coeff_two (a3 a2 a1 a0 : ℝ) :
    (X ^ 4 + C a3 * X ^ 3 + C a2 * X ^ 2 + C a1 * X + C a0 : ℝ[X]).coeff 2 = a2 := by
  simp [Polynomial.coeff_X_pow, Polynomial.coeff_C_mul]

open Polynomial in
theorem quartic_coeff_three (a3 a2 a1 a0 : ℝ) :
    (X ^ 4 + C a3 * X ^ 3 + C a2 * X ^ 2 + C a1 * X + C a0 : ℝ[X]).coeff 3 = a3 := by
  simp [Polynomial.coeff_X_pow, Polynomial.coeff_C_mul]

/-- The Routh–Hurwitz expression `a₃ a₂ a₁ - (a₁² + a₃² a₀)` in terms of the matrix entries. -/
noncomputable def RH4 (m00 m01 m02 m03 m10 m11 m12 m13 m21 m22 m31 m33 : ℝ) : ℝ :=
  (-m00 - m11 - m22 - m33) * (m00*m11 + m00*m22 + m00*m33 - m01*m10 + m11*m22 + m11*m33 - m12*m21 - m13*m31 + m22*m33)
      * (-m00*m11*m22 - m00*m11*m33 + m00*m12*m21 + m00*m13*m31 - m00*m22*m33 + m01*m10*m22
      + m01*m10*m33 - m02*m10*m21 - m03*m10*m31 - m11*m22*m33 + m12*m21*m33 + m13*m22*m31)
    - ((-m00*m11*m22 - m00*m11*m33 + m00*m12*m21 + m00*m13*m31 - m00*m22*m33 + m01*m10*m22
      + m01*m10*m33 - m02*m10*m21 - m03*m10*m31 - m11*m22*m33 + m12*m21*m33 + m13*m22*m31) ^ 2
      + (-m00 - m11 - m22 - m33) ^ 2 * (m00*m11*m22*m33 - m00*m12*m21*m33 - m00*m13*m22*m31 - m01*m10*m22*m33
      + m02*m10*m21*m33 + m03*m10*m22*m31))

/-- `routhHurwitz` as an explicit polynomial in the coordinates of `P`. -/
theorem routhHurwitz_eq (P : State) :
    routhHurwitz P = RH4 (1 - I P - 2 * U P - V P - E P) (-U P) (-U P) (-U P) (V P)
      (-γ * E P - δ_I) (-γ * I P) (U P) c (-δ_E) (α * δ_I) (-δ_V) := by
  unfold routhHurwitz jacobian
  rw [charpoly_sparse]
  simp only [quartic_coeff_zero, quartic_coeff_one, quartic_coeff_two, quartic_coeff_three]
  rfl


end AGlob

/- Normalize -/
namespace AGlob
open Bio.oncolytic_virotherapy_abernathy_conjecture
set_option maxHeartbeats 3000000

noncomputable def scaleX (b : ℝ) : Pt :=
  ![pw b,kk*qw b,qw b,mm*qw b]
noncomputable def offsetX (b : ℝ) : Pt := ![0,0,0,nw b/ff]
noncomputable def physical (b : ℝ) (x : Pt) : Pt :=
  fun i => scaleX b i*x i+offsetX b i
noncomputable def normX (b : ℝ) (x : Pt) : Pt :=
  fun i => (x i-offsetX b i)/scaleX b i
noncomputable def unit4 : Pt := fun _ => 1
noncomputable def eq4 (b : ℝ) := physical b unit4

theorem scale_pos {b : ℝ} (hb : 0 < b) (hu : b ≤ 1) (i : Fin 4) : 0 < scaleX b i := by
  have q := qw_pos hb hu
  fin_cases i
  · exact pw_pos hb
  · exact mul_pos kk_pos q
  · exact q
  · exact mul_pos mm_pos q
theorem physical_norm {b : ℝ} (hb : 0 < b) (hu : b ≤ 1) (x : Pt) :
    physical b (normX b x) = x := by
  funext i
  unfold physical normX
  rw [mul_div_cancel₀ _ (scale_pos hb hu i).ne',sub_add_cancel]

theorem field_center {b : ℝ} (hb : 0 < b) (x : Pt) :
    flow b x = vx (pw b) (qw b) (center x) := by
  funext i
  fin_cases i <;> simp [flow,gain,fy,ell,center,vx,jx,nx,kon,j0]
  · ring
  · rw [pq_rel hb.le]
    ring

theorem norm_gain (b : ℝ) (x : Pt) : gain b x = j0 (pw b) (qw b) (center x) := by
  unfold gain ell j0 kon center
  ring

theorem n_shift {b : ℝ} (hb : 0 < b) :
    nw b/ff = mm*(qw b/b-qw b) := by
  have hw := (lw_pos hb.le).ne'
  have hf := ff_pos.ne'
  unfold nw qw
  field_simp
theorem pmq {b : ℝ} (hb : 0 < b) :
    pw b*(mm*qw b) = kk*qw b*(dd+qw b)*b := by
  unfold mm
  linear_combination kk*qw b*(pq_rel hb.le)
theorem pshift {b : ℝ} (hb : 0 < b) :
    pw b*(nw b/ff) = kk*qw b*(dd+qw b)*(1-b) := by
  rw [n_shift hb]
  field_simp
  linear_combination (1-b)*pmq hb

theorem ak : α*δ_I = ff*gg := by norm_num [α,δ_I,gg,dd,ff]
theorem ck : c*kk = ee := by norm_num [c,kk,ee]
theorem scale_field {b : ℝ} (hb : 0 < b) (x : Pt) (i : Fin 4) :
    rhs (nw b) (physical b x) i = scaleX b i*flow b x i := by
  have hf : 0 < ff := ff_pos
  fin_cases i <;> simp [rhs,physical,U,I,E,V,scaleX,offsetX,γ,flow]
  · unfold gain kon
    rw [ell_n hb.le]
    ring
  · unfold fy
    change _ - dd * _ = _
    linear_combination (x 0*x 3)*pmq hb + x 0*pshift hb
  · change c*_ - ee*_ = _
    linear_combination (qw b*x 1)*ck
  · rw [ak]
    change _ - ff*_ = _
    unfold mm
    field_simp
    ring

theorem eq_pos {b : ℝ} (hb : 0 < b) (hu : b < 1) :
    IsPosEquilibrium (nw b) (eq4 b) := by
  constructor
  · intro i
    have e : 0 ≤ offsetX b i := by
      fin_cases i
      · exact le_rfl
      · exact le_rfl
      · exact le_rfl
      · exact (div_pos (nw_pos hb.le hu) ff_pos).le
    exact add_pos_of_pos_of_nonneg (mul_pos (scale_pos hb hu.le i) zero_lt_one) e
  · funext i
    rw [eq4,scale_field hb]
    have h : flow b unit4 i = 0 := by
      fin_cases i <;> simp [flow,gain,ell,kon,unit4,fy]; ring
    rw [h,mul_zero]
    rfl
end AGlob

/- Equilibrium -/
namespace AGlob
open Bio.oncolytic_virotherapy_abernathy_conjecture
set_option maxHeartbeats 1500000

theorem flow_unique {b : ℝ} (hb : 0 < b) (hu : b < 1)
    {x : Pt} (hx : 0 < x 0) (hy : 0 < x 1) (he : flow b x = 0) : x = unit4 := by
  have g : x 0 * gain b x = 0 := congrFun he 0
  have i : fy b x = 0 := congrFun he 1
  have j : ee*(x 1-x 2) = 0 := congrFun he 2
  have k : ff*(x 1-x 3) = 0 := congrFun he 3
  have e := (mul_eq_zero.mp g).resolve_left hx.ne'
  have r := (sub_eq_zero.mp ((mul_eq_zero.mp j).resolve_left ee_pos.ne')).symm
  have s := (sub_eq_zero.mp ((mul_eq_zero.mp k).resolve_left ff_pos.ne')).symm
  unfold gain ell kon at e
  unfold fy at i
  rw [r,s] at e i
  have hd := add_pos dd_pos (qw_pos hb hu.le)
  have f := sub_pos.mpr hu
  have hq := qw_pos hb hu.le
  have a : 0 < (dd+qw b)*(1-b+b*x 1)*qw b*(1+kk+mm)+
      pw b*((dd+qw b)*(1-b)+qw b*x 1) :=
    add_pos (mul_pos (mul_pos (mul_pos hd (add_pos f (mul_pos hb hy))) hq)
      (add_pos (add_pos zero_lt_one kk_pos) mm_pos))
      (mul_pos (pw_pos hb) (add_pos (mul_pos hd f) (mul_pos hq hy)))
  have y : x 1 = 1 := by
    apply sub_eq_zero.mp
    apply (mul_eq_zero.mp (show ((dd+qw b)*(1-b+b*x 1)*qw b*(1+kk+mm)+
        pw b*((dd+qw b)*(1-b)+qw b*x 1))*(x 1-1) = 0 by
      linear_combination -((dd+qw b)*(1-b+b*x 1))*e - pw b*i)).resolve_left a.ne'
  have z : x 0 = 1 := by
    rw [y] at e
    apply sub_eq_zero.mp
    exact (mul_eq_zero.mp (show pw b*(x 0-1) = 0 by linear_combination -e)).resolve_left
      (pw_pos hb).ne'
  funext l
  fin_cases l
  · exact z
  · exact y
  · exact r.trans y
  · exact s.trans y

theorem eq_unique {b : ℝ} (hb : 0 < b) (hu : b < 1)
    {P : Pt} (he : IsPosEquilibrium (nw b) P) : P = eq4 b := by
  have hp := physical_norm hb hu.le P
  have k : flow b (normX b P) = 0 := by
    funext j
    have e := scale_field hb (normX b P) j
    rw [hp,he.2] at e
    exact (mul_eq_zero.mp e.symm).resolve_left (scale_pos hb hu.le j).ne'
  have a : 0 < normX b P 0 :=
    div_pos (sub_pos.mpr (he.1 0)) (scale_pos hb hu.le 0)
  have d : 0 < normX b P 1 :=
    div_pos (sub_pos.mpr (he.1 1)) (scale_pos hb hu.le 1)
  rw [flow_unique hb hu a d k] at hp
  exact hp.symm
end AGlob

/- Hopf -/
namespace AGlob
open Bio.oncolytic_virotherapy_abernathy_conjecture
set_option maxHeartbeats 3000000

theorem same_hur {a b f d u v z r : ℝ} (h : a = u) (k : b = v) (l : f = z) (m : d = r) :
    a*b*f-(f^2+a^2*d) = u*v*z-(z^2+u^2*r) := by rw [h,k,l,m]
theorem rh_transfer {p q v : ℝ} (h : p*v = kk*q*(dd+q)) :
    RH4 (-p) (-p) (-p) (-p) v (-(dd+q)) (-(kk*q)) p c (-ee) (ff*gg) (-ff) =
      rh p q := by
  unfold RH4 rh
  apply same_hur
  · unfold ca e3; ring
  · unfold cb e3 e2
    linear_combination h + q*ck
  · unfold cc e2 e1 mm
    linear_combination (ee+ff+c+ff*gg)*h + (p*q+q*ff+q*(dd+q))*ck
  · unfold cd e1 mm
    linear_combination (ee*ff+c*ff+ee*ff*gg)*h + (p*q*ff+q*(dd+q)*ff)*ck

theorem eq_rh {b : ℝ} (hb : 0 < b) : routhHurwitz (eq4 b) = rh (pw b) (qw b) := by
  have a : U (eq4 b) = pw b := by simp [U,eq4,physical,scaleX,unit4,offsetX]
  have i : I (eq4 b) = kk*qw b := by simp [I,eq4,physical,scaleX,unit4,offsetX]
  have e : E (eq4 b) = qw b := by simp [E,eq4,physical,scaleX,unit4,offsetX]
  have v : V (eq4 b) = mm*qw b + nw b/ff := by simp [V,eq4,physical,scaleX,unit4,offsetX]
  have hv : pw b * V (eq4 b) = kk*qw b*(dd+qw b) := by
    rw [v,mul_add,pmq hb,pshift hb]
    ring
  have j : 1-I (eq4 b)-2*U (eq4 b)-V (eq4 b)-E (eq4 b) = -pw b := by
    rw [a,i,v,e]
    have k := ell_n hb.le
    unfold ell at k
    linarith only [k]
  rw [routhHurwitz_eq,j,a,i,e,ak]
  have d0 : -γ*qw b-δ_I = -(dd+qw b) := by change -1*qw b-dd = _; ring
  have d1 : -γ*(kk*qw b) = -(kk*qw b) := by rw [γ,neg_one_mul]
  rw [d0,d1]
  exact rh_transfer hv

theorem boundary_hopf {A : Basis4} (h : Exact4 A)
    (he : rh (pw A.B) (qw A.B) = 0) : IsHopfThreshold (nw A.B) := by
  refine ⟨nw_pos h.bpos.le h.b1,nw_lt h.bpos h.b1.le,⟨_,eq_pos h.bpos h.b1,
    (eq_rh h.bpos).trans he⟩,?_⟩
  intro N hn hN P hp
  obtain ⟨b,hb,hu,rfl⟩ := nw_cover hn (hN.trans (nw_lt h.bpos h.b1.le))
  have hl : A.B < b := not_le.mp (fun hle => by
    rcases hle.eq_or_lt with h'|h'
    · exact hN.ne (congrArg nw h')
    · exact (nw_anti hb.le h' h.b1.le).not_ge hN.le)
  rw [eq_unique hb hu hp,eq_rh hb]
  exact rh_order h.bpos hl hu.le he
end AGlob

/- Scalar -/
namespace AGlob
open Set Filter Topology
set_option maxHeartbeats 1500000

theorem scalar_cap {f : ℝ → ℝ} {a M : ℝ} (hc : ContinuousOn f (Ici a))
    (h0 : f a ≤ M) (h : ∀ t, a < t → M < f t → ∃ d : ℝ, HasDerivAt f d t ∧ d < 0)
    (t : ℝ) (ht : a ≤ t) : f t ≤ M := by
  obtain ⟨s,hs,hm⟩ := isCompact_Icc.exists_isMaxOn (nonempty_Icc.mpr ht)
    (hc.mono Icc_subset_Ici_self)
  apply (hm (right_mem_Icc.mpr ht)).trans
  by_contra! hM
  have ha : a < s := lt_of_le_of_ne hs.1 (by
    rintro rfl
    exact hM.not_ge h0)
  obtain ⟨d,hd,hneg⟩ := h s ha hM
  apply hneg.not_ge
  apply ge_of_tendsto (hasDerivAt_iff_tendsto_slope_left_right.mp hd).1
  have l : ∀ᶠ u in 𝓝[<] s, u < s := self_mem_nhdsWithin
  have r : ∀ᶠ u in 𝓝[<] s, a < u :=
    eventually_nhdsWithin_of_eventually_nhds (Ioi_mem_nhds ha)
  filter_upwards [l,r] with u hu hv
  rw [slope_comm,slope_def_field]
  exact div_nonneg (sub_nonneg.mpr (hm (show u ∈ Icc a t from ⟨hv.le,hu.le.trans hs.2⟩)))
    (sub_nonneg.mpr hu.le)

theorem scalar_floor {f : ℝ → ℝ} {a M : ℝ} (hc : ContinuousOn f (Ici a))
    (h0 : M ≤ f a) (h : ∀ t, a < t → f t < M → ∃ d : ℝ, HasDerivAt f d t ∧ 0 < d)
    (t : ℝ) (ht : a ≤ t) : M ≤ f t := by
  apply neg_le_neg_iff.mp
  apply scalar_cap hc.neg (neg_le_neg h0) _ t ht
  intro s hs hi
  obtain ⟨d,hd,hp⟩ := h s hs (neg_lt_neg_iff.mp hi)
  exact ⟨-d,hd.neg,neg_neg_of_pos hp⟩

theorem pos_growth {f a : ℝ → ℝ} {k : ℝ} (hf : ContinuousOn f (Ici 0))
    (hd : ∀ t, 0 < t → HasDerivAt f (f t*a t) t)
    (h0 : 0 < f 0) (hn : ∀ t, 0 ≤ t → 0 ≤ f t) (ha : ∀ t, 0 < t → -k ≤ a t)
    (t : ℝ) (ht : 0 ≤ t) : 0 < f t := by
  let v : ℝ → ℝ := fun u => f u * Real.exp (k*u)
  have he (u : ℝ) (hu : 0 < u) : HasDerivAt v (v u*(a u+k)) u := by
    have e := (hd u hu).fun_mul (((hasDerivAt_id' u).const_mul k).exp)
    exact e.congr_deriv (by unfold v; ring)
  have hm : MonotoneOn v (Ici 0) := by
    refine monotoneOn_of_hasDerivWithinAt_nonneg (convex_Ici 0)
      (hf.mul (by fun_prop : ContinuousOn (fun u => Real.exp (k*u)) (Ici 0)))
      (f':=fun u => v u*(a u+k)) ?_ ?_
    · intro u hu
      rw [interior_Ici] at hu
      exact (he u hu).hasDerivWithinAt
    · intro u hu
      rw [interior_Ici,mem_Ioi] at hu
      exact mul_nonneg (mul_nonneg (hn u hu.le) (Real.exp_pos _).le) (by linarith only [ha u hu])
  have hk : 0 < v t := (mul_pos h0 (Real.exp_pos _)).trans_le
    (hm (show (0:ℝ) ∈ Ici 0 by simp) ht ht)
  exact (mul_pos_iff_of_pos_right (Real.exp_pos _)).mp hk

end AGlob

/- SolBounds -/
namespace AGlob
open Bio.oncolytic_virotherapy_abernathy_conjecture
open Set Filter Topology
set_option maxHeartbeats 2000000

theorem sol_cd {x : ℝ → Pt} {N : ℝ} (h : IsSolution N x) (i : Fin 4) :
    ContinuousOn (fun t => x t i) (Ici 0) :=
  fun t ht => (hasDerivWithinAt_pi.mp (h.2 t ht) i).continuousWithinAt
theorem sol_d {x : ℝ → Pt} {N : ℝ} (h : IsSolution N x) {t : ℝ} (ht : 0 < t)
    (i : Fin 4) : HasDerivAt (fun u => x u i) (rhs N (x t) i) t :=
  hasDerivAt_pi.mp ((h.2 t ht.le).hasDerivAt (Ici_mem_nhds ht)) i

theorem first_est {x : ℝ → Pt} {N : ℝ} (h : IsSolution N x)
    {M : ℝ} (hm : 1 ≤ M) (h0 : x 0 0 + x 0 1 ≤ M) (t : ℝ) (ht : 0 ≤ t) :
    x t 0 + x t 1 ≤ M := by
  apply scalar_cap ((sol_cd h 0).add (sol_cd h 1)) h0 _ t ht
  intro u hu hi
  refine ⟨_,(sol_d h hu 0).add (sol_d h hu 1),?_⟩
  change M < x u 0+x u 1 at hi
  simp [rhs,γ,U,I,E,V,δ_I]
  have z := h.1 u hu.le
  linarith only [hm,hi,z 1,sq_nonneg (x u 0 - 1),mul_nonneg (z 0) (z 1),
    mul_nonneg (z 0) (z 2),mul_nonneg (z 1) (z 2)]

theorem sol_box {x : ℝ → Pt} {N : ℝ} (h : IsSolution N x) :
    ∃ B : Set Pt, IsCompact B ∧ ∀ t, 0 ≤ t → x t ∈ B := by
  let M := max 1 (x 0 0+x 0 1)
  have f (t : ℝ) (ht : 0 ≤ t) : x t 0 + x t 1 ≤ M :=
    first_est h (le_max_left _ _) (le_max_right _ _) t ht
  have g (t : ℝ) (ht : 0 ≤ t) : x t 1 ≤ M :=
    (le_add_of_nonneg_left (h.1 t ht 0)).trans (f t ht)
  let A := max (x 0 2) (c*M/ee)
  let D := max (x 0 3) ((N+α*δ_I*M)/ff)
  have a (t : ℝ) (ht : 0 ≤ t) : x t 2 ≤ A := by
    refine scalar_cap (sol_cd h 2) (le_max_left _ _) ?_ t ht
    intro u hu hi
    refine ⟨_,sol_d h hu 2,?_⟩
    change c*x u 1 - ee*x u 2 < 0
    have e : c*M/ee < x u 2 := (le_max_right _ _).trans_lt hi
    have p : 0 < c := by norm_num [c]
    linarith only [(div_lt_iff₀ ee_pos).mp e,mul_le_mul_of_nonneg_left (g u hu.le) p.le]
  have d (t : ℝ) (ht : 0 ≤ t) : x t 3 ≤ D := by
    refine scalar_cap (sol_cd h 3) (le_max_left _ _) ?_ t ht
    intro u hu hi
    refine ⟨_,sol_d h hu 3,?_⟩
    change N+α*δ_I*x u 1-ff*x u 3 < 0
    have e : (N+α*δ_I*M)/ff < x u 3 := (le_max_right _ _).trans_lt hi
    have p : 0 < α*δ_I := by norm_num [α,δ_I]
    linarith only [(div_lt_iff₀ ff_pos).mp e,mul_le_mul_of_nonneg_left (g u hu.le) p.le]
  refine ⟨Icc (0:Pt) ![M,M,A,D],isCompact_Icc,?_⟩
  intro t ht
  refine ⟨h.1 t ht,?_⟩
  intro i
  fin_cases i
  · exact (le_add_of_nonneg_right (h.1 t ht 1)).trans (f t ht)
  · exact g t ht
  · exact a t ht
  · exact d t ht
end AGlob

/- Arc -/
namespace AGlob
open Bio.oncolytic_virotherapy_abernathy_conjecture
open Set Filter Topology
set_option maxHeartbeats 2500000

theorem normX_cont (b : ℝ) : Continuous (normX b) := by
  apply continuous_pi
  intro i
  unfold normX
  fun_prop
theorem physical_cont (b : ℝ) : Continuous (physical b) := by
  apply continuous_pi
  intro i
  unfold physical
  fun_prop
theorem gain_cont (b : ℝ) : Continuous (gain b) := by
  unfold gain kon
  fun_prop
theorem flow_cont (b : ℝ) : Continuous (flow b) := by
  apply continuous_pi
  intro i
  fin_cases i <;> simp [flow,gain,fy,kon] <;> fun_prop

structure Arc (b : ℝ) (y : ℝ → Pt) : Prop where
  hp : 0 < b
  hu : b ≤ 879/1000
  compact : ∃ B : Set Pt, IsCompact B ∧ ∀ t, 0 ≤ t → y t ∈ B
  cont : ContinuousOn y (Ici 0)
  deriv : ∀ t, 0 < t → HasDerivAt y (flow b (y t)) t
  xp : ∀ t, 0 ≤ t → 0 < y t 0
  yn : ∀ t, 0 ≤ t → 0 ≤ y t 1
  zn : ∀ t, 0 ≤ t → 0 ≤ y t 2

theorem norm_arc {b : ℝ} (hb : 0 < b) (hu : b ≤ 879/1000)
    {x : ℝ → Pt} (h : IsSolution (nw b) x) (h0 : 0 < U (x 0)) :
    Arc b (fun t => normX b (x t)) := by
  let y (t : ℝ) := normX b (x t)
  have bu : b ≤ 1 := hu.trans (by norm_num)
  obtain ⟨B,hB,hxB⟩ := sol_box h
  have hc : ContinuousOn y (Ici 0) :=
    (normX_cont b).comp_continuousOn (fun t ht => (h.2 t ht).continuousWithinAt)
  have hd (t : ℝ) (ht : 0 < t) : HasDerivAt y (flow b (y t)) t := by
    apply hasDerivAt_pi.mpr
    intro i
    have d := ((sol_d h ht i).sub_const (offsetX b i)).div_const (scaleX b i)
    apply d.congr_deriv
    have e := scale_field hb (normX b (x t)) i
    rw [physical_norm hb bu] at e
    rw [e,mul_div_cancel_left₀ _ (scale_pos hb bu i).ne']
  have nn (t : ℝ) (ht : 0 ≤ t) (i : Fin 4) (hi : offsetX b i = 0) : 0 ≤ y t i := by
    unfold y normX
    rw [hi, sub_zero]
    exact div_nonneg (h.1 t ht i) (scale_pos hb bu i).le
  have Bc := hB.image (normX_cont b)
  have yt (t : ℝ) (ht : 0 ≤ t) : y t ∈ normX b '' B := ⟨x t,hxB t ht,rfl⟩
  refine ⟨hb,hu,⟨_,Bc,yt⟩,hc,hd,?_,fun t ht => nn t ht 1 rfl,fun t ht => nn t ht 2 rfl⟩
  obtain ⟨k,hk⟩ := Bc.bddAbove_image (gain_cont b).neg.continuousOn
  have ha (t : ℝ) (ht : 0 < t) : -k ≤ gain b (y t) := by
    have l : -gain b (y t) ≤ k := hk ⟨y t,yt t ht.le,rfl⟩
    exact neg_le.mp l
  have pp : 0 < y 0 0 := div_pos (sub_pos.mpr h0) (scale_pos hb bu 0)
  exact pos_growth ((continuous_apply 0).comp_continuousOn hc)
    (fun t ht => hasDerivAt_pi.mp (hd t ht) 0) pp
    (fun t ht => nn t ht 0 rfl) ha

theorem Arc.bound_speed {b : ℝ} {y : ℝ → Pt} (a : Arc b y) :
    ∃ C : ℝ, 0 < C ∧ ∀ t u, 0 < t → 0 < u → dist (y u) (y t) ≤ C * |u-t| := by
  obtain ⟨B,hB,hy⟩ := a.compact
  obtain ⟨L,hL⟩ := hB.bddAbove_image (flow_cont b).norm.continuousOn
  refine ⟨max L 1,lt_of_lt_of_le zero_lt_one (le_max_right _ _),?_⟩
  intro t u ht hu
  rw [dist_eq_norm,← Real.norm_eq_abs]
  exact Convex.norm_image_sub_le_of_norm_hasDerivWithin_le
    (f':=fun t => flow b (y t)) (fun s hs => (a.deriv s hs).hasDerivWithinAt)
    (fun s hs => le_trans (hL ⟨y s,hy s (le_of_lt hs),rfl⟩) (le_max_left _ _))
    (convex_Ioi (0:ℝ)) ht hu
end AGlob

/- Omega -/
namespace AGlob
open Set Filter Topology
set_option maxHeartbeats 1500000

def omega4 (y : ℝ → Pt) : Set Pt := {x | MapClusterPt x atTop y}

theorem mem_of_late {x : Pt} {y : ℝ → Pt} (h : x ∈ omega4 y) {S : Set Pt}
    (hc : IsClosed S) (he : ∀ᶠ t in atTop, y t ∈ S) : x ∈ S := by
  change MapClusterPt x atTop y at h
  by_contra hn
  have v : ∀ᶠ z in 𝓝 x, z ∈ Sᶜ := hc.isOpen_compl.mem_nhds hn
  obtain ⟨t,ht,hu⟩ := ((h.frequently v).and_eventually he).exists
  exact ht hu

theorem Arc.omega_nonempty {b : ℝ} {y : ℝ → Pt} (a : Arc b y) : (omega4 y).Nonempty := by
  obtain ⟨B,hB,hy⟩ := a.compact
  have w : ∀ᶠ t in atTop, y t ∈ B := (eventually_ge_atTop 0).mono hy
  obtain ⟨x,_,hx⟩ := hB.exists_mapClusterPt_of_frequently w.frequently
  exact ⟨x,hx⟩
theorem Arc.omega_compact {b : ℝ} {y : ℝ → Pt} (a : Arc b y) : IsCompact (omega4 y) := by
  obtain ⟨B,hB,hy⟩ := a.compact
  have e : IsClosed (omega4 y) := isClosed_setOf_clusterPt (f:=map y atTop)
  exact hB.of_isClosed_subset e (fun x hx =>
    mem_of_late hx hB.isClosed ((eventually_ge_atTop 0).mono hy))
theorem Arc.late {b : ℝ} {y : ℝ → Pt} (a : Arc b y) {P : Pt → Prop}
    (h : ∀ x ∈ omega4 y, ∀ᶠ z in 𝓝 x, P z) :
    ∀ᶠ t in atTop, P (y t) := by
  obtain ⟨B,hB,hy⟩ := a.compact
  let Q := interior {z | P z}
  have hw : ∀ᶠ t in atTop, y t ∈ B := (eventually_ge_atTop 0).mono hy
  by_contra he
  have hf : ∃ᶠ t in atTop, y t ∈ B ∩ Qᶜ := by
    refine ((not_eventually.mp he).and_eventually hw).mono ?_
    exact fun t ht => ⟨ht.2,fun e => ht.1 (interior_subset e)⟩
  obtain ⟨x,hx,hu⟩ := (hB.inter_right (isOpen_interior.isClosed_compl)).exists_mapClusterPt_of_frequently hf
  exact hx.2 (mem_interior_iff_mem_nhds.mpr (h x hu))

theorem Arc.lim_of_only {b : ℝ} {y : ℝ → Pt} (a : Arc b y) {p : Pt}
    (h : ∀ x ∈ omega4 y, x = p) : Tendsto y atTop (𝓝 p) := by
  obtain ⟨B,hB,hy⟩ := a.compact
  exact hB.tendsto_nhds_of_unique_mapClusterPt ((eventually_ge_atTop 0).mono hy)
    (fun x _ hx => h x hx)

theorem Arc.nnlim {b : ℝ} {y : ℝ → Pt} (a : Arc b y) (i : Fin 4)
    (h : ∀ t, 0 ≤ t → 0 ≤ y t i) (x : Pt) (hx : x ∈ omega4 y) : 0 ≤ x i :=
  mem_of_late hx (isClosed_le (continuous_const (y:=(0:ℝ))) (continuous_apply i))
    ((eventually_ge_atTop 0).mono h)
end AGlob

/- Stationary -/
namespace AGlob
open Set Filter Topology
set_option maxHeartbeats 2600000

theorem Arc.stat_max {b : ℝ} {y : ℝ → Pt} (a : Arc b y)
    {F G : Pt → ℝ} (hf : ∀ x ∈ omega4 y, ContinuousAt F x) (hg : Continuous G)
    (hd : ∀ t, 0 < t → HasDerivAt (fun u => F (y u)) (G (y t)) t)
    {x : Pt} (hx : x ∈ omega4 y) (hm : ∀ z ∈ omega4 y, F z ≤ F x) : G x = 0 := by
  by_contra hn
  let η := |G x|/2
  have he : 0 < η := half_pos (abs_pos.mpr hn)
  obtain ⟨r,hr,hg'⟩ := Metric.continuousAt_iff.mp (hg.continuousAt (x:=x)) η he
  obtain ⟨C,hC,hspd⟩ := a.bound_speed
  let δ := (r/2)/C
  have hδ : 0 < δ := div_pos (half_pos hr) hC
  have hCδ : C*δ = r/2 := mul_div_cancel₀ _ hC.ne'
  let ε := η*δ/4
  have hp : 0 < ε := div_pos (mul_pos he hδ) (by norm_num)
  have hevt : ∀ᶠ t in atTop, F (y t) < F x+ε := by
    apply a.late (P:=fun z => F z < F x+ε)
    exact fun z hz => (hf z hz).eventually (eventually_lt_nhds
      (lt_of_le_of_lt (hm z hz) (lt_add_of_pos_right _ hp)))
  obtain ⟨T,hT⟩ := eventually_atTop.1 hevt
  have hnbr : ∀ᶠ z in 𝓝 x, dist z x < r/2 ∧ F x-ε < F z :=
    (Metric.eventually_nhds_iff.mpr ⟨_,half_pos hr,fun _ e => e⟩).and
      ((hf x hx).eventually (eventually_gt_nhds (sub_lt_self _ hp)))
  have hc : MapClusterPt x atTop y := hx
  obtain ⟨t,⟨ht,hv⟩,ht0,ht1⟩ := ((hc.frequently hnbr).and_eventually
    ((eventually_gt_atTop δ).and (eventually_ge_atTop (T+δ)))).exists
  have ht2 : 0 < t-δ := sub_pos.mpr ht0
  have ht3 : 0 < t := hδ.trans ht0
  have near (u : ℝ) (hu : t-δ ≤ u) (hu' : u ≤ t+δ) : |G (y u)-G x| < η := by
    have hu0 := lt_of_lt_of_le ht2 hu
    have small : |u-t| ≤ δ := abs_le.mpr ⟨by linarith, by linarith⟩
    have hb := (hspd t u ht3 hu0).trans (mul_le_mul_of_nonneg_left small hC.le)
    rw [hCδ] at hb
    have hn' : dist (y u) x < r := by linarith only [dist_triangle (y u) (y t) x,hb,ht]
    rw [← Real.dist_eq]
    exact hg' hn'
  have cont (u v : ℝ) (hu : 0 < u) : ContinuousOn (fun s => F (y s)) (Icc u v) :=
    fun s hs => (hd s (lt_of_lt_of_le hu hs.1)).continuousAt.continuousWithinAt
  have lo := hT (t-δ) (by linarith only [ht1])
  have hi := hT (t+δ) (by linarith only [ht1,hδ])
  rcases lt_or_gt_of_ne hn with hneg|hpos
  · obtain ⟨u,hu,hu'⟩ := exists_hasDerivAt_eq_slope (fun s => F (y s)) (fun s => G (y s))
      (sub_lt_self t hδ) (cont _ _ ht2) (fun s hs => hd s (ht2.trans hs.1))
    have hgu := (abs_lt.mp (near u hu.1.le (hu.2.le.trans (le_add_of_nonneg_right hδ.le)))).2
    have k : G (y u) < -η := by
      unfold η at *
      rw [abs_of_neg hneg] at hgu ⊢
      linarith only [hgu]
    rw [show t-(t-δ) = δ by ring] at hu'
    have g := (eq_div_iff hδ.ne').mp hu'
    unfold ε at hv lo
    linarith only [hv,lo,g,mul_lt_mul_of_pos_right k hδ,mul_pos he hδ]
  · obtain ⟨u,hu,hu'⟩ := exists_hasDerivAt_eq_slope (fun s => F (y s)) (fun s => G (y s))
      (lt_add_of_pos_right t hδ) (cont _ _ ht3) (fun s hs => hd s (ht3.trans hs.1))
    have hgu := (abs_lt.mp (near u ((sub_le_self t hδ.le).trans hu.1.le) hu.2.le)).1
    have k : η < G (y u) := by
      unfold η at *
      rw [abs_of_pos hpos] at hgu ⊢
      linarith only [hgu]
    rw [show t+δ-t = δ by ring] at hu'
    have g := (eq_div_iff hδ.ne').mp hu'
    unfold ε at hv hi
    linarith only [hv,hi,g,mul_lt_mul_of_pos_right k hδ,mul_pos he hδ]

theorem Arc.stat_min {b : ℝ} {y : ℝ → Pt} (a : Arc b y)
    {F G : Pt → ℝ} (hf : ∀ x ∈ omega4 y, ContinuousAt F x) (hg : Continuous G)
    (hd : ∀ t, 0 < t → HasDerivAt (fun u => F (y u)) (G (y t)) t)
    {x : Pt} (hx : x ∈ omega4 y) (hm : ∀ z ∈ omega4 y, F x ≤ F z) : G x = 0 := by
  have hn := a.stat_max (F:=fun x => -F x) (G:=fun x => -G x)
    (fun z hz => (hf z hz).neg) hg.neg (fun t ht => (hd t ht).neg)
    hx (fun z hz => neg_le_neg (hm z hz))
  exact neg_eq_zero.mp hn
end AGlob

/- Observe -/
namespace AGlob
open Set Filter Topology
set_option maxHeartbeats 2000000

theorem pv_cont (w : Seq4) (n : ℕ) : Continuous (pv w n) := by
  unfold pv
  fun_prop
theorem rx_cont : Continuous rx := by unfold rx; fun_prop

theorem Obs.cont {b : ℝ} {f g : Pt → ℝ} (h : Obs b f g) : Continuous f ∧ Continuous g := by
  induction h with
  | coord i => exact ⟨continuous_apply i,(continuous_apply i).comp (flow_cont b)⟩
  | scale _ _ ih => exact ⟨continuous_const.mul ih.1,continuous_const.mul ih.2⟩
  | add _ _ h j => exact ⟨h.1.add j.1,h.2.add j.2⟩
  | sub _ _ h j => exact ⟨h.1.sub j.1,h.2.sub j.2⟩
  | mul _ _ h j => exact ⟨h.1.mul j.1,(h.2.mul j.1).add (h.1.mul j.2)⟩
  | pow _ n ih => exact ⟨ih.1.pow n,(continuous_const.mul (ih.1.pow _)).mul ih.2⟩
  | grow => exact ⟨rx_cont,rx_cont.mul (gain_cont b)⟩
  | series w n =>
    exact ⟨(pv_cont w n).comp rx_cont,((pv_cont (seqD w) n).comp rx_cont).mul (gain_cont b)⟩

theorem deriv_rx {y : ℝ → Pt} {t b : ℝ} (a : HasDerivAt y (flow b (y t)) t) :
    HasDerivAt (fun u => rx (y u)) (rx (y t)*gain b (y t)) t := by
  apply ((hasDerivAt_pi.mp a 0).div_const cap).congr_deriv
  change y t 0 * gain b (y t)/cap = (y t 0/cap)*gain b (y t)
  ring

theorem deriv_pv {x : ℝ → ℝ} {t v : ℝ} (a : HasDerivAt x (x t*v) t) (w : Seq4) (n : ℕ) :
    HasDerivAt (fun u => pv w n (x u)) (pdv w n (x t)*v) t := by
  unfold pdv pv
  rw [Finset.sum_mul]
  apply HasDerivAt.fun_sum
  intro i _
  apply ((a.fun_pow i).const_mul (w i)).congr_deriv
  unfold seqD
  cases i with
  | zero => simp
  | succ i =>
    rw [Nat.succ_sub_one,pow_succ]
    ring

theorem Obs.der {b : ℝ} {y : ℝ → Pt} {t : ℝ}
    (a : HasDerivAt y (flow b (y t)) t) {f g : Pt → ℝ} (h : Obs b f g) :
    HasDerivAt (fun u => f (y u)) (g (y t)) t := by
  induction h with
  | coord i => exact hasDerivAt_pi.mp a i
  | scale _ c ih => exact ih.const_mul c
  | add _ _ h j => exact h.add j
  | sub _ _ h j => exact h.sub j
  | mul _ _ h j => exact h.fun_mul j
  | pow _ n ih => exact ih.fun_pow n
  | grow => exact deriv_rx a
  | series w n => exact deriv_pv (deriv_rx a) w n

theorem Arc.zone {b : ℝ} {y : ℝ → Pt} (a : Arc b y) : Zone b (omega4 y) := by
  refine ⟨a.hp,a.hu,a.nnlim 0 (fun t ht => (a.xp t ht).le),a.nnlim 1 a.yn,
    a.nnlim 2 a.zn,?_,?_⟩
  · intro f g h
    obtain ⟨x,hx,hm⟩ := a.omega_compact.exists_isMaxOn a.omega_nonempty h.cont.1.continuousOn
    have hw : ∀ z ∈ omega4 y, f z ≤ f x := fun z hz => hm hz
    exact ⟨x,hx,a.stat_max (fun _ _ => h.cont.1.continuousAt) h.cont.2
      (fun t ht => h.der (a.deriv t ht)) hx hw,hw⟩
  · intro f g h
    obtain ⟨x,hx,hm⟩ := a.omega_compact.exists_isMinOn a.omega_nonempty h.cont.1.continuousOn
    have hw : ∀ z ∈ omega4 y, f x ≤ f z := fun z hz => hm hz
    exact ⟨x,hx,a.stat_min (fun _ _ => h.cont.1.continuousAt) h.cont.2
      (fun t ht => h.der (a.deriv t ht)) hx hw,hw⟩

theorem Arc.away {b : ℝ} {y : ℝ → Pt} (a : Arc b y) (x : Pt) (hx : x ∈ omega4 y) :
    0 < x 0 := by
  let W (z : Pt) := max (z 0) (gain b z)
  have hc : Continuous W := (continuous_apply 0).max (gain_cont b)
  obtain ⟨z,hz,hm⟩ := a.omega_compact.exists_isMinOn a.omega_nonempty hc.continuousOn
  have pos : 0 < W z := by
    rcases (a.zone.nx z hz).eq_or_lt with he|hl
    · have hgain := a.zone.face hz he.symm
      exact lt_of_lt_of_le ((ell_pos a.hp a.zone.bu).trans_eq hgain.symm) (le_max_right _ _)
    · exact lt_of_lt_of_le hl (le_max_left _ _)
  have ev : ∀ᶠ t in atTop, W z/2 < W (y t) := by
    apply a.late (P:=fun u => W z/2 < W u)
    exact fun u hu => (hc.continuousAt (x:=u)).eventually
      (eventually_gt_nhds ((half_lt_self pos).trans_le (hm hu)))
  obtain ⟨T,ht⟩ := eventually_atTop.1 (ev.and (eventually_ge_atTop 0))
  have ht0 := (ht T le_rfl).2
  let L := min (y T 0) (W z/2)
  have hL : 0 < L := lt_min (a.xp T ht0) (half_pos pos)
  have low : ∀ᶠ t in atTop, L ≤ y t 0 := by
    filter_upwards [eventually_ge_atTop T] with t ht'
    apply scalar_floor (f:=fun u => y u 0)
      (((continuous_apply 0).comp_continuousOn a.cont).mono (Ici_subset_Ici.mpr ht0))
      (min_le_left _ _) _ t ht'
    intro u hu hi
    have hu0 := lt_of_le_of_lt ht0 hu
    have hh := (ht u hu.le).1
    have hgu : 0 < gain b (y u) := by
      rcases lt_max_iff.mp hh with t1|t2
      · exact False.elim (t1.not_ge ((show y u 0 < L from hi).le.trans (min_le_right _ _)))
      · exact (half_pos pos).trans t2
    exact ⟨_,hasDerivAt_pi.mp (a.deriv u hu0) 0,mul_pos (a.xp u hu0.le) hgu⟩
  exact hL.trans_le (mem_of_late hx
    (isClosed_le (continuous_const (y:=L)) (continuous_apply 0)) low)
end AGlob

/- PolyDiff -/
namespace AGlob
open Set Filter Topology
set_option maxHeartbeats 2500000

theorem K.cont (k : K) : Continuous k.atPt := by unfold K.atPt; fun_prop
theorem Cov.cont {p : MP} {f : Pt → ℝ} (h : Cov p f) : Continuous f := by
  induction h with
  | nil => exact continuous_const
  | @cons t p a f ht _ ih => exact (continuous_const.mul t.1.cont).add ih
theorem VC.cont {v : MV} {g : Field} (h : VC v g) : Continuous g :=
  continuous_pi (fun i => (h i).cont)
theorem lin_cont (a : Pt) : Continuous (lin a) := by unfold lin; fun_prop
theorem mv_cont (T : Mat) : Continuous (mv T) := continuous_pi (fun i => lin_cont (T i))

theorem K.der (k : K) {x : ℝ → Pt} {t : ℝ} {w : Pt} (h : HasDerivAt x w t) :
    HasDerivAt (fun u => k.atPt (x u)) (lin (k.grad (x t)) w) t := by
  have d := hasDerivAt_pi.mp h
  apply ((((d 0).fun_pow k.a).fun_mul ((d 1).fun_pow k.b)).fun_mul
    ((d 2).fun_pow k.c) |>.fun_mul ((d 3).fun_pow k.d)).congr_deriv
  simp [lin,K.grad,K.ex,K.down,K.atPt]
  ring

theorem Jet.der {p : MP} {f : Pt → ℝ} {g : Field} (h : Jet p f g)
    {x : ℝ → Pt} {t : ℝ} {w : Pt} (d : HasDerivAt x w t) :
    HasDerivAt (fun u => f (x u)) (lin (g (x t)) w) t := by
  induction h with
  | nil => simpa [lin] using hasDerivAt_const (x:=t) (c:=(0:ℝ))
  | @cons r p a f g ht _ ih =>
    apply (((r.1.der d).const_mul a).add ih).congr_deriv
    unfold lin
    ring

theorem lin_der (a : Pt) {x : ℝ → Pt} {t : ℝ} {w : Pt} (d : HasDerivAt x w t) :
    HasDerivAt (fun u => lin a (x u)) (lin a w) t := by
  have h := hasDerivAt_pi.mp d
  exact ((h 0).const_mul (a 0)).add (((h 1).const_mul (a 1)).add
    (((h 2).const_mul (a 2)).add ((h 3).const_mul (a 3))))
theorem mv_der (T : Mat) {x : ℝ → Pt} {t : ℝ} {w : Pt} (d : HasDerivAt x w t) :
    HasDerivAt (fun u => mv T (x u)) (mv T w) t :=
  hasDerivAt_pi.mpr (fun i => lin_der (T i) d)

theorem potQ_der (A : Basis4) {x : ℝ → Pt} {t : ℝ} {w : Pt} (d : HasDerivAt x w t) :
    HasDerivAt (fun u => potQ A (x u)) (lin (gradQ A (x t)) w) t := by
  have h := hasDerivAt_pi.mp d
  have a := ((lin_der (A.T 0) d).fun_pow 2).const_mul (-(sw A.B/2))
  have b := (((h 0).fun_pow 2).add ((h 1).fun_pow 2)).const_mul aG0
  have c := ((h 2).fun_pow 2).const_mul aG1
  have e := ((h 2).const_mul aG2).fun_mul (h 3)
  have f := ((h 3).fun_pow 2).const_mul aG3
  apply ((((a.add b).add c).add e).add f).congr_deriv
  simp [lin,gradQ,gradK,mv]
  ring

theorem potC_der (c : Pt) {x : ℝ → Pt} {t : ℝ} {w : Pt} (d : HasDerivAt x w t) :
    HasDerivAt (fun u => potC c (x u)) (lin (gradC c (x t)) w) t := by
  have h := hasDerivAt_pi.mp d
  have a := ((h 0).fun_pow 3).const_mul (c 0)
  have b := (((h 0).fun_pow 2).const_mul (c 1)).fun_mul (h 1)
  have e := ((h 0).const_mul (c 2)).fun_mul ((h 1).fun_pow 2)
  have f := ((h 1).fun_pow 3).const_mul (c 3)
  apply (((a.add b).add e).add f).congr_deriv
  simp [lin,gradC]
  ring

noncomputable def pot1 (A : Basis4) (m : Pt → ℝ) (x : Pt) :=
  potQ A x + potC (cor A) x + m x
theorem pot1_der (A : Basis4) {m : Pt → ℝ} {v : Field} (hm : Jet mixedPol m v)
    {x : ℝ → Pt} {t : ℝ} {w : Pt} (d : HasDerivAt x w t) :
    HasDerivAt (fun u => pot1 A m (x u)) (lin (hiG A v (x t)) w) t := by
  apply (((potQ_der A d).add (potC_der (cor A) d)).add (hm.der d)).congr_deriv
  unfold hiG grad1
  rw [lin_add4,lin_add4]
end AGlob

/- Energy -/
namespace AGlob
open Set Filter Topology
set_option maxHeartbeats 3200000

noncomputable def xi4 (A : Basis4) (x : Pt) := mv A.S (center x)
noncomputable def lyap (A : Basis4) (b : ℝ) (f m : Pt → ℝ) (x : Pt) :=
  sw b * (x 0 - 1 - Real.log (x 0)) +
    (1-b/A.B)*f (xi4 A x) + (b/A.B)*pot1 A m (xi4 A x)
noncomputable def slopeV (A : Basis4) (b : ℝ) (u v : Field) (x : Pt) :=
  -decRate A u v b (xi4 A x)

theorem xi4_cont (A : Basis4) : Continuous (xi4 A) :=
  (mv_cont A.S).comp (show Continuous center from
    continuous_pi (fun i => (continuous_apply i).sub continuous_const))

theorem pot1_cont (A : Basis4) {m : Pt → ℝ} (hm : Continuous m) : Continuous (pot1 A m) := by
  unfold pot1 potQ potC mv lin
  fun_prop

theorem lyap_ca (A : Basis4) (b : ℝ) {f m : Pt → ℝ} (hf : Continuous f) (hm : Continuous m)
    {x : Pt} (hx : 0 < x 0) : ContinuousAt (lyap A b f m) x := by
  have hp := xi4_cont A
  have e : ContinuousAt (fun z : Pt => z 0) x := (continuous_apply 0).continuousAt
  exact ((continuousAt_const.mul ((e.sub continuousAt_const).sub (e.log hx.ne'))).add
    (continuousAt_const.mul (hf.comp hp).continuousAt)).add
    (continuousAt_const.mul ((pot1_cont A hm).comp hp).continuousAt)

theorem lin_comp {u v : Field} (hu : Continuous u) (hv : Continuous v) :
    Continuous (fun x => lin (u x) (v x)) := by
  have d (i : Fin 4) : Continuous (fun x => u x i * v x i) :=
    ((continuous_apply i).comp hu).mul ((continuous_apply i).comp hv)
  exact (d 0).add ((d 1).add ((d 2).add (d 3)))

theorem origF_cont (T S : Mat) (p q : ℝ) : Continuous (origF T S p q) := by
  have hw : Continuous (vx p q) := by
    apply continuous_pi
    intro i
    fin_cases i <;> simp [vx,jx,nx,j0,kon] <;> fun_prop
  exact (mv_cont S).comp (hw.comp (mv_cont T))

theorem hiG_cont (A : Basis4) {v : Field} (hv : Continuous v) : Continuous (hiG A v) := by
  apply continuous_pi
  intro i
  apply Continuous.add _ ((continuous_apply i).comp hv)
  fin_cases i <;> simp [gradQ,gradK,gradC,mv,lin] <;> fun_prop

theorem slopeV_cont (A : Basis4) (b : ℝ) {u v : Field} (hu : Continuous u)
    (hv : Continuous v) : Continuous (slopeV A b u v) := by
  have he : Continuous (entr A.T b) := by unfold entr mv kon lin; fun_prop
  have hw := origF_cont A.T A.S (pw b) (qw b)
  exact ((he.sub (continuous_const.mul (lin_comp hu hw))).sub
    (continuous_const.mul (lin_comp (hiG_cont A hv) hw))).neg.comp (xi4_cont A)

theorem xi4_der {A : Basis4} (h : Exact4 A) {b : ℝ} {y : ℝ → Pt} (a : Arc b y)
    (t : ℝ) (ht : 0 < t) :
    HasDerivAt (fun s => xi4 A (y s)) (origF A.T A.S (pw b) (qw b) (xi4 A (y t))) t := by
  have d : HasDerivAt (fun s => center (y s)) (flow b (y t)) t :=
    hasDerivAt_pi.mpr (fun i => (hasDerivAt_pi.mp (a.deriv t ht) i).sub_const 1)
  apply (mv_der A.S d).congr_deriv
  unfold origF xi4
  rw [h.invTS,field_center a.hp]

theorem lyap_der {A : Basis4} (h : Exact4 A) {b : ℝ} {y : ℝ → Pt} (a : Arc b y)
    {f m : Pt → ℝ} {u v : Field} (hf : Jet initPol f u) (hm : Jet mixedPol m v)
    (t : ℝ) (ht : 0 < t) :
    HasDerivAt (fun s => lyap A b f m (y s)) (slopeV A b u v (y t)) t := by
  have d := xi4_der h a t ht
  have e : HasDerivAt (fun s => y s 0) (y t 0 * gain b (y t)) t :=
    hasDerivAt_pi.mp (a.deriv t ht) 0
  have p := (a.xp t ht.le).ne'
  have r := ((e.sub_const 1).sub (e.log p)).const_mul (sw b)
  apply ((r.add ((hf.der d).const_mul (1-b/A.B))).add
    ((pot1_der A hm d).const_mul (b/A.B))).congr_deriv
  unfold slopeV decRate
  rw [mul_div_cancel_left₀ _ p, entr_id _ a.hp, show mv A.T (xi4 A (y t)) = center (y t) from
    h.invTS _, ← norm_gain]
  unfold center
  ring
end AGlob

/- Attract -/
namespace AGlob
open Set Filter Topology
set_option maxHeartbeats 3200000

theorem Arc.extreme_limit {b : ℝ} {y : ℝ → Pt} (a : Arc b y)
    {F G : Pt → ℝ} (hf : ∀ x ∈ omega4 y, ContinuousAt F x) (hg : Continuous G)
    (hd : ∀ t, 0 < t → HasDerivAt (fun u => F (y u)) (G (y t)) t)
    {p : Pt} (he : ∀ z ∈ omega4 y, G z = 0 → z = p) :
    Tendsto y atTop (𝓝 p) := by
  have hc : ContinuousOn F (omega4 y) := fun x hx => (hf x hx).continuousWithinAt
  obtain ⟨x,hx,hm⟩ := a.omega_compact.exists_isMaxOn a.omega_nonempty hc
  obtain ⟨z,hz,hn⟩ := a.omega_compact.exists_isMinOn a.omega_nonempty hc
  have hxp := he x hx (a.stat_max hf hg hd hx (fun _ hw => hm hw))
  have hzp := he z hz (a.stat_min hf hg hd hz (fun _ hw => hn hw))
  have eq : F x = F z := congrArg F (hxp.trans hzp.symm)
  apply a.lim_of_only
  intro w hw
  exact he w hw (a.stat_max hf hg hd hw (fun _ hr => (hm hr).trans (eq.le.trans (hn hw))))

theorem Arc.zero_slope {A : Basis4} (h : Exact4 A) {b : ℝ} {y : ℝ → Pt} (a : Arc b y)
    (hb : b ≤ A.B) {u v : Field} (hu : VC (mpd initPol) u) (hv : VC (mpd mixedPol) v)
    (z : Pt) (hz : z ∈ omega4 y) (hs : slopeV A b u v z = 0) : z = unit4 := by
  have ht : mv A.T (xi4 A z) = center z := h.invTS _
  have hx : Feasible (mv A.T (xi4 A z)) := ht.symm ▸ a.zone.feasible z hz
  have e : xi4 A z = 0 := by
    by_contra hn
    exact (neg_neg_of_pos (strict h hu hv a.hp hb hx hn)).ne hs
  rw [e] at ht
  funext i
  apply sub_eq_zero.mp
  change center z i = 0
  rw [← ht]
  simp [mv,lin]

theorem Arc.attract {A : Basis4} (h : Exact4 A) {b : ℝ} {y : ℝ → Pt} (a : Arc b y)
    (hb : b ≤ A.B) : Tendsto y atTop (𝓝 unit4) := by
  obtain ⟨f,hf⟩ := mzip_has initKeys initNums
  obtain ⟨m,hm⟩ := mzip_has mixedKeys mixedNums
  change Cov initPol f at hf
  change Cov mixedPol m at hm
  obtain ⟨u,hu⟩ := hf.jet
  obtain ⟨v,hv⟩ := hm.jet
  exact a.extreme_limit (F:=lyap A b f m) (G:=slopeV A b u v)
    (fun z hz => lyap_ca A b hf.cont hm.cont (a.away z hz))
    (slopeV_cont A b hu.grad_cov.cont hv.grad_cov.cont)
    (lyap_der h a hu hv) (a.zero_slope h hb hu.grad_cov hv.grad_cov)

end AGlob

/- Conclusion -/
namespace AGlob
open Bio.oncolytic_virotherapy_abernathy_conjecture
open Filter Topology
set_option maxHeartbeats 3000000

theorem physical_limit {A : Basis4} (h : Exact4 A) {b : ℝ} (hb : 0 < b) (hu : b ≤ A.B)
    {x : ℝ → Pt} (hs : IsSolution (nw b) x) (h0 : 0 < U (x 0)) :
    Tendsto x atTop (𝓝 (eq4 b)) := by
  have a := norm_arc hb (hu.trans h.blt.le) hs h0
  have p := ((physical_cont b).tendsto unit4).comp (a.attract h hu)
  exact p.congr (fun t => physical_norm hb (hu.trans h.b1.le) (x t))

/-- The parameter interval includes equality at the Hopf point. -/
theorem convergence_including_boundary :
    ∃ N₀ : ℝ, IsHopfThreshold N₀ ∧
      819194611143281390411/1000000000000000000000000 < N₀ ∧
      N₀ < 819194611143281390412/1000000000000000000000000 ∧
      ∀ N : ℝ, N₀ ≤ N → N < δ_V →
        ∃ P : State, IsPosEquilibrium N P ∧
          (∀ Q : State, IsPosEquilibrium N Q → Q = P) ∧
          ∀ x : ℝ → State, IsSolution N x → 0 < U (x 0) →
            Tendsto x atTop (𝓝 P) := by
  obtain ⟨A,h,he,hl,hr⟩ := threshold_exists
  have k := boundary_hopf h he
  refine ⟨nw A.B,k,hl,hr,?_⟩
  intro N hN hn
  obtain ⟨b,hb,hu,rfl⟩ := nw_cover (k.1.trans_le hN) hn
  have hl' := nw_comparison h.bpos.le hu.le hN
  exact ⟨eq4 b,eq_pos hb hu,fun _ e => eq_unique hb hu e,
    fun _ hs h0 => physical_limit h hb hl' hs h0⟩

end AGlob

namespace Bio.oncolytic_virotherapy_abernathy_conjecture

theorem proof : type_of% @Bio.oncolytic_virotherapy_abernathy_conjecture.statement := by
  obtain ⟨N₀,h,_,_,hp⟩ := AGlob.convergence_including_boundary
  refine ⟨N₀,h,?_⟩
  intro N hN hn
  obtain ⟨P,hP,_,hc⟩ := hp N hN.le hn
  exact ⟨P,hP,hc⟩

end Bio.oncolytic_virotherapy_abernathy_conjecture
