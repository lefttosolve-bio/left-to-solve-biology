import Mathlib
import Statements.«glucose-insulin-sdm-global-stability»

/-!
# Global stability of the single-delay glucose-insulin model

The theorem proof has the exact type of the proposed biology statement
in PR 40 by dreadloop. PR 120 by brightburrow gives an earlier proof at
the fitted delays. Here the fitted result follows from two closed intervals
covering every delay up to and including the first imaginary-root delay.
The parameters are the decimals in Li et al. (2012), PMC4332817,
Figures 1 to 5. The subject numbers refer to those fitted models.

Principal results in this file

* stability_through_crossing includes the first-crossing calculation,
  Lyapunov stability, convergence and well-posedness for each positive
  continuous history. The zero-delay case is included.
* stretch_goal covers the two half-open intervals from the problem.
  at_crossing handles both upper endpoints. precise_delays gives
  rational enclosures of width 10^(-12) minutes.
* transfer6, transfer8 and transfer13 give the delay-independent results.
  all_five_at_fits and all_five_at_zero collect the five complete claims.

Argument

Reduce to bounded entire solutions by time translations. Iterations of
one-sided integral bounds confine all such solutions. On these regions
exclude nonconstant solutions by a quadratic form applied to six signals
and their derivatives. Its integral cannot be negative by Plancherel and
a cutoff estimate. Its pointwise value is strictly negative off the zero
state. No periodicity, differentiability of initial histories, or prior
attraction is needed. Fit 27 also uses a short-delay frequency margin.

Three real symmetric forms are specified by decimal free entries and
exact corrections. At the critical frequency the Gram determinant and
its first derivative vanish exactly. The remaining signs are certified
by interval polynomials. In one variable use substitutions on intervals
and the unbounded ray. In two variables use weighted sums of squares and
a coefficient error bound that vanishes to fourth order at the origin.
The integer comparisons use kernel reduction. All sign checks and their
connection to the continuous equations are in the proof.

The section headings match the modular sources in the review package.
-/

noncomputable section
namespace Bio.glucose_insulin_sdm_global_stability

-- Full.Digits
section
open Polynomial Finset
namespace Pack

def half (b : ℕ) := 2^b
def radix (b : ℕ) := 2^(b+1)
def mask (b n : ℕ) := ((radix b)^n - 1)/(radix b - 1) * half b

lemma base (b : ℕ) : radix b = half b + half b := by
  rw [radix,pow_succ,half]; omega

lemma half_pos (b : ℕ) : 0 < half b := by unfold half; positivity
lemma rad_pos (b : ℕ) : 0 < radix b := by unfold radix; positivity
lemma rad_large (b : ℕ) : 1 < radix b := by rw [base]; have := half_pos b; omega

lemma mask_eq (b n : ℕ) : mask b n = (∑ i ∈ range n, (radix b)^i)*half b := by
  unfold mask
  have h := rad_large b
  rw [← geom_sum_mul_of_one_le h.le, Nat.mul_div_cancel _ (by omega)]

lemma mask_succ (b n : ℕ) :
    mask b (n+1) = half b + radix b * mask b n := by
  rw [mask_eq,mask_eq,Finset.sum_range_succ',pow_zero]
  simp only [pow_succ',← Finset.mul_sum]
  ring

lemma peel (p : ℕ[X]) (r : ℕ) :
    p.eval r = p.coeff 0 + r * (divX p).eval r := by
  have h := congrArg (Polynomial.eval r) (X_mul_divX_add p)
  rw [eval_add,eval_mul,eval_X,eval_C,add_comm] at h
  exact h.symm

lemma vanishes (p : ℕ[X]) (r : ℕ) (hr : 0 < r) (h : p.eval r = 0) (i : ℕ) :
    p.coeff i = 0 := by
  induction i generalizing p with
  | zero => rw [peel] at h; omega
  | succ i ih =>
    rw [peel] at h
    rw [← coeff_divX]
    exact ih _ ((mul_eq_zero.mp (show r * (divX p).eval r = 0 by omega)).resolve_left hr.ne')

lemma peel_mod {a m r : ℕ} (h : a < r) : (a+r*m)%r = a := by
  rw [Nat.add_mul_mod_self_left,Nat.mod_eq_of_lt h]

lemma peel_div {a m r : ℕ} (h : a < r) : (a+r*m)/r = m := by
  rw [Nat.add_mul_div_left _ _ (by omega), Nat.div_eq_of_lt h,zero_add]

def compareWords (b n x y mx my : ℕ) : Bool :=
  decide (mx < half b) && decide (my < half b) && decide (y ≤ mask b n) &&
    decide ((x + mask b n - y) &&& mask b n = mask b n)

lemma digits (b n : ℕ) (p q : ℕ[X])
    (hp : p.eval 1 < half b) (hq : q.eval 1 < half b)
    (hy : q.eval (radix b) ≤ mask b n)
    (hw : (p.eval (radix b) + mask b n - q.eval (radix b)) &&& mask b n = mask b n)
    (i : ℕ) : q.coeff i ≤ p.coeff i := by
  induction n generalizing p q i with
  | zero =>
    have hz : q.eval (radix b) = 0 := by simpa [mask] using hy
    rw [vanishes q _ (rad_pos _) hz]
    exact Nat.zero_le _
  | succ n ih =>
    rw [peel p] at hp
    rw [peel q] at hq
    simp only [one_mul] at hp hq
    have hm : half b < radix b := by rw [base];have := half_pos b;omega
    have hq' : q.coeff 0 < radix b := by omega
    have hy' : (divX q).eval (radix b) ≤ mask b n := by
      have ha : q.eval (radix b) / radix b ≤ mask b (n+1) / radix b := Nat.div_le_div_right hy
      rw [peel q,mask_succ,peel_div hq',peel_div hm] at ha
      exact ha
    let z := (divX p).eval (radix b) + mask b n - (divX q).eval (radix b)
    let u := p.coeff 0 + half b - q.coeff 0
    have hu : u < radix b := by unfold u; rw [base]; omega
    have hf : p.eval (radix b) + mask b (n+1) - q.eval (radix b) =
        u + radix b * z := by
      change _ = p.coeff 0 + half b - q.coeff 0 +
        radix b * ((divX p).eval (radix b) + mask b n - (divX q).eval (radix b))
      rw [peel p,peel q,mask_succ,Nat.mul_sub,Nat.mul_add]
      have hh := Nat.mul_le_mul_left (radix b) hy'
      omega
    rw [hf,mask_succ] at hw
    cases i with
    | zero =>
      have h := congrArg (fun a => a % radix b) hw
      change (_ &&& _) % radix b = _ % radix b at h
      rw [show ∀ a c, (a &&& c)%radix b = a%radix b &&& c%radix b from
        fun _ _ => Nat.and_mod_two_pow,peel_mod hu,peel_mod hm] at h
      have ht := (Nat.and_le_left (n := u) (m := half b))
      rw [h] at ht
      unfold u at ht
      omega
    | succ i =>
      have h := congrArg (fun a => a / radix b) hw
      change (_ &&& _) / radix b = _ / radix b at h
      rw [show ∀ a c, (a &&& c)/radix b = a/radix b &&& c/radix b from
        fun _ _ => Nat.and_div_two_pow,peel_div hu,peel_div hm] at h
      rw [← coeff_divX,← coeff_divX]
      exact ih _ _ (by omega) (by omega) hy' h i

theorem compare_sound (b n : ℕ) (p q : ℕ[X])
    (h : compareWords b n (p.eval (radix b)) (q.eval (radix b)) (p.eval 1) (q.eval 1) = true)
    (i : ℕ) : q.coeff i ≤ p.coeff i := by
  simp only [compareWords,Bool.and_eq_true,decide_eq_true_eq] at h
  exact digits b n p q h.1.1.1 h.1.1.2 h.1.2 h.2 i

end Pack
end

-- Full.Ball
section
open Polynomial Finset

namespace Pack

structure Ball where
  p : ℕ
  n : ℕ
  z : ℕ

namespace Ball

def plus (a b : Ball) : Ball := ⟨a.p+b.p,a.n+b.n,a.z+b.z⟩
def minus (a : Ball) : Ball := ⟨a.n,a.p,a.z⟩
def times (a b : Ball) : Ball :=
  ⟨a.p*b.p+a.n*b.n, a.n*b.p+a.p*b.n, a.z*b.z⟩
def nat (x : ℕ) : Ball := ⟨x,0,x⟩
def int (x : ℤ) : Ball := ⟨x.toNat,(-x).toNat,x.natAbs⟩

def Holds (a : Ball) (x : ℝ) : Prop :=
  2*a.p - a.z ≤ x ∧ x ≤ a.z - 2*a.n

lemma abs_iff {a : Ball} {x : ℝ} :
    a.Holds x ↔ |x - (a.p - a.n : ℝ)| ≤ a.z - (a.p+a.n : ℝ) := by
  rw [Holds,abs_le]
  constructor <;> rintro ⟨h,h'⟩ <;> constructor <;> linarith

lemma Holds.mag {a : Ball} {x : ℝ} (h : a.Holds x) : |x| ≤ (a.z:ℝ) := by
  obtain ⟨h1,h2⟩ := h
  exact abs_le.mpr ⟨by linarith [Nat.cast_nonneg (α := ℝ) a.p],
    by linarith [Nat.cast_nonneg (α := ℝ) a.n]⟩

lemma Holds.plus {a b : Ball} {x y : ℝ} (h : a.Holds x) (k : b.Holds y) :
    (a.plus b).Holds (x+y) := by
  simp only [Holds,Ball.plus,Nat.cast_add] at *
  constructor <;> linarith only [h.1,h.2,k.1,k.2]

lemma Holds.minus {a : Ball} {x : ℝ} (h : a.Holds x) : a.minus.Holds (-x) := by
  simp only [Holds,Ball.minus] at *
  constructor <;> linarith only [h.1,h.2]

lemma Holds.times {a b : Ball} {x y : ℝ} (h : a.Holds x) (k : b.Holds y) :
    (a.times b).Holds (x*y) := by
  have ha : |(a.p:ℝ) - a.n| ≤ a.p + (a.n:ℝ) := by
    simpa using (abs_sub (a.p:ℝ) (a.n:ℝ))
  have hab := abs_add_le ((x-(a.p-a.n:ℝ))*y) (((a.p-a.n:ℝ))*(y-(b.p-b.n:ℝ)))
  rw [abs_mul,abs_mul] at hab
  have h1 := mul_le_mul (abs_iff.mp h) k.mag (abs_nonneg _) ((abs_nonneg _).trans (abs_iff.mp h))
  have h2 := mul_le_mul ha (abs_iff.mp k) (abs_nonneg _) (by positivity)
  rw [abs_iff]
  simp only [Ball.times,Nat.cast_add,Nat.cast_mul]
  refine le_trans ?_ ((hab.trans (add_le_add h1 h2)).trans ?_)
  · exact le_of_eq (congrArg (abs : ℝ → ℝ) (by ring))
  exact le_of_eq (by ring)

lemma nat_holds (x : ℕ) : (nat x).Holds x := by
  simp only [nat,Holds,Nat.cast_zero]; constructor <;> linarith

lemma int_holds (x : ℤ) : (int x).Holds x := by
  rw [abs_iff]
  have h1 : ((x.toNat:ℕ):ℝ) - ((-x).toNat:ℝ) = x := by
    exact_mod_cast Int.toNat_sub_toNat_neg x
  have h2 : (x.natAbs:ℝ) = (x.toNat:ℝ) + ((-x).toNat:ℝ) := by
    exact_mod_cast (show x.natAbs = x.toNat + (-x).toNat by omega)
  simp only [int,h1,h2,sub_self,abs_zero,le_refl]

lemma zero : (Ball.mk 0 0 0).Holds 0 := by simp [Holds]

lemma sum {ι : Type} {s : Finset ι} {p n z : ι → ℕ} {x : ι → ℝ}
    (h : ∀ i ∈ s, (Ball.mk (p i) (n i) (z i)).Holds (x i)) :
    (Ball.mk (∑ i ∈ s, p i) (∑ i ∈ s, n i) (∑ i ∈ s, z i)).Holds (∑ i ∈ s, x i) := by
  simp only [Holds,Nat.cast_sum,Finset.mul_sum,← Finset.sum_sub_distrib] at *
  exact ⟨Finset.sum_le_sum (fun i hi => (h i hi).1),Finset.sum_le_sum (fun i hi => (h i hi).2)⟩

end Ball
end Pack
end

-- Full.Coeffs
section
open Polynomial Finset
namespace Pack

abbrev Code := ℕ → Ball

def add (a b : Code) : Code := fun t => (a t).plus (b t)
def neg (a : Code) : Code := fun t => (a t).minus
def sub (a b : Code) : Code := add a (neg b)
def mul (a b : Code) : Code := fun t => (a t).times (b t)
def lit (x : Ball) : Code := fun _ => x
def num (x : ℕ) : Code := lit (Ball.nat x)
def var : Code := fun t => Ball.nat t

def Covers (a : Code) (x : ℝ[X]) : Prop :=
  ∃ u v w : ℕ[X], (∀ t, a t = ⟨u.eval t,v.eval t,w.eval t⟩) ∧
    ∀ i, (Ball.mk (u.coeff i) (v.coeff i) (w.coeff i)).Holds (x.coeff i)

namespace Covers

lemma const {a : Ball} {x : ℝ} (h : a.Holds x) : Covers (lit a) (C x) := by
  refine ⟨C a.p,C a.n,C a.z,fun t => ?_,fun i => ?_⟩
  · simp [lit]
  by_cases hi : i = 0
  · simpa only [hi,coeff_C_zero] using h
  simpa only [coeff_C,if_neg hi] using Ball.zero

lemma nat (x : ℕ) : Covers (num x) (C (x:ℝ)) := const (Ball.nat_holds x)

lemma zero : Covers (num 0) 0 := by simpa using nat 0
lemma one : Covers (num 1) 1 := by simpa using nat 1

lemma var : Covers Pack.var X := by
  refine ⟨X,0,X,fun t => ?_,fun i => ?_⟩
  · simp [Pack.var,Ball.nat]
  by_cases hi : i = 1
  · simpa [hi,coeff_X,Ball.nat] using Ball.nat_holds 1
  simpa [coeff_X,Ne.symm hi] using Ball.zero

lemma plus {a b : Code} {x y : ℝ[X]} (h : Covers a x) (k : Covers b y) :
    Covers (add a b) (x+y) := by
  obtain ⟨p,n,z,h₁,h₂⟩ := h
  obtain ⟨q,m,t,k₁,k₂⟩ := k
  refine ⟨p+q,n+m,z+t,fun r => ?_,fun i => ?_⟩
  · simp [add,h₁,k₁,Ball.plus]
  simp only [coeff_add]
  exact (h₂ i).plus (k₂ i)

lemma minus {a : Code} {x : ℝ[X]} (h : Covers a x) : Covers (neg a) (-x) := by
  obtain ⟨p,n,z,h₁,h₂⟩ := h
  refine ⟨n,p,z,fun r => ?_,fun i => ?_⟩
  · simp [neg,h₁,Ball.minus]
  rw [coeff_neg]
  exact (h₂ i).minus

lemma diff {a b : Code} {x y : ℝ[X]} (h : Covers a x) (k : Covers b y) :
    Covers (sub a b) (x-y) := by
  rw [sub_eq_add_neg]
  exact h.plus k.minus

lemma times {a b : Code} {x y : ℝ[X]} (h : Covers a x) (k : Covers b y) :
    Covers (mul a b) (x*y) := by
  obtain ⟨p,n,z,h₁,h₂⟩ := h
  obtain ⟨q,m,t,k₁,k₂⟩ := k
  refine ⟨p*q+n*m,n*q+p*m,z*t,fun r => ?_,fun i => ?_⟩
  · simp [mul,h₁,k₁,Ball.times]
  simp only [coeff_add,coeff_mul,← Finset.sum_add_distrib]
  exact Ball.sum (fun j _ => (h₂ j.1).times (k₂ j.2))

end Covers

def checkRaw (b n : ℕ) (p m : Ball) : Bool :=
  compareWords b n (2*p.p) p.z (2*m.p) m.z

def check (b n : ℕ) (a : Code) : Bool := checkRaw b n (a (radix b)) (a 1)

theorem nonneg {a : Code} {x : ℝ[X]} (h : Covers a x) {b n : ℕ}
    (hv : check b n a = true) (i : ℕ) : 0 ≤ x.coeff i := by
  obtain ⟨p,m,z,h₁,h₂⟩ := h
  have hi : z.coeff i ≤ (p+p).coeff i := by
    apply compare_sound b n
    simp only [check,checkRaw,h₁,two_mul] at hv
    simpa only [eval_add] using hv
  rw [coeff_add] at hi
  have hm : (z.coeff i:ℝ) ≤ (p.coeff i:ℝ) + (p.coeff i:ℝ) := by exact_mod_cast hi
  exact le_trans (sub_nonneg.mpr (by rw [two_mul]; exact hm)) (h₂ i).1

lemma lower {a b : Code} {x y : ℝ[X]} (h : Covers a x) (k : Covers b y)
    {s n : ℕ} (hv : check s n (sub a b) = true) (i : ℕ) : y.coeff i ≤ x.coeff i := by
  have hc := nonneg (h.diff k) hv i
  rwa [coeff_sub,sub_nonneg] at hc

end Pack
end

-- Full.Book
section
open Polynomial
namespace Pack

abbrev Book := List Ball

def get : Book → ℕ → Ball
  | [],_ => Ball.nat 0
  | a::_,0 => a
  | _::l,i+1 => get l i

def BookOK (l : Book) (s : ℕ) (p : ℝ[X]) : Prop :=
  ∀ i, (get l i).Holds (s * p.coeff i)

def horner (f : Ball → Ball) : Book → Code
  | [] => num 0
  | a::l => add (lit (f a)) (mul var (horner f l))

def formal (f : Ball → ℝ) : Book → ℝ[X]
  | [] => 0
  | a::l => C (f a) + X * formal f l

lemma formal_coeff {f : Ball → ℝ} (hf : f (Ball.nat 0) = 0) (l : Book) (i : ℕ) :
    (formal f l).coeff i = f (get l i) := by
  induction l generalizing i with
  | nil => simp [formal,get,hf]
  | cons a l ih =>
    cases i with
    | zero => simp [formal,get]
    | succ i => simp [formal,get,coeff_X_mul,ih]

lemma recovers {f : Ball → Ball} {g : Ball → ℝ} (h : ∀ a, (f a).Holds (g a)) (l : Book) :
    Covers (horner f l) (formal g l) := by
  induction l with
  | nil => rw [horner,formal]; exact Covers.zero
  | cons a l ih =>
    rw [horner,formal]
    exact (Covers.const (h a)).plus (Covers.var.times ih)

def low (a : Ball) := (Ball.nat (2*a.p)).plus (Ball.nat a.z).minus
def high (a : Ball) := (Ball.nat a.z).plus (Ball.nat (2*a.n)).minus
def lo (a : Ball) : ℝ := 2*a.p-a.z
def hi (a : Ball) : ℝ := a.z-2*a.n

lemma low_ok (a : Ball) : (low a).Holds (lo a) := by
  simpa only [lo,hi,low,high,Nat.cast_mul,Nat.cast_ofNat,sub_eq_add_neg] using
    (Ball.nat_holds (2*a.p)).plus (Ball.nat_holds a.z).minus

lemma high_ok (a : Ball) : (high a).Holds (hi a) := by
  simpa only [lo,hi,low,high,Nat.cast_mul,Nat.cast_ofNat,sub_eq_add_neg] using
    (Ball.nat_holds a.z).plus (Ball.nat_holds (2*a.n)).minus

def transcribe (b n A s : ℕ) (a : Code) (l : Book) : Bool :=
  check b n (sub (mul (num s) a) (mul (num A) (horner low l))) &&
  check b n (sub (mul (num A) (horner high l)) (mul (num s) a))

theorem transcribed {A s b n : ℕ} {a : Code} {x : ℝ[X]} {l : Book}
    (hA : 0 < A) (h : Covers a (C (A:ℝ)*x)) (hv : transcribe b n A s a l = true) :
    BookOK l s x := by
  obtain ⟨hl,hu⟩ := Bool.and_eq_true_iff.mp hv
  intro i
  have hm := (Covers.nat s).times h
  have h1 := lower hm ((Covers.nat A).times (recovers low_ok l)) hl i
  have h2 := lower ((Covers.nat A).times (recovers high_ok l)) hm hu i
  have h₀ : lo (Ball.nat 0) = 0 := by simp [lo,Ball.nat]
  have h₁ : hi (Ball.nat 0) = 0 := by simp [hi,Ball.nat]
  rw [coeff_C_mul,formal_coeff h₀,coeff_C_mul,coeff_C_mul,mul_left_comm (s:ℝ)] at h1
  rw [coeff_C_mul,coeff_C_mul,coeff_C_mul,formal_coeff h₁,mul_left_comm (s:ℝ)] at h2
  have hpos : 0 < (A:ℝ) := Nat.cast_pos.mpr hA
  exact ⟨(mul_le_mul_iff_right₀ hpos).mp h1,(mul_le_mul_iff_right₀ hpos).mp h2⟩

lemma BookOK.cover {s : ℕ} {x : ℝ[X]} {l : Book} (h : BookOK l s x) :
    Covers (horner id l) (C (s:ℝ) * x) := by
  induction l generalizing x with
  | nil =>
    have he : C (s:ℝ)*x = 0 := by
      ext i
      have hf := h i
      simp [get,Ball.nat,Ball.Holds] at hf
      rw [coeff_zero,coeff_C_mul]
      exact le_antisymm hf.2 hf.1
    rw [he,horner]
    exact Covers.zero
  | cons a l ih =>
    have h' : BookOK l s (divX x) := by
      intro i
      rw [coeff_divX]
      exact h (i+1)
    have ha : a.Holds (s*x.coeff 0) := h 0
    rw [horner]
    have hc := (Covers.const ha).plus (Covers.var.times (ih h'))
    rw [map_mul,add_comm,mul_left_comm X,← mul_add,X_mul_divX_add] at hc
    exact hc

end Pack
end

-- Full.At
section
open Polynomial
namespace Pack

def At (t : ℝ) (a : Code) (x : ℝ) : Prop := ∃ p : ℝ[X], Covers a p ∧ p.eval t = x

def power (a : Code) : ℕ → Code
  | 0 => num 1
  | n+1 => mul (power a n) a

def checkPos (b n : ℕ) (a : Code) := check b n (sub a (num 1))

namespace At

lemma const {t x : ℝ} {a : Ball} (h : a.Holds x) : At t (lit a) x :=
  ⟨C x,Covers.const h,eval_C⟩

lemma var (t : ℝ) : At t Pack.var t := ⟨X,Covers.var,eval_X⟩

lemma nat (t : ℝ) (v : ℕ) : At t (num v) v := const (Ball.nat_holds v)
lemma zero (t : ℝ) : At t (num 0) 0 := by simpa using nat t 0
lemma one (t : ℝ) : At t (num 1) 1 := by simpa using nat t 1
lemma two (t : ℝ) : At t (num 2) 2 := by simpa using nat t 2

lemma plus {t x y : ℝ} {a b : Code} (h : At t a x) (k : At t b y) :
    At t (add a b) (x+y) := by
  obtain ⟨p,hp,rfl⟩ := h
  obtain ⟨q,hq,rfl⟩ := k
  exact ⟨_,hp.plus hq,eval_add⟩

lemma minus {t x : ℝ} {a : Code} (h : At t a x) : At t (neg a) (-x) := by
  obtain ⟨p,hp,rfl⟩ := h
  exact ⟨_,hp.minus,eval_neg _ _⟩

lemma diff {t x y : ℝ} {a b : Code} (h : At t a x) (k : At t b y) :
    At t (sub a b) (x-y) := by
  rw [sub_eq_add_neg]; exact h.plus k.minus

lemma times {t x y : ℝ} {a b : Code} (h : At t a x) (k : At t b y) :
    At t (mul a b) (x*y) := by
  obtain ⟨p,hp,rfl⟩ := h
  obtain ⟨q,hq,rfl⟩ := k
  exact ⟨_,hp.times hq,eval_mul⟩

lemma pow {t x : ℝ} {a : Code} (h : At t a x) (n : ℕ) : At t (power a n) (x^n) := by
  induction n with
  | zero => rw [power,pow_zero]; exact one t
  | succ n ih => rw [power,pow_succ]; exact ih.times h

lemma nn {t x : ℝ} {a : Code} (h : At t a x) (ht : 0 ≤ t) {b n : ℕ}
    (hv : check b n a = true) : 0 ≤ x := by
  obtain ⟨p,hp,rfl⟩ := h
  rw [eval_eq_sum_range]
  exact Finset.sum_nonneg fun i _ => mul_nonneg (nonneg hp hv _) (pow_nonneg ht _)

lemma pos {t x : ℝ} {a : Code} (h : At t a x) (ht : 0 ≤ t) {b n : ℕ}
    (hv : checkPos b n a = true) : 0 < x :=
  lt_of_lt_of_le one_pos (sub_nonneg.mp ((h.diff (one t)).nn ht hv))

end At
end Pack
end

-- Full.Ray
section
namespace Pack

structure Ray where
  left : ℕ
  right : ℕ

def at100 (k : ℕ) : ℝ := (k:ℝ)/100

def Ray.has (r : Ray) (x : ℝ) : Prop :=
  at100 r.left ≤ x ∧ (r.right = 0 ∨ x < at100 r.right)

def Ray.a (r : Ray) :=
  if r.right = 0 then add (num r.left) var
  else add (num r.left) (mul (num r.right) var)
def Ray.b (r : Ray) :=
  if r.right = 0 then num 100 else add (num 100) (mul (num 100) var)

theorem Ray.maps {r : Ray} {x : ℝ} (h : r.has x) :
    ∃ t d : ℝ, 0 ≤ t ∧ 0 < d ∧ At t r.a (x*d) ∧ At t r.b d := by
  obtain ⟨hl,hr⟩ := h
  unfold at100 at hl hr
  rw [div_le_iff₀ (by norm_num)] at hl
  by_cases h0 : r.right = 0
  · rw [a,b,if_pos h0,if_pos h0]
    let t := x * 100 - r.left
    refine ⟨t,(100:ℕ),sub_nonneg.mpr hl,by norm_num,?_,At.nat _ _⟩
    have h1 := (At.nat t r.left).plus (At.var t)
    rwa [show (r.left:ℝ) + t = x * ((100:ℕ):ℝ) by norm_num [t]] at h1
  have hh := (lt_div_iff₀ (by norm_num : (0:ℝ)<100)).mp (hr.resolve_left h0)
  rw [a,b,if_neg h0,if_neg h0]
  let t := (x*100-r.left)/(r.right-x*100)
  have ht : 0 ≤ t := div_nonneg (sub_nonneg.mpr hl) (sub_pos.mpr hh).le
  have he : t * (r.right-x*100) = x*100-r.left := div_mul_cancel₀ _ (sub_pos.mpr hh).ne'
  let d : ℝ := ((100:ℕ):ℝ) + ((100:ℕ):ℝ)*t
  refine ⟨t,d,ht,by unfold d;positivity,?_,(At.nat t 100).plus ((At.nat t 100).times (At.var t))⟩
  have h1 := (At.nat t r.left).plus ((At.nat t r.right).times (At.var t))
  rw [show (r.left:ℝ) + r.right * t = x*d by unfold d;push_cast;linarith only [he]] at h1
  exact h1

def chain (f : Ray → Bool) (u : ℕ) : ℕ → List ℕ → Bool
  | l,[] => f ⟨l,u⟩
  | l,k::ks => f ⟨l,k⟩ && chain f u k ks

theorem chain_sound {f : Ray → Bool} {x : ℝ} {l u : ℕ} {ks : List ℕ}
    {P : Prop} (h : chain f u l ks = true)
    (hv : ∀ r, r.has x → f r = true → P)
    (hx : (Ray.mk l u).has x) : P := by
  induction ks generalizing l with
  | nil => exact hv _ hx h
  | cons k ks ih =>
    rw [chain,Bool.and_eq_true] at h
    rcases lt_or_ge x (at100 k) with h1|h1
    · exact hv ⟨l,k⟩ ⟨hx.1,Or.inr h1⟩ h.1
    exact ih h.2 ⟨h1,hx.2⟩

end Pack
end

-- SDM.Spectral
section
open Set Filter Topology MeasureTheory FourierTransform
open scoped ContDiff SchwartzMap FourierTransform ComplexConjugate InnerProductSpace
namespace Spectral

def Test (f : ℝ → ℝ) : Prop := ContDiff ℝ ∞ f ∧ HasCompactSupport f
def ft (f : ℝ → ℝ) := 𝓕 (fun x => (f x : ℂ))

lemma Test.derivative {f : ℝ → ℝ} (hf : Test f) : Test (deriv f) :=
  ⟨ContDiff.deriv' (by simpa using hf.1), hf.2.deriv⟩

lemma Test.shift {f : ℝ → ℝ} (hf : Test f) (a : ℝ) : Test (fun t => f (t-a)) :=
  ⟨hf.1.comp (contDiff_id.sub contDiff_const),hf.2.comp_homeomorph (Homeomorph.subRight a)⟩

lemma Test.complexify {f : ℝ → ℝ} (hf : Test f) :
    ContDiff ℝ ∞ (fun t => (f t : ℂ)) ∧ HasCompactSupport (fun t => (f t : ℂ)) :=
  ⟨Complex.ofRealCLM.contDiff.comp hf.1,hf.2.comp_left (g := Complex.ofReal) Complex.ofReal_zero⟩

def Test.schwartz {f : ℝ → ℝ} (hf : Test f) : 𝓢(ℝ,ℂ) :=
  hf.complexify.2.toSchwartzMap hf.complexify.1

lemma Test.ft_eq {f : ℝ → ℝ} (hf : Test f) : ft f = (fun ξ => (𝓕 hf.schwartz : 𝓢(ℝ,ℂ)) ξ) := rfl

lemma ft_deriv {f : ℝ → ℝ} (hf : Test f) (ξ : ℝ) :
    ft (deriv f) ξ = Complex.I * ↑(2 * Real.pi * ξ) * ft f ξ := by
  let g : ℝ → ℂ := fun t => (f t : ℂ)
  have hd : deriv g = fun t => Complex.ofReal (deriv f t) := by
    funext t
    exact ((hf.1.differentiable (by simp) t).hasDerivAt.ofReal_comp).deriv
  have h1 : Integrable g := hf.schwartz.integrable
  have h2 : Integrable (deriv g) := by rw [hd]; exact hf.derivative.schwartz.integrable
  have h := congrFun (Real.fourier_deriv h1 (hf.complexify.1.differentiable (by simp)) h2) ξ
  rw [hd,smul_eq_mul] at h
  unfold ft
  rw [h]
  dsimp [g]
  push_cast
  ring

lemma ft_shift (f : ℝ → ℝ) (a ξ : ℝ) :
    ft (fun t => f (t-a)) ξ =
      Complex.exp (-Complex.I * ↑(2*Real.pi*ξ) * a) * ft f ξ := by
  have h := congrFun (Fourier.fourierIntegral_comp_add_right Real.fourierChar volume
    (fun x => (f x : ℂ)) (-a)) ξ
  simp only [Fourier.fourierIntegral_def,Function.comp_apply,← sub_eq_add_neg] at h
  unfold ft
  rw [Real.fourier_real_eq,Real.fourier_real_eq,h]
  rw [Circle.smul_def, Real.fourierChar_apply,smul_eq_mul]
  congr 2
  push_cast
  ring

lemma schwartz_product (f g : 𝓢(ℝ,ℂ)) :
    Integrable (fun t => inner ℂ (f t) (g t)) := by
  simp only [RCLike.inner_apply]
  exact (g.memLp 2).integrable_mul (f.memLp 2).star

lemma parseval_pair {f g : ℝ → ℝ} (hf : Test f) (hg : Test g) :
    Integrable (fun ξ => (conj (ft f ξ) * ft g ξ).re) ∧
    (∫ ξ, (conj (ft f ξ) * ft g ξ).re) = ∫ t, f t * g t := by
  rw [hf.ft_eq,hg.ft_eq]
  have h₁ := schwartz_product (𝓕 hf.schwartz) (𝓕 hg.schwartz)
  have h₂ := schwartz_product hf.schwartz hg.schwartz
  have heq := SchwartzMap.integral_inner_fourier_fourier hf.schwartz hg.schwartz
  have hh := ((integral_re h₁).trans (congrArg RCLike.re heq)).trans (integral_re h₂).symm
  simp only [RCLike.inner_apply'] at h₁ hh
  refine ⟨h₁.re,hh.trans ?_⟩
  apply integral_congr_ae
  filter_upwards with t
  change (conj (f t : ℂ) * (g t : ℂ)).re = _
  simp

def realForm {κ : Type} [Fintype κ] (Q : κ → κ → ℝ) (z : κ → ℝ) : ℝ :=
  ∑ i, ∑ j, Q i j * (z i * z j)

def complexForm {κ : Type} [Fintype κ] (Q : κ → κ → ℝ) (z : κ → ℂ) : ℝ :=
  ∑ i, ∑ j, Q i j * (conj (z i) * z j).re

lemma integral_double {κ : Type} [Fintype κ] (f : κ → κ → ℝ → ℝ)
    (hf : ∀ i j, Integrable (f i j)) :
    (∫ t, ∑ i, ∑ j, f i j t) = ∑ i, ∑ j, ∫ t, f i j t := by
  rw [integral_finsetSum _ (fun i _ => integrable_finsetSum _ (fun j _ => hf i j))]
  apply Finset.sum_congr rfl
  intro i _
  exact integral_finsetSum _ (fun j _ => hf i j)

lemma parseval {κ : Type} [Fintype κ] (Q : κ → κ → ℝ) (F : κ → ℝ → ℝ)
    (hf : ∀ i, Test (F i)) :
    (∫ ξ, complexForm Q (fun i => ft (F i) ξ)) = ∫ t, realForm Q (fun i => F i t) := by
  unfold complexForm realForm
  let g := fun i j ξ => Q i j * (conj (ft (F i) ξ) * ft (F j) ξ).re
  let f := fun i j t => Q i j * (F i t * F j t)
  have hg (i j) : Integrable (g i j) := (parseval_pair (hf i) (hf j)).1.const_mul _
  have he (i j) : Integrable (f i j) :=
    ((((hf i).1.continuous.mul (hf j).1.continuous).integrable_of_hasCompactSupport
      ((hf i).2.mul_right))).const_mul _
  rw [integral_double g hg,integral_double f he]
  refine Finset.sum_congr rfl fun i _ => Finset.sum_congr rfl fun j _ => ?_
  dsimp only [g,f]
  rw [integral_const_mul,integral_const_mul,(parseval_pair (hf i) (hf j)).2]

end Spectral
end

-- SDM.Observations
section
open MeasureTheory Set Topology FourierTransform
open scoped ContDiff FourierTransform SchwartzMap
namespace Spectral

lemma Test.plus {f g : ℝ → ℝ} (hf : Test f) (hg : Test g) : Test (fun t => f t + g t) :=
  ⟨hf.1.add hg.1,hf.2.add hg.2⟩

lemma Test.scale {f : ℝ → ℝ} (hf : Test f) (c : ℝ) : Test (fun t => c*f t) :=
  ⟨contDiff_const.mul hf.1, hf.2.comp_left (g := fun x => c*x) (mul_zero _)⟩

lemma ft_plus {f g : ℝ → ℝ} (hf : Test f) (hg : Test g) (ξ : ℝ) :
    ft (fun t => f t + g t) ξ = ft f ξ + ft g ξ := by
  have he : (fun t => ((f t + g t : ℝ) : ℂ)) =
      ⇑(hf.schwartz + hg.schwartz) := by
    funext t
    exact Complex.ofReal_add _ _
  unfold ft
  rw [he,← SchwartzMap.fourier_coe,FourierTransform.fourier_add]
  rfl

lemma ft_scale (f : ℝ → ℝ) (c ξ : ℝ) :
    ft (fun t => c * f t) ξ = (c:ℂ) * ft f ξ := by
  unfold ft
  rw [Real.fourier_real_eq,Real.fourier_real_eq,← integral_const_mul]
  apply integral_congr_ae
  filter_upwards with t
  simp only [Circle.smul_def,smul_eq_mul, Complex.ofReal_mul]
  ring

abbrev Key (ι : Type) := Bool × ι × Fin 3
abbrev Row (ι : Type) := List (ℝ × Key ι)

def takeD (k : Fin 3) (f : ℝ → ℝ) : ℝ → ℝ :=
  (deriv (𝕜 := ℝ) (F := ℝ))^[k.val] f

lemma takeD_test {f : ℝ → ℝ} (hf : Test f) (k : Fin 3) : Test (takeD k f) := by
  fin_cases k
  · exact hf
  · exact hf.derivative
  · exact hf.derivative.derivative

lemma ft_takeD {f : ℝ → ℝ} (hf : Test f) (k : Fin 3) (ξ : ℝ) :
    ft (takeD k f) ξ = (Complex.I * ↑(2*Real.pi*ξ)) ^ (k.val) * ft f ξ := by
  fin_cases k
  · change ft f ξ = _ ^ (0:ℕ) * _
    rw [pow_zero, one_mul]
  · change ft (deriv f) ξ = _ ^ (1:ℕ) * _
    rw [pow_one, ft_deriv hf]
  · change ft (deriv (deriv f)) ξ = _ ^ (2:ℕ) * _
    simp only [ft_deriv hf.derivative, ft_deriv hf, sq, mul_assoc]

def sample {ι : Type} (θ : ℝ) (g : ι → ℝ → ℝ) (t : ℝ) (k : Key ι) : ℝ :=
  takeD k.2.2 (g k.2.1) (t - if k.1 then θ else 0)

def wave {ι : Type} (θ σ : ℝ) (z : ι → ℂ) (k : Key ι) : ℂ :=
  Complex.exp (-Complex.I * σ * ↑(if k.1 then θ else (0:ℝ))) *
    ((Complex.I * σ) ^ k.2.2.val * z k.2.1)

def observe {ι : Type} (r : Row ι) (a : Key ι → ℝ) : ℝ :=
  (r.map fun z => z.1 * a z.2).sum

def symbol {ι : Type} (r : Row ι) (a : Key ι → ℂ) : ℂ :=
  (r.map fun z => (z.1:ℂ) * a z.2).sum

lemma observe_fourier {ι : Type} (r : Row ι) {g : ι → ℝ → ℝ} (hg : ∀ i, Test (g i))
    (θ : ℝ) :
    Test (fun t => observe r (sample θ g t)) ∧
    ∀ ξ, ft (fun t => observe r (sample θ g t)) ξ =
      symbol r (wave θ (2*Real.pi*ξ) (fun i => ft (g i) ξ)) := by
  induction r with
  | nil =>
    have hz : Test (fun _ : ℝ => (0:ℝ)) := ⟨contDiff_const,HasCompactSupport.zero⟩
    simp only [observe, symbol, List.map_nil, List.sum_nil]
    refine ⟨hz,?_⟩
    intro ξ
    rw [ft,Real.fourier_real_eq]
    simp
  | cons z r ih =>
    obtain ⟨c,k⟩ := z
    have hf := ((takeD_test (hg k.2.1) k.2.2).shift (if k.1 then θ else 0)).scale c
    have hobs (a : Key ι → ℝ) : observe ((c,k)::r) a = c*a k + observe r a := by
      simp [observe]
    have hs (a : Key ι → ℂ) : symbol ((c,k)::r) a = (c:ℂ)*a k + symbol r a := by
      simp [symbol]
    simp only [hobs,hs]
    refine ⟨hf.plus ih.1,?_⟩
    intro ξ
    change Test (fun t => c * sample θ g t k) at hf
    rw [ft_plus hf ih.1,ft_scale,ih.2]
    simp only [sample,ft_shift,ft_takeD (hg k.2.1),wave]

def NonnegativeSymbol {ι κ : Type} [Fintype κ] (θ : ℝ) (A : κ → Row ι)
    (Q : κ → κ → ℝ) : Prop :=
  ∀ (σ : ℝ) (z : ι → ℂ), 0 ≤ complexForm Q (fun i => symbol (A i) (wave θ σ z))

def density {ι κ : Type} [Fintype κ] (θ : ℝ) (A : κ → Row ι)
    (Q : κ → κ → ℝ) (g : ι → ℝ → ℝ) (t : ℝ) : ℝ :=
  realForm Q (fun i => observe (A i) (sample θ g t))

theorem integrated {ι κ : Type} [Fintype κ] {θ : ℝ} {A : κ → Row ι}
    {Q : κ → κ → ℝ} (h : NonnegativeSymbol θ A Q)
    {g : ι → ℝ → ℝ} (hg : ∀ i, Test (g i)) :
    0 ≤ ∫ t, density θ A Q g t := by
  let f := fun i t => observe (A i) (sample θ g t)
  have hf (i) : Test (f i) := (observe_fourier (A i) hg θ).1
  change 0 ≤ ∫ t, realForm Q (fun i => f i t)
  rw [← parseval Q f hf]
  apply integral_nonneg
  intro ξ
  have he (i) : ft (f i) ξ = symbol (A i) (wave θ (2*Real.pi*ξ) (fun j => ft (g j) ξ)) :=
    (observe_fourier (A i) hg θ).2 ξ
  simp_rw [he]
  exact h _ _

end Spectral
end

-- SDM.Window
section
open Set Filter Topology MeasureTheory
namespace Spectral

def Decays (f : ℝ → ℝ) : Prop :=
  ∀ ε : ℝ, 0 < ε → ∃ R ≥ (0:ℝ), ∀ t : ℝ, R ≤ |t| → |f t| < ε

lemma bounded_mass_decay {f : ℝ → ℝ} (hf : UniformContinuous f) (hn : ∀ t, 0 ≤ f t)
    {C : ℝ} (hc : ∀ T : ℝ, 0 ≤ T → (∫ s in -T..T, f s) ≤ C) : Decays f := by
  intro ε he
  obtain ⟨δ,hδ,hcont⟩ := Metric.uniformContinuous_iff.mp hf (ε/2) (half_pos he)
  let M := {r : ℝ | ∃ a b : ℝ, a ≤ b ∧ r = ∫ t in a..b, f t}
  have hM : M.Nonempty := ⟨0,0,0,le_rfl,by simp⟩
  have hb : BddAbove M := by
    refine ⟨C,?_⟩
    rintro r ⟨a,b,hab,rfl⟩
    let R := |a|+|b|
    exact (intervalIntegral.integral_mono_interval
      (by dsimp [R];linarith [neg_le_abs a,abs_nonneg b] : -R ≤ a)
      hab (by dsimp [R];linarith [le_abs_self b,abs_nonneg a] : b ≤ R)
      (Eventually.of_forall hn) (hf.continuous.intervalIntegrable _ _)).trans
        (hc R (by dsimp [R];positivity))
  have hpos := mul_pos (half_pos hδ) (half_pos he)
  obtain ⟨z,⟨a,b,hab,rfl⟩,hz⟩ := exists_lt_of_lt_csSup hM
    (sub_lt_self (sSup M) hpos)
  have bd (u v : ℝ) (huv : u ≤ v) : (∫ t in u..v, f t) ≤ sSup M :=
    le_csSup hb ⟨u,v,huv,rfl⟩
  have int := hf.continuous.intervalIntegrable (μ := volume)
  refine ⟨|a|+|b|,by positivity,?_⟩
  intro t ht
  rw [abs_of_nonneg (hn t)]
  by_contra! ht'
  have low {u v : ℝ} (huv : u ≤ v) (hl : t-δ/2 ≤ u) (hr : v ≤ t+δ/2) :
      (v-u)*(ε/2) ≤ ∫ x in u..v, f x := by
    have hle : (∫ _x in u..v, ε/2) ≤ ∫ x in u..v, f x := by
      apply intervalIntegral.integral_mono_on huv intervalIntegrable_const (int u v)
      intro x hx
      have hh := hcont (show dist x t < δ by
        rw [Real.dist_eq, abs_lt]; constructor <;> linarith [hx.1,hx.2])
      rw [Real.dist_eq, abs_lt] at hh
      linarith [hh.1]
    simpa only [intervalIntegral.integral_const,smul_eq_mul] using hle
  rcases le_total 0 t with h|h
  · rw [abs_of_nonneg h] at ht
    have hbt : b ≤ t := by linarith [le_abs_self b,abs_nonneg a]
    have h1 := intervalIntegral.integral_nonneg (μ := volume) hbt (fun x _ => hn x)
    have h2 := low (u := t) (v := t+δ/2) (by linarith) (by linarith) le_rfl
    have h3 := bd a (t+δ/2) (by linarith)
    rw [← intervalIntegral.integral_add_adjacent_intervals (int a t) (int t (t+δ/2)),
      ← intervalIntegral.integral_add_adjacent_intervals (int a b) (int b t)] at h3
    linarith only [h1,h2,h3,hz]
  · rw [abs_of_nonpos h] at ht
    have hta : t ≤ a := by linarith [neg_le_abs a,abs_nonneg b]
    have h1 := intervalIntegral.integral_nonneg (μ := volume) hta (fun x _ => hn x)
    have h2 := low (u := t-δ/2) (v := t) (by linarith) le_rfl (by linarith)
    have h3 := bd (t-δ/2) b (by linarith)
    rw [← intervalIntegral.integral_add_adjacent_intervals (int (t-δ/2) t) (int t b),
      ← intervalIntegral.integral_add_adjacent_intervals (int t a) (int a b)] at h3
    linarith only [h1,h2,h3,hz]

lemma strip_bound {f g : ℝ → ℝ} {D T r : ℝ} (hD : 0 < D) (hT : 0 ≤ T)
    (hg : Continuous g) (hpos : 0 ≤ ∫ t, g t)
    (hcore : ∀ t, |t| ≤ T → g t = -f t)
    (hzero : ∀ t, T+D ≤ |t| → g t = 0)
    (hbd : ∀ t, T ≤ |t| → g t ≤ r) :
    (∫ t in -T..T, f t) ≤ 2*D*r := by
  have gi := hg.intervalIntegrable (μ := volume)
  have houter : (∫ t in -(T+D)..T+D, g t) = ∫ t, g t := by
    rw [intervalIntegral.integral_of_le (by linarith)]
    apply setIntegral_eq_integral_of_forall_compl_eq_zero
    intro t ht
    apply hzero
    by_contra! H
    exact ht ⟨(abs_lt.mp H).1,(abs_lt.mp H).2.le⟩
  have hmid : (∫ t in -T..T, g t) = -(∫ t in -T..T, f t) := by
    rw [← intervalIntegral.integral_neg]
    apply intervalIntegral.integral_congr
    intro t ht
    rw [uIcc_of_le (by linarith)] at ht
    exact hcore t (abs_le.mpr ht)
  have hl : (∫ t in -(T+D)..-T, g t) ≤ D*r := by
    have h := intervalIntegral.integral_mono_on (show -(T+D) ≤ -T by linarith)
      (gi _ _) (intervalIntegrable_const (c := r)) (fun x hx => hbd x (by
        linarith [neg_le_abs x,hx.2]))
    rw [intervalIntegral.integral_const,smul_eq_mul] at h
    linarith only [h]
  have hr : (∫ t in T..T+D, g t) ≤ D*r := by
    have h := intervalIntegral.integral_mono_on (show T ≤ T+D by linarith)
      (gi _ _) (intervalIntegrable_const (c := r)) (fun x hx =>
        hbd x (hx.1.trans (le_abs_self x)))
    rw [intervalIntegral.integral_const,smul_eq_mul] at h
    linarith only [h]
  rw [← houter,← intervalIntegral.integral_add_adjacent_intervals (gi (-(T+D)) T) (gi T (T+D)),
    ← intervalIntegral.integral_add_adjacent_intervals (gi (-(T+D)) (-T)) (gi (-T) T),hmid] at hpos
  linarith only [hl,hr,hpos]

theorem window_vanish {D : ℝ} {f : ℝ → ℝ} (hD : 0 < D) (hf : UniformContinuous f)
    (hn : ∀ t, 0 ≤ f t) (g : ℝ → ℝ → ℝ)
    (hg : ∀ T ≥ 0, Continuous (g T))
    (hpos : ∀ T ≥ 0, 0 ≤ ∫ t, g T t)
    (hcore : ∀ T ≥ 0, ∀ t, |t| ≤ T → g T t = -f t)
    (hzero : ∀ T ≥ 0, ∀ t, T+D ≤ |t| → g T t = 0)
    (hbd : ∃ C, ∀ T ≥ 0, ∀ t, T ≤ |t| → g T t ≤ C)
    (hsmall : Decays f → ∀ ε : ℝ, 0 < ε →
      ∃ T₀ ≥ (0:ℝ), ∀ T ≥ T₀, ∀ t, T ≤ |t| → g T t ≤ ε) :
    ∀ t, f t = 0 := by
  obtain ⟨C,hC⟩ := hbd
  have hd := bounded_mass_decay hf hn (C := 2*D*C) (fun T ht =>
    strip_bound hD ht (hg T ht) (hpos T ht) (hcore T ht) (hzero T ht) (hC T ht))
  intro t
  apply le_antisymm _ (hn t)
  by_contra! h
  let b := |t|+1
  let M := ∫ x in -b..b, f x
  have hb : 0 < b := by dsimp [b]; positivity
  have hM : 0 < M := intervalIntegral.integral_pos (by linarith)
    hf.continuous.continuousOn (fun s _ => hn s)
    ⟨t,abs_le.mp (by dsimp [b]; linarith),h⟩
  obtain ⟨T₀,h₀,h'⟩ := hsmall hd (M/(4*D)) (by positivity)
  let T := max T₀ b
  have ht : 0 ≤ T := h₀.trans (le_max_left _ _)
  have h1 : b ≤ T := le_max_right _ _
  have h2 : M ≤ ∫ x in -T..T, f x := intervalIntegral.integral_mono_interval
    (neg_le_neg h1) (by linarith) h1 (Eventually.of_forall hn) (hf.continuous.intervalIntegrable _ _)
  have h3 := strip_bound hD ht (hg T ht) (hpos T ht) (hcore T ht) (hzero T ht)
    (h' T (le_max_left _ _))
  have h4 := h2.trans h3
  field_simp at h4
  linarith

end Spectral
end

-- SDM.Cutoff
section
open Set Filter Topology
open scoped ContDiff
namespace Spectral

lemma smooth_D {f : ℝ → ℝ} (h : ContDiff ℝ ∞ f) : ContDiff ℝ ∞ (deriv f) :=
  ContDiff.deriv' (by simpa using h)

lemma diff_smooth {f : ℝ → ℝ} (h : ContDiff ℝ ∞ f) : Differentiable ℝ f :=
  h.differentiable (by simp)

lemma smooth_takeD {f : ℝ → ℝ} (h : ContDiff ℝ ∞ f) (k : Fin 3) : ContDiff ℝ ∞ (takeD k f) := by
  fin_cases k
  · exact h
  · exact smooth_D h
  · exact smooth_D (smooth_D h)

lemma takeD_local {f g : ℝ → ℝ} {t : ℝ} (he : f =ᶠ[𝓝 t] g) (k : Fin 3) :
    takeD k f t = takeD k g t := by
  fin_cases k
  · exact he.eq_of_nhds
  · exact he.deriv_eq
  · exact he.deriv.deriv_eq

lemma takeD_zero (k : Fin 3) (t : ℝ) : takeD k (fun _ => 0) t = 0 := by
  fin_cases k
  · rfl
  · exact deriv_const _ _
  · change deriv (deriv (fun _ : ℝ => (0:ℝ))) t = 0
    simp

lemma translated_D {f : ℝ → ℝ} (h : ContDiff ℝ ∞ f) (a : ℝ) :
    deriv (fun x => f (x+a)) = fun x => deriv f (x+a) := by
  funext x
  have H := ((diff_smooth h (x+a)).hasDerivAt.comp x ((hasDerivAt_id' x).add_const a)).deriv
  simpa only [Function.comp_def,mul_one] using H

lemma translated_takeD {f : ℝ → ℝ} (h : ContDiff ℝ ∞ f) (a x : ℝ) (k : Fin 3) :
    takeD k (fun y => f (y+a)) x = takeD k f (x+a) := by
  fin_cases k
  · rfl
  · exact congrFun (translated_D h a) x
  · change deriv (deriv (fun y => f (y+a))) x = deriv (deriv f) (x+a)
    rw [translated_D h,translated_D (smooth_D h)]

lemma sub_takeD {f g : ℝ → ℝ} (hf : ContDiff ℝ ∞ f) (hg : ContDiff ℝ ∞ g)
    (k : Fin 3) (t : ℝ) : takeD k (fun s => f s - g s) t = takeD k f t - takeD k g t := by
  have hd : deriv (fun s => f s - g s) = fun s => deriv f s - deriv g s :=
    funext fun s => deriv_fun_sub (diff_smooth hf s) (diff_smooth hg s)
  fin_cases k
  · rfl
  · exact congrFun hd t
  · change deriv (deriv (fun s => f s - g s)) t = deriv (deriv f) t - deriv (deriv g) t
    rw [hd, deriv_fun_sub (diff_smooth (smooth_D hf) t) (diff_smooth (smooth_D hg) t)]

lemma product_takeD {f g : ℝ → ℝ} (hf : ContDiff ℝ ∞ f) (hg : ContDiff ℝ ∞ g)
    {B b t : ℝ} (h₁ : ∀ k : Fin 3, |takeD k f t| ≤ B)
    (h₂ : ∀ k : Fin 3, |takeD k g t| ≤ b) (k : Fin 3) :
    |takeD k (fun s => f s * g s) t| ≤ 4 * B * b := by
  have hb := (abs_nonneg _).trans (h₂ 0)
  have hB := (abs_nonneg _).trans (h₁ 0)
  have hmul (i j : Fin 3) : |takeD i f t * takeD j g t| ≤ B*b := by
    rw [abs_mul]
    exact mul_le_mul (h₁ i) (h₂ j) (abs_nonneg _) hB
  have hd : deriv (fun s => f s * g s) = fun s => deriv f s * g s + f s * deriv g s :=
    funext fun s => deriv_fun_mul (diff_smooth hf s) (diff_smooth hg s)
  have hn := mul_nonneg hB hb
  fin_cases k
  · exact (hmul 0 0).trans (by linarith)
  · change |deriv (fun s => f s * g s) t| ≤ _
    rw [hd]
    apply le_trans (abs_add_le _ _)
    have h := add_le_add (hmul 1 0) (hmul 0 1)
    exact h.trans (by linarith)
  · change |deriv (deriv (fun s => f s * g s)) t| ≤ _
    have hf' := diff_smooth hf t
    have hg' := diff_smooth hg t
    have hf'' := diff_smooth (smooth_D hf) t
    have hg'' := diff_smooth (smooth_D hg) t
    have ha : DifferentiableAt ℝ (fun s => deriv f s * g s) t := hf''.mul hg'
    have hb' : DifferentiableAt ℝ (fun s => f s * deriv g s) t := hf'.mul hg''
    rw [hd,deriv_fun_add ha hb',
      deriv_fun_mul hf'' hg',deriv_fun_mul hf' hg'']
    have h := add_le_add (add_le_add (hmul 2 0) (hmul 1 1)) (add_le_add (hmul 1 1) (hmul 0 2))
    exact (abs_add_le _ _).trans ((add_le_add (abs_add_le _ _) (abs_add_le _ _)).trans
      (h.trans (by linarith)))

def mask (R x : ℝ) :=
  Real.smoothTransition (x+(R+2))-Real.smoothTransition (x+(-R-1))

lemma mask_smooth (R : ℝ) : ContDiff ℝ ∞ (mask R) :=
  (Real.smoothTransition.contDiff.comp (contDiff_id.add contDiff_const)).sub
    (Real.smoothTransition.contDiff.comp (contDiff_id.add contDiff_const))

lemma mask_bounds : ∃ B > 0, ∀ R x : ℝ, ∀ k : Fin 3, |takeD k (mask R) x| ≤ B := by
  have hc : ContDiff ℝ ∞ Real.smoothTransition := Real.smoothTransition.contDiff
  have h1 : Continuous (fun z : Fin 3 × ℝ => takeD z.1 Real.smoothTransition z.2) := by
    rw [continuous_prod_of_discrete_left]
    exact fun k => (smooth_takeD hc k).continuous
  have hs : IsCompact ((univ : Set (Fin 3)) ×ˢ Icc (0:ℝ) 1) :=
    isCompact_univ.prod isCompact_Icc
  obtain ⟨C,hC⟩ := hs.exists_bound_of_continuousOn h1.continuousOn
  let L := max 1 C
  have hL : 1 ≤ L := le_max_left _ _
  have h (x : ℝ) (k : Fin 3) : |takeD k Real.smoothTransition x| ≤ L := by
    by_cases hx : x ∈ Icc (0:ℝ) 1
    · have hb := hC (k,x) ⟨mem_univ _,hx⟩
      rw [Real.norm_eq_abs] at hb
      exact hb.trans (le_max_right _ _)
    have he : ∃ z : ℝ, |z| ≤ 1 ∧ Real.smoothTransition =ᶠ[𝓝 x] (fun _ => z) := by
      rcases lt_or_ge x 0 with ht|ht
      · refine ⟨0,by norm_num,?_⟩
        filter_upwards [Iio_mem_nhds ht] with s hs'
        exact Real.smoothTransition.zero_of_nonpos (mem_Iio.mp hs').le
      have hgt : 1 < x := lt_of_not_ge fun h' => hx ⟨ht,h'⟩
      refine ⟨1,by norm_num,?_⟩
      filter_upwards [Ioi_mem_nhds hgt] with s hs'
      exact Real.smoothTransition.one_of_one_le (mem_Ioi.mp hs').le
    obtain ⟨z,hz,heq⟩ := he
    rw [takeD_local heq]
    apply le_trans _ hL
    fin_cases k
    · exact hz
    · change |deriv (fun _ : ℝ => z) x| ≤ 1
      simp
    · change |deriv (deriv (fun _ : ℝ => z)) x| ≤ 1
      simp
  refine ⟨L+L,by linarith,?_⟩
  intro R x k
  have hshift (a : ℝ) : ContDiff ℝ ∞ (fun t => Real.smoothTransition (t+a)) :=
    hc.comp (contDiff_id.add contDiff_const)
  unfold mask
  rw [sub_takeD (hshift _) (hshift _),translated_takeD hc,translated_takeD hc]
  exact (abs_sub _ _).trans (add_le_add (h _ _) (h _ _))

lemma mask_inside {R t : ℝ} (h : |t| ≤ R) : mask R =ᶠ[𝓝 t] (fun _ => 1) := by
  have ht := abs_le.mp h
  filter_upwards [Ioo_mem_nhds (show -R-1<t by linarith) (show t<R+1 by linarith)] with x hx
  rw [mask,Real.smoothTransition.one_of_one_le (by linarith [hx.1]),
    Real.smoothTransition.zero_of_nonpos (by linarith [hx.2]),sub_zero]

lemma mask_outside {R t : ℝ} (hr : 0 ≤ R) (h : R+3 ≤ |t|) :
    mask R =ᶠ[𝓝 t] (fun _ => 0) := by
  rcases le_total t 0 with ht|ht
  · rw [abs_of_nonpos ht] at h
    filter_upwards [Iio_mem_nhds (show t < -R-2 by linarith)] with x hx
    have hx' := mem_Iio.mp hx
    rw [mask,Real.smoothTransition.zero_of_nonpos (by linarith),
      Real.smoothTransition.zero_of_nonpos (by linarith),sub_self]
  rw [abs_of_nonneg ht] at h
  filter_upwards [Ioi_mem_nhds (show R+2 < t by linarith)] with x hx
  have hx' := mem_Ioi.mp hx
  rw [mask,Real.smoothTransition.one_of_one_le (by linarith),
    Real.smoothTransition.one_of_one_le (by linarith),sub_self]

lemma mask_test {f : ℝ → ℝ} (h : ContDiff ℝ ∞ f) {R : ℝ} (hR : 0 ≤ R) :
    Test (fun t => mask R t * f t) := by
  refine ⟨(mask_smooth R).mul h,
    HasCompactSupport.of_support_subset_isCompact (isCompact_Icc (a := -(R+3)) (b := R+3)) ?_⟩
  intro x hx
  apply abs_le.mp
  by_contra! h'
  have heq := (mask_outside hR h'.le).eq_of_nhds
  exact hx (by change mask R x * f x = 0; rw [heq,zero_mul])

end Spectral
end

-- SDM.Separation
section
open Set Filter Topology MeasureTheory
open scoped ContDiff
namespace Spectral

lemma observe_cont {ι : Type} (r : Row ι) : Continuous (observe r) := by
  induction r with
  | nil => exact continuous_const
  | cons a r ih =>
    exact (continuous_const.mul (continuous_apply a.2)).add ih

def form {ι κ : Type} [Fintype κ] (A : κ → Row ι)
    (Q : κ → κ → ℝ) (z : Key ι → ℝ) : ℝ :=
  realForm Q (fun i => observe (A i) z)

lemma form_cont {ι κ : Type} [Fintype κ] (A : κ → Row ι) (Q : κ → κ → ℝ) :
    Continuous (form A Q) := by
  unfold form realForm
  exact continuous_finsetSum _ fun i _ => continuous_finsetSum _ fun j _ =>
    continuous_const.mul ((observe_cont (A i)).mul (observe_cont (A j)))

lemma form_zero {ι κ : Type} [Fintype κ] (A : κ → Row ι) (Q : κ → κ → ℝ) :
    form A Q 0 = 0 := by
  have h (r : Row ι) : observe r 0 = 0 := by
    induction r with
    | nil => rfl
    | cons a r ih => change a.1 * 0 + observe r 0 = 0; rw [mul_zero,ih,add_zero]
  simp [form, realForm, h]

lemma sample_cont {ι : Type} (θ : ℝ) {g : ι → ℝ → ℝ} (hg : ∀ i, ContDiff ℝ ∞ (g i)) :
    Continuous (sample θ g) := by
  apply continuous_pi
  intro k
  exact (smooth_takeD (hg k.2.1) k.2.2).continuous.comp (continuous_id.sub continuous_const)

def cut {ι : Type} (θ : ℝ) (g : ι → ℝ → ℝ) (T : ℝ) (i : ι) (x : ℝ) :=
  mask (T+θ) x * g i x

lemma offset_bounds (θ : ℝ) (hθ : 0 ≤ θ) (t : ℝ) (b : Bool) :
    |t| - θ ≤ |t - if b then θ else 0| ∧ |t - if b then θ else 0| ≤ |t|+θ := by
  cases b
  · simp [hθ]
  · simp only [if_true]
    have h := abs_sub_abs_le_abs_sub t θ
    rw [abs_of_nonneg hθ] at h
    exact ⟨h,(abs_sub t θ).trans_eq (by rw [abs_of_nonneg hθ])⟩

lemma cut_core {ι : Type} {θ : ℝ} (hθ : 0 ≤ θ) (g : ι → ℝ → ℝ) {t T : ℝ} (ht : |t| ≤ T) :
    sample θ (cut θ g T) t = sample θ g t := by
  funext k
  have h := mask_inside ((offset_bounds θ hθ t k.1).2.trans (add_le_add ht le_rfl))
  apply takeD_local
  filter_upwards [h] with s hs
  rw [cut, hs, one_mul]

lemma cut_zero {ι : Type} {θ : ℝ} (hθ : 0 ≤ θ) (g : ι → ℝ → ℝ) {t T : ℝ} (hT : 0 ≤ T)
    (ht : T+(2*θ+3) ≤ |t|) : sample θ (cut θ g T) t = 0 := by
  funext k
  let x := t - if k.1 then θ else 0
  have hx : T+θ+3 ≤ |x| := le_trans (by linarith) (offset_bounds θ hθ t k.1).1
  have h := mask_outside (add_nonneg hT hθ) hx
  have he : cut θ g T k.2.1 =ᶠ[𝓝 x] (fun _ => 0) := by
    filter_upwards [h] with s hs
    rw [cut,hs,zero_mul]
  exact (takeD_local he k.2.2).trans (takeD_zero _ _)

lemma cut_bound {ι : Type} [Fintype ι] {θ : ℝ} (hθ : 0 ≤ θ)
    {g : ι → ℝ → ℝ} (hg : ∀ i, ContDiff ℝ ∞ (g i))
    {B : ℝ} (hB : 0 < B) (hc : ∀ R x : ℝ, ∀ k : Fin 3, |takeD k (mask R) x| ≤ B)
    {b r : ℝ} (hb : 0 < b) (h : ∀ t, r ≤ |t| → ∀ i k, |takeD k (g i) t| ≤ b)
    {T t : ℝ} (ht : r+θ ≤ |t|) :
    ‖sample θ (cut θ g T) t‖ ≤ 4 * B * b := by
  apply (pi_norm_le_iff_of_nonneg (by positivity : 0 ≤ 4 * B * b)).mpr
  intro k
  rw [Real.norm_eq_abs]
  have hy := (offset_bounds θ hθ t k.1).1
  exact product_takeD (mask_smooth (T+θ)) (hg k.2.1) (hc _ _) (h _ (by linarith) k.2.1) _

theorem separation {ι κ : Type} [Fintype ι] [Fintype κ] {θ : ℝ} (hθ : 0 ≤ θ)
    {A : κ → Row ι} {Q : κ → κ → ℝ} (hs : NonnegativeSymbol θ A Q)
    {g : ι → ℝ → ℝ} (hg : ∀ i, ContDiff ℝ ∞ (g i))
    (hb : ∃ b > 0, ∀ t i k, |takeD k (g i) t| ≤ b)
    (hu : UniformContinuous (density θ A Q g))
    (hl : ∀ t, density θ A Q g t ≤ 0)
    (hd : Decays (fun t => -density θ A Q g t) →
      ∀ b > 0, ∃ r ≥ (0:ℝ), ∀ t, r ≤ |t| → ∀ i k, |takeD k (g i) t| ≤ b) :
    ∀ t, density θ A Q g t = 0 := by
  have htest (T : ℝ) (ht : 0 ≤ T) (i : ι) : Test (cut θ g T i) :=
    mask_test (hg i) (add_nonneg ht hθ)
  let F := fun T => density θ A Q (cut θ g T)
  obtain ⟨B,hB,hb'⟩ := mask_bounds
  have he : ∀ t, -density θ A Q g t = 0 := by
    apply window_vanish (D := 2*θ+3) (by positivity) hu.neg
      (fun t => neg_nonneg.mpr (hl t)) F
    · intro T hT
      exact (form_cont A Q).comp (sample_cont θ (fun i => (htest T hT i).1))
    · exact fun T hT => integrated hs (htest T hT)
    · intro T _ t ht
      change form A Q (sample θ (cut θ g T) t) = - -form A Q (sample θ g t)
      rw [cut_core hθ _ ht,neg_neg]
    · intro T hT t ht
      change form A Q (sample θ (cut θ g T) t) = 0
      rw [cut_zero hθ _ hT ht,form_zero]
    · obtain ⟨b,hpos,hbound⟩ := hb
      obtain ⟨C,hC⟩ := (isCompact_closedBall (0 : Key ι → ℝ) (4*B*b)).exists_bound_of_continuousOn
        (form_cont A Q).continuousOn
      refine ⟨C,?_⟩
      intro T _ t _
      have hcut : ‖sample θ (cut θ g T) t‖ ≤ 4*B*b :=
        cut_bound hθ hg hB hb' hpos (r := -θ) (fun s _ => hbound s)
          (by linarith [abs_nonneg t])
      have hall := hC _ (Metric.mem_closedBall.mpr (by rw [dist_zero_right]; exact hcut))
      rw [Real.norm_eq_abs] at hall
      exact (le_abs_self _).trans hall
    · intro h ε hε
      obtain ⟨δ,hδ,hc⟩ := Metric.continuousAt_iff.mp
        ((form_cont A Q).continuousAt (x := 0)) ε hε
      let b := δ/2/(4*B)
      have hpos : 0 < b := by dsimp [b]; positivity
      obtain ⟨r,hr,hr'⟩ := hd h b hpos
      refine ⟨r+θ,add_nonneg hr hθ,?_⟩
      intro T ht t ht'
      have hcut := cut_bound (T := T) hθ hg hB hb' hpos hr' (ht.trans ht')
      have heq : 4*B*b = δ/2 := mul_div_cancel₀ _ (by positivity)
      rw [heq] at hcut
      have H := hc (show dist (sample θ (cut θ g T) t) 0 < δ by
        rw [dist_zero_right]; exact hcut.trans_lt (half_lt_self hδ))
      rw [form_zero, Real.dist_eq,sub_zero] at H
      exact (le_abs_self _).trans H.le
  exact fun t => neg_eq_zero.mp (he t)

end Spectral
end

-- SDM.Signals
section
open Set Filter Topology
open scoped ContDiff
namespace Spectral

structure Reg {E : Type} [NormedAddCommGroup E] (f : ℝ → E) : Prop where
  uc : UniformContinuous f
  bd : ∃ C > (0:ℝ), ∀ t, ‖f t‖ ≤ C

lemma Reg.pair {E F : Type} [NormedAddCommGroup E] [NormedAddCommGroup F]
    {f : ℝ → E} {g : ℝ → F} (hf : Reg f) (hg : Reg g) :
    Reg (fun t => (f t,g t)) := by
  obtain ⟨a,ha,h1⟩ := hf.bd
  obtain ⟨b,hb,h2⟩ := hg.bd
  refine ⟨hf.uc.prodMk hg.uc, max a b,lt_of_lt_of_le ha (le_max_left _ _),?_⟩
  intro t
  rw [Prod.norm_def]
  exact max_le_max (h1 t) (h2 t)

lemma uniform_compact {E F : Type} [PseudoMetricSpace E] [PseudoMetricSpace F]
    {K : Set E} {f : ℝ → E} {g : E → F} (hk : IsCompact K) (hf : UniformContinuous f)
    (hm : ∀ t, f t ∈ K) (hg : ContinuousOn g K) :
    UniformContinuous (fun t => g (f t)) := by
  apply Metric.uniformContinuous_iff.mpr
  intro ε he
  obtain ⟨δ,hδ,h⟩ := Metric.uniformContinuousOn_iff.mp (hk.uniformContinuousOn_of_continuous hg) ε he
  obtain ⟨r,hr,h'⟩ := Metric.uniformContinuous_iff.mp hf δ hδ
  exact ⟨r,hr,fun {a b} hab => h _ (hm a) _ (hm b) (h' hab)⟩

lemma Reg.compose {E F : Type} [NormedAddCommGroup E] [ProperSpace E] [NormedAddCommGroup F]
    {f : ℝ → E} (hf : Reg f) {g : E → F} (hg : Continuous g) :
    Reg (fun t => g (f t)) := by
  obtain ⟨a,_,ha⟩ := hf.bd
  have hk := isCompact_closedBall (0:E) a
  have hm (t : ℝ) : f t ∈ Metric.closedBall (0:E) a := by
    rw [Metric.mem_closedBall, dist_zero_right]
    exact ha t
  obtain ⟨b,hb⟩ := hk.exists_bound_of_continuousOn hg.continuousOn
  exact ⟨uniform_compact hk hf.uc hm hg.continuousOn,
    max 1 b,lt_of_lt_of_le one_pos (le_max_left _ _), fun t => (hb _ (hm t)).trans (le_max_right _ _)⟩

lemma Reg.add {f g : ℝ → ℝ} (hf : Reg f) (hg : Reg g) : Reg (fun t => f t + g t) :=
  (hf.pair hg).compose (continuous_fst.add continuous_snd)

lemma Reg.mul {f g : ℝ → ℝ} (hf : Reg f) (hg : Reg g) : Reg (fun t => f t * g t) :=
  (hf.pair hg).compose (continuous_fst.mul continuous_snd)

lemma Reg.shift {f : ℝ → ℝ} (hf : Reg f) (a : ℝ) : Reg (fun t => f (t-a)) := by
  obtain ⟨b,hb,h⟩ := hf.bd
  exact ⟨hf.uc.comp (uniformContinuous_id.sub uniformContinuous_const), b,hb,fun _ => h _⟩

lemma uc_of_deriv {f : ℝ → ℝ} (hf : Differentiable ℝ f) {B : ℝ} (hb : 0 ≤ B)
    (h : ∀ x, |deriv f x| ≤ B) : UniformContinuous f := by
  apply LipschitzWith.uniformContinuous (K := ⟨B,hb⟩)
  apply lipschitzWith_of_nnnorm_deriv_le hf
  intro x
  change ‖deriv f x‖ ≤ B
  rw [Real.norm_eq_abs]
  exact h x

def tails := Filter.comap (fun x : ℝ => |x|) atTop

lemma eventually_tails {p : ℝ → Prop} : (∀ᶠ t in tails, p t) ↔
    ∃ b ≥ (0:ℝ), ∀ t, b ≤ |t| → p t := by
  rw [tails, eventually_comap, eventually_atTop]
  constructor
  · rintro ⟨b,h⟩
    exact ⟨max 0 b,le_max_left _ _,fun t ht => h _ ((le_max_right _ _).trans ht) t rfl⟩
  rintro ⟨b,_,h⟩
  exact ⟨b,fun y hy t ht => h t (ht.symm ▸ hy)⟩

lemma decays_iff {f : ℝ → ℝ} : Decays f ↔ Tendsto f tails (𝓝 0) := by
  simp only [Decays,Metric.tendsto_nhds, eventually_tails, Real.dist_eq, sub_zero]

lemma tails_shift (a : ℝ) : Tendsto (fun t => t+a) tails tails := by
  change Tendsto _ _ (Filter.comap (fun x : ℝ => |x|) atTop)
  rw [tendsto_comap_iff,tendsto_atTop]
  intro b
  refine eventually_tails.mpr ⟨|b|+|a|,by positivity,?_⟩
  intro t ht
  dsimp
  linarith [abs_sub_abs_le_abs_sub t (-a),abs_neg a,le_abs_self b,
    show |t - -a| = |t+a| by rw [sub_neg_eq_add]]

lemma decay_deriv {f : ℝ → ℝ} (hf : Differentiable ℝ f) (hu : UniformContinuous (deriv f))
    (h : Tendsto f tails (𝓝 0)) : Tendsto (deriv f) tails (𝓝 0) := by
  apply Metric.tendsto_nhds.mpr
  intro ε he
  obtain ⟨δ,hδ,hd⟩ := Metric.uniformContinuous_iff.mp hu (ε/2) (half_pos he)
  let a := δ/2
  have ha : 0 < a := half_pos hδ
  have hs : Tendsto (fun x => (f (x+a)-f x)/a) tails (𝓝 0) := by
    simpa only [Function.comp_def,sub_zero,zero_div] using
      (((h.comp (tails_shift a)).sub h).div_const a)
  filter_upwards [Metric.tendsto_nhds.mp hs _ (half_pos he)] with t ht
  obtain ⟨s,hm,hc⟩ := exists_deriv_eq_slope f (lt_add_of_pos_right t ha)
    hf.continuous.continuousOn hf.differentiableOn
  rw [add_sub_cancel_left] at hc
  have hh := hd (show dist t s < δ by
    rw [Real.dist_eq,abs_lt]; dsimp [a] at hm; constructor <;> linarith [hm.1,hm.2])
  rw [← hc] at ht
  exact (dist_triangle _ (deriv f s) _).trans_lt (by linarith only [hh,ht])

lemma vanishes_on_compact {E : Type} [NormedAddCommGroup E]
    {K : Set E} (hk : IsCompact K) {f g : E → ℝ}
    (hf : Continuous f) (hg : Continuous g)
    (hz : ∀ x ∈ K, f x = 0 → g x = 0) {y : ℝ → E}
    (hy : ∀ t, y t ∈ K) (ht : Tendsto (fun t => f (y t)) tails (𝓝 0)) :
    Tendsto (fun t => g (y t)) tails (𝓝 0) := by
  apply Metric.tendsto_nhds.mpr
  intro ε he
  let S := K ∩ {z | ε ≤ |g z|}
  by_cases hne : S.Nonempty
  · have hsc : IsCompact S := hk.inter_right (isClosed_le continuous_const hg.abs)
    obtain ⟨z,hz',hmin⟩ := hsc.exists_isMinOn hne hf.abs.continuousOn
    have hpos : 0 < |f z| := abs_pos.mpr (by
      intro h
      have hgt : ε ≤ |g z| := hz'.2
      rw [hz z hz'.1 h, abs_zero] at hgt
      exact he.not_ge hgt)
    filter_upwards [Metric.tendsto_nhds.mp ht _ hpos] with t ht'
    rw [Real.dist_eq,sub_zero] at ht' ⊢
    exact lt_of_not_ge fun h => ht'.not_ge (hmin (show y t ∈ S from ⟨hy _,h⟩))
  refine Eventually.of_forall fun t => ?_
  rw [Real.dist_eq,sub_zero]
  exact lt_of_not_ge fun h => hne ⟨y t,hy t,h⟩

end Spectral
end

-- SDM.Tracked
section
open Set Filter Topology
open scoped ContDiff
namespace Spectral

def Tracked : ℕ → (ℝ → ℝ) → Prop
  | 0,f => ContDiff ℝ ∞ f ∧ Reg f
  | n+1,f => Tracked n f ∧ Tracked n (deriv f)

lemma Tracked.base {n : ℕ} {f : ℝ → ℝ} (h : Tracked n f) : ContDiff ℝ ∞ f ∧ Reg f := by
  induction n with
  | zero => exact h
  | succ n ih => rw [Tracked] at h; exact ih h.1

lemma Tracked.step {n : ℕ} {f : ℝ → ℝ} (h : Tracked (n+1) f) :
    Tracked n f ∧ Tracked n (deriv f) := by rwa [Tracked] at h

lemma Tracked.plus {n : ℕ} {f g : ℝ → ℝ} (hf : Tracked n f) (hg : Tracked n g) :
    Tracked n (fun x => f x + g x) := by
  have h := hf.base.1
  have k := hg.base.1
  induction n generalizing f g with
  | zero => exact ⟨h.add k,hf.base.2.add hg.base.2⟩
  | succ n ih =>
    have e : deriv (fun x => f x + g x) = fun x => deriv f x + deriv g x :=
      funext fun x => deriv_fun_add (diff_smooth h x) (diff_smooth k x)
    rw [Tracked,e]
    exact ⟨ih hf.step.1 hg.step.1 h k,
      ih hf.step.2 hg.step.2 (smooth_D h) (smooth_D k)⟩

lemma Tracked.times {n : ℕ} {f g : ℝ → ℝ} (hf : Tracked n f) (hg : Tracked n g) :
    Tracked n (fun x => f x * g x) := by
  induction n generalizing f g with
  | zero => exact ⟨hf.base.1.mul hg.base.1,hf.base.2.mul hg.base.2⟩
  | succ n ih =>
    have e : deriv (fun x => f x * g x) = fun x => deriv f x * g x + f x * deriv g x :=
      funext fun x => deriv_fun_mul (diff_smooth hf.base.1 x) (diff_smooth hg.base.1 x)
    rw [Tracked,e]
    exact ⟨ih hf.step.1 hg.step.1, (ih hf.step.2 hg.step.1).plus (ih hf.step.1 hg.step.2)⟩

lemma Tracked.compose {n : ℕ} {f g : ℝ → ℝ} (hf : Tracked n f) (hg : ContDiff ℝ ∞ g) :
    Tracked n (fun x => g (f x)) := by
  induction n generalizing f g with
  | zero => exact ⟨hg.comp hf.base.1,hf.base.2.compose hg.continuous⟩
  | succ n ih =>
    have e : deriv (fun x => g (f x)) = fun x => deriv g (f x) * deriv f x :=
      funext fun x => ((diff_smooth hg (f x)).hasDerivAt.comp x
        (diff_smooth hf.base.1 x).hasDerivAt).deriv
    rw [Tracked,e]
    exact ⟨ih hf.step.1 hg,(ih hf.step.1 (smooth_D hg)).times hf.step.2⟩

lemma Tracked.shift {n : ℕ} {f : ℝ → ℝ} (hf : Tracked n f) (c : ℝ) :
    Tracked n (fun t => f (t-c)) := by
  induction n generalizing f with
  | zero => exact ⟨hf.base.1.comp (contDiff_id.sub contDiff_const), hf.base.2.shift c⟩
  | succ n ih =>
    have e : deriv (fun x => f (x-c)) = fun x => deriv f (x-c) := by
      simpa only [sub_eq_add_neg] using translated_D hf.base.1 (-c)
    rw [Tracked,e]
    exact ⟨ih hf.step.1,ih hf.step.2⟩

lemma Tracked.affine {n : ℕ} {f g : ℝ → ℝ} (hf : Tracked n f) (hg : Tracked n g)
    (a b c : ℝ) : Tracked n (fun t => (a * f t - b * g t)/c) := by
  have h₁ : ContDiff ℝ ∞ (fun x : ℝ => a*x) := contDiff_const.mul contDiff_id
  have h₂ : ContDiff ℝ ∞ (fun x : ℝ => -(b*x)) := (contDiff_const.mul contDiff_id).neg
  have h₃ : ContDiff ℝ ∞ (fun x : ℝ => x/c) := contDiff_id.div_const _
  simpa only [sub_eq_add_neg] using ((hf.compose h₁).plus (hg.compose h₂)).compose h₃

lemma Tracked.order {f : ℝ → ℝ} (h : Tracked 2 f) (k : Fin 3) : Reg (takeD k f) := by
  fin_cases k
  · exact h.base.2
  · exact h.step.2.base.2
  · exact h.step.2.step.2.base.2

lemma Tracked.vanish {f : ℝ → ℝ} (h : Tracked 2 f) (hf : Tendsto f tails (𝓝 0))
    (k : Fin 3) : Tendsto (takeD k f) tails (𝓝 0) := by
  have h₁ := decay_deriv (diff_smooth h.base.1) h.step.2.base.2.uc hf
  have h₂ := decay_deriv (diff_smooth h.step.2.base.1) h.step.2.step.2.base.2.uc h₁
  fin_cases k
  · exact hf
  · exact h₁
  · exact h₂

lemma tracked_bound {ι : Type} [Fintype ι] {u : ι → ℝ → ℝ} (h : ∀ i, Tracked 2 (u i)) :
    ∃ b > 0, ∀ t i k, |takeD k (u i) t| ≤ b := by
  choose b hb B using fun i k => ((h i).order k).bd
  obtain ⟨C,hC⟩ := (finite_range (fun z : ι × Fin 3 => b z.1 z.2)).bddAbove
  refine ⟨max C 1, lt_of_lt_of_le one_pos (le_max_right _ _), ?_⟩
  intro t i k
  rw [← Real.norm_eq_abs]
  exact (B i k t).trans ((hC (mem_range_self (i,k))).trans (le_max_left _ _))

lemma tracked_decay {ι : Type} [Fintype ι] {u : ι → ℝ → ℝ} (h : ∀ i, Tracked 2 (u i))
    (hd : ∀ i, Tendsto (u i) tails (𝓝 0)) (b : ℝ) (hb : 0 < b) :
    ∃ r ≥ (0:ℝ), ∀ t, r ≤ |t| → ∀ i k, |takeD k (u i) t| ≤ b := by
  apply eventually_tails.mp
  apply eventually_all.mpr
  intro i
  apply eventually_all.mpr
  intro k
  filter_upwards [Metric.tendsto_nhds.mp ((h i).vanish (hd i) k) b hb] with t ht
  rw [Real.dist_eq,sub_zero] at ht
  exact ht.le

end Spectral
end

-- SDM.Loop
section
open Set Filter Topology
open scoped ContDiff
namespace Spectral

structure Loop where
  w : ℝ
  W : ℝ
  K : ℝ
  θ : ℝ
  b₂ : ℝ
  f : ℝ → ℝ
  h : ℝ → ℝ
  hw : 0 < w
  hW : 0 < W
  hK : 0 < K
  hθ : 0 ≤ θ
  cf : ContDiff ℝ ∞ f
  ch : ContDiff ℝ ∞ h
  f0 : f 0 = 0
  h0 : h 0 = 0

structure Curve (p : Loop) where
  x : ℝ → ℝ
  j : ℝ → ℝ
  sx : ContDiff ℝ ∞ x
  sj : ContDiff ℝ ∞ j
  bounded : ∃ B > 0, ∀ t, |x t| ≤ B ∧ |j t| ≤ B
  eqx : ∀ t, p.w * deriv x t = -p.f (x t) - p.K * j (t-p.θ)
  eqj : ∀ t, p.W * deriv j t = p.h (x t) - j t

namespace Curve

def v {p : Loop} (u : Curve p) := deriv u.x
def res {p : Loop} (u : Curve p) (t : ℝ) := deriv u.v t + u.x t

lemma dX {p : Loop} (u : Curve p) :
    deriv u.x = fun t => ((-1)*p.f (u.x t) - p.K * u.j (t-p.θ))/p.w := by
  funext t
  rw [eq_div_iff p.hw.ne',mul_comm,u.eqx,neg_one_mul]

lemma dJ {p : Loop} (u : Curve p) :
    deriv u.j = fun t => (1*p.h (u.x t) - 1*u.j t)/p.W := by
  funext t
  rw [eq_div_iff p.hW.ne',mul_comm,u.eqj,one_mul,one_mul]

lemma track_zero {p : Loop} (u : Curve p) : Tracked 0 u.x ∧ Tracked 0 u.j := by
  obtain ⟨B,hB,hb⟩ := u.bounded
  have hx (t : ℝ) : u.x t ∈ Icc (-B) B := abs_le.mp (hb t).1
  obtain ⟨C,hc⟩ := (isCompact_Icc (a := -B) (b := B)).exists_bound_of_continuousOn
    p.cf.continuous.continuousOn
  obtain ⟨D,hd⟩ := (isCompact_Icc (a := -B) (b := B)).exists_bound_of_continuousOn
    p.ch.continuous.continuousOn
  have hC : 0 ≤ C := (norm_nonneg _).trans (hc _ (hx 0))
  have hD : 0 ≤ D := (norm_nonneg _).trans (hd _ (hx 0))
  have hw := p.hw
  have hW := p.hW
  have hK := p.hK
  have h₁ (t : ℝ) : |deriv u.x t| ≤ (C + p.K * B)/p.w := by
    simp only [u.dX,neg_one_mul,abs_div,abs_of_pos hw]
    apply div_le_div_of_nonneg_right _ hw.le
    apply (abs_sub _ _).trans
    rw [abs_neg,abs_mul,abs_of_pos hK]
    exact add_le_add (by simpa only [Real.norm_eq_abs] using hc _ (hx t))
      (mul_le_mul_of_nonneg_left (hb _).2 hK.le)
  have h₂ (t : ℝ) : |deriv u.j t| ≤ (D+B)/p.W := by
    simp only [u.dJ,one_mul,abs_div,abs_of_pos hW]
    apply div_le_div_of_nonneg_right _ hW.le
    exact (abs_sub _ _).trans (add_le_add
      (by simpa only [Real.norm_eq_abs] using hd _ (hx t)) (hb t).2)
  exact ⟨⟨u.sx, uc_of_deriv (diff_smooth u.sx) (by positivity) h₁,
      B,hB,fun t => by rw [Real.norm_eq_abs]; exact (hb t).1⟩,
    ⟨u.sj,uc_of_deriv (diff_smooth u.sj) (by positivity) h₂,
      B,hB,fun t => by rw [Real.norm_eq_abs]; exact (hb t).2⟩⟩

lemma tracking {p : Loop} (u : Curve p) (n : ℕ) : Tracked n u.x ∧ Tracked n u.j := by
  induction n with
  | zero => exact u.track_zero
  | succ n ih =>
    simp only [Tracked,u.dX,u.dJ]
    exact ⟨⟨ih.1,(ih.1.compose p.cf).affine (ih.2.shift p.θ) _ _ _⟩,
      ⟨ih.2,(ih.1.compose p.ch).affine ih.2 _ _ _⟩⟩

lemma velocity {p : Loop} (u : Curve p) (n : ℕ) : Tracked n u.v :=
  (u.tracking (n+1)).1.step.2

def signals {p : Loop} (u : Curve p) : Fin 6 → ℝ → ℝ :=
  ![u.x, fun t => u.x t ^ 2, fun t => u.v t ^ 2, fun t => u.x t ^ 3,
    fun t => u.v t ^ 3, u.j]

lemma signals_tracked {p : Loop} (u : Curve p) (i : Fin 6) :
    Tracked 2 (u.signals i) := by
  have hx := (u.tracking 2).1
  have hv := u.velocity 2
  fin_cases i
  · exact hx
  · exact hx.compose (contDiff_id.pow 2)
  · exact hv.compose (contDiff_id.pow 2)
  · exact hx.compose (contDiff_id.pow 3)
  · exact hv.compose (contDiff_id.pow 3)
  · exact (u.tracking 2).2

lemma signal_decay {p : Loop} (u : Curve p) (hx : Tendsto u.x tails (𝓝 0))
    (i : Fin 6) : Tendsto (u.signals i) tails (𝓝 0) := by
  have hv : Tendsto u.v tails (𝓝 0) := decay_deriv (diff_smooth u.sx)
    (u.velocity 0).base.2.uc hx
  have hj : Tendsto u.j tails (𝓝 0) := by
    have he : u.j = fun t => (-p.f (u.x (t+p.θ)) - p.w * u.v (t+p.θ))/p.K := by
      funext t
      have h := u.eqx (t+p.θ)
      rw [add_sub_cancel_right] at h
      rw [eq_div_iff p.hK.ne',v]
      linarith
    rw [he]
    have h0 := ((p.cf.continuous.tendsto 0).comp (hx.comp (tails_shift p.θ))).neg
    simpa only [Function.comp_def,p.f0,neg_zero,mul_zero,sub_zero,zero_div] using
      (h0.sub ((hv.comp (tails_shift p.θ)).const_mul p.w)).div_const p.K
  fin_cases i
  · exact hx
  · change Tendsto (fun t => u.x t ^ 2) tails _
    simpa only [zero_pow (show 2 ≠ (0:ℕ) by decide)] using hx.pow 2
  · change Tendsto (fun t => u.v t ^ 2) tails _
    simpa only [zero_pow (show 2 ≠ (0:ℕ) by decide)] using hv.pow 2
  · change Tendsto (fun t => u.x t ^ 3) tails _
    simpa only [zero_pow (show 3 ≠ (0:ℕ) by decide)] using hx.pow 3
  · change Tendsto (fun t => u.v t ^ 3) tails _
    simpa only [zero_pow (show 3 ≠ (0:ℕ) by decide)] using hv.pow 3
  · exact hj

def state {p : Loop} (u : Curve p) (t : ℝ) := (u.x t,u.v t,u.res t)

lemma state_regular {p : Loop} (u : Curve p) : Reg u.state :=
  let hx := (u.tracking 0).1.base.2
  let hv := u.velocity 1
  hx.pair (hv.base.2.pair (hv.step.2.base.2.add hx))

theorem trivial {p : Loop} (u : Curve p) {κ : Type} [Fintype κ] {A : κ → Row (Fin 6)}
    {Q : κ → κ → ℝ} (hs : NonnegativeSymbol p.θ A Q)
    {F : ℝ × ℝ × ℝ → ℝ} (hc : Continuous F)
    (he : ∀ t, density p.θ A Q u.signals t = F (u.state t))
    {S : Set (ℝ × ℝ × ℝ)} (hS : IsClosed S) (hm : ∀ t, u.state t ∈ S)
    (h₁ : ∀ z ∈ S, F z ≤ 0) (h₂ : ∀ z ∈ S, F z = 0 → z.1 = 0) :
    ∀ t, u.x t = 0 := by
  have heq : density p.θ A Q u.signals = fun t => F (u.state t) := funext he
  have huc : UniformContinuous (density p.θ A Q u.signals) := heq.symm ▸
    (u.state_regular.compose hc).uc
  have hdec (h : Decays (fun t => -density p.θ A Q u.signals t)) :
      Tendsto u.x tails (𝓝 0) := by
    obtain ⟨C,_,hC⟩ := u.state_regular.bd
    have hlim := (decays_iff.mp h).neg
    simp only [heq,neg_neg,neg_zero] at hlim
    have hset : ∀ t, u.state t ∈ Metric.closedBall 0 C ∩ S :=
      fun t => ⟨by rw [Metric.mem_closedBall,dist_zero_right]; exact hC t, hm t⟩
    exact vanishes_on_compact ((isCompact_closedBall _ _).inter_right hS) hc continuous_fst
      (fun x h' => h₂ x h'.2) hset hlim
  have hzero := separation p.hθ hs (fun i => (u.signals_tracked i).base.1)
    (tracked_bound u.signals_tracked) huc (fun t => (he t).trans_le (h₁ _ (hm t)))
    (fun h => tracked_decay u.signals_tracked (u.signal_decay (hdec h)))
  exact fun t => h₂ _ (hm t) ((he t).symm.trans (hzero t))

end Curve
end Spectral
end

-- SDM.Lift
section
open Set Filter Topology
open scoped ContDiff
namespace Spectral

def Loop.rows (p : Loop) : Fin 17 → Row (Fin 6) :=
  ![[(1,false,0,0)],
    [(1,false,0,1)],
    [(1,false,0,0),(1,false,0,2)],
    [(1,false,1,0)],
    [(1/2,false,1,1)],
    [(1,false,2,0)],
    [(1,false,1,0),(1/2,false,1,2),(-1,false,2,0)],
    [(1/2,false,1,1),(1/2,false,2,1)],
    [(-1,false,0,0),(-p.w,false,0,1),(1/2,false,1,0),(-p.K,true,5,0)],
    [(-1,false,0,0),(-p.b₂,false,1,0),(1,false,5,0),(p.W,false,5,1)],
    [(-1,false,0,1),(-p.w,false,0,2),(1/2,false,1,1),(-p.K,true,5,1)],
    [(-1,false,0,1),(-p.b₂,false,1,1),(1,false,5,1),(p.W,false,5,2)],
    [(1,false,3,0)],
    [(1/3,false,3,1)],
    [(1/3,false,3,2)],
    [(1,false,4,0)],
    [(1/3,false,4,1)]]

def Loop.feature (p : Loop) (z : ℝ × ℝ × ℝ) : Fin 17 → ℝ :=
  let x := z.1
  let v := z.2.1
  let R := z.2.2
  ![x,v,R,x^2,x*v,v^2,x*R,v*R,p.f x-x+x^2/2,p.h x-x-p.b₂*x^2,
    (deriv p.f x-1+x)*v,(deriv p.h x-1-2*p.b₂*x)*v,
    x^3,x^2*v,2*x*v^2+x^2*(R-x),v^3,v^2*(R-x)]

def Loop.columns (p : Loop) (σ : ℝ) (z : Fin 6 → ℂ) : Fin 17 → ℂ :=
  let a := Complex.I * σ
  let B := -(1+p.w*a)*z 0 + z 1/2 - p.K*Complex.exp (-a*p.θ)*z 5
  let C := -z 0 - p.b₂*z 1 + (1+p.W*a)*z 5
  ![z 0,a*z 0,(1+a^2)*z 0,z 1,a*z 1/2,z 2,
    (1+a^2/2)*z 1-z 2,a*(z 2+z 1)/2,B,C,a*B,a*C,
    z 3,a*z 3/3,a^2*z 3/3,z 4,a*z 4/3]

set_option maxHeartbeats 1200000 in
lemma Loop.fourier_identity (p : Loop) (σ : ℝ) (z : Fin 6 → ℂ) :
    (fun i => symbol (p.rows i) (wave p.θ σ z)) = p.columns σ z := by
  funext i
  fin_cases i <;> norm_num [symbol,rows,columns,wave] <;> ring

lemma dPower {f : ℝ → ℝ} (hf : ContDiff ℝ ∞ f) (n : ℕ) :
    deriv (fun t => f t ^ n) = fun t => (n:ℝ) * f t ^ (n-1) * deriv f t := by
  funext t
  exact ((diff_smooth hf t).hasDerivAt.pow n).deriv

lemma d2Power {f : ℝ → ℝ} (hf : ContDiff ℝ ∞ f) (n : ℕ) :
    deriv (deriv (fun t => f t ^ n)) = fun t =>
      (n:ℝ) * ((n-1 : ℕ) * f t ^ (n-2) * deriv f t) * deriv f t +
        (n:ℝ)*f t^(n-1)*deriv (deriv f) t := by
  rw [dPower hf n]
  funext t
  have h := (diff_smooth hf t).hasDerivAt
  have h' := (diff_smooth (smooth_D hf) t).hasDerivAt
  have he := (((h.pow (n-1)).const_mul (n:ℝ)).mul h').deriv
  rw [show n-1-1=n-2 by omega] at he
  exact he

lemma Curve.dEqX {p : Loop} (u : Curve p) (t : ℝ) :
    p.w * deriv (deriv u.x) t =
      -(deriv p.f (u.x t) * deriv u.x t) - p.K * deriv u.j (t-p.θ) := by
  have ha := ((diff_smooth (smooth_D u.sx) t).hasDerivAt.const_mul p.w).deriv
  have he : (fun s => p.w * deriv u.x s) =
      (fun s => -p.f (u.x s) - p.K * u.j (s-p.θ)) := funext u.eqx
  have h1 := (diff_smooth p.cf (u.x t)).hasDerivAt.comp t
    (diff_smooth u.sx t).hasDerivAt
  have h2 := (diff_smooth u.sj (t-p.θ)).hasDerivAt.comp t ((hasDerivAt_id' t).sub_const p.θ)
  rw [← ha,he]
  simpa only [mul_one] using! (h1.neg.sub (h2.const_mul p.K)).deriv

lemma Curve.dEqJ {p : Loop} (u : Curve p) (t : ℝ) :
    p.W * deriv (deriv u.j) t =
      deriv p.h (u.x t) * deriv u.x t - deriv u.j t := by
  have ha := ((diff_smooth (smooth_D u.sj) t).hasDerivAt.const_mul p.W).deriv
  have he : (fun s => p.W * deriv u.j s) =
      (fun s => p.h (u.x s) - u.j s) := funext u.eqj
  have h1 := (diff_smooth p.ch (u.x t)).hasDerivAt.comp t
    (diff_smooth u.sx t).hasDerivAt
  rw [← ha,he]
  exact (h1.sub (diff_smooth u.sj t).hasDerivAt).deriv

set_option maxHeartbeats 1800000 in
lemma Curve.state_identity {p : Loop} (u : Curve p) (t : ℝ) :
    (fun i => observe (p.rows i) (sample p.θ u.signals t)) = p.feature (u.state t) := by
  have hv : ContDiff ℝ ∞ (deriv u.x) := smooth_D u.sx
  have h0 : u.signals 0 = u.x := rfl
  have h1 : u.signals 1 = fun t => u.x t ^ 2 := rfl
  have h2 : u.signals 2 = fun t => deriv u.x t ^ 2 := rfl
  have h3 : u.signals 3 = fun t => u.x t ^ 3 := rfl
  have h4 : u.signals 4 = fun t => deriv u.x t ^ 3 := rfl
  have h5 : u.signals 5 = u.j := rfl
  have e1 := u.eqx t
  have e2 := u.eqj t
  have e3 := u.dEqX t
  have e4 := u.dEqJ t
  funext i
  fin_cases i <;>
    norm_num [Loop.rows,Loop.feature,observe,sample,h0,h1,h2,h3,h4,h5,state,res,v,takeD,
      Function.iterate_succ_apply',d2Power u.sx] <;>
    norm_num [dPower u.sx,dPower hv] <;>
    first | ring1 | linarith only [e1,e2,e3,e4]

lemma Loop.feature_cont (p : Loop) : Continuous p.feature := by
  have hf := p.cf.continuous
  have hh := p.ch.continuous
  have hd := (smooth_D p.cf).continuous
  have he := (smooth_D p.ch).continuous
  apply continuous_pi
  intro i
  fin_cases i <;> simp [feature] <;> fun_prop

lemma realForm_cont {κ : Type} [Fintype κ] (Q : κ → κ → ℝ) :
    Continuous (realForm Q) := by
  unfold realForm
  exact continuous_finsetSum _ fun i _ => continuous_finsetSum _ fun j _ =>
    continuous_const.mul ((continuous_apply i).mul (continuous_apply j))

theorem Curve.trivial_of_matrix {p : Loop} (u : Curve p) (Q : Fin 17 → Fin 17 → ℝ)
    (hs : ∀ σ z, 0 ≤ complexForm Q (p.columns σ z))
    {S : Set (ℝ × ℝ × ℝ)} (hS : IsClosed S) (hm : ∀ t, u.state t ∈ S)
    (hl : ∀ z ∈ S, realForm Q (p.feature z) ≤ 0)
    (hz : ∀ z ∈ S, realForm Q (p.feature z) = 0 → z.1 = 0) :
    ∀ t, u.x t = 0 := by
  have hf : NonnegativeSymbol p.θ p.rows Q := by
    intro σ z
    rw [p.fourier_identity]
    exact hs σ z
  apply u.trivial hf ((realForm_cont Q).comp p.feature_cont) _ hS hm hl hz
  intro t
  unfold density
  rw [u.state_identity]
  rfl

end Spectral
end

-- SDM.Short
section
open Set Filter Topology
open scoped ContDiff ComplexConjugate
namespace Spectral

def Loop.shortRows (p : Loop) : Fin 3 → Row (Fin 6) :=
  ![[(1,false,0,0)],
    [(-1,false,0,0),(-p.w,false,0,1),(-p.K,true,5,0)],
    [(-1,false,0,0),(1,false,5,0),(p.W,false,5,1)]]

def Loop.shortQ (p : Loop) : Fin 3 → Fin 3 → ℝ :=
  ![![-(1/5)^2,0,0], ![0,2,0], ![0,0,2*p.K^2]]

def Loop.filterGain (p : Loop) (σ : ℝ) : ℂ :=
  p.K * Complex.exp (-Complex.I * σ * p.θ) / (1 + p.W * (Complex.I * σ))

def Loop.char (p : Loop) (σ : ℝ) : ℂ :=
  1 + p.w * (Complex.I * σ) + p.filterGain σ

lemma Loop.denom_bound (p : Loop) (σ : ℝ) :
    1 ≤ ‖(1 : ℂ) + p.W * (Complex.I * σ)‖ := by
  simpa using Complex.re_le_norm ((1:ℂ)+p.W*(Complex.I*σ))

lemma Loop.filter_bound (p : Loop) (σ : ℝ) : ‖p.filterGain σ‖ ≤ p.K := by
  rw [filterGain,norm_div,norm_mul,Complex.norm_exp,Complex.norm_real,Real.norm_eq_abs,
    abs_of_pos p.hK]
  have e : (-Complex.I * (σ:ℂ) * p.θ).re = 0 := by simp
  rw [e,Real.exp_zero,mul_one]
  exact div_le_self p.hK.le (p.denom_bound σ)

lemma Loop.short_complex (p : Loop) (z : Fin 3 → ℂ) :
    complexForm p.shortQ z =
      -(1/5:ℝ)^2 * ‖z 0‖^2 + 2*‖z 1‖^2 + 2*p.K^2*‖z 2‖^2 := by
  simp [complexForm,shortQ,Fin.sum_univ_three,Complex.sq_norm,Complex.normSq_apply]

lemma Loop.short_spectral (p : Loop) (h : ∀ σ, (1/5:ℝ) ≤ ‖p.char σ‖) :
    NonnegativeSymbol p.θ p.shortRows p.shortQ := by
  intro σ z
  let b := -(1+p.w*(Complex.I*σ))*z 0 - p.K*Complex.exp (-Complex.I*σ*p.θ)*z 5
  let c := -z 0 + (1+p.W*(Complex.I*σ))*z 5
  have hb : symbol (p.shortRows 1) (wave p.θ σ z) = b := by
    norm_num [shortRows,symbol,wave,b]; ring
  have hc : symbol (p.shortRows 2) (wave p.θ σ z) = c := by
    rw [show p.shortRows 2 = [(-1,false,0,0),(1,false,5,0),(p.W,false,5,1)] by rfl]
    norm_num [symbol,wave,c]; ring
  have ha : symbol (p.shortRows 0) (wave p.θ σ z) = z 0 := by
    norm_num [shortRows,symbol,wave]
  have hd : (1:ℂ)+p.W*(Complex.I*σ) ≠ 0 :=
    norm_pos_iff.mp (lt_of_lt_of_le one_pos (p.denom_bound σ))
  have he : p.char σ * z 0 = -(b + p.filterGain σ * c) := by
    have elim : p.filterGain σ * (1 + p.W * (Complex.I * σ)) =
        p.K * Complex.exp (-Complex.I * σ * p.θ) := div_mul_cancel₀ _ hd
    dsimp only [char,b,c]
    linear_combination z 5 * elim
  have hle : (1/5:ℝ)*‖z 0‖ ≤ ‖b‖+p.K*‖c‖ := calc
    _ ≤ ‖p.char σ‖ * ‖z 0‖ := mul_le_mul_of_nonneg_right (h σ) (norm_nonneg _)
    _ = ‖b + p.filterGain σ * c‖ := by rw [← norm_mul,he,norm_neg]
    _ ≤ ‖b‖+‖p.filterGain σ * c‖ := norm_add_le _ _
    _ ≤ _ := by rw [norm_mul]; gcongr; exact p.filter_bound σ
  rw [short_complex]
  simp only [ha,hb,hc]
  linarith only [pow_le_pow_left₀ (by positivity) hle 2, sq_nonneg (‖b‖-p.K*‖c‖)]

def Loop.shortLoss (p : Loop) (x : ℝ) :=
  -(1/5:ℝ)^2 * x^2 + 2*(p.f x-x)^2 + 2*p.K^2*(p.h x-x)^2

lemma Curve.short_density {p : Loop} (u : Curve p) (t : ℝ) :
    density p.θ p.shortRows p.shortQ u.signals t = p.shortLoss (u.x t) := by
  have h0 : u.signals 0 = u.x := rfl
  have h5 : u.signals 5 = u.j := rfl
  have he := u.eqx t
  have he' := u.eqj t
  have h₁ : observe (p.shortRows 1) (sample p.θ u.signals t) = p.f (u.x t) - u.x t := by
    norm_num [Loop.shortRows,observe,sample,takeD,h0,h5,Function.iterate_succ_apply']
    linarith
  have h₂ : observe (p.shortRows 2) (sample p.θ u.signals t) = p.h (u.x t) - u.x t := by
    rw [show p.shortRows 2 = [(-1,false,0,0),(1,false,5,0),(p.W,false,5,1)] by rfl]
    norm_num [observe,sample,takeD,h0,h5,Function.iterate_succ_apply']
    linarith
  have h₃ : observe (p.shortRows 0) (sample p.θ u.signals t) = u.x t := by
    norm_num [Loop.shortRows,observe,sample,takeD,h0]
  simp only [density,realForm,Fin.sum_univ_three,h₁,h₂,h₃]
  simp [Loop.shortQ,Loop.shortLoss]
  ring

theorem Curve.trivial_of_short {p : Loop} (u : Curve p) {r : ℝ}
    (hs : ∀ σ, (1/5:ℝ) ≤ ‖p.char σ‖)
    (hm : ∀ t, |u.x t| ≤ r)
    (hl : ∀ x, |x| ≤ r → x ≠ 0 →
      2*((p.f x-x)^2 + p.K^2*(p.h x-x)^2) < (1/5:ℝ)^2*x^2) :
    ∀ t, u.x t = 0 := by
  have hc : Continuous p.shortLoss := by
    have hf := p.cf.continuous
    have hh := p.ch.continuous
    unfold Loop.shortLoss
    fun_prop
  let S := {z : ℝ × ℝ × ℝ | |z.1| ≤ r}
  have hS : IsClosed S := isClosed_le continuous_fst.abs continuous_const
  apply u.trivial (p.short_spectral hs) (hc.comp continuous_fst) u.short_density hS (fun t => hm t)
  · intro z hz
    change p.shortLoss z.1 ≤ 0
    by_cases h : z.1 = 0
    · simp [Loop.shortLoss,h,p.f0,p.h0]
    unfold Loop.shortLoss
    linarith only [hl _ hz h]
  intro z hz h
  change p.shortLoss z.1 = 0 at h
  unfold Loop.shortLoss at h
  by_contra hne
  linarith only [h,hl _ hz hne]

end Spectral
end

-- SDM.Linear
section
open Set Filter Topology
namespace Steps

def prim (q : ℝ → ℝ) (t : ℝ) : ℝ := ∫ s in (0 : ℝ)..t, q s

lemma prim_deriv {q : ℝ → ℝ} (hq : Continuous q) (t : ℝ) :
    HasDerivAt (prim q) (q t) t :=
  intervalIntegral.integral_hasDerivAt_right (hq.intervalIntegrable 0 t)
    (hq.stronglyMeasurableAtFilter _ _) hq.continuousAt

lemma prim_cont {q : ℝ → ℝ} (hq : Continuous q) : Continuous (prim q) :=
  continuous_iff_continuousAt.mpr fun t => (prim_deriv hq t).continuousAt

def extend (z p q : ℝ → ℝ) (t : ℝ) : ℝ :=
  if t ≤ 0 then z t else
    Real.exp (-prim q t) * (z 0 + prim (fun s => Real.exp (prim q s) * p s) t)

lemma extend_left {z p q : ℝ → ℝ} {t : ℝ} (ht : t ≤ 0) : extend z p q t = z t :=
  if_pos ht

lemma extend_cont {z p q : ℝ → ℝ} (hz : Continuous z) (hp : Continuous p) (hq : Continuous q) :
    Continuous (extend z p q) := by
  have hi := prim_cont ((Real.continuous_exp.comp (prim_cont hq)).mul hp)
  exact hz.if_le ((Real.continuous_exp.comp (prim_cont hq).neg).mul (continuous_const.add hi))
    continuous_id continuous_const (by intro x hx; change x = 0 at hx; simp [hx, prim])

lemma extend_deriv {z p q : ℝ → ℝ} (hp : Continuous p) (hq : Continuous q)
    {t : ℝ} (ht : 0 < t) :
    HasDerivAt (extend z p q) (p t - q t * extend z p q t) t := by
  have h := (prim_deriv hq t).neg.exp.mul
    ((prim_deriv ((Real.continuous_exp.comp (prim_cont hq)).mul hp) t).const_add (z 0))
  have he : Real.exp (-prim q t) * Real.exp (prim q t) = 1 := by
    rw [← Real.exp_add, neg_add_cancel, Real.exp_zero]
  have heq : extend z p q =ᶠ[𝓝 t] fun x =>
      Real.exp (-prim q x) * (z 0 + prim (fun s => Real.exp (prim q s) * p s) x) := by
    filter_upwards [Ioi_mem_nhds ht] with x hx
    exact if_neg (not_le.mpr hx)
  convert h.congr_of_eventuallyEq heq using 1 <;> try rfl
  simp only [extend, if_neg (not_le.mpr ht), Pi.mul_apply, Function.comp_apply]
  rw [show (Real.exp ∘ prim q * p) = (fun s => Real.exp (prim q s) * p s) by rfl]
  linear_combination -p t * he

lemma extend_pos {z p q : ℝ → ℝ} (hz : 0 < z 0) (hp : ∀ t : ℝ, 0 ≤ t → 0 ≤ p t)
    {t : ℝ} (ht : 0 ≤ t) : 0 < extend z p q t := by
  rcases ht.eq_or_lt with rfl | ht
  · simpa only [extend_left le_rfl]
  rw [extend, if_neg (not_le.mpr ht)]
  exact mul_pos (Real.exp_pos _) (add_pos_of_pos_of_nonneg hz
    (intervalIntegral.integral_nonneg ht.le fun s hs =>
      mul_nonneg (Real.exp_pos _).le (hp s hs.1)))

lemma eq_of_linear {x y q : ℝ → ℝ} {T : ℝ}
    (hx : ContinuousOn x (Icc 0 T)) (hy : ContinuousOn y (Icc 0 T))
    (hq : Continuous q) (h0 : x 0 = y 0)
    (hd : ∀ t ∈ Ioo 0 T, HasDerivAt (fun s => x s - y s) (-q t * (x t - y t)) t) :
    EqOn x y (Icc 0 T) := by
  intro t ht
  rcases ht.1.eq_or_lt with h | h
  · rwa [← h]
  let w := fun s => Real.exp (prim q s) * (x s - y s)
  have hw : ContinuousOn w (Icc 0 t) :=
    ((Real.continuous_exp.comp (prim_cont hq)).continuousOn.mul (hx.sub hy)).mono (Icc_subset_Icc_right ht.2)
  have hdw : ∀ s ∈ Ioo 0 t, HasDerivAt w 0 s := by
    intro s hs
    have hds := hd s ⟨hs.1, lt_of_lt_of_le hs.2 ht.2⟩
    convert (prim_deriv hq s).exp.mul hds using 1 <;> try rfl
    ring
  obtain ⟨s, _, hs⟩ := exists_hasDerivAt_eq_slope w (fun _ => 0) h hw hdw
  have hzero := (div_eq_zero_iff.mp hs.symm).resolve_right (sub_ne_zero.mpr h.ne')
  have hw0 : w 0 = 0 := by simp [w, h0]
  rw [hw0, sub_zero] at hzero
  exact sub_eq_zero.mp ((mul_eq_zero.mp hzero).resolve_left (Real.exp_pos _).ne')

lemma extend_agree {z p q p' q' : ℝ → ℝ} {T : ℝ}
    (hz : Continuous z) (hp : Continuous p) (hq : Continuous q)
    (hp' : Continuous p') (hq' : Continuous q')
    (ep : EqOn p p' (Icc 0 T)) (eq : EqOn q q' (Icc 0 T)) :
    EqOn (extend z p q) (extend z p' q') (Iic T) := by
  have H : EqOn (extend z p q) (extend z p' q') (Icc 0 T) := by
    apply eq_of_linear (extend_cont hz hp hq).continuousOn (extend_cont hz hp' hq').continuousOn
      hq (by rw [extend_left le_rfl, extend_left le_rfl])
    intro t ht
    convert (extend_deriv (z := z) hp hq ht.1).sub (extend_deriv (z := z) hp' hq' ht.1) using 1 <;> try rfl
    rw [ep (Ioo_subset_Icc_self ht), eq (Ioo_subset_Icc_self ht)]
    ring
  intro t ht
  rcases le_total t 0 with h | h
  · rw [extend_left h, extend_left h]
  exact H ⟨h, ht⟩

theorem delayed_fixed_point {τ : ℝ} (hτ : 0 < τ) (z : ℝ → ℝ) (hz : Continuous z)
    (F : (ℝ → ℝ) → ℝ → ℝ)
    (hF : ∀ x, Continuous x → Continuous (F x))
    (h0 : ∀ x, EqOn (F x) z (Iic 0))
    (hstep : ∀ x y, Continuous x → Continuous y → ∀ T : ℝ, 0 ≤ T →
      EqOn x y (Iic T) → EqOn (F x) (F y) (Iic (T + τ))) :
    ∃ x, Continuous x ∧ F x = x := by
  let u := fun n : ℕ => F^[n] z
  have hs (n : ℕ) : u (n + 1) = F (u n) := Function.iterate_succ_apply' _ _ _
  have hc (n : ℕ) : Continuous (u n) := by
    induction n with
    | zero => exact hz
    | succ n ih => rw [hs]; exact hF _ ih
  have stab (n m : ℕ) (hnm : n ≤ m) : EqOn (u m) (u n) (Iic (n * τ)) := by
    induction n generalizing m with
    | zero =>
      norm_num
      cases m with
      | zero => exact fun _ _ => rfl
      | succ m => rw [hs]; exact h0 _
    | succ n ih =>
      cases m with
      | zero => omega
      | succ m =>
        rw [hs m, hs n, Nat.cast_succ, add_mul, one_mul]
        exact hstep _ _ (hc m) (hc n) _ (by positivity) (ih m (by omega))
  have ex (t : ℝ) : ∃ n : ℕ, t < n * τ := by
    obtain ⟨n, hn⟩ := exists_nat_gt (t / τ)
    exact ⟨n, (div_lt_iff₀ hτ).mp hn⟩
  choose N hN using ex
  let x := fun t => u (N t) t
  have eq (n : ℕ) : EqOn x (u n) (Iic (n * τ)) := by
    intro t ht
    exact (stab (N t) (max n (N t)) (le_max_right _ _) (hN t).le).symm.trans
      (stab n (max n (N t)) (le_max_left _ _) ht)
  have hxc : Continuous x := by
    apply continuous_iff_continuousAt.mpr
    intro t
    apply (hc (N t)).continuousAt.congr
    filter_upwards [Iio_mem_nhds (hN t)] with s hs'
    exact (eq (N t) (show s ≤ ↑(N t) * τ from (mem_Iio.mp hs').le)).symm
  refine ⟨x, hxc, ?_⟩
  funext t
  let n := N t
  have ht : t ≤ n * τ := (hN t).le
  have hf := hstep x (u n) hxc (hc n) _ (by positivity) (eq n)
  have ht' : t ≤ (n : ℝ) * τ + τ := by linarith
  have hv := eq (n+1) (show t ≤ ((n+1 : ℕ) : ℝ) * τ by push_cast; linarith)
  rw [hs] at hv
  exact (hf ht').trans hv.symm

end Steps
end

-- SDM.WellPosed
section
open Set Filter Topology

structure Model where
  a : ℝ
  b : ℝ
  c : ℝ
  d : ℝ
  e : ℝ
  α : ℝ
  γ : ℝ
  ha : 0 < a
  hb : 0 < b
  hc : 0 < c
  hd : 0 < d
  he : 0 < e
  hα : 0 < α
  hγ : 0 < γ

namespace Model
open Steps

abbrev Sol (m : Model) (τ : ℝ) (G I : ℝ → ℝ) : Prop :=
  IsSolution m.a m.b m.c m.d m.e m.α m.γ τ G I

abbrev Eqm (m : Model) (E : ℝ × ℝ) : Prop :=
  IsPositiveEquilibrium m.a m.b m.c m.d m.e m.α m.γ E

abbrev GAS (m : Model) (τ : ℝ) : Prop :=
  GASAtFittedParameters m.a m.b m.c m.d m.e m.α m.γ τ

def secretion (m : Model) (x : ℝ) : ℝ := m.d * hill m.α m.γ x

lemma secretion_nn (m : Model) (x : ℝ) : 0 ≤ m.secretion x :=
  mul_nonneg m.hd.le (div_nonneg (Real.rpow_nonneg (le_max_right x 0) _)
    (add_nonneg (Real.rpow_nonneg m.hα.le _) (Real.rpow_nonneg (le_max_right x 0) _)))

lemma secretion_cont (m : Model) : Continuous m.secretion := by
  have h : Continuous fun x : ℝ => (max x 0) ^ m.γ :=
    (continuous_id.max continuous_const).rpow_const (fun _ => Or.inr m.hγ.le)
  exact continuous_const.mul (h.div (continuous_const.add h) (fun x =>
    (add_pos_of_pos_of_nonneg (Real.rpow_pos_of_pos m.hα m.γ)
      (Real.rpow_nonneg (le_max_right x 0) _)).ne'))

theorem exists_solution (m : Model) {τ : ℝ} {g i : ℝ → ℝ} (hτ : 0 < τ) (hg : ContinuousOn g (Icc (-τ) 0))
    (hi : ContinuousOn i (Icc (-τ) 0)) (hpos : ∀ s ∈ Icc (-τ) 0, 0 < g s ∧ 0 < i s) :
    ∃ G I, m.Sol τ G I ∧ EqOn G g (Icc (-τ) 0) ∧ EqOn I i (Icc (-τ) 0) := by
  let clip := fun t : ℝ => min 0 (max (-τ) t)
  have hclip : Continuous clip := continuous_const.min (continuous_const.max continuous_id)
  have mem (t : ℝ) : clip t ∈ Icc (-τ) 0 :=
    ⟨le_min (by linarith) (le_max_left _ _), min_le_left _ _⟩
  have same {s : ℝ} (hs : s ∈ Icc (-τ) 0) : clip s = s := by
    simp [clip, max_eq_right hs.1, min_eq_right hs.2]
  let z := g ∘ clip
  let w := i ∘ clip
  have hz : Continuous z := hg.comp_continuous hclip mem
  have hw : Continuous w := hi.comp_continuous hclip mem
  let p := fun (x : ℝ → ℝ) (t : ℝ) => m.secretion (x (t - τ))
  let ins := fun x => extend w (p x) (fun _ => m.c)
  let q := fun x t => m.e + m.a * ins x t
  let F := fun x => extend z (fun _ => m.b) (q x)
  have hp {x} (hx : Continuous x) : Continuous (p x) :=
    m.secretion_cont.comp (hx.comp (continuous_id.sub continuous_const))
  have hI {x} (hx : Continuous x) : Continuous (ins x) :=
    extend_cont hw (hp hx) continuous_const
  have hq {x} (hx : Continuous x) : Continuous (q x) :=
    continuous_const.add (continuous_const.mul (hI hx))
  have HF {x} (hx : Continuous x) : Continuous (F x) :=
    extend_cont hz continuous_const (hq hx)
  have H0 (x : ℝ → ℝ) : EqOn (F x) z (Iic 0) := fun _ hs => extend_left hs
  have Hstep (x y : ℝ → ℝ) (hx : Continuous x) (hy : Continuous y)
      (T : ℝ) (_ : 0 ≤ T) (heq : EqOn x y (Iic T)) :
      EqOn (F x) (F y) (Iic (T + τ)) := by
    have hp' : EqOn (p x) (p y) (Icc 0 (T + τ)) := by
      intro t ht
      exact congrArg m.secretion (heq (show t - τ ≤ T by linarith [ht.2]))
    have hI' : EqOn (ins x) (ins y) (Iic (T + τ)) :=
      extend_agree hw (hp hx) continuous_const (hp hy) continuous_const hp' (fun _ _ => rfl)
    exact extend_agree hz continuous_const (hq hx) continuous_const (hq hy) (fun _ _ => rfl)
      (fun t ht => congrArg (fun r => m.e + m.a * r) (hI' ht.2))
  obtain ⟨x, hx, hfix⟩ := delayed_fixed_point hτ z hz F (fun _ => HF) H0 Hstep
  have hxg : EqOn x g (Icc (-τ) 0) := by
    intro t ht
    exact (congrFun hfix t).symm.trans ((H0 x ht.2).trans (congrArg g (same ht)))
  have hwi : EqOn (ins x) i (Icc (-τ) 0) := by
    intro t ht
    exact (extend_left ht.2).trans (congrArg i (same ht))
  refine ⟨x, ins x, ⟨hx.continuousOn, (hI hx).continuousOn, ?_, ?_, ?_⟩, hxg, hwi⟩
  · intro t ht
    rw [hxg ht, hwi ht]
    exact hpos t ht
  · intro t ht
    have h : HasDerivAt (F x) (m.b - q x t * F x t) t :=
      extend_deriv continuous_const (hq hx) ht
    rw [hfix] at h
    convert h using 1
    dsimp [q]
    ring
  · intro t ht
    exact extend_deriv (z := w) (hp hx) continuous_const ht

theorem future_unique (m : Model) {τ : ℝ} {G I g i : ℝ → ℝ} (hτ : 0 < τ) (hs : m.Sol τ G I) (hs' : m.Sol τ g i)
    (hg : EqOn G g (Icc (-τ) 0)) (hi : I 0 = i 0) :
    EqOn G g (Ici (-τ)) ∧ EqOn I i (Ici 0) := by
  have hz : -τ ≤ 0 := by linarith
  let q := fun t : ℝ => m.e + m.a * I (max 0 t)
  have hq : Continuous q := continuous_const.add (continuous_const.mul
    (hs.2.1.comp_continuous (continuous_const.max continuous_id)
      (fun t => hz.trans (le_max_left 0 t))))
  have H (n : ℕ) : EqOn G g (Icc (-τ) (n * τ)) ∧ EqOn I i (Icc 0 (n * τ)) := by
    induction n with
    | zero =>
      simp only [Nat.cast_zero, zero_mul, Icc_self]
      exact ⟨hg, fun t ht => by rw [mem_singleton_iff.mp ht, hi]⟩
    | succ n ih =>
      rw [Nat.cast_succ, add_mul, one_mul]
      have sub : Icc 0 (↑n * τ + τ) ⊆ Ici (-τ) := fun _ ht => hz.trans ht.1
      have hI : EqOn I i (Icc 0 (↑n * τ + τ)) := by
        apply eq_of_linear (hs.2.1.mono sub) (hs'.2.1.mono sub)
          (continuous_const (y := m.c)) hi
        intro t ht
        have hd : G (t - τ) = g (t - τ) :=
          ih.1 ⟨by linarith [ht.1], by linarith [ht.2]⟩
        convert (hs.2.2.2.2 t ht.1).sub (hs'.2.2.2.2 t ht.1) using 1 <;> try rfl
        rw [hd]
        ring
      have hG : EqOn G g (Icc 0 (↑n * τ + τ)) := by
        apply eq_of_linear (hs.1.mono sub) (hs'.1.mono sub) hq (hg ⟨hz, le_rfl⟩)
        intro t ht
        convert (hs.2.2.2.1 t ht.1).sub (hs'.2.2.2.1 t ht.1) using 1 <;> try rfl
        dsimp [q]
        rw [max_eq_right ht.1.le, hI (Ioo_subset_Icc_self ht)]
        ring
      exact ⟨fun t ht => (le_total t 0).elim (fun h => hg ⟨ht.1,h⟩)
        (fun h => hG ⟨h,ht.2⟩), hI⟩
  constructor
  · intro t ht
    obtain ⟨n, hn⟩ := exists_nat_gt (t / τ)
    exact (H n).1 ⟨ht, ((div_lt_iff₀ hτ).mp hn).le⟩
  · intro t ht
    obtain ⟨n, hn⟩ := exists_nat_gt (t / τ)
    exact (H n).2 ⟨ht, ((div_lt_iff₀ hτ).mp hn).le⟩

end Model
end

-- SDM.Equilibrium
section
open Set Filter Topology
namespace Model
open Steps

lemma positive_linear {y q : ℝ → ℝ} (h0 : 0 < y 0)
    (hy : ContinuousOn y (Ici 0)) (hq : Continuous q)
    (h : ∀ t, 0 < t → ∃ z, HasDerivAt y z t ∧ 0 ≤ z + q t * y t)
    {t : ℝ} (ht : 0 ≤ t) : 0 < y t := by
  let f := fun s => Real.exp (prim q s) * y s
  have hfc : ContinuousOn f (Ici 0) :=
    (Real.continuous_exp.comp (prim_cont hq)).continuousOn.mul hy
  have hf (s : ℝ) (hs : s ∈ interior (Ici (0 : ℝ))) :
      DifferentiableAt ℝ f s ∧ 0 ≤ deriv f s := by
    rw [interior_Ici] at hs
    obtain ⟨z, hz, hn⟩ := h s hs
    have hd : HasDerivAt f (Real.exp (prim q s) * q s * y s + Real.exp (prim q s) * z) s :=
      (prim_deriv hq s).exp.mul hz
    refine ⟨hd.differentiableAt, ?_⟩
    rw [hd.deriv]
    nlinarith only [mul_nonneg (Real.exp_pos (prim q s)).le hn]
  have hm := monotoneOn_of_deriv_nonneg (convex_Ici _) hfc
    (fun s hs => (hf s hs).1.differentiableWithinAt) (fun s hs => (hf s hs).2)
  have H : 0 < f t := lt_of_lt_of_le (show 0 < f 0 from mul_pos (Real.exp_pos _) h0)
    (hm (mem_Ici.mpr le_rfl) ht ht)
  exact pos_of_mul_pos_right H (Real.exp_pos _).le

theorem solution_pos (m : Model) {τ : ℝ} (hτ : 0 ≤ τ) {G I : ℝ → ℝ} (hs : m.Sol τ G I)
    {t : ℝ} (ht : -τ ≤ t) : 0 < G t ∧ 0 < I t := by
  rcases le_total t 0 with h | h
  · exact hs.2.2.1 t ⟨ht, h⟩
  have hz : -τ ≤ 0 := neg_nonpos.mpr hτ
  have h0 := hs.2.2.1 0 ⟨hz, le_rfl⟩
  have hG : ContinuousOn G (Ici 0) := hs.1.mono (Ici_subset_Ici.mpr hz)
  have hI : ContinuousOn I (Ici 0) := hs.2.1.mono (Ici_subset_Ici.mpr hz)
  let q := fun s => m.e + m.a * I (max 0 s)
  have hq : Continuous q := continuous_const.add (continuous_const.mul
    (hI.comp_continuous (continuous_const.max continuous_id) (le_max_left 0)))
  constructor
  · apply positive_linear h0.1 hG hq _ h
    intro s hs'
    refine ⟨_, hs.2.2.2.1 s hs', ?_⟩
    dsimp [q]
    rw [max_eq_right hs'.le]
    linarith only [m.hb]
  · apply positive_linear h0.2 hI (continuous_const (y := m.c)) _ h
    intro s hs'
    refine ⟨_, hs.2.2.2.2 s hs', ?_⟩
    rw [sub_add_cancel]
    exact m.secretion_nn _

lemma secretion_pos (m : Model) {x : ℝ} (hx : 0 < x) : 0 < m.secretion x := by
  unfold secretion hill
  rw [max_eq_left hx.le]
  have hn := Real.rpow_pos_of_pos hx m.γ
  exact mul_pos m.hd (div_pos hn (add_pos (Real.rpow_pos_of_pos m.hα m.γ) hn))

lemma secretion_mono (m : Model) : Monotone m.secretion := by
  intro x y hxy
  apply mul_le_mul_of_nonneg_left _ m.hd.le
  have ha := Real.rpow_pos_of_pos m.hα m.γ
  have hp := Real.rpow_le_rpow (le_max_right x 0) (max_le_max hxy (le_refl (0 : ℝ))) m.hγ.le
  unfold hill
  rw [div_le_div_iff₀ (add_pos_of_pos_of_nonneg ha (Real.rpow_nonneg (le_max_right x 0) _))
    (add_pos_of_pos_of_nonneg ha (Real.rpow_nonneg (le_max_right y 0) _))]
  nlinarith only [mul_le_mul_of_nonneg_left hp ha.le]

theorem equilibrium (m : Model) : ∃! E, m.Eqm E := by
  let j := fun x => m.secretion x / m.c
  let f := fun x => x * (m.e + m.a * j x)
  have hj (x) : 0 ≤ j x := div_nonneg (m.secretion_nn x) m.hc.le
  have hjm : Monotone j := fun _ _ h => div_le_div_of_nonneg_right (m.secretion_mono h) m.hc.le
  have hf : Continuous f := continuous_id.mul
    (continuous_const.add (continuous_const.mul (m.secretion_cont.div_const _)))
  have hfm : StrictMonoOn f (Ici 0) := by
    intro x hx y hy hxy
    exact lt_of_lt_of_le
      (mul_lt_mul_of_pos_right hxy (add_pos_of_pos_of_nonneg m.he
        (mul_nonneg m.ha.le (hj x))))
      (mul_le_mul_of_nonneg_left (add_le_add le_rfl
        (mul_le_mul_of_nonneg_left (hjm hxy.le) m.ha.le)) hy)
  have he := m.he
  have hbe := div_pos m.hb he
  have hi : m.b ≤ f (m.b / m.e) := by
    have hn := mul_nonneg hbe.le (mul_nonneg m.ha.le (hj (m.b / m.e)))
    dsimp [f]
    rw [mul_add, div_mul_cancel₀ _ he.ne']
    exact le_add_of_nonneg_right hn
  have hlo : f 0 < m.b := by simpa [f] using m.hb
  obtain ⟨x, hx, hfx⟩ := intermediate_value_Icc hbe.le hf.continuousOn
    (show m.b ∈ Icc (f 0) (f (m.b / m.e)) from ⟨hlo.le, hi⟩)
  have hx0 : 0 < x := lt_of_le_of_ne hx.1 (by
    rintro rfl
    exact hlo.ne hfx)
  refine ⟨(x, j x), ⟨hx0, div_pos (m.secretion_pos hx0) m.hc, ?_, ?_⟩, ?_⟩
  · change m.b - m.e * x - m.a * x * j x = 0
    dsimp [f] at hfx
    linarith
  · change m.secretion x - m.c * (m.secretion x / m.c) = 0
    rw [mul_div_cancel₀ _ m.hc.ne', sub_self]
  · rintro ⟨y, i⟩ ⟨hy, _, h1, h2⟩
    change 0 < y at hy
    change m.secretion y - m.c * i = 0 at h2
    have hiy : i = j y := (eq_div_iff m.hc.ne').mpr (by linarith)
    have hfy : f y = m.b := by
      change m.b - m.e * y - m.a * y * i = 0 at h1
      dsimp [f]
      rw [← hiy]
      linarith
    have hyx := hfm.injOn hy.le hx0.le (hfy.trans hfx.symm)
    rw [hiy, hyx]

end Model
end

-- SDM.Scalar
section
open Set Filter Topology
open Steps

structure Oscillator where
  c : ℝ
  L : ℝ
  f : ℝ → ℝ
  k : ℝ → ℝ
  p : ℝ → ℝ
  l : ℝ → ℝ
  hc : 0 < c
  hL : 0 < L
  f0 : f 0 = 0
  p0 : p 0 = 0
  df : ∀ x, HasDerivAt f (k x) x
  dp : ∀ x, HasDerivAt p (l x) x
  ck : Continuous k
  cl : Continuous l
  hk : ∀ x, 0 < k x
  hl : ∀ x, 0 < l x
  hmax : ∀ x, l x ≤ L

namespace Oscillator

lemma cf (o : Oscillator) : Continuous o.f := continuous_iff_continuousAt.mpr fun x => (o.df x).continuousAt
lemma cp (o : Oscillator) : Continuous o.p := continuous_iff_continuousAt.mpr fun x => (o.dp x).continuousAt
lemma mf (o : Oscillator) : StrictMono o.f :=
  strictMono_of_deriv_pos fun x => (o.df x).deriv.symm ▸ o.hk x
lemma mp (o : Oscillator) : StrictMono o.p :=
  strictMono_of_deriv_pos fun x => (o.dp x).deriv.symm ▸ o.hl x

lemma fp_nn (o : Oscillator) (x : ℝ) : 0 ≤ o.f x * o.p x := by
  rcases le_total 0 x with hx | hx
  · exact mul_nonneg (o.f0 ▸ o.mf.monotone hx) (o.p0 ▸ o.mp.monotone hx)
  · exact mul_nonneg_of_nonpos_of_nonpos (o.f0 ▸ o.mf.monotone hx) (o.p0 ▸ o.mp.monotone hx)

lemma lip (o : Oscillator) (x y : ℝ) : (o.p x - o.p y) ^ 2 ≤ o.L ^ 2 * (x - y) ^ 2 := by
  have H {x y : ℝ} (h : y < x) : (o.p x - o.p y) ^ 2 ≤ o.L ^ 2 * (x - y) ^ 2 := by
    obtain ⟨z, _, hz⟩ := exists_hasDerivAt_eq_slope o.p o.l h o.cp.continuousOn
      (fun z _ => o.dp z)
    rw [← mul_pow]
    exact pow_le_pow_left₀ (sub_nonneg.mpr (o.mp.monotone h.le))
      ((div_le_iff₀ (sub_pos.mpr h)).mp (hz ▸ o.hmax z)) 2
  rcases lt_trichotomy x y with h | rfl | h
  · rw [← neg_sq (o.p x - o.p y), ← neg_sq (x - y), neg_sub, neg_sub]
    exact H h
  · simp
  exact H h

end Oscillator
end

-- SDM.LogModel
section
open Set Filter Topology
namespace Model

def slope (m : Model) : ℝ := m.a * m.d * m.γ / 4

def gain (m : Model) (z : ℝ) : ℝ :=
  m.a * m.d * m.γ * (m.α ^ m.γ * z ^ m.γ) / (m.α ^ m.γ + z ^ m.γ)^2

lemma gain_pos (m : Model) {z : ℝ} (hz : 0 < z) : 0 < m.gain z := by
  have hα := Real.rpow_pos_of_pos m.hα m.γ
  have h := Real.rpow_pos_of_pos hz m.γ
  exact div_pos (mul_pos (mul_pos (mul_pos m.ha m.hd) m.hγ) (mul_pos hα h))
    (pow_pos (add_pos hα h) _)

lemma gain_le (m : Model) {z : ℝ} (hz : 0 < z) : m.gain z ≤ m.slope := by
  have hp := mul_pos (mul_pos m.ha m.hd) m.hγ
  have hn := add_pos (Real.rpow_pos_of_pos m.hα m.γ) (Real.rpow_pos_of_pos hz m.γ)
  unfold gain slope
  rw [div_le_div_iff₀ (pow_pos hn _) (by norm_num)]
  linarith only [mul_nonneg hp.le (sq_nonneg (m.α ^ m.γ - z ^ m.γ))]

lemma gain_cont (m : Model) {g : ℝ} (hg0 : 0 < g) :
    Continuous (fun x => m.gain (g * Real.exp x)) := by
  have hg : Continuous fun x => (g * Real.exp x) ^ m.γ :=
    (continuous_const.mul Real.continuous_exp).rpow_const (fun _ => Or.inr m.hγ.le)
  have hg' (x : ℝ) : m.α ^ m.γ + (g * Real.exp x) ^ m.γ ≠ 0 := by
    have hα := Real.rpow_pos_of_pos m.hα m.γ
    positivity
  exact (continuous_const.mul (continuous_const.mul hg)).div
    ((continuous_const.add hg).pow 2) (fun x => pow_ne_zero _ (hg' x))

lemma response_deriv (m : Model) {g : ℝ} (hg : 0 < g) (x : ℝ) :
    HasDerivAt (fun y => m.a * (m.secretion (g * Real.exp y) - m.secretion g))
      (m.gain (g * Real.exp x)) x := by
  let z := fun y => g * Real.exp y
  have hp (y) : 0 < z y := mul_pos hg (Real.exp_pos y)
  have hz : HasDerivAt z (z x) x := (Real.hasDerivAt_exp x).const_mul g
  have hw : HasDerivAt (fun y => z y ^ m.γ) (m.γ * z x ^ m.γ) x := by
    convert hz.rpow_const (p := m.γ) (Or.inl (hp x).ne') using 1
    rw [Real.rpow_sub_one (hp x).ne']
    field_simp [(hp x).ne']
  have hd := add_pos (Real.rpow_pos_of_pos m.hα m.γ) (Real.rpow_pos_of_pos (hp x) m.γ)
  have he : (fun y => m.a * (m.secretion (g * Real.exp y) - m.secretion g)) =
      fun y => m.a * (m.d * (z y ^ m.γ / (m.α ^ m.γ + z y ^ m.γ)) - m.secretion g) := by
    funext y
    change m.a * (m.secretion (z y) - m.secretion g) = _
    simp only [secretion, hill, max_eq_left (hp y).le]
  rw [he]
  have hh := (((hw.div (hw.const_add (m.α ^ m.γ)) hd.ne').const_mul m.d).sub_const
    (m.secretion g)).const_mul m.a
  convert hh using 1 <;> try rfl
  dsimp only [gain, z]
  ring

def osc (m : Model) {g : ℝ} (hg : 0 < g) : Oscillator where
  c := m.c
  L := m.slope
  f x := m.b / g - m.b / (g * Real.exp x)
  k x := m.b / (g * Real.exp x)
  p x := m.a * (m.secretion (g * Real.exp x) - m.secretion g)
  l x := m.gain (g * Real.exp x)
  hc := m.hc
  hL := div_pos (mul_pos (mul_pos m.ha m.hd) m.hγ) (by norm_num)
  f0 := by simp
  p0 := by simp
  df x := by
    have hp := mul_pos hg (Real.exp_pos x)
    have h := ((hasDerivAt_const x m.b).div ((Real.hasDerivAt_exp x).const_mul g)
      hp.ne').const_sub (m.b / g)
    convert h using 1 <;> try rfl
    field_simp [hg.ne', (Real.exp_pos x).ne']
    ring
  dp := m.response_deriv hg
  ck := continuous_const.div (continuous_const.mul Real.continuous_exp)
    (fun x => (mul_pos hg (Real.exp_pos x)).ne')
  cl := m.gain_cont hg
  hk x := div_pos m.hb (mul_pos hg (Real.exp_pos x))
  hl x := m.gain_pos (mul_pos hg (Real.exp_pos x))
  hmax x := m.gain_le (mul_pos hg (Real.exp_pos x))

end Model
end

-- SDM.Basics
section
open Set Filter Topology
namespace Model

def vel (m : Model) (z i : ℝ) : ℝ := m.b / z - m.e - m.a * i

lemma vel_eq (m : Model) {E : ℝ × ℝ} (hE : m.Eqm E) : m.vel E.1 E.2 = 0 := by
  have he := hE.2.2.1
  unfold vel
  field_simp [hE.1.ne']
  linarith

lemma clamp_deriv {f : ℝ → ℝ} {t y a : ℝ} (ht : a < t) (h : HasDerivAt f y t) :
    HasDerivAt (fun s => f (max a s)) y t := by
  apply h.congr_of_eventuallyEq
  filter_upwards [Ioi_mem_nhds ht] with s hs
  rw [max_eq_right (mem_Ioi.mp hs).le]

def CompleteGAS (m : Model) (τ : ℝ) : Prop :=
  m.GAS τ ∧ ∀ g i : ℝ → ℝ,
    ContinuousOn g (Icc (-τ) 0) → ContinuousOn i (Icc (-τ) 0) →
    (∀ t ∈ Icc (-τ) 0, 0 < g t ∧ 0 < i t) →
    ∃ G I, m.Sol τ G I ∧ EqOn G g (Icc (-τ) 0) ∧ EqOn I i (Icc (-τ) 0) ∧
      (∀ t ≥ -τ, 0 < G t ∧ 0 < I t) ∧
      ∀ G' I', m.Sol τ G' I' → EqOn G' g (Icc (-τ) 0) → EqOn I' i (Icc (-τ) 0) →
        EqOn G' G (Ici (-τ)) ∧ EqOn I' I (Ici (-τ))

theorem complete_of_gas (m : Model) {τ : ℝ} (ht : 0 < τ) (h : m.GAS τ) :
    m.CompleteGAS τ := by
  refine ⟨h, ?_⟩
  intro g i hg hi hp
  obtain ⟨G,I,hs,hG,hI⟩ := m.exists_solution ht hg hi hp
  refine ⟨G,I,hs,hG,hI,fun _ hu => m.solution_pos ht.le hs hu,?_⟩
  intro G' I' hs' hG' hI'
  have h0 : (0 : ℝ) ∈ Icc (-τ) 0 := ⟨by linarith, le_rfl⟩
  obtain ⟨H,K⟩ := m.future_unique ht hs' hs (hG'.trans hG.symm) ((hI' h0).trans (hI h0).symm)
  exact ⟨H, fun t hu => (le_total t 0).elim (fun h' => (hI'.trans hI.symm) ⟨hu,h'⟩)
    (fun h' => K h')⟩

end Model
end

-- SDM.Compact
section
open Filter Set Topology
namespace OrbitLimit

lemma barrier {f : ℝ → ℝ} {b T : ℝ} (ht : 0 ≤ T)
    (hc : ContinuousOn f (Icc 0 T)) (h0 : f 0 ≤ b)
    (hd : ∀ t ∈ Ioc 0 T, b < f t → ∃ d, HasDerivAt f d t ∧ d < 0) :
    f T ≤ b := by
  obtain ⟨s, hs, hmax⟩ := isCompact_Icc.exists_isMaxOn (nonempty_Icc.mpr ht) hc
  by_contra! h
  have hbs := lt_of_lt_of_le h (hmax (right_mem_Icc.mpr ht))
  have hpos : 0 < s := lt_of_le_of_ne hs.1 (by rintro rfl; exact hbs.not_ge h0)
  obtain ⟨d, hd', hneg⟩ := hd s ⟨hpos,hs.2⟩ hbs
  have hsl : Tendsto (slope f s) (𝓝[<] s) (𝓝 d) :=
    hd'.tendsto_slope.mono_left (nhdsWithin_mono _ (fun _ hx => ne_of_lt hx))
  have hnn : 0 ≤ d := by
    apply ge_of_tendsto hsl
    filter_upwards [self_mem_nhdsWithin, mem_nhdsWithin_of_mem_nhds (Ioi_mem_nhds hpos)]
      with t ht' htp
    rw [slope_comm, slope_def_field]
    exact div_nonneg (sub_nonneg.mpr (hmax ⟨le_of_lt htp,(le_of_lt ht').trans hs.2⟩))
      (sub_nonneg.mpr (le_of_lt ht'))
  exact hneg.not_ge hnn

lemma floor {f : ℝ → ℝ} {b T : ℝ} (ht : 0 ≤ T)
    (hc : ContinuousOn f (Icc 0 T)) (h0 : b ≤ f 0)
    (hd : ∀ t ∈ Ioc 0 T, f t < b → ∃ d, HasDerivAt f d t ∧ 0 < d) :
    b ≤ f T := by
  apply le_of_neg_le_neg
  apply barrier ht hc.neg (neg_le_neg h0)
  intro t ht' h
  obtain ⟨d,hder,hpos⟩ := hd t ht' (neg_lt_neg_iff.mp h)
  exact ⟨-d,hder.neg,neg_neg_of_pos hpos⟩

lemma bounded_limit {B : ℝ} (U : Ultrafilter ℕ) {g : ℕ → ℝ}
    (h : ∀ᶠ n in (U : Filter ℕ), g n ∈ Icc 0 B) :
    ∃ z ∈ Icc 0 B, Tendsto g (U : Filter ℕ) (𝓝 z) := by
  have hm : (Ultrafilter.map g U : Filter ℝ) ≤ 𝓟 (Icc 0 B) := by
    rw [Ultrafilter.coe_map, le_principal_iff]
    exact h
  obtain ⟨z,hz,t⟩ := isCompact_Icc.ultrafilter_le_nhds _ hm
  exact ⟨z,hz, by rw [Ultrafilter.coe_map] at t; exact t⟩

lemma joint {f : ℕ → ℝ → ℝ} {g : ℝ → ℝ} {l : Filter ℕ} {C : ℝ}
    (hC : 0 < C) (hp : ∀ x, Tendsto (fun n => f n x) l (𝓝 (g x)))
    (hlip : ∀ x : ℝ, ∀ᶠ n in l, ∀ y : ℝ, dist y x < 1 →
      dist (f n y) (f n x) ≤ C * dist y x) (x : ℝ) :
    Tendsto (fun a : ℕ × ℝ => f a.1 a.2) (l ×ˢ 𝓝 x) (𝓝 (g x)) := by
  apply Metric.tendsto_nhds.mpr
  intro ε he
  have h₁ : ∀ᶠ n in l, dist (f n x) (g x) < ε/2 :=
    Metric.tendsto_nhds.mp (hp x) _ (half_pos he)
  have h₂ : ∀ᶠ y in 𝓝 x, dist y x < min 1 (ε/2/C) :=
    Metric.ball_mem_nhds x (by positivity)
  filter_upwards [tendsto_fst.eventually (hlip x), tendsto_fst.eventually h₁,
    tendsto_snd.eventually h₂] with a ha hb hc
  have h₃ := ha a.2 (lt_min_iff.mp hc).1
  have h₄ := (lt_div_iff₀ hC).mp (lt_min_iff.mp hc).2
  exact lt_of_le_of_lt (dist_triangle (f a.1 a.2) (f a.1 x) (g x)) (by
    linarith only [h₃,h₄,hb])

lemma slope_close {f f' : ℝ → ℝ} {x y v ε δ : ℝ}
    (hne : y ≠ x) (hy : dist y x < δ)
    (hd : ∀ t : ℝ, dist t x < δ → HasDerivAt f (f' t) t ∧ dist (f' t) v < ε) :
    dist (slope f x y) v < ε := by
  have H {a b : ℝ} (hab : a < b) (hm : ∀ t ∈ Icc a b, dist t x < δ) :
      dist (slope f a b) v < ε := by
    obtain ⟨c,hc,h⟩ := exists_hasDerivAt_eq_slope f f' hab
      (fun t ht => (hd t (hm t ht)).1.continuousAt.continuousWithinAt)
      (fun t ht => (hd t (hm t (Ioo_subset_Icc_self ht))).1)
    rw [slope_def_field, ← h]
    exact (hd c (hm c (Ioo_subset_Icc_self hc))).2
  rw [Real.dist_eq] at hy
  rcases lt_or_gt_of_ne hne with h|h
  · rw [slope_comm]
    apply H h
    intro t ht
    rw [Real.dist_eq, abs_of_nonpos (sub_nonpos.mpr ht.2)]
    linarith [ht.1,neg_le_abs (y-x)]
  apply H h
  intro t ht
  rw [Real.dist_eq, abs_of_nonneg (sub_nonneg.mpr ht.1)]
  linarith [ht.2,le_abs_self (y-x)]

lemma limit_deriv {f f' : ℕ → ℝ → ℝ} {g : ℝ → ℝ} {x v : ℝ} {l : Filter ℕ} [l.NeBot]
    (hp : ∀ s, Tendsto (fun n => f n s) l (𝓝 (g s)))
    (hd : ∀ᶠ a : ℕ × ℝ in l ×ˢ 𝓝 x, HasDerivAt (f a.1) (f' a.1 a.2) a.2)
    (hv : Tendsto (fun a : ℕ × ℝ => f' a.1 a.2) (l ×ˢ 𝓝 x) (𝓝 v)) :
    HasDerivAt g v x := by
  rw [hasDerivAt_iff_tendsto_slope, Metric.tendsto_nhdsWithin_nhds]
  intro ε hε
  have h := hd.and (Metric.tendsto_nhds.mp hv _ (half_pos hε))
  obtain ⟨s,hs,u,hu,sub⟩ := mem_prod_iff.mp h
  obtain ⟨δ,hδ,hsub⟩ := Metric.mem_nhds_iff.mp hu
  refine ⟨δ,hδ,?_⟩
  intro y hy hyx
  have hc : Tendsto (fun n => slope (f n) x y) l (𝓝 (slope g x y)) := by
    simp only [slope_def_field]
    exact ((hp y).sub (hp x)).div_const _
  apply lt_of_le_of_lt _ (half_lt_self hε)
  apply le_of_tendsto (hc.dist tendsto_const_nhds)
  filter_upwards [hs] with n hn
  apply le_of_lt
  exact slope_close (f' := f' n) (show y ≠ x from hy) hyx (fun t ht => sub
    (show (n,t) ∈ s ×ˢ u from ⟨hn,hsub ht⟩))

end OrbitLimit
end

-- SDM.Trapping
section
open Set Filter Topology
namespace Model
open OrbitLimit

lemma secretion_le (m : Model) (x : ℝ) : m.secretion x ≤ m.d := by
  have ha := Real.rpow_pos_of_pos m.hα m.γ
  have ht := Real.rpow_nonneg (le_max_right x 0) m.γ
  apply mul_le_of_le_one_right m.hd.le
  unfold hill
  exact (div_le_one (add_pos_of_pos_of_nonneg ha ht)).mpr (le_add_of_nonneg_left ha.le)

lemma common_bounds (m : Model) {C : ℝ} (hC : 0 < C) :
    ∃ B > 0, ∀ τ ≥ 0, ∀ G I, m.Sol τ G I → G 0 ≤ C → I 0 ≤ C →
    ∀ t ≥ (0 : ℝ), G t ∈ Icc 0 B ∧ I t ∈ Icc 0 B := by
  let B := C + m.b/m.e + m.d/m.c
  have hbe := div_pos m.hb m.he
  have hdc := div_pos m.hd m.hc
  have b₀ : C ≤ B := by dsimp [B]; linarith
  have hb : m.b ≤ B * m.e :=
    (div_le_iff₀ m.he).mp (by dsimp [B]; linarith)
  have hd : m.d ≤ B * m.c :=
    (div_le_iff₀ m.hc).mp (by dsimp [B]; linarith)
  refine ⟨B, hC.trans_le b₀, ?_⟩
  intro τ hτ G I hs hG hI t ht
  have sub : Icc 0 t ⊆ Ici (-τ) := fun _ hx => (neg_nonpos.mpr hτ).trans hx.1
  have hp := m.solution_pos hτ hs ((neg_nonpos.mpr hτ).trans ht)
  refine ⟨⟨hp.1.le, barrier ht (hs.1.mono sub) (hG.trans b₀) ?_⟩,
    ⟨hp.2.le, barrier ht (hs.2.1.mono sub) (hI.trans b₀) ?_⟩⟩
  · intro s hs' h
    have hp' := m.solution_pos hτ hs ((neg_nonpos.mpr hτ).trans hs'.1.le)
    refine ⟨_,hs.2.2.2.1 s hs'.1,?_⟩
    linarith only [hb, mul_lt_mul_of_pos_left h m.he, mul_pos (mul_pos m.ha hp'.1) hp'.2]
  · intro s hs' h
    refine ⟨_,hs.2.2.2.2 s hs'.1,?_⟩
    change m.secretion _ - m.c * I s < 0
    linarith only [hd, mul_lt_mul_of_pos_left h m.hc, m.secretion_le (G (s-τ))]

lemma uniform_bounds (m : Model) {τ C : ℝ} (hτ : 0 ≤ τ) (hC : 0 < C) :
    ∃ B > 0, ∀ G I, m.Sol τ G I → G 0 ≤ C → I 0 ≤ C →
    ∀ t ≥ (0 : ℝ), G t ∈ Icc 0 B ∧ I t ∈ Icc 0 B := by
  obtain ⟨B,hB,h⟩ := m.common_bounds hC
  exact ⟨B,hB,h τ hτ⟩

lemma track {f : ℝ → ℝ} {T L r z : ℝ} (ht : 0 ≤ T) (hL : 0 < L) (hr : 0 < r)
    (hc : ContinuousOn f (Icc 0 T)) (h0 : |f 0 - z| ≤ r)
    (hd : ∀ t ∈ Ioc 0 T, ∃ p y, L ≤ p ∧ |y| ≤ L*r ∧
      HasDerivAt f (y - p*(f t - z)) t) : |f T - z| ≤ r := by
  have hi := abs_le.mp h0
  have h1 : f T ≤ z+r := by
    apply barrier ht hc (by linarith)
    intro s hs h
    obtain ⟨p,y,hp,hy,h'⟩ := hd s hs
    refine ⟨_,h',?_⟩
    linarith only [(abs_le.mp hy).2, mul_le_mul_of_nonneg_right hp hr.le,
      mul_lt_mul_of_pos_left (show r < f s - z by linarith) (hL.trans_le hp)]
  have h2 : z-r ≤ f T := by
    apply OrbitLimit.floor ht hc (by linarith)
    intro s hs h
    obtain ⟨p,y,hp,hy,h'⟩ := hd s hs
    refine ⟨_,h',?_⟩
    linarith only [(abs_le.mp hy).1, mul_le_mul_of_nonneg_right hp hr.le,
      mul_lt_mul_of_pos_left (show f s - z < -r by linarith) (hL.trans_le hp)]
  exact abs_le.mpr ⟨by linarith, by linarith⟩

lemma finite_stability (m : Model) {τ : ℝ} (hτ : 0 ≤ τ) {E : ℝ × ℝ} (hE : m.Eqm E)
    (n : ℕ) (ε : ℝ) (he : 0 < ε) :
    ∃ δ > 0, ∀ G I, m.Sol τ G I →
      (∀ t ∈ Icc (-τ) 0, |G t-E.1| < δ ∧ |I t-E.2| < δ) →
      ∀ t ∈ Icc (-τ) (↑n * τ), |G t-E.1| < ε ∧ |I t-E.2| < ε := by
  induction n generalizing ε with
  | zero =>
    rw [Nat.cast_zero, zero_mul]
    exact ⟨ε,he,fun _ _ _ h => h⟩
  | succ n ih =>
    let r := ε/2
    let s := min r (m.e*r/(m.a*E.1))
    have hr : 0 < r := half_pos he
    have ha := mul_pos m.ha hE.1
    have hsr : s ≤ r := min_le_left _ _
    have hs : 0 < s := lt_min hr (div_pos (mul_pos m.he hr) ha)
    have hsa : s * (m.a*E.1) ≤ m.e*r := (le_div_iff₀ ha).mp (min_le_right _ _)
    obtain ⟨l,hl,hc⟩ := Metric.continuousAt_iff.mp
      (m.secretion_cont.continuousAt (x := E.1)) (m.c*s) (mul_pos m.hc hs)
    obtain ⟨d,hd,h₁⟩ := ih l hl
    refine ⟨min d s,lt_min hd hs,?_⟩
    intro G I hsol hist t ht
    have old := h₁ G I hsol (fun a ha =>
      ⟨(lt_min_iff.mp (hist a ha).1).1,(lt_min_iff.mp (hist a ha).2).1⟩)
    have hz : -τ ≤ 0 := neg_nonpos.mpr hτ
    have hse := hsr.trans_lt (half_lt_self he)
    rcases le_total t 0 with ht'|ht'
    · obtain ⟨g,i⟩ := hist t ⟨ht.1,ht'⟩
      exact ⟨(lt_min_iff.mp g).2.trans hse,(lt_min_iff.mp i).2.trans hse⟩
    have h0 := hist 0 ⟨hz,le_rfl⟩
    have hb : t ≤ ↑n * τ + τ := by simpa only [Nat.cast_succ, add_mul, one_mul] using ht.2
    have hI : ∀ u ∈ Icc 0 t, |I u - E.2| ≤ s := by
      intro u hu
      apply track hu.1 m.hc hs
        (hsol.2.1.mono (fun _ h => hz.trans h.1)) (lt_min_iff.mp h0.2).2.le
      intro a ha'
      have hh : a-τ ∈ Icc (-τ) (↑n*τ) := ⟨by linarith [ha'.1], by linarith [ha'.2,hu.2]⟩
      have hp : dist (G (a-τ)) E.1 < l := by rw [Real.dist_eq]; exact (old _ hh).1
      have hq := hc hp
      rw [Real.dist_eq] at hq
      refine ⟨m.c,m.secretion (G (a-τ))-m.secretion E.1,le_rfl,hq.le,?_⟩
      convert hsol.2.2.2.2 a ha'.1 using 1
      unfold secretion
      linarith only [hE.2.2.2]
    have hG : |G t-E.1| ≤ r := by
      apply track ht' m.he hr
        (hsol.1.mono (fun _ h => hz.trans h.1)) ((lt_min_iff.mp h0.1).2.le.trans hsr)
      intro a ha'
      have hp := m.solution_pos hτ hsol (hz.trans ha'.1.le)
      refine ⟨m.e+m.a*I a,-(m.a*E.1)*(I a-E.2),
        le_add_of_nonneg_right (mul_pos m.ha hp.2).le,?_,?_⟩
      · rw [abs_mul, abs_neg, abs_of_pos ha, mul_comm]
        exact (mul_le_mul_of_nonneg_right (hI a ⟨ha'.1.le,ha'.2⟩) ha.le).trans hsa
      convert hsol.2.2.2.1 a ha'.1 using 1
      linarith only [hE.2.2.1]
    exact ⟨hG.trans_lt (half_lt_self he), (hI t ⟨ht',le_rfl⟩).trans_lt hse⟩

end Model
end

-- SDM.Translate
section
open Set Filter Topology
namespace Model
open OrbitLimit

def Entire (m : Model) (τ : ℝ) (G I : ℝ → ℝ) : Prop :=
  (∃ B : ℝ, 0 < B ∧ ∀ t, G t ∈ Icc 0 B ∧ I t ∈ Icc 0 B) ∧
    (∀ t : ℝ, HasDerivAt G (m.b - m.e * G t - m.a * G t * I t) t) ∧
    (∀ t : ℝ, HasDerivAt I (m.secretion (G (t-τ)) - m.c * I t) t)

lemma entire_pos (m : Model) {τ : ℝ} {G I : ℝ → ℝ} (h : m.Entire τ G I)
    (t : ℝ) : 0 < G t ∧ 0 < I t := by
  obtain ⟨_,_,hb⟩ := h.1
  have hg (x : ℝ) : 0 < G x := by
    refine lt_of_le_of_ne (hb x).1.1 ?_
    intro he
    have hm : IsLocalMin G x := Eventually.of_forall (fun y => he ▸ (hb y).1.1)
    have hz := hm.hasDerivAt_eq_zero (h.2.1 x)
    rw [← he] at hz
    linarith only [m.hb,hz]
  refine ⟨hg t,lt_of_le_of_ne (hb t).2.1 ?_⟩
  intro he
  have hm : IsLocalMin I t := Eventually.of_forall (fun y => he ▸ (hb y).2.1)
  have hz := hm.hasDerivAt_eq_zero (h.2.2 t)
  rw [← he] at hz
  linarith only [hz,m.secretion_pos (hg (t-τ))]

lemma joint_shift {f : ℕ → ℝ → ℝ} {g : ℝ → ℝ} {S : ℕ → ℝ} {l : Filter ℕ}
    (hs : Tendsto S l atTop) {C : ℝ} (hC : 0 < C)
    (hp : ∀ t, Tendsto (fun n => f n (S n + t)) l (𝓝 (g t)))
    (hd : ∀ n t, 0 < t → ∃ d, HasDerivAt (f n) d t ∧ |d| ≤ C)
    (x : ℝ) : Tendsto (fun a : ℕ × ℝ => f a.1 (S a.1 + a.2)) (l ×ˢ 𝓝 x) (𝓝 (g x)) := by
  apply joint (f := fun n t => f n (S n + t)) hC hp _ x
  intro s
  filter_upwards [hs.eventually (eventually_gt_atTop (1-s))] with n hn
  intro y hy
  rw [Real.dist_eq] at hy
  have hs' : S n+s ∈ Ioi (0:ℝ) := by rw [mem_Ioi]; linarith
  have hy' : S n+y ∈ Ioi (0:ℝ) := by
    rw [mem_Ioi]
    linarith [(abs_lt.mp hy).1]
  have dif (a : ℝ) (ha : a ∈ Ioi (0:ℝ)) : DifferentiableAt ℝ (f n) a := by
    obtain ⟨_,h,_⟩ := hd n a ha
    exact h.differentiableAt
  have bd (a : ℝ) (ha : a ∈ Ioi (0:ℝ)) : ‖deriv (f n) a‖ ≤ C := by
    obtain ⟨d,h,h'⟩ := hd n a ha
    rwa [h.deriv,Real.norm_eq_abs]
  have h := (convex_Ioi _).norm_image_sub_le_of_norm_deriv_le dif bd hs' hy'
  simpa only [Real.dist_eq,Real.norm_eq_abs, add_sub_add_left_eq_sub] using h

lemma shifted_interior {S : ℕ → ℝ} {l : Filter ℕ} (hs : Tendsto S l atTop) (x : ℝ) :
    ∀ᶠ a : ℕ × ℝ in l ×ˢ 𝓝 x, 0 < S a.1 + a.2 := by
  filter_upwards [tendsto_fst.eventually (hs.eventually (eventually_gt_atTop (1-x))),
    tendsto_snd.eventually (show ∀ᶠ u in 𝓝 x, x-1<u from Ioi_mem_nhds (by linarith))]
    with a h1 h2
  linarith

lemma shift_deriv {f : ℝ → ℝ} {S t y : ℝ} (hd : HasDerivAt f y (S+t)) :
    HasDerivAt (fun x => f (S+x)) y t := by
  simpa only [Function.comp_def,mul_one] using hd.comp t ((hasDerivAt_id' t).const_add S)

theorem translate_limit (m : Model) {τ : ℝ}
    (G I : ℕ → ℝ → ℝ) (hs : ∀ n, m.Sol τ (G n) (I n))
    {B : ℝ} (hB : 0 < B) (hb : ∀ n t, 0 ≤ t → G n t ∈ Icc 0 B ∧ I n t ∈ Icc 0 B)
    {S : ℕ → ℝ} (hS : Tendsto S atTop atTop) :
    ∃ (l : Filter ℕ) (_ : l.NeBot) (g i : ℝ → ℝ), m.Entire τ g i ∧
      Tendsto (fun n => G n (S n)) l (𝓝 (g 0)) ∧ Tendsto (fun n => I n (S n)) l (𝓝 (i 0)) := by
  let U := Ultrafilter.of (atTop : Filter ℕ)
  let l : Filter ℕ := U
  have hT : Tendsto S l atTop := hS.mono_left (Ultrafilter.of_le _)
  have bound (t : ℝ) : ∀ᶠ n in l, G n (S n+t) ∈ Icc 0 B ∧ I n (S n+t) ∈ Icc 0 B := by
    filter_upwards [hT.eventually (eventually_ge_atTop (-t))] with n hn
    exact hb n _ (by linarith)
  choose g bg tg using fun t => bounded_limit U ((bound t).mono (fun _ h => h.1))
  choose i bi ti using fun t => bounded_limit U ((bound t).mono (fun _ h => h.2))
  have cx := add_pos (add_pos m.hb (mul_pos m.he hB)) (mul_pos (mul_pos m.ha hB) hB)
  have cy := add_pos m.hd (mul_pos m.hc hB)
  have Gjoint := joint_shift (f := G) (g := g) hT cx tg (by
    intro n t ht
    obtain ⟨⟨a,b⟩,⟨c,d⟩⟩ := hb n t ht.le
    refine ⟨_,(hs n).2.2.2.1 t ht,abs_le.mpr ?_⟩
    have h1 := mul_le_mul_of_nonneg_left b m.he.le
    have h2 := mul_le_mul_of_nonneg_left (mul_le_mul b d c hB.le) m.ha.le
    have h3 := mul_nonneg m.he.le a
    have h4 := mul_nonneg (mul_nonneg m.ha.le a) c
    constructor <;> linarith only [m.hb,h1,h2,h3,h4])
  have Ijoint := joint_shift (f := I) (g := i) hT cy ti (by
    intro n t ht
    obtain ⟨a,b⟩ := (hb n t ht.le).2
    refine ⟨_,(hs n).2.2.2.2 t ht,?_⟩
    change |m.secretion (G n (t-τ)) - m.c * I n t| ≤ _
    have h1 := mul_le_mul_of_nonneg_left b m.hc.le
    have h2 := mul_nonneg m.hc.le a
    exact abs_le.mpr (by constructor <;> linarith only
      [h1,h2,m.secretion_nn (G n (t-τ)),m.secretion_le (G n (t-τ))]))
  refine ⟨l, by dsimp [l]; infer_instance,g,i,⟨⟨B,hB,fun t => ⟨bg t,bi t⟩⟩,?_,?_⟩,
    by simpa only [add_zero] using tg 0, by simpa only [add_zero] using ti 0⟩
  · intro t
    apply limit_deriv (l := l) (f := fun n u => G n (S n+u))
      (f' := fun n u => m.b - m.e * G n (S n+u) - m.a * G n (S n+u) * I n (S n+u)) tg
    · filter_upwards [shifted_interior hT t] with a ha
      exact shift_deriv ((hs a.1).2.2.2.1 _ ha)
    exact (tendsto_const_nhds.sub ((Gjoint t).const_mul m.e)).sub
      (((Gjoint t).const_mul m.a).mul (Ijoint t))
  · intro t
    apply limit_deriv (l := l) (f := fun n u => I n (S n+u))
      (f' := fun n u => m.secretion (G n (S n+(u-τ))) - m.c * I n (S n+u)) ti
    · filter_upwards [shifted_interior hT t] with a ha
      rw [← add_sub_assoc]
      exact shift_deriv ((hs a.1).2.2.2.2 _ ha)
    have hdel : Tendsto (fun a : ℕ × ℝ => G a.1 (S a.1+(a.2-τ))) (l ×ˢ 𝓝 t) (𝓝 (g (t-τ))) :=
      (Gjoint (t-τ)).comp (tendsto_fst.prodMk (tendsto_snd.sub_const τ))
    exact (m.secretion_cont.continuousAt.tendsto.comp hdel).sub ((Ijoint t).const_mul m.c)

end Model
end

-- SDM.ZeroEstimate
section
open Set Filter Topology
namespace Model

lemma growth_one {u : ℝ → ℝ} {C : ℝ} (hc : ContinuousOn u (Ici 0))
    (hd : ∀ t : ℝ, 0 < t → ∃ d, HasDerivAt u d t ∧ d ≤ C * u t)
    {t : ℝ} (ht : 0 ≤ t) : Real.exp (-C*t)*u t ≤ u 0 := by
  let w := fun x => Real.exp (-C*x)*u x
  have hw : ContinuousOn w (Ici 0) :=
    (Real.continuous_exp.comp (continuous_const.mul continuous_id)).continuousOn.mul hc
  have h (s : ℝ) (hs : s ∈ interior (Ici (0:ℝ))) :
      DifferentiableAt ℝ w s ∧ deriv w s ≤ 0 := by
    rw [interior_Ici] at hs
    obtain ⟨d,hd',hdc⟩ := hd s hs
    have he : HasDerivAt w (Real.exp (-C*s)*(-C*1)*u s+Real.exp (-C*s)*d) s :=
      (((hasDerivAt_id' s).const_mul (-C)).exp).mul hd'
    refine ⟨he.differentiableAt,?_⟩
    rw [he.deriv]
    linarith only [mul_le_mul_of_nonneg_left hdc (Real.exp_pos (-C*s)).le]
  have hmono := antitoneOn_of_deriv_nonpos (convex_Ici _) hw
    (fun s hs => (h s hs).1.differentiableWithinAt) (fun s hs => (h s hs).2)
  have hn := hmono (mem_Ici.mpr le_rfl) ht ht
  simpa [w] using hn

lemma zero_comparison (m : Model) {G I g i : ℝ → ℝ} (h : m.Sol 0 G I)
    (k : m.Sol 0 g i) {t : ℝ} (ht : 0 ≤ t) :
    Real.exp (-(2+m.slope^2)*t)*((Real.log (G t)-Real.log (g t))^2+(m.a*(I t-i t))^2) ≤
      (Real.log (G 0)-Real.log (g 0))^2+(m.a*(I 0-i 0))^2 := by
  let o := m.osc (g := 1) one_pos
  let X := fun t => Real.log (G t) - Real.log (g t)
  let Y := fun t => m.a * (I t-i t)
  let V := fun t => X t ^ 2 + Y t ^ 2
  have hp (t : ℝ) (ht : 0 ≤ t) := m.solution_pos le_rfl h (show -(0:ℝ) ≤ t by simpa)
  have hq (t : ℝ) (ht : 0 ≤ t) := m.solution_pos le_rfl k (show -(0:ℝ) ≤ t by simpa)
  have hc : ContinuousOn V (Ici 0) := by
    have a := h.1
    have b := h.2.1
    have c := k.1
    have d := k.2.1
    rw [neg_zero] at a b c d
    have hx : ContinuousOn X (Ici 0) :=
      (a.log (fun t ht => (hp t ht).1.ne')).sub (c.log (fun t ht => (hq t ht).1.ne'))
    have hy : ContinuousOn Y (Ici 0) := continuousOn_const.mul (b.sub d)
    exact (hx.pow 2).add (hy.pow 2)
  have hd (t : ℝ) (ht : 0 < t) :
      ∃ d, HasDerivAt V d t ∧ d ≤ (2+o.L^2)*V t := by
    have hG := (hp t ht.le).1
    have hg' := (hq t ht.le).1
    let a := o.f (Real.log (G t)) - o.f (Real.log (g t))
    let b := o.p (Real.log (G t)) - o.p (Real.log (g t))
    have hxa : 0 ≤ X t * a := by
      rcases le_total (Real.log (G t)) (Real.log (g t)) with hle|hle
      · exact mul_nonneg_of_nonpos_of_nonpos (sub_nonpos.mpr hle)
          (sub_nonpos.mpr (o.mf.monotone hle))
      exact mul_nonneg (sub_nonneg.mpr hle) (sub_nonneg.mpr (o.mf.monotone hle))
    have hb : b^2 ≤ o.L^2 * X t ^ 2 := o.lip _ _
    have hx : HasDerivAt X (-a - Y t) t := by
      convert ((h.2.2.2.1 t ht).log hG.ne').sub ((k.2.2.2.1 t ht).log hg'.ne') using 1 <;>
        try rfl
      simp only [a,Y,o,osc,one_mul,Real.exp_log hG,Real.exp_log hg']
      field_simp [hG.ne',hg'.ne']
      ring
    have hy : HasDerivAt Y (b - m.c * Y t) t := by
      convert ((h.2.2.2.2 t ht).sub (k.2.2.2.2 t ht)).const_mul m.a using 1 <;> try rfl
      simp only [b,Y,o,osc,one_mul,Real.exp_log hG,Real.exp_log hg',sub_zero,secretion]
      ring
    refine ⟨_,(hx.pow 2).add (hy.pow 2),?_⟩
    norm_num [V]
    linarith only [hb,hxa,sq_nonneg (X t + Y t),sq_nonneg (Y t-b),sq_nonneg (X t),
      mul_nonneg m.hc.le (sq_nonneg (Y t)),mul_nonneg (sq_nonneg o.L) (sq_nonneg (Y t))]
  exact growth_one hc hd ht

lemma zero_unique (m : Model) {G I g i : ℝ → ℝ} (h : m.Sol 0 G I)
    (k : m.Sol 0 g i) (hg : G 0 = g 0) (hi : I 0 = i 0) :
    EqOn G g (Ici 0) ∧ EqOn I i (Ici 0) := by
  let X := fun t => Real.log (G t) - Real.log (g t)
  let Y := fun t => m.a * (I t-i t)
  let V := fun t => X t ^ 2 + Y t ^ 2
  have hp (t : ℝ) (ht : 0 ≤ t) := m.solution_pos le_rfl h (show -(0:ℝ) ≤ t by simpa)
  have hq (t : ℝ) (ht : 0 ≤ t) := m.solution_pos le_rfl k (show -(0:ℝ) ≤ t by simpa)
  have ht (t : ℝ) (ht' : 0 ≤ t) : V t ≤ 0 := by
    have he := m.zero_comparison h k ht'
    simp only [hg,hi,sub_self,mul_zero,zero_pow (by decide : 2 ≠ (0:ℕ)),zero_add] at he
    exact nonpos_of_mul_nonpos_right he (Real.exp_pos _)
  constructor
  · intro t h'
    have hz : X t = 0 := by nlinarith [show X t ^ 2 + Y t ^ 2 ≤ 0 from ht t h',sq_nonneg (Y t)]
    have he := congrArg Real.exp (sub_eq_zero.mp (show Real.log (G t) - Real.log (g t) = 0 from hz))
    rwa [Real.exp_log (hp t h').1,Real.exp_log (hq t h').1] at he
  intro t h'
  have hz : Y t = 0 := by nlinarith [show X t ^ 2 + Y t ^ 2 ≤ 0 from ht t h',sq_nonneg (X t)]
  exact sub_eq_zero.mp ((mul_eq_zero.mp hz).resolve_left m.ha.ne')

lemma finite_zero (m : Model) {E : ℝ × ℝ} (hE : m.Eqm E)
    (T ε : ℝ) (he : 0 < ε) :
    ∃ δ > 0, ∀ G I, m.Sol 0 G I → (∀ s ∈ Icc (-(0:ℝ)) 0,
      |G s-E.1| < δ ∧ |I s-E.2| < δ) →
      ∀ t ∈ Icc 0 T, |G t-E.1| < ε ∧ |I t-E.2| < ε := by
  let C := 2+m.slope^2
  have ha := m.ha
  obtain ⟨r,hr,hback⟩ := Metric.continuousAt_iff.mp
    (Real.continuous_exp.continuousAt (x := Real.log E.1)) ε he
  let d := min r (m.a*ε)
  have hd : 0 < d := lt_min hr (mul_pos ha he)
  let F := fun z : ℝ × ℝ => (Real.log z.1-Real.log E.1)^2 + (m.a*(z.2-E.2))^2
  have hf : ContinuousAt F E := by have h₁ := hE.1.ne'; unfold F;fun_prop
  obtain ⟨δ,hδ,hδ'⟩ := Metric.continuousAt_iff.mp hf
    (Real.exp (-C*T)*d^2) (by positivity)
  refine ⟨δ,hδ,?_⟩
  intro G I h hist t ht
  have h0 := hist 0 (by simp)
  have h1 := hδ' (x := (G 0,I 0)) (by simpa [Prod.dist_eq,Real.dist_eq] using h0)
  have hf0 : F E = 0 := by simp [F]
  rw [hf0,Real.dist_eq,sub_zero] at h1
  have hs : m.Sol 0 (fun _ => E.1) (fun _ => E.2) :=
    ⟨continuousOn_const,continuousOn_const,fun _ _ => ⟨hE.1,hE.2.1⟩,
      fun t _ => by rw [hE.2.2.1];exact hasDerivAt_const _ _,
      fun t _ => by rw [hE.2.2.2];exact hasDerivAt_const _ _⟩
  have cmp : Real.exp (-C*t)*F (G t,I t) ≤ F (G 0,I 0) := m.zero_comparison h hs ht.1
  have h2 : F (G t,I t) < d^2 := by
    apply lt_of_mul_lt_mul_left _ (Real.exp_pos (-C*T)).le
    have hl := Real.exp_le_exp.mpr
      (mul_le_mul_of_nonpos_left ht.2 (neg_nonpos.mpr (show 0 ≤ C by unfold C;positivity)))
    have hn : 0 ≤ F (G t,I t) := by unfold F;positivity
    exact (mul_le_mul_of_nonneg_right hl hn).trans_lt (cmp.trans_lt ((le_abs_self _).trans_lt h1))
  change (Real.log (G t)-Real.log E.1)^2 + (m.a*(I t-E.2))^2 < d^2 at h2
  have hx := abs_lt_of_sq_lt_sq' ((le_add_of_nonneg_right (sq_nonneg _)).trans_lt h2) hd.le
  have hy := abs_lt_of_sq_lt_sq' ((le_add_of_nonneg_left (sq_nonneg _)).trans_lt h2) hd.le
  have hp := (m.solution_pos le_rfl h (show -(0:ℝ) ≤ t by simpa using ht.1)).1
  have hb := hback (x := Real.log (G t)) (by rw [Real.dist_eq];exact (abs_lt.mpr hx).trans_le (min_le_left _ _))
  rw [Real.exp_log hp,Real.exp_log hE.1,Real.dist_eq] at hb
  rw [← abs_lt,abs_mul,abs_of_pos ha] at hy
  exact ⟨hb,(mul_lt_mul_iff_right₀ ha).mp (hy.trans_le (min_le_right _ _))⟩

end Model
end

-- SDM.Reduction
section
open Filter Set Topology
namespace Model

def TrivialOrbits (m : Model) (τ : ℝ) : Prop :=
  ∀ G I : ℝ → ℝ, m.Entire τ G I → m.Eqm (G 0,I 0)

theorem bounded_attraction (m : Model) {τ : ℝ} (hτ : 0 ≤ τ)
    (h : m.TrivialOrbits τ) {E : ℝ × ℝ} (hE : m.Eqm E)
    {C : ℝ} (hC : 0 < C) {ε : ℝ} (hε : 0 < ε) :
    ∃ N : ℕ, ∀ G I, m.Sol τ G I → G 0 ≤ C → I 0 ≤ C →
      ∀ t ≥ (N : ℝ), |G t-E.1| < ε ∧ |I t-E.2| < ε := by
  by_contra H
  have bad (n : ℕ) :
      ∃ G I, m.Sol τ G I ∧ G 0 ≤ C ∧ I 0 ≤ C ∧
        ∃ t ≥ (n : ℝ), ¬ (|G t-E.1| < ε ∧ |I t-E.2| < ε) := by
    by_contra! ha
    exact H ⟨n,ha⟩
  choose G I hs hG hI S hS he using bad
  obtain ⟨B,hB,hb⟩ := m.uniform_bounds hτ hC
  have ht : Tendsto S atTop atTop := tendsto_atTop_mono hS tendsto_natCast_atTop_atTop
  obtain ⟨l,hl,g,i,hfull,hg,hi⟩ := m.translate_limit G I hs hB
    (fun n => hb _ _ (hs n) (hG n) (hI n)) ht
  have eq := m.equilibrium.unique (h g i hfull) hE
  change (g 0,i 0) = E at eq
  have heqG : g 0 = E.1 := congrArg Prod.fst eq
  have heqI : i 0 = E.2 := congrArg Prod.snd eq
  rw [heqG] at hg
  rw [heqI] at hi
  obtain ⟨n,hx,hy⟩ := ((Metric.tendsto_nhds.mp hg ε hε).and
    (Metric.tendsto_nhds.mp hi ε hε)).exists
  apply he n
  exact ⟨by simpa only [Real.dist_eq] using hx, by simpa only [Real.dist_eq] using hy⟩

lemma finite_time (m : Model) {τ : ℝ} (hτ : 0 ≤ τ) {E : ℝ × ℝ} (hE : m.Eqm E)
    (N : ℕ) {ε : ℝ} (hε : 0 < ε) :
    ∃ δ > 0, ∀ G I, m.Sol τ G I →
      (∀ t ∈ Icc (-τ) 0, |G t-E.1| < δ ∧ |I t-E.2| < δ) →
      ∀ t ∈ Icc 0 (N:ℝ), |G t-E.1| < ε ∧ |I t-E.2| < ε := by
  rcases hτ.eq_or_lt with rfl|hτ
  · exact m.finite_zero hE _ _ hε
  obtain ⟨n,hn⟩ := exists_nat_gt (N/τ)
  obtain ⟨δ,hδ,hf⟩ := m.finite_stability hτ.le hE n ε hε
  refine ⟨δ,hδ,?_⟩
  intro G I hs hist t ht
  exact hf _ _ hs hist t ⟨(neg_nonpos.mpr hτ.le).trans ht.1,ht.2.trans ((div_lt_iff₀ hτ).mp hn).le⟩

theorem gas_of_trivial_orbits (m : Model) {τ : ℝ} (hτ : 0 ≤ τ)
    (h : m.TrivialOrbits τ) : m.GAS τ := by
  refine ⟨m.equilibrium,?_⟩
  intro E hE
  constructor
  · intro ε hε
    have hc := add_pos (add_pos hE.1 hE.2.1) one_pos
    obtain ⟨N,hN⟩ := m.bounded_attraction hτ h hE hc hε
    obtain ⟨δ,hδ,hf⟩ := m.finite_time hτ hE N hε
    refine ⟨min δ 1,lt_min hδ one_pos,?_⟩
    intro G I hs hist t ht
    rcases le_total t (N:ℝ) with hlow|hhigh
    · exact hf _ _ hs (fun s h' => ⟨(lt_min_iff.mp (hist s h').1).1,
        (lt_min_iff.mp (hist s h').2).1⟩) t ⟨ht,hlow⟩
    obtain ⟨hG,hI⟩ := hist 0 ⟨neg_nonpos.mpr hτ,le_rfl⟩
    apply hN _ _ hs _ _ t hhigh
    · linarith only [(abs_lt.mp (lt_min_iff.mp hG).2).2,hE.2.1]
    · linarith only [(abs_lt.mp (lt_min_iff.mp hI).2).2,hE.1]
  · intro G I hs
    have hp := hs.2.2.1 0 ⟨neg_nonpos.mpr hτ,le_rfl⟩
    have H (ε : ℝ) (he : 0 < ε) :
        ∃ b, ∀ t ≥ b, |G t-E.1| < ε ∧ |I t-E.2| < ε := by
      obtain ⟨N,hN⟩ := m.bounded_attraction hτ h hE (add_pos hp.1 hp.2) he
      exact ⟨N,hN _ _ hs (le_add_of_nonneg_right hp.2.le) (le_add_of_nonneg_left hp.1.le)⟩
    constructor
    · apply Metric.tendsto_atTop.mpr
      intro ε he
      obtain ⟨b,hb⟩ := H ε he
      exact ⟨b,fun t ht => by rw [Real.dist_eq]; exact (hb t ht).1⟩
    · apply Metric.tendsto_atTop.mpr
      intro ε he
      obtain ⟨b,hb⟩ := H ε he
      exact ⟨b,fun t ht => by rw [Real.dist_eq]; exact (hb t ht).2⟩

end Model
end

-- SDM.Range
section
open Set Filter Topology
namespace Model

lemma ceiling_on_line {u : ℝ → ℝ} {k b D : ℝ} (hk : 0 < k) (hb : ∀ t, u t ≤ b)
    (hd : ∀ t, ∃ d, HasDerivAt u d t ∧ d ≤ k * (D - u t)) (t : ℝ) : u t ≤ D := by
  let w := fun x => Real.exp (k*x) * (u x - D)
  have Hw (x : ℝ) : ∃ z, HasDerivAt w z x ∧ z ≤ 0 := by
    obtain ⟨d,hx,hu⟩ := hd x
    have H := (((hasDerivAt_id' x).const_mul k).exp).mul (hx.sub_const D)
    refine ⟨_,H,?_⟩
    linarith only [mul_le_mul_of_nonneg_left hu (Real.exp_pos (k*x)).le]
  have hm : Antitone w := by
    apply antitone_of_deriv_nonpos
    · intro x
      obtain ⟨_,h,_⟩ := Hw x
      exact h.differentiableAt
    intro x
    obtain ⟨z,h,hz⟩ := Hw x
    rwa [h.deriv]
  have H : Tendsto (fun s : ℝ => Real.exp (k*s) * (b-D)) atBot (𝓝 (0:ℝ)) := by
    have ht : Tendsto (fun s : ℝ => k*s) atBot atBot :=
      Tendsto.const_mul_atBot hk tendsto_id
    simpa only [Function.comp_def,zero_mul] using (Real.tendsto_exp_atBot.comp ht).mul_const (b-D)
  have hw : w t ≤ 0 := by
    apply ge_of_tendsto H
    filter_upwards [eventually_le_atBot t] with s hs
    exact (hm hs).trans (mul_le_mul_of_nonneg_left (sub_le_sub (hb s) le_rfl)
      (Real.exp_pos _).le)
  exact sub_nonpos.mp (nonpos_of_mul_nonpos_right hw (Real.exp_pos _))

lemma floor_on_line {u : ℝ → ℝ} {k b D : ℝ} (hk : 0 < k) (hb : ∀ t, b ≤ u t)
    (hd : ∀ t, ∃ d, HasDerivAt u d t ∧ k * (D - u t) ≤ d) (t : ℝ) : D ≤ u t := by
  apply le_of_neg_le_neg
  apply ceiling_on_line (u := fun x => -u x) hk (fun s => neg_le_neg (hb s)) _ t
  intro x
  obtain ⟨d,hx,h⟩ := hd x
  exact ⟨-d,hx.neg,by linarith⟩

def J (m : Model) (x : ℝ) := m.secretion x / m.c
def drain (m : Model) (x : ℝ) := m.e + m.a * m.J x
def H (m : Model) (x : ℝ) := m.b / m.drain x

lemma drain_pos (m : Model) (x : ℝ) : 0 < m.drain x :=
  add_pos_of_pos_of_nonneg m.he (mul_nonneg m.ha.le (div_nonneg (m.secretion_nn _) m.hc.le))
lemma Hpos (m : Model) (x : ℝ) : 0 < m.H x := div_pos m.hb (m.drain_pos x)

lemma Hmax (m : Model) (x : ℝ) : m.H x ≤ m.b / m.e :=
  div_le_div_of_nonneg_left m.hb.le m.he
    (le_add_of_nonneg_right (mul_nonneg m.ha.le (div_nonneg (m.secretion_nn x) m.hc.le)))

lemma Hanti (m : Model) : Antitone m.H := by
  intro x y h
  exact div_le_div_of_nonneg_left m.hb.le (m.drain_pos x) (add_le_add le_rfl
    (mul_le_mul_of_nonneg_left (div_le_div_of_nonneg_right (m.secretion_mono h) m.hc.le) m.ha.le))

theorem range_map (m : Model) {τ l u : ℝ} {G I : ℝ → ℝ} (h : m.Entire τ G I)
    (hg : ∀ t, l ≤ G t ∧ G t ≤ u) :
    (∀ t, m.J l ≤ I t ∧ I t ≤ m.J u) ∧ (∀ t, m.H u ≤ G t ∧ G t ≤ m.H l) := by
  obtain ⟨B,_,hb⟩ := h.1
  have hI (t : ℝ) : m.J l ≤ I t ∧ I t ≤ m.J u := by
    have hc (z : ℝ) : m.c * m.J z = m.secretion z := mul_div_cancel₀ _ m.hc.ne'
    constructor
    · apply floor_on_line m.hc (fun x => (hb x).2.1) _ t
      intro x
      refine ⟨_,h.2.2 x,?_⟩
      rw [mul_sub,hc]
      exact sub_le_sub (m.secretion_mono (hg (x-τ)).1) le_rfl
    apply ceiling_on_line m.hc (fun x => (hb x).2.2) _ t
    intro x
    refine ⟨_,h.2.2 x,?_⟩
    rw [mul_sub,hc]
    exact sub_le_sub (m.secretion_mono (hg (x-τ)).2) le_rfl
  have hc (z : ℝ) : m.drain z * m.H z = m.b := mul_div_cancel₀ _ (m.drain_pos z).ne'
  refine ⟨hI,fun t => ⟨?_,?_⟩⟩
  · apply floor_on_line (m.drain_pos u) (fun x => (hb x).1.1) _ t
    intro x
    refine ⟨_,h.2.1 x,?_⟩
    rw [mul_sub,hc]
    unfold drain
    linarith only [mul_le_mul_of_nonneg_left (hI x).2
      (mul_nonneg m.ha.le (hb x).1.1)]
  apply ceiling_on_line (m.drain_pos l) (fun x => (hb x).1.2) _ t
  intro x
  refine ⟨_,h.2.1 x,?_⟩
  rw [mul_sub,hc]
  unfold drain
  linarith only [mul_le_mul_of_nonneg_left (hI x).1 (mul_nonneg m.ha.le (hb x).1.1)]

end Model
end

-- SDM.SmallGain
section
open Set Filter Topology
namespace Model

lemma gain_vs_secretion (m : Model) {z : ℝ} (hz : 0 < z) :
    m.gain z ≤ m.γ * m.a * m.secretion z := by
  have hα := Real.rpow_pos_of_pos m.hα m.γ
  have ht := Real.rpow_pos_of_pos hz m.γ
  have hd := add_pos hα ht
  unfold gain secretion hill
  rw [max_eq_left hz.le]
  field_simp [hd.ne', hd]
  linarith only [mul_pos (mul_pos (mul_pos m.ha m.hd) m.hγ) ht]

lemma drain_deriv (m : Model) (t : ℝ) :
    HasDerivAt (fun x => m.drain (Real.exp x)) (m.gain (Real.exp t) / m.c) t := by
  have h := m.response_deriv (g := 1) one_pos t
  simp only [one_mul] at h
  have h' := ((h.add_const (m.a*m.secretion 1)).div_const m.c).const_add m.e
  have he : (fun x => m.drain (Real.exp x)) =
      fun x => m.e + (m.a * (m.secretion (Real.exp x) - m.secretion 1) +
        m.a*m.secretion 1) / m.c := by
    funext x
    unfold drain J
    ring
  rw [he]
  exact h'

lemma ratio_decreases (m : Model) {U : ℝ} (hγ : 1 ≤ m.γ)
    (hc : (m.γ-1)*m.a*m.secretion U < m.c*m.e)
    {l u : ℝ} (hl : 0 < l) (hlu : l < u) (hu : u ≤ U) :
    m.drain u / u < m.drain l / l := by
  let f := fun x => m.drain (Real.exp x) / Real.exp x
  have hd (x : ℝ) :
      HasDerivAt f ((m.gain (Real.exp x)/m.c*Real.exp x -
        m.drain (Real.exp x)*Real.exp x)/(Real.exp x)^2) x :=
    (m.drain_deriv x).div (Real.hasDerivAt_exp x) (Real.exp_pos x).ne'
  have hf : Continuous f := continuous_iff_continuousAt.mpr fun x => (hd x).continuousAt
  have hlog := Real.log_lt_log hl hlu
  have hu0 := hl.trans hlu
  have H : StrictAntiOn f (Icc (Real.log l) (Real.log u)) := by
    apply strictAntiOn_of_deriv_neg (convex_Icc _ _) hf.continuousOn
    intro x hx
    have hxu := (interior_subset hx).2
    have hz : Real.exp x ≤ U := by
      have hh := Real.exp_le_exp.mpr hxu
      rw [Real.exp_log hu0] at hh
      exact hh.trans hu
    have hs := mul_le_mul_of_nonneg_left (m.secretion_mono hz)
      (mul_nonneg (sub_nonneg.mpr hγ) m.ha.le)
    have hsmall : m.gain (Real.exp x)/m.c < m.drain (Real.exp x) := by
      rw [div_lt_iff₀ m.hc,drain,J,add_mul,mul_assoc,div_mul_cancel₀ _ m.hc.ne']
      linarith only [hs,hc,m.gain_vs_secretion (Real.exp_pos x)]
    rw [(hd x).deriv]
    exact div_neg_of_neg_of_pos (sub_neg.mpr
      (mul_lt_mul_of_pos_right hsmall (Real.exp_pos x))) (sq_pos_of_pos (Real.exp_pos x))
  simpa only [f,Real.exp_log hu0,Real.exp_log hl] using
    H (left_mem_Icc.mpr hlog.le) (right_mem_Icc.mpr hlog.le) hlog

theorem all_delays (m : Model) {U : ℝ} (hγ : 1 ≤ m.γ)
    (hU : m.b/m.e ≤ U ∨ m.H (m.H (m.b/m.e)) ≤ U)
    (hc : (m.γ-1)*m.a*m.secretion U < m.c*m.e)
    {τ : ℝ} (hτ : 0 ≤ τ) : m.GAS τ := by
  apply m.gas_of_trivial_orbits hτ
  intro G I h
  obtain ⟨B,_,hb⟩ := h.1
  let l := sInf (range G)
  let u := sSup (range G)
  have hlo : BddBelow (range G) := ⟨0,by rintro _ ⟨t,rfl⟩; exact (hb t).1.1⟩
  have hhi : BddAbove (range G) := ⟨B,by rintro _ ⟨t,rfl⟩; exact (hb t).1.2⟩
  have hgu (t : ℝ) : l ≤ G t ∧ G t ≤ u :=
    ⟨csInf_le hlo (mem_range_self t), le_csSup hhi (mem_range_self t)⟩
  obtain ⟨hI,hG⟩ := m.range_map h hgu
  have H₁ : m.H u ≤ l := le_csInf (range_nonempty G) (by
    rintro _ ⟨t,rfl⟩
    exact (hG t).1)
  have H₂ : u ≤ m.H l := csSup_le (range_nonempty G) (by
    rintro _ ⟨t,rfl⟩
    exact (hG t).2)
  have hl := (m.Hpos u).trans_le H₁
  have hu := H₂.trans (m.Hmax l)
  have hcap : u ≤ U := hU.elim hu.trans
    (fun h' => H₂.trans ((m.Hanti ((m.Hanti hu).trans H₁)).trans h'))
  have heq : l = u := by
    apply le_antisymm ((hgu 0).1.trans (hgu 0).2)
    by_contra! hlt
    have hr := (div_lt_div_iff₀ (hl.trans hlt) hl).mp
      (m.ratio_decreases hγ hc hl hlt hcap)
    linarith only [hr,(div_le_iff₀ (m.drain_pos u)).mp H₁,
      (le_div_iff₀ (m.drain_pos l)).mp H₂]
  have gconst : G = fun _ => l := funext fun t =>
    le_antisymm ((hgu t).2.trans_eq heq.symm) (hgu t).1
  have iconst : I = fun _ => m.J l := funext fun t =>
    le_antisymm ((hI t).2.trans_eq (congrArg m.J heq.symm)) (hI t).1
  obtain ⟨hg,hi⟩ := m.entire_pos h 0
  have hdG : HasDerivAt G 0 0 := gconst.symm ▸ hasDerivAt_const (0:ℝ) l
  have hdI : HasDerivAt I 0 0 := iconst.symm ▸ hasDerivAt_const (0:ℝ) (m.J l)
  have hzero := (h.2.2 0).unique hdI
  rw [show G (0-τ) = G 0 by rw [gconst]] at hzero
  exact ⟨hg,hi,(h.2.1 0).unique hdG,hzero⟩

end Model
end

-- SDM.Transfer
section
def subject6 : Model :=
  ⟨377371/10000000000,108413/50000,9/80,358389/10000,110751/5000000,
    60253/500,411393/100000,by norm_num,by norm_num,by norm_num,by norm_num,
    by norm_num,by norm_num,by norm_num⟩

def subject8 : Model :=
  ⟨177923/5000000000,550617/1000000,1/20,114347/10000,249999/50000000,
    126001/1000,225483/100000,by norm_num,by norm_num,by norm_num,by norm_num,
    by norm_num,by norm_num,by norm_num⟩

def subject13 : Model :=
  ⟨117609/1000000000,107771/125000,9/100,225199/1000,87969/10000000,
    73433/200,29/10,by norm_num,by norm_num,by norm_num,by norm_num,
    by norm_num,by norm_num,by norm_num⟩

lemma Model.ratio_secretion (m : Model) {x : ℝ} (hx : 0 < x) :
    m.secretion x = m.d * ((x/m.α)^m.γ / (1+(x/m.α)^m.γ)) := by
  unfold secretion hill
  rw [max_eq_left hx.le,Real.div_rpow hx.le m.hα.le]
  have h := Real.rpow_pos_of_pos m.hα m.γ
  have h' := Real.rpow_pos_of_pos hx m.γ
  field_simp

lemma Model.secretion_upper (m : Model) {x t : ℝ} (hx : 0 < x)
    (ht : (x/m.α)^m.γ ≤ t) :
    m.secretion x ≤ m.d * (t/(1+t)) := by
  rw [m.ratio_secretion hx]
  apply mul_le_mul_of_nonneg_left _ m.hd.le
  have hn := Real.rpow_pos_of_pos (div_pos hx m.hα) m.γ
  rw [div_le_div_iff₀ (by linarith) (by linarith)]
  linarith

lemma Model.secretion_lower (m : Model) {x t : ℝ} (hx : 0 < x) (ht0 : 0 < t)
    (ht : t ≤ (x/m.α)^m.γ) :
    m.d * (t/(1+t)) ≤ m.secretion x := by
  rw [m.ratio_secretion hx]
  apply mul_le_mul_of_nonneg_left _ m.hd.le
  rw [div_le_div_iff₀ (by linarith) (by linarith)]
  linarith

theorem transfer6 {τ : ℝ} (hτ : 0 ≤ τ) : subject6.GAS τ := by
  have h : ((98:ℝ)/subject6.α)^subject6.γ ≤ 1 :=
    Real.rpow_le_one (by norm_num [subject6]) (by norm_num [subject6]) subject6.hγ.le
  have hx := subject6.secretion_upper (by norm_num) h
  apply subject6.all_delays (U := 98) (by norm_num [subject6])
    (Or.inl (by norm_num [subject6])) _ hτ
  dsimp only [subject6] at hx ⊢
  linarith only [hx]

theorem transfer8 {τ : ℝ} (hτ : 0 ≤ τ) : subject8.GAS τ := by
  have h : ((111:ℝ)/subject8.α)^subject8.γ ≤ 78/100 := by
    refine (Real.rpow_le_rpow_of_exponent_ge (by norm_num [subject8])
      (by norm_num [subject8]) (show (2:ℝ) ≤ subject8.γ by norm_num [subject8])).trans ?_
    norm_num [subject8]
  have hx := subject8.secretion_upper (by norm_num) h
  apply subject8.all_delays (U := 111) (by norm_num [subject8])
    (Or.inl (by norm_num [subject8])) _ hτ
  dsimp only [subject8] at hx ⊢
  linarith only [hx]

lemma power13 {x : ℝ} (hx : 0 < x) :
    ((x/subject13.α)^subject13.γ)^10 = (x/subject13.α)^29 := by
  rw [← Real.rpow_mul_natCast (div_pos hx subject13.hα).le]
  rw [show subject13.γ * ((10 : ℕ):ℝ) = ((29 : ℕ):ℝ) by norm_num [subject13],
    Real.rpow_natCast]

lemma bound13 : subject13.H (subject13.H (subject13.b/subject13.e)) ≤ 86 := by
  have h₁ : ((99:ℝ)/subject13.α)^subject13.γ ≤ 225/10000 := by
    rw [← pow_le_pow_iff_left₀ (Real.rpow_nonneg (by norm_num [subject13]) _)
      (by norm_num) (show 10 ≠ (0:ℕ) by norm_num),power13 (by norm_num)]
    norm_num [subject13]
  have h₂ : 425/100000 ≤ ((56:ℝ)/subject13.α)^subject13.γ := by
    rw [← pow_le_pow_iff_left₀ (by norm_num)
      (Real.rpow_nonneg (by norm_num [subject13]) _) (show 10 ≠ (0:ℕ) by norm_num),
      power13 (by norm_num)]
    norm_num [subject13]
  have h₃ : 56 ≤ subject13.H 99 := by
    have h := subject13.secretion_upper (by norm_num) h₁
    rw [Model.H,le_div_iff₀ (subject13.drain_pos _)]
    dsimp only [Model.drain,Model.J,subject13] at h ⊢
    linarith only [h]
  have h₄ : subject13.H 56 ≤ 86 := by
    have h := subject13.secretion_lower (by norm_num) (by norm_num) h₂
    rw [Model.H,div_le_iff₀ (subject13.drain_pos _)]
    dsimp only [Model.drain,Model.J,subject13] at h ⊢
    linarith only [h]
  have h₅ : subject13.b/subject13.e ≤ 99 := by norm_num [subject13]
  exact (subject13.Hanti (h₃.trans (subject13.Hanti h₅))).trans h₄

theorem transfer13 {τ : ℝ} (hτ : 0 ≤ τ) : subject13.GAS τ := by
  have h : ((86:ℝ)/subject13.α)^subject13.γ ≤ 15/1000 := by
    rw [← pow_le_pow_iff_left₀ (Real.rpow_nonneg (by norm_num [subject13]) _)
      (by norm_num) (show 10 ≠ (0:ℕ) by norm_num),power13 (by norm_num)]
    norm_num [subject13]
  have hx := subject13.secretion_upper (by norm_num) h
  apply subject13.all_delays (by norm_num [subject13]) (Or.inr bound13) _ hτ
  dsimp only [subject13] at hx ⊢
  linarith only [hx]

theorem transfer_all {τ : ℝ} (ht : 0 < τ) :
    subject6.CompleteGAS τ ∧ subject8.CompleteGAS τ ∧ subject13.CompleteGAS τ :=
  ⟨subject6.complete_of_gas ht (transfer6 ht.le),
    subject8.complete_of_gas ht (transfer8 ht.le),
    subject13.complete_of_gas ht (transfer13 ht.le)⟩
end

-- SDM.Normalize
section
open Set Filter Topology
open scoped ContDiff
open Spectral

lemma Model.secretion_smooth (m : Model) {n : WithTop ℕ∞} {f : ℝ → ℝ}
    (hf : ContDiff ℝ n f) (hp : ∀ x, 0 < f x) :
    ContDiff ℝ n (fun x => m.secretion (f x)) := by
  have hr : ContDiff ℝ n (fun x => f x ^ m.γ) := by
    simp_rw [Real.rpow_def_of_pos (hp _)]
    exact ((hf.log (fun x => (hp x).ne')).mul contDiff_const).exp
  have hh : (fun x => m.secretion (f x)) =
      fun x => m.d * (f x ^ m.γ / (m.α ^ m.γ + f x ^ m.γ)) := by
    funext x
    simp only [Model.secretion,hill,max_eq_left (hp x).le]
  rw [hh]
  exact contDiff_const.mul (hr.div (contDiff_const.add hr)
    (fun x => (add_pos (Real.rpow_pos_of_pos m.hα m.γ) (Real.rpow_pos_of_pos (hp x) m.γ)).ne'))

lemma Model.entire_smooth (m : Model) {τ : ℝ} {G I : ℝ → ℝ} (h : m.Entire τ G I) :
    ContDiff ℝ ∞ G ∧ ContDiff ℝ ∞ I := by
  have hdG : Differentiable ℝ G := fun t => (h.2.1 t).differentiableAt
  have hdI : Differentiable ℝ I := fun t => (h.2.2 t).differentiableAt
  have hn (n : ℕ) : ContDiff ℝ n G ∧ ContDiff ℝ n I := by
    induction n with
    | zero =>
      simp only [Nat.cast_zero,contDiff_zero]
      exact ⟨hdG.continuous,hdI.continuous⟩
    | succ n ih =>
      rw [Nat.cast_succ,contDiff_succ_iff_deriv,contDiff_succ_iff_deriv]
      refine ⟨⟨hdG,by simp,?_⟩,⟨hdI,by simp,?_⟩⟩
      · have he : deriv G = fun t => m.b - m.e * G t - m.a * G t * I t :=
          funext fun t => (h.2.1 t).deriv
        rw [he]
        exact (contDiff_const.sub (contDiff_const.mul ih.1)).sub
          ((contDiff_const.mul ih.1).mul ih.2)
      · have he : deriv I = fun t => m.secretion (G (t-τ)) - m.c * I t :=
          funext fun t => (h.2.2 t).deriv
        rw [he]
        exact (m.secretion_smooth (ih.1.comp (contDiff_id.sub contDiff_const))
          (fun t => (m.entire_pos h (t-τ)).1)).sub (contDiff_const.mul ih.2)
  exact ⟨contDiff_infty.mpr (fun n => (hn n).1),contDiff_infty.mpr (fun n => (hn n).2)⟩

structure Scale (m : Model) where
  E : ℝ × ℝ
  eqm : m.Eqm E
  w : ℝ
  hw : 0 < w

namespace Scale

def A {m : Model} (s : Scale m) := m.b / s.E.1
def ρ {m : Model} (s : Scale m) := (s.E.1/m.α)^m.γ
def K {m : Model} (s : Scale m) := (1-m.e/s.A)*m.γ/(1+s.ρ)
def speed {m : Model} (s : Scale m) := s.w * s.A

lemma posA {m : Model} (s : Scale m) : 0 < s.A := div_pos m.hb s.eqm.1
lemma posρ {m : Model} (s : Scale m) : 0 < s.ρ :=
  Real.rpow_pos_of_pos (div_pos s.eqm.1 m.hα) _
lemma posSpeed {m : Model} (s : Scale m) : 0 < s.speed := mul_pos s.hw s.posA

lemma rest {m : Model} (s : Scale m) : s.A = m.e + m.a*s.E.2 := by
  have h := m.vel_eq s.eqm
  unfold Model.vel at h
  unfold A
  linarith

lemma posK {m : Model} (s : Scale m) : 0 < s.K := by
  have h : m.e < s.A := by
    rw [s.rest]
    exact lt_add_of_pos_right _ (mul_pos m.ha s.eqm.2.1)
  exact div_pos (mul_pos (sub_pos.mpr ((div_lt_one s.posA).mpr h)) m.hγ)
    (add_pos one_pos s.posρ)

def feedback {m : Model} (s : Scale m) (x : ℝ) :=
  (1+s.ρ)*(Real.exp (m.γ*x)-1)/(m.γ*(1+s.ρ*Real.exp (m.γ*x)))

def loop {m : Model} (s : Scale m) {τ : ℝ} (ht : 0 ≤ τ) : Loop where
  w := s.w
  W := s.speed / m.c
  K := s.K
  θ := s.speed * τ
  b₂ := m.γ*(1-s.ρ)/(2*(1+s.ρ))
  f x := 1-Real.exp (-x)
  h := s.feedback
  hw := s.hw
  hW := div_pos s.posSpeed m.hc
  hK := s.posK
  hθ := mul_nonneg s.posSpeed.le ht
  cf := contDiff_const.sub contDiff_id.neg.exp
  ch := by
    unfold feedback
    have he : ContDiff ℝ ∞ (fun x => Real.exp (m.γ*x)) := (contDiff_const.mul contDiff_id).exp
    exact (contDiff_const.mul (he.sub contDiff_const)).div
      (contDiff_const.mul (contDiff_const.add (contDiff_const.mul he)))
      (fun x => (mul_pos m.hγ (add_pos one_pos (mul_pos s.posρ (Real.exp_pos _)))).ne')
  f0 := by simp
  h0 := by simp [feedback]

lemma response {m : Model} (s : Scale m) (x : ℝ) :
    m.a * (m.secretion (s.E.1*Real.exp x) - m.c*s.E.2) =
    s.A*s.K*m.c*s.feedback x := by
  have hE : m.secretion s.E.1 = m.c*s.E.2 := sub_eq_zero.mp s.eqm.2.2.2
  have h0 : m.d * (s.ρ / (1+s.ρ)) = m.c*s.E.2 :=
    (m.ratio_secretion s.eqm.1).symm.trans hE
  have hp : ((s.E.1*Real.exp x)/m.α)^m.γ = s.ρ * Real.exp (m.γ*x) := by
    rw [mul_div_right_comm,Real.mul_rpow (div_pos s.eqm.1 m.hα).le (Real.exp_pos _).le,
      Real.rpow_def_of_pos (Real.exp_pos _),Real.log_exp,mul_comm x m.γ]
    rfl
  have hρ := s.posρ
  have ha := s.posA
  have hγ := m.hγ
  have hz := Real.exp_pos (m.γ*x)
  have e1 : m.d*s.ρ = m.c*s.E.2*(1+s.ρ) := by
    rw [← mul_div_assoc] at h0
    exact (div_eq_iff (by positivity : 1+s.ρ ≠ 0)).mp h0
  rw [m.ratio_secretion (mul_pos s.eqm.1 (Real.exp_pos x)),hp]
  unfold feedback K
  field_simp
  have e2 := s.rest
  linear_combination m.a * Real.exp (m.γ*x) * e1 - m.c * (Real.exp (m.γ*x)-1) * e2

end Scale
end

-- SDM.Physical
section
open Set Filter Topology
open scoped ContDiff
namespace Scale
open Spectral

def logG {m : Model} (s : Scale m) (G : ℝ → ℝ) (t : ℝ) :=
  Real.log (G (t/s.speed)) - Real.log s.E.1

def insulin {m : Model} (s : Scale m) (τ : ℝ) (I : ℝ → ℝ) (t : ℝ) :=
  m.a * (I (t/s.speed+τ)-s.E.2) / (s.A*s.K)

lemma logG_exp {m : Model} (s : Scale m) {τ : ℝ} {G I : ℝ → ℝ}
    (h : m.Entire τ G I) (t : ℝ) :
    Real.exp (s.logG G t) = G (t/s.speed)/s.E.1 := by
  rw [logG,Real.exp_sub,Real.exp_log (m.entire_pos h _).1,Real.exp_log s.eqm.1]

lemma z_response {m : Model} (s : Scale m) {z : ℝ} (hz : 0 < z) :
    s.K*s.feedback (Real.log z) =
      m.a*(m.J (s.E.1*z)-s.E.2) / s.A := by
  have he := s.response (Real.log z)
  rw [Real.exp_log hz] at he
  unfold Model.J
  field_simp [s.posA.ne',m.hc.ne']
  linarith only [he]

lemma logG_eq {m : Model} (s : Scale m) {τ : ℝ} (hτ : 0 ≤ τ)
    {G I : ℝ → ℝ} (h : m.Entire τ G I) (t : ℝ) :
    s.w * deriv (s.logG G) t =
      -(s.loop hτ).f (s.logG G t) - s.K * s.insulin τ I (t-s.speed*τ) := by
  have hg := (m.entire_pos h (t/s.speed)).1
  have hd := ((((h.2.1 (t/s.speed)).comp t ((hasDerivAt_id' t).div_const s.speed)).log
    hg.ne').sub_const (Real.log s.E.1)).deriv
  have he : (t-s.speed*τ)/s.speed+τ=t/s.speed := by
    field_simp [s.posSpeed.ne']
    ring
  have hexp : Real.exp (-s.logG G t) = s.E.1/G (t/s.speed) := by
    rw [Real.exp_neg,s.logG_exp h,inv_div]
  have ha : s.A * s.E.1 = m.b := div_mul_cancel₀ _ s.eqm.1.ne'
  have hr := s.rest
  change s.w * deriv (fun y => Real.log ((G ∘ fun x => x/s.speed) y) - Real.log s.E.1) t =
    -(1-Real.exp (-s.logG G t))-s.K*s.insulin τ I (t-s.speed*τ)
  rw [hd,hexp,insulin,he]
  simp only [Function.comp_apply]
  unfold speed at hg ⊢
  field_simp [s.hw.ne',s.posA.ne',s.posK.ne',hg.ne']
  linarith only [ha,congrArg (fun r => r * G (t/(s.w*s.A))) hr]

lemma insulin_eq {m : Model} (s : Scale m) {τ : ℝ} {G I : ℝ → ℝ}
    (h : m.Entire τ G I) (t : ℝ) :
    s.speed/m.c * deriv (s.insulin τ I) t =
      s.feedback (s.logG G t) - s.insulin τ I t := by
  have hd := ((((h.2.2 (t/s.speed+τ)).comp t
    (((hasDerivAt_id' t).div_const s.speed).add_const τ)).sub_const
      s.E.2).const_mul m.a).div_const (s.A*s.K)
  have he : s.E.1*Real.exp (s.logG G t) = G (t/s.speed) := by
    rw [s.logG_exp h,mul_div_cancel₀ _ s.eqm.1.ne']
  have h0 := s.response (s.logG G t)
  rw [he] at h0
  have de : deriv (s.insulin τ I) t = _ := hd.deriv
  rw [de,add_sub_cancel_right,insulin]
  field_simp [s.posSpeed.ne',s.posA.ne',s.posK.ne',m.hc.ne']
  linarith only [h0]

def curve {m : Model} (s : Scale m) {τ : ℝ} (hτ : 0 ≤ τ)
    {G I : ℝ → ℝ} (h : m.Entire τ G I) : Curve (s.loop hτ) where
  x := s.logG G
  j := s.insulin τ I
  sx := (((m.entire_smooth h).1.comp (contDiff_id.div_const s.speed)).log
    (fun t => (m.entire_pos h _).1.ne')).sub contDiff_const
  sj := (contDiff_const.mul (((m.entire_smooth h).2.comp
    ((contDiff_id.div_const s.speed).add contDiff_const)).sub contDiff_const)).div_const _
  bounded := by
    obtain ⟨B,hB,hb⟩ := h.1
    have hb' := (m.range_map (l := 0) (u := B) h (fun t => (hb t).1)).2
    have hl := m.Hpos B
    have hlog : ContinuousOn (fun z => Real.log z - Real.log s.E.1) (Icc (m.H B) B) :=
      (continuousOn_id.log (fun _ hz => (hl.trans_le hz.1).ne')).sub continuousOn_const
    have hi : Continuous (fun y => m.a * (y-s.E.2)/(s.A*s.K)) :=
      (continuous_const.mul (continuous_id.sub continuous_const)).div_const _
    obtain ⟨C,hC⟩ := isCompact_Icc.exists_bound_of_continuousOn hlog
    obtain ⟨D,hD⟩ := (isCompact_Icc (a := (0:ℝ)) (b := B)).exists_bound_of_continuousOn
      hi.continuousOn
    refine ⟨max C (max D 1),one_pos.trans_le ((le_max_right _ _).trans (le_max_right _ _)),?_⟩
    intro t
    have h1 := hC (G (t/s.speed)) ⟨(hb' _).1,(hb _).1.2⟩
    have h2 := hD (I (t/s.speed+τ)) (hb _).2
    rw [Real.norm_eq_abs] at h1 h2
    exact ⟨h1.trans (le_max_left _ _),h2.trans ((le_max_left _ _).trans (le_max_right _ _))⟩
  eqx := s.logG_eq hτ h
  eqj := s.insulin_eq h

lemma basal_of_zero {m : Model} (s : Scale m) {τ : ℝ} (ht : 0 ≤ τ)
    {G I : ℝ → ℝ} (h : m.Entire τ G I)
    (hz : ∀ t, (s.curve ht h).x t = 0) : m.Eqm (G 0,I 0) := by
  have hG (t : ℝ) : G t = s.E.1 := by
    have h₀ : s.logG G (t*s.speed) = 0 := hz _
    have h₁ := s.logG_exp h (t*s.speed)
    rw [h₀,Real.exp_zero,mul_div_cancel_right₀ _ s.posSpeed.ne'] at h₁
    exact (div_eq_one_iff_eq s.eqm.1.ne').mp h₁.symm
  have hg : HasDerivAt G 0 0 := (show G = fun _ => s.E.1 from funext hG).symm ▸
    hasDerivAt_const (0:ℝ) s.E.1
  have h0 := (h.2.1 0).unique hg
  rw [hG] at h0
  have he : I 0 = s.E.2 := by
    apply mul_left_cancel₀ (mul_pos m.ha s.eqm.1).ne'
    linarith only [s.eqm.2.2.1,h0]
  rw [hG,he]
  exact s.eqm

end Scale
end

-- SDM.Criteria
section
open Set Filter Topology
namespace Scale
open Spectral

def Enclosed {m : Model} (s : Scale m) (τ l u : ℝ) : Prop :=
  ∀ G I, m.Entire τ G I → ∀ t, s.E.1*l ≤ G t ∧ G t ≤ s.E.1*u

def band {m : Model} (s : Scale m) (l u : ℝ) : Set (ℝ × ℝ × ℝ) :=
  {z | z.1 ∈ Icc (Real.log l) (Real.log u) ∧
    Real.exp (-z.1)-1-s.w*z.2.1 ∈ Icc (s.K*s.feedback (Real.log l)) (s.K*s.feedback (Real.log u))}

lemma band_closed {m : Model} (s : Scale m) (l u : ℝ) : IsClosed (s.band l u) :=
  (isClosed_Icc.preimage continuous_fst).inter
    (isClosed_Icc.preimage (((Real.continuous_exp.comp continuous_fst.neg).sub
      continuous_const).sub (continuous_const.mul continuous_snd.fst)))

lemma in_band {m : Model} (s : Scale m) {τ l u : ℝ} (ht : 0 ≤ τ) (hl : 0 < l) (hu : 0 < u)
    (hb : s.Enclosed τ l u) {G I : ℝ → ℝ} (h : m.Entire τ G I) (t : ℝ) :
    (s.curve ht h).state t ∈ s.band l u := by
  have hg := s.eqm.1
  have hs := hb G I h
  have hi := (m.range_map h hs).1
  have h1 : s.logG G t = Real.log (G (t/s.speed)/s.E.1) :=
    (Real.log_div (m.entire_pos h _).1.ne' hg.ne').symm
  have h2 : Real.exp (-s.logG G t)-1-s.w*deriv (s.logG G) t =
      m.a*(I (t/s.speed)-s.E.2)/s.A := by
    have h0 := s.logG_eq ht h t
    have he : (t-s.speed*τ)/s.speed+τ=t/s.speed := by
      field_simp [s.posSpeed.ne']
      ring
    rw [h0,insulin,he]
    dsimp only [loop]
    field_simp [s.posK.ne',s.posA.ne']
    ring
  constructor
  · change s.logG G t ∈ _
    rw [h1]
    have hlow : l ≤ G (t/s.speed)/s.E.1 :=
      (le_div_iff₀ hg).mpr (by rw [mul_comm];exact (hs _).1)
    have hhigh : G (t/s.speed)/s.E.1 ≤ u :=
      (div_le_iff₀ hg).mpr (by rw [mul_comm];exact (hs _).2)
    exact ⟨Real.log_le_log hl hlow,Real.log_le_log (hl.trans_le hlow) hhigh⟩
  change Real.exp (-s.logG G t)-1-s.w*deriv (s.logG G) t ∈ _
  rw [h2,s.z_response hl,s.z_response hu]
  exact ⟨div_le_div_of_nonneg_right (mul_le_mul_of_nonneg_left
    (sub_le_sub (hi _).1 le_rfl) m.ha.le) s.posA.le,
    div_le_div_of_nonneg_right (mul_le_mul_of_nonneg_left
    (sub_le_sub (hi _).2 le_rfl) m.ha.le) s.posA.le⟩

theorem gas_of_matrix {m : Model} (s : Scale m) {τ l u : ℝ}
    (ht : 0 ≤ τ) (hl : 0 < l) (hu : 0 < u)
    (hb : s.Enclosed τ l u) (Q : Fin 17 → Fin 17 → ℝ)
    (hfreq : ∀ σ z, 0 ≤ complexForm Q ((s.loop ht).columns σ z))
    (hloc : ∀ z ∈ s.band l u, realForm Q ((s.loop ht).feature z) ≤ 0)
    (hzero : ∀ z ∈ s.band l u, realForm Q ((s.loop ht).feature z) = 0 → z.1 = 0) :
    m.GAS τ := by
  apply m.gas_of_trivial_orbits ht
  intro G I h
  exact s.basal_of_zero ht h ((s.curve ht h).trivial_of_matrix Q hfreq
    (s.band_closed l u) (s.in_band ht hl hu hb h) hloc hzero)

theorem gas_of_short {m : Model} (s : Scale m) {τ l u r : ℝ}
    (ht : 0 ≤ τ) (hl : 0 < l) (hu : 0 < u) (hb : s.Enclosed τ l u)
    (hr : -r ≤ Real.log l ∧ Real.log u ≤ r)
    (hfreq : ∀ σ, (1/5:ℝ) ≤ ‖(s.loop ht).char σ‖)
    (hloc : ∀ x, |x| ≤ r → x ≠ 0 →
      2 * (((s.loop ht).f x-x)^2 + s.K^2*(s.feedback x-x)^2) < (1/5:ℝ)^2*x^2) :
    m.GAS τ := by
  apply m.gas_of_trivial_orbits ht
  intro G I h
  apply s.basal_of_zero ht h
  apply (s.curve ht h).trivial_of_short hfreq _ hloc
  intro t
  have hmem := (s.in_band ht hl hu hb h t).1
  exact abs_le.mpr ⟨hr.1.trans hmem.1, hmem.2.trans hr.2⟩

end Scale
end

-- SDM.Envelope
section
open Set Filter Topology
namespace Envelope

lemma global_barrier {f : ℝ → ℝ} {b B d : ℝ} (hd : 0 < d) (hf : Continuous f)
    (hb : ∀ t, f t ≤ B)
    (h : ∀ t, b < f t → ∃ z, HasDerivAt f z t ∧ z ≤ -d) (t : ℝ) : f t ≤ b := by
  by_contra! he
  have hp (s : ℝ) (hs : s ≤ t) : b < f s := by
    by_contra! hz
    have hc : Continuous (fun r => f (s+r)) := hf.comp (continuous_const.add continuous_id)
    have hu : f (s + (t-s)) ≤ b := by
      apply OrbitLimit.barrier (f := fun r => f (s+r)) (sub_nonneg.mpr hs)
        hc.continuousOn (by simpa using hz)
      intro x _ hx
      obtain ⟨z,hz',hzd⟩ := h (s+x) hx
      exact ⟨z,Model.shift_deriv hz',by linarith⟩
    rw [add_sub_cancel] at hu
    exact he.not_ge hu
  let s := t - (B-b+1)/d
  have hst : s < t := sub_lt_self _ (div_pos (by linarith [hb t]) hd)
  have h' (x : ℝ) (hx : x ∈ Ioo s t) : DifferentiableWithinAt ℝ f (Ioo s t) x := by
    obtain ⟨_,hz,_⟩ := h x (hp x hx.2.le)
    exact hz.differentiableAt.differentiableWithinAt
  obtain ⟨x,hx,hs⟩ := exists_deriv_eq_slope f hst hf.continuousOn h'
  obtain ⟨z,hz,hzd⟩ := h x (hp x hx.2.le)
  rw [hz.deriv] at hs
  have hh := (div_le_iff₀ (sub_pos.mpr hst)).mp (hs.symm.trans_le hzd)
  have hE : (t-s)*d = B-b+1 := by
    dsimp [s]
    rw [sub_sub_cancel,div_mul_cancel₀ _ hd.ne']
  linarith only [hh,hE,he,hb s]

lemma filter_step {y z : ℝ → ℝ} {q h p b : ℝ} (hq : 0 < q) (hh : 0 < h)
    (hy : ∀ t, HasDerivAt y (q*(y t-z t)) t)
    (hp : ∀ t ∈ Icc 0 h, p ≤ z t) (hb : b ≤ y h) :
    (1-Real.exp (-q*h))*p + Real.exp (-q*h)*b ≤ y 0 := by
  let f := fun t => Real.exp (-q*t)*(y t-p)
  have hf (t : ℝ) : HasDerivAt f
      (Real.exp (-q*t)*q*(p-z t)) t := by
    convert (((hasDerivAt_id' t).const_mul (-q)).exp.mul ((hy t).sub_const p)) using 1 <;>
      try rfl
    ring
  obtain ⟨c,hc,he⟩ := exists_hasDerivAt_eq_slope f _ hh
    (fun t _ => (hf t).continuousAt.continuousWithinAt)
    (fun t _ => hf t)
  have hx := mul_nonpos_of_nonneg_of_nonpos (mul_pos (Real.exp_pos (-q*c)) hq).le
    (sub_nonpos.mpr (hp c (Ioo_subset_Icc_self hc)))
  rw [he,sub_zero,div_nonpos_iff] at hx
  have hle : f h - f 0 ≤ 0 := by rcases hx with h'|h' <;> linarith
  dsimp [f] at hle
  rw [mul_zero,Real.exp_zero,one_mul] at hle
  linarith only [hle,mul_le_mul_of_nonneg_left hb (Real.exp_pos (-q*h)).le]

lemma one_cell {x : ℝ → ℝ} {s h a A e old : ℝ}
    (hh : 0 < h) (hA : 0 < A) (hd : 0 < 1-h*A)
    (hc : Continuous x) (ha : ∀ r, a ≤ x r) (ho : old ≤ x s)
    (hv : ∀ r ∈ Icc s (s+h), ∃ v, HasDerivAt x v r ∧ A*x r-e ≤ v)
    {r : ℝ} (hr : r ∈ Icc s (s+h)) :
    min old (max a ((old-h*e)/(1-h*A))) ≤ x r := by
  obtain ⟨u,hu,hmin⟩ := isCompact_Icc.exists_isMinOn
    (nonempty_Icc.mpr (show s ≤ s+h by linarith)) hc.continuousOn
  apply le_trans _ (hmin hr)
  by_cases hm : old ≤ x u
  · exact (min_le_left _ _).trans hm
  have hsu : s < u := lt_of_le_of_ne hu.1 (by rintro rfl;exact hm ho)
  have h' (t : ℝ) (ht : t ∈ Ioo s u) : DifferentiableWithinAt ℝ x (Ioo s u) t := by
    obtain ⟨_,h1,_⟩ := hv t ⟨ht.1.le,ht.2.le.trans hu.2⟩
    exact h1.differentiableAt.differentiableWithinAt
  obtain ⟨t,ht,hs⟩ := exists_deriv_eq_slope x hsu hc.continuousOn h'
  have ht' : t ∈ Icc s (s+h) := ⟨ht.1.le,ht.2.le.trans hu.2⟩
  obtain ⟨v,hv',hb⟩ := hv t ht'
  rw [hv'.deriv] at hs
  have h₁ : A*x u-e ≤ (x u-x s)/(u-s) := by
    linarith only [hs,hb,mul_le_mul_of_nonneg_left (hmin ht') hA.le]
  have hn := h₁.trans_lt (div_neg_of_neg_of_pos (by linarith) (sub_pos.mpr hsu))
  apply le_trans (min_le_right _ _)
  apply max_le (ha u)
  rw [div_le_iff₀ hd]
  have h₂ := (le_div_iff₀ (sub_pos.mpr hsu)).mp h₁
  have h₃ := mul_le_mul_of_nonpos_left (show u-s ≤ h by linarith [hu.2]) hn.le
  linarith only [ho,h₂,h₃]

structure Pass (P : ℝ → ℝ) (q T e a b : ℝ) where
  n : ℕ
  rounds : ℕ
  h : ℝ
  L : ℕ → ℕ → ℝ
  Y : ℕ → ℕ → ℝ
  step_pos : 0 < h
  delay : T ≤ n*h
  init : ∀ j, 0 < j → j ≤ 3*n → L 0 j ≤ a
  start : ∀ i, i ≤ rounds → L i 0 ≤ b
  tail : ∀ i j, i ≤ rounds → 2*n ≤ j → j ≤ 3*n → Y i j ≤ e * P (e*a)
  filter : ∀ i j, i ≤ rounds → j < 2*n →
    Y i j ≤ (1-Real.exp (-q*h)) * (e * P (e*L i (j+n+1))) + Real.exp (-q*h) * Y i (j+1)
  pos : ∀ i j, i < rounds → 0 < j → j ≤ 3*n → 0 < 1+e*Y i j
  den : ∀ i j, i < rounds → 0 < j → j ≤ 3*n → 0 < 1-h*(1+e*Y i j)
  refineCell : ∀ i j, i < rounds → j+1 ≤ 3*n →
    L (i+1) (j+1) ≤ min (L (i+1) j) (max a
      ((L (i+1) j-h*e)/(1-h*(1+e*Y i (j+1)))))
  last_pos : 0 < 1+e*Y rounds 0
  exclude : e < (1+e*Y rounds 0)*b

end Envelope
end

-- SDM.Propagation
section
open Set Filter Topology
namespace Envelope

lemma signed_mono {P : ℝ → ℝ} (hp : Monotone P) (e : ℝ) :
    Monotone (fun v => e * P (e*v)) := by
  intro u v huv
  rcases le_total 0 e with he|he
  · exact mul_le_mul_of_nonneg_left (hp (mul_le_mul_of_nonneg_left huv he)) he
  · exact mul_le_mul_of_nonpos_left (hp (mul_le_mul_of_nonpos_left huv he)) he

structure Path (P : ℝ → ℝ) (q T : ℝ) where
  z : ℝ → ℝ
  y : ℝ → ℝ
  monotone : Monotone P
  hp : 0 < q
  delay : 0 ≤ T
  pos : ∀ t, 0 < z t
  bd : ∃ C, ∀ t, |z t| ≤ C ∧ |y t| ≤ C
  dz : ∀ t, HasDerivAt z (1-(1+y t)*z t) t
  dy : ∀ t, HasDerivAt y (q*(P (z (t-T)) - y t)) t

lemma signed_square {e : ℝ} (he : e = 1 ∨ e = -1) (t : ℝ) : e*(e*t) = t := by
  rcases he with rfl|rfl <;> ring

lemma Path.signed_lower {P : ℝ → ℝ} {q T e a : ℝ} (p : Path P q T)
    (he : e = 1 ∨ e = -1) (ha : ∀ t, a ≤ e*p.z t) (t : ℝ) :
    e*P (e*a) ≤ e*p.y t := by
  obtain ⟨C,h⟩ := p.bd
  have hb (u : ℝ) : -C ≤ e*p.y u := by
    have h₀ := abs_le.mp (h u).2
    rcases he with rfl|rfl <;> linarith
  apply Model.floor_on_line p.hp hb _ t
  intro x
  refine ⟨_,(p.dy x).const_mul e,?_⟩
  have h1 : e*P (e*a) ≤ e*P (e*(e*p.z (x-T))) := signed_mono p.monotone e (ha (x-T))
  rw [signed_square he] at h1
  linarith only [mul_le_mul_of_nonneg_left h1 p.hp.le]

def Lower {P : ℝ → ℝ} {q T e a b : ℝ} (d : Pass P q T e a b)
    (f : ℝ → ℝ) (row : ℕ → ℝ) : Prop :=
  ∀ j : ℕ, j ≤ 3*d.n → ∀ s ∈ Icc (0:ℝ) (j*d.h), row j ≤ f s

lemma Pass.filter_lower {P : ℝ → ℝ} {q T e a b : ℝ} (d : Pass P q T e a b)
    (p : Path P q T) (he : e = 1 ∨ e = -1) (ha : ∀ t, a ≤ e*p.z t)
    {t : ℝ} {i : ℕ} (hi : i ≤ d.rounds)
    (hx : Lower d (fun s => e*p.z (t-s)) (d.L i)) :
    Lower d (fun s => e*p.y (t-s)) (d.Y i) := by
  have tail (j : ℕ) (hj : j ≤ 3*d.n) (hh : 2*d.n ≤ j) (s : ℝ) :
      d.Y i j ≤ e*p.y (t-s) := (d.tail i j hi hh hj).trans (p.signed_lower he ha _)
  have hq (k : ℕ) : ∀ j : ℕ, j ≤ 3*d.n → 2*d.n ≤ j+k →
      ∀ s ∈ Icc (0:ℝ) (j*d.h), d.Y i j ≤ e*p.y (t-s) := by
    induction k with
    | zero => exact fun j hj hj' s _ => tail j hj hj' s
    | succ k ih =>
      intro j hj hkj s hs
      rcases le_or_gt (2*d.n) j with h|h
      · exact tail j hj h s
      have hh := d.step_pos
      have h1 : d.Y i (j+1) ≤ e*p.y (t-(s+d.h)) :=
        ih (j+1) (by omega) (by omega) _
          ⟨by linarith [hs.1],by push_cast;linarith [hs.2]⟩
      let y := fun r => e*p.y (t-(s+r))
      let z := fun r => e*P (p.z (t-(s+r)-T))
      have hd (r : ℝ) : HasDerivAt y (q*(y r-z r)) r := by
        have hr := (((hasDerivAt_id' r).const_add s).const_sub t)
        convert ((p.dy (t-(s+r))).comp r hr).const_mul e using 1 <;> try rfl
        dsimp [y,z]
        ring
      have hl (r : ℝ) (hr : r ∈ Icc 0 d.h) :
          e*P (e*d.L i (j+d.n+1)) ≤ z r := by
        have hmem : s+r+T ∈ Icc (0:ℝ) ((↑(j+d.n+1:ℕ):ℝ)*d.h) := by
          constructor
          · linarith [p.delay,hs.1,hr.1]
          push_cast
          linarith [hs.2,hr.2,d.delay]
        have hl' : e*P (e*d.L i (j+d.n+1)) ≤ e*P (e*(e*p.z (t-(s+r+T)))) :=
          signed_mono p.monotone e (hx _ (by omega) _ hmem)
        dsimp only [z]
        rwa [signed_square he, ← sub_sub] at hl'
      have h₂ := filter_step p.hp d.step_pos hd hl (show d.Y i (j+1) ≤ y d.h from h1)
      simpa only [y, add_zero] using (d.filter i j hi h).trans h₂
  exact fun j hj => hq (2*d.n) j hj (by omega)

lemma Pass.cell_lower {P : ℝ → ℝ} {q T e a b : ℝ} (d : Pass P q T e a b)
    (p : Path P q T) (he : e = 1 ∨ e = -1) (ha : ∀ t, a ≤ e*p.z t)
    {t : ℝ} (ht : b ≤ e*p.z t) {i : ℕ} (hi : i < d.rounds)
    (hy : Lower d (fun s => e*p.y (t-s)) (d.Y i)) :
    Lower d (fun s => e*p.z (t-s)) (d.L (i+1)) := by
  let x := fun r => e*p.z (t-r)
  have dx (r : ℝ) : HasDerivAt x ((1+p.y (t-r))*x r-e) r := by
    convert ((p.dz (t-r)).comp r ((hasDerivAt_id' r).const_sub t)).const_mul e using 1 <;> try rfl
    dsimp [x]
    ring
  have hc : Continuous x := continuous_iff_continuousAt.mpr fun r => (dx r).continuousAt
  intro j
  induction j with
  | zero =>
    intro _ r hr
    have hr0 : r = 0 := by simpa using hr
    simp only [hr0,sub_zero]
    exact (d.start (i+1) hi).trans ht
  | succ j ih =>
    intro hj r hr
    have hh := d.step_pos
    have hz : 0 ≤ (j:ℝ)*d.h := by positivity
    have h1 := d.refineCell i j hi hj
    have hprev := ih (by omega)
    rcases le_total r (j*d.h) with hold|hnew
    · exact h1.trans ((min_le_left _ _).trans (hprev r ⟨hr.1,hold⟩))
    have heq : (↑(j+1:ℕ):ℝ)*d.h = ↑j*d.h+d.h := by push_cast; ring
    have h₀ : d.L (i+1) j ≤ x (j*d.h) := hprev _ ⟨hz,le_rfl⟩
    apply h1.trans
    apply one_cell hh (d.pos i (j+1) hi (by omega) hj) (d.den i (j+1) hi (by omega) hj)
      hc (fun s => ha _) h₀ _ ⟨hnew,hr.2.trans_eq heq⟩
    intro s hs
    refine ⟨_,dx s,?_⟩
    have hys : d.Y i (j+1) ≤ e*p.y (t-s) :=
      hy (j+1) hj s ⟨hz.trans hs.1,hs.2.trans_eq heq.symm⟩
    have hmul := mul_le_mul_of_nonneg_right hys (p.pos (t-s)).le
    dsimp [x]
    rcases he with rfl|rfl <;> linarith only [hmul]

theorem Pass.bound {P : ℝ → ℝ} {q T e a b : ℝ} (d : Pass P q T e a b)
    (p : Path P q T) (he : e = 1 ∨ e = -1) (ha : ∀ t, a ≤ e*p.z t) (t : ℝ) :
    e*p.z t ≤ b := by
  obtain ⟨C,hC⟩ := p.bd
  have hb (x : ℝ) : e*p.z x ≤ C := by
    have hx := abs_le.mp (hC x).1
    rcases he with rfl|rfl <;> linarith
  have hc : Continuous (fun s => e*p.z s) :=
    continuous_iff_continuousAt.mpr fun s => ((p.dz s).const_mul e).continuousAt
  apply global_barrier (sub_pos.mpr d.exclude) hc hb _ t
  intro u hu
  have h (i : ℕ) (hi : i ≤ d.rounds) :
      Lower d (fun s => e*p.z (u-s)) (d.L i) := by
    induction i with
    | zero =>
      intro j hj r hr
      rcases j with _|j
      · have hr0 : r = 0 := by simpa using hr
        simp only [hr0,sub_zero]
        exact (d.start 0 hi).trans hu.le
      exact (d.init _ (by omega) hj).trans (ha _)
    | succ i ih =>
      exact d.cell_lower p he ha hu.le hi
        (d.filter_lower p he ha (by omega) (ih (by omega)))
  have hy := d.filter_lower p he ha le_rfl (h _ le_rfl) 0 (by omega) 0 ⟨le_rfl,by simp⟩
  simp only [sub_zero] at hy
  refine ⟨_,(p.dz u).const_mul e,?_⟩
  have h1 := mul_le_mul_of_nonneg_left hu.le d.last_pos.le
  have h2 := mul_le_mul_of_nonneg_right hy (p.pos u).le
  rcases he with rfl|rfl <;> linarith only [h1,h2]

end Envelope
end

-- SDM.Squeeze
section
open Set Filter Topology
namespace Envelope

inductive Squeeze (P : ℝ → ℝ) (q T m₀ : ℝ) : ℝ → ℝ → Prop
  | first {M : ℝ} (cert : Pass P q T 1 m₀ M) : Squeeze P q T m₀ m₀ M
  | upper {m M u : ℝ} (prev : Squeeze P q T m₀ m M)
      (cert : Pass P q T 1 m u) : Squeeze P q T m₀ m u
  | lower {m M l : ℝ} (prev : Squeeze P q T m₀ m M)
      (cert : Pass P q T (-1) (-M) (-l)) : Squeeze P q T m₀ l M

def Pass.restrict {P : ℝ → ℝ} {q T t e a b : ℝ} (d : Pass P q T e a b)
    (h : t ≤ T) : Pass P q t e a b where
  n := d.n
  rounds := d.rounds
  h := d.h
  L := d.L
  Y := d.Y
  step_pos := d.step_pos
  delay := h.trans d.delay
  init := d.init
  start := d.start
  tail := d.tail
  filter := d.filter
  pos := d.pos
  den := d.den
  refineCell := d.refineCell
  last_pos := d.last_pos
  exclude := d.exclude

theorem Squeeze.bounds {P : ℝ → ℝ} {q T t m₀ l u : ℝ} (cert : Squeeze P q T m₀ l u)
    (p : Path P q t) (ht : t ≤ T) (hm : ∀ x, m₀ ≤ p.z x) :
    ∀ x, l ≤ p.z x ∧ p.z x ≤ u := by
  induction cert with
  | first d =>
    have h := (d.restrict ht).bound p (Or.inl rfl) (fun x => by simpa using hm x)
    exact fun x => ⟨hm x,by simpa using h x⟩
  | upper _ d ih =>
    have h := (d.restrict ht).bound p (Or.inl rfl) (fun x => by simpa using (ih x).1)
    exact fun x => ⟨(ih x).1,by simpa using h x⟩
  | lower _ d ih =>
    have h := (d.restrict ht).bound p (Or.inr rfl) (fun x => by simpa using (ih x).2)
    exact fun x => ⟨by simpa using h x,(ih x).2⟩

end Envelope
namespace Scale
open Envelope

def P {m : Model} (s : Scale m) (z : ℝ) :=
  m.a*(m.J (s.E.1*z)-s.E.2)/s.A

lemma P_mono {m : Model} (s : Scale m) : Monotone s.P := by
  intro u v h
  have hm := m.secretion_mono (mul_le_mul_of_nonneg_left h s.eqm.1.le)
  exact div_le_div_of_nonneg_right (mul_le_mul_of_nonneg_left
    (sub_le_sub (div_le_div_of_nonneg_right hm m.hc.le) le_rfl) m.ha.le) s.posA.le

lemma P_formula {m : Model} (s : Scale m) {z : ℝ} (hz : 0 < z) :
    s.P z = (1-m.e/s.A)*(z^m.γ-1)/(1+s.ρ*z^m.γ) := by
  change m.a*(m.J (s.E.1*z)-s.E.2)/s.A = _
  rw [← s.z_response hz,feedback,mul_comm m.γ,← Real.rpow_def_of_pos hz]
  have hρ := s.posρ
  have hγ := m.hγ
  have hp := Real.rpow_pos_of_pos hz m.γ
  unfold K
  field_simp

def path {m : Model} (s : Scale m) {τ : ℝ} (hτ : 0 ≤ τ)
    {G I : ℝ → ℝ} (h : m.Entire τ G I) : Envelope.Path s.P (m.c/s.A) (s.A*τ) where
  z t := G (t/s.A)/s.E.1
  y t := m.a*(I (t/s.A)-s.E.2)/s.A
  monotone := s.P_mono
  hp := div_pos m.hc s.posA
  delay := mul_nonneg s.posA.le hτ
  pos t := div_pos (m.entire_pos h _).1 s.eqm.1
  bd := by
    obtain ⟨B,_,hB⟩ := h.1
    have hc : Continuous (fun y => m.a * (y-s.E.2)/s.A) :=
      (continuous_const.mul (continuous_id.sub continuous_const)).div_const _
    obtain ⟨C,hC⟩ := (isCompact_Icc (a := (0:ℝ)) (b := B)).exists_bound_of_continuousOn
      hc.continuousOn
    refine ⟨max (B/s.E.1) C, fun t => ⟨?_,?_⟩⟩
    · rw [abs_of_nonneg (div_nonneg (hB _).1.1 s.eqm.1.le)]
      exact (div_le_div_of_nonneg_right (hB _).1.2 s.eqm.1.le).trans (le_max_left _ _)
    · have hh := hC (I (t/s.A)) (hB _).2
      rw [Real.norm_eq_abs] at hh
      exact hh.trans (le_max_right _ _)
  dz t := by
    have hd := ((h.2.1 (t/s.A)).comp t ((hasDerivAt_id' t).div_const s.A)).div_const s.E.1
    convert hd using 1 <;> try rfl
    have he : s.A * s.E.1 = m.b := div_mul_cancel₀ _ s.eqm.1.ne'
    field_simp [s.posA.ne',s.eqm.1.ne']
    linarith only [he,congrArg (fun r => r*G (t/s.A)) s.rest]
  dy t := by
    have hd := ((((h.2.2 (t/s.A)).comp t ((hasDerivAt_id' t).div_const s.A)).sub_const
      s.E.2).const_mul m.a).div_const s.A
    convert hd using 1 <;> try rfl
    have he : (t-s.A*τ)/s.A = t/s.A-τ := by
      rw [sub_div,mul_div_cancel_left₀ _ s.posA.ne']
    simp only [P,Model.J,he,mul_div_cancel₀ _ s.eqm.1.ne']
    field_simp [s.posA.ne',m.hc.ne']
    ring

def RangeData {m : Model} (s : Scale m) (τ l u : ℝ) : Prop :=
  ∃ m₀ T, s.E.1*m₀ ≤ m.b/(m.e+m.a*(m.d/m.c)) ∧ s.A*τ ≤ T ∧
    Squeeze s.P (m.c/s.A) T m₀ l u

theorem enclosed_of_data {m : Model} (s : Scale m) {τ l u : ℝ} (ht : 0 ≤ τ)
    (data : s.RangeData τ l u) : s.Enclosed τ l u := by
  obtain ⟨m₀,T,h0,hT,d⟩ := data
  intro G I h t
  obtain ⟨B,_,hb⟩ := h.1
  have hc (x : ℝ) : s.E.1*m₀ ≤ G x := by
    have h1 := (m.range_map (l := 0) (u := B) h (fun r => (hb r).1)).2 x
    have h2 : m.drain B ≤ m.e+m.a*(m.d/m.c) := add_le_add le_rfl
      (mul_le_mul_of_nonneg_left (div_le_div_of_nonneg_right (m.secretion_le B) m.hc.le)
        m.ha.le)
    exact h0.trans ((div_le_div_of_nonneg_left m.hb.le (m.drain_pos B) h2).trans h1.1)
  have hmin (x : ℝ) : m₀ ≤ (s.path ht h).z x :=
    (le_div_iff₀ s.eqm.1).mpr (by rw [mul_comm]; exact hc _)
  have h1 := d.bounds _ hT hmin (t*s.A)
  change l ≤ G (t*s.A/s.A)/s.E.1 ∧ G (t*s.A/s.A)/s.E.1 ≤ u at h1
  rw [mul_div_cancel_right₀ _ s.posA.ne'] at h1
  rw [mul_comm s.E.1 l,mul_comm s.E.1 u]
  exact ⟨(le_div_iff₀ s.eqm.1).mp h1.1, (div_le_iff₀ s.eqm.1).mp h1.2⟩

end Scale
end

-- SDM.Minors
section
open Matrix
open scoped Matrix ComplexOrder ComplexConjugate
namespace Spectral

def StrictMinors : {n : ℕ} → Matrix (Fin n) (Fin n) ℂ → Prop
  | 0,_ => True
  | _+1,M => 0 < M.det.re ∧ StrictMinors (M.submatrix Fin.castSucc Fin.castSucc)

def MinorTest {n : ℕ} (M : Matrix (Fin (n+1)) (Fin (n+1)) ℂ) : Prop :=
  0 ≤ M.det.re ∧ StrictMinors (M.submatrix Fin.castSucc Fin.castSucc)

lemma det_real {n : ℕ} {M : Matrix (Fin n) (Fin n) ℂ} (h : M.IsHermitian) :
    M.det.im = 0 := by
  apply Complex.conj_eq_iff_im.mp
  have hd := congrArg Matrix.det h.eq
  rw [Matrix.det_conjTranspose] at hd
  exact hd

lemma one_by_one {H : Matrix (Fin 1) (Fin 1) ℂ} (h : 0 ≤ H.det) : H.PosSemidef := by
  rw [Matrix.det_fin_one] at h
  have he : H = diagonal (fun _ : Fin 1 => H 0 0) := by
    ext i j
    fin_cases i; fin_cases j
    simp
  rw [he,posSemidef_diagonal_iff]
  exact fun _ => h

lemma add_last_row {n : ℕ} (M : Matrix (Fin (n+1)) (Fin (n+1)) ℂ)
    (h : M.IsHermitian) (hA : (M.submatrix Fin.castSucc Fin.castSucc).PosDef)
    (hd : 0 ≤ M.det.re) : M.PosSemidef := by
  let e : Fin n ⊕ Fin 1 ≃ Fin (n+1) := finSumFinEquiv
  let l := fun i : Fin n => e (Sum.inl i)
  let r := fun j : Fin 1 => e (Sum.inr j)
  let A := M.submatrix l l
  let B := M.submatrix l r
  let D := M.submatrix r r
  have hpos : A.PosDef := hA
  let _ : Invertible A := hpos.isUnit.invertible
  have hrep : M.submatrix e e = fromBlocks A B Bᴴ D := by
    ext i j
    rcases i with i | i <;> rcases j with j | j
    · rfl
    · rfl
    · exact (h.apply (r i) (l j)).symm
    · rfl
  have hdet : 0 ≤ (fromBlocks A B Bᴴ D).det := by
    rw [← hrep,Matrix.det_submatrix_equiv_self]
    exact Complex.nonneg_iff.mpr ⟨hd,(det_real h).symm⟩
  rw [Matrix.det_fromBlocks₁₁,Matrix.invOf_eq_nonsing_inv] at hdet
  have hx := mul_nonneg (inv_nonneg.mpr hpos.det_pos.le) hdet
  rw [← mul_assoc,inv_mul_cancel₀ hpos.det_pos.ne',one_mul] at hx
  rw [← Matrix.posSemidef_submatrix_equiv e,hrep,Matrix.PosDef.fromBlocks₁₁ B D hpos]
  exact one_by_one hx

lemma by_strict_minors {n : ℕ} (M : Matrix (Fin n) (Fin n) ℂ) (h : M.IsHermitian)
    (hd : StrictMinors M) : M.PosDef := by
  induction n with
  | zero =>
    have he : M = diagonal (fun _ : Fin 0 => (1:ℂ)) := by
      ext i; exact Fin.elim0 i
    rw [he]
    exact PosDef.diagonal (fun _ => one_pos)
  | succ n ih =>
    rw [StrictMinors] at hd
    have ha := ih _ (h.submatrix Fin.castSucc) hd.2
    apply (add_last_row M h ha hd.1.le).posDef_iff_det_ne_zero.mpr
    exact fun hz => hd.1.ne' (by rw [hz,Complex.zero_re])

lemma by_minors {n : ℕ} (M : Matrix (Fin (n+1)) (Fin (n+1)) ℂ)
    (h : M.IsHermitian) (hd : MinorTest M) : M.PosSemidef :=
  add_last_row M h (by_strict_minors _ (h.submatrix Fin.castSucc) hd.2) hd.1

def complexMatrix {n : ℕ} (Q : Fin n → Fin n → ℝ) : Matrix (Fin n) (Fin n) ℂ :=
  Matrix.of fun i j => (Q i j : ℂ)

lemma form_as_matrix {n : ℕ} (Q : Fin n → Fin n → ℝ) (x : Fin n → ℂ) :
    complexForm Q x = (star x ⬝ᵥ (complexMatrix Q *ᵥ x)).re := by
  simp only [complexForm, dotProduct,mulVec,complexMatrix,of_apply,Pi.star_apply,
    Complex.star_def,Finset.mul_sum,Complex.re_sum]
  refine Finset.sum_congr rfl fun i _ => Finset.sum_congr rfl fun j _ => ?_
  simp [Complex.mul_re,Complex.mul_im]; ring

lemma psd_push {n m : ℕ} (Q : Fin n → Fin n → ℝ) (A : Matrix (Fin n) (Fin m) ℂ)
    (h : (Aᴴ * complexMatrix Q * A).PosSemidef) (z : Fin m → ℂ) :
    0 ≤ complexForm Q (A *ᵥ z) := by
  rw [form_as_matrix, Matrix.star_mulVec, ← Matrix.dotProduct_mulVec,
    Matrix.mulVec_mulVec,Matrix.mulVec_mulVec]
  exact (Complex.nonneg_iff.mp (h.dotProduct_mulVec_nonneg z)).1

lemma hermitian_push {n m : ℕ} {Q : Fin n → Fin n → ℝ} (hq : ∀ i j, Q i j = Q j i)
    (A : Matrix (Fin n) (Fin m) ℂ) :
    (Aᴴ * complexMatrix Q * A).IsHermitian := by
  have hh : (complexMatrix Q)ᴴ = complexMatrix Q := by
    ext i j
    simp [complexMatrix,hq j i]
  unfold IsHermitian
  rw [conjTranspose_mul,conjTranspose_mul,conjTranspose_conjTranspose,hh,Matrix.mul_assoc]

def Loop.M (p : Loop) (σ : ℝ) : Matrix (Fin 17) (Fin 6) ℂ :=
  Matrix.of fun i j => p.columns σ (Pi.single j 1) i

set_option maxHeartbeats 2400000 in
lemma Loop.M_apply (p : Loop) (σ : ℝ) (z : Fin 6 → ℂ) :
    p.M σ *ᵥ z = p.columns σ z := by
  let T : (Fin 6 → ℂ) →ₗ[ℂ] (Fin 17 → ℂ) := {
    toFun := p.columns σ
    map_add' := by
      intro x y
      funext i
      fin_cases i <;> simp [columns] <;> ring
    map_smul' := by
      intro c x
      funext i
      fin_cases i <;> simp [columns] <;> ring
  }
  have heq : z = ∑ j : Fin 6, z j • (Pi.single j (1:ℂ) : Fin 6 → ℂ) := by
    funext i
    simp [Finset.sum_apply,Pi.single_apply]
  change p.M σ *ᵥ z = T z
  conv_rhs => rw [heq, map_sum]
  funext i
  simp only [mulVec,dotProduct,Finset.sum_apply,map_smul,Pi.smul_apply,smul_eq_mul]
  exact Finset.sum_congr rfl fun j _ => mul_comm _ _

def Loop.gram (p : Loop) (Q : Fin 17 → Fin 17 → ℝ) (σ : ℝ) :=
  (p.M σ)ᴴ * complexMatrix Q * p.M σ

theorem Loop.frequency_of_minors (p : Loop) {Q : Fin 17 → Fin 17 → ℝ}
    (hq : ∀ i j, Q i j = Q j i) (hd : ∀ σ, MinorTest (p.gram Q σ)) (σ : ℝ) (z : Fin 6 → ℂ) :
    0 ≤ complexForm Q (p.columns σ z) := by
  rw [← p.M_apply]
  exact psd_push Q (p.M σ) (by_minors _ (hermitian_push hq _) (hd σ)) z

end Spectral
end

-- SDM.LocalForm
section
open Matrix Set
namespace Spectral

def bilinear {κ : Type} [Fintype κ] (Q : κ → κ → ℝ)
    (u v : κ → ℝ) : ℝ := ∑ i, ∑ j, Q i j * (u i * v j)

lemma bilinear_swap {κ : Type} [Fintype κ] (Q : κ → κ → ℝ)
    (h : ∀ i j, Q i j = Q j i) (u v : κ → ℝ) :
    bilinear Q u v = bilinear Q v u := by
  unfold bilinear
  rw [Finset.sum_comm]
  refine Finset.sum_congr rfl fun i _ => Finset.sum_congr rfl fun j _ => ?_
  rw [h j i,mul_comm (u j)]

lemma form_line {κ : Type} [Fintype κ] (Q : κ → κ → ℝ)
    (h : ∀ i j, Q i j = Q j i) (u v : κ → ℝ) (r : ℝ) :
    realForm Q (fun i => u i + r * v i) =
      realForm Q u + 2*r*bilinear Q u v + r^2*realForm Q v := by
  have heq : 2*r*bilinear Q u v = r*bilinear Q u v + r*bilinear Q v u := by
    rw [bilinear_swap Q h v u];ring
  rw [heq]
  simp only [realForm, bilinear, Finset.mul_sum, ← Finset.sum_add_distrib]
  refine Finset.sum_congr rfl fun i _ => Finset.sum_congr rfl fun j _ => ?_
  ring

lemma form_scale {κ : Type} [Fintype κ] (Q : κ → κ → ℝ) (z : κ → ℝ) (a : ℝ) :
    realForm Q (fun i => a*z i) = a^2 * realForm Q z := by
  simp only [realForm, Finset.mul_sum]
  refine Finset.sum_congr rfl fun i _ => Finset.sum_congr rfl fun j _ => ?_
  ring

def U {κ : Type} (B : ℝ → ℝ) (f : ℝ × ℝ × ℝ → κ → ℝ)
    (x v : ℝ) (i : κ) := B x * f (x,v,0) i
def V {κ : Type} (B : ℝ → ℝ) (f : ℝ × ℝ × ℝ → κ → ℝ)
    (x v : ℝ) (i : κ) := B x * (f (x,v,1) i - f (x,v,0) i)

lemma Loop.affine_feature (p : Loop) (B : ℝ → ℝ) (x v r : ℝ) :
    (fun i => B x * p.feature (x,v,r) i) =
      fun i => U B p.feature x v i + r * V B p.feature x v i := by
  funext i
  fin_cases i <;> simp [U,V,feature] <;> ring

lemma Loop.zero_feature (p : Loop) : p.feature (0,0,0) = 0 := by
  funext i
  fin_cases i <;> simp [feature,p.f0,p.h0]

def LocalDet (p : Loop) (Q : Fin 17 → Fin 17 → ℝ) (B : ℝ → ℝ)
    (x v : ℝ) : Prop :=
  let u := U B p.feature x v
  let y := V B p.feature x v
  realForm Q y < 0 ∧
  (x ≠ 0 ∨ v ≠ 0 → 0 < realForm Q u * realForm Q y - (bilinear Q u y)^2)

lemma Loop.local_sign (p : Loop) {Q : Fin 17 → Fin 17 → ℝ}
    (h : ∀ i j, Q i j = Q j i) {B : ℝ → ℝ} {x v : ℝ}
    (hb : 0 < B x) (hd : LocalDet p Q B x v) (r : ℝ) :
    realForm Q (p.feature (x,v,r)) ≤ 0 ∧
    (realForm Q (p.feature (x,v,r)) = 0 → x = 0) := by
  let u := U B p.feature x v
  let y := V B p.feature x v
  obtain ⟨hc,hD⟩ := hd
  have heq : (B x)^2 * realForm Q (p.feature (x,v,r)) =
      realForm Q u + 2*r*bilinear Q u y + r^2 * realForm Q y := by
    rw [← form_scale,p.affine_feature,form_line Q h]
  by_cases hv : x ≠ 0 ∨ v ≠ 0
  · have hpos : 0 < realForm Q u * realForm Q y - (bilinear Q u y)^2 := hD hv
    have hn : realForm Q y < 0 := hc
    have hx : realForm Q (p.feature (x,v,r)) < 0 := by
      apply neg_of_mul_neg_right _ (sq_nonneg (B x))
      rw [heq]
      by_contra! hnn
      linarith only [mul_nonpos_of_nonneg_of_nonpos hnn hn.le, hpos,
        sq_nonneg (bilinear Q u y + r*realForm Q y)]
    exact ⟨hx.le,fun h' => False.elim (hx.ne h')⟩
  push Not at hv
  obtain ⟨rfl,rfl⟩ := hv
  refine ⟨?_,fun _ => rfl⟩
  apply nonpos_of_mul_nonpos_right _ (sq_pos_of_pos hb)
  rw [heq]
  have hu : u = 0 := by
    funext i
    simp [u,U,p.zero_feature]
  rw [hu]
  have hn : realForm Q y < 0 := hc
  have hz : realForm Q 0 = 0 := by simp [realForm]
  have hz' : bilinear Q 0 y = 0 := by simp [bilinear]
  rw [hz,hz',mul_zero,add_zero,zero_add]
  exact mul_nonpos_of_nonneg_of_nonpos (sq_nonneg _) hn.le

end Spectral
end

-- SDM.Critical
section
open Real
namespace Scale

def W {m : Model} (s : Scale m) : ℝ := s.speed / m.c
def phase {m : Model} (s : Scale m) : ℝ :=
  π - Real.arctan s.w - Real.arctan s.W
def firstDelay {m : Model} (s : Scale m) : ℝ := s.phase/s.speed

def Balanced {m : Model} (s : Scale m) : Prop :=
  (1+s.w^2)*(1+s.W^2) = s.K^2

def Imaginary {m : Model} (s : Scale m) (τ r : ℝ) : Prop :=
  (1+Complex.I*r)*(1+Complex.I*(r*s.A/m.c:ℝ)) =
    -s.K * Complex.exp (-Complex.I*(r*s.A*τ:ℝ))

lemma phase_pos {m : Model} (s : Scale m) : 0 < s.phase := by
  unfold phase
  linarith only [Real.arctan_lt_pi_div_two s.w,Real.arctan_lt_pi_div_two s.W]

lemma first_pos {m : Model} (s : Scale m) : 0 < s.firstDelay :=
  div_pos s.phase_pos s.posSpeed

lemma phase_small {m : Model} (s : Scale m) : s.phase < 2*π := by
  have hw := Real.arctan_pos.mpr s.hw
  have hW := Real.arctan_pos.mpr (show 0 < s.W from div_pos s.posSpeed m.hc)
  unfold phase
  linarith only [hw,hW,Real.pi_pos]

lemma angle_identity (r : ℝ) :
    Complex.exp ((Real.arctan r:ℂ)*Complex.I) =
      (1+Complex.I*r)/(Real.sqrt (1+r^2):ℂ) := by
  rw [Complex.exp_mul_I,← Complex.ofReal_cos,← Complex.ofReal_sin,
      Real.cos_arctan,Real.sin_arctan]
  push_cast
  ring

lemma phase_identity {m : Model} (s : Scale m) (hb : s.Balanced) :
    (1+Complex.I*s.w)*(1+Complex.I*s.W) =
      -s.K * Complex.exp (-Complex.I*(s.phase:ℂ)) := by
  have he : -Complex.I*(s.phase:ℂ) =
      -(π:ℂ)*Complex.I + (Real.arctan s.w:ℂ)*Complex.I +
        (Real.arctan s.W:ℂ)*Complex.I := by
    unfold phase
    push_cast
    ring
  have hp : Complex.exp (-(π:ℂ)*Complex.I) = -1 := by
    rw [neg_mul,Complex.exp_neg,Complex.exp_pi_mul_I]
    norm_num
  have hk := congrArg Real.sqrt hb
  rw [Real.sqrt_mul (by positivity),Real.sqrt_sq s.posK.le] at hk
  rw [he,Complex.exp_add,Complex.exp_add,hp,angle_identity,angle_identity,← hk]
  push_cast
  have hw : (Real.sqrt (1+s.w^2):ℂ) ≠ 0 := Complex.ofReal_ne_zero.mpr (by positivity)
  have hW : (Real.sqrt (1+s.W^2):ℂ) ≠ 0 := Complex.ofReal_ne_zero.mpr (by positivity)
  field_simp

lemma at_critical {m : Model} (s : Scale m) (hb : s.Balanced) :
    s.Imaginary s.firstDelay s.w := by
  change (1+Complex.I*s.w)*(1+Complex.I*s.W) =
    -s.K * Complex.exp (-Complex.I * ↑(s.speed * s.firstDelay))
  rw [firstDelay,mul_div_cancel₀ _ s.posSpeed.ne']
  exact s.phase_identity hb

lemma norm_factor (x : ℝ) : ‖(1:ℂ)+Complex.I*x‖^2 = 1+x^2 := by
  simp [Complex.sq_norm, Complex.normSq_apply]
  ring

lemma only_frequency {m : Model} (s : Scale m) (hb : s.Balanced)
    {τ r : ℝ} (hr : 0 < r) (h : s.Imaginary τ r) : r = s.w := by
  have hn := congrArg (fun z : ℂ => ‖z‖^2) h
  rw [norm_mul,mul_pow,norm_factor,norm_factor,norm_mul,norm_neg,Complex.norm_real,
    Real.norm_eq_abs,abs_of_pos s.posK,Complex.norm_exp] at hn
  have h₀ : (-Complex.I*(r*s.A*τ:ℝ)).re = 0 := by simp
  rw [h₀,Real.exp_zero,mul_one] at hn
  let F := fun z : ℝ => (1+z^2)*(1+(z*s.A/m.c)^2)
  have hs : StrictMonoOn F (Set.Ioi 0) := by
    intro x hx y hy hxy
    have hp : 0 < x := hx
    have ht := div_lt_div_of_pos_right (mul_lt_mul_of_pos_right hxy s.posA) m.hc
    have hh := div_pos (mul_pos hp s.posA) m.hc
    dsimp [F]
    gcongr
  exact hs.injOn hr s.hw (hn.trans hb.symm)

theorem first_crossing {m : Model} (s : Scale m) (hb : s.Balanced)
    {τ r : ℝ} (ht : 0 ≤ τ) (hr : 0 < r) (h : s.Imaginary τ r) :
    s.firstDelay ≤ τ := by
  have he := s.only_frequency hb hr h
  subst r
  have heq : Complex.exp (-Complex.I * ↑(s.speed*τ)) =
      Complex.exp (-Complex.I * (s.phase:ℂ)) :=
    mul_left_cancel₀ (show -(s.K:ℂ) ≠ 0 from neg_ne_zero.mpr (by exact_mod_cast s.posK.ne'))
      ((show -(s.K:ℂ)*Complex.exp (-Complex.I*↑(s.speed*τ)) =
        (1+Complex.I*s.w)*(1+Complex.I*s.W) from h.symm).trans (s.phase_identity hb))
  obtain ⟨k,hk⟩ := Complex.exp_eq_exp_iff_exists_int.mp heq
  have hi := congrArg Complex.im hk
  simp at hi
  rw [firstDelay,div_le_iff₀ s.posSpeed]
  rcases le_or_gt k 0 with hneg|hpos
  · have h₁ : (k:ℝ) ≤ 0 := by exact_mod_cast hneg
    linarith only [hi,mul_nonpos_of_nonpos_of_nonneg h₁ Real.pi_pos.le]
  · have h₁ : (1:ℝ) ≤ k := by exact_mod_cast (show (1:ℤ) ≤ k by omega)
    linarith only [hi,mul_le_mul_of_nonneg_right h₁ Real.pi_pos.le,s.phase_small,
      mul_nonneg s.posSpeed.le ht]

end Scale
end

-- SDM.Fits
section
def subject7 : Model :=
  ⟨369212/1000000000, 124217/100000, 18146/100000, 189992/10000,
    10081/10000000000, 102628/1000, 331137/100000, by norm_num, by norm_num,
    by norm_num, by norm_num, by norm_num, by norm_num, by norm_num⟩

def subject27 : Model :=
  ⟨637576/10000000000, 246901/1000000, 9/100, 323333/10000,
    1/20000, 160, 16/5, by norm_num, by norm_num, by norm_num,
    by norm_num, by norm_num, by norm_num, by norm_num⟩
end

-- SDM.Hopf
section
open Real

lemma Model.half_secretion (m : Model) : m.secretion m.α = m.d/2 := by
  rw [m.ratio_secretion m.hα,div_self m.hα.ne',Real.one_rpow]
  ring

lemma Model.basal_bound (m : Model) (h : m.b < m.α * (m.e+m.a*(m.d/2/m.c)))
    {E : ℝ × ℝ} (hE : m.Eqm E) : E.1 < m.α := by
  by_contra! hle
  have h1 := m.secretion_mono hle
  rw [m.half_secretion] at h1
  have h2 : m.secretion E.1 = m.c*E.2 := sub_eq_zero.mp hE.2.2.2
  rw [h2] at h1
  have h3 : m.d/2/m.c ≤ E.2 := (div_le_iff₀ m.hc).mpr (by linarith only [h1])
  have h4 := mul_le_mul_of_nonneg_left
    (add_le_add (le_refl m.e) (mul_le_mul_of_nonneg_left h3 m.ha.le)) m.hα.le
  have h5 := mul_le_mul_of_nonneg_right hle
    (add_pos m.he (mul_pos m.ha hE.2.1)).le
  linarith only [h,h4,h5,hE.2.2.1]

namespace Scale

lemma strong {m : Model} (s : Scale m) (h : m.b < m.α * (m.e+m.a*(m.d/2/m.c)))
    (h' : 2 < (1-m.e*m.α/m.b)*m.γ) : 1 < s.K := by
  have hu := m.basal_bound h s.eqm
  have hr : s.ρ < 1 := Real.rpow_lt_one (div_pos s.eqm.1 m.hα).le
    ((div_lt_one m.hα).mpr hu) m.hγ
  have he : m.e/s.A < m.e*m.α/m.b := by
    unfold A
    rw [div_div_eq_mul_div]
    exact div_lt_div_of_pos_right (mul_lt_mul_of_pos_left hu m.he) m.hb
  unfold K
  rw [one_lt_div (add_pos one_pos s.posρ)]
  linarith only [hr,h',mul_lt_mul_of_pos_right he m.hγ]

def root (K a : ℝ) : ℝ :=
  Real.sqrt (2*(K^2-1)/(1+a+Real.sqrt ((1-a)^2+4*a*K^2)))

lemma root_pos {K a : ℝ} (h : 1 < K) (ha : 0 < a) : 0 < root K a := by
  have hp : 0 < K^2-1 := by nlinarith
  unfold root
  positivity

lemma root_sq {K a : ℝ} (h : 1 < K) (ha : 0 < a) :
    (1+(root K a)^2)*(1+a*(root K a)^2) = K^2 := by
  let b := Real.sqrt ((1-a)^2+4*a*K^2)
  have h₁ : 0 < K^2-1 := by nlinarith
  have h₂ : 0 < 1+a+b := add_pos_of_pos_of_nonneg (by positivity) (Real.sqrt_nonneg _)
  have h₃ : b^2 = (1-a)^2+4*a*K^2 := Real.sq_sqrt (by positivity)
  have he : (root K a)^2 = 2*(K^2-1)/(1+a+b) :=
    Real.sq_sqrt (div_pos (by positivity) h₂).le
  rw [he]
  field_simp
  linear_combination -(K^2-1)*h₃

def critical {m : Model} (s : Scale m) (h : 1 < s.K) : Scale m :=
  ⟨s.E,s.eqm,root s.K ((s.A/m.c)^2),root_pos h (sq_pos_of_pos (div_pos s.posA m.hc))⟩

theorem critical_balanced {m : Model} (s : Scale m) (h : 1 < s.K) :
    (s.critical h).Balanced := by
  let w := root s.K ((s.A/m.c)^2)
  change (1+w^2)*(1+(w*s.A/m.c)^2) = s.K^2
  rw [show w*s.A/m.c = s.A/m.c*w by ring,mul_pow]
  exact root_sq h (sq_pos_of_pos (div_pos s.posA m.hc))

end Scale

def baseScale (m : Model) : Scale m :=
  ⟨m.equilibrium.exists.choose,m.equilibrium.exists.choose_spec,1,one_pos⟩

def critical7 : Scale subject7 :=
  (baseScale subject7).critical ((baseScale subject7).strong
    (by norm_num [subject7]) (by norm_num [subject7]))

def critical27 : Scale subject27 :=
  (baseScale subject27).critical ((baseScale subject27).strong
    (by norm_num [subject27]) (by norm_num [subject27]))

theorem balanced7 : critical7.Balanced := Scale.critical_balanced _ _
theorem balanced27 : critical27.Balanced := Scale.critical_balanced _ _

theorem crossings (m : Model) (s : Scale m) (h : s.Balanced) :
    0 < s.firstDelay ∧ s.Imaginary s.firstDelay s.w ∧
    ∀ τ r : ℝ, 0 ≤ τ → 0 < r → s.Imaginary τ r → r = s.w ∧ s.firstDelay ≤ τ :=
  ⟨s.first_pos,s.at_critical h,fun _ _ ht hr hz =>
    ⟨s.only_frequency h hr hz,s.first_crossing h ht hr hz⟩⟩
end

-- SDM.ZeroDelay
section
open Set Filter Topology
namespace Model
open OrbitLimit

lemma forward_lip {f d : ℝ → ℝ} {L : ℝ} (hL : 0 < L)
    (hf : ContinuousOn f (Ici 0))
    (hd : ∀ t, 0 < t → HasDerivAt f (d t) t)
    (hb : ∀ t, 0 < t → |d t| ≤ L) (u v : ℝ) :
    dist (f (max 0 u)) (f (max 0 v)) ≤ L * dist u v := by
  have H (x y : ℝ) (hx : 0 ≤ x) (hy : x ≤ y) :
      dist (f x) (f y) ≤ L * dist x y := by
    rcases hy.eq_or_lt with rfl|h
    · simp
    obtain ⟨t,ht,he⟩ := exists_hasDerivAt_eq_slope f d h
      (hf.mono (fun _ h' => hx.trans h'.1)) (fun _ h' => hd _ (hx.trans_lt h'.1))
    rw [dist_comm,dist_comm x,Real.dist_eq,Real.dist_eq,abs_of_pos (sub_pos.mpr h)]
    have hm := hb t (hx.trans_lt ht.1)
    rw [he,abs_div,abs_of_pos (sub_pos.mpr h)] at hm
    exact (div_le_iff₀ (sub_pos.mpr h)).mp hm
  have hxy : dist (max 0 u) (max 0 v) ≤ dist u v := by
    rw [Real.dist_eq,Real.dist_eq]
    rw [max_comm (0:ℝ) u,max_comm (0:ℝ) v]
    exact abs_max_sub_max_le_abs u v 0
  apply le_trans _ (mul_le_mul_of_nonneg_left hxy hL.le)
  rcases le_total (max 0 u) (max 0 v) with h|h
  · exact H _ _ (le_max_left _ _) h
  rw [dist_comm,dist_comm (max 0 u)]
  exact H _ _ (le_max_left _ _) h

lemma bounded_sequence_limit {L B : ℝ} (hL : 0 < L) (U : Ultrafilter ℕ)
    {F : ℕ → ℝ → ℝ}
    (hF : ∀ n t, F n t ∈ Icc 0 B)
    (hl : ∀ n s t, dist (F n s) (F n t) ≤ L * dist s t) :
    ∃ f : ℝ → ℝ, Continuous f ∧ (∀ t, Tendsto (fun n => F n t) (U : Filter ℕ) (𝓝 (f t))) ∧
    (∀ t, Tendsto (fun z : ℕ × ℝ => F z.1 z.2) ((U : Filter ℕ) ×ˢ 𝓝 t) (𝓝 (f t))) := by
  choose f _ hp using fun t => bounded_limit U (Eventually.of_forall fun n => hF n t)
  have h (s t : ℝ) : dist (f s) (f t) ≤ L*dist s t :=
    le_of_tendsto ((hp s).dist (hp t)) (Eventually.of_forall fun n => hl n s t)
  have hc : LipschitzWith ⟨L,hL.le⟩ f := LipschitzWith.of_dist_le_mul h
  exact ⟨f,hc.continuous,hp,joint hL hp
    (fun s => Eventually.of_forall fun n t _ => hl n t s)⟩

lemma zero_solution (m : Model) {g i : ℝ} (hg : 0 < g) (hi : 0 < i) :
    ∃ G I, m.Sol 0 G I ∧ G 0 = g ∧ I 0 = i := by
  let δ := fun n : ℕ => 1 / ((n:ℝ)+1)
  have hδ (n) : 0 < δ n := by dsimp [δ]; positivity
  choose G I hs hG hI using fun n =>
    m.exists_solution (g := fun _ => g) (i := fun _ => i)
      (hδ n) continuousOn_const continuousOn_const (fun _ _ => ⟨hg,hi⟩)
  have h0 (n) : (0:ℝ) ∈ Icc (-δ n) 0 := ⟨neg_nonpos.mpr (hδ n).le,le_rfl⟩
  obtain ⟨B,hB,hb⟩ := m.common_bounds (add_pos hg hi)
  have H (n : ℕ) := hb _ (hδ n).le _ _ (hs n)
    ((hG n (h0 n)).trans_le (le_add_of_nonneg_right hi.le))
    ((hI n (h0 n)).trans_le (le_add_of_nonneg_left hg.le))
  let X := fun n t => G n (max 0 t)
  let Y := fun n t => I n (max 0 t)
  let U := Ultrafilter.of (atTop : Filter ℕ)
  let l : Filter ℕ := U
  have htδ : Tendsto δ l (𝓝 0) :=
    tendsto_one_div_add_atTop_nhds_zero_nat.mono_left (Ultrafilter.of_le _)
  have h₁ := add_pos (add_pos m.hb (mul_pos m.he hB)) (mul_pos (mul_pos m.ha hB) hB)
  have h₂ := add_pos m.hd (mul_pos m.hc hB)
  obtain ⟨x,hx,tx,jx⟩ := bounded_sequence_limit (F := X) h₁ U
    (fun n t => (H n _ (le_max_left 0 t)).1) (by
      intro n
      apply forward_lip h₁ ((hs n).1.mono (Ici_subset_Ici.mpr (h0 n).1)) (hs n).2.2.2.1
      intro t ht
      obtain ⟨⟨a,b⟩,⟨c,d⟩⟩ := H n t ht.le
      rw [abs_le]
      constructor <;> linarith only [m.hb, mul_nonneg m.he.le a,
        mul_nonneg (mul_nonneg m.ha.le a) c, mul_le_mul_of_nonneg_left b m.he.le,
        mul_le_mul_of_nonneg_left (mul_le_mul b d c hB.le) m.ha.le])
  obtain ⟨y,hy,ty,jy⟩ := bounded_sequence_limit (F := Y) h₂ U
    (fun n t => (H n _ (le_max_left 0 t)).2) (by
      intro n
      apply forward_lip h₂ ((hs n).2.1.mono (Ici_subset_Ici.mpr (h0 n).1)) (hs n).2.2.2.2
      intro t ht
      obtain ⟨a,b⟩ := (H n t ht.le).2
      change |m.secretion (G n (t-δ n)) - m.c * I n t| ≤ _
      apply abs_le.mpr
      have y₀ := m.secretion_nn (G n (t-δ n))
      have y₁ := m.secretion_le (G n (t-δ n))
      constructor <;> linarith only [mul_nonneg m.hc.le a, mul_le_mul_of_nonneg_left b m.hc.le,y₀,y₁])
  have x0 : x 0 = g := tendsto_nhds_unique (tx 0)
    (tendsto_const_nhds.congr' (Eventually.of_forall fun n => by
      simpa only [X,max_self] using (hG n (h0 n)).symm))
  have y0 : y 0 = i := tendsto_nhds_unique (ty 0)
    (tendsto_const_nhds.congr' (Eventually.of_forall fun n => by
      simpa only [Y,max_self] using (hI n (h0 n)).symm))
  refine ⟨x,y,⟨hx.continuousOn,hy.continuousOn,?_,?_,?_⟩,x0,y0⟩
  · intro t ht
    have : t = 0 := by simpa using ht
    rw [this,x0,y0]
    exact ⟨hg,hi⟩
  · intro t ht
    apply limit_deriv (l := l) (f := X) (f' := fun n s =>
      m.b - m.e*X n s - m.a*X n s*Y n s) tx
    · filter_upwards [tendsto_snd.eventually (show ∀ᶠ s in 𝓝 t, 0 < s from Ioi_mem_nhds ht)]
        with z hz
      simpa only [X,Y,max_eq_right hz.le] using clamp_deriv hz ((hs z.1).2.2.2.1 _ hz)
    exact (tendsto_const_nhds.sub ((jx t).const_mul m.e)).sub
      (((jx t).const_mul m.a).mul (jy t))
  intro t ht
  rw [sub_zero]
  apply limit_deriv (l := l) (f := Y) (f' := fun n s =>
    m.secretion (X n (s-δ n))-m.c*Y n s) ty
  · filter_upwards [tendsto_snd.eventually (show ∀ᶠ s in 𝓝 t, 0 < s from Ioi_mem_nhds ht)]
      with z hz
    have he : X z.1 (z.2-δ z.1) = G z.1 (z.2-δ z.1) := by
      rcases le_total 0 (z.2-δ z.1) with hl|hl
      · simp only [X,max_eq_right hl]
      dsimp [X]
      rw [max_eq_left hl]
      exact (hG z.1 (h0 _)).trans ((hG z.1) ⟨by linarith,hl⟩).symm
    rw [he]
    simpa only [Y,secretion,max_eq_right hz.le] using
      clamp_deriv hz ((hs z.1).2.2.2.2 _ hz)
  have hdel : Tendsto (fun a : ℕ × ℝ => a.2-δ a.1) (l ×ˢ 𝓝 t) (𝓝 t) := by
    simpa only [sub_zero,Function.comp_def] using
      (tendsto_snd (f := l) (g := 𝓝 t)).sub (htδ.comp tendsto_fst)
  have h₃ : Tendsto (fun a : ℕ × ℝ => X a.1 (a.2-δ a.1)) (l ×ˢ 𝓝 t) (𝓝 (x t)) :=
    (jx t).comp (tendsto_fst.prodMk hdel)
  exact (m.secretion_cont.continuousAt.tendsto.comp h₃).sub ((jy t).const_mul m.c)

end Model
end

-- SDM.Uniqueness
section
open Set Filter Topology
namespace Model

theorem complete_nonneg (m : Model) {τ : ℝ} (ht : 0 ≤ τ) (h : m.GAS τ) :
    m.CompleteGAS τ := by
  rcases ht.eq_or_lt with rfl|ht
  · refine ⟨h,?_⟩
    intro g i _ _ hp
    have hz : (0:ℝ) ∈ Icc (-(0:ℝ)) 0 := by simp
    obtain ⟨G,I,hs,hG,hI⟩ := m.zero_solution (hp _ hz).1 (hp _ hz).2
    refine ⟨G,I,hs,?_,?_,fun _ ht => m.solution_pos le_rfl hs ht,?_⟩
    · intro t ht
      have he : t = 0 := by simpa using ht
      rwa [he]
    · intro t ht
      have he : t = 0 := by simpa using ht
      rwa [he]
    intro G' I' hs' hG' hI'
    rw [neg_zero]
    exact m.zero_unique hs' hs ((hG' hz).trans hG.symm) ((hI' hz).trans hI.symm)
  exact m.complete_of_gas ht h

end Model
end

-- SDM.Stretch
section
open Set
open Spectral
namespace Scale

lemma RangeData.mono {m : Model} {s : Scale m} {τ t l u : ℝ}
    (h : s.RangeData t l u) (ht : τ ≤ t) : s.RangeData τ l u := by
  obtain ⟨a,T,h₁,h₂,h₃⟩ := h
  exact ⟨a,T,h₁,(mul_le_mul_of_nonneg_left ht s.posA.le).trans h₂,h₃⟩

def weight {m : Model} (s : Scale m) (x : ℝ) :=
  (1+s.ρ*Real.exp (m.γ*x))^2

lemma weight_pos {m : Model} (s : Scale m) (x : ℝ) : 0 < s.weight x :=
  sq_pos_of_pos (add_pos one_pos (mul_pos s.posρ (Real.exp_pos _)))

def LongData {m : Model} (s : Scale m) (d₁ d₂ l u : ℝ) : Prop :=
  0 < l ∧ 0 < u ∧ s.RangeData d₂ l u ∧
  ∃ Q : Fin 17 → Fin 17 → ℝ, (∀ i j, Q i j = Q j i) ∧
    (∀ x v : ℝ, (x,v,0) ∈ s.band l u →
      LocalDet (s.loop (le_refl (0:ℝ))) Q s.weight x v) ∧
    ∀ τ : ℝ, ∀ ht : 0 ≤ τ, d₁ ≤ τ → τ ≤ d₂ → ∀ σ : ℝ,
      MinorTest ((s.loop ht).gram Q σ)

def ShortData {m : Model} (s : Scale m) (d₂ l u r : ℝ) : Prop :=
  0 < l ∧ 0 < u ∧ s.RangeData d₂ l u ∧ (-r ≤ Real.log l ∧ Real.log u ≤ r) ∧
  (∀ x, |x| ≤ r → x ≠ 0 →
    2 * (((1-Real.exp (-x))-x)^2 + s.K^2 * (s.feedback x-x)^2) < (1/5:ℝ)^2*x^2) ∧
  (∀ τ : ℝ, ∀ ht : 0 ≤ τ, τ ≤ d₂ → ∀ σ : ℝ, (1/5:ℝ) ≤ ‖(s.loop ht).char σ‖)

theorem LongData.gas {m : Model} {s : Scale m} {d₁ d₂ l u τ : ℝ}
    (h : s.LongData d₁ d₂ l u) (ht : 0 ≤ τ) (ha : d₁ ≤ τ) (hb : τ ≤ d₂) : m.GAS τ := by
  obtain ⟨hl,hu,hr,Q,hq,hx,hf⟩ := h
  have hlocal (x v : ℝ) (hmem : (x,v,0) ∈ s.band l u) :
      LocalDet (s.loop ht) Q s.weight x v := hx x v hmem
  apply s.gas_of_matrix ht hl hu (s.enclosed_of_data ht (hr.mono hb)) Q
    ((s.loop ht).frequency_of_minors hq (hf τ ht ha hb))
  · rintro ⟨x,v,r⟩ hm
    exact ((s.loop ht).local_sign hq (s.weight_pos x) (hlocal x v hm) r).1
  · rintro ⟨x,v,r⟩ hm
    exact ((s.loop ht).local_sign hq (s.weight_pos x) (hlocal x v hm) r).2

theorem ShortData.gas {m : Model} {s : Scale m} {d₂ l u r τ : ℝ}
    (h : s.ShortData d₂ l u r) (ht : 0 ≤ τ) (hb : τ ≤ d₂) : m.GAS τ := by
  obtain ⟨hl,hu,hr,hlog,hx,hf⟩ := h
  exact s.gas_of_short ht hl hu (s.enclosed_of_data ht (hr.mono hb)) hlog (hf τ ht hb) hx

end Scale

def Certificate7 : Prop :=
  critical7.LongData 0 critical7.firstDelay (59/100) (161/100)

def Certificate27 : Prop :=
  let τ₀ := critical27.firstDelay
  critical27.ShortData (82/100*τ₀) (966/1000) (1034/1000) (35/1000) ∧
  critical27.LongData (82/100*τ₀) (90/100*τ₀) (78/100) (120384/100000) ∧
  critical27.LongData (90/100*τ₀) τ₀ (63/100) (1337/1000)

def ThroughCrossing {m : Model} (s : Scale m) : Prop :=
  (0 < s.firstDelay ∧ s.Imaginary s.firstDelay s.w ∧
    ∀ τ r : ℝ, 0 ≤ τ → 0 < r → s.Imaginary τ r → r = s.w ∧ s.firstDelay ≤ τ) ∧
  (∀ τ, 0 ≤ τ → τ ≤ s.firstDelay → m.GAS τ) ∧
  (∀ τ, 0 ≤ τ → τ ≤ s.firstDelay → m.CompleteGAS τ)

lemma crossing_of_gas {m : Model} (s : Scale m) (h : s.Balanced)
    (hgas : ∀ τ, 0 ≤ τ → τ ≤ s.firstDelay → m.GAS τ) : ThroughCrossing s :=
  ⟨crossings _ _ h, hgas,fun τ ht hu => m.complete_nonneg ht (hgas τ ht hu)⟩

theorem stretch_from_certificates (h7 : Certificate7) (h27 : Certificate27) :
    ThroughCrossing critical7 ∧ ThroughCrossing critical27 := by
  constructor
  · exact crossing_of_gas critical7 balanced7 (fun _ ht hu => Scale.LongData.gas h7 ht ht hu)
  · apply crossing_of_gas critical27 balanced27
    intro τ ht hu
    obtain ⟨hs,hm,hl⟩ := h27
    rcases le_total τ (82/100*critical27.firstDelay) with h|h
    · exact hs.gas ht h
    rcases le_total τ (90/100*critical27.firstDelay) with h'|h'
    · exact hm.gas ht h h'
    exact hl.gas ht h' hu
end

-- SDM.Pade
section
open Set
namespace Pade

def num (b x : ℝ) :=
  b*(1+b)*x*x+2*(1+b)*(2-b)*x+(1-b)*(2-b)
def den (b x : ℝ) := 2*((2-b)*x+(1+b))
def normalized (b x : ℝ) := num b x / (den b x * x^b)

lemma den_pos {b x : ℝ} (hb : 0 < b) (hu : b < 1) (hx : 0 < x) :
    0 < den b x := by
  unfold den
  have : 0 < 2-b := by linarith
  positivity

lemma num_pos {b x : ℝ} (hb : 0 < b) (hu : b < 1) (hx : 0 < x) :
    0 < num b x := by
  unfold num
  have h₁ : 0 < 2-b := by linarith
  have h₂ : 0 < 1-b := by linarith
  positivity

lemma at_one (b : ℝ) : normalized b 1 = 1 := by
  unfold normalized num den
  rw [Real.one_rpow]
  apply (div_eq_one_iff_eq (by ring_nf; norm_num)).mpr
  ring

set_option maxHeartbeats 800000 in
lemma derivative {b x : ℝ} (hb : 0 < b) (hu : b < 1) (hx : 0 < x) :
    HasDerivAt (normalized b)
      ((2*b*(2-b)*(1-b)*(1+b)*(x-1)^3)/(x*den b x^2*x^b)) x := by
  have hN : HasDerivAt (num b) (2*b*(1+b)*x+2*(1+b)*(2-b)) x := by
    have h := (hasDerivAt_id' x).const_mul (b*(1+b))
    convert ((h.mul (hasDerivAt_id' x)).add
      ((hasDerivAt_id' x).const_mul (2*(1+b)*(2-b)))).add_const
      ((1-b)*(2-b)) using 1 <;> try rfl
    ring
  have hD : HasDerivAt (den b) (2*(2-b)) x := by
    convert ((((hasDerivAt_id' x).const_mul (2-b)).add_const (1+b)).const_mul 2) using 1 <;> try rfl
    ring
  have hr := (hasDerivAt_id' x).rpow_const (p := b) (Or.inl hx.ne')
  simp only [one_mul,Real.rpow_sub_one hx.ne'] at hr
  have hd := den_pos hb hu hx
  have hpow := Real.rpow_pos_of_pos hx b
  convert hN.div (hD.mul hr) (mul_pos hd hpow).ne' using 1 <;> try rfl
  simp only [Pi.mul_apply]
  field_simp
  unfold den num
  ring

lemma min_one {b x : ℝ} (hb : 0 < b) (hu : b < 1) (hx : 0 < x) :
    1 ≤ normalized b x := by
  have hc : ContinuousOn (normalized b) (Ioi 0) :=
    fun y hy => (derivative hb hu hy).continuousAt.continuousWithinAt
  have h₁ : 0 < 2-b := by linarith
  have h₂ : 0 < 1-b := by linarith
  rcases lt_trichotomy x 1 with h|rfl|h
  · obtain ⟨c,hc',he⟩ := exists_deriv_eq_slope (normalized b) h
      (hc.mono (fun _ hz => hx.trans_le hz.1))
      (fun _ hz => (derivative hb hu (hx.trans hz.1)).differentiableAt.differentiableWithinAt)
    have hp := hx.trans hc'.1
    have hd := den_pos hb hu hp
    have hn : (c-1)^3 < 0 := by
      have hn0 := sub_neg.mpr hc'.2
      rw [pow_succ]
      exact mul_neg_of_pos_of_neg (sq_pos_of_ne_zero hn0.ne) hn0
    have hz : deriv (normalized b) c ≤ 0 := by
      rw [(derivative hb hu hp).deriv]
      exact div_nonpos_of_nonpos_of_nonneg (mul_nonpos_of_nonneg_of_nonpos
        (by positivity) hn.le) (by positivity)
    rw [he,at_one,div_le_iff₀ (sub_pos.mpr h)] at hz
    linarith only [hz]
  · rw [at_one]
  obtain ⟨c,hc',he⟩ := exists_deriv_eq_slope (normalized b) h
    (hc.mono (fun _ hz => one_pos.trans_le hz.1))
    (fun _ hz => (derivative hb hu (one_pos.trans hz.1)).differentiableAt.differentiableWithinAt)
  have hp := one_pos.trans hc'.1
  have hd := den_pos hb hu hp
  have hm := sub_pos.mpr hc'.1
  have hz : 0 ≤ deriv (normalized b) c := by
    rw [(derivative hb hu hp).deriv]
    positivity
  rw [he,at_one,le_div_iff₀ (sub_pos.mpr h)] at hz
  linarith only [hz]

theorem upper {b x : ℝ} (hb : 0 < b) (hu : b < 1) (hx : 0 < x) :
    x^b ≤ num b x / den b x := by
  have hc := den_pos hb hu hx
  have h := min_one hb hu hx
  rw [normalized,le_div_iff₀ (mul_pos hc (Real.rpow_pos_of_pos hx b))] at h
  rw [le_div_iff₀ hc]
  linarith only [h]

theorem lower {b x : ℝ} (hb : 0 < b) (hu : b < 1) (hx : 0 < x) :
    den b x⁻¹ / num b x⁻¹ ≤ x^b := by
  have h := upper hb hu (inv_pos.mpr hx)
  rw [Real.inv_rpow hx.le] at h
  rw [div_le_iff₀ (num_pos hb hu (inv_pos.mpr hx))]
  have hd := den_pos hb hu (inv_pos.mpr hx)
  have hx' := Real.rpow_pos_of_pos hx b
  rw [le_div_iff₀ hd,inv_mul_le_iff₀ hx'] at h
  exact h

end Pade
end

-- SDM.NatEngine
section
namespace Grid

def unit : ℕ := 10000000000

structure Data where
  expN : ℕ
  rlo : ℕ
  rhi : ℕ
  dlo : ℕ
  dhi : ℕ
  μlo : ℕ
  μhi : ℕ
  ticks : ℕ
  n : ℕ

def divide (lo : Bool) (u v : ℕ) : ℕ :=
  if lo then u / v else (v + u - 1) / v

def Data.polyN (d : Data) (y z : ℕ) : ℕ :=
  let b := d.expN
  let a := 100000+b
  let c := 200000-b
  b*a*y*y+2*a*c*y*z+(100000-b)*c*z*z

def Data.polyD (d : Data) (y z : ℕ) : ℕ :=
  200000*((200000-d.expN)*y+(100000+d.expN)*z)*z

def Data.num (d : Data) (lo : Bool) (x : ℕ) : ℕ :=
  x*x*x*(if lo then d.polyD unit x else d.polyN x unit)

def Data.den (d : Data) (lo : Bool) (x : ℕ) : ℕ :=
  unit*unit*unit*(if lo then d.polyN unit x else d.polyD x unit)

def Data.F (d : Data) (lo : Bool) (x : ℕ) : ℕ :=
  let u := d.num lo x
  let v := d.den lo x
  let num := if lo then d.dlo*v+(unit+d.rlo-d.dhi)*u else d.dhi*v+(unit+d.rhi-d.dlo)*u
  let den := unit*v+(if lo then d.rhi else d.rlo)*u
  divide lo (unit*num) den

def clip (v : ℕ) := min (unit*10) (max 1 v)

def Data.mix (d : Data) (lo : Bool) (z y : ℕ) : ℕ :=
  let a := unit - (if lo then d.μhi else d.μlo)
  let b := if lo then d.μlo else d.μhi
  clip (divide lo (a*z+b*y) unit)

def Data.advance (d : Data) (lo : Bool) (base old a : ℕ) : ℕ :=
  let raw := divide lo ((d.ticks*old-unit)*unit) (d.ticks*unit-a)
  if lo then min old (max base raw) else max old (min base raw)

def Data.aux (d : Data) (lo : Bool) (base : ℕ) (x : ℕ → ℕ) : ℕ → ℕ
  | 0 => clip (d.F lo base)
  | k+1 => d.mix lo (d.F lo (x (3*d.n-k))) (d.aux lo base x k)

def Data.weight (d : Data) (lo : Bool) (base : ℕ) (x : ℕ → ℕ) (j : ℕ) :=
  d.aux lo base x (2*d.n-j)

def Data.next (d : Data) (lo : Bool) (base target : ℕ) (x : ℕ → ℕ) : ℕ → ℕ
  | 0 => target
  | j+1 => d.advance lo base (d.next lo base target x j) (d.weight lo base x (j+1))

def Data.row (d : Data) (lo : Bool) (base target : ℕ) : ℕ → ℕ → ℕ
  | 0 => fun j => if j=0 then target else base
  | k+1 => d.next lo base target (d.row lo base target k)

def Data.last (d : Data) (lo : Bool) (base target k : ℕ) : ℕ :=
  d.weight lo base (d.row lo base target k) 0

def Data.accept (d : Data) (lo : Bool) (base target k : ℕ) : Bool :=
  let z := d.last lo base target k * target
  if lo then decide (unit*unit < z) else decide (z < unit*unit)

def val (x : ℕ) : ℝ := (x:ℝ)/(unit:ℝ)
def Data.beta (d : Data) : ℝ := (d.expN:ℝ)/100000

lemma unit_pos : 0 < (unit:ℝ) := by norm_num [unit]
lemma val_nn (x : ℕ) : 0 ≤ val x := div_nonneg (Nat.cast_nonneg _) unit_pos.le
lemma val_pos {x : ℕ} (h : 0 < x) : 0 < val x := div_pos (Nat.cast_pos.mpr h) unit_pos

lemma val_le {x y : ℕ} : val x ≤ val y ↔ x ≤ y := by
  unfold val
  rw [div_le_div_iff_of_pos_right unit_pos,Nat.cast_le]

lemma cast_div_lower (x y : ℕ) (hy : 0 < y) : (↑(x/y:ℕ) : ℝ) ≤ (x:ℝ)/y := by
  rw [le_div_iff₀ (Nat.cast_pos.mpr hy)]
  exact_mod_cast Nat.div_mul_le_self x y

lemma cast_div_upper (x y : ℕ) (hy : 0 < y) : (x:ℝ)/y ≤ (↑((y+x-1)/y:ℕ) : ℝ) := by
  have h := Nat.mod_lt (y+x-1) hy
  have h1 := Nat.div_add_mod (y+x-1) y
  have hle : x ≤ (y+x-1)/y*y := by rw [mul_comm]; omega
  rw [div_le_iff₀ (Nat.cast_pos.mpr hy)]
  exact_mod_cast hle

lemma div_lower (x y : ℕ) (hy : 0 < y) :
    val (divide true (unit*x) y) ≤ (x:ℝ) / y := by
  have h := cast_div_lower (unit*x) y hy
  rw [Nat.cast_mul] at h
  exact (div_le_iff₀ unit_pos).mpr (h.trans_eq (by ring))

lemma div_upper (x y : ℕ) (hy : 0 < y) :
    (x:ℝ) / y ≤ val (divide false (unit*x) y) := by
  have h := cast_div_upper (unit*x) y hy
  rw [Nat.cast_mul] at h
  exact (le_div_iff₀ unit_pos).mpr (le_trans (by ring_nf; exact le_rfl) h)

end Grid
end

-- SDM.NatPowers
section
namespace Grid

structure Exponent (d : Data) (g : ℝ) : Prop where
  pos : 0 < d.expN
  lt : d.expN < 100000
  eqn : g = 3+d.beta

lemma Exponent.bounds {d : Data} {g : ℝ} (h : Exponent d g) : 0 < d.beta ∧ d.beta < 1 := by
  have h1 : 0 < (d.expN:ℝ) := Nat.cast_pos.mpr h.pos
  have h2 : (d.expN:ℝ) < 100000 := by exact_mod_cast h.lt
  unfold Data.beta
  constructor <;> linarith

lemma Data.n_hom {d : Data} {g : ℝ} (h : Exponent d g) (x y : ℕ) (hy : 0 < y) :
    (d.polyN x y:ℝ) = (100000:ℝ)^2*y^2 * Pade.num d.beta ((x:ℝ)/y) := by
  have h1 := h.lt.le
  have h2 : d.expN ≤ 200000 := by omega
  have hp : 0 < (y:ℝ) := Nat.cast_pos.mpr hy
  simp only [Data.polyN,Nat.cast_add,Nat.cast_mul,Nat.cast_sub h1,Nat.cast_sub h2,
    Nat.cast_ofNat,Pade.num,Data.beta]
  field_simp
  ring

lemma Data.d_hom {d : Data} {g : ℝ} (h : Exponent d g) (x y : ℕ) (hy : 0 < y) :
    (d.polyD x y:ℝ) = (100000:ℝ)^2*y^2 * Pade.den d.beta ((x:ℝ)/y) := by
  have h2 : d.expN ≤ 200000 := by have := h.lt; omega
  have hp : 0 < (y:ℝ) := Nat.cast_pos.mpr hy
  simp only [Data.polyD,Nat.cast_add,Nat.cast_mul,Nat.cast_sub h2,Nat.cast_ofNat,
    Pade.den,Data.beta]
  field_simp
  ring

lemma Data.powerDen {d : Data} {g : ℝ} (h : Exponent d g) (lo : Bool) (x : ℕ) :
    0 < d.den lo x := by
  have hb := h.pos
  have hs : 0 < unit := by decide
  have ht : 0 < 200000-d.expN := by have := h.lt;omega
  cases lo <;> simp only [Data.den,Data.polyN,Data.polyD,ite_true,Bool.false_eq_true,ite_false] <;>
    positivity

def Data.power (d : Data) (lo : Bool) (x : ℕ) : ℝ :=
  (d.num lo x:ℝ)/(d.den lo x:ℝ)

lemma Data.upper_power {d : Data} {g : ℝ} (h : Exponent d g) (x : ℕ) :
    (val x)^g ≤ d.power false x := by
  have hs : 0 < unit := by decide
  have hn : 0 < g := by rw [h.eqn]; linarith [h.bounds.1]
  rcases Nat.eq_zero_or_pos x with rfl|hx
  · simp [val,Real.zero_rpow hn.ne',power,num]
  have he : d.power false x = val x ^ 3 * (Pade.num d.beta (val x)/Pade.den d.beta (val x)) := by
    simp only [power,num,den,Bool.false_eq_true,ite_false,Nat.cast_mul,n_hom h x unit hs,
      d_hom h x unit hs,val]
    have hp := unit_pos
    field_simp
  rw [he,h.eqn,Real.rpow_add (val_pos hx),Real.rpow_ofNat]
  exact mul_le_mul_of_nonneg_left (Pade.upper h.bounds.1 h.bounds.2 (val_pos hx))
    (pow_nonneg (val_nn x) _)

lemma Data.lower_power {d : Data} {g : ℝ} (h : Exponent d g) (x : ℕ) :
    d.power true x ≤ (val x)^g := by
  have hn : 0 < g := by rw [h.eqn]; linarith [h.bounds.1]
  rcases Nat.eq_zero_or_pos x with rfl|hx
  · simp [val,Real.zero_rpow hn.ne',power,num]
  have he : d.power true x =
      val x ^ 3 * (Pade.den d.beta (val x)⁻¹/Pade.num d.beta (val x)⁻¹) := by
    simp only [power,num,den,ite_true,Nat.cast_mul,n_hom h unit x hx,d_hom h unit x hx,
      val,inv_div]
    have hx' := Nat.cast_pos (α := ℝ) |>.mpr hx
    have hp := unit_pos
    field_simp
  rw [he,h.eqn,Real.rpow_add (val_pos hx),Real.rpow_ofNat]
  exact mul_le_mul_of_nonneg_left (Pade.lower h.bounds.1 h.bounds.2 (val_pos hx))
    (pow_nonneg (val_nn x) _)

end Grid
end

-- SDM.Response
section
namespace Grid

structure Profile (d : Data) {m : Model} (s : Scale m) : Prop where
  exponent : Exponent d m.γ
  rmin : val d.rlo ≤ s.ρ
  rmax : s.ρ ≤ val d.rhi
  low : val d.dlo ≤ m.e/s.A
  high : m.e/s.A ≤ val d.dhi
  edge : d.dhi ≤ unit
  lowerD : 1 ≤ d.dlo
  lowerR : 1/9 ≤ val d.rlo

def frac (δ r x : ℝ) := (δ+(1+r-δ)*x)/(1+r*x)

lemma frac_increasing {δ r x y : ℝ} (hδ : δ ≤ 1) (hr : 0 ≤ r) (hx : 0 ≤ x) (hy : x ≤ y) :
    frac δ r x ≤ frac δ r y := by
  have h := mul_nonneg (mul_nonneg (sub_nonneg.mpr hδ) (add_nonneg one_pos.le hr))
    (sub_nonneg.mpr hy)
  unfold frac
  rw [div_le_div_iff₀ (by positivity) (by have h0 := hx.trans hy; positivity)]
  linarith only [h]

lemma val_sub {u v : ℕ} (h : v ≤ unit) : val (unit+u-v) = 1+val u-val v := by
  have h1 : v ≤ unit+u := h.trans (Nat.le_add_right _ _)
  unfold val
  rw [Nat.cast_sub h1,Nat.cast_add]
  field_simp [unit_pos.ne']

lemma raw_ratio {b : ℕ} (h : 0 < b) (n w r a : ℕ) :
    (↑(n*b+w*a:ℕ):ℝ)/(↑(unit*b+r*a:ℕ):ℝ) =
      (val n + val w * (a/(b:ℝ))) / (1+val r * (a/(b:ℝ))) := by
  have hp := unit_pos
  have hb : (0:ℝ) < b := Nat.cast_pos.mpr h
  simp only [val,Nat.cast_add,Nat.cast_mul]
  field_simp

lemma Profile.edgeD {d : Data} {m : Model} {s : Scale m} (h : Profile d s) :
    val d.dhi ≤ 1 := by
  rw [val,div_le_iff₀ unit_pos,one_mul,Nat.cast_le]
  exact h.edge

lemma Profile.identity {m : Model} (s : Scale m) {x : ℝ} (hx : 0 ≤ x) :
    1+s.P x = frac (m.e/s.A) s.ρ (x^m.γ) := by
  rcases hx.eq_or_lt with rfl|hx
  · have hr := s.rest
    have he : m.secretion 0 = 0 := by simp [Model.secretion,hill,Real.zero_rpow m.hγ.ne']
    simp only [Scale.P,Model.J,mul_zero,he,zero_div,Real.zero_rpow m.hγ.ne',frac,
      add_zero,div_one]
    field_simp [s.posA.ne']
    linarith
  rw [s.P_formula hx,frac]
  have hb := s.posρ
  have h1 := Real.rpow_pos_of_pos hx m.γ
  have hA := s.posA
  field_simp
  ring

lemma Profile.bounded {d : Data} {m : Model} {s : Scale m} (h : Profile d s)
    {x : ℝ} (hx : 0 ≤ x) : val 1 ≤ 1+s.P x ∧ 1+s.P x ≤ 10 := by
  rw [Profile.identity s hx]
  have ht := Real.rpow_nonneg hx m.γ
  have hd := h.high.trans h.edgeD
  have hu := (val_le.mpr h.lowerD).trans h.low
  have hr := h.lowerR.trans h.rmin
  have hρ := s.posρ
  have hδ := div_pos m.he s.posA
  constructor
  · have hh := frac_increasing hd hρ.le le_rfl ht
    exact hu.trans (by simpa [frac] using hh)
  unfold frac
  rw [div_le_iff₀ (by positivity)]
  linarith only [hd,mul_le_mul_of_nonneg_right hr ht,mul_nonneg hδ.le ht]

lemma Profile.lower_F {d : Data} {m : Model} {s : Scale m} (h : Profile d s) (x : ℕ) :
    val (d.F true x) ≤ 1+s.P (val x) := by
  let a := d.num true x
  let b := d.den true x
  have hb : 0 < b := Data.powerDen h.exponent true x
  have hpos : 0 < unit*b+d.rhi*a := Nat.add_pos_left
    (Nat.mul_pos (by decide : 0 < unit) hb) _
  have he := div_lower (d.dlo*b+(unit+d.rlo-d.dhi)*a) _ hpos
  rw [raw_ratio hb,val_sub h.edge] at he
  apply le_trans he
  rw [Profile.identity s (val_nn x)]
  let t := (a:ℝ)/(b:ℝ)
  have ht : 0 ≤ t := by dsimp [t]; positivity
  apply le_trans _ (frac_increasing (h.high.trans h.edgeD) s.posρ.le ht (Data.lower_power h.exponent x))
  unfold frac
  have hρ := s.posρ
  have hd := h.high.trans h.edgeD
  have ha : 1+val d.rlo-val d.dhi ≤ 1+s.ρ-m.e/s.A := by linarith only [h.rmin,h.high]
  have hne : 0 ≤ 1+val d.rlo-val d.dhi := by linarith only [h.edgeD, val_nn d.rlo]
  exact div_le_div₀ (add_nonneg ((val_nn _).trans h.low) (mul_nonneg (hne.trans ha) ht))
    (add_le_add h.low (mul_le_mul_of_nonneg_right ha ht)) (by positivity)
    (add_le_add le_rfl (mul_le_mul_of_nonneg_right h.rmax ht))

lemma Profile.upper_F {d : Data} {m : Model} {s : Scale m} (h : Profile d s) (x : ℕ) :
    1+s.P (val x) ≤ val (d.F false x) := by
  let a := d.num false x
  let b := d.den false x
  have hb : 0 < b := Data.powerDen h.exponent false x
  have hpos : 0 < unit*b+d.rlo*a := Nat.add_pos_left
    (Nat.mul_pos (by decide : 0 < unit) hb) _
  have hδ := h.low.trans h.high
  have he := div_upper (d.dhi*b+(unit+d.rhi-d.dlo)*a) _ hpos
  rw [raw_ratio hb,val_sub ((val_le.mp hδ).trans h.edge)] at he
  apply le_trans _ he
  rw [Profile.identity s (val_nn x)]
  let t := (a:ℝ)/(b:ℝ)
  have ht : 0 ≤ t := by dsimp [t]; positivity
  apply le_trans (frac_increasing (h.high.trans h.edgeD) s.posρ.le
    (Real.rpow_nonneg (val_nn x) m.γ) (Data.upper_power h.exponent x))
  unfold frac
  have hρ := s.posρ
  have hδ₀ := div_pos m.he s.posA
  have ha : 1+s.ρ-m.e/s.A ≤ 1+val d.rhi-val d.dlo := by linarith only [h.rmax,h.low]
  have hne : 0 ≤ 1+s.ρ-m.e/s.A := by linarith only [h.high,h.edgeD,hρ]
  have hn := val_nn d.rlo
  exact div_le_div₀ (add_nonneg (val_nn d.dhi) (mul_nonneg (hne.trans ha) ht))
    (add_le_add h.high (mul_le_mul_of_nonneg_right ha ht))
    (add_pos_of_pos_of_nonneg one_pos (mul_nonneg hn ht)) (add_le_add le_rfl (mul_le_mul_of_nonneg_right h.rmin ht))

end Grid
end

-- SDM.FilterBounds
section
namespace Grid

def Data.step (d : Data) : ℝ := 1/(d.ticks:ℝ)

structure Valid (d : Data) {m : Model} (s : Scale m) : Prop extends Profile d s where
  tick : 10 < d.ticks
  tail_max : d.μhi ≤ unit
  tail_low : val d.μlo ≤ Real.exp (-(m.c/s.A)*d.step)
  tail_high : Real.exp (-(m.c/s.A)*d.step) ≤ val d.μhi

lemma val_min (x y : ℕ) : val (min x y) = min (val x) (val y) := by
  rcases le_total x y with h|h
  · rw [min_eq_left h,min_eq_left (val_le.mpr h)]
  rw [min_eq_right h,min_eq_right (val_le.mpr h)]

lemma val_max (x y : ℕ) : val (max x y) = max (val x) (val y) := by
  rcases le_total x y with h|h
  · rw [max_eq_right h,max_eq_right (val_le.mpr h)]
  rw [max_eq_left h,max_eq_left (val_le.mpr h)]

lemma val_clip (v : ℕ) : val (clip v) = min 10 (max (val 1) (val v)) := by
  rw [clip,val_min,val_max]
  have h : val (unit*10) = 10 := by norm_num [val,unit]
  rw [h]

lemma clip_bounds (v : ℕ) : val 1 ≤ val (clip v) ∧ val (clip v) ≤ 10 := by
  rw [val_clip]
  exact ⟨le_min (by norm_num [val,unit]) (le_max_left _ _),min_le_left _ _⟩

lemma clip_down (v : ℕ) {x : ℝ} (hx : val 1 ≤ x) (hv : val v ≤ x) :
    val (clip v) ≤ x := by
  rw [val_clip]
  exact (min_le_right _ _).trans (max_le hx hv)

lemma clip_up (v : ℕ) {x : ℝ} (hx : x ≤ 10) (hv : x ≤ val v) :
    x ≤ val (clip v) := by
  rw [val_clip]
  exact le_min hx (hv.trans (le_max_right _ _))

lemma weighted_sum (a b z y : ℕ) (ha : a ≤ unit) :
    (↑((unit-a)*z+b*y:ℕ):ℝ)/(unit:ℝ)/(unit:ℝ) =
    (1-val a)*val z+val b*val y := by
  rw [Nat.cast_add,Nat.cast_mul,Nat.cast_sub ha,Nat.cast_mul]
  unfold val
  field_simp [unit_pos.ne']

lemma Valid.tick_pos {d : Data} {m : Model} {s : Scale m} (h : Valid d s) :
    0 < d.step := one_div_pos.mpr (Nat.cast_pos.mpr (by have := h.tick; omega))

lemma Valid.mu_bounds {d : Data} {m : Model} {s : Scale m} (h : Valid d s) :
    0 ≤ Real.exp (-(m.c/s.A)*d.step) ∧ Real.exp (-(m.c/s.A)*d.step) ≤ 1 := by
  refine ⟨(Real.exp_pos _).le,h.tail_high.trans ?_⟩
  rw [val,div_le_iff₀ unit_pos,one_mul,Nat.cast_le]
  exact h.tail_max

lemma mix_down (d : Data) (z y : ℕ) (u t : ℝ)
    (hu : 0 ≤ u) (h₁ : 0 ≤ 1-u)
    (hl : val d.μlo ≤ u) (hr : u ≤ val d.μhi) (hmax : d.μhi ≤ unit)
    (ht : val 1 ≤ t) (hz : val z ≤ t) (hy : val 1 ≤ val y) :
    val (d.mix true z y) ≤ (1-u)*t+u*val y := by
  have hlo : val 1 ≤ (1-u)*t+u*val y := by
    linarith only [mul_le_mul_of_nonneg_left ht h₁, mul_le_mul_of_nonneg_left hy hu]
  let a := (unit-d.μhi)*z+d.μlo*y
  have hc : val (a/unit) ≤ (1-val d.μhi)*val z+val d.μlo*val y := by
    rw [← weighted_sum _ _ _ _ hmax]
    exact div_le_div_of_nonneg_right (cast_div_lower a unit (by decide)) unit_pos.le
  have h₀ := mul_le_mul (sub_le_sub (le_refl (1:ℝ)) hr) hz (val_nn z) h₁
  exact clip_down (a/unit) hlo (hc.trans
    (add_le_add h₀ (mul_le_mul_of_nonneg_right hl (val_nn y))))

lemma mix_up (d : Data) (z y : ℕ) (u t : ℝ)
    (hu : 0 ≤ u) (h₁ : 0 ≤ 1-u)
    (hl : val d.μlo ≤ u) (hr : u ≤ val d.μhi) (hmax : d.μhi ≤ unit)
    (ht₀ : 0 ≤ t) (ht : t ≤ 10) (hz : t ≤ val z) (hy : val y ≤ 10) :
    (1-u)*t+u*val y ≤ val (d.mix false z y) := by
  have hhi : (1-u)*t+u*val y ≤ 10 := by
    linarith only [mul_le_mul_of_nonneg_left ht h₁,mul_le_mul_of_nonneg_left hy hu]
  let a := (unit-d.μlo)*z+d.μhi*y
  have ha : d.μlo ≤ unit := (val_le.mp (hl.trans hr)).trans hmax
  have hc : (1-val d.μlo)*val z+val d.μhi*val y ≤ val ((unit+a-1)/unit) := by
    rw [← weighted_sum _ _ _ _ ha]
    exact div_le_div_of_nonneg_right (cast_div_upper a unit (by decide)) unit_pos.le
  have h₂ : 0 ≤ 1-val d.μlo := h₁.trans (sub_le_sub le_rfl hl)
  have h₀ := mul_le_mul (sub_le_sub (le_refl (1:ℝ)) hl) hz ht₀ h₂
  exact clip_up ((unit+a-1)/unit) hhi ((add_le_add h₀
    (mul_le_mul_of_nonneg_right hr (val_nn y))).trans hc)

lemma Valid.mix_lower {d : Data} {m : Model} {s : Scale m} (h : Valid d s)
    (x y : ℕ) (hy : val 1 ≤ val y) :
    val (d.mix true (d.F true x) y) ≤
    (1-Real.exp (-(m.c/s.A)*d.step)) * (1+s.P (val x)) +
       Real.exp (-(m.c/s.A)*d.step)*val y :=
  mix_down d _ y _ _ h.mu_bounds.1 (sub_nonneg.mpr h.mu_bounds.2) h.tail_low h.tail_high
    h.tail_max (h.toProfile.bounded (val_nn x)).1 (h.toProfile.lower_F x) hy

lemma Valid.mix_upper {d : Data} {m : Model} {s : Scale m} (h : Valid d s)
    (x y : ℕ) (hy : val y ≤ 10) :
    (1-Real.exp (-(m.c/s.A)*d.step)) * (1+s.P (val x)) +
       Real.exp (-(m.c/s.A)*d.step)*val y ≤ val (d.mix false (d.F false x) y) :=
  mix_up d _ y _ _ h.mu_bounds.1 (sub_nonneg.mpr h.mu_bounds.2) h.tail_low h.tail_high
    h.tail_max ((val_nn 1).trans (h.toProfile.bounded (val_nn x)).1)
      (h.toProfile.bounded (val_nn x)).2 (h.toProfile.upper_F x) hy

lemma Data.weight_bounds (d : Data) (lo : Bool) (a : ℕ) (x : ℕ → ℕ) (j : ℕ) :
    val 1 ≤ val (d.weight lo a x j) ∧ val (d.weight lo a x j) ≤ 10 := by
  unfold weight
  cases 2*d.n-j with
  | zero => rw [aux]; exact clip_bounds _
  | succ k => rw [aux]; unfold mix; exact clip_bounds _

lemma Data.tail_eq (d : Data) (lo : Bool) (a : ℕ) (x : ℕ → ℕ) {j : ℕ}
    (hj : 2*d.n ≤ j) : d.weight lo a x j = clip (d.F lo a) := by
  rw [weight,Nat.sub_eq_zero_of_le hj,aux]

lemma Data.weight_eq (d : Data) (lo : Bool) (a : ℕ) (x : ℕ → ℕ) {j : ℕ}
    (hj : j < 2*d.n) :
    d.weight lo a x j = d.mix lo (d.F lo (x (j+d.n+1))) (d.weight lo a x (j+1)) := by
  unfold weight
  rw [show 2*d.n-j=2*d.n-(j+1)+1 by omega,aux]
  rw [show 3*d.n-(2*d.n-(j+1))=j+d.n+1 by omega]

end Grid
end

-- SDM.Cell
section
namespace Grid

lemma Data.den_pos {d : Data} (h : 10 < d.ticks) {a : ℕ} (ha : val a ≤ 10) :
    a < d.ticks*unit ∧ 0 < 1-d.step*val a := by
  have ht : (10:ℝ) < d.ticks := by exact_mod_cast h
  have hc := ha.trans_lt ht
  have h1 : 0 < (d.ticks:ℝ) := by linarith
  constructor
  · have h' : (a:ℝ) < d.ticks*(unit:ℝ) := (div_lt_iff₀ unit_pos).mp hc
    exact_mod_cast h'
  unfold step
  rw [sub_pos,one_div,inv_mul_lt_iff₀ h1,mul_one]
  exact hc

lemma Data.bound_real {d : Data} (h : 10 < d.ticks) {a : ℕ} (ha : val a ≤ 10) (x : ℕ) :
    (val x - d.step)/(1-d.step*val a) =
      (((d.ticks:ℝ)*x-unit)/(↑(d.ticks*unit-a:ℕ):ℝ)) := by
  have hu := unit_pos
  have ht : (10:ℝ) < d.ticks := by exact_mod_cast h
  have ht' : 0 < (d.ticks:ℝ) := by linarith
  have hl := Data.den_pos (d := d) h ha
  rw [Nat.cast_sub hl.1.le,Nat.cast_mul]
  unfold val step
  field_simp

lemma Data.raw_down {d : Data} (h : 10 < d.ticks) {a : ℕ} (ha : val a ≤ 10) (x : ℕ)
    (hx : unit ≤ d.ticks*x) :
    val (divide true ((d.ticks*x-unit)*unit) (d.ticks*unit-a)) ≤
      (val x-d.step)/(1-d.step*val a) := by
  have hl := Data.den_pos (d := d) h ha
  have H := div_lower (d.ticks*x-unit) _ (Nat.sub_pos_of_lt hl.1)
  rw [mul_comm unit,Nat.cast_sub hx,Nat.cast_mul] at H
  rw [Data.bound_real h ha]
  exact H

lemma Data.raw_up {d : Data} (h : 10 < d.ticks) {a : ℕ} (ha : val a ≤ 10) (x : ℕ) :
    (val x-d.step)/(1-d.step*val a) ≤
      val (divide false ((d.ticks*x-unit)*unit) (d.ticks*unit-a)) := by
  have hl := Data.den_pos (d := d) h ha
  have H := div_upper (d.ticks*x-unit) _ (Nat.sub_pos_of_lt hl.1)
  rw [mul_comm unit] at H
  rw [Data.bound_real h ha]
  apply le_trans _ H
  apply div_le_div_of_nonneg_right _ (Nat.cast_nonneg _)
  rcases le_total unit (d.ticks*x) with hx|hx
  · rw [Nat.cast_sub hx,Nat.cast_mul]
  exact le_trans (sub_nonpos.mpr (by exact_mod_cast hx)) (Nat.cast_nonneg _)

lemma Data.cell_down {d : Data} (h : 10 < d.ticks) {a : ℕ} (ha : val a ≤ 10) (b x : ℕ) :
    val (d.advance true b x a) ≤
      min (val x) (max (val b) ((val x-d.step)/(1-d.step*val a))) := by
  simp only [advance,ite_true,val_min,val_max]
  apply min_le_min le_rfl
  rcases le_total unit (d.ticks*x) with hx|hx
  · exact max_le_max le_rfl (Data.raw_down h ha x hx)
  rw [Nat.sub_eq_zero_of_le hx,zero_mul]
  have hz : val (divide true 0 (d.ticks*unit-a)) = 0 := by simp [val,divide]
  rw [hz,max_eq_left (val_nn b)]
  exact le_max_left _ _

lemma Data.cell_up {d : Data} (h : 10 < d.ticks) {a : ℕ} (ha : val a ≤ 10) (b x : ℕ) :
    max (val x) (min (val b) ((val x-d.step)/(1-d.step*val a))) ≤
      val (d.advance false b x a) := by
  simp only [advance,Bool.false_eq_true,ite_false,val_max,val_min]
  exact max_le_max le_rfl (min_le_min le_rfl (Data.raw_up h ha x))

end Grid
end

-- SDM.GridPass
section
namespace Grid
open Envelope

lemma Data.start (d : Data) (lo : Bool) (b z k : ℕ) : d.row lo b z k 0 = z := by
  cases k <;> rfl

lemma Data.successor (d : Data) (lo : Bool) (b z i j : ℕ) :
    d.row lo b z (i+1) (j+1) =
      d.advance lo b (d.row lo b z (i+1) j) (d.weight lo b (d.row lo b z i) (j+1)) := by
  rw [row,next]

lemma Data.wpos (d : Data) (lo : Bool) (a : ℕ) (x : ℕ → ℕ) (j : ℕ) :
    0 < val (d.weight lo a x j) :=
  (val_pos Nat.one_pos).trans_le (d.weight_bounds lo a x j).1

lemma acceptance_high {d : Data} {b z k : ℕ} (h : d.accept true b z k = true) :
    1 < val (d.last true b z k) * val z := by
  have hh : unit*unit < d.last true b z k * z := of_decide_eq_true h
  unfold val
  rw [div_mul_div_comm,lt_div_iff₀ (mul_pos unit_pos unit_pos),one_mul]
  exact_mod_cast hh

lemma acceptance_low {d : Data} {b z k : ℕ} (h : d.accept false b z k = true) :
    val (d.last false b z k) * val z < 1 := by
  have hh : d.last false b z k * z < unit*unit := of_decide_eq_true h
  unfold val
  rw [div_mul_div_comm,div_lt_iff₀ (mul_pos unit_pos unit_pos),one_mul]
  exact_mod_cast hh

def Valid.high_pass {d : Data} {m : Model} {s : Scale m}
    (hd : Valid d s) {b z k : ℕ} (h : d.accept true b z k = true) :
    Pass s.P (m.c/s.A) (d.n*d.step) 1 (val b) (val z) where
  n := d.n
  rounds := k
  h := d.step
  L i j := val (d.row true b z i j)
  Y i j := val (d.weight true b (d.row true b z i) j) - 1
  step_pos := hd.tick_pos
  delay := le_rfl
  init j hj _ := by simp only [Data.row,if_neg hj.ne',le_refl]
  start i _ := by rw [Data.start]
  tail i j _ hj _ := by
    rw [Data.tail_eq _ _ _ _ hj,one_mul,one_mul,sub_le_iff_le_add,add_comm]
    exact clip_down _ (hd.toProfile.bounded (val_nn b)).1 (hd.toProfile.lower_F b)
  filter i j _ hj := by
    let x := d.row true b z i
    have hy := (d.weight_bounds true b x (j+1)).1
    have h' := hd.mix_lower (x (j+d.n+1)) _ hy
    rw [Data.weight_eq _ _ _ _ hj,one_mul,one_mul]
    dsimp only [x] at h'
    linarith only [h']
  pos i j _ _ _ := by
    rw [one_mul,add_sub_cancel]
    exact d.wpos _ _ _ _
  den i j _ _ _ := by
    rw [one_mul,add_sub_cancel]
    exact (Data.den_pos hd.tick (d.weight_bounds _ _ _ _).2).2
  refineCell i j _ _ := by
    rw [Data.successor,mul_one,one_mul,add_sub_cancel]
    exact Data.cell_down hd.tick (d.weight_bounds _ _ _ _).2 _ _
  last_pos := by
    rw [one_mul,add_sub_cancel]
    exact d.wpos _ _ _ _
  exclude := by
    rw [one_mul,add_sub_cancel]
    exact acceptance_high h

lemma neg_cell {a b x h y z : ℝ} (he : max x (min b ((x-h)/(1-h*y))) ≤ a)
    (hz : z = 1-y) :
    -a ≤ min (-x) (max (-b) ((-x-h*(-1))/(1-h*(1+(-1)*z)))) := by
  rw [hz,neg_one_mul,← sub_eq_add_neg,sub_sub_cancel,mul_neg_one,sub_neg_eq_add,
    show -x+h = -(x-h) by ring,neg_div]
  simp only [le_min_iff, le_max_iff, neg_le_neg_iff]
  simpa only [max_le_iff,min_le_iff] using he

def Valid.low_pass {d : Data} {m : Model} {s : Scale m}
    (hd : Valid d s) {b z k : ℕ} (h : d.accept false b z k = true) :
    Pass s.P (m.c/s.A) (d.n*d.step) (-1) (-val b) (-val z) where
  n := d.n
  rounds := k
  h := d.step
  L i j := -val (d.row false b z i j)
  Y i j := 1 - val (d.weight false b (d.row false b z i) j)
  step_pos := hd.tick_pos
  delay := le_rfl
  init j hj _ := by simp only [Data.row,if_neg hj.ne',le_refl]
  start i _ := by rw [Data.start]
  tail i j _ hj _ := by
    have h' := clip_up _ (hd.toProfile.bounded (val_nn b)).2 (hd.toProfile.upper_F b)
    rw [Data.tail_eq _ _ _ _ hj,neg_one_mul,neg_one_mul,neg_neg]
    linarith only [h']
  filter i j _ hj := by
    let x := d.row false b z i
    have hy := (d.weight_bounds false b x (j+1)).2
    have h' := hd.mix_upper (x (j+d.n+1)) _ hy
    rw [Data.weight_eq _ _ _ _ hj,neg_one_mul,neg_one_mul,neg_neg]
    dsimp only [x] at h'
    linarith only [h']
  pos i j _ _ _ := by
    rw [neg_one_mul,← sub_eq_add_neg,sub_sub_cancel]
    exact d.wpos _ _ _ _
  den i j _ _ _ := by
    rw [neg_one_mul,← sub_eq_add_neg,sub_sub_cancel]
    exact (Data.den_pos hd.tick (d.weight_bounds _ _ _ _).2).2
  refineCell i j _ _ := by
    rw [Data.successor]
    exact neg_cell (Data.cell_up hd.tick (d.weight_bounds _ _ _ _).2 _ _) rfl
  last_pos := by
    rw [neg_one_mul,← sub_eq_add_neg,sub_sub_cancel]
    exact d.wpos _ _ _ _
  exclude := by
    rw [neg_one_mul,← sub_eq_add_neg,sub_sub_cancel,mul_neg,neg_lt_neg_iff]
    exact acceptance_low h

end Grid
end

-- SDM.Grids
section
namespace Grid

def gridG7 : Data :=
  ⟨31137, 5833331069, 5833352257, 707776, 707783, 6344438528, 6344445155, 28, 30⟩

def gridG27 : Data :=
  ⟨20000, 1395679604, 1395679628, 175110696, 175110703, 8261079241, 8261079267, 165, 120⟩

def gridM27 : Data :=
  ⟨20000, 1395679604, 1395679628, 175110696, 175110703, 7508534526, 7508534557, 110, 72⟩

def gridS27 : Data :=
  ⟨20000, 1395679604, 1395679628, 175110696, 175110703, 5454454795, 5454454841, 52, 31⟩

def gridS7 : Data :=
  ⟨31137, 5833331069, 5833352257, 707776, 707783, 7898365219, 7898369499, 54, 45⟩

end Grid
end

-- SDM.Brackets
section
lemma Scale.fixed_scalar {m : Model} (s : Scale m) : m.H s.E.1 = s.E.1 := by
  have h : m.secretion s.E.1 = m.c*s.E.2 := sub_eq_zero.mp s.eqm.2.2.2
  rw [Model.H,Model.drain,Model.J,h,mul_div_cancel_left₀ _ m.hc.ne',← s.rest,Scale.A,
    div_div_cancel₀ m.hb.ne']

lemma Scale.bracket {m : Model} (s : Scale m) {lo hi : ℝ}
    (hl : lo ≤ m.H lo) (hh : m.H hi ≤ hi) :
    lo ≤ s.E.1 ∧ s.E.1 ≤ hi := by
  constructor
  · by_contra! h
    exact h.not_ge (hl.trans ((m.Hanti h.le).trans_eq s.fixed_scalar))
  by_contra! h
  exact h.not_ge (s.fixed_scalar.symm.trans_le ((m.Hanti h.le).trans hh))

lemma Scale.rho_relation {m : Model} (s : Scale m) :
    (s.A-m.e)*m.c = (m.a*m.d)*(s.ρ/(1+s.ρ)) := by
  have h : m.secretion s.E.1 = m.c*s.E.2 := sub_eq_zero.mp s.eqm.2.2.2
  rw [m.ratio_secretion s.eqm.1] at h
  rw [s.rest]
  unfold Scale.ρ
  linarith only [congrArg (fun x => m.a*x) h]

lemma Scale.rho_bounds {m : Model} (s : Scale m) {l u r R : ℝ}
    (hlo : 0 < l) (h : l ≤ s.E.1 ∧ s.E.1 ≤ u) (hr : 0 ≤ r) (hR : 0 ≤ R)
    (h₁ : m.a*m.d*(r/(1+r)) ≤ (m.b/u-m.e)*m.c)
    (h₂ : (m.b/l-m.e)*m.c ≤ m.a*m.d*(R/(1+R))) :
    r ≤ s.ρ ∧ s.ρ ≤ R := by
  have hmin : m.b/u ≤ s.A := div_le_div_of_nonneg_left m.hb.le s.eqm.1 h.2
  have hmax : s.A ≤ m.b/l := div_le_div_of_nonneg_left m.hb.le hlo h.1
  have hlow := h₁.trans (mul_le_mul_of_nonneg_right
    (sub_le_sub hmin (le_refl m.e)) m.hc.le)
  have hhigh := (mul_le_mul_of_nonneg_right (sub_le_sub hmax (le_refl m.e)) m.hc.le).trans h₂
  have hp := s.posρ
  rw [s.rho_relation,mul_le_mul_iff_right₀ (mul_pos m.ha m.hd),
    div_le_div_iff₀ (by positivity) (by positivity)] at hlow hhigh
  constructor <;> linarith only [hlow,hhigh]

namespace Grid

lemma basal7 (s : Scale subject7) :
    872117/10000 ≤ s.E.1 ∧ s.E.1 ≤ 872119/10000 := by
  have h1 : ((872117/10000:ℝ)/subject7.α)^subject7.γ ≤ 583335/1000000 := by
    let x := (872117/10000:ℝ)/subject7.α
    have hx : 0 < x := by norm_num [x,subject7]
    have hh := Pade.upper (b := 31137/100000) (by norm_num) (by norm_num) hx
    rw [show subject7.γ = 3+(31137/100000:ℝ) by norm_num [subject7],
      Real.rpow_add hx,Real.rpow_ofNat]
    apply (mul_le_mul_of_nonneg_left hh (pow_nonneg hx.le 3)).trans
    norm_num [x,subject7,Pade.num,Pade.den]
  have h2 : 5833332/10000000 ≤ ((872119/10000:ℝ)/subject7.α)^subject7.γ := by
    let x := (872119/10000:ℝ)/subject7.α
    have hx : 0 < x := by norm_num [x,subject7]
    have hh := Pade.lower (b := 31137/100000) (by norm_num) (by norm_num) hx
    rw [show subject7.γ = 3+(31137/100000:ℝ) by norm_num [subject7],
      Real.rpow_add hx,Real.rpow_ofNat]
    apply le_trans _ (mul_le_mul_of_nonneg_left hh (pow_nonneg hx.le 3))
    norm_num [x,subject7,Pade.num,Pade.den]
  apply s.bracket
  · have h := subject7.secretion_upper (by norm_num) h1
    rw [Model.H,le_div_iff₀ (subject7.drain_pos _)]
    dsimp only [Model.drain,Model.J,subject7] at h ⊢
    linarith only [h]
  have h := subject7.secretion_lower (by norm_num) (by norm_num) h2
  rw [Model.H,div_le_iff₀ (subject7.drain_pos _)]
  dsimp only [Model.drain,Model.J,subject7] at h ⊢
  linarith only [h]

lemma fifth_power {z : ℝ} (hz : 0 < z) : (z^subject27.γ)^5 = z^16 := by
  rw [← Real.rpow_mul_natCast hz.le,show subject27.γ * ((5:ℕ):ℝ) = ((16:ℕ):ℝ)
    by norm_num [subject27],Real.rpow_natCast]

lemma basal27 (s : Scale subject27) :
    86470013/1000000 ≤ s.E.1 ∧ s.E.1 ≤ 86470014/1000000 := by
  have h1 : ((86470013/1000000:ℝ)/subject27.α)^subject27.γ ≤ 139567962/1000000000 := by
    rw [← pow_le_pow_iff_left₀ (Real.rpow_nonneg (by norm_num [subject27]) _) (by norm_num)
      (show 5 ≠ (0:ℕ) by norm_num),fifth_power (by norm_num [subject27])]
    norm_num [subject27]
  have h2 : 139567961/1000000000 ≤ ((86470014/1000000:ℝ)/subject27.α)^subject27.γ := by
    rw [← pow_le_pow_iff_left₀ (by norm_num) (Real.rpow_nonneg (by norm_num [subject27]) _)
      (show 5 ≠ (0:ℕ) by norm_num),fifth_power (by norm_num [subject27])]
    norm_num [subject27]
  apply s.bracket
  · have h := subject27.secretion_upper (by norm_num) h1
    rw [Model.H,le_div_iff₀ (subject27.drain_pos _)]
    dsimp only [Model.drain,Model.J,subject27] at h ⊢
    linarith only [h]
  have h := subject27.secretion_lower (by norm_num) (by norm_num) h2
  rw [Model.H,div_le_iff₀ (subject27.drain_pos _)]
  dsimp only [Model.drain,Model.J,subject27] at h ⊢
  linarith only [h]

end Grid
end

-- SDM.GridInputs
section
namespace Grid

lemma profile_of_bracket {m : Model} (s : Scale m) (d : Data)
    {l u : ℝ} (hl : 0 < l) (h : l ≤ s.E.1 ∧ s.E.1 ≤ u)
    (ex : Exponent d m.γ)
    (r₁ : m.a*m.d*(val d.rlo/(1+val d.rlo)) ≤ (m.b/u-m.e)*m.c)
    (r₂ : (m.b/l-m.e)*m.c ≤ m.a*m.d*(val d.rhi/(1+val d.rhi)))
    (d₁ : val d.dlo ≤ m.e*l/m.b) (d₂ : m.e*u/m.b ≤ val d.dhi)
    (h₁ : d.dhi ≤ unit) (h₂ : 1 ≤ d.dlo) (h₃ : 1/9 ≤ val d.rlo) :
    Profile d s := by
  have hr := s.rho_bounds hl h (val_nn _) (val_nn _) r₁ r₂
  refine ⟨ex,hr.1,hr.2,?_,?_,h₁,h₂,h₃⟩
  · rw [Scale.A,div_div_eq_mul_div]
    exact d₁.trans (div_le_div_of_nonneg_right (mul_le_mul_of_nonneg_left h.1 m.he.le) m.hb.le)
  rw [Scale.A,div_div_eq_mul_div]
  exact (div_le_div_of_nonneg_right (mul_le_mul_of_nonneg_left h.2 m.he.le) m.hb.le).trans d₂

def series (x : ℝ) : ℝ := ∑ i ∈ Finset.range 14, x^i/(i.factorial:ℝ)
def err (x : ℝ) : ℝ :=
  |x|^14 * (((14:ℕ).succ:ℝ)/(((14:ℕ).factorial:ℝ)*14))

lemma series_bound {x : ℝ} (h : |x| ≤ 1) :
    series x - err x ≤ Real.exp x ∧ Real.exp x ≤ series x + err x := by
  have he : |Real.exp x-series x| ≤ err x :=
    Real.exp_bound h (show 0 < (14:ℕ) by decide)
  rw [abs_le] at he
  constructor <;> linarith

lemma valid_of_exp {m : Model} {s : Scale m} {d : Data} (hp : Profile d s)
    (h₁ : 10 < d.ticks) (h₂ : d.μhi ≤ unit)
    {l u : ℝ} (h : l ≤ s.E.1 ∧ s.E.1 ≤ u)
    {x y : ℝ} (hx : x = -(m.c*u/m.b)*d.step) (hy : y = -(m.c*l/m.b)*d.step)
    (hxl : |x| ≤ 1) (hyl : |y| ≤ 1)
    (hl : val d.μlo ≤ series x - err x) (hu : series y + err y ≤ val d.μhi) :
    Valid d s := by
  have he : m.c/s.A = m.c*s.E.1/m.b := div_div_eq_mul_div _ _ _
  have hn : 0 ≤ d.step := by unfold Data.step; positivity
  refine ⟨hp,h₁,h₂,?_,?_⟩
  · apply (hl.trans (series_bound hxl).1).trans
    rw [Real.exp_le_exp,hx,he]
    exact mul_le_mul_of_nonneg_right
      (neg_le_neg (div_le_div_of_nonneg_right
        (mul_le_mul_of_nonneg_left h.2 m.hc.le) m.hb.le)) hn
  apply le_trans _ ((series_bound hyl).2.trans hu)
  rw [Real.exp_le_exp,hy,he]
  exact mul_le_mul_of_nonneg_right
    (neg_le_neg (div_le_div_of_nonneg_right
      (mul_le_mul_of_nonneg_left h.1 m.hc.le) m.hb.le)) hn

lemma profile7 (s : Scale subject7) : Profile gridG7 s := by
  apply profile_of_bracket s gridG7 (by norm_num) (basal7 s)
  · constructor <;> norm_num [gridG7,Data.beta,subject7]
  all_goals norm_num [gridG7,subject7,val,unit]

lemma profile27 (s : Scale subject27) : Profile gridG27 s := by
  apply profile_of_bracket s gridG27 (by norm_num) (basal27 s)
  · constructor <;> norm_num [gridG27,Data.beta,subject27]
  all_goals norm_num [gridG27,subject27,val,unit]

end Grid
end

-- SDM.Parameters
section
namespace Grid

set_option maxHeartbeats 1800000 in
lemma validG7 (s : Scale subject7) : Valid gridG7 s := by
  have hp : Profile gridG7 s := by
    apply profile_of_bracket s gridG7 (by norm_num) (basal7 s)
    · constructor <;> norm_num [gridG7,Data.beta,subject7]
    all_goals norm_num [gridG7,subject7,val,unit]
  apply valid_of_exp hp (by decide) (by decide) (basal7 s) rfl rfl
  all_goals norm_num [subject7,gridG7,Data.step,val,unit,series,err,Finset.sum_range_succ,Nat.factorial]

set_option maxHeartbeats 1800000 in
lemma validG27 (s : Scale subject27) : Valid gridG27 s := by
  have hp : Profile gridG27 s := by
    apply profile_of_bracket s gridG27 (by norm_num) (basal27 s)
    · constructor <;> norm_num [gridG27,Data.beta,subject27]
    all_goals norm_num [gridG27,subject27,val,unit]
  apply valid_of_exp hp (by decide) (by decide) (basal27 s) rfl rfl
  all_goals norm_num [subject27,gridG27,Data.step,val,unit,series,err,Finset.sum_range_succ,Nat.factorial]

set_option maxHeartbeats 1800000 in
lemma validM27 (s : Scale subject27) : Valid gridM27 s := by
  have hp : Profile gridM27 s := by
    apply profile_of_bracket s gridM27 (by norm_num) (basal27 s)
    · constructor <;> norm_num [gridM27,Data.beta,subject27]
    all_goals norm_num [gridM27,subject27,val,unit]
  apply valid_of_exp hp (by decide) (by decide) (basal27 s) rfl rfl
  all_goals norm_num [subject27,gridM27,Data.step,val,unit,series,err,Finset.sum_range_succ,Nat.factorial]

set_option maxHeartbeats 1800000 in
lemma validS27 (s : Scale subject27) : Valid gridS27 s := by
  have hp : Profile gridS27 s := by
    apply profile_of_bracket s gridS27 (by norm_num) (basal27 s)
    · constructor <;> norm_num [gridS27,Data.beta,subject27]
    all_goals norm_num [gridS27,subject27,val,unit]
  apply valid_of_exp hp (by decide) (by decide) (basal27 s) rfl rfl
  all_goals norm_num [subject27,gridS27,Data.step,val,unit,series,err,Finset.sum_range_succ,Nat.factorial]

end Grid
end

-- SDM.Chain
section
namespace Grid
open Envelope

abbrev Schedule := List (ℕ × ℕ)

def Data.steps (d : Data) : Bool → ℕ → Schedule → Bool
  | _,_,[] => true
  | high,b,(z,k)::xs => d.accept high b z k && d.steps (!high) z xs

def endpoints : Bool → ℕ → ℕ → Schedule → ℕ × ℕ
  | _,l,u,[] => (l,u)
  | true,l,_,(z,_)::xs => endpoints false l z xs
  | false,_,u,(z,_)::xs => endpoints true z u xs

lemma Valid.run {d : Data} {m : Model} {s : Scale m} (hd : Valid d s)
    {b l u : ℕ} (h : Squeeze s.P (m.c/s.A) (d.n*d.step) (val b) (val l) (val u))
    (high : Bool) (xs : Schedule)
    (ht : d.steps high (if high then l else u) xs = true) :
    Squeeze s.P (m.c/s.A) (d.n*d.step) (val b) (val (endpoints high l u xs).1)
      (val (endpoints high l u xs).2) := by
  induction xs generalizing l u high with
  | nil => cases high <;> exact h
  | cons e xs ih =>
    obtain ⟨z,k⟩ := e
    rw [Data.steps,Bool.and_eq_true] at ht
    cases high
    · exact ih (Squeeze.lower h (hd.low_pass ht.1)) true ht.2
    exact ih (Squeeze.upper h (hd.high_pass ht.1)) false ht.2

lemma Valid.chain {d : Data} {m : Model} {s : Scale m} (hd : Valid d s)
    (b z k : ℕ) (xs : Schedule) (h : d.steps true b ((z,k)::xs) = true) :
    Squeeze s.P (m.c/s.A) (d.n*d.step) (val b)
      (val (endpoints false b z xs).1) (val (endpoints false b z xs).2) := by
  rw [Data.steps,Bool.and_eq_true] at h
  exact hd.run (Squeeze.first (hd.high_pass h.1)) false xs h.2

end Grid
end

-- SDM.TableG7
section
namespace Grid
open Envelope

def scheduleG7 : Schedule :=
  [(5463080000,3),(16242210000,3),(5803540000,3),(15860020000,3),(5900000000,2),(16100000000,2)]

set_option maxHeartbeats 120000000 in
set_option maxRecDepth 100000 in
theorem chainG7 {m : Model} {s : Scale m} (hd : Valid gridG7 s) :
    Squeeze s.P (m.c/s.A) (gridG7.n*gridG7.step) (val 3600000000)
      (val 5900000000) (val 16100000000) := by
  exact hd.chain 3600000000 17638570000 3 scheduleG7 (by decide +kernel)

end Grid
end

-- SDM.TableG27
section
namespace Grid
open Envelope

def scheduleG27 : Schedule :=
  [(5494860000,13),(13730480000,13),(5965010000,13),(13525730000,13),(6150650000,13),(13432490000,13),
   (6237020000,13),(13386700000,13),(6279940000,13),(13363430000,13),(6300000000,11),(13370000000,10)]

set_option maxHeartbeats 120000000 in
set_option maxRecDepth 100000 in
theorem chainG27 {m : Model} {s : Scale m} (hd : Valid gridG27 s) :
    Squeeze s.P (m.c/s.A) (gridG27.n*gridG27.step) (val 1200000000)
      (val 6300000000) (val 13370000000) := by
  exact hd.chain 1200000000 14281240000 13 scheduleG27 (by decide +kernel)

end Grid
end

-- SDM.TableM27
section
namespace Grid
open Envelope

def scheduleM27 : Schedule :=
  [(6179040000,9),(13028330000,9),(6830760000,9),(12694880000,9),(7154510000,9),(12498250000,9),
   (7350340000,9),(12369560000,9),(7480440000,9),(12279830000,9),(7571830000,9),(12214840000,9),
   (7638510000,9),(12166470000,9),(7688350000,9),(12129730000,9),(7726240000,9),(12101660000,9),
   (7755300000,9),(12079880000,9),(7777980000,9),(12062710000,9),(7795770000,9),(12049230000,9),
   (7800000000,6),(12038400000,12)]

set_option maxHeartbeats 120000000 in
set_option maxRecDepth 100000 in
theorem chainM27 {m : Model} {s : Scale m} (hd : Valid gridM27 s) :
    Squeeze s.P (m.c/s.A) (gridM27.n*gridM27.step) (val 1200000000)
      (val 7800000000) (val 12038400000) := by
  exact hd.chain 1200000000 13741010000 9 scheduleM27 (by decide +kernel)

end Grid
end

-- SDM.TableS27
section
namespace Grid
open Envelope

def scheduleS27 : Schedule :=
  [(6663850000,8),(12544220000,8),(7432640000,8),(12120680000,8),(7850370000,8),(11845210000,8),
   (8127130000,8),(11645810000,8),(8329620000,8),(11491640000,8),(8487010000,8),(11367020000,8),
   (8614530000,8),(11263440000,8),(8720730000,8),(11175180000,8),(8811170000,8),(11098750000,8),
   (8889400000,8),(11031720000,8),(8958110000,8),(10972090000,8),(9019220000,8),(10918550000,8),
   (9074090000,8),(10869990000,8),(9123790000,8),(10825680000,8),(9169150000,8),(10785060000,8),
   (9210570000,8),(10747760000,8),(9248730000,8),(10713050000,8),(9284180000,8),(10680740000,8),
   (9317040000,8),(10650650000,8),(9347600000,8),(10622580000,8),(9376250000,8),(10596180000,8),
   (9403000000,8),(10571440000,8),(9428130000,8),(10547990000,8),(9451890000,8),(10525840000,8),
   (9474440000,8),(10504790000,8),(9495760000,8),(10484850000,8),(9515860000,8),(10466010000,8),
   (9534870000,8),(10448110000,8),(9553070000,8),(10430930000,8),(9570310000,8),(10414690000,8),
   (9586750000,8),(10399180000,8),(9602360000,8),(10384410000,8),(9617170000,8),(10370380000,8),
   (9631290000,8),(10356900000,8),(9644870000,8),(10343970000,8),(9657910000,8),(10340000000,4),
   (9660000000,6)]

set_option maxHeartbeats 120000000 in
set_option maxRecDepth 100000 in
theorem chainS27 {m : Model} {s : Scale m} (hd : Valid gridS27 s) :
    Squeeze s.P (m.c/s.A) (gridS27.n*gridS27.step) (val 1200000000)
      (val 9660000000) (val 10340000000) := by
  exact hd.chain 1200000000 13363250000 8 scheduleS27 (by decide +kernel)

end Grid
end

-- SDM.RangeInstances
section
namespace Grid

lemma start7 (s : Scale subject7) :
    s.E.1 * val 3600000000 ≤ subject7.b/(subject7.e+subject7.a*(subject7.d/subject7.c)) := by
  apply (mul_le_mul_of_nonneg_right (basal7 s).2 (val_nn _)).trans
  norm_num [val,unit,subject7]

lemma start27 (s : Scale subject27) :
    s.E.1 * val 1200000000 ≤ subject27.b/(subject27.e+subject27.a*(subject27.d/subject27.c)) := by
  apply (mul_le_mul_of_nonneg_right (basal27 s).2 (val_nn _)).trans
  norm_num [val,unit,subject27]

theorem range7 (s : Scale subject7) {τ : ℝ} (ht : s.A * τ ≤ 1067/1000) :
    s.RangeData τ (59/100) (161/100) := by
  have h := chainG7 (validG7 s)
  rw [show val 5900000000 = 59/100 by norm_num [val,unit],
      show val 16100000000 = 161/100 by norm_num [val,unit]] at h
  exact ⟨_,_,start7 s,ht.trans (by norm_num [gridG7, Data.step]),h⟩

theorem range27 (s : Scale subject27) {τ : ℝ} (ht : s.A * τ ≤ 727/1000) :
    s.RangeData τ (63/100) (1337/1000) := by
  have h := chainG27 (validG27 s)
  rw [show val 6300000000 = 63/100 by norm_num [val,unit],
      show val 13370000000 = 1337/1000 by norm_num [val,unit]] at h
  exact ⟨_,_,start27 s,ht.trans (by norm_num [gridG27,Data.step]),h⟩

theorem middle27 (s : Scale subject27) {τ : ℝ} (ht : s.A * τ ≤ 6543/10000) :
    s.RangeData τ (78/100) (120384/100000) := by
  have h := chainM27 (validM27 s)
  rw [show val 7800000000 = 78/100 by norm_num [val,unit],
      show val 12038400000 = 120384/100000 by norm_num [val,unit]] at h
  exact ⟨_,_,start27 s,ht.trans (by norm_num [gridM27,Data.step]),h⟩

theorem short27 (s : Scale subject27) {τ : ℝ} (ht : s.A * τ ≤ 59614/100000) :
    s.RangeData τ (966/1000) (1034/1000) := by
  have h := chainS27 (validS27 s)
  rw [show val 9660000000 = 966/1000 by norm_num [val,unit],
      show val 10340000000 = 1034/1000 by norm_num [val,unit]] at h
  exact ⟨_,_,start27 s,ht.trans (by norm_num [gridS27,Data.step]),h⟩

end Grid
end

-- SDM.FrequencyBounds
section
namespace Grid

lemma K_bounds {m : Model} {s : Scale m} {d : Data} (h : Profile d s) :
    (1-val d.dhi)*m.γ/(1+val d.rhi) ≤ s.K ∧
    s.K ≤ (1-val d.dlo)*m.γ/(1+val d.rlo) := by
  have a := sub_nonneg.mpr (h.high.trans h.edgeD)
  have b := sub_nonneg.mpr (h.low.trans (h.high.trans h.edgeD))
  have hr := s.posρ
  have hr' := val_nn d.rlo
  unfold Scale.K
  exact ⟨div_le_div₀ (mul_nonneg a m.hγ.le)
    (mul_le_mul_of_nonneg_right (sub_le_sub le_rfl h.high) m.hγ.le)
    (by positivity) (add_le_add le_rfl h.rmax),
    div_le_div₀ (mul_nonneg b m.hγ.le)
    (mul_le_mul_of_nonneg_right (sub_le_sub le_rfl h.low) m.hγ.le)
    (by positivity) (add_le_add le_rfl h.rmin)⟩

structure Box {m : Model} (s : Scale m) (a b l u k K : ℝ) : Prop where
  wl : a ≤ s.w
  wu : s.w ≤ b
  Wl : l ≤ s.W
  Wu : s.W ≤ u
  Kl : k ≤ s.K
  Ku : s.K ≤ K

lemma freq_box {m : Model} (s : Scale m) (h : s.Balanced) {x y a b l u k K : ℝ}
    (hx : 0 < x) (hb : x ≤ s.E.1 ∧ s.E.1 ≤ y)
    (ha : 0 < a) (hb' : 0 < b) (hk : 0 < k) (hkl : k ≤ s.K) (hku : s.K ≤ K)
    (h₁ : (1+a^2)*(1+(a*(m.b/x)/m.c)^2) ≤ k^2)
    (h₂ : K^2 ≤ (1+b^2)*(1+(b*(m.b/y)/m.c)^2))
    (h₃ : l ≤ a*(m.b/y)/m.c) (h₄ : b*(m.b/x)/m.c ≤ u) :
    Box s a b l u k K := by
  have hc := m.hc
  have hp := m.hb
  have hw := s.hw
  have hu := s.posA
  have hy := s.eqm.1.trans_le hb.2
  have hmin : m.b/y ≤ s.A := div_le_div_of_nonneg_left hp.le s.eqm.1 hb.2
  have hmax : s.A ≤ m.b/x := div_le_div_of_nonneg_left hp.le hx hb.1
  have he : s.W = s.w*s.A/m.c := rfl
  have hw₀ : a ≤ s.w := by
    by_contra! hlo
    have h5 : (1+s.w^2)*(1+s.W^2) < (1+a^2)*(1+(a*(m.b/x)/m.c)^2) := by
      rw [he]
      apply lt_of_lt_of_le (b := (1+a^2)*(1+(a*s.A/m.c)^2)) <;> gcongr
    exact (h5.trans_le (h₁.trans (pow_le_pow_left₀ hk.le hkl 2))).ne h
  have hw₁ : s.w ≤ b := by
    by_contra! hhi
    have h5 : (1+b^2)*(1+(b*(m.b/y)/m.c)^2) < (1+s.w^2)*(1+s.W^2) := by
      rw [he]
      apply lt_of_le_of_lt (b := (1+b^2)*(1+(b*s.A/m.c)^2)) <;> gcongr
    exact ((pow_le_pow_left₀ s.posK.le hku 2).trans_lt (h₂.trans_lt h5)).ne h.symm
  refine ⟨hw₀,hw₁,h₃.trans ?_,le_trans ?_ h₄,hkl,hku⟩
  · rw [he]; gcongr
  rw [he]; gcongr

lemma box7 : Box critical7 (18128/10000) (1813/1000) (14228/100000)
    (14231/100000) (209122/100000) (209126/100000) := by
  obtain ⟨h,h'⟩ := K_bounds (profile7 critical7)
  apply freq_box critical7 balanced7 (by norm_num) (basal7 critical7)
    (by norm_num) (by norm_num) (by norm_num) (le_trans _ h) (le_trans h' _)
  all_goals norm_num [subject7,gridG7,val,unit]

lemma box27 : Box critical27 (256154/100000) (256160/100000) (8126/100000)
    (8127/100000) (275890/100000) (275892/100000) := by
  obtain ⟨h,h'⟩ := K_bounds (profile27 critical27)
  apply freq_box critical27 balanced27 (by norm_num) (basal27 critical27)
    (by norm_num) (by norm_num) (by norm_num) (le_trans _ h) (le_trans h' _)
  all_goals norm_num [subject27,gridG27,val,unit]

end Grid
end

-- SDM.Angles
section
open Set Real
namespace Grid

def above (x : ℝ) := x*(15+4*x^2)/(15+9*x^2)
def below (x : ℝ) := x*(105+55*x^2)/(105+90*x^2+9*x^4)

lemma above_deriv (x : ℝ) : HasDerivAt (fun t => above t - Real.arctan t)
    (4*x^6/((x^2+1)*(3*x^2+5)^2)) x := by
  have h := hasDerivAt_id' x
  have hx := h.pow 2
  have he := ((h.mul ((hx.const_mul 4).const_add 15)).div
    ((hx.const_mul 9).const_add 15) (by dsimp; positivity)).sub (Real.hasDerivAt_arctan x)
  convert he using 1 <;> try rfl
  simp only [Nat.cast_ofNat,Pi.mul_apply,Pi.pow_apply]
  field_simp
  ring

lemma below_deriv (x : ℝ) : HasDerivAt (fun t => Real.arctan t - below t)
    (64*x^8/((x^2+1)*(3*x^4+30*x^2+35)^2)) x := by
  have h := hasDerivAt_id' x
  have hx := h.pow 2
  have hD := ((hx.const_mul 90).const_add 105).add ((h.pow 4).const_mul 9)
  have he := (Real.hasDerivAt_arctan x).sub
    ((h.mul ((hx.const_mul 55).const_add 105)).div hD (by simp only [Pi.add_apply,Pi.pow_apply]; positivity))
  convert he using 1 <;> try rfl
  simp only [Nat.cast_ofNat,Pi.add_apply,Pi.mul_apply,Pi.pow_apply]
  field_simp
  ring

lemma angle_upper {x : ℝ} (h : 0 ≤ x) : Real.arctan x ≤ above x := by
  have hm : Monotone (fun t => above t-Real.arctan t) := by
    apply monotone_of_deriv_nonneg (fun t => (above_deriv t).differentiableAt)
    intro t
    rw [(above_deriv t).deriv]
    positivity
  have hx := hm h
  simp only [arctan_zero,sub_zero,above] at hx ⊢
  linarith

lemma angle_lower {x : ℝ} (h : 0 ≤ x) : below x ≤ Real.arctan x := by
  have hm : Monotone (fun t => Real.arctan t-below t) := by
    apply monotone_of_deriv_nonneg (fun t => (below_deriv t).differentiableAt)
    intro t
    rw [(below_deriv t).deriv]
    positivity
  have hx := hm h
  simp only [arctan_zero,below] at hx ⊢
  linarith

lemma Box.phase_bounds {m : Model} {s : Scale m} {a b l u k K : ℝ}
    (h : Box s a b l u k K) (ha : 0 < a) (hl : 0 < l) :
    3.141592/2 + below b⁻¹ - above u ≤ s.phase ∧
    s.phase ≤ 3.141593/2 + above a⁻¹ - below l := by
  have hmin := Real.arctan_mono (one_div_le_one_div_of_le s.hw h.wu)
  have hmax := Real.arctan_mono (one_div_le_one_div_of_le ha h.wl)
  simp only [one_div,Real.arctan_inv_of_pos s.hw] at hmin hmax
  unfold Scale.phase
  constructor
  · linarith only [hmin,angle_lower (inv_pos.mpr (s.hw.trans_le h.wu)).le,
      (Real.arctan_mono h.Wu).trans (angle_upper (hl.le.trans (h.Wl.trans h.Wu))),Real.pi_gt_d6]
  linarith only [hmax,angle_upper (inv_pos.mpr ha).le,
    (angle_lower hl.le).trans (Real.arctan_mono h.Wl),Real.pi_lt_d6]

lemma phase7 : 193346/100000 ≤ critical7.phase ∧ critical7.phase ≤ 1934/1000 := by
  obtain ⟨h,h'⟩ := box7.phase_bounds (by norm_num) (by norm_num)
  exact ⟨le_trans (by norm_num [below,above]) h,h'.trans (by norm_num [above,below])⟩

lemma phase27 : 186189/100000 ≤ critical27.phase ∧ critical27.phase ≤ 186194/100000 := by
  obtain ⟨h,h'⟩ := box27.phase_bounds (by norm_num) (by norm_num)
  exact ⟨le_trans (by norm_num [below,above]) h,h'.trans (by norm_num [above,below])⟩

lemma scaled_delay {m : Model} (s : Scale m) (x : ℝ) :
    s.A * (x*s.firstDelay) = x*s.phase/s.w := by
  unfold Scale.firstDelay Scale.speed
  field_simp [s.posA.ne',s.hw.ne']

lemma scaled_phase {m : Model} (s : Scale m) {τ x : ℝ} (h : τ ≤ x*s.firstDelay) :
    s.speed * τ ≤ x*s.phase := by
  apply (mul_le_mul_of_nonneg_left h s.posSpeed.le).trans_eq
  rw [mul_left_comm,Scale.firstDelay,mul_div_cancel₀ _ s.posSpeed.ne']

lemma curveRange7 : critical7.RangeData critical7.firstDelay (59/100) (161/100) := by
  apply range7
  have hh := scaled_delay critical7 1
  rw [one_mul,one_mul] at hh
  rw [hh,div_le_iff₀ critical7.hw]
  linarith only [phase7.2,box7.wl]

lemma curveRange27 : critical27.RangeData critical27.firstDelay (63/100) (1337/1000) := by
  apply range27
  have hh := scaled_delay critical27 1
  rw [one_mul,one_mul] at hh
  rw [hh,div_le_iff₀ critical27.hw]
  linarith only [phase27.2,box27.wl]

lemma midRange27 : critical27.RangeData (90/100*critical27.firstDelay) (78/100)
    (120384/100000) := by
  apply middle27
  rw [scaled_delay,div_le_iff₀ critical27.hw]
  linarith only [phase27.2,box27.wl]

lemma smallRange27 : critical27.RangeData (82/100*critical27.firstDelay) (966/1000)
    (1034/1000) := by
  apply short27
  rw [scaled_delay,div_le_iff₀ critical27.hw]
  linarith only [phase27.2,box27.wl]

end Grid
end

-- SDM.ShortPhase
section
open Real
namespace Grid
open Spectral

def factor (w σ : ℝ) : ℂ := 1+(w:ℂ)*(Complex.I*σ)

lemma factor_sq (w σ : ℝ) : ‖factor w σ‖^2 = 1 + (w*|σ|)^2 := by
  have he : factor w σ = 1+Complex.I*(w*σ : ℝ) := by
    unfold factor
    push_cast
    ring
  rw [he,Scale.norm_factor,mul_pow,mul_pow,sq_abs]

lemma small_factor {w σ l u b : ℝ} (hw : 0 ≤ w) (hwu : w ≤ u) (hs : |σ| ≤ l)
    (hb : 0 < b) (h : 1+(u*l)^2 ≤ b^2) : ‖factor w σ‖ ≤ b := by
  rw [← pow_le_pow_iff_left₀ (norm_nonneg _) hb.le (by decide : 2 ≠ (0:ℕ)),factor_sq]
  have hl := (abs_nonneg _).trans hs
  exact le_trans (add_le_add le_rfl (pow_le_pow_left₀ (mul_nonneg hw (abs_nonneg _))
    (mul_le_mul hwu hs (abs_nonneg _) (hw.trans hwu)) 2)) h

lemma large_factor {w σ l u b : ℝ} (hw : 0 ≤ u) (hwu : u ≤ w) (hl : 0 ≤ l)
    (hs : l ≤ |σ|) (hb : 0 < b) (h : b^2 ≤ 1+(u*l)^2) : b ≤ ‖factor w σ‖ := by
  rw [← pow_le_pow_iff_left₀ hb.le (norm_nonneg _) (by decide : 2 ≠ (0:ℕ)),factor_sq]
  exact h.trans (add_le_add le_rfl (pow_le_pow_left₀ (mul_nonneg hw hl)
    (mul_le_mul hwu hs hl (hw.trans hwu)) 2))

lemma cos_floor {x : ℝ} (h : |x| ≤ 1741/1000) : -(171/1000) ≤ Real.cos x := by
  have he : Real.cos |x| = Real.cos x := by
    rcases le_total 0 x with h'|h'
    · rw [abs_of_nonneg h']
    rw [abs_of_nonpos h',Real.cos_neg]
  rw [← he]
  rcases le_total |x| (π/2) with h1|h1
  · exact le_trans (by norm_num) (Real.cos_nonneg_of_neg_pi_div_two_le_of_le
      (by linarith [abs_nonneg x,Real.pi_pos]) h1)
  have h2 : |Real.sin (π/2-|x|)| ≤ abs (π/2-|x|) := Real.abs_sin_le_abs
  rw [Real.sin_pi_div_two_sub,abs_of_nonpos (sub_nonpos.mpr h1)] at h2
  linarith only [h,h2,neg_le_abs (Real.cos |x|),Real.pi_gt_d6]

lemma gain_norm (p : Loop) (σ : ℝ) : ‖p.filterGain σ‖ * ‖factor p.W σ‖ = p.K := by
  have hd : 0 < ‖factor p.W σ‖ := one_pos.trans_le (p.denom_bound σ)
  change ‖(p.K:ℂ) * Complex.exp (-Complex.I * σ * p.θ) / factor p.W σ‖ * _ = _
  have he : (-Complex.I * (σ:ℂ)*p.θ).re = 0 := by simp
  rw [norm_div,div_mul_cancel₀ _ hd.ne',norm_mul,Complex.norm_exp,he,
    Real.exp_zero,mul_one,Complex.norm_real,Real.norm_eq_abs,abs_of_pos p.hK]

lemma projection (p : Loop) (σ : ℝ) :
    1-p.w*p.W*σ^2 + p.K*Real.cos (σ*p.θ) ≤ ‖p.char σ‖ * ‖factor p.W σ‖ := by
  rw [← norm_mul]
  apply le_trans _ (Complex.re_le_norm _)
  have hd : factor p.W σ ≠ 0 := norm_pos_iff.mp (one_pos.trans_le (p.denom_bound σ))
  have he : p.char σ * factor p.W σ =
      factor p.w σ * factor p.W σ + p.K * Complex.exp (-Complex.I * σ * p.θ) := by
    change (factor p.w σ + ((p.K:ℂ)*Complex.exp _ / factor p.W σ)) * _ = _
    rw [add_mul,div_mul_cancel₀ _ hd]
  rw [he]
  simp [factor,Complex.exp_re,neg_mul]
  linarith

lemma short_margin (p : Loop) {a b l u k K L H z : ℝ}
    (hθ : p.θ ≤ 1527/1000)
    (ha : 0 < a) (hl : 0 < l) (hL : 0 < L) (hH : 1/5 < H) (hz : 0 < z)
    (hw : a ≤ p.w) (hw' : p.w ≤ b) (hW : l ≤ p.W) (hW' : p.W ≤ u)
    (hk : k ≤ p.K) (hK : p.K ≤ K)
    (l₁ : 1+(b*(86/100))^2 ≤ L^2) (l₂ : 1+(u*(86/100))^2 ≤ (101/100:ℝ)^2)
    (l₃ : (L+1/5)* (101/100) ≤ k)
    (h₁ : H^2 ≤ 1+(a*(114/100))^2) (h₂ : z^2 ≤ 1+(l*(114/100))^2)
    (h₃ : K ≤ (H-1/5)*z)
    (m₁ : 1+(u*(114/100))^2 ≤ (11/10:ℝ)^2)
    (m₂ : 1-b*u*(114/100)^2-K*(171/1000) ≥ (11/10)*(1/5)) :
    ∀ σ, 1/5 ≤ ‖p.char σ‖ := by
  intro σ
  have hden : 0 < ‖factor p.W σ‖ := one_pos.trans_le (p.denom_bound σ)
  have hH0 : 0 < H := lt_trans (by norm_num) hH
  have hh := gain_norm p σ
  have hsum : p.char σ = factor p.w σ + p.filterGain σ := rfl
  rcases le_total |σ| (86/100) with h|h
  · have hx := small_factor p.hw.le hw' h hL l₁
    have hy := small_factor p.hW.le hW' h (by norm_num) l₂
    have hsub : ‖p.filterGain σ‖ ≤ ‖p.char σ‖ + ‖factor p.w σ‖ := by
      simpa only [hsum,add_sub_cancel_left] using norm_sub_le (p.char σ) (factor p.w σ)
    apply le_of_mul_le_mul_right _ hden
    have he := mul_le_mul_of_nonneg_right (hsub.trans (add_le_add le_rfl hx)) hden.le
    linarith only [he,hh,hk,l₃,mul_le_mul_of_nonneg_left hy
      (show 0 ≤ L+1/5 by positivity)]
  rcases le_total (114/100) |σ| with h'|h'
  · have hx := large_factor ha.le hw (by norm_num) h' hH0 h₁
    have hy := large_factor hl.le hW (by norm_num) h' hz h₂
    have hsub : ‖factor p.w σ‖ ≤ ‖p.char σ‖ + ‖p.filterGain σ‖ := by
      simpa only [hsum,add_sub_cancel_right] using norm_sub_le (p.char σ) (p.filterGain σ)
    apply le_of_mul_le_mul_right _ hden
    have he := mul_le_mul_of_nonneg_right (hx.trans hsub) hden.le
    linarith only [he,hh,hK,h₃,mul_le_mul_of_nonneg_left hy (sub_pos.mpr hH).le]
  have hy := small_factor p.hW.le hW' h' (by norm_num) m₁
  have hangle : |σ*p.θ| ≤ 1741/1000 := by
    rw [abs_mul,abs_of_nonneg p.hθ]
    exact (mul_le_mul h' hθ p.hθ (by norm_num)).trans (by norm_num)
  have hx : p.w*p.W*σ^2 ≤ b*u*(114/100)^2 := by
    rw [← sq_abs]
    have w := p.hw
    have W := p.hW
    have hb := w.trans_le hw'
    have hu := W.trans_le hW'
    gcongr
  apply le_of_mul_le_mul_right _ hden
  linarith only [projection p σ,hy,hx,m₂,hK,
    mul_le_mul_of_nonneg_left (cos_floor hangle) p.hK.le]

end Grid
end

-- SDM.FeedbackBounds
section
open Real Set
namespace Grid

lemma convex_min {f g h : ℝ → ℝ} {r : ℝ}
    (f₀ : f 0 = 0) (g₀ : g 0 = 0)
    (df : ∀ x, HasDerivAt f (g x) x) (dg : ∀ x, HasDerivAt g (h x) x)
    (hn : ∀ x, |x| ≤ r → 0 ≤ h x) {x : ℝ} (hx : |x| ≤ r) : 0 ≤ f x := by
  have hm : MonotoneOn g (Icc (-r) r) := by
    apply monotoneOn_of_deriv_nonneg (convex_Icc _ _)
      (fun t _ => (dg t).continuousAt.continuousWithinAt)
      (fun t _ => (dg t).differentiableAt.differentiableWithinAt)
    intro t ht
    rw [(dg t).deriv]
    exact hn _ (abs_le.mpr (show t ∈ Icc (-r) r from interior_subset ht))
  have hr := (abs_nonneg _).trans hx
  have mem : (0:ℝ) ∈ Icc (-r) r := ⟨neg_nonpos.mpr hr,hr⟩
  have cf : Continuous f := continuous_iff_continuousAt.mpr fun t => (df t).continuousAt
  rcases lt_trichotomy x 0 with h'|rfl|h'
  · obtain ⟨t,ht,he⟩ := exists_hasDerivAt_eq_slope f g h' cf.continuousOn
      (fun t _ => df t)
    have hgt := hm (show t ∈ Icc (-r) r from
      ⟨(abs_le.mp hx).1.trans ht.1.le, ht.2.le.trans hr⟩) mem ht.2.le
    rw [g₀,he,f₀,div_le_iff₀ (sub_pos.mpr h')] at hgt
    linarith only [hgt]
  · exact f₀.ge
  obtain ⟨t,ht,he⟩ := exists_hasDerivAt_eq_slope f g h' cf.continuousOn
    (fun t _ => df t)
  have hgt := hm mem (show t ∈ Icc (-r) r from
    ⟨(neg_nonpos.mpr hr).trans ht.1.le,ht.2.le.trans (abs_le.mp hx).2⟩) ht.1.le
  rw [g₀,he,f₀,le_div_iff₀ (sub_pos.mpr h')] at hgt
  linarith only [hgt]

lemma remainder {f g h : ℝ → ℝ} {r B : ℝ}
    (f₀ : f 0 = 0) (g₀ : g 0 = 0)
    (df : ∀ x, HasDerivAt f (g x) x) (dg : ∀ x, HasDerivAt g (h x) x)
    (hn : ∀ x, |x| ≤ r → |h x| ≤ B) {x : ℝ} (hx : |x| ≤ r) :
    |f x| ≤ B/2*x^2 := by
  have dh (t : ℝ) : HasDerivAt (fun u => B/2*u^2) (B*t) t := by
    convert ((hasDerivAt_id' t).pow 2).const_mul (B/2) using 1 <;> try rfl
    norm_num
    ring
  have dd (t : ℝ) : HasDerivAt (fun u => B*u) B t := by
    simpa only [mul_one] using (hasDerivAt_id' t).const_mul B
  have h₁ := convex_min (f := fun t => B/2*t^2-f t) (g := fun t => B*t-g t)
    (h := fun t => B-h t) (by simp [f₀]) (by simp [g₀])
    (fun t => (dh t).sub (df t)) (fun t => (dd t).sub (dg t))
    (fun t ht => sub_nonneg.mpr ((le_abs_self _).trans (hn t ht))) hx
  have h₂ := convex_min (f := fun t => B/2*t^2+f t) (g := fun t => B*t+g t)
    (h := fun t => B+h t) (by simp [f₀]) (by simp [g₀])
    (fun t => (dh t).add (df t)) (fun t => (dd t).add (dg t))
    (fun t ht => by linarith only [neg_le_abs (h t),hn t ht]) hx
  exact abs_le.mpr ⟨by linarith only [h₂],by linarith only [h₁]⟩

lemma exp_cap : Real.exp (116/1000) ≤ 9/8 := by
  apply (Real.exp_bound' (by norm_num) (by norm_num) (by norm_num : 0 < 4)).trans
  norm_num [Finset.sum_range_succ,Nat.factorial]

lemma exp_control {x : ℝ} (h : |x| ≤ 116/1000) :
    885/1000 ≤ Real.exp x ∧ Real.exp x ≤ 9/8 := by
  have hx := abs_le.mp h
  have h' := (Real.exp_le_exp.mpr (show -x ≤ 116/1000 by linarith)).trans exp_cap
  rw [Real.exp_neg,inv_eq_one_div,div_le_iff₀ (Real.exp_pos x)] at h'
  exact ⟨by linarith only [h'], (Real.exp_le_exp.mpr hx.2).trans exp_cap⟩

lemma small_log : -(35/1000:ℝ) ≤ Real.log (966/1000) ∧ Real.log (1034/1000) ≤ 35/1000 := by
  constructor
  · rw [Real.le_log_iff_exp_le (by norm_num)]
    have he := Real.exp_bound (x := -(35/1000)) (by norm_num) (by norm_num : 0 < 2)
    norm_num [Finset.sum_range_succ,Nat.factorial,abs_le] at he
    linarith
  rw [Real.log_le_iff_le_exp (by norm_num)]
  linarith only [Real.add_one_le_exp (35/1000)]

lemma first_remainder {x : ℝ} (h : |x| ≤ 35/1000) :
    |1-Real.exp (-x)-x| ≤ 18/1000 * |x| := by
  have he := Real.exp_bound (x := -x) (by rw [abs_neg];linarith) (by norm_num : 0 < 3)
  norm_num [Finset.sum_range_succ,Nat.factorial,abs_neg] at he
  rw [abs_le] at he ⊢
  have h₁ := mul_le_mul_of_nonneg_right h (abs_nonneg x)
  have h₄ : |x| * |x| = x^2 := by rw [← sq,sq_abs]
  have h₅ : |x|^3 ≤ 35/1000*x^2 := by
    rw [pow_succ,sq_abs, mul_comm]
    exact mul_le_mul_of_nonneg_right h (sq_nonneg _)
  constructor <;> linarith only [he,h₁,h₄,h₅,abs_nonneg x,sq_nonneg x]

def slopeH {m : Model} (s : Scale m) (x : ℝ) :=
  (1+s.ρ)^2 * Real.exp (m.γ*x)/(1+s.ρ*Real.exp (m.γ*x))^2

def curvature {m : Model} (s : Scale m) (x : ℝ) :=
  m.γ*(1+s.ρ)^2 * Real.exp (m.γ*x)*(1-s.ρ*Real.exp (m.γ*x))/(1+s.ρ*Real.exp (m.γ*x))^3

lemma derivative_h {m : Model} (s : Scale m) (x : ℝ) :
    HasDerivAt s.feedback (slopeH s x) x := by
  have h := ((hasDerivAt_id' x).const_mul m.γ).exp
  have hp := s.posρ
  have hg := m.hγ
  have he := (h.sub_const 1).const_mul (1+s.ρ)
  have hd := ((h.const_mul s.ρ).const_add 1).const_mul m.γ
  convert he.div hd (by positivity) using 1 <;> try rfl
  unfold slopeH
  field_simp
  ring

lemma derivative_slope {m : Model} (s : Scale m) (x : ℝ) :
    HasDerivAt (slopeH s) (curvature s x) x := by
  have h := ((hasDerivAt_id' x).const_mul m.γ).exp
  have hp := s.posρ
  have he := h.const_mul ((1+s.ρ)^2)
  have hd := ((h.const_mul s.ρ).const_add 1).pow 2
  convert he.div hd (by simp only [Pi.pow_apply]; positivity) using 1 <;> try rfl
  simp only [curvature,Pi.pow_apply,Nat.cast_ofNat]
  field_simp
  ring

lemma gain_remainder {m : Model} (s : Scale m)
    (hc : ∀ t, |t| ≤ 35/1000 → |s.K*curvature s t| ≤ 8)
    {x : ℝ} (h : |x| ≤ 35/1000) :
    |s.K*(s.feedback x-x)| ≤ 4*x^2 := by
  have h₁ (t : ℝ) : HasDerivAt (fun y => s.K*(s.feedback y-y)) (s.K*(slopeH s t-1)) t :=
    ((derivative_h s t).sub (hasDerivAt_id' t)).const_mul s.K
  have h₂ (t : ℝ) : HasDerivAt (fun y => s.K*(slopeH s y-1)) (s.K*curvature s t) t :=
    ((derivative_slope s t).sub_const 1).const_mul s.K
  have hp := s.posρ
  have h₀ : slopeH s 0 = 1 := by
    simp only [slopeH,mul_zero,Real.exp_zero,mul_one]
    exact div_self (by positivity)
  have ht := remainder (by simp [Scale.feedback]) (by simp [h₀]) h₁ h₂ hc h
  rw [show (8:ℝ)/2=4 by norm_num] at ht
  exact ht

end Grid
end

-- SDM.CertifiedShort
section
open Real
namespace Grid

lemma curvature_bound {m : Model} {s : Scale m} {a b k : ℝ}
    (ha : 0 ≤ a) (hl : a ≤ s.ρ) (hu : s.ρ ≤ b) (hk : s.K ≤ k)
    (hγ : m.γ*(35/1000) ≤ 116/1000) (hb : b*(9/8) ≤ 1)
    (hc : k*(m.γ*(1+b)^2*(9/8)*(1-a*(885/1000)))/(1+a*(885/1000))^3 ≤ 8)
    (t : ℝ) (ht : |t| ≤ 35/1000) : |s.K*curvature s t| ≤ 8 := by
  have h : |m.γ*t| ≤ 116/1000 := by
    rw [abs_mul,abs_of_pos m.hγ]
    exact (mul_le_mul_of_nonneg_left ht m.hγ.le).trans hγ
  obtain ⟨he,he'⟩ := exp_control h
  have hρ := s.posρ
  have hE := Real.exp_pos (m.γ*t)
  have hT : a*(885/1000) ≤ s.ρ*Real.exp (m.γ*t) := mul_le_mul hl he (by norm_num) hρ.le
  have hT' := (mul_le_mul hu he' hE.le (hρ.le.trans hu)).trans hb
  have hn := sub_nonneg.mpr hT'
  have hn' := sub_nonneg.mpr (hT.trans hT')
  have hp := m.hγ
  have hK := s.posK
  have hK' := hK.trans_le hk
  have hB := hρ.trans_le hu
  unfold curvature
  rw [abs_of_nonneg (by positivity),← mul_div_assoc]
  apply le_trans _ hc
  gcongr

lemma local_loss {m : Model} (s : Scale m) (hc : ∀ t, |t| ≤ 35/1000 → |s.K*curvature s t| ≤ 8)
    (x : ℝ) (hx : |x| ≤ 35/1000) (hn : x ≠ 0) :
    2 * (((1-Real.exp (-x))-x)^2 + s.K^2 * (s.feedback x-x)^2) < (1/5:ℝ)^2*x^2 := by
  have h1 := pow_le_pow_left₀ (abs_nonneg _) (first_remainder hx) 2
  have h2 := pow_le_pow_left₀ (abs_nonneg _) (gain_remainder s hc hx) 2
  have h3 := pow_le_pow_left₀ (abs_nonneg _) hx 2
  rw [sq_abs,mul_pow,sq_abs] at h1
  rw [sq_abs,mul_pow] at h2
  rw [sq_abs] at h3
  linarith only [h1,h2,mul_le_mul_of_nonneg_right h3 (sq_nonneg x),sq_pos_of_ne_zero hn]

theorem short_data27 :
    critical27.ShortData (82/100*critical27.firstDelay) (966/1000) (1034/1000) (35/1000) := by
  have h := profile27 critical27
  refine ⟨by norm_num,by norm_num,smallRange27,small_log,?_,?_⟩
  · apply local_loss
    apply curvature_bound (val_nn _) h.rmin h.rmax box27.Ku
    all_goals norm_num [subject27,val,unit,gridG27]
  intro τ ht hu
  have hθ : (critical27.loop ht).θ ≤ 1527/1000 := by
    apply (scaled_phase critical27 hu).trans
    linarith only [phase27.2]
  apply short_margin (L := 243/100) (H := 306/100) (z := 1) _ hθ
    _ _ _ _ _ box27.wl box27.wu box27.Wl box27.Wu box27.Kl box27.Ku
  all_goals norm_num

end Grid
end

-- SDM.Remaining
section
open Spectral Grid

def Scale.MatrixData {m : Model} (s : Scale m) (d₁ d₂ l u : ℝ) : Prop :=
  ∃ Q : Fin 17 → Fin 17 → ℝ, (∀ i j, Q i j = Q j i) ∧
    (∀ x v : ℝ, (x,v,0) ∈ s.band l u →
      LocalDet (s.loop (le_refl (0:ℝ))) Q s.weight x v) ∧
    ∀ τ : ℝ, ∀ ht : 0 ≤ τ, d₁ ≤ τ → τ ≤ d₂ → ∀ σ : ℝ,
      MinorTest ((s.loop ht).gram Q σ)

def Matrix7 : Prop :=
  critical7.MatrixData 0 critical7.firstDelay (59/100) (161/100)

def Matrix27 : Prop :=
  let τ₀ := critical27.firstDelay
  critical27.MatrixData (82/100*τ₀) (90/100*τ₀) (78/100) (120384/100000) ∧
  critical27.MatrixData (90/100*τ₀) τ₀ (63/100) (1337/1000)

theorem stretch_from_matrices (h7 : Matrix7) (h27 : Matrix27) :
    ThroughCrossing critical7 ∧ ThroughCrossing critical27 := by
  apply stretch_from_certificates
  · exact ⟨by norm_num,by norm_num,curveRange7,h7⟩
  · exact ⟨short_data27, ⟨by norm_num,by norm_num,midRange27,h27.1⟩,
       ⟨by norm_num,by norm_num,curveRange27,h27.2⟩⟩

lemma bracket_critical {m : Model} (s : Scale m) {l u x y : ℝ}
    (hl : 0 < l) (hb : l ≤ s.E.1 ∧ s.E.1 ≤ u)
    (hx : 0 < x) (hw : x ≤ s.w ∧ s.w ≤ y) {a b : ℝ}
    (hd : a ≤ s.phase ∧ s.phase ≤ b) (ha : 0 ≤ a) :
    a/(y*(m.b/l)) ≤ s.firstDelay ∧ s.firstDelay ≤ b/(x*(m.b/u)) := by
  have hA := s.posA
  have hB := m.hb
  have hu := s.eqm.1.trans_le hb.2
  have h₁ : s.A ≤ m.b/l := div_le_div_of_nonneg_left m.hb.le hl hb.1
  have h₂ : m.b/u ≤ s.A := div_le_div_of_nonneg_left m.hb.le s.eqm.1 hb.2
  unfold Scale.firstDelay Scale.speed
  exact ⟨div_le_div₀ s.phase_pos.le hd.1 (mul_pos s.hw s.posA)
    (mul_le_mul hw.2 h₁ hA.le (s.hw.le.trans hw.2)),
    div_le_div₀ (ha.trans (hd.1.trans hd.2)) hd.2 (by positivity)
      (mul_le_mul hw.1 h₂ (by positivity) s.hw.le)⟩
end

-- Full.Touch
section
open Matrix
open scoped Matrix ComplexConjugate

namespace Touch
open Spectral

lemma conj_deriv {f : ℝ → ℂ} {a : ℂ} {t : ℝ} (h : HasDerivAt f a t) :
    HasDerivAt (fun s => conj (f s)) (conj a) t := by
  have hc := ((hasDerivAt_const t (Complex.conjCLE.toContinuousLinearMap)).clm_apply h)
  rw [_root_.zero_apply,zero_add] at hc
  exact hc

lemma re_deriv {f : ℝ → ℂ} {a : ℂ} {t : ℝ} (h : HasDerivAt f a t) :
    HasDerivAt (fun s => (f s).re) a.re t := by
  have hc := ((hasDerivAt_const t Complex.reCLM).clm_apply h)
  rw [_root_.zero_apply,zero_add] at hc
  exact hc

lemma diff_det {n : ℕ} (M : ℝ → Matrix (Fin n) (Fin n) ℂ) {t : ℝ}
    (h : ∀ i j, DifferentiableAt ℝ (fun x => M x i j) t) :
    DifferentiableAt ℝ (fun x => (M x).det) t := by
  simp only [Matrix.det_apply']
  exact DifferentiableAt.fun_sum fun σ _ =>
    differentiableAt_const _ |>.mul (DifferentiableAt.fun_finsetProd fun i _ => h _ _)

lemma zero_deriv_det {n : ℕ} (M : ℝ → Matrix (Fin (n+1)) (Fin (n+1)) ℂ) {t : ℝ}
    (h : ∀ i j, DifferentiableAt ℝ (fun x => M x i j) t)
    (hr : ∀ j, M t 0 j = 0) (hc : ∀ i, M t i 0 = 0)
    (hd : HasDerivAt (fun x => M x 0 0) 0 t) :
    HasDerivAt (fun x => (M x).det) 0 t := by
  simp only [Matrix.det_succ_row_zero]
  have hz : ∑ _j : Fin (n+1), (0:ℂ) = 0 := by simp
  refine HasDerivAt.congr_deriv (HasDerivAt.fun_sum (A' := fun _ => (0:ℂ)) ?_) hz
  intro j _
  let N := fun x => (M x).submatrix Fin.succ j.succAbove
  have hn := (diff_det N fun i k => h _ _).hasDerivAt
  by_cases hj : j = 0
  · subst j
    refine (((hd.const_mul _).fun_mul hn)).congr_deriv ?_
    simp [hr]
  obtain ⟨k,hk⟩ := Fin.exists_succAbove_eq (Ne.symm hj)
  have he : (N t).det = 0 := by
    apply Matrix.det_eq_zero_of_column_eq_zero k
    intro i
    simp only [N,submatrix_apply,hk,hc]
  refine ((((h 0 j).hasDerivAt.const_mul _).fun_mul hn)).congr_deriv ?_
  simp only [he,hr,mul_zero,zero_mul,zero_add]

def pair {n : ℕ} (Q : Fin n → Fin n → ℝ)
    (a b : Fin n → ℂ) : ℂ := ∑ i, ∑ j, conj (a i) * Q i j * b j

lemma pair_flip {n : ℕ} (Q : Fin n → Fin n → ℝ) (h : ∀ i j, Q i j = Q j i)
    (a b : Fin n → ℂ) : pair Q b a = conj (pair Q a b) := by
  simp only [pair,map_sum,map_mul,Complex.conj_ofReal,starRingEnd_self_apply]
  rw [Finset.sum_comm]
  refine Finset.sum_congr rfl fun i _ => Finset.sum_congr rfl fun j _ => ?_
  rw [h j i]
  ring

lemma pair_apply {n m : ℕ} (Q : Fin n → Fin n → ℝ)
    (M : Matrix (Fin n) (Fin m) ℂ) (i j : Fin m) :
    (Mᴴ * complexMatrix Q * M) i j = pair Q (fun k => M k i) (fun k => M k j) := by
  simp only [Matrix.mul_apply,conjTranspose_apply,Complex.star_def,complexMatrix,of_apply,
    pair, Finset.sum_mul]
  rw [Finset.sum_comm]

lemma pair_deriv {n : ℕ} (Q : Fin n → Fin n → ℝ) (h : ∀ i j, Q i j = Q j i)
    {a : ℝ → Fin n → ℂ} {b : Fin n → ℂ} {t : ℝ}
    (ha : ∀ i, HasDerivAt (fun x => a x i) (b i) t)
    (hb : (pair Q (a t) b).re = 0) :
    HasDerivAt (fun x => pair Q (a x) (a x)) 0 t := by
  have hz : pair Q b (a t) + pair Q (a t) b = 0 := by
    rw [pair_flip Q h (a t) b]
    apply Complex.ext <;> simp [hb]
  simp only [pair,← Finset.sum_add_distrib] at hz
  refine HasDerivAt.congr_deriv (HasDerivAt.fun_sum ?_) hz
  intro i _
  exact HasDerivAt.fun_sum fun j _ => ((conj_deriv (ha i)).mul_const _).fun_mul (ha j)

lemma diff_pair {n : ℕ} (Q : Fin n → Fin n → ℝ) {a b : ℝ → Fin n → ℂ} {t : ℝ}
    (ha : ∀ i, DifferentiableAt ℝ (fun x => a x i) t)
    (hb : ∀ i, DifferentiableAt ℝ (fun x => b x i) t) :
    DifferentiableAt ℝ (fun x => pair Q (a x) (b x)) t := by
  unfold pair
  exact DifferentiableAt.fun_sum fun i _ => DifferentiableAt.fun_sum fun j _ =>
    ((conj_deriv (ha i).hasDerivAt).differentiableAt.mul_const _).mul (hb j)

lemma zero_gram {n m : ℕ} (Q : Fin n → Fin n → ℝ)
    (h : ∀ i j, Q i j = Q j i)
    (M : ℝ → Matrix (Fin n) (Fin (m+1)) ℂ) {t : ℝ}
    (hd : ∀ i j, DifferentiableAt ℝ (fun x => M x i j) t)
    (h0 : ∀ j, pair Q (fun i => M t i 0) (fun i => M t i j) = 0)
    {v : Fin n → ℂ} (hv : ∀ i, HasDerivAt (fun x => M x i 0) (v i) t)
    (hz : (pair Q (fun i => M t i 0) v).re = 0) :
    ((M t)ᴴ * complexMatrix Q * M t).det = 0 ∧
    HasDerivAt (fun x => ((M x)ᴴ * complexMatrix Q * M x).det) 0 t := by
  have hr : ∀ j, ((M t)ᴴ * complexMatrix Q * M t) 0 j = 0 := fun j =>
    (pair_apply _ _ _ _).trans (h0 j)
  refine ⟨Matrix.det_eq_zero_of_row_eq_zero 0 hr,?_⟩
  refine zero_deriv_det (fun x => (M x)ᴴ * complexMatrix Q * M x) ?_ hr ?_ ?_
  · intro i j
    simp only [pair_apply]
    exact diff_pair Q (fun k => hd k i) (fun k => hd k j)
  · intro i
    rw [pair_apply,pair_flip Q h,h0,map_zero]
  simp only [pair_apply]
  exact pair_deriv Q h hv hz

end Touch
end

-- Full.Jet
section
open Matrix Complex
open scoped Matrix ComplexConjugate
namespace Touch
open Spectral

def Root (p : Loop) : Prop :=
  (1+I*p.w)*(1+I*p.W) = -p.K * exp (-I*p.θ)

def t₀ (p : Loop) : ℂ := (1 + I*p.W)⁻¹
def U (p : Loop) : ℂ := 1 + I*p.w

lemma t_cancel (p : Loop) : (1+I*p.W)*t₀ p = 1 := by
  apply mul_inv_cancel₀
  intro h
  have := congrArg Complex.re h
  simp at this

def B (p : Loop) (x : ℝ) : ℂ :=
  -(1+p.w*(I*x)) - p.K * exp (-(I*x)*p.θ) * t₀ p
def C (p : Loop) (x : ℝ) : ℂ :=
  -1 + (1+p.W*(I*x))*t₀ p
def dB (p : Loop) : ℂ := -I*p.w - I*p.θ*U p
def dC (p : Loop) : ℂ := I*p.W*t₀ p
def slope (p : Loop) : ℂ := U p * dC p - dB p

lemma shift_eq {p : Loop} (h : Root p) :
    p.K * exp (-I*p.θ) * t₀ p = -U p := by
  have he : -(p.K * exp (-I*p.θ) * t₀ p) = U p := by
    rw [← neg_mul,← neg_mul,← show (1+I*p.w)*(1+I*p.W) = -p.K * exp (-I*p.θ) from h,
      mul_assoc,t_cancel,mul_one]
    rfl
  exact neg_eq_iff_eq_neg.mp he

lemma B_root {p : Loop} (h : Root p) : B p 1 = 0 := by
  rw [B,ofReal_one,mul_one,shift_eq h,U]
  ring

lemma C_root (p : Loop) : C p 1 = 0 := by
  simp only [C,ofReal_one,mul_one,mul_comm (p.W:ℂ) I,t_cancel,neg_add_cancel]

lemma dx : HasDerivAt (fun x : ℝ => I*x) I 1 := by
  simpa using (hasDerivAt_id' (1:ℝ)).ofReal_comp.const_mul I

lemma B_deriv {p : Loop} (h : Root p) : HasDerivAt (B p) (dB p) 1 := by
  have he := (((dx.neg.mul_const (p.θ:ℂ)).cexp.const_mul (p.K:ℂ)).mul_const (t₀ p))
  refine (((dx.const_mul (p.w:ℂ)).const_add 1).neg.sub he).congr_deriv ?_
  rw [dB,← neg_eq_iff_eq_neg.mpr (shift_eq h)]
  simp only [Pi.neg_apply,ofReal_one,mul_one]
  ring

lemma C_deriv (p : Loop) : HasDerivAt (C p) (dC p) 1 := by
  refine ((((dx.const_mul (p.W:ℂ)).const_add 1).mul_const (t₀ p)).const_add (-1)).congr_deriv ?_
  rw [dC,mul_comm I]

def T (p : Loop) : Matrix (Fin 6) (Fin 6) ℂ :=
  transvection 5 0 (t₀ p)

def N (p : Loop) (x : ℝ) := p.M x * T p

def start : Fin 17 → ℂ :=
  ![1,I,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0]

def tangent (p : Loop) : Fin 17 → ℂ :=
  ![0,I,-2,0,0,0,0,0,dB p,dC p,I*dB p,I*dC p,0,0,0,0,0]

def col (p : Loop) (x : ℝ) : Fin 17 → ℂ :=
  let u := I * x
  ![1,u,1+u^2,0,0,0,0,0,B p x,C p x,u*B p x,u*C p x,0,0,0,0,0]

set_option maxHeartbeats 1500000 in
lemma col_eq (p : Loop) (x : ℝ) (i : Fin 17) : N p x i 0 = col p x i := by
  rw [N,T,Matrix.mul_transvection_apply_same]
  fin_cases i <;> simp +decide [Loop.M,Loop.columns,Pi.single_apply,col,B,C] <;> ring

lemma first {p : Loop} (h : Root p) : (fun i => N p 1 i 0) = start := by
  funext i
  simp only [col_eq,col,B_root h,C_root,ofReal_one,mul_one,I_sq,add_neg_cancel,
    mul_zero,start]

lemma first_deriv {p : Loop} (h : Root p) (i : Fin 17) :
    HasDerivAt (fun x => N p x i 0) (tangent p i) 1 := by
  have hs : HasDerivAt (fun x : ℝ => 1+(I*x)^2) (-2) 1 := by
    refine ((dx.pow 2).const_add 1).congr_deriv ?_
    norm_num
    linear_combination 2 * Complex.I_sq
  have hb : HasDerivAt (fun x : ℝ => I*x*B p x) (I*dB p) 1 := by
    refine (dx.fun_mul (B_deriv h)).congr_deriv ?_
    simp [B_root h]
  have hc : HasDerivAt (fun x : ℝ => I*x*C p x) (I*dC p) 1 := by
    refine (dx.fun_mul (C_deriv p)).congr_deriv ?_
    simp [C_root p]
  simp only [col_eq]
  fin_cases i <;> first
    | exact hasDerivAt_const _ (1:ℂ)
    | exact hasDerivAt_const _ (0:ℂ)
    | exact dx
    | exact hs
    | exact B_deriv h
    | exact C_deriv p
    | exact hb
    | exact hc

lemma diff_column (p : Loop) (z : Fin 6 → ℂ) (i : Fin 17) :
    DifferentiableAt ℝ (fun x => p.columns x z i) 1 := by
  fin_cases i <;> simp only [Loop.columns] <;> simp <;> fun_prop

lemma diff_N (p : Loop) (i : Fin 17) (j : Fin 6) :
    DifferentiableAt ℝ (fun x => N p x i j) 1 := by
  simp only [N,Matrix.mul_apply]
  exact DifferentiableAt.fun_sum fun k _ =>
    (diff_column p (Pi.single k 1) i).mul_const (T p k j)

lemma det_N (p : Loop) (Q : Fin 17 → Fin 17 → ℝ) (x : ℝ) :
    ((N p x)ᴴ * complexMatrix Q * N p x).det = (p.gram Q x).det := by
  have ht : (T p).det = 1 := Matrix.det_transvection_of_ne _ _ (by decide) _
  have he : (N p x)ᴴ * complexMatrix Q * N p x = (T p)ᴴ * p.gram Q x * T p := by
    simp only [N,conjTranspose_mul,Loop.gram,Matrix.mul_assoc]
  rw [he,Matrix.det_mul,Matrix.det_mul,det_conjTranspose,ht,star_one,one_mul,mul_one]

end Touch
end

-- Full.Contact
section
open Matrix Complex
open scoped Matrix ComplexConjugate
namespace Touch
open Spectral

def g (Q : Fin 17 → Fin 17 → ℝ) (i : Fin 17) : ℂ := Q 0 i - I * Q 1 i
def Z (Q : Fin 17 → Fin 17 → ℝ) : ℂ := g Q 8 + I*g Q 10

structure Equations (p : Loop) (Q : Fin 17 → Fin 17 → ℝ) : Prop where
  g0 : g Q 0 = 0
  g1 : g Q 1 = 0
  g2 : g Q 2 = 0
  g6 : g Q 6 = g Q 5 + I*g Q 7/2
  g7 : g Q 7 = 4*I/3 * (g Q 3 + I*g Q 4/2 + g Q 5/2 + (1/2+p.b₂*U p)*Z Q)
  g9 : g Q 9 + I*g Q 11 = -U p * Z Q
  g12 : g Q 12 = (g Q 14 - I*g Q 13)/3
  g15 : g Q 15 = -I*g Q 16/3
  deriv : (Z Q * slope p).re = 0

lemma left_start (Q : Fin 17 → Fin 17 → ℝ) (z : Fin 17 → ℂ) :
    pair Q start z = ∑ i, g Q i * z i := by
  have hs : start = Pi.single 0 1 + Pi.single 1 I := by
    funext i
    fin_cases i <;> simp +decide [start]
  unfold pair
  rw [Finset.sum_comm]
  refine Finset.sum_congr rfl fun i _ => ?_
  simp [hs,Pi.single_apply,apply_ite (starRingEnd ℂ),add_mul,Finset.sum_add_distrib,ite_mul,g]
  ring

lemma column_expansion (p : Loop) {Q : Fin 17 → Fin 17 → ℝ} (h : Equations p Q)
    (z : Fin 6 → ℂ) :
    pair Q start (p.columns 1 z) =
      (g Q 3 + I*g Q 4/2 + g Q 6/2 + I*g Q 7/2)*z 1 +
      (g Q 5 - g Q 6 + I*g Q 7/2)*z 2 +
      Z Q * (-U p * z 0 + z 1/2 - p.K*exp (-I*p.θ)*z 5) +
      (g Q 9 + I*g Q 11)*(-z 0 - p.b₂*z 1 + (1+p.W*I)*z 5) +
      (g Q 12 + I*g Q 13/3 - g Q 14/3)*z 3 +
      (g Q 15 + I*g Q 16/3)*z 4 := by
  rw [left_start]
  simp [Fin.sum_univ_succ,Loop.columns,h.g0,h.g1,h.g2,U,Z]
  ring

lemma g7_eq (p : Loop) {Q : Fin 17 → Fin 17 → ℝ} (h : Equations p Q) :
    g Q 3 + I*g Q 4/2 + g Q 6/2 + I*g Q 7/2 = -(1/2+p.b₂*U p)*Z Q := by
  rw [h.g6,h.g7]
  linear_combination (g Q 3 + I*g Q 4/2 + g Q 5/2 + (1/2+p.b₂*U p)*Z Q) * I_sq

lemma null_column {p : Loop} {Q : Fin 17 → Fin 17 → ℝ} (h : Equations p Q)
    (hr : Root p) (z : Fin 6 → ℂ) :
    pair Q start (p.columns 1 z) = 0 := by
  have he : p.K*exp (-I*p.θ) = -(U p * (1+I*p.W)) := by
    rw [U,show (1+I*p.w)*(1+I*p.W) = -p.K*exp (-I*p.θ) from hr,
      neg_mul (p.K:ℂ),neg_neg]
  rw [column_expansion p h,g7_eq p h,he,h.g6,h.g9,h.g12,h.g15]
  ring

lemma null_slope {p : Loop} {Q : Fin 17 → Fin 17 → ℝ} (h : Equations p Q) :
    (pair Q start (tangent p)).re = 0 := by
  have he : pair Q start (tangent p) = -(Z Q*slope p) := by
    rw [left_start]
    simp [Fin.sum_univ_succ,tangent,h.g0,h.g1,h.g2]
    rw [show g Q 9 = -U p * Z Q - I*g Q 11 from eq_sub_of_add_eq h.g9]
    unfold Z slope
    ring
  rw [he,neg_re,h.deriv,neg_zero]

theorem contact {p : Loop} {Q : Fin 17 → Fin 17 → ℝ} (hq : ∀ i j, Q i j = Q j i)
    (hr : Root p) (h : Equations p Q) :
    (p.gram Q 1).det = 0 ∧ HasDerivAt (fun x => (p.gram Q x).det.re) 0 1 := by
  have h0 : ∀ j, pair Q (fun i => N p 1 i 0) (fun i => N p 1 i j) = 0 := by
    intro j
    rw [first hr]
    have hcol : (fun i => N p 1 i j) = p.columns 1 (fun k => T p k j) :=
      p.M_apply 1 _
    rw [hcol]
    exact null_column h hr _
  have hd : (pair Q (fun i => N p 1 i 0) (tangent p)).re = 0 := by
    rw [first hr]
    exact null_slope h
  obtain ⟨h1,h2⟩ := zero_gram Q hq (N p) (diff_N p) h0 (first_deriv hr) hd
  refine ⟨(det_N p Q 1).symm.trans h1, ?_⟩
  exact (re_deriv h2).congr_of_eventuallyEq
    (Filter.Eventually.of_forall fun x => congrArg Complex.re (det_N p Q x).symm)

lemma root_of_balanced {m : Model} (s : Scale m) (h : s.Balanced) :
    Root (s.loop s.first_pos.le) := by
  change (1+I*s.w)*(1+I*s.W) = -s.K * exp (-I*↑(s.speed*s.firstDelay))
  rw [Scale.firstDelay,mul_div_cancel₀ _ s.posSpeed.ne']
  exact s.phase_identity h

end Touch
end

-- Full.Rows
section
open Complex Matrix
namespace Touch
open Spectral

abbrev Coeff := Fin 17 → Fin 17 → ℝ

def c (p : Loop) : ℝ := p.W^2/(1+p.W^2)
def d (p : Loop) : ℝ := p.θ+p.W/(1+p.W^2)
def zr (R : Coeff) : ℝ := R 0 8 + R 1 10
def zi (p : Loop) (R : Coeff) : ℝ :=
  zr R * (c p - p.w*d p)/(p.w + d p + p.w*c p)
def pr (p : Loop) (R : Coeff) : ℝ := zr R - p.w * zi p R
def pi' (p : Loop) (R : Coeff) : ℝ := zi p R + p.w * zr R
def q07 (p : Loop) (R : Coeff) : ℝ :=
  -4*(-R 1 3 - R 1 3/2 + zi p R/2 + p.b₂*pi' p R)/3
def q17 (p : Loop) (R : Coeff) : ℝ :=
  -4*(zr R/2 + p.b₂*pr p R)/3

def head₀ (p : Loop) (R : Coeff) : Fin 17 → ℝ :=
  ![0,0,0,0,-R 1 3,-R 1 4,-R 1 4 + q17 p R/2,q07 p R,R 0 8,
    -pr p R - R 1 11,R 0 10,R 0 11,(R 0 14 - R 1 13)/3,R 0 13,R 0 14,
    -R 1 16/3,R 0 16]

def head₁ (p : Loop) (R : Coeff) : Fin 17 → ℝ :=
  ![0,0,0,R 1 3,R 1 4,0,-q07 p R/2,q17 p R,R 0 10 - zi p R,
    pi' p R + R 0 11,R 1 10,R 1 11,(R 1 14 + R 0 13)/3,R 1 13,R 1 14,
    R 0 16/3,R 1 16]

def witness (p : Loop) (R : Coeff) : Coeff := fun i j =>
  if i = 0 then head₀ p R j else if j = 0 then head₀ p R i else
  if i = 1 then head₁ p R j else if j = 1 then head₁ p R i else
  if i = 2 ∧ j = 2 then -1 else R (min i j) (max i j)

lemma symmetric (p : Loop) (R : Coeff) : ∀ i j, witness p R i j = witness p R j i := by
  intro i j
  by_cases hi : i = 0
  · subst i
    by_cases hj : j = 0 <;> simp [witness,hj]
  by_cases hj : j = 0
  · subst j
    simp [witness,hi]
  by_cases hk : i = 1
  · subst i
    by_cases hl : j = 1 <;> simp [witness,hj,hl]
  by_cases hl : j = 1
  · subst j
    simp [witness,hi,hk]
  simp only [witness,hi,hj,hk,hl,ite_false,min_comm i j,max_comm i j,and_comm]

lemma row₀ (p : Loop) (R : Coeff) (j : Fin 17) : witness p R 0 j = head₀ p R j := by
  simp [witness]

lemma row₁ (p : Loop) (R : Coeff) (j : Fin 17) : witness p R 1 j = head₁ p R j := by
  by_cases hj : j = 0
  · subst j
    rfl
  simp [witness,hj]

lemma slope_formula (p : Loop) :
    slope p = ↑(c p - p.w*d p) + I * ↑(p.w + d p + p.w*c p) := by
  have hc : dC p = ↑(c p) + I*↑(p.W/(1+p.W^2):ℝ) := by
    have hn : 1+I*(p.W:ℂ) ≠ 0 := by
      intro h
      have := congrArg Complex.re h
      simp at this
    have hp : 1+(p.W:ℂ)^2 ≠ 0 := by
      exact_mod_cast (show 1+p.W^2 ≠ 0 from ne_of_gt (by positivity))
    unfold dC c t₀
    push_cast
    field_simp
    linear_combination -↑p.W ^ 2 * I_sq
  unfold slope
  rw [dB,hc,U]
  unfold d
  push_cast
  linear_combination (↑p.w * ((↑p.θ : ℂ)+↑p.W/(1+↑p.W^2))) * I_sq

lemma zof (p : Loop) (R : Coeff) :
    Z (witness p R) = ↑(zr R) + I * ↑(zi p R) := by
  apply Complex.ext <;> simp [Z,g,row₀,row₁,head₀,head₁,zr]

lemma zi_contact (p : Loop) (R : Coeff) : (Z (witness p R) * slope p).re = 0 := by
  have hp := p.hw
  have hq : 0 < d p := add_pos_of_nonneg_of_pos p.hθ (div_pos p.hW (by positivity))
  have hc : 0 ≤ c p := by unfold c; positivity
  have hu : 0 < p.w + d p + p.w*c p := by positivity
  rw [zof,slope_formula]
  simp
  unfold zi
  rw [div_mul_cancel₀ _ hu.ne',sub_self]

set_option maxHeartbeats 1500000 in
theorem exact_rows (p : Loop) (R : Coeff) : Equations p (witness p R) := by
  refine ⟨?_,?_,?_,?_,?_,?_,?_,?_,zi_contact p R⟩
  all_goals
    try rw [zof]
    apply Complex.ext <;>
      simp [g,row₀,row₁,head₀,head₁,q07,q17,pr,pi',U,zr] <;> ring

theorem double_zero {m : Model} (s : Scale m) (h : s.Balanced) (R : Coeff) :
    let p := s.loop s.first_pos.le
    (p.gram (witness p R) 1).det = 0 ∧
      HasDerivAt (fun x => (p.gram (witness p R) x).det.re) 0 1 :=
  contact (symmetric _ R) (root_of_balanced s h) (exact_rows _ R)

end Touch
end

-- Full.Matrix
section
open Polynomial Matrix Finset
namespace Pack

abbrev Table := ℕ → ℕ → Code

def total (f : ℕ → Code) : ℕ → Code
  | 0 => num 0
  | n+1 => add (total f n) (f n)

lemma sum_cover {n : ℕ} {f : ℕ → Code} {x : Fin n → ℝ[X]}
    (h : ∀ i : Fin n, Covers (f i.val) (x i)) :
    Covers (total f n) (∑ i, x i) := by
  induction n with
  | zero => simpa [total] using Covers.zero
  | succ n ih =>
    rw [total,Fin.sum_univ_castSucc]
    exact (ih (x := fun i => x i.castSucc) (fun i => h i.castSucc)).plus (h (Fin.last n))

def parity (i : ℕ) (c : Code) := if i % 2 = 0 then c else neg c

lemma parity_cover {a : Code} {x : ℝ[X]} (i : ℕ) (h : Covers a x) :
    Covers (parity i a) ((-1)^i*x) := by
  simp only [neg_one_pow_eq_ite,Nat.even_iff]
  unfold parity
  split <;> simp only [one_mul,neg_mul]
  · exact h
  exact h.minus

def skip (j k : ℕ) := if k < j then k else k+1

lemma skip_eq {n : ℕ} (j : Fin (n+1)) (k : Fin n) :
    skip j.val k.val = (j.succAbove k).val := by
  by_cases h : k.castSucc < j
  · rw [Fin.succAbove_of_castSucc_lt _ _ h,skip,if_pos (show k.val < j.val from h)]
    rfl
  rw [Fin.succAbove_of_le_castSucc _ _ (le_of_not_gt h),skip,if_neg (show ¬k.val < j.val from h)]
  rfl

def minor : ℕ → Table → Code
  | 0,_ => num 1
  | n+1,M => total (fun j => mul (parity j (M 0 j))
      (minor n (fun i k => M (i+1) (skip j k)))) (n+1)

theorem minor_cover {n : ℕ} {M : Table} {A : Matrix (Fin n) (Fin n) ℝ[X]}
    (h : ∀ i j, Covers (M i.val j.val) (A i j)) :
    Covers (minor n M) A.det := by
  induction n generalizing M with
  | zero => rw [minor,Matrix.det_fin_zero]; exact Covers.one
  | succ n ih =>
    rw [minor,Matrix.det_succ_row_zero]
    refine sum_cover fun j => (parity_cover j.val (h 0 j)).times (ih ?_)
    intro i k
    simp only [skip_eq,submatrix_apply]
    exact h i.succ (j.succAbove k)

def product (n : ℕ) (A B : Table) : Table := fun i j =>
  total (fun k => mul (A i k) (B k j)) n

lemma product_cover {m n d : ℕ} {u v : Table}
    {A : Matrix (Fin m) (Fin n) ℝ[X]} {B : Matrix (Fin n) (Fin d) ℝ[X]}
    (ha : ∀ i j, Covers (u i.val j.val) (A i j))
    (hb : ∀ i j, Covers (v i.val j.val) (B i j)) (i : Fin m) (j : Fin d) :
    Covers (product n u v i.val j.val) ((A * B) i j) := by
  rw [Matrix.mul_apply]
  exact sum_cover fun k => (ha i k).times (hb k j)

end Pack
end

-- Full.AtomShape
section
open Polynomial Matrix
open scoped Matrix ComplexConjugate
namespace Freq
open Spectral

inductive Atom where
  | zero | one | half | third | negOne | negW | bigW | negK | negH
  deriving DecidableEq

def shape (j i : ℕ) : Atom × Atom × Atom :=
  if j = 0 then
    if i = 0 then (.one,.zero,.zero) else
    if i = 1 then (.zero,.one,.zero) else
    if i = 2 then (.one,.zero,.one) else
    if i = 8 then (.negOne,.negW,.zero) else
    if i = 9 then (.negOne,.zero,.zero) else
    if i = 10 then (.zero,.negOne,.negW) else
    if i = 11 then (.zero,.negOne,.zero) else
    (.zero,.zero,.zero) else
  if j = 1 then
    if i = 3 then (.one,.zero,.zero) else
    if i = 4 then (.zero,.half,.zero) else
    if i = 6 then (.one,.zero,.half) else
    if i = 7 then (.zero,.half,.zero) else
    if i = 8 then (.half,.zero,.zero) else
    if i = 9 then (.negH,.zero,.zero) else
    if i = 10 then (.zero,.half,.zero) else
    if i = 11 then (.zero,.negH,.zero) else
    (.zero,.zero,.zero) else
  if j = 2 then
    if i = 5 then (.one,.zero,.zero) else
    if i = 6 then (.negOne,.zero,.zero) else
    if i = 7 then (.zero,.half,.zero) else
    (.zero,.zero,.zero) else
  if j = 3 then
    if i = 12 then (.one,.zero,.zero) else
    if i = 13 then (.zero,.third,.zero) else
    if i = 14 then (.zero,.zero,.third) else
    (.zero,.zero,.zero) else
  if j = 4 then
    if i = 15 then (.one,.zero,.zero) else
    if i = 16 then (.zero,.third,.zero) else
    (.zero,.zero,.zero) else
  if j = 5 then
    if i = 9 then (.one,.bigW,.zero) else
    if i = 11 then (.zero,.one,.bigW) else
    (.zero,.zero,.zero) else
  if j = 6 then
    if i = 8 then (.negK,.zero,.zero) else
    if i = 10 then (.zero,.negK,.zero) else
    (.zero,.zero,.zero) else
  (.zero,.zero,.zero)

def atom (p : Loop) : Atom → ℝ
  | .zero => 0
  | .one => 1
  | .half => 1/2
  | .third => 1/3
  | .negOne => -1
  | .negW => -p.w
  | .bigW => p.W
  | .negK => -p.K
  | .negH => -p.b₂

def pick (b : Bool) (j : ℕ) : ℕ := if b && j == 5 then 6 else j

def entry (p : Loop) (b : Bool) (j i : ℕ) (u : ℂ) : ℂ :=
  let t := shape (pick b j) i
  atom p t.1 + u * (atom p t.2.1 + u * atom p t.2.2)

def plane (p : Loop) (b : Bool) (s : ℝ) :
    Matrix (Fin 17) (Fin 6) ℂ := Matrix.of fun i j => entry p b j.val i.val (Complex.I*s)

def rot (p : Loop) (s : ℝ) :=
  Complex.exp (-(Complex.I * s)*p.θ)

lemma common (p : Loop) (s : ℝ) (b : Bool) (i : Fin 17) (j : Fin 6) (hj : j ≠ 5) :
    plane p b s i j = plane p false s i j := by
  have hv : j.val ≠ 5 := fun h => hj (Fin.ext h)
  simp [plane,entry,pick,hv]

set_option maxHeartbeats 2400000 in
lemma plane_first (p : Loop) (s : ℝ) (i : Fin 17) (j : Fin 6) (hj : j ≠ 5) :
    p.M s i j = plane p false s i j := by
  fin_cases j <;> try contradiction
  all_goals
    fin_cases i <;>
      simp +decide [Loop.M,Loop.columns,Pi.single_apply,plane,entry,pick,shape,atom] <;> ring_nf <;> simp

set_option maxHeartbeats 1500000 in
lemma plane_last (p : Loop) (s : ℝ) (i : Fin 17) :
    p.M s i 5 = plane p false s i 5 + rot p s * plane p true s i 5 := by
  fin_cases i <;>
    simp +decide [Loop.M,Loop.columns,Pi.single_apply,plane,entry,pick,shape,atom,rot] <;> ring_nf
  simp

lemma rot_unit (p : Loop) (s : ℝ) : conj (rot p s) * rot p s = 1 := by
  rw [Complex.conj_mul',rot,Complex.norm_exp]
  simp

end Freq
end

-- Full.Split
section
open Matrix Complex
open scoped Matrix ComplexConjugate
namespace Freq
open Spectral

abbrev Frame := Matrix (Fin 17) (Fin 6) ℂ

def D (Q : Touch.Coeff) (L R : Frame) :=
  (Lᴴ * complexMatrix Q * R).det

lemma D_flip {Q : Touch.Coeff} (hq : ∀ i j, Q i j = Q j i) (L R : Frame) :
    conj (D Q L R) = D Q R L := by
  have he : (complexMatrix Q)ᴴ = complexMatrix Q := by
    ext i j
    simp [complexMatrix,hq j i]
  change star (Lᴴ * complexMatrix Q * R).det = _
  rw [← Matrix.det_conjTranspose,conjTranspose_mul,conjTranspose_mul,
    conjTranspose_conjTranspose,he,← Matrix.mul_assoc]
  rfl

lemma final_col (p : Loop) (s : ℝ) (L : Matrix (Fin 6) (Fin 17) ℂ)
    (i : Fin 6) :
    (L * p.M s) i 5 = (L * plane p false s) i 5 + rot p s * (L * plane p true s) i 5 := by
  simp only [Matrix.mul_apply,plane_last,Finset.mul_sum,← Finset.sum_add_distrib]
  refine Finset.sum_congr rfl fun k _ => ?_
  ring

lemma change_col (p : Loop) (s : ℝ) (L : Matrix (Fin 6) (Fin 17) ℂ) (b : Bool) :
    (L * p.M s).updateCol 5 (fun i => (L * plane p b s) i 5) = L * plane p b s := by
  ext i j
  by_cases hj : j = 5
  · subst j; rw [updateCol_self]
  rw [updateCol_ne hj,Matrix.mul_apply,Matrix.mul_apply]
  exact Finset.sum_congr rfl fun k _ => congrArg (L i k * ·)
    ((plane_first p s k j hj).trans (common p s b k j hj).symm)

lemma D_split (p : Loop) (Q : Touch.Coeff) (s : ℝ) (L : Frame) :
    D Q L (p.M s) =
      D Q L (plane p false s) + rot p s * D Q L (plane p true s) := by
  let V := Lᴴ * complexMatrix Q
  have he : (fun i => (V*p.M s) i 5) =
      (fun i => (V * plane p false s) i 5) + rot p s • (fun i => (V * plane p true s) i 5) :=
    funext (final_col p s V)
  have hc : (V*p.M s).updateCol 5 (fun i => (V*p.M s) i 5) = V*p.M s :=
    Matrix.updateCol_eq_self _ _
  change (V*p.M s).det = _
  conv_lhs => rw [← hc,he,det_updateCol_add,det_updateCol_smul,change_col,change_col]
  rfl

lemma D_split_left (p : Loop) {Q : Touch.Coeff} (hq : ∀ i j, Q i j = Q j i)
    (s : ℝ) (L : Frame) :
    D Q (p.M s) L = D Q (plane p false s) L + conj (rot p s) * D Q (plane p true s) L := by
  rw [← D_flip hq L (p.M s),D_split,map_add,map_mul,D_flip hq,D_flip hq]

def mixed (p : Loop) (Q : Touch.Coeff) (s : ℝ) (a b : Bool) :=
  D Q (plane p a s) (plane p b s)

lemma gram_split (p : Loop) {Q : Touch.Coeff} (hq : ∀ i j, Q i j = Q j i) (s : ℝ) :
    (p.gram Q s).det = mixed p Q s false false + mixed p Q s true true +
      (rot p s * mixed p Q s false true + conj (rot p s * mixed p Q s false true)) := by
  change D Q (p.M s) (p.M s) = _
  unfold mixed
  rw [D_split_left p hq,D_split,D_split,map_mul,D_flip hq,
    mul_add (conj _),← mul_assoc (conj _),rot_unit,one_mul]
  ring

lemma gram_re (p : Loop) {Q : Touch.Coeff} (hq : ∀ i j, Q i j = Q j i) (s : ℝ) :
    (p.gram Q s).det.re =
      (mixed p Q s false false).re + (mixed p Q s true true).re +
      2 * (mixed p Q s false true).re * Real.cos (s*p.θ) +
      2 * (mixed p Q s false true).im * Real.sin (s*p.θ) := by
  rw [gram_split p hq]
  simp [rot,Complex.exp_re,Complex.exp_im]
  ring

end Freq
end

-- Full.Pencil
section
open Matrix Polynomial
open scoped Matrix ComplexConjugate
namespace Freq
open Spectral

def formal (p : Loop) (b : Bool) (j i : ℕ) (x : ℝ[X]) : ℝ[X] :=
  let t := shape (pick b j) i
  C (atom p t.1) + x * (C (atom p t.2.1) + x * C (atom p t.2.2))

def front (p : Loop) (b : Bool) : Matrix (Fin 6) (Fin 17) ℝ[X] :=
  Matrix.of fun j i => formal p b j.val i.val (-X)

def back (p : Loop) (b : Bool) : Matrix (Fin 17) (Fin 6) ℝ[X] :=
  Matrix.of fun i j => formal p b j.val i.val X

def center (Q : Touch.Coeff) : Matrix (Fin 17) (Fin 17) ℝ[X] :=
  Matrix.of fun i j => C (Q i j)

def pencil (p : Loop) (Q : Touch.Coeff) (a b : Bool) :=
  front p a * center Q * back p b

def take {n : ℕ} (h : n ≤ 6) {R : Type} (M : Matrix (Fin 6) (Fin 6) R) :=
  M.submatrix (Fin.castLE h) (Fin.castLE h)

def ev (s : ℝ) : ℝ[X] →+* ℂ :=
  Polynomial.eval₂RingHom Complex.ofRealHom (Complex.I*s)

lemma back_ev (p : Loop) (b : Bool) (s : ℝ) :
    (back p b).map (ev s) = plane p b s := by
  ext i j
  simp [back,formal,plane,entry,ev]
  exact .inl (mul_comm _ _)

lemma front_ev (p : Loop) (b : Bool) (s : ℝ) :
    (front p b).map (ev s) = (plane p b s)ᴴ := by
  ext i j
  simp [front,formal,plane,entry,ev]
  exact .inl (mul_comm _ _)

lemma center_ev (Q : Touch.Coeff) (s : ℝ) : (center Q).map (ev s) = complexMatrix Q := by
  ext i j
  simp [center,ev,complexMatrix]

lemma pencil_ev (p : Loop) (Q : Touch.Coeff) (a b : Bool) (s : ℝ) :
    (pencil p Q a b).map (ev s) = (plane p a s)ᴴ * complexMatrix Q * plane p b s := by
  rw [pencil,Matrix.map_mul,Matrix.map_mul,front_ev,center_ev,back_ev]

lemma eval_mixed (p : Loop) (Q : Touch.Coeff) (a b : Bool) (s : ℝ) :
    ev s (pencil p Q a b).det = mixed p Q s a b := by
  rw [RingHom.map_det]
  exact congrArg Matrix.det (pencil_ev p Q a b s)

lemma left_small {n : ℕ} (h : n ≤ 5) (h' : n ≤ 6) (i : Fin n) :
    Fin.castLE h' i ≠ 5 := by
  intro he
  have hi : i.val = 5 := congrArg Fin.val he
  omega

lemma eval_leading (p : Loop) (Q : Touch.Coeff) (s : ℝ) {n : ℕ} (h : n ≤ 5) (h' : n ≤ 6) :
    ev s (take h' (pencil p Q false false)).det = (take h' (p.gram Q s)).det := by
  rw [RingHom.map_det]
  have hx : (ev s).mapMatrix (take h' (pencil p Q false false)) =
      take h' ((pencil p Q false false).map (ev s)) := rfl
  rw [hx,pencil_ev]
  congr 1
  ext i j
  have hi := left_small h h' i
  have hj := left_small h h' j
  simp only [take,submatrix_apply,Loop.gram,Matrix.mul_apply,conjTranspose_apply,
    plane_first p s _ _ hi,plane_first p s _ _ hj]

lemma strict_sufficient {M : Matrix (Fin 6) (Fin 6) ℂ}
    (h : ∀ n : ℕ, 0 < n → ∀ h₂ : n ≤ 5,
      0 < (take (h₂.trans (by decide)) M).det.re)
    (k : ℕ) (hk : k ≤ 5) :
    StrictMinors (take (hk.trans (by decide)) M) := by
  induction k with
  | zero => rw [StrictMinors]; trivial
  | succ k ih =>
    rw [StrictMinors]
    exact ⟨h _ (Nat.succ_pos _) hk,ih (by omega)⟩

theorem minor_sufficient (p : Loop) (Q : Touch.Coeff) (s : ℝ)
    (h : ∀ n : ℕ, 0 < n → ∀ h₂ : n ≤ 5,
      0 < (ev s (take (h₂.trans (by decide)) (pencil p Q false false)).det).re)
    (hf : 0 ≤ (p.gram Q s).det.re) :
    MinorTest (p.gram Q s) := by
  refine ⟨hf,?_⟩
  have hh := strict_sufficient (M := p.gram Q s) (fun n hn hn' =>
    (show 0 < (take (hn'.trans (by decide)) (p.gram Q s)).det.re by
      rw [← eval_leading p Q s hn']; exact h n hn hn')) 5 le_rfl
  exact hh

end Freq
end

-- Full.PackGram
section
open Matrix Polynomial
namespace Freq
open Spectral
open Pack (Ball Code Table Covers)

structure Input where
  atoms : Atom → Ball
  q : ℕ → ℕ → Ball

structure Input.Valid (a : Input) (S : ℕ) (p : Loop) (Q : Touch.Coeff) : Prop where
  ha : ∀ j, (a.atoms j).Holds (S * atom p j)
  hq : ∀ i j : Fin 17, (a.q i.val j.val).Holds (S * Q i j)

def share {α : Type} (f : ℕ → α) : ℕ → α
  | 0 => f 0
  | k+1 => f (k+1)

lemma share_eq {α : Type} (f : ℕ → α) (k : ℕ) : share f k = f k := by cases k <;> rfl

def memo (M : Table) : Table := share (fun i => share (M i))

lemma memo_eq (M : Table) : memo M = M := by
  funext i j
  rw [memo,share_eq,share_eq]

def Input.item (a : Input) (b : Bool) (j i : ℕ) (x : Code) : Code :=
  let t := shape (pick b j) i
  Pack.add (Pack.lit (a.atoms t.1)) (Pack.mul x
    (Pack.add (Pack.lit (a.atoms t.2.1)) (Pack.mul x (Pack.lit (a.atoms t.2.2)))))

def Input.left (a : Input) (b : Bool) : Table :=
  memo (fun j i => a.item b j i (Pack.neg Pack.var))
def Input.right (a : Input) (b : Bool) : Table :=
  memo (fun i j => a.item b j i Pack.var)
def Input.middle (a : Input) : Table := memo (fun i j => Pack.lit (a.q i j))

def Input.matrix (a : Input) (u v : Bool) : Table :=
  memo (Pack.product 17 (memo (Pack.product 17 (a.left u) a.middle)) (a.right v))

def Input.det (a : Input) (u v : Bool) (n : ℕ) : Code := Pack.minor n (a.matrix u v)

lemma Input.Valid.item {a : Input} {S : ℕ} {p : Loop} {Q : Touch.Coeff}
    (h : a.Valid S p Q) (b : Bool) (j i : ℕ) {x : Code} {u : ℝ[X]} (hx : Covers x u) :
    Covers (a.item b j i x) (C (S:ℝ) * formal p b j i u) := by
  let t := shape (pick b j) i
  have hg := (Covers.const (h.ha t.1)).plus (hx.times ((Covers.const
    (h.ha t.2.1)).plus (hx.times (Covers.const (h.ha t.2.2)))))
  simp only [map_mul] at hg
  unfold formal
  convert hg using 1 <;> first | rfl | (dsimp only [t]; ring)

theorem Input.Valid.mat {a : Input} {S : ℕ} {p : Loop} {Q : Touch.Coeff}
    (h : a.Valid S p Q) (u v : Bool) (i j : Fin 6) :
    Covers (a.matrix u v i.val j.val) ((C (S:ℝ))^3 * pencil p Q u v i j) := by
  have hl (r : Fin 6) (c : Fin 17) :
      Covers (a.left u r.val c.val) ((C (S:ℝ) • front p u) r c) := by
    rw [left,memo_eq]
    exact h.item u r.val c.val Covers.var.minus
  have hr (r : Fin 17) (c : Fin 6) :
      Covers (a.right v r.val c.val) ((C (S:ℝ) • back p v) r c) := by
    rw [right,memo_eq]
    exact h.item v c.val r.val Covers.var
  have hm (r c : Fin 17) :
      Covers (a.middle r.val c.val) ((C (S:ℝ) • center Q) r c) := by
    rw [middle,memo_eq]
    show Covers (Pack.lit (a.q r.val c.val)) (C (S:ℝ) * C (Q r c))
    rw [← map_mul]
    exact Covers.const (h.hq _ _)
  rw [matrix,memo_eq,memo_eq]
  have he := Pack.product_cover (Pack.product_cover hl hm) hr i j
  simp only [Matrix.smul_mul,Matrix.mul_smul,Matrix.smul_apply,smul_eq_mul] at he
  unfold pencil
  convert he using 1
  ring

theorem Input.Valid.det {a : Input} {S : ℕ} {p : Loop} {Q : Touch.Coeff}
    (h : a.Valid S p Q) (u v : Bool) {n : ℕ} (hn : n ≤ 6) :
    Covers (a.det u v n)
      (C ((S:ℝ)^(3*n)) * (take hn (pencil p Q u v)).det) := by
  let W := take hn (pencil p Q u v)
  have hh (i j : Fin n) :
      Covers (a.matrix u v i.val j.val) ((C (S:ℝ)^3 • W) i j) :=
    h.mat u v (Fin.castLE hn i) (Fin.castLE hn j)
  have h1 := Pack.minor_cover hh
  rw [Matrix.det_smul,Fintype.card_fin,← pow_mul,← map_pow] at h1
  exact h1

end Freq
end

-- Full.Tables
section
open Polynomial Matrix
namespace Pack

def near (x : ℤ) (r : ℕ) : Ball := ⟨x.toNat,(-x).toNat,x.natAbs + r⟩
theorem near_iff {x : ℤ} {y : ℝ} {r : ℕ} :
    (near x r).Holds y ↔ |y - x| ≤ r := by
  have h1 : ((x.toNat:ℕ):ℝ) - ((-x).toNat:ℝ) = x := by
    exact_mod_cast Int.toNat_sub_toNat_neg x
  have h2 : (x.natAbs:ℝ) = (x.toNat:ℝ) + ((-x).toNat:ℝ) := by
    exact_mod_cast (show x.natAbs = x.toNat + (-x).toNat by omega)
  rw [Ball.abs_iff]
  simp only [near,h1,Nat.cast_add,h2,add_sub_cancel_left]

end Pack
namespace Freq
open Spectral
open Pack (Ball Book BookOK Code Covers)

def scale : ℕ := 6 * 10^38
def small : ℕ := 10^10
def bits : ℕ := 2560
def digits : ℕ := 25

structure Raw where
  w : ℕ
  W : ℕ
  K : ℕ
  h : ℕ
  upper : ℕ → ℕ → ℤ

def Raw.coeff (r : Raw) (i j : ℕ) := r.upper (min i j) (max i j)
def Raw.real (r : Raw) : Touch.Coeff := fun i j =>
  (r.coeff i.val j.val : ℝ) / scale

def Raw.atoms (r : Raw) : Atom → Ball
  | .zero => Ball.nat 0
  | .one => Ball.nat scale
  | .half => Ball.nat (scale/2)
  | .third => Ball.nat (scale/3)
  | .negOne => (Ball.nat scale).minus
  | .negW => (Pack.near r.w 2).minus
  | .bigW => Pack.near r.W 2
  | .negK => (Pack.near r.K 2).minus
  | .negH => (Pack.near r.h 2).minus

def Raw.body (r : Raw) (i j : ℕ) : Ball :=
  if i ≤ 1 ∨ j ≤ 1 then Pack.near (r.coeff i j) 2 else Ball.int (r.coeff i j)
def Raw.input (r : Raw) : Input := ⟨r.atoms,r.body⟩

def toBook (xs : List ℤ) : Book := xs.map (fun z => Pack.near z 2)

structure Data where
  raw : Raw
  first : ℕ → Book
  A : Book
  B : Book

def Input.diag (a : Input) : Code := Pack.add (a.det false false 6) (a.det true true 6)
def Input.off (a : Input) : Code := Pack.mul (Pack.num 2) (a.det false true 6)

def Data.leadTest (d : Data) (k : ℕ) :=
  Pack.transcribe bits digits (scale^(3*k)) small (d.raw.input.det false false k) (d.first k)
def Data.sumTest (d : Data) := Pack.transcribe bits digits (scale^18) small d.raw.input.diag d.A
def Data.offTest (d : Data) := Pack.transcribe bits digits (scale^18) small d.raw.input.off d.B

def diag (p : Loop) (Q : Touch.Coeff) :=
  (pencil p Q false false).det + (pencil p Q true true).det
def off (p : Loop) (Q : Touch.Coeff) :=
  C (2:ℝ) * (pencil p Q false true).det

structure Tested (d : Data) : Prop where
  leads : ∀ k : ℕ, 0 < k → k ≤ 5 → d.leadTest k = true
  diag : d.sumTest = true
  off : d.offTest = true

structure Enclosed (d : Data) (p : Loop) (Q : Touch.Coeff) : Prop where
  leads : ∀ k : ℕ, 0 < k → ∀ hk : k ≤ 5,
    BookOK (d.first k) small (take (hk.trans (by decide)) (pencil p Q false false)).det
  diags : BookOK d.A small (diag p Q)
  offs : BookOK d.B small (off p Q)

lemma take_all {R : Type} (M : Matrix (Fin 6) (Fin 6) R) : take le_rfl M = M := by
  ext i j
  rfl

lemma Input.Valid.full {p : Loop} {Q : Touch.Coeff} {a : Input} (h : a.Valid scale p Q)
    (u v : Bool) : Covers (a.det u v 6) (C ((scale^18:ℕ):ℝ) * (pencil p Q u v).det) := by
  rw [Nat.cast_pow]
  have ht := h.det u v le_rfl
  rw [take_all,show (3*6:ℕ) = 18 by decide] at ht
  exact ht

set_option maxRecDepth 4096 in
theorem enclose {d : Data} {p : Loop} {Q : Touch.Coeff}
    (h : d.raw.input.Valid scale p Q) (ht : Tested d) : Enclosed d p Q := by
  have hs : 0 < scale := by decide
  constructor
  · intro k hk h5
    refine Pack.transcribed (pow_pos hs _) ?_ (ht.leads k hk h5)
    rw [Nat.cast_pow]
    exact h.det _ _ _
  · have hg : Covers d.raw.input.diag (C ((scale^18:ℕ):ℝ) * diag p Q) := by
      unfold Input.diag diag
      rw [mul_add]
      exact (h.full false false).plus (h.full true true)
    exact Pack.transcribed (b := bits) (n := digits) (pow_pos hs 18) hg ht.diag
  · have hg : Covers d.raw.input.off (C ((scale^18:ℕ):ℝ) * off p Q) := by
      unfold Input.off off
      rw [mul_left_comm]
      have h' := (Covers.nat 2).times (h.full false true)
      rw [Nat.cast_ofNat] at h'
      exact h'
    exact Pack.transcribed (b := bits) (n := digits) (pow_pos hs 18) hg ht.off

end Freq
end

-- Full.Lists
section
namespace Pack

def Link (s : ℝ) (l : Book) (r : List ℝ) := List.Forall₂ (fun b x => b.Holds (s*x)) l r

lemma Link.length {s : ℝ} {l : Book} {r : List ℝ} (h : Link s l r) :
    l.length = r.length := List.Forall₂.length_eq h

lemma Link.minus {s : ℝ} {l : Book} {r : List ℝ} (h : Link s l r) :
    Link s (l.map Ball.minus) (r.map Neg.neg) := by
  induction h with
  | nil => exact .nil
  | cons h _ ih =>
    rw [List.map_cons,List.map_cons]
    exact .cons (by rw [mul_neg];exact h.minus) ih

def eval : List ℝ → ℝ → ℝ
  | [],_ => 0
  | c::r,x => c+x*eval r x
def d1 : List ℝ → ℝ → ℝ
  | [],_ => 0
  | _::r,x => eval r x+x*d1 r x
def d2 : List ℝ → ℝ → ℝ
  | [],_ => 0
  | _::r,x => 2*d1 r x+x*d2 r x

lemma eval_neg (r : List ℝ) (x : ℝ) : eval (r.map Neg.neg) x = -eval r x := by
  induction r with
  | nil => simp [eval]
  | cons c r ih => simp only [List.map_cons,eval,ih];ring

lemma derivatives (r : List ℝ) (x : ℝ) :
    HasDerivAt (eval r) (d1 r x) x ∧ HasDerivAt (d1 r) (d2 r x) x := by
  induction r with
  | nil =>
    simp only [show eval [] = fun _ => 0 from funext fun t => eval.eq_1 t,
      show d1 [] = fun _ => 0 from funext fun t => d1.eq_1 t,d2]
    exact ⟨hasDerivAt_const _ _,hasDerivAt_const _ _⟩
  | cons c r ih =>
    rw [show eval (c::r) = fun t => c+t*eval r t from by funext t; rw [eval],
      show d1 (c::r) = fun t => eval r t+t*d1 r t from by funext t; rw [d1],d2]
    constructor
    · simpa only [one_mul] using (((hasDerivAt_id' x).fun_mul ih.1).const_add c)
    refine (ih.1.add ((hasDerivAt_id' x).fun_mul ih.2)).congr_deriv ?_
    ring

def hom (a b : Code) : Book → Code
  | [] => num 0
  | c::l => add (mul (lit c) (power b (l.length+1))) (mul a (hom a b l))
def hom1 (a b : Code) : Book → Code
  | [] => num 0
  | _::l => add (mul b (hom a b l)) (mul a (hom1 a b l))
def hom2 (a b : Code) : Book → Code
  | [] => num 0
  | _::l => add (mul (mul (num 2) b) (hom1 a b l)) (mul a (hom2 a b l))

theorem hom_ok {s x d t : ℝ} {a b : Code} {l : Book} {r : List ℝ}
    (h : Link s l r) (ha : At t a (x*d)) (hb : At t b d) :
    At t (hom a b l) (s*d^l.length*eval r x) ∧
    At t (hom1 a b l) (s*d^l.length*d1 r x) ∧
    At t (hom2 a b l) (s*d^l.length*d2 r x) := by
  induction h with
  | nil => simp only [hom,hom1,hom2,eval,d1,d2,mul_zero]; exact ⟨At.zero _,At.zero _,At.zero _⟩
  | @cons c v l r h _ ih =>
    rw [hom,hom1,hom2,List.length_cons,eval,d1,d2]
    refine ⟨?_,?_,?_⟩
    · have ht : At t (lit c) (s*v) := At.const h
      convert (ht.times (hb.pow (l.length+1))).plus (ha.times ih.1) using 1
      rw [pow_succ]; ring
    · convert (hb.times ih.1).plus (ha.times ih.2.1) using 1
      rw [pow_succ]; ring
    convert (((At.two t).times hb).times ih.2.1).plus (ha.times ih.2.2) using 1
    rw [pow_succ]; ring

end Pack
end

-- Full.Project
section
open Polynomial
open scoped ComplexConjugate
namespace Freq
open Pack (Ball Book BookOK Link)
open Spectral

def project : Book → Book × Book
  | [] => ([],[])
  | c::l =>
    let z := project l
    (c::z.2.map Ball.minus,Ball.nat 0::z.1)

lemma sizes (l : Book) : (project l).1.length = l.length ∧ (project l).2.length = l.length := by
  induction l with
  | nil => simp [project]
  | cons a l ih => simp [project,ih.1,ih.2]

lemma ev_C (x t : ℝ) : ev t (C x) = (x:ℂ) := by simp [ev]
lemma ev_X (t : ℝ) : ev t X = Complex.I*t := by simp [ev]

lemma ev_neg (p : ℝ[X]) (s : ℝ) : ev (-s) p = conj (ev s p) := by
  induction p using Polynomial.induction_on' with
  | add p q hp hq => rw [map_add,map_add,map_add,hp,hq]
  | monomial n a =>
    rw [← C_mul_X_pow_eq_monomial]
    simp only [map_mul,map_pow,ev_C,ev_X,Complex.conj_ofReal,Complex.conj_I,Complex.ofReal_neg]
    rw [mul_neg,neg_mul]

lemma step (p : ℝ[X]) (x : ℝ) :
    (ev x p).re = p.coeff 0 - x * (ev x (divX p)).im ∧
    (ev x p).im = x * (ev x (divX p)).re := by
  have he := congrArg (ev x) (X_mul_divX_add p)
  rw [map_add,map_mul,ev_X,ev_C] at he
  rw [← he]
  simp [Complex.mul_re,Complex.mul_im]
  ring

theorem project_ok {l : Book} {p : ℝ[X]} (h : BookOK l small p) :
    ∃ r i : List ℝ, Link small (project l).1 r ∧ Link small (project l).2 i ∧
      (∀ s : ℝ, (ev s p).re = Pack.eval r s) ∧ (∀ s : ℝ, (ev s p).im = Pack.eval i s) := by
  induction l generalizing p with
  | nil =>
    have hs : (small:ℝ) ≠ 0 := by norm_num [small]
    have hz : p = 0 := by
      ext j
      have ht := h j
      simp [Pack.get,Ball.Holds,Ball.nat] at ht
      rw [coeff_zero]
      exact (mul_eq_zero.mp (le_antisymm ht.2 ht.1)).resolve_left hs
    exact ⟨[],[],.nil,.nil,by simp [hz,Pack.eval],by simp [hz,Pack.eval]⟩
  | cons a l ih =>
    have k : BookOK l small (divX p) := fun j => by rw [coeff_divX];exact h (j+1)
    obtain ⟨r,i,hr,hi,h₁,h₂⟩ := ih k
    refine ⟨p.coeff 0 :: i.map Neg.neg,0::r,.cons (h 0) hi.minus,
      .cons (by simpa using (Ball.nat_holds 0)) hr,?_,?_⟩
    · intro s
      rw [(step p s).1,h₂,Pack.eval,Pack.eval_neg]
      ring
    intro s
    rw [(step p s).2,h₁,Pack.eval,zero_add]

def Data.r (d : Data) := (project d.A).1
def Data.u (d : Data) := (project d.B).1
def Data.v (d : Data) := (project d.B).2

structure Series where
  a : List ℝ
  b : List ℝ
  c : List ℝ

structure Tracks (d : Data) (f : Series) : Prop where
  a : Link small d.r f.a
  b : Link small d.u f.b
  c : Link small d.v f.c

def Series.f (g : Series) (θ x : ℝ) :=
  Pack.eval g.a x + Pack.eval g.b x * Real.cos (x*θ) + Pack.eval g.c x * Real.sin (x*θ)

def Describes (g : Series) (p : Loop) (Q : Touch.Coeff) : Prop :=
  (∀ x, (ev x (diag p Q)).re = Pack.eval g.a x) ∧
  (∀ x, (ev x (off p Q)).re = Pack.eval g.b x) ∧
  (∀ x, (ev x (off p Q)).im = Pack.eval g.c x)

theorem series_of {d : Data} {p : Loop} {Q : Touch.Coeff} (h : Enclosed d p Q) :
    ∃ g, Tracks d g ∧ Describes g p Q := by
  obtain ⟨a,_,ha,_,h1,_⟩ := project_ok h.diags
  obtain ⟨b,c,hb,hc,h2,h3⟩ := project_ok h.offs
  exact ⟨⟨a,b,c⟩,⟨ha,hb,hc⟩,h1,h2,h3⟩

lemma map_pair {f : ℝ[X] →+* ℂ} {a b : ℝ[X]} {u v : ℂ}
    (hu : f a = u) (hv : f b = v) : (f (a+b)).re = u.re + v.re := by
  rw [map_add,hu,hv,Complex.add_re]

lemma map_const_mul {f : ℝ[X] →+* ℂ} {a b : ℝ[X]} {u v : ℂ}
    (hu : f a = u) (hv : f b = v) : f (a*b) = u*v := by
  rw [map_mul,hu,hv]

lemma diag_re (p : Loop) (Q : Touch.Coeff) (s : ℝ) :
    (ev s (diag p Q)).re = (mixed p Q s false false).re + (mixed p Q s true true).re := by
  unfold diag
  exact map_pair (eval_mixed p Q false false s) (eval_mixed p Q true true s)

lemma off_ev (p : Loop) (Q : Touch.Coeff) (s : ℝ) :
    ev s (off p Q) = 2 * mixed p Q s false true := by
  have hc : ev s (C (2:ℝ)) = 2 := by rw [ev_C];norm_num
  unfold off
  exact map_const_mul hc (eval_mixed p Q false true s)

lemma Describes.exact {g : Series} {p : Loop} {Q : Touch.Coeff} (h : Describes g p Q)
    (hq : ∀ i j, Q i j = Q j i) (s : ℝ) :
    (p.gram Q s).det.re = g.f p.θ s := by
  unfold Series.f
  rw [gram_re p hq]
  have ha := h.1 s
  have hb := h.2.1 s
  have hc := h.2.2 s
  rw [diag_re] at ha
  rw [off_ev] at hb hc
  simp only [Complex.mul_re,Complex.mul_im,Complex.re_ofNat,Complex.im_ofNat,
    zero_mul,sub_zero,add_zero] at hb hc
  rw [ha,hb,hc]

lemma Describes.even {g : Series} {p : Loop} {Q : Touch.Coeff} (h : Describes g p Q)
    (x θ : ℝ) : g.f θ (-x) = g.f θ x := by
  unfold Series.f
  simp only [← h.1,← h.2.1,← h.2.2,ev_neg,Complex.conj_re,Complex.conj_im,
    neg_mul,Real.cos_neg,Real.sin_neg,mul_neg,neg_neg]

end Freq
end

-- Full.Arc
section
open Set Filter Topology Real
namespace Freq

lemma arc {A B C a b y : ℝ} (hy : y ∈ Icc a b) (hlen : b-a ≤ π)
    (ha : 0 ≤ A+B*cos a+C*sin a) (hb : 0 ≤ A+B*cos b+C*sin b)
    (hd : 0 ≤ B*sin b-C*cos b) :
    0 ≤ A+B*cos y+C*sin y := by
  let f := fun x : ℝ => A+B*cos x+C*sin x
  have hc : Continuous f := by unfold f;fun_prop
  obtain ⟨u,hu,hm⟩ := isCompact_Icc.exists_isMinOn ⟨y,hy⟩ hc.continuousOn
  apply le_trans _ (hm hy)
  by_contra! hn
  have h₁ : a < u := lt_of_le_of_ne hu.1 (by rintro rfl;exact hn.not_ge ha)
  have h₂ : u < b := lt_of_le_of_ne hu.2 (by rintro rfl;exact hn.not_ge hb)
  have hm' : IsLocalMin f u := by
    filter_upwards [Icc_mem_nhds h₁ h₂] with x hx
    exact hm hx
  have hz : B*(-sin u)+C*cos u = 0 := hm'.hasDerivAt_eq_zero
    ((((Real.hasDerivAt_cos u).const_mul B).const_add A).add ((Real.hasDerivAt_sin u).const_mul C))
  have he : B*sin b-C*cos b = (B*cos u+C*sin u)*sin (b-u) := by
    conv_lhs => rw [show b = b-u+u by ring,Real.sin_add,Real.cos_add]
    linear_combination -cos (b-u)*hz
  have hs := Real.sin_pos_of_pos_of_lt_pi (sub_pos.mpr h₂) (show b-u < π by linarith)
  rw [he] at hd
  have hp := nonneg_of_mul_nonneg_left hd hs
  have hf : B*cos b+C*sin b = (B*cos u+C*sin u)*cos (b-u) := by
    conv_lhs => rw [show b = b-u+u by ring,Real.cos_add,Real.sin_add]
    linear_combination sin (b-u)*hz
  have hle := mul_le_of_le_one_right hp (Real.cos_le_one (b-u))
  unfold f at hn
  linarith only [hf,hle,hn,hb]

lemma all_angles {A B C x : ℝ} (ha : 0 ≤ A) (hm : 0 ≤ A*A-(B*B+C*C)) :
    0 ≤ A+B*cos x+C*sin x := by
  by_contra! hn
  have he : (B*cos x+C*sin x)^2 + (B*sin x-C*cos x)^2 = B*B+C*C := by
    linear_combination (B^2+C^2)*(Real.sin_sq_add_cos_sq x)
  have hh := mul_neg_of_neg_of_pos hn
    (show 0 < A-(B*cos x+C*sin x) by linarith only [ha,hn])
  linarith only [he,hh,sq_nonneg (B*sin x-C*cos x),hm]

lemma double_min {f f' f'' : ℝ → ℝ} {l u t : ℝ} (hone : (1:ℝ) ∈ Icc l u)
    (ht : t ∈ Icc l u) (h : ∀ x, HasDerivAt f (f' x) x)
    (hd : ∀ x, HasDerivAt f' (f'' x) x) (h0 : f 1 = 0) (h1 : HasDerivAt f 0 1)
    (hpp : ∀ x ∈ Ioo l u, 0 ≤ f'' x) : 0 ≤ f t := by
  have hc : Differentiable ℝ f := fun x => (h x).differentiableAt
  have hc' : Differentiable ℝ f' := fun x => (hd x).differentiableAt
  have hm : MonotoneOn f' (Icc l u) := by
    refine monotoneOn_of_deriv_nonneg (convex_Icc l u)
      hc'.continuous.continuousOn hc'.differentiableOn ?_
    rw [interior_Icc]
    intro x hx
    rw [(hd x).deriv]
    exact hpp x hx
  have h₁ : f' 1 = 0 := (h 1).unique h1
  rw [← h0]
  rcases le_total t 1 with hle|hge
  · have hn : AntitoneOn f (Icc l 1) := by
      refine antitoneOn_of_deriv_nonpos (convex_Icc _ _) hc.continuous.continuousOn
        hc.differentiableOn ?_
      rw [interior_Icc]
      intro x hx
      rw [(h x).deriv,← h₁]
      exact hm ⟨hx.1.le,hx.2.le.trans hone.2⟩ hone hx.2.le
    exact hn ⟨ht.1,hle⟩ ⟨hone.1,le_rfl⟩ hle
  have hn : MonotoneOn f (Icc 1 u) := by
    refine monotoneOn_of_deriv_nonneg (convex_Icc _ _) hc.continuous.continuousOn
      hc.differentiableOn ?_
    rw [interior_Icc]
    intro x hx
    rw [(h x).deriv,← h₁]
    exact hm hone ⟨hone.1.trans hx.1.le,hx.2.le⟩ hx.1.le
  exact hn ⟨le_rfl,hone.2⟩ ⟨hge,ht.2⟩ hge

end Freq
end

-- Full.Tail
section
namespace Freq
open Pack (Code Book Link Ray At)
open Spectral

lemma s_pos : 0 < (small:ℝ) := by norm_num [small]

def leadCell (l : Book) (r : Ray) : Bool :=
  Pack.checkPos 768 48 (Pack.hom r.a r.b (project l).1)

def leadPass (l : Book) := Pack.chain (leadCell l) 0 0 [100,200]

lemma pos_poly {l : Book} {p : Polynomial ℝ} (h : Pack.BookOK l small p)
    (hv : leadPass l = true) (s : ℝ) : 0 < (ev s p).re := by
  suffices hh : ∀ x : ℝ, 0 ≤ x → 0 < (ev x p).re by
    rcases le_total 0 s with hs|hs
    · exact hh s hs
    have hz := hh (-s) (neg_nonneg.mpr hs)
    rwa [ev_neg,Complex.conj_re] at hz
  obtain ⟨a,_,ha,_,he,_⟩ := project_ok h
  intro x hx
  rw [he]
  have hr : (Ray.mk 0 0).has x := ⟨by simpa [Pack.at100],Or.inl rfl⟩
  refine Pack.chain_sound hv ?_ hr
  intro r h1 h2
  obtain ⟨t,d,ht,hd,hx',hd'⟩ := Ray.maps h1
  have hp := (Pack.hom_ok ha hx' hd').1.pos ht (b := 768) (n := 48) h2
  exact pos_of_mul_pos_right hp (mul_pos s_pos (pow_pos hd _)).le

theorem leads {d : Data} {p : Loop} {Q : Touch.Coeff} (h : Enclosed d p Q)
    (hv : ∀ k, 0 < k → k ≤ 5 → leadPass (d.first k) = true) (s : ℝ) :
    ∀ k, 0 < k → ∀ hk : k ≤ 5,
    0 < (ev s (take (hk.trans (by decide)) (pencil p Q false false)).det).re :=
  fun k h₁ h₂ => pos_poly (h.leads k h₁ h₂) (hv k h₁ h₂) s

def Data.lengthOK (d : Data) := decide (d.A.length = d.B.length+1)

def valA (d : Data) (r : Ray) : Code := Pack.hom r.a r.b d.r
def valB (d : Data) (r : Ray) : Code := Pack.mul r.b (Pack.hom r.a r.b d.u)
def valC (d : Data) (r : Ray) : Code := Pack.mul r.b (Pack.hom r.a r.b d.v)
def size (d : Data) (z : ℝ) := (small:ℝ)*z^d.A.length

lemma size_pos (d : Data) {z : ℝ} (hz : 0 < z) : 0 < size d z :=
  mul_pos s_pos (pow_pos hz _)

lemma values {d : Data} {g : Series} (h : Tracks d g) (hl : d.lengthOK = true)
    {r : Ray} {x t z : ℝ} (ha : At t r.a (x*z)) (hb : At t r.b z) :
    At t (valA d r) (size d z*Pack.eval g.a x) ∧
    At t (valB d r) (size d z*Pack.eval g.b x) ∧
    At t (valC d r) (size d z*Pack.eval g.c x) := by
  have h1 := (Pack.hom_ok h.a ha hb).1
  have h2 := hb.times (Pack.hom_ok h.b ha hb).1
  have h3 := hb.times (Pack.hom_ok h.c ha hb).1
  have he : d.A.length = d.B.length+1 := of_decide_eq_true hl
  rw [show d.r.length = d.A.length from (sizes _).1] at h1
  have eqn (y : ℝ) : z*(small*z^d.B.length*y) = size d z*y := by
    rw [size,he,pow_succ];ring
  rw [show d.u.length = d.B.length from (sizes _).1,eqn] at h2
  rw [show d.v.length = d.B.length from (sizes _).2,eqn] at h3
  exact ⟨h1,h2,h3⟩

def ampCheck (d : Data) (r : Ray) : Bool :=
  let a := valA d r
  let b := valB d r
  let c := valC d r
  Pack.check 768 48 a && Pack.check 768 48
    (Pack.sub (Pack.mul a a) (Pack.add (Pack.mul b b) (Pack.mul c c)))

lemma tail {d : Data} {g : Series} (h : Tracks d g) (hl : d.lengthOK = true)
    {L : ℕ} (hv : ampCheck d ⟨L,0⟩ = true)
    {x : ℝ} (hx : Pack.at100 L ≤ x) (θ : ℝ) : 0 ≤ g.f θ x := by
  let r : Ray := ⟨L,0⟩
  have hr : r.has x := ⟨hx,Or.inl rfl⟩
  obtain ⟨t,z,ht,hz,ha,hb⟩ := Ray.maps hr
  obtain ⟨a,b,c⟩ := values h hl ha hb
  simp only [ampCheck,Bool.and_eq_true] at hv
  have h₀ := a.nn ht hv.1
  have h₁ := ((a.times a).diff ((b.times b).plus (c.times c))).nn ht hv.2
  have hp := size_pos d hz
  apply nonneg_of_mul_nonneg_right _ hp
  rw [Series.f,mul_add,mul_add,← mul_assoc (size d z) (Pack.eval g.b x),
    ← mul_assoc (size d z) (Pack.eval g.c x)]
  exact all_angles h₀ h₁

end Freq
end

-- Full.Trig
section
open Complex Finset
namespace Trig

def sign (s : Bool) (k : ℕ) : ℤ :=
  let j := if s then 1 else 0
  if k%4 = j then 1 else if k%4 = j+2 then -1 else 0

lemma ipow (k : ℕ) : (sign false k : ℂ) + (sign true k : ℂ)*I = I^k := by
  rw [Complex.I_pow_eq_pow_mod]
  have h : k%4 < 4 := Nat.mod_lt _ (by decide)
  unfold sign
  generalize (k%4) = j at *
  interval_cases j <;> norm_num [Complex.I_sq,Complex.I_pow_three]

def num (s : Bool) (a d : ℕ) : ℕ → ℤ
  | 0 => 0
  | n+1 => ((n+1:ℕ)*d:ℕ) * (num s a d n + sign s n * (a^n:ℕ))

def den (d n : ℕ) := n.factorial*d^n

def value (a d n : ℕ) : ℂ :=
  (num false a d n : ℂ) + (num true a d n:ℂ)*I

lemma den_pos (d n : ℕ) (h : 0 < d) : 0 < den d n :=
  Nat.mul_pos (Nat.factorial_pos _) (pow_pos h _)

lemma num_succ (a d k : ℕ) :
    value a d (k+1) = ((k:ℂ)+1)*d*(value a d k + (a:ℂ)^k*I^k) := by
  unfold value
  rw [num,num,← ipow]
  push_cast
  ring

theorem sum_scaled (a d n : ℕ) (h : 0 < d) :
    value a d n = den d n * ∑ i ∈ range n, (↑((a:ℝ)/d)*I)^i/(i.factorial:ℂ) := by
  induction n with
  | zero => simp [value,num]
  | succ n ih =>
    have hd : (d:ℂ) ≠ 0 := by exact_mod_cast h.ne'
    have hf : (n.factorial:ℂ) ≠ 0 := by exact_mod_cast (Nat.factorial_pos _).ne'
    rw [num_succ,ih,Finset.sum_range_succ,den,den,Nat.factorial_succ]
    push_cast
    rw [pow_succ (d:ℂ), mul_pow ((a:ℂ)/d) I n, div_pow]
    field_simp

theorem both (a d n : ℕ) (hd : 0 < d) (ha : 2*a ≤ (n+1)*d) :
    |(den d n:ℝ)*Real.cos ((a:ℝ)/d) - (num false a d n:ℝ)| ≤ 2*(a:ℝ)^n ∧
    |(den d n:ℝ)*Real.sin ((a:ℝ)/d) - (num true a d n:ℝ)| ≤ 2*(a:ℝ)^n := by
  let z : ℂ := ↑((a:ℝ)/d)*I
  have hz : ‖z‖ = (a:ℝ)/d := by
    simp [z]
  have hs : ‖z‖ / (n.succ:ℝ) ≤ 1/2 := by
    rw [hz,div_div,div_le_div_iff₀ (by positivity) (by positivity)]
    have : 2*(a:ℝ) ≤ ((n:ℝ)+1)*d := by exact_mod_cast ha
    push_cast
    linarith
  have hu := Complex.exp_bound' hs
  have hb : ‖(den d n:ℂ)*Complex.exp z-value a d n‖ ≤ 2*(a:ℝ)^n := by
    rw [sum_scaled _ _ _ hd,← mul_sub,norm_mul,Complex.norm_natCast]
    apply (mul_le_mul_of_nonneg_left hu (Nat.cast_nonneg _)).trans
    rw [hz,den,Nat.cast_mul,Nat.cast_pow,div_pow]
    have hf : 0 < (n.factorial:ℝ) := by positivity
    exact le_of_eq (by field_simp)
  have hr := (Complex.abs_re_le_norm _).trans hb
  have hi := (Complex.abs_im_le_norm _).trans hb
  simp only [Complex.sub_re,Complex.sub_im,Complex.mul_re,Complex.mul_im,Complex.natCast_re,
    Complex.natCast_im,z,Complex.exp_ofReal_mul_I_re,Complex.exp_ofReal_mul_I_im,value,
    Complex.add_re,Complex.add_im,Complex.I_re,Complex.I_im,Complex.intCast_re,Complex.intCast_im,
    mul_zero,zero_mul,mul_one,sub_zero,add_zero,zero_add] at hr hi
  exact ⟨hr,hi⟩

def bounds (s : Bool) (a d n : ℕ) (l u : ℤ) (m : ℕ) : Bool :=
  decide (2*a ≤ (n+1)*d) &&
    decide (l*den d n ≤ (num s a d n - 2*(a^n:ℕ))*m) &&
    decide ((num s a d n + 2*(a^n:ℕ))*m ≤ u*den d n)

theorem bound_sound {s : Bool} {a d n m : ℕ} {l u : ℤ}
    (hd : 0 < d) (hm : 0 < m) (h : bounds s a d n l u m = true) :
    let f := if s then Real.sin else Real.cos
    (l:ℝ)/m ≤ f ((a:ℝ)/d) ∧ f ((a:ℝ)/d) ≤ (u:ℝ)/m := by
  simp only [bounds,Bool.and_eq_true,decide_eq_true_eq] at h
  let f := if s then Real.sin else Real.cos
  let x := f ((a:ℝ)/d)
  have he : |(den d n:ℝ)*x - (num s a d n:ℝ)| ≤ 2*(a:ℝ)^n := by
    cases s
    · exact (both a d n hd h.1.1).1
    · exact (both a d n hd h.1.1).2
  have ha : (l:ℝ)*den d n ≤ ((num s a d n:ℝ) - 2*(a:ℝ)^n)*m := by exact_mod_cast h.1.2
  have hb : ((num s a d n:ℝ) + 2*(a:ℝ)^n)*m ≤ (u:ℝ)*den d n := by exact_mod_cast h.2
  obtain ⟨h₁,h₂⟩ := abs_le.mp he
  have hp : 0 < (den d n:ℝ) := Nat.cast_pos.mpr (den_pos _ _ hd)
  have hq : 0 < (m:ℝ) := Nat.cast_pos.mpr hm
  change (l:ℝ)/m ≤ x ∧ x ≤ (u:ℝ)/m
  rw [div_le_iff₀ hq,le_div_iff₀ hq]
  constructor
  · apply le_of_mul_le_mul_right _ hp
    linarith only [ha,mul_le_mul_of_nonneg_right h₁ hq.le]
  apply le_of_mul_le_mul_right _ hp
  linarith only [hb,mul_le_mul_of_nonneg_right h₂ hq.le]

end Trig
end

-- Full.Taylor
section
open Finset Complex
namespace Trig

def order : ℕ := 54
def fn (s : Bool) : ℝ → ℝ := if s then Real.sin else Real.cos
def projection (s : Bool) : ℂ → ℝ := if s then Complex.im else Complex.re

def coeff (s : Bool) (d : ℝ) (k : ℕ) :=
  (sign s k:ℝ)*(d^k/(k.factorial:ℝ))

lemma term_proj (s : Bool) (d x : ℝ) (k : ℕ) :
    projection s ((↑(x*d)*I)^k/(k.factorial:ℂ)) = coeff s d k*x^k := by
  have h₀ : (↑(x*d)*I)^k/(k.factorial:ℂ) =
      (↑((x*d)^k/k.factorial:ℝ):ℂ)*(↑(sign false k)+↑(sign true k)*I) := by
    rw [ipow,mul_pow]
    push_cast
    ring
  rw [h₀]
  have hx (y : ℝ) : projection s ((y:ℂ)*(↑(sign false k)+↑(sign true k)*I)) = y * sign s k := by
    cases s <;> simp [projection]
  rw [hx,coeff,mul_pow]
  ring

lemma partial_proj (s : Bool) (d x : ℝ) (n : ℕ) :
    projection s (∑ k ∈ range n, (↑(x*d)*I)^k/(k.factorial:ℂ)) =
      ∑ k ∈ range n, coeff s d k*x^k := by
  simp_rw [← term_proj]
  cases s <;> simp [projection]

lemma proj_bound (s : Bool) (x : ℝ) (z : ℂ) :
    |fn s x - projection s z| ≤ ‖Complex.exp ((x:ℂ)*I) - z‖ := by
  cases s
  · simpa only [fn,projection,if_false,Bool.false_eq_true,Complex.sub_re,
      Complex.exp_ofReal_mul_I_re] using Complex.abs_re_le_norm (Complex.exp ((x:ℂ)*I) - z)
  simpa only [fn,projection,if_true,Complex.sub_im,Complex.exp_ofReal_mul_I_im] using
    Complex.abs_im_le_norm (Complex.exp ((x:ℂ)*I) - z)

lemma polynomial_append (l : List ℝ) (c x : ℝ) :
    Pack.eval (l++[c]) x = Pack.eval l x + c*x^l.length := by
  induction l with
  | nil => simp [Pack.eval]
  | cons a l ih =>
    simp only [List.cons_append,Pack.eval,ih,List.length_cons,pow_succ]
    ring

lemma polynomial_repr (f : ℕ → ℝ) (n : ℕ) (x : ℝ) :
    Pack.eval ((List.range n).map f) x = ∑ k ∈ range n, f k*x^k := by
  induction n with
  | zero => simp [Pack.eval]
  | succ n ih =>
    rw [List.range_succ,List.map_append,List.map_singleton,polynomial_append,ih,
      List.length_map,List.length_range,Finset.sum_range_succ]

theorem projection_remainder {d x : ℝ} (hd : 0 ≤ d) (hd' : d ≤ 2)
    (hx : 0 ≤ x) (hx' : x ≤ 5) (s : Bool) :
    ∃ r : ℝ, |r| ≤ 2*(2:ℝ)^order/order.factorial ∧
      fn s (x*d) = Pack.eval (((List.range order).map (coeff s d))++[r]) x := by
  have hz : ‖(↑(x*d):ℂ)*I‖ = x*d := by simp [abs_of_nonneg hx,abs_of_nonneg hd]
  have hb : ‖(↑(x*d):ℂ)*I‖ / (order.succ:ℝ) ≤ 1/2 := by
    rw [hz,div_le_iff₀ (by positivity)]
    have hh := mul_le_mul hx' hd' hd (by norm_num)
    norm_num [order]
    linarith only [hh]
  have h1 := (proj_bound s _ _).trans (Complex.exp_bound' hb)
  rw [partial_proj,hz,mul_pow] at h1
  let y := fn s (x*d) - ∑ k ∈ range order, coeff s d k * x^k
  let M := 2*(2:ℝ)^order/order.factorial
  have h2 : |y| ≤ M*x^order := by
    refine h1.trans ?_
    have he := mul_le_mul_of_nonneg_right
      (div_le_div_of_nonneg_right (mul_le_mul_of_nonneg_left
       (pow_le_pow_left₀ hd hd' order) (pow_nonneg hx order))
        (Nat.cast_nonneg (α := ℝ) order.factorial)) (by norm_num : (0:ℝ) ≤ 2)
    unfold M
    exact he.trans_eq (by ring)
  have h3 : ∃ r : ℝ, |r| ≤ M ∧ y = r*x^order := by
    by_cases he : x^order = 0
    · rw [he,mul_zero,abs_nonpos_iff] at h2
      exact ⟨0,by rw [abs_zero];unfold M;positivity,by simp [h2]⟩
    refine ⟨y/x^order,?_,(div_mul_cancel₀ _ he).symm⟩
    rw [abs_div,abs_of_nonneg (pow_nonneg hx _),div_le_iff₀
      (lt_of_le_of_ne (pow_nonneg hx _) (Ne.symm he))]
    exact h2
  obtain ⟨r,hr,he⟩ := h3
  refine ⟨r,hr,?_⟩
  rw [polynomial_append,List.length_map,List.length_range,polynomial_repr]
  unfold y at he
  linarith only [he]

end Trig
end

-- Full.Tight
section
open Polynomial Matrix
namespace Tight
open Grid Freq Spectral

lemma rational_power {a b c d p q : ℕ} {g : ℝ}
    (hb : 0 < b) (hd : 0 < d) (hq : 0 < q) (he : g*q = (p:ℝ)) :
    (((a:ℝ)/b)^g ≤ (c:ℝ)/d ↔ a^p*d^q ≤ c^q*b^p) ∧
    ((c:ℝ)/d ≤ ((a:ℝ)/b)^g ↔ c^q*b^p ≤ a^p*d^q) := by
  have ha : 0 ≤ (a:ℝ)/b := by positivity
  have hc : 0 ≤ (c:ℝ)/d := by positivity
  have hpow : (((a:ℝ)/b)^g)^q = (a:ℝ)^p/b^p := by
    rw [← Real.rpow_mul_natCast ha,he,Real.rpow_natCast,div_pow]
  constructor
  · rw [← pow_le_pow_iff_left₀ (Real.rpow_nonneg ha _) hc hq.ne',hpow,div_pow,
      div_le_div_iff₀ (by positivity) (by positivity)]
    norm_cast
  rw [← pow_le_pow_iff_left₀ hc (Real.rpow_nonneg ha _) hq.ne',hpow,div_pow,
    div_le_div_iff₀ (by positivity) (by positivity)]
  norm_cast

lemma basal {m : Model} (s : Scale m) {x y r : ℝ}
    (hx : 0 < x) (hy : 0 < y) (hr : 0 < r)
    (h : (x/m.α)^m.γ ≤ r) (k : r ≤ (y/m.α)^m.γ)
    (h1 : x*(m.e+m.a*(m.d*(r/(1+r))/m.c)) ≤ m.b)
    (h2 : m.b ≤ y*(m.e+m.a*(m.d*(r/(1+r))/m.c))) :
    x ≤ s.E.1 ∧ s.E.1 ≤ y := by
  apply s.bracket
  · rw [Model.H,le_div_iff₀ (m.drain_pos x)]
    apply le_trans _ h1
    exact mul_le_mul_of_nonneg_left (add_le_add le_rfl (mul_le_mul_of_nonneg_left
      (div_le_div_of_nonneg_right (m.secretion_upper hx h) m.hc.le) m.ha.le)) hx.le
  rw [Model.H,div_le_iff₀ (m.drain_pos y)]
  exact h2.trans (mul_le_mul_of_nonneg_left
    (add_le_add le_rfl (mul_le_mul_of_nonneg_left (div_le_div_of_nonneg_right
      (m.secretion_lower hy hr k) m.hc.le) m.ha.le)) hy.le)

def h2 {m : Model} (s : Scale m) := m.γ*(1-s.ρ)/(2*(1+s.ρ))

lemma scaled {m : Model} (s : Scale m) {l u r R k K h H : ℝ}
    (_hl : 0 < l) (hg : l ≤ s.E.1 ∧ s.E.1 ≤ u) (hr : 0 < r) (hr' : R < 1)
    (hb : r ≤ s.ρ ∧ s.ρ ≤ R)
    (hu : 0 ≤ 1-m.e*u/m.b)
    (hk : k ≤ (1-m.e*u/m.b)*m.γ/(1+R))
    (hK : (1-m.e*l/m.b)*m.γ/(1+r) ≤ K)
    (hh : h ≤ m.γ*(1-R)/(2*(1+R)))
    (hH : m.γ*(1-r)/(2*(1+r)) ≤ H) :
    (k ≤ s.K ∧ s.K ≤ K) ∧ (h ≤ h2 s ∧ h2 s ≤ H) := by
  have hr0 := hr.trans_le hb.1
  have hR := hr0.trans_le hb.2
  have h₁ : 0 ≤ 1-s.ρ := sub_nonneg.mpr (hb.2.trans hr'.le)
  have h₂ : 0 ≤ 1-R := sub_nonneg.mpr hr'.le
  have h₃ : m.e*s.E.1/m.b ≤ m.e*u/m.b :=
    div_le_div_of_nonneg_right (mul_le_mul_of_nonneg_left hg.2 m.he.le) m.hb.le
  have h₄ : m.e*l/m.b ≤ m.e*s.E.1/m.b :=
    div_le_div_of_nonneg_right (mul_le_mul_of_nonneg_left hg.1 m.he.le) m.hb.le
  have h₅ := hu.trans (sub_le_sub le_rfl h₃)
  have h₆ := h₅.trans (sub_le_sub le_rfl h₄)
  have h₇ := h₁.trans (sub_le_sub le_rfl hb.1)
  have hp := m.hγ
  unfold Scale.K Scale.A h2
  rw [div_div_eq_mul_div]
  refine ⟨⟨hk.trans ?_,le_trans ?_ hK⟩,⟨hh.trans ?_,le_trans ?_ hH⟩⟩
  · exact div_le_div₀ (by positivity) (mul_le_mul_of_nonneg_right
      (sub_le_sub le_rfl h₃) hp.le) (by positivity) (add_le_add le_rfl hb.2)
  · exact div_le_div₀ (by positivity) (mul_le_mul_of_nonneg_right
      (sub_le_sub le_rfl h₄) hp.le) (by positivity) (add_le_add le_rfl hb.1)
  · exact div_le_div₀ (by positivity) (mul_le_mul_of_nonneg_left
      (sub_le_sub le_rfl hb.2) hp.le) (by positivity)
      (mul_le_mul_of_nonneg_left (add_le_add le_rfl hb.2) (by norm_num))
  exact div_le_div₀ (by positivity) (mul_le_mul_of_nonneg_left
    (sub_le_sub le_rfl hb.1) hp.le) (by positivity)
    (mul_le_mul_of_nonneg_left (add_le_add le_rfl hb.1) (by norm_num))

end Tight
end

-- Full.Anchor
section
open Real
namespace Tight
open Grid Freq Spectral

lemma phase_cos {m : Model} (s : Scale m) (h : s.Balanced) :
    -Real.cos s.phase = (1-s.w*s.W)/s.K := by
  have hi := congrArg Complex.re (s.phase_identity h)
  simp [Complex.exp_re] at hi
  rw [eq_div_iff s.posK.ne']
  linarith only [hi]

lemma phase_between {m : Model} (s : Scale m) (h : s.Balanced)
    {a b l u k K θ₁ θ₂ p q : ℝ} (hb : Box s a b l u k K)
    (_ha : 0 < a) (hl : 0 < l) (hk : 0 < k) (hu : b*u ≤ 1)
    (hp : p ≤ Real.cos θ₁) (hq : Real.cos θ₂ ≤ q)
    (hmin : 0 < θ₁) (hord : θ₁ ≤ θ₂) (hmax : θ₂ ≤ 3)
    (hx : -p ≤ (1-b*u)/K) (hy : (1-a*l)/k ≤ -q) :
    θ₁ ≤ s.phase ∧ s.phase ≤ θ₂ := by
  have hm := mul_le_mul hb.wl hb.Wl hl.le s.hw.le
  have hM := mul_le_mul hb.wu hb.Wu (hl.le.trans hb.Wl) (s.hw.le.trans hb.wu)
  have hr : 0 ≤ 1-s.w*s.W := sub_nonneg.mpr (hM.trans hu)
  have hr' : 0 ≤ 1-a*l := sub_nonneg.mpr (hm.trans (hM.trans hu))
  have h1 := hx.trans (div_le_div₀ hr (sub_le_sub le_rfl hM) s.posK hb.Ku)
  have h2 := (div_le_div₀ hr' (sub_le_sub le_rfl hm) hk hb.Kl).trans hy
  rw [← phase_cos _ h] at h1 h2
  have ht : s.phase < π := by
    unfold Scale.phase
    linarith only [Real.arctan_pos.mpr s.hw,Real.arctan_pos.mpr (hl.trans_le hb.Wl)]
  have hs : s.phase ∈ Set.Icc (0:ℝ) π := ⟨s.phase_pos.le,ht.le⟩
  have h₁ : θ₁ ∈ Set.Icc (0:ℝ) π := ⟨hmin.le,hord.trans (hmax.trans Real.pi_gt_three.le)⟩
  have h₂ : θ₂ ∈ Set.Icc (0:ℝ) π := ⟨hmin.le.trans hord,hmax.trans Real.pi_gt_three.le⟩
  exact ⟨(Real.strictAntiOn_cos.le_iff_ge hs h₁).mp ((neg_le_neg_iff.mp h1).trans hp),
    (Real.strictAntiOn_cos.le_iff_ge h₂ hs).mp (hq.trans (neg_le_neg_iff.mp h2))⟩

def unit : ℕ := 10^52
def low (x r : ℕ) : ℝ := ((x-r:ℕ):ℝ)/unit
def high (x r : ℕ) : ℝ := ((x+r:ℕ):ℝ)/unit
def Close (x r : ℕ) (y : ℝ) := low x r ≤ y ∧ y ≤ high x r

structure Seed where
  G : ℕ
  ρ : ℕ
  K : ℕ
  h : ℕ
  w : ℕ
  W : ℕ
  θ : ℕ

def Seed.box {m : Model} (t : Seed) (s : Scale m) :=
  Box s (low t.w 100) (high t.w 100) (low t.W 20) (high t.W 20)
    (low t.K 10) (high t.K 10)

structure Valid {m : Model} (t : Seed) (s : Scale m) : Prop where
  basal : Close t.G 2 s.E.1
  rho : Close t.ρ 1 s.ρ
  box : t.box s
  h2 : Close t.h 10 (Tight.h2 s)
  phase : Close t.θ 500 s.phase

end Tight
end

-- Full.Fixed
section
structure Fixed where
  l : ℤ
  u : ℤ

namespace Fixed

def den : ℤ := 6*10^52
def factor : ℤ := 10^14
def ct (x : ℤ) : Fixed := ⟨den*x,den*x⟩
def scaled (x : ℤ) : Fixed := ⟨factor*x,factor*x⟩
def around (x r : ℕ) : Fixed := ⟨6*((x-r:ℕ):ℤ),6*((x+r:ℕ):ℤ)⟩
def plus (a b : Fixed) := Fixed.mk (a.l+b.l) (a.u+b.u)
def minus (a : Fixed) := Fixed.mk (-a.u) (-a.l)
def sub (a b : Fixed) := plus a b.minus
def times (a b : Fixed) : Fixed :=
  let ll := a.l*b.l
  let lu := a.l*b.u
  let ul := a.u*b.l
  let uu := a.u*b.u
  ⟨min (min ll lu) (min ul uu) / den,
    - ((-max (max ll lu) (max ul uu)) / den)⟩
def inv (a : Fixed) : Fixed :=
  ⟨(den*den)/a.u,- ((-(den*den))/a.l)⟩
def div (a b : Fixed) := a.times b.inv
def check (a : Fixed) (z : ℤ) (r : ℕ) : Bool :=
  decide (factor*(z-r) ≤ a.l) && decide (a.u ≤ factor*(z+r))

def Holds (a : Fixed) (x : ℝ) : Prop := (a.l:ℝ) ≤ den*x ∧ den*x ≤ (a.u:ℝ)

lemma den_pos : (0:ℝ) < den := by norm_num [den]

lemma near {a : Fixed} {x : ℝ} {z : ℤ} {r : ℕ}
    (h : a.Holds x) (k : a.check z r = true) : (Pack.near z r).Holds (Freq.scale*x) := by
  simp only [check,Bool.and_eq_true,decide_eq_true_eq] at k
  have ha : (factor:ℝ)*((z:ℝ)-r) ≤ (a.l:ℝ) := by exact_mod_cast k.1
  have hb : (a.u:ℝ) ≤ (factor:ℝ)*((z:ℝ)+r) := by exact_mod_cast k.2
  have h0 := ha.trans h.1
  have h1 := h.2.trans hb
  rw [Pack.near_iff,abs_le]
  norm_num [factor,den,Freq.scale] at h0 h1 ⊢
  constructor <;> linarith only [h0,h1]

lemma ct_ok (x : ℤ) : (ct x).Holds x := by simp [ct,Holds]

lemma around_ok {x r : ℕ} {y : ℝ} (h : Tight.Close x r y) : (around x r).Holds y := by
  have hu : 0 < (Tight.unit:ℝ) := by norm_num [Tight.unit]
  unfold Tight.Close Tight.low Tight.high at h
  rw [div_le_iff₀ hu,le_div_iff₀ hu] at h
  simp only [around,Holds,Int.cast_mul,Int.cast_natCast,Int.cast_ofNat]
  rw [show (den:ℝ)=6*Tight.unit by norm_num [den,Tight.unit]]
  constructor <;> linarith only [h.1,h.2]

lemma scaled_ok (x : ℤ) : (scaled x).Holds ((x:ℝ)/Freq.scale) := by
  norm_num [scaled,factor,Holds,den,Freq.scale]
  constructor <;> linarith

lemma Holds.plus {a b : Fixed} {x y : ℝ} (h : a.Holds x) (k : b.Holds y) :
    (a.plus b).Holds (x+y) := by
  simp only [Holds,Fixed.plus,Int.cast_add,mul_add]
  exact ⟨add_le_add h.1 k.1,add_le_add h.2 k.2⟩

lemma Holds.minus {a : Fixed} {x : ℝ} (h : a.Holds x) :
    a.minus.Holds (-x) := by
  simp only [Holds,Fixed.minus,Int.cast_neg,mul_neg]
  exact ⟨neg_le_neg h.2,neg_le_neg h.1⟩

lemma Holds.sub {a b : Fixed} {x y : ℝ} (h : a.Holds x) (k : b.Holds y) :
    (a.sub b).Holds (x-y) := by rw [sub_eq_add_neg]; exact h.plus k.minus

lemma lower {a b : ℤ} (hb : 0 < b) : ((a/b:ℤ):ℝ) ≤ (a:ℝ)/b := by
  rw [le_div_iff₀ (by exact_mod_cast hb : (0:ℝ) < b)]
  exact_mod_cast Int.ediv_mul_le a hb.ne'

lemma upper {a b : ℤ} (hb : 0 < b) : (a:ℝ)/b ≤ ((-((-a)/b):ℤ):ℝ) := by
  have h := lower (a := -a) hb
  rw [Int.cast_neg,neg_div] at h
  rw [Int.cast_neg]
  linarith only [h]

lemma product1 {x y a b : ℝ} (h : a ≤ x) (k : x ≤ b) :
    min (a*y) (b*y) ≤ x*y ∧ x*y ≤ max (a*y) (b*y) := by
  rcases le_total 0 y with hy|hy
  · exact ⟨(min_le_left _ _).trans (mul_le_mul_of_nonneg_right h hy),
      (mul_le_mul_of_nonneg_right k hy).trans (le_max_right _ _)⟩
  exact ⟨(min_le_right _ _).trans (mul_le_mul_of_nonpos_right k hy),
    (mul_le_mul_of_nonpos_right h hy).trans (le_max_left _ _)⟩

lemma product {x y a b c d : ℝ} (h : a ≤ x ∧ x ≤ b) (k : c ≤ y ∧ y ≤ d) :
    min (min (a*c) (a*d)) (min (b*c) (b*d)) ≤ x*y ∧
    x*y ≤ max (max (a*c) (a*d)) (max (b*c) (b*d)) := by
  have h1 := product1 (y := y) h.1 h.2
  have h2 := product1 (y := a) k.1 k.2
  have h3 := product1 (y := b) k.1 k.2
  rw [mul_comm c,mul_comm d,mul_comm y] at h2 h3
  exact ⟨(min_le_min h2.1 h3.1).trans h1.1,h1.2.trans (max_le_max h2.2 h3.2)⟩

lemma Holds.times {a b : Fixed} {x y : ℝ} (h : a.Holds x) (k : b.Holds y) :
    (a.times b).Holds (x*y) := by
  have hd : 0 < den := by decide
  obtain ⟨h1,h2⟩ := product h k
  have he : (den:ℝ)*x*(den*y) = den*(x*y)*den := by ring
  rw [he] at h1 h2
  refine ⟨(lower hd).trans ?_,le_trans ?_ (upper hd)⟩
  · rw [div_le_iff₀ den_pos]
    exact_mod_cast h1
  rw [le_div_iff₀ den_pos]
  exact_mod_cast h2

lemma Holds.inv {a : Fixed} {x : ℝ} (h : a.Holds x) (hp : 0 < a.l) :
    a.inv.Holds x⁻¹ := by
  have hl : (0:ℝ) < a.l := by exact_mod_cast hp
  have hu := hl.trans_le (h.1.trans h.2)
  have hx := pos_of_mul_pos_right (hl.trans_le h.1) den_pos.le
  have hn := den_pos
  have he : (den:ℝ)*x⁻¹ = (den:ℝ)*den/(den*x) := by field_simp
  unfold Holds Fixed.inv
  rw [he]
  refine ⟨(lower (by exact_mod_cast hu : 0 < a.u)).trans ?_,le_trans ?_ (upper hp)⟩
  · rw [Int.cast_mul]
    exact div_le_div_of_nonneg_left (by positivity) (by positivity) h.2
  rw [Int.cast_mul]
  exact div_le_div_of_nonneg_left (by positivity) hl h.1

lemma Holds.div {a b : Fixed} {x y : ℝ} (h : a.Holds x) (k : b.Holds y) (hp : 0 < b.l) :
    (a.div b).Holds (x/y) := by rw [div_eq_mul_inv]; exact h.times (k.inv hp)

end Fixed
end

-- Full.TrigBound
section
namespace Fixed

def ball (a : Fixed) := Pack.near a.l (a.u-a.l).toNat

lemma Holds.ball {a : Fixed} {x : ℝ} (h : a.Holds x) : a.ball.Holds (den*x) := by
  rw [Fixed.ball,Pack.near_iff,abs_of_nonneg (sub_nonneg.mpr h.1)]
  have he : a.l ≤ a.u := by exact_mod_cast h.1.trans h.2
  rw [← Int.cast_natCast,Int.toNat_sub_of_le he,Int.cast_sub]
  linarith only [h.2]

lemma ofNat (i : ℕ) : (Fixed.ct i).Holds i := by simpa using ct_ok i
lemma ofNat_pos (i : ℕ) : 0 < (Fixed.ct (i+1:ℕ)).l := by
  unfold Fixed.ct den
  simp only
  positivity

end Fixed
namespace Trig
open Pack (At Code Book Link Ball)

def term (a : Fixed) : ℕ → Fixed
  | 0 => Fixed.ct 1
  | i+1 => ((term a i).times a).div (Fixed.ct (i+1:ℕ))

def approx (a : Fixed) (s : Bool) (i : ℕ) :=
  ((Fixed.ct (sign s i)).times (term a i)).ball

def table (a : Fixed) (s : Bool) : Book :=
  (List.range order).map (approx a s) ++ [Pack.near 0 1]

lemma term_ok {d : ℝ} {a : Fixed} (h : a.Holds d) (i : ℕ) :
    (term a i).Holds (d^i/(i.factorial:ℝ)) := by
  induction i with
  | zero => simpa [term] using Fixed.ct_ok 1
  | succ i ih =>
    rw [term,pow_succ,Nat.factorial_succ,Nat.cast_mul]
    have he := ((ih.times h).div (Fixed.ofNat (i+1)) (Fixed.ofNat_pos i))
    rw [div_mul_eq_mul_div,div_div,mul_comm (i.factorial:ℝ)] at he
    exact he

lemma approx_ok {d : ℝ} {a : Fixed} (h : a.Holds d) (s : Bool) (i : ℕ) :
    (approx a s i).Holds (Fixed.den * coeff s d i) :=
  ((Fixed.ct_ok _).times (term_ok h i)).ball

lemma term_links {d : ℝ} {a : Fixed} (h : a.Holds d) (s : Bool) (l : List ℕ) :
    Link Fixed.den (l.map (approx a s)) (l.map (coeff s d)) := by
  induction l with
  | nil => exact .nil
  | cons i l ih => exact .cons (approx_ok h s i) ih

lemma error_ok {x : ℝ} (h : |x| ≤ 2*(2:ℝ)^order/order.factorial) :
    (Pack.near 0 1).Holds (Fixed.den*x) := by
  rw [Pack.near_iff,Int.cast_zero,sub_zero,abs_mul,abs_of_pos Fixed.den_pos,Nat.cast_one]
  apply (mul_le_mul_of_nonneg_left h Fixed.den_pos.le).trans
  norm_num [order,Fixed.den,Nat.factorial]

lemma table_ok {d x : ℝ} {a : Fixed} (h : a.Holds d) (hd : 0 ≤ d) (hd' : d ≤ 2)
    (hx : 0 ≤ x) (hx' : x ≤ 5) (s : Bool) :
    ∃ u : List ℝ, Link Fixed.den (table a s) u ∧ fn s (x*d) = Pack.eval u x := by
  obtain ⟨r,hr,he⟩ := projection_remainder hd hd' hx hx' s
  exact ⟨_,List.rel_append (term_links h s (List.range order)) (.cons (error_ok hr) .nil),he⟩

def wave (a : Fixed) (s : Bool) (r : Pack.Ray) : Code :=
  Pack.hom r.a r.b (table a s)

def size (z : ℝ) := (Fixed.den:ℝ)*z^(order+1)
lemma size_pos {z : ℝ} (hz : 0 < z) : 0 < size z := mul_pos Fixed.den_pos (pow_pos hz _)

theorem wave_ok {t x z d : ℝ} {a : Fixed} {r : Pack.Ray} (h : a.Holds d)
    (hd : 0 ≤ d) (hd' : d ≤ 2) (hx : 0 ≤ x) (hx' : x ≤ 5)
    (ha : At t r.a (x*z)) (hb : At t r.b z) (s : Bool) :
    At t (wave a s r) (size z * fn s (x*d)) := by
  obtain ⟨u,hu,he⟩ := table_ok h hd hd' hx hx' s
  have ht := (Pack.hom_ok hu ha hb).1
  have hl : (table a s).length = order+1 := by simp [table]
  rw [hl,← he] at ht
  exact ht

end Trig
end

-- Full.Edge
section
namespace Freq
open Pack (Ray Code At)
open Real

def mag (r : Ray) := Pack.mul (Pack.num Fixed.den.toNat) (Pack.power r.b (Trig.order+1))

lemma mag_ok {r : Ray} {z t : ℝ} (hb : At t r.b z) :
    At t (mag r) (Trig.size z) := by
  have hn : At t (Pack.num Fixed.den.toNat) Fixed.den := by
    have he : ((Fixed.den.toNat:ℕ):ℝ) = Fixed.den := by
      rw [← Int.cast_natCast,Int.toNat_of_nonneg (by decide)]
    exact he ▸ At.nat t Fixed.den.toNat
  exact hn.times (hb.pow _)

def edge (d : Data) (a : Fixed) (r : Ray) : Code :=
  Pack.add (Pack.add (Pack.mul (valA d r) (mag r)) (Pack.mul (valB d r) (Trig.wave a false r)))
    (Pack.mul (valC d r) (Trig.wave a true r))

def angle (d : Data) (a : Fixed) (r : Ray) : Code :=
  Pack.sub (Pack.mul (valB d r) (Trig.wave a true r)) (Pack.mul (valC d r) (Trig.wave a false r))

def positive (f : Ray → Code) (r : Ray) := Pack.check 2048 80 (f r)

def Series.angle (g : Series) (θ x : ℝ) :=
  Pack.eval g.b x*sin (x*θ)-Pack.eval g.c x*cos (x*θ)

structure Small (a : Fixed) (θ : ℝ) : Prop where
  encloses : a.Holds θ
  nn : 0 ≤ θ
  hi : θ ≤ 2

lemma edge_ok {d : Data} {g : Series} (h : Tracks d g) (hl : d.lengthOK = true)
    {θ x : ℝ} {a : Fixed} (hs : Small a θ) (hx : 0 ≤ x) (hx' : x ≤ 5)
    {r : Ray} (hr : r.has x) (hv : positive (edge d a) r = true) :
    0 ≤ g.f θ x := by
  obtain ⟨t,z,ht,hz,ha,hb⟩ := Ray.maps hr
  obtain ⟨A,B,C⟩ := values h hl ha hb
  have hc := Trig.wave_ok hs.encloses hs.nn hs.hi hx hx' ha hb false
  have hi := Trig.wave_ok hs.encloses hs.nn hs.hi hx hx' ha hb true
  have hh := (((A.times (mag_ok hb)).plus (B.times hc)).plus (C.times hi)).nn ht
    (b := 2048) (n := 80) hv
  apply nonneg_of_mul_nonneg_right _ (mul_pos (size_pos d hz) (Trig.size_pos hz))
  simp only [Trig.fn,Bool.false_eq_true,ite_false,ite_true] at hh
  unfold Series.f
  exact hh.trans_eq (by ring)

lemma angle_ok {d : Data} {g : Series} (h : Tracks d g) (hl : d.lengthOK = true)
    {θ x : ℝ} {a : Fixed} (hs : Small a θ) (hx : 0 ≤ x) (hx' : x ≤ 5)
    {r : Ray} (hr : r.has x) (hv : positive (angle d a) r = true) :
    0 ≤ g.angle θ x := by
  obtain ⟨t,z,ht,hz,ha,hb⟩ := Ray.maps hr
  obtain ⟨_,B,C⟩ := values h hl ha hb
  have hc := Trig.wave_ok hs.encloses hs.nn hs.hi hx hx' ha hb false
  have hi := Trig.wave_ok hs.encloses hs.nn hs.hi hx hx' ha hb true
  have hh := ((B.times hi).diff (C.times hc)).nn ht (b := 2048) (n := 80) hv
  apply nonneg_of_mul_nonneg_right _ (mul_pos (size_pos d hz) (Trig.size_pos hz))
  simp only [Trig.fn,Bool.false_eq_true,ite_false,ite_true] at hh
  unfold Series.angle
  exact hh.trans_eq (by ring)

def Series.gradient (g : Series) (θ x : ℝ) :=
  Pack.d1 g.a x + (Pack.d1 g.b x + θ*Pack.eval g.c x)*cos (x*θ) +
    (Pack.d1 g.c x - θ*Pack.eval g.b x)*sin (x*θ)

def Series.curvature (g : Series) (θ x : ℝ) :=
  Pack.d2 g.a x + (Pack.d2 g.b x + 2*θ*Pack.d1 g.c x - θ*θ*Pack.eval g.b x)*cos (x*θ) +
    (Pack.d2 g.c x - 2*θ*Pack.d1 g.b x - θ*θ*Pack.eval g.c x)*sin (x*θ)

lemma Series.grad (g : Series) (θ x : ℝ) : HasDerivAt (g.f θ) (g.gradient θ x) x := by
  have hw := (hasDerivAt_id' x).mul_const θ
  have hb := (Pack.derivatives g.b x).1.fun_mul hw.cos
  have hc := (Pack.derivatives g.c x).1.fun_mul hw.sin
  refine (((Pack.derivatives g.a x).1.add hb).add hc).congr_deriv ?_
  simp only [gradient]
  ring

lemma Series.curve (g : Series) (θ x : ℝ) :
    HasDerivAt (g.gradient θ) (g.curvature θ x) x := by
  have hw := (hasDerivAt_id' x).mul_const θ
  obtain ⟨hb,hb'⟩ := Pack.derivatives g.b x
  obtain ⟨hc,hc'⟩ := Pack.derivatives g.c x
  have h1 := (hb'.add (hc.const_mul θ)).fun_mul hw.cos
  have h2 := (hc'.sub (hb.const_mul θ)).fun_mul hw.sin
  refine (((Pack.derivatives g.a x).2.add h1).add h2).congr_deriv ?_
  simp only [curvature,Pi.add_apply,Pi.sub_apply]
  ring

end Freq
end

-- Full.Bend
section
namespace Freq
open Pack (Ray Code At Book mul add sub)
open Real

def unit := Pack.num Fixed.den.toNat
lemma unit_ok (t : ℝ) : At t unit Fixed.den := by
  have he : ((Fixed.den.toNat:ℕ):ℝ) = Fixed.den := by
    rw [← Int.cast_natCast,Int.toNat_of_nonneg (by decide)]
  exact he ▸ At.nat t Fixed.den.toNat

def val1 (l : Book) (r : Ray) := mul r.b (Pack.hom1 r.a r.b l)
def val2 (l : Book) (r : Ray) := mul r.b (Pack.hom2 r.a r.b l)

def bend (l m : Book) (f : Code) (r : Ray) : Code :=
  let p := mul (val2 l r) (mul unit unit)
  let q := mul (mul (mul (Pack.num 2) f) (val1 m r)) unit
  let h := mul (mul f f) (mul r.b (Pack.hom r.a r.b l))
  sub (add p q) h

def bendCell (d : Data) (a : Fixed) (r : Ray) : Code :=
  let f := Pack.lit a.ball
  let A := mul (mul (Pack.hom2 r.a r.b d.r) (mul unit unit)) (mag r)
  let B := mul (bend d.u d.v f r) (Trig.wave a false r)
  let C := mul (bend d.v d.u (Pack.neg f) r) (Trig.wave a true r)
  add (add A B) C

def curvePart (u v : List ℝ) (x θ : ℝ) :=
  Pack.d2 u x + 2*θ*Pack.d1 v x - θ*θ*Pack.eval u x

lemma bend_ok {l m : Book} {u v : List ℝ} (l₁ : Pack.Link small l u)
    (l₂ : Pack.Link small m v) (hl : l.length = m.length)
    {r : Ray} {x t z θ : ℝ} (ha : At t r.a (x*z)) (hb : At t r.b z)
    {f : Code} (hf : At t f (Fixed.den * θ)) :
    At t (bend l m f r)
      (small*z^(l.length+1)*(Fixed.den:ℝ)^2*curvePart u v x θ) := by
  obtain ⟨h₁,_,h₂⟩ := Pack.hom_ok l₁ ha hb
  have h₃ := (Pack.hom_ok l₂ ha hb).2.1
  rw [← hl] at h₃
  have h0 := unit_ok t
  have h4 := (hb.times h₂).times (h0.times h0)
  have h5 := (((At.two t).times hf).times (hb.times h₃)).times h0
  have h6 := (hf.times hf).times (hb.times h₁)
  have hv := (h4.plus h5).diff h6
  unfold bend val1 val2
  convert hv using 1
  rw [curvePart,pow_succ]
  ring

lemma bend_sound {d : Data} {g : Series} (h : Tracks d g) (hl : d.lengthOK = true)
    {θ x : ℝ} {a : Fixed} (hs : Small a θ) (hx : 0 ≤ x) (hx' : x ≤ 5)
    {r : Ray} (hr : r.has x) (hv : positive (bendCell d a) r = true) :
    0 ≤ g.curvature θ x := by
  obtain ⟨t,z,ht,hz,ha,hb⟩ := Ray.maps hr
  have hc := Trig.wave_ok hs.encloses hs.nn hs.hi hx hx' ha hb false
  have hi := Trig.wave_ok hs.encloses hs.nn hs.hi hx hx' ha hb true
  have hf : At t (Pack.lit a.ball) (Fixed.den*θ) := At.const hs.encloses.ball
  have hg := hf.minus
  rw [← mul_neg] at hg
  have hlen : d.A.length = d.B.length+1 := of_decide_eq_true hl
  have h₁ : d.u.length+1 = d.A.length := (congrArg Nat.succ (sizes d.B).1).trans hlen.symm
  have h₂ : d.v.length+1 = d.A.length := (congrArg Nat.succ (sizes d.B).2).trans hlen.symm
  have he : d.u.length = d.v.length := (sizes d.B).1.trans (sizes d.B).2.symm
  have hA := (Pack.hom_ok h.a ha hb).2.2
  rw [show d.r.length = d.A.length from (sizes _).1] at hA
  have hB := bend_ok h.b h.c he ha hb hf
  have hC := bend_ok h.c h.b he.symm ha hb hg
  rw [h₁] at hB
  rw [h₂] at hC
  have hone := unit_ok t
  have h₀ := (hA.times (hone.times hone)).times (mag_ok hb)
  have hm := ((h₀.plus (hB.times hc)).plus (hC.times hi)).nn ht (b := 2048) (n := 80) hv
  apply nonneg_of_mul_nonneg_right _ (mul_pos (mul_pos (size_pos d hz)
      (sq_pos_of_pos Fixed.den_pos)) (Trig.size_pos hz))
  simp only [curvePart,Trig.fn,Bool.false_eq_true,ite_false,ite_true] at hm
  unfold size Series.curvature
  exact hm.trans_eq (by ring)

end Freq
end

-- Full.Calibrate
section
namespace Tight
open Spectral Freq

def Seed.X (t : Seed) := Fixed.around t.w 100
def Seed.Y (t : Seed) := Fixed.around t.W 20
def Seed.D (t : Seed) := Fixed.around t.θ 500
def Seed.H (t : Seed) := Fixed.around t.h 10
def Seed.E (t : Seed) := (Fixed.ct 1).plus (t.Y.times t.Y)
def Seed.C (t : Seed) := (t.Y.times t.Y).div t.E
def Seed.F (t : Seed) := t.D.plus (t.Y.div t.E)
def Seed.G₀ (t : Seed) := (t.X.plus t.F).plus (t.X.times t.C)
def Seed.G₁ (t : Seed) := t.C.sub (t.X.times t.F)
def entry (r : Raw) (i j : ℕ) := Fixed.scaled (r.coeff i j)
def ZR (r : Raw) := (entry r 0 8).plus (entry r 1 10)
def Seed.ZI (t : Seed) (r : Raw) := ((ZR r).times t.G₁).div t.G₀
def Seed.P (t : Seed) (r : Raw) := (ZR r).sub (t.X.times (t.ZI r))
def Seed.Q (t : Seed) (r : Raw) := (t.ZI r).plus (t.X.times (ZR r))
def Seed.C₀ (t : Seed) (r : Raw) :=
  let a := (entry r 1 3).minus.sub ((entry r 1 3).div (Fixed.ct 2))
  let b := (a.plus ((t.ZI r).div (Fixed.ct 2))).plus (t.H.times (t.Q r))
  ((Fixed.ct 4).minus.times b).div (Fixed.ct 3)
def Seed.C₁ (t : Seed) (r : Raw) :=
  let b := ((ZR r).div (Fixed.ct 2)).plus (t.H.times (t.P r))
  ((Fixed.ct 4).minus.times b).div (Fixed.ct 3)

structure Fit (t : Seed) (p : Loop) : Prop where
  w : t.X.Holds p.w
  W : t.Y.Holds p.W
  K : (Fixed.around t.K 10).Holds p.K
  H : t.H.Holds p.b₂
  θ : t.D.Holds p.θ
  epos : 0 < t.E.l
  gpos : 0 < t.G₀.l

lemma fit {t : Seed} {m : Model} {s : Scale m} (v : Valid t s) (h₁ : 0 < t.E.l)
    (h₂ : 0 < t.G₀.l) : Fit t (s.loop s.first_pos.le) := by
  refine ⟨Fixed.around_ok ⟨v.box.wl,v.box.wu⟩,Fixed.around_ok ⟨v.box.Wl,v.box.Wu⟩,
    Fixed.around_ok ⟨v.box.Kl,v.box.Ku⟩,Fixed.around_ok v.h2,?_,h₁,h₂⟩
  change Fixed.Holds _ (s.speed*s.firstDelay)
  rw [Scale.firstDelay,mul_div_cancel₀ _ s.posSpeed.ne']
  exact Fixed.around_ok v.phase

lemma value_ok (r : Raw) (i j : Fin 17) :
    (entry r i.val j.val).Holds (r.real i j) := Fixed.scaled_ok _

lemma const_zero : (Fixed.ct 0).Holds 0 := by simpa using Fixed.ct_ok 0
lemma const_one : (Fixed.ct 1).Holds 1 := by simpa using Fixed.ct_ok 1
lemma const_two : (Fixed.ct 2).Holds 2 := by simpa using Fixed.ct_ok 2
lemma const_three : (Fixed.ct 3).Holds 3 := by simpa using Fixed.ct_ok 3
lemma const_four : (Fixed.ct 4).Holds 4 := by simpa using Fixed.ct_ok 4

lemma Fit.E {t : Seed} {p : Loop} (h : Fit t p) : t.E.Holds (1+p.W^2) := by
  rw [sq]
  exact const_one.plus (h.W.times h.W)

lemma Fit.C {t : Seed} {p : Loop} (h : Fit t p) : t.C.Holds (Touch.c p) := by
  unfold Touch.c
  rw [sq]
  have he := h.E
  rw [sq] at he
  exact (h.W.times h.W).div he h.epos

lemma Fit.F {t : Seed} {p : Loop} (h : Fit t p) : t.F.Holds (Touch.d p) :=
  h.θ.plus (h.W.div h.E h.epos)

lemma zr_ok (r : Raw) : (ZR r).Holds (Touch.zr r.real) :=
  (value_ok r 0 8).plus (value_ok r 1 10)

lemma Fit.zi {t : Seed} {p : Loop} (h : Fit t p) (r : Raw) :
    (t.ZI r).Holds (Touch.zi p r.real) :=
  ((zr_ok r).times (h.C.sub (h.w.times h.F))).div
    ((h.w.plus h.F).plus (h.w.times h.C)) h.gpos

lemma Fit.pr {t : Seed} {p : Loop} (h : Fit t p) (r : Raw) :
    (t.P r).Holds (Touch.pr p r.real) :=
  (zr_ok r).sub (h.w.times (h.zi r))

lemma Fit.pi₁ {t : Seed} {p : Loop} (h : Fit t p) (r : Raw) :
    (t.Q r).Holds (Touch.pi' p r.real) :=
  (h.zi r).plus (h.w.times (zr_ok r))

lemma Fit.q07 {t : Seed} {p : Loop} (h : Fit t p) (r : Raw) :
    (t.C₀ r).Holds (Touch.q07 p r.real) :=
  (const_four.minus.times ((((value_ok r 1 3).minus.sub
    ((value_ok r 1 3).div const_two (by decide))).plus ((h.zi r).div const_two
      (by decide))).plus (h.H.times (h.pi₁ r)))).div const_three (by decide)

lemma Fit.q17 {t : Seed} {p : Loop} (h : Fit t p) (r : Raw) :
    (t.C₁ r).Holds (Touch.q17 p r.real) :=
  (const_four.minus.times (((zr_ok r).div const_two (by decide)).plus
    (h.H.times (h.pr r)))).div const_three (by decide)

end Tight
end

-- Full.Band
section
open Set Real
namespace Freq
open Pack (Ray at100)
open Tight (Seed)

def bottom (t : Seed) (j : ℕ) : Fixed :=
  (t.D.times (Fixed.ct j)).div (Fixed.ct 100)

structure Band (d : Data) (t : Seed) (j L : ℕ) : Prop where
  start : j ≤ 100
  top : 101 ≤ L
  extent : L ≤ 500
  width : L * (100-j) * 2 ≤ 30000
  shape : d.lengthOK = true
  low : Pack.chain (positive (edge d (bottom t j))) L 0 [L/2] = true
  turn : positive (angle d t.D) ⟨0,L⟩ = true
  left : positive (edge d t.D) ⟨0,99⟩ = true
  middle : positive (bendCell d t.D) ⟨99,101⟩ = true
  right : positive (edge d t.D) ⟨101,L⟩ = true
  tail : ampCheck d ⟨L,0⟩ = true

lemma bottom_small {j : ℕ} {t : Seed} {θ : ℝ} (hs : Small t.D θ) (hj : j ≤ 100) :
    Small (bottom t j) (at100 j*θ) := by
  have hj' : at100 j ≤ 1 := by
    unfold at100
    rw [div_le_iff₀ (by norm_num),one_mul]
    exact_mod_cast hj
  refine ⟨?_,mul_nonneg (by unfold at100;positivity) hs.nn,
    (mul_le_of_le_one_left hs.nn hj').trans hs.hi⟩
  have h100 : (Fixed.ct 100).Holds 100 := by simpa using Fixed.ct_ok 100
  have h := (hs.encloses.times (Fixed.ofNat j)).div h100 (by decide)
  unfold at100
  rw [mul_comm,← mul_div_assoc]
  exact h

lemma Band.turn_bound {d : Data} {t : Seed} {j L : ℕ} (b : Band d t j L)
    {θ x : ℝ} (h : 0 ≤ x) (hx : x ≤ at100 L) (hd : θ ≤ 2) :
    x*θ - x*(at100 j*θ) ≤ π := by
  have hw : (L:ℝ) * (100-(j:ℝ)) * 2 ≤ 30000 := by
    have hh := (Nat.cast_le (α := ℝ)).mpr b.width
    simpa only [Nat.cast_mul,Nat.cast_sub b.start,Nat.cast_ofNat] using hh
  have hj : 0 ≤ 1 - at100 j := by
    have he : (j:ℝ) ≤ 100 := by exact_mod_cast b.start
    unfold at100
    linarith
  calc
    _ = x*(1-at100 j)*θ := by ring
    _ ≤ at100 L*(1-at100 j)*2 :=
      (mul_le_mul_of_nonneg_left hd (mul_nonneg h hj)).trans
        (mul_le_mul_of_nonneg_right (mul_le_mul_of_nonneg_right hx hj) (by norm_num))
    _ ≤ 3 := by unfold at100;linarith only [hw]
    _ ≤ π := Real.pi_gt_three.le

lemma Band.upper {d : Data} {t : Seed} {j L : ℕ} (b : Band d t j L)
    {g : Series} (h : Tracks d g) {θ x : ℝ} (hs : Small t.D θ)
    (hz : g.f θ 1 = 0) (hd : HasDerivAt (g.f θ) 0 1)
    (hx : 0 ≤ x) (hx' : x ≤ 5) (hxL : x < at100 L) : 0 ≤ g.f θ x := by
  rcases lt_or_ge x (at100 99) with h₁|h₁
  · exact edge_ok h b.shape hs hx hx' (r := ⟨0,99⟩)
      ⟨by simpa [at100],Or.inr h₁⟩ b.left
  rcases le_or_gt (at100 101) x with h₂|h₂
  · exact edge_ok h b.shape hs hx hx' (r := ⟨101,L⟩) ⟨h₂,Or.inr hxL⟩ b.right
  apply double_min (l := at100 99) (u := at100 101) (by norm_num [at100])
    ⟨h₁,h₂.le⟩ (g.grad θ) (g.curve θ) hz hd
  intro y hy
  exact bend_sound h b.shape hs ((show 0 ≤ at100 99 by norm_num [at100]).trans hy.1.le)
    (hy.2.le.trans (by norm_num [at100])) (r := ⟨99,101⟩) ⟨hy.1.le,Or.inr hy.2⟩ b.middle

theorem Band.covers {d : Data} {t : Seed} {j L : ℕ} (b : Band d t j L)
    {g : Series} (h : Tracks d g) {θ δ x : ℝ} (hs : Small t.D θ)
    (hz : g.f θ 1 = 0) (hd : HasDerivAt (g.f θ) 0 1)
    (hlo : at100 j*θ ≤ δ) (hhi : δ ≤ θ) (hx : 0 ≤ x) : 0 ≤ g.f δ x := by
  rcases le_or_gt (at100 L) x with hstart|hxL
  · exact Freq.tail h b.shape b.tail hstart δ
  have hx' : x ≤ 5 := by
    have he : (L:ℝ) ≤ 500 := by exact_mod_cast b.extent
    unfold at100 at hxL
    linarith
  have hcell : (Ray.mk 0 L).has x := ⟨by simpa [at100],Or.inr hxL⟩
  have h1 : 0 ≤ g.f (at100 j*θ) x := by
    apply Pack.chain_sound b.low _ hcell
    intro r hr hv
    exact edge_ok h b.shape (bottom_small hs b.start) hx hx' hr hv
  exact arc ⟨mul_le_mul_of_nonneg_left hlo hx,mul_le_mul_of_nonneg_left hhi hx⟩
    (b.turn_bound hx hxL.le hs.hi) h1 (b.upper h hs hz hd hx hx' hxL)
    (angle_ok h b.shape hs hx hx' hcell b.turn)

end Freq
end

-- Full.Anchor7
section
namespace Tight

def seed7 : Seed :=
  ⟨872118080855166202798888919708830407076130089455457454, 5833340806748941160470395875128868505359169698387683,
    20912425674991531904492997788352549984778529440485550, 4357055918001416322940187162721339286782892172316342,
    18128712282360462993653736038948659465789205239137558, 1422957063130259087526290663560286489257868965641361,
    19335288670769156569752663286406772320160108468510309⟩

set_option maxHeartbeats 3200000
set_option maxRecDepth 4096

lemma point7 (s : Scale subject7) : Close seed7.G 2 s.E.1 := by
  let z := (58333408067489411604703958751288685053591696983876832290:ℝ)/10^56
  have hp : (low seed7.G 2/subject7.α)^subject7.γ ≤ z := by
    rw [show low seed7.G 2/subject7.α = (218029520213791550699722229927207601769032522363864363:ℝ)/(256570000000000000000000000000000000000000000000000000:ℕ)
      by norm_num [seed7,unit,low,high,subject7]]
    have hh := (@rational_power 218029520213791550699722229927207601769032522363864363 256570000000000000000000000000000000000000000000000000 58333408067489411604703958751288685053591696983876832290 (10^56) 331137 100000 subject7.γ
      (by decide) (by decide) (by decide) (by norm_num [subject7])).1.mpr
      (by decide +kernel)
    simpa only [Nat.cast_pow,Nat.cast_ofNat] using hh
  have hq : z ≤ (high seed7.G 2/subject7.α)^subject7.γ := by
    rw [show high seed7.G 2/subject7.α = (54507380053447887674930557481801900442258130590966091:ℝ)/(64142500000000000000000000000000000000000000000000000:ℕ)
      by norm_num [seed7,unit,low,high,subject7]]
    have hh := (@rational_power 54507380053447887674930557481801900442258130590966091 64142500000000000000000000000000000000000000000000000 58333408067489411604703958751288685053591696983876832290 (10^56) 331137 100000 subject7.γ
      (by decide) (by decide) (by decide) (by norm_num [subject7])).2.mpr
      (by decide +kernel)
    simpa only [Nat.cast_pow,Nat.cast_ofNat] using hh
  apply basal s _ _ _ hp hq
  all_goals norm_num [z,seed7,unit,low,high,subject7]

lemma ratio7 (s : Scale subject7) : Close seed7.ρ 1 s.ρ := by
  apply s.rho_bounds _ (point7 s)
  all_goals norm_num [seed7,unit,low,high,subject7]

lemma gains7 (s : Scale subject7) :
    Close seed7.K 10 s.K ∧ Close seed7.h 10 (h2 s) := by
  apply scaled s _ (point7 s) _ _ (ratio7 s)
  all_goals norm_num [seed7,unit,low,high,subject7]

lemma speed7 : seed7.box critical7 := by
  apply Grid.freq_box _ balanced7 _ (point7 _) _ _ _ (gains7 _).1.1 (gains7 _).1.2
  all_goals norm_num [seed7,unit,low,high,subject7]

lemma angle7 : Close seed7.θ 500 critical7.phase := by
  have hl := @Trig.bound_sound false 19335288670769156569752663286406772320160108468509809 unit 60 (10^56)
    (-35483029068739988107193376835445459280126106688311982674) (-35483029068739988107193376835445459280126106688311982672) (by decide) (by decide) (by decide +kernel)
  have hu := @Trig.bound_sound false 19335288670769156569752663286406772320160108468510809 unit 60 (10^56)
    (-35483029068739988107193376835445459280126106688321331981) (-35483029068739988107193376835445459280126106688321331979) (by decide) (by decide) (by decide +kernel)
  apply phase_between _ balanced7 speed7 _ _ _ _ hl.1 hu.2
  all_goals norm_num [seed7,unit,low,high]

theorem anchor7 : Valid seed7 critical7 :=
  ⟨point7 _,ratio7 _,speed7,(gains7 _).2,angle7⟩

end Tight
end

-- Full.Anchor27
section
namespace Tight

def seed27 : Seed :=
  ⟨864700132424484170809659465034855643662296473387331450, 1395679620540458578228084611157042795266685865821493,
    27589092367489303861465642433340226563430478130770365, 12080817525196753582025490555396618170099813201859486,
    25615696552180969316767676093952070227907095463487770, 812682642131287202500743401344483008322170212152021,
    18618970247424179698505864053734431704081579781224511⟩

set_option maxHeartbeats 3200000
set_option maxRecDepth 4096

lemma point27 (s : Scale subject27) : Close seed27.G 2 s.E.1 := by
  let z := (13956796205404585782280846111570427952666858658214929805:ℝ)/10^56
  have hp : (low seed27.G 2/subject27.α)^subject27.γ ≤ z := by
    rw [show low seed27.G 2/subject27.α = (108087516553060521351207433129356955457787059173416431:ℝ)/(200000000000000000000000000000000000000000000000000000:ℕ)
      by norm_num [seed27,unit,low,high,subject27]]
    have hh := (@rational_power 108087516553060521351207433129356955457787059173416431 200000000000000000000000000000000000000000000000000000 13956796205404585782280846111570427952666858658214929805 (10^56) 16 5 subject27.γ
      (by decide) (by decide) (by decide) (by norm_num [subject27])).1.mpr
      (by decide +kernel)
    simpa only [Nat.cast_pow,Nat.cast_ofNat] using hh
  have hq : z ≤ (high seed27.G 2/subject27.α)^subject27.γ := by
    rw [show high seed27.G 2/subject27.α = (216175033106121042702414866258713910915574118346832863:ℝ)/(400000000000000000000000000000000000000000000000000000:ℕ)
      by norm_num [seed27,unit,low,high,subject27]]
    have hh := (@rational_power 216175033106121042702414866258713910915574118346832863 400000000000000000000000000000000000000000000000000000 13956796205404585782280846111570427952666858658214929805 (10^56) 16 5 subject27.γ
      (by decide) (by decide) (by decide) (by norm_num [subject27])).2.mpr
      (by decide +kernel)
    simpa only [Nat.cast_pow,Nat.cast_ofNat] using hh
  apply basal s _ _ _ hp hq
  all_goals norm_num [z,seed27,unit,low,high,subject27]

lemma ratio27 (s : Scale subject27) : Close seed27.ρ 1 s.ρ := by
  apply s.rho_bounds _ (point27 s)
  all_goals norm_num [seed27,unit,low,high,subject27]

lemma gains27 (s : Scale subject27) :
    Close seed27.K 10 s.K ∧ Close seed27.h 10 (h2 s) := by
  apply scaled s _ (point27 s) _ _ (ratio27 s)
  all_goals norm_num [seed27,unit,low,high,subject27]

lemma speed27 : seed27.box critical27 := by
  apply Grid.freq_box _ balanced27 _ (point27 _) _ _ _ (gains27 _).1.1 (gains27 _).1.2
  all_goals norm_num [seed27,unit,low,high,subject27]

lemma angle27 : Close seed27.θ 500 critical27.phase := by
  have hl := @Trig.bound_sound false 18618970247424179698505864053734431704081579781224011 unit 60 (10^56)
    (-28700678873817600044254510892551259241148783570957418977) (-28700678873817600044254510892551259241148783570957418975) (by decide) (by decide) (by decide +kernel)
  have hu := @Trig.bound_sound false 18618970247424179698505864053734431704081579781225011 unit 60 (10^56)
    (-28700678873817600044254510892551259241148783570966998263) (-28700678873817600044254510892551259241148783570966998261) (by decide) (by decide) (by decide +kernel)
  apply phase_between _ balanced27 speed27 _ _ _ _ hl.1 hu.2
  all_goals norm_num [seed27,unit,low,high]

theorem anchor27 : Valid seed27 critical27 :=
  ⟨point27 _,ratio27 _,speed27,(gains27 _).2,angle27⟩

end Tight
end

-- Full.Input7
section
namespace Freq

def raw7 : Raw where
  w := 1087722736941627779619224162336919567947
  W := 85377423787815545251577439813617189355
  K := 1254745540499491914269579867301152999087
  h := 261423355080084979376411229763280357207
  upper := fun i j =>
    let v := ((([
    [0, 0, 0, 0, -323910720000000000000000000000000000000, -3637175940000000000000000000000000000000, 2567494261757594988062154029460914883113, -101907542883373941246999894017517784120, 4848400500000000000000000000000000000000, 19199986542367883150429132205654197754625, 2294815920000000000000000000000000000000, 1420346580000000000000000000000000000000, -2131007720000000000000000000000000000000, -243640080000000000000000000000000000000, -3666047280000000000000000000000000000000, -1027957680000000000000000000000000000000, -7537864680000000000000000000000000000000],
    [0, 0, 323910720000000000000000000000000000000, 3637175940000000000000000000000000000000, 0, 50953771441686970623499947008758892060, 12409340403515189976124308058921829766226, -2958798045529705574637538327208396735865, -3317968200567044430094837131210617770337, -10360059900000000000000000000000000000000, -4164201540000000000000000000000000000000, 37296300000000000000000000000000000000, 2726975880000000000000000000000000000000, 355528980000000000000000000000000000000, -2512621560000000000000000000000000000000, 3083873040000000000000000000000000000000],
    [-10000000, -78450716, 6550833, -185561227, 5796636, -23748459, 249171500, -295445268, -260409616, -20655069, -187528967, 77934355, -138112081, -65447147, -313915248],
    [201999123, -2889568, -150856664, -79275122, -9716683, 46496585, 150272662, 46350628, 88987495, 16428737, 69364447, -231802052, 1470098, 6434188],
    [154616677, 50786851, -9716679, 5639953, -6594524, -24133760, 128302191, 97246512, 37470501, -154023364, 47318044, 216392403, 47716682],
    [32044025, -26509254, 77256362, -113887999, -319999927, 90935246, 43818806, -7154432, -33851901, -69728097, 748592, 67008273],
    [40688227, -17294728, 65914911, -215767130, -49624518, 1355787, -54203758, -44352106, -15258233, -45483394, -25662105],
    [300490538, 6305600, -117645935, -160488877, 21913261, 38123115, 106887353, 7064761, -99336524, 40563317],
    [319983477, 158693317, 7791277, -43290956, -85694183, 11473764, -145891794, -33440197, 192448582],
    [319999899, 45039816, 165381196, -11049671, -54298079, -30680834, -24818795, 15889005],
    [230373707, -5926645, 26841490, -319955290, 65038250, 184200640, 98446699],
    [319999982, 91020220, 43175078, 12493391, 51446979, 20630846],
    [133251405, 41410123, -70384172, 10820906, -3784480],
    [-319995327, -142546603, -210466656, -128674782],
    [117116724, -390294, 157399669],
    [54438073, -49719140],
    [319999972]] : List (List ℤ)).getD i []).getD (j-i) 0)
    if i < 2 then v else v*(6*10^31)

def data7 : Data where
  raw := raw7
  first := fun k => match k with
    | 1 => toBook [238304644588, 0, -1054769299333, 0, 1691301870380]
    | 2 => toBook [7531712777456, 0, -29167912825901, 0, 37060702902377, 0, -9853138584667, 0, 1491154829538]
    | 3 => toBook [16138342379119, 0, -104545309944935, 0, 222914115224660, 0, -162837688895166, 0, -25214791649920, 0, -8517060595841]
    | 4 => toBook [82674292517364, 0, -935869261362113, 0, 2325262040466907, 0, -1460707787892252, 0, -550473208023743, 0, -264106650224525, 0, -33892019122452, 0, -6506580944764]
    | 5 => toBook [167014046483581, 0, -2415871813439392, 0, 7743918270314765, 0, -5176118734882947, 0, -3600807124008, 0, -397032875959599, 0, 89302642246942, 0, 3734864329880, 0, 4607334274398]
    | _ => []
  A := toBook [-54977980510651190, 0, 233932879704349454, 0, 190465974710822509, 0, 42053655279028108, 0, 61318359196422745, 0, 27042548541723376, 0, 19438081122377151, 0, 3826689974628271, 0, 744687464099393, 0, 59723399234799, 0, 2953013674234]
  B := toBook [55583585855521419, 46987302918187546, -249230301703116148, -244494550036232531, -144483991821047924, -60040666701815353, -80272087001061484, 99279449052646322, -57160581127016820, 76169195139905290, -35337986541281306, 38360115743410036, -11714362580370191, 6508568454696150, -2038079371408298, 1045328944317866, -169926879893809, 46088261799595, -6731513587649, 158561221004]

end Freq
end

-- Full.Test7
section
namespace Freq

set_option maxRecDepth 4096
set_option maxHeartbeats 24000000

lemma lead7_1 : data7.leadTest 1 = true := by decide +kernel
lemma lead7_2 : data7.leadTest 2 = true := by decide +kernel
lemma lead7_3 : data7.leadTest 3 = true := by decide +kernel
lemma lead7_4 : data7.leadTest 4 = true := by decide +kernel
lemma lead7_5 : data7.leadTest 5 = true := by decide +kernel

lemma diag7 : data7.sumTest = true := by decide +kernel
lemma off7 : data7.offTest = true := by decide +kernel

theorem tested7 : Tested data7 := by
  refine ⟨?_,diag7,off7⟩
  intro k h₁ h₂
  interval_cases k
  · exact lead7_1
  · exact lead7_2
  · exact lead7_3
  · exact lead7_4
  · exact lead7_5

end Freq
end

-- Full.Input27m
section
namespace Freq

def raw27m : Raw where
  w := 1536941793130858159006060565637124213674
  W := 48760958527877232150044604080668980499
  K := 1655345542049358231687938546000413593806
  h := 724849051511805214921529433323797090206
  upper := fun i j =>
    let v := ((([
    [0, 0, 0, 0, 137530620000000000000000000000000000000, -603879000000000000000000000000000000000, 603200349149381327165684610824333303671, 299930536967130965130148504792418137646, -609310560000000000000000000000000000000, 2859011485503350415345790607675799541021, -253031280000000000000000000000000000000, 1358407560000000000000000000000000000000, -21840780000000000000000000000000000000, -1367147880000000000000000000000000000000, 1489688580000000000000000000000000000000, -150412400000000000000000000000000000000, 613487820000000000000000000000000000000],
    [0, 0, -137530620000000000000000000000000000000, 603879000000000000000000000000000000000, 0, -149965268483565482565074252396209068823, 2414158698298762654331369221648666607341, -642539409701200683295415718787505150716, 840232447868461298895013985084946425414, 254964060000000000000000000000000000000, -1506912780000000000000000000000000000000, -621067100000000000000000000000000000000, 1555210920000000000000000000000000000000, -496053420000000000000000000000000000000, 204495940000000000000000000000000000000, 451237200000000000000000000000000000000],
    [-10000000, -10077205, 7912730, -42425163, 9630643, 1394785, -18738227, -100196311, -16799831, -3509512, -27375953, 27072758, -62599477, -24962389, -66923233],
    [-12461651, -19677771, -29068050, 8361908, -26991622, -16485826, 75084593, 3569522, -2456455, 4715415, 17752480, 24377345, -19544826, -33311212],
    [11632945, 28109696, -26991622, 32558390, 1670820, 111061656, 29353812, -11199808, -3888881, -26652833, 32463937, 28108230, 126010729],
    [-10050647, 6530599, 28136365, 2346016, -142692538, 13863228, -5597490, 1116525, 74737881, -17827783, 792574, -3913584],
    [160105900, -23606863, 21404870, -98445818, -39306424, -67539266, 54629621, 53416135, 76369968, -19968738, -17542632],
    [103868403, 5830245, -21735933, 2124064, -17276026, -44564135, -39597481, -57406564, 3773156, 36637351],
    [83806260, -31606106, 864769, 37866939, 88912473, 7708763, -121285881, -693301, -37599571],
    [179093927, -16381618, 63077817, -116080049, 22985531, 76388140, -29940695, 63951028],
    [8368011, 15907642, -19069925, -198955800, -22052018, -26829575, 1699370],
    [199961836, 37577330, -176035491, -39542213, 10993873, -10211980],
    [199993544, -3398058, 32133426, 4365577, -176914680],
    [-199560491, 107992044, -199953054, 83220149],
    [184048900, -9520874, 126330229],
    [8582547, -11719427],
    [199996670]] : List (List ℤ)).getD i []).getD (j-i) 0)
    if i < 2 then v else v*(6*10^31)

def data27m : Data where
  raw := raw27m
  first := fun k => match k with
    | 1 => toBook [352567020150, 0, -839027558464, 0, 130975742759]
    | 2 => toBook [14007446846548, 0, -36158392252274, 0, 6756656010061, 0, -1894523292965, 0, 220004897628]
    | 3 => toBook [121171945346663, 0, -284478143986607, 0, 177494771610191, 0, -11093800749467, 0, -1067875667648, 0, -537202945632]
    | 4 => toBook [445168710205392, 0, -1615007072515471, 0, 611977748877398, 0, 417462165690386, 0, 151288126039304, 0, -7509825785603, 0, -2626539830653, 0, -439626065887]
    | 5 => toBook [194770594663876, 0, -658757103120065, 0, 275966553884614, 0, -173078764115276, 0, 216292109293755, 0, -18824010884598, 0, 505497521520, 0, -307109856723, 0, 37595576655]
    | _ => []
  A := toBook [-1337937395489569, 0, 4392912002016560, 0, 2526070843739442, 0, 7149273223573461, 0, -3385318982368856, 0, -444570040525425, 0, -268334189729670, 0, 79968264508819, 0, 8977123898661, 0, -269820162147, 0, 3243916957]
  B := toBook [1383251472017327, 2425680318144937, -2290720517146298, -3965242604295886, -3684735653589432, -1007379250472400, -3009308400329776, -8506714176134151, -2071781853421049, 369302997732665, 2147644018238808, 303690116143166, -174375852682057, -118477218224657, -49893666432053, 8756551024596, -5367735561648, -617517248488, -175630555688, 21064885730]

end Freq
end

-- Full.Test27m
section
namespace Freq

set_option maxRecDepth 4096
set_option maxHeartbeats 24000000

lemma lead27m_1 : data27m.leadTest 1 = true := by decide +kernel
lemma lead27m_2 : data27m.leadTest 2 = true := by decide +kernel
lemma lead27m_3 : data27m.leadTest 3 = true := by decide +kernel
lemma lead27m_4 : data27m.leadTest 4 = true := by decide +kernel
lemma lead27m_5 : data27m.leadTest 5 = true := by decide +kernel

lemma diag27m : data27m.sumTest = true := by decide +kernel
lemma off27m : data27m.offTest = true := by decide +kernel

theorem tested27m : Tested data27m := by
  refine ⟨?_,diag27m,off27m⟩
  intro k h₁ h₂
  interval_cases k
  · exact lead27m_1
  · exact lead27m_2
  · exact lead27m_3
  · exact lead27m_4
  · exact lead27m_5

end Freq
end

-- Full.Input27
section
namespace Freq

def raw27 : Raw where
  w := 1536941793130858159006060565637124213674
  W := 48760958527877232150044604080668980499
  K := 1655345542049358231687938546000413593806
  h := 724849051511805214921529433323797090206
  upper := fun i j =>
    let v := ((([
    [0, 0, 0, 0, 407456580000000000000000000000000000000, -1385258520000000000000000000000000000000, 1332187659915137020195293475075065790342, 479541267459995582168252922510374533943, -3681731940000000000000000000000000000000, 1980759202561585850433908507404086856998, -1023589500000000000000000000000000000000, 4173666840000000000000000000000000000000, 421592180000000000000000000000000000000, -4357383240000000000000000000000000000000, 730674900000000000000000000000000000000, -123893140000000000000000000000000000000, 1798075800000000000000000000000000000000],
    [0, 0, -407456580000000000000000000000000000000, 1385258520000000000000000000000000000000, 0, -239770633729997791084126461255187266972, 5434892359830274040390586950150131580683, -1900472515063020160351326076673434552353, 3007121343234412054995906200721177714769, 2884006800000000000000000000000000000000, 1063162860000000000000000000000000000000, -2087855920000000000000000000000000000000, -534101640000000000000000000000000000000, -1906184520000000000000000000000000000000, 599358600000000000000000000000000000000, 371679420000000000000000000000000000000],
    [-10000000, -24013378, 6376207, -89495817, -8026588, 8933413, -107973669, -310711875, -116280060, -3907986, 37027973, 113070212, -141345543, -41706803, -145967546],
    [-11619102, -63174359, -61682531, -9408237, -43499681, 9402140, 71766764, -44800145, -83614613, 24314764, 183415869, 63876728, -12909539, -32264595],
    [12780438, 57293676, -43499748, 58744901, 25815751, 319898217, 105399987, 51521754, -22422848, -135397009, 69962306, 52538218, 187481747],
    [-30480359, 32861019, 52031725, -67246918, -312841923, 33010980, -53960661, 57491566, 137876216, -34354679, 5176975, -30225530],
    [274271974, -13731948, -21261730, -242459991, -44760192, -159151238, 166130273, 204706391, 190551107, 20150046, 101525409],
    [205752545, 32539673, 21368796, 51114952, -24862040, -114666217, -114077248, -59797411, -759656, 91704506],
    [318958692, -177189367, 43668349, 78518088, 246746714, 115233305, 33309602, 69095063, -32694692],
    [319941972, 63469501, 3583809, -243317898, 89208661, 155162766, 3166578, 319587125],
    [145638356, 50581726, -3202841, -225636341, 74273750, -31899434, 131037702],
    [319992428, 18218121, -192688883, -59923853, 21366019, -16386103],
    [319994525, 195968648, 135259133, 19074552, -186892180],
    [-105899827, 203100995, -170886557, 136686662],
    [319994365, 76868655, 232090370],
    [51584129, 8978451],
    [287155399]] : List (List ℤ)).getD i []).getD (j-i) 0)
    if i < 2 then v else v*(6*10^31)

def data27 : Data where
  raw := raw27
  first := fun k => match k with
    | 1 => toBook [1168592109248, 0, -1266992942217, 0, 1541345277382]
    | 2 => toBook [136630347744622, 0, -205513634991954, 0, 178258910883019, 0, -230465246194, 0, 10284447644664]
    | 3 => toBook [1829646498417394, 0, -4098320732777700, 0, 4036438182737159, 0, -1418775357045330, 0, -420815603999233, 0, -50391465041937]
    | 4 => toBook [3853801502822716, 0, -11940813822599697, 0, 11345678629935011, 0, 123792066988660, 0, -1625146147714967, 0, -1540059483082564, 0, -287462645544315, 0, -24484975516847]
    | 5 => toBook [3584949581307758, 0, -34545035994908839, 0, 40282407927925262, 0, 18766337954952741, 0, 5459130213786796, 0, -2636756329721694, 0, -532687176264027, 0, -40274238036614, 0, 2156075716756]
    | _ => []
  A := toBook [-70793431902069678, 0, 616644984576536489, 0, -1128320104770516387, 0, -174985350356296763, 0, -712356807159158224, 0, -257784769881955606, 0, -74758032099570332, 0, 1751927680573923, 0, 206469598753693, 0, -16277827612925, 0, 269251107517]
  B := toBook [72404430142601230, 130552082608657217, -508469887169442050, -930636681747146320, 363575181581288598, 1392912715801621339, 1322563025118598424, 379489798102947656, -39983559908422636, 43384152542802545, -165041553197030079, -67370085159772704, -131295547057576206, -28502548311602467, -13113297037924142, 1113966912342336, 135438275142789, 67642213069238, 11173943349048, -1418194280343]

end Freq
end

-- Full.Test27
section
namespace Freq

set_option maxRecDepth 4096
set_option maxHeartbeats 24000000

lemma lead27_1 : data27.leadTest 1 = true := by decide +kernel
lemma lead27_2 : data27.leadTest 2 = true := by decide +kernel
lemma lead27_3 : data27.leadTest 3 = true := by decide +kernel
lemma lead27_4 : data27.leadTest 4 = true := by decide +kernel
lemma lead27_5 : data27.leadTest 5 = true := by decide +kernel

lemma diag27 : data27.sumTest = true := by decide +kernel
lemma off27 : data27.offTest = true := by decide +kernel

theorem tested27 : Tested data27 := by
  refine ⟨?_,diag27,off27⟩
  intro k h₁ h₂
  interval_cases k
  · exact lead27_1
  · exact lead27_2
  · exact lead27_3
  · exact lead27_4
  · exact lead27_5

end Freq
end

-- Full.Matches
section
namespace Tight
open Spectral Freq

def Seed.row₀ (t : Seed) (r : Raw) : Fin 17 → Fixed :=
  let a := entry r
  ![Fixed.ct 0,Fixed.ct 0,Fixed.ct 0,Fixed.ct 0,(a 1 3).minus,(a 1 4).minus,
    (a 1 4).minus.plus ((t.C₁ r).div (Fixed.ct 2)),t.C₀ r,a 0 8,
    (t.P r).minus.sub (a 1 11),a 0 10,a 0 11,((a 0 14).sub (a 1 13)).div (Fixed.ct 3),
    a 0 13,a 0 14,(a 1 16).minus.div (Fixed.ct 3),a 0 16]

def Seed.row₁ (t : Seed) (r : Raw) : Fin 17 → Fixed :=
  let a := entry r
  ![Fixed.ct 0,Fixed.ct 0,Fixed.ct 0,a 1 3,a 1 4,Fixed.ct 0,(t.C₀ r).minus.div (Fixed.ct 2),
    t.C₁ r,(a 0 10).sub (t.ZI r),(t.Q r).plus (a 0 11),a 1 10,a 1 11,
    ((a 1 14).plus (a 0 13)).div (Fixed.ct 3),a 1 13,a 1 14,(a 0 16).div (Fixed.ct 3),a 1 16]

lemma Fit.row₀ {t : Seed} {p : Loop} (h : Fit t p) (r : Raw) (i : Fin 17) :
    (t.row₀ r i).Holds (Touch.head₀ p r.real i) := by
  fin_cases i
  · exact const_zero
  · exact const_zero
  · exact const_zero
  · exact const_zero
  · exact (value_ok r 1 3).minus
  · exact (value_ok r 1 4).minus
  · exact (value_ok r 1 4).minus.plus ((h.q17 r).div const_two (by decide))
  · exact h.q07 r
  · exact value_ok r 0 8
  · exact (h.pr r).minus.sub (value_ok r 1 11)
  · exact value_ok r 0 10
  · exact value_ok r 0 11
  · exact ((value_ok r 0 14).sub (value_ok r 1 13)).div const_three (by decide)
  · exact value_ok r 0 13
  · exact value_ok r 0 14
  · exact (value_ok r 1 16).minus.div const_three (by decide)
  · exact value_ok r 0 16

lemma Fit.row₁ {t : Seed} {p : Loop} (h : Fit t p) (r : Raw) (i : Fin 17) :
    (t.row₁ r i).Holds (Touch.head₁ p r.real i) := by
  fin_cases i
  · exact const_zero
  · exact const_zero
  · exact const_zero
  · exact value_ok r 1 3
  · exact value_ok r 1 4
  · exact const_zero
  · exact (h.q07 r).minus.div const_two (by decide)
  · exact h.q17 r
  · exact (value_ok r 0 10).sub (h.zi r)
  · exact (h.pi₁ r).plus (value_ok r 0 11)
  · exact value_ok r 1 10
  · exact value_ok r 1 11
  · exact ((value_ok r 1 14).plus (value_ok r 0 13)).div const_three (by decide)
  · exact value_ok r 1 13
  · exact value_ok r 1 14
  · exact (value_ok r 0 16).div const_three (by decide)
  · exact value_ok r 1 16

def params (t : Seed) (r : Raw) : Bool :=
  t.X.check r.w 2 && t.Y.check r.W 2 && (Fixed.around t.K 10).check r.K 2 && t.H.check r.h 2

def rows (t : Seed) (r : Raw) : Bool :=
  decide (r.coeff 2 2 = -(scale:ℤ)) &&
  decide (∀ j : Fin 17, (t.row₀ r j).check (r.coeff 0 j.val) 2 = true) &&
  decide (∀ j : Fin 17, (t.row₁ r j).check (r.coeff 1 j.val) 2 = true)

lemma atoms_valid {t : Seed} {p : Loop} {r : Raw} (h : Fit t p) (k : params t r = true)
    (j : Atom) : (r.input.atoms j).Holds (scale * atom p j) := by
  simp only [params,Bool.and_eq_true] at k
  cases j
  · simp [Raw.input,Raw.atoms,Pack.Ball.Holds,Pack.Ball.nat,atom]
  · rw [atom,mul_one]; exact Pack.Ball.nat_holds _
  · norm_num [Raw.input,Raw.atoms,Pack.Ball.Holds,Pack.Ball.nat,scale,atom]
  · norm_num [Raw.input,Raw.atoms,Pack.Ball.Holds,Pack.Ball.nat,scale,atom]
  · rw [atom,mul_neg,mul_one]; exact (Pack.Ball.nat_holds _).minus
  · rw [atom,mul_neg]; exact (Fixed.near h.w k.1.1.1).minus
  · exact Fixed.near h.W k.1.1.2
  · rw [atom,mul_neg]; exact (Fixed.near h.K k.1.2).minus
  · rw [atom,mul_neg]; exact (Fixed.near h.H k.2).minus

lemma coeff_sym (r : Raw) (i j : ℕ) : r.coeff i j = r.coeff j i := by
  rw [Raw.coeff,Raw.coeff,min_comm i j,max_comm i j]

lemma outside (i : Fin 17) (h : i ≠ 0) (k : i ≠ 1) : ¬ i.val ≤ 1 := by omega

theorem matrix_valid {t : Seed} {p : Loop} {r : Raw} (h : Fit t p) (k : rows t r = true)
    (i j : Fin 17) :
    (r.input.q i.val j.val).Holds (scale * Touch.witness p r.real i j) := by
  simp only [rows,Bool.and_eq_true,decide_eq_true_eq] at k
  have h₀ (n : Fin 17) :
      (r.body 0 n.val).Holds (scale * Touch.witness p r.real 0 n) := by
    rw [Touch.row₀,Raw.body,if_pos (Or.inl (by decide))]
    exact Fixed.near (h.row₀ r n) (k.1.2 n)
  have h₁ (n : Fin 17) :
      (r.body 1 n.val).Holds (scale * Touch.witness p r.real 1 n) := by
    rw [Touch.row₁,Raw.body,if_pos (Or.inl le_rfl)]
    exact Fixed.near (h.row₁ r n) (k.2 n)
  have hb (x y : ℕ) : r.body x y = r.body y x := by
    simp only [Raw.body,coeff_sym r x y,or_comm]
  change (r.body i.val j.val).Holds _
  by_cases hi : i = 0
  · subst i; exact h₀ j
  by_cases hj : j = 0
  · subst j; rw [hb,Touch.symmetric]; exact h₀ i
  by_cases hi' : i = 1
  · subst i; exact h₁ j
  by_cases hj' : j = 1
  · subst j; rw [hb,Touch.symmetric]; exact h₁ i
  rw [Raw.body,if_neg (not_or.mpr ⟨outside i hi hi',outside j hj hj'⟩)]
  simp only [Touch.witness,hi,hj,hi',hj',ite_false]
  split
  · rename_i hij
    obtain ⟨rfl,rfl⟩ := hij
    have hm : r.coeff (2:Fin 17).val (2:Fin 17).val = -(scale:ℤ) := k.1.1
    rw [hm,mul_neg,mul_one]
    simpa only [Int.cast_neg,Int.cast_natCast] using Pack.Ball.int_holds (-(scale:ℤ))
  have he : r.real (min i j) (max i j) = (r.coeff i.val j.val:ℝ)/scale := by
    simp [Raw.real,Raw.coeff]
  rw [he,mul_div_cancel₀ _ (show (scale:ℝ) ≠ 0 by norm_num [scale])]
  exact Pack.Ball.int_holds _

theorem calibrated {t : Seed} {p : Loop} {r : Raw} (h : Fit t p)
    (hp : params t r = true) (hr : rows t r = true) :
    r.input.Valid scale p (Touch.witness p r.real) :=
  ⟨atoms_valid h hp,matrix_valid h hr⟩

end Tight
end

-- Full.Inputs
section
namespace Freq
open Spectral Tight

def criticalLoop {m : Model} (s : Scale m) := s.loop s.first_pos.le

set_option maxRecDepth 4096
set_option maxHeartbeats 2400000

lemma fit7 : Tight.Fit seed7 (criticalLoop critical7) :=
  Tight.fit anchor7 (by decide +kernel) (by decide +kernel)
lemma fit27 : Tight.Fit seed27 (criticalLoop critical27) :=
  Tight.fit anchor27 (by decide +kernel) (by decide +kernel)

def Q7 := Touch.witness (criticalLoop critical7) raw7.real
lemma input7 : raw7.input.Valid scale (criticalLoop critical7) Q7 :=
  Tight.calibrated fit7 (by decide +kernel) (by decide +kernel)
lemma enclosed7 : Enclosed data7 (criticalLoop critical7) Q7 :=
  enclose input7 tested7

def Q27m := Touch.witness (criticalLoop critical27) raw27m.real
lemma input27m : raw27m.input.Valid scale (criticalLoop critical27) Q27m :=
  Tight.calibrated fit27 (by decide +kernel) (by decide +kernel)
lemma enclosed27m : Enclosed data27m (criticalLoop critical27) Q27m :=
  enclose input27m tested27m

def Q27 := Touch.witness (criticalLoop critical27) raw27.real
lemma input27 : raw27.input.Valid scale (criticalLoop critical27) Q27 :=
  Tight.calibrated fit27 (by decide +kernel) (by decide +kernel)
lemma enclosed27 : Enclosed data27 (criticalLoop critical27) Q27 :=
  enclose input27 tested27

end Freq
end

-- Full.TailData
section
namespace Freq
set_option maxRecDepth 4096
set_option maxHeartbeats 18000000

lemma lengths7 : data7.lengthOK = true := by decide +kernel
lemma leading7 (k : ℕ) (h : 0 < k) (hu : k ≤ 5) :
    leadPass (data7.first k) = true := by
  interval_cases k <;> decide +kernel

lemma amplitude7 : ampCheck data7 ⟨130,0⟩ = true := by decide +kernel

lemma lengths27 : data27.lengthOK = true := by decide +kernel
lemma leading27 (k : ℕ) (h : 0 < k) (hu : k ≤ 5) :
    leadPass (data27.first k) = true := by
  interval_cases k <;> decide +kernel

lemma amplitude27 : ampCheck data27 ⟨440,0⟩ = true := by decide +kernel

lemma lengths27m : data27m.lengthOK = true := by decide +kernel
lemma leading27m (k : ℕ) (h : 0 < k) (hu : k ≤ 5) :
    leadPass (data27m.first k) = true := by
  interval_cases k <;> decide +kernel

lemma amplitude27m : ampCheck data27m ⟨405,0⟩ = true := by decide +kernel

end Freq
end

-- Full.BandData
section
namespace Freq
open Tight (seed7 seed27)

set_option maxHeartbeats 30000000
set_option maxRecDepth 8000

lemma band7 : Band data7 seed7 0 130 := by
  refine ⟨by decide,by decide,by decide,by decide,lengths7,?_,?_,?_,?_,?_,amplitude7⟩
  all_goals decide +kernel

lemma band27m : Band data27m seed27 82 405 := by
  refine ⟨by decide,by decide,by decide,by decide,lengths27m,?_,?_,?_,?_,?_,amplitude27m⟩
  all_goals decide +kernel

lemma band27 : Band data27 seed27 90 440 := by
  refine ⟨by decide,by decide,by decide,by decide,lengths27,?_,?_,?_,?_,?_,amplitude27⟩
  all_goals decide +kernel

end Freq
end

-- Full.Spectrum
section
namespace Freq
open Spectral

lemma atom_loop {m : Model} (s : Scale m) {τ : ℝ} (ht : 0 ≤ τ) (a : Atom) :
    atom (s.loop ht) a = atom (criticalLoop s) a := by
  cases a <;> rfl

lemma pencil_loop {m : Model} (s : Scale m) {τ : ℝ} (ht : 0 ≤ τ)
    (Q : Touch.Coeff) (a b : Bool) :
    pencil (s.loop ht) Q a b = pencil (criticalLoop s) Q a b := by
  simp only [pencil,front,back,formal,atom_loop s ht]

set_option maxRecDepth 8192 in
lemma describe_loop {m : Model} {s : Scale m} {τ : ℝ} {Q : Touch.Coeff} {g : Series}
    (h : Describes g (criticalLoop s) Q) (ht : 0 ≤ τ) : Describes g (s.loop ht) Q := by
  unfold Describes diag off
  rw [pencil_loop s ht Q false false, pencil_loop s ht Q true true, pencil_loop s ht Q false true]
  exact h

lemma first_angle {m : Model} (s : Scale m) : (criticalLoop s).θ = s.phase := by
  change s.speed * s.firstDelay = s.phase
  rw [Scale.firstDelay,mul_div_cancel₀ _ s.posSpeed.ne']

lemma at_one {m : Model} {s : Scale m} (hb : s.Balanced)
    {R : Touch.Coeff} {g : Series}
    (h : Describes g (criticalLoop s) (Touch.witness (criticalLoop s) R)) :
    g.f s.phase 1 = 0 ∧ HasDerivAt (g.f s.phase) 0 1 := by
  have he := h.exact (Touch.symmetric _ _)
  rw [first_angle] at he
  obtain ⟨h₁,h₂⟩ := Touch.double_zero s hb R
  exact ⟨(he 1).symm.trans (congrArg Complex.re h₁),
    h₂.congr_of_eventuallyEq (Filter.Eventually.of_forall fun x => (he x).symm)⟩

theorem spectrum {m : Model} {s : Scale m} (hb : s.Balanced)
    {R : Touch.Coeff} {d : Data} {t : Tight.Seed} {j L : ℕ}
    (htest : Enclosed d (criticalLoop s) (Touch.witness (criticalLoop s) R))
    (hminor : ∀ k, 0 < k → k ≤ 5 → leadPass (d.first k) = true)
    (hband : Band d t j L) (hparam : Tight.Valid t s) (hθ : s.phase ≤ 2)
    {τ : ℝ} (ht : 0 ≤ τ) (hlo : Pack.at100 j*s.firstDelay ≤ τ)
    (hhi : τ ≤ s.firstDelay) (x : ℝ) :
    MinorTest ((s.loop ht).gram (Touch.witness (criticalLoop s) R) x) := by
  apply minor_sufficient
  · intro k hk hk'
    rw [pencil_loop]
    exact leads htest hminor x k hk hk'
  obtain ⟨g,hg,he⟩ := series_of htest
  obtain ⟨h₀,h₁⟩ := at_one hb he
  have hsmall : Small t.D s.phase := ⟨Fixed.around_ok hparam.phase,s.phase_pos.le,hθ⟩
  have h1 : Pack.at100 j*s.phase ≤ (s.loop ht).θ := by
    have ha := mul_le_mul_of_nonneg_left hlo s.posSpeed.le
    rw [mul_left_comm,Scale.firstDelay,mul_div_cancel₀ _ s.posSpeed.ne'] at ha
    exact ha
  have h2 : (s.loop ht).θ ≤ s.phase := (mul_le_mul_of_nonneg_left hhi s.posSpeed.le).trans_eq
    (first_angle s)
  have hz := hband.covers hg hsmall h₀ h₁ h1 h2 (abs_nonneg x)
  rw [(describe_loop he ht).exact (Touch.symmetric _ _)]
  rcases le_total 0 x with hx|hx
  · rwa [abs_of_nonneg hx] at hz
  rwa [abs_of_nonpos hx,he.even] at hz

theorem spectrum7 {τ : ℝ} (ht : 0 ≤ τ) (hu : τ ≤ critical7.firstDelay) (σ : ℝ) :
    MinorTest ((critical7.loop ht).gram Q7 σ) :=
  spectrum balanced7 enclosed7 leading7 band7 Tight.anchor7
    (Grid.phase7.2.trans (by norm_num)) ht (by simpa [Pack.at100]) hu σ

theorem spectrum27m {τ : ℝ} (ht : 0 ≤ τ) (hl : 82/100*critical27.firstDelay ≤ τ)
    (hu : τ ≤ critical27.firstDelay) (σ : ℝ) :
    MinorTest ((critical27.loop ht).gram Q27m σ) :=
  spectrum balanced27 enclosed27m leading27m band27m Tight.anchor27
    (Grid.phase27.2.trans (by norm_num)) ht (by simpa [Pack.at100] using hl) hu σ

theorem spectrum27 {τ : ℝ} (ht : 0 ≤ τ) (hl : 90/100*critical27.firstDelay ≤ τ)
    (hu : τ ≤ critical27.firstDelay) (σ : ℝ) :
    MinorTest ((critical27.loop ht).gram Q27 σ) :=
  spectrum balanced27 enclosed27 leading27 band27 Tight.anchor27
    (Grid.phase27.2.trans (by norm_num)) ht (by simpa [Pack.at100] using hl) hu σ

end Freq
end

-- Full.LocalOnly
section
open Freq Spectral

def StateTest {m : Model} (s : Scale m) (Q : Touch.Coeff) (l u : ℝ) :=
  ∀ x v : ℝ, (x,v,0) ∈ s.band l u →
    LocalDet (s.loop (le_refl (0:ℝ))) Q s.weight x v

theorem matrix7_of_state (h : StateTest critical7 Q7 (59/100) (161/100)) : Matrix7 :=
  ⟨Q7,Touch.symmetric _ _,h,fun _ ht _ hu => spectrum7 ht hu⟩

theorem matrix27_of_state
    (h : StateTest critical27 Q27m (78/100) (120384/100000))
    (k : StateTest critical27 Q27 (63/100) (1337/1000)) : Matrix27 := by
  have hm : 90/100*critical27.firstDelay ≤ critical27.firstDelay :=
    mul_le_of_le_one_left critical27.first_pos.le (by norm_num)
  exact ⟨⟨Q27m,Touch.symmetric _ _,h,fun _ ht hl hu => spectrum27m ht hl (hu.trans hm)⟩,
    ⟨Q27,Touch.symmetric _ _,k,fun _ ht hl hu => spectrum27 ht hl hu⟩⟩

theorem stretch_from_states
    (h : StateTest critical7 Q7 (59/100) (161/100))
    (k : StateTest critical27 Q27m (78/100) (120384/100000))
    (l : StateTest critical27 Q27 (63/100) (1337/1000)) :
    ThroughCrossing critical7 ∧ ThroughCrossing critical27 :=
  stretch_from_matrices (matrix7_of_state h) (matrix27_of_state k l)
end

-- Full.ExpJet
section
open Finset Real
namespace Jet

def base (l x : ℝ) (j : ℕ) : ℝ :=
  ∑ k ∈ range j, (l*x)^k/(k.factorial:ℝ)
def E (l x : ℝ) (j : ℕ) : ℝ :=
  if x = 0 then l^j/(j.factorial:ℝ) else (Real.exp (l*x)-base l x j)/x^j

lemma base_zero (l : ℝ) (j : ℕ) (h : j ≠ 0) : base l 0 j = 1 := by
  cases j with
  | zero => contradiction
  | succ n => simp [base,Finset.sum_range_succ']

lemma E_id (l x : ℝ) (j : ℕ) : x^j*E l x j = exp (l*x)-base l x j := by
  by_cases hx : x = 0
  · subst x
    rcases eq_or_ne j 0 with hj|hj
    · simp [hj,E,base]
    simp [base_zero l j hj,zero_pow hj]
  rw [E,if_neg hx,mul_div_cancel₀ _ (pow_ne_zero j hx)]

lemma E0 (l x : ℝ) : E l x 0 = exp (l*x) := by
  simpa [base] using E_id l x 0
lemma E1 (l x : ℝ) : x*E l x 1 = exp (l*x)-1 := by
  simpa [base] using E_id l x 1
lemma E2 (l x : ℝ) : x^2*E l x 2 = exp (l*x)-1-l*x := by
  rw [E_id]
  norm_num [base,Finset.sum_range_succ,Nat.factorial]
  ring
lemma E3 (l x : ℝ) : x^3*E l x 3 = exp (l*x)-1-l*x-l^2*x^2/2 := by
  rw [E_id]
  norm_num [base,Finset.sum_range_succ,Nat.factorial]
  ring

lemma exp_bound {l x : ℝ} {n : ℕ} (hl : |l| ≤ 7) (hx : |x| ≤ 55/100) (hn : 36 ≤ n) :
    |exp (l*x)-base l x n| ≤ |l*x|^n/n.factorial*2 := by
  have hv : ‖((l*x:ℝ):ℂ)‖ / (n.succ:ℝ) ≤ 1/2 := by
    rw [Complex.norm_real,Real.norm_eq_abs,abs_mul,div_le_iff₀ (by positivity)]
    push_cast
    have h₀ : (36:ℝ) ≤ n := by exact_mod_cast hn
    linarith only [h₀,mul_le_mul hl hx (abs_nonneg _) (by norm_num)]
  have ha := Complex.exp_bound' hv
  rw [← Complex.ofReal_exp,show (∑ i ∈ range n, ((l*x:ℝ):ℂ)^i/(i.factorial:ℂ)) =
    (↑(base l x n):ℂ) by simp [base,Complex.ofReal_sum],← Complex.ofReal_sub,
    Complex.norm_real,Complex.norm_real,Real.norm_eq_abs,Real.norm_eq_abs] at ha
  exact ha

lemma exp_remainder {l x : ℝ} {n : ℕ} (hl : |l| ≤ 7) (hx : |x| ≤ 55/100) (hn : 36 ≤ n) :
    ∃ r : ℝ, |r| ≤ 2*|l|^n/n.factorial ∧ exp (l*x) = base l x n + r*x^n := by
  by_cases hz : x = 0
  · refine ⟨0,by rw [abs_zero];positivity,?_⟩
    subst x
    simp [base_zero l n (by omega)]
  have he := exp_bound hl hx hn
  refine ⟨(exp (l*x)-base l x n)/x^n,?_,?_⟩
  · rw [abs_div,div_le_iff₀ (abs_pos.mpr (pow_ne_zero _ hz)),abs_pow]
    rw [abs_mul,mul_pow] at he
    exact he.trans_eq (by ring)
  rw [div_mul_cancel₀ _ (pow_ne_zero _ hz),add_sub_cancel]

lemma size {j : ℕ} (hj : j ≤ 3) :
    2*(7:ℝ)^(j+36)/(j+36).factorial*(55/100)^36 ≤ 1/(10:ℝ)^19 := by
  interval_cases j <;> norm_num [Nat.factorial]

def coeff (l a : ℝ) (j i : ℕ) :=
  (l^(j+i)/(j+i).factorial)*a^i

lemma expand_base (l a u : ℝ) (j n : ℕ) :
    base l (a*u) (j+n) = base l (a*u) j +
      (a*u)^j * ∑ i ∈ range n, coeff l a j i * u^i := by
  rw [base,Finset.sum_range_add,base,Finset.mul_sum]
  congr 1
  refine Finset.sum_congr rfl fun i _ => ?_
  rw [coeff,mul_pow,pow_add (a*u)]
  ring

theorem analytic {l a u : ℝ} {j : ℕ}
    (hl : |l| ≤ 7) (ha : 0 < a) (ha' : a ≤ 55/100) (hu : |u| ≤ 1) (hj : j ≤ 3) :
    ∃ ε : ℝ, |ε| ≤ 1/(10:ℝ)^19 ∧
      E l (a*u) j = Pack.eval (((List.range 36).map (coeff l a j))++[ε]) u := by
  have hx : |a*u| ≤ 55/100 := by
    rw [abs_mul,abs_of_pos ha]
    exact (mul_le_of_le_one_right ha.le hu).trans ha'
  obtain ⟨r,hr,he⟩ := exp_remainder hl hx (show 36 ≤ j+36 by omega)
  refine ⟨r*a^36,?_,?_⟩
  · rw [abs_mul,abs_pow,abs_of_pos ha]
    refine le_trans ?_ (size hj)
    exact mul_le_mul (hr.trans (div_le_div_of_nonneg_right
      (mul_le_mul_of_nonneg_left (pow_le_pow_left₀ (abs_nonneg _) hl _) (by norm_num))
        (Nat.cast_nonneg _))) (pow_le_pow_left₀ ha.le ha' _) (by positivity) (by positivity)
  rw [Trig.polynomial_append,List.length_map,List.length_range,Trig.polynomial_repr]
  by_cases h : u = 0
  · subst u
    rw [mul_zero,E,if_pos rfl]
    rw [Finset.sum_eq_single 0]
    · simp [coeff]
    · intro i _ hi
      rw [zero_pow hi,mul_zero]
    simp
  apply mul_left_cancel₀ (pow_ne_zero j (mul_ne_zero ha.ne' h))
  rw [E_id,he,expand_base,pow_add (a*u) j 36,mul_pow a u 36]
  ring

end Jet
end

-- Full.Two
section
open Polynomial Finset
namespace Pack

abbrev Poly2 := Polynomial (Polynomial ℝ)

def Bounded (p : Poly2) (n : ℕ) := ∀ i, (p.coeff i).natDegree ≤ n

def flat (p : Poly2) := p.eval (X^11)
def at2 (p : Poly2) (x y : ℝ) := (p.eval (C x)).eval y

def At2 (x y : ℝ) (n : ℕ) (a : Code) (z : ℝ) : Prop :=
  ∃ p : Poly2, Bounded p n ∧ Covers a (flat p) ∧ at2 p x y = z

def mon (n : ℕ) : Code := fun t => Ball.nat (t^n)

lemma mon_ok (n : ℕ) : Covers (mon n) (X^n) := by
  refine ⟨X^n,0,X^n,fun t => ?_,fun i => ?_⟩
  · simp [mon,Ball.nat]
  by_cases hi : i = n
  · subst i
    simpa [Ball.nat] using Ball.nat_holds 1
  simpa [coeff_X_pow,hi] using Ball.zero

lemma Bounded.mul {p q : Poly2} {m n : ℕ} (h : Bounded p m) (k : Bounded q n) :
    Bounded (p*q) (m+n) := by
  intro i
  rw [coeff_mul]
  exact natDegree_sum_le_of_forall_le _ _ fun j _ => natDegree_mul_le_of_le (h _) (k _)

lemma Bounded.const {p : ℝ[X]} {n : ℕ} (h : p.natDegree ≤ n) : Bounded (C p) n := by
  intro i
  rw [coeff_C]
  split
  · exact h
  simp

lemma flat_coeff {p : Poly2} {n : ℕ} (h : Bounded p n) (hn : n ≤ 10)
    (i j : ℕ) (hj : j ≤ 10) :
    (flat p).coeff (11*i+j) = (p.coeff i).coeff j := by
  rw [flat,eval_eq_sum_range,finsetSum_coeff]
  rw [Finset.sum_eq_single i]
  · rw [← pow_mul,add_comm (11*i) j,coeff_mul_X_pow]
  · intro k _ hk
    rw [← pow_mul,coeff_mul_X_pow']
    split
    · apply coeff_eq_zero_of_natDegree_lt
      have hh := h k
      omega
    rfl
  intro hi
  have hd := Nat.lt_of_not_ge (show ¬i ≤ p.natDegree by simpa using hi)
  rw [coeff_eq_zero_of_natDegree_lt hd,zero_mul,coeff_zero]

namespace At2

lemma widen {x y z : ℝ} {d e : ℕ} {a : Code} (h : At2 x y d a z) (hd : d ≤ e) :
    At2 x y e a z := by
  obtain ⟨p,hp,hc,he⟩ := h
  exact ⟨p,fun i => (hp i).trans hd,hc,he⟩

lemma const {x y z : ℝ} {c : Ball} (h : c.Holds z) : At2 x y 0 (lit c) z :=
  ⟨C (C z),Bounded.const (by simp),by rw [flat,eval_C];exact Covers.const h,
    by simp [at2]⟩

lemma nat (x y : ℝ) (n : ℕ) : At2 x y 0 (num n) n := const (Ball.nat_holds _)
lemma int (x y : ℝ) (n : ℤ) : At2 x y 0 (lit (Ball.int n)) n := const (Ball.int_holds _)
lemma zero (x y : ℝ) (n : ℕ) : At2 x y n (num 0) 0 := by
  simpa using (nat x y 0).widen (Nat.zero_le n)

lemma x_var (x y : ℝ) : At2 x y 0 (mon 11) x := by
  refine ⟨X,?_,by rw [flat,eval_X];exact mon_ok _,by simp [at2]⟩
  intro i
  rw [coeff_X]
  split <;> simp

lemma y_var (x y : ℝ) : At2 x y 1 var y :=
  ⟨C X,Bounded.const (by simp),by rw [flat,eval_C];exact Covers.var,by simp [at2]⟩

lemma plus {x y u v : ℝ} {a b : Code} {d : ℕ}
    (h : At2 x y d a u) (k : At2 x y d b v) : At2 x y d (add a b) (u+v) := by
  obtain ⟨p,hp,h₁,rfl⟩ := h
  obtain ⟨q,hq,h₂,rfl⟩ := k
  refine ⟨p+q,?_,by rw [flat,eval_add];exact h₁.plus h₂,by simp [at2]⟩
  intro i
  rw [coeff_add]
  exact natDegree_add_le_of_degree_le (hp i) (hq i)

lemma minus {x y u : ℝ} {a : Code} {d : ℕ}
    (h : At2 x y d a u) : At2 x y d (neg a) (-u) := by
  obtain ⟨p,hp,h₁,rfl⟩ := h
  refine ⟨-p,?_,by rw [flat,Polynomial.eval_neg];exact h₁.minus,by simp [at2]⟩
  intro i
  rw [coeff_neg,natDegree_neg]
  exact hp i

lemma diff {x y u v : ℝ} {a b : Code} {d : ℕ}
    (h : At2 x y d a u) (k : At2 x y d b v) : At2 x y d (sub a b) (u-v) := by
  rw [sub_eq_add_neg]
  exact h.plus k.minus

lemma times {x y u v : ℝ} {a b : Code} {d e : ℕ}
    (h : At2 x y d a u) (k : At2 x y e b v) : At2 x y (d+e) (mul a b) (u*v) := by
  obtain ⟨p,hp,h₁,rfl⟩ := h
  obtain ⟨q,hq,h₂,rfl⟩ := k
  exact ⟨p*q,hp.mul hq,by rw [flat,eval_mul]; exact h₁.times h₂,by simp [at2]⟩

lemma times_left {x y u v : ℝ} {a b : Code} {d : ℕ}
    (h : At2 x y 0 a u) (k : At2 x y d b v) : At2 x y d (mul a b) (u*v) := by
  simpa only [zero_add] using h.times k

lemma total {x y : ℝ} {n d : ℕ} {f : ℕ → Code} {g : Fin n → ℝ}
    (h : ∀ i, At2 x y d (f i.val) (g i)) :
    At2 x y d (Pack.total f n) (∑ i, g i) := by
  induction n with
  | zero => simpa [Pack.total] using At2.zero x y d
  | succ n ih =>
    rw [Pack.total,Fin.sum_univ_castSucc]
    exact (ih (g := fun i => g i.castSucc) (fun i => h i.castSucc)).plus (h (Fin.last n))

end At2
end Pack
end

-- Full.Residual
section
open Polynomial Finset
namespace Pack

def allowed (q i : ℕ) : Bool := decide (q ≤ i/11+i%11)

def window (q : ℕ) : ℕ → Code
  | 0 => num 0
  | n+1 => add (window q n) (if allowed q n then mon n else num 0)

def env (q n : ℕ) : ℝ[X] :=
  ∑ i ∈ range n, if allowed q i then X^i else 0

lemma env_ok (q n : ℕ) : Covers (window q n) (env q n) := by
  induction n with
  | zero => simpa [window,env] using Covers.zero
  | succ n ih =>
    rw [env,Finset.sum_range_succ,window]
    refine ih.plus ?_
    split
    · exact mon_ok _
    exact Covers.zero

lemma env_coeff (q n i : ℕ) : (env q n).coeff i =
    if i < n ∧ q ≤ i/11+i%11 then 1 else 0 := by
  rw [env,finsetSum_coeff]
  by_cases h : i < n
  · rw [Finset.sum_eq_single_of_mem i (mem_range.mpr h)]
    · by_cases h' : q ≤ i/11+i%11 <;> simp [allowed,h,h']
    intro j _ hj
    split <;> simp [coeff_X_pow,Ne.symm hj]
  rw [if_neg (by simp [h])]
  apply Finset.sum_eq_zero
  intro j hj
  have hi : i ≠ j := fun he => h (he ▸ mem_range.mp hj)
  split <;> simp [coeff_X_pow,hi]

def residual (q M : ℕ) (a : Code) : Bool :=
  let e := mul (num M) (window q 352)
  check 768 352 (add e a) && check 768 352 (sub e a)

lemma coeff_bound {q M : ℕ} {a : Code} {p : Poly2} (h : Covers a (flat p))
    (hp : Bounded p 10) (hv : residual q M a = true)
    (i j : ℕ) (hj : j ≤ 10) :
    |(p.coeff i).coeff j| ≤ if i < 32 ∧ q ≤ i+j then (M:ℝ) else 0 := by
  simp only [residual,Bool.and_eq_true] at hv
  have he := (Covers.nat M).times (env_ok q 352)
  have h1 := nonneg (he.plus h) hv.1 (11*i+j)
  have h2 := nonneg (he.diff h) hv.2 (11*i+j)
  have hw : ((C (M:ℝ))*env q 352).coeff (11*i+j) =
      if i < 32 ∧ q ≤ i+j then (M:ℝ) else 0 := by
    rw [coeff_C_mul,env_coeff]
    rw [show (11*i+j)/11 = i by omega,show (11*i+j)%11 = j by omega]
    simp [show 11*i+j < 352 ↔ i<32 by omega]
  rw [coeff_add,hw,flat_coeff hp le_rfl _ _ hj] at h1
  rw [coeff_sub,hw,flat_coeff hp le_rfl _ _ hj] at h2
  rw [abs_le]
  exact ⟨by linarith only [h1],sub_nonneg.mp h2⟩

lemma degree_bound {q M : ℕ} {a : Code} {p : Poly2} (h : Covers a (flat p))
    (hp : Bounded p 10) (hv : residual q M a = true) : p.natDegree ≤ 31 := by
  apply natDegree_le_iff_coeff_eq_zero.mpr
  intro i hi
  ext j
  rw [coeff_zero]
  by_cases hj : j ≤ 10
  · have he := coeff_bound h hp hv i j hj
    simpa [not_lt.mpr (show 32 ≤ i by omega)] using he
  exact coeff_eq_zero_of_natDegree_lt ((hp i).trans_lt (lt_of_not_ge hj))

lemma evaluate_grid {p : Poly2} (hp : Bounded p 10) (hn : p.natDegree ≤ 31)
    (x y : ℝ) : at2 p x y =
    ∑ i ∈ range 32, ∑ j ∈ range 11, (p.coeff i).coeff j * y^j * x^i := by
  rw [at2,eval_eq_sum_range' (show p.natDegree < 32 by omega),eval_finsetSum]
  apply Finset.sum_congr rfl
  intro i _
  rw [eval_mul,eval_pow,eval_C,eval_eq_sum_range' (show (p.coeff i).natDegree < 11
    by have := hp i;omega),Finset.sum_mul]

lemma residual_ok {q M : ℕ} {a : Code} {x y z : ℝ}
    (h : At2 x y 10 a z) (hv : residual q M a = true)
    (hx : |x| ≤ 1) (hy : |y| ≤ 1) :
    |z| ≤ 352*M*(max |x| |y|)^q := by
  obtain ⟨p,hp,hc,rfl⟩ := h
  let t := max |x| |y|
  have ht : 0 ≤ t := (abs_nonneg x).trans (le_max_left _ _)
  have hh : t ≤ 1 := max_le hx hy
  have he (i j : ℕ) (hj : j < 11) : |(p.coeff i).coeff j * y^j * x^i| ≤ (M:ℝ)*t^q := by
    have hm := coeff_bound hc hp hv i j (by omega)
    split at hm
    next hu =>
      rw [abs_mul,abs_mul,abs_pow,abs_pow,mul_assoc]
      apply mul_le_mul hm _ (by positivity) (by positivity)
      apply le_trans _ (pow_le_pow_of_le_one ht hh hu.2)
      rw [pow_add,mul_comm (t^i)]
      exact mul_le_mul (pow_le_pow_left₀ (abs_nonneg _) (le_max_right _ _) _)
        (pow_le_pow_left₀ (abs_nonneg _) (le_max_left _ _) _)
        (pow_nonneg (abs_nonneg _) _) (pow_nonneg ht _)
    next =>
      rw [abs_nonpos_iff] at hm
      rw [hm,zero_mul,zero_mul,abs_zero]
      positivity
  rw [evaluate_grid hp (degree_bound hc hp hv)]
  calc
    _ ≤ ∑ i ∈ range 32, ∑ j ∈ range 11, (M:ℝ)*t^q := by
      refine (Finset.abs_sum_le_sum_abs _ _).trans (Finset.sum_le_sum fun i _ => ?_)
      exact (Finset.abs_sum_le_sum_abs _ _).trans (Finset.sum_le_sum fun j hj =>
        he i j (Finset.mem_range.mp hj))
    _ = _ := by simp only [sum_const,card_range,nsmul_eq_mul,t];push_cast; ring

end Pack
end

-- Full.Squares
section
open Polynomial
namespace Pack

abbrev Row := List (ℕ × ℤ)
abbrev Squares := List Row

def term (d : ℕ) (i : ℕ) (c : ℤ) : Code :=
  if i%11 ≤ d then mul (lit (Ball.int c)) (mon i) else num 0

def row (d : ℕ) : Row → Code
  | [] => num 0
  | (i,c)::l => add (term d i c) (row d l)

def sumsq (d : ℕ) : Squares → Code
  | [] => num 0
  | r::l => add (mul (row d r) (row d r)) (sumsq d l)

lemma mon_two (x y : ℝ) (i : ℕ) :
    At2 x y (i%11) (mon i) (y^(i%11) * x^(i/11)) := by
  let p : Poly2 := C (X^(i%11)) * X^(i/11)
  refine ⟨p,?_,?_,?_⟩
  · intro j
    unfold p
    rw [coeff_C_mul_X_pow]
    split <;> simp
  · unfold p flat
    rw [eval_mul,eval_C,eval_pow,eval_X,← pow_mul,← pow_add,
      Nat.mod_add_div]
    exact mon_ok _
  simp [at2,p]

lemma term_at (d i : ℕ) (c : ℤ) (x y : ℝ) :
    ∃ z, At2 x y d (term d i c) z := by
  rw [term]
  split
  next h => exact ⟨_,(At2.int x y c).times_left ((mon_two x y i).widen h)⟩
  exact ⟨_,At2.zero x y d⟩

lemma row_at (d : ℕ) (r : Row) (x y : ℝ) :
    ∃ z, At2 x y d (row d r) z := by
  induction r with
  | nil => exact ⟨_,At2.zero x y d⟩
  | cons a l ih =>
    obtain ⟨i,c⟩ := a
    obtain ⟨_,h1⟩ := term_at d i c x y
    obtain ⟨_,h2⟩ := ih
    exact ⟨_,h1.plus h2⟩

theorem sumsq_ok (d : ℕ) (r : Squares) (x y : ℝ) :
    ∃ z, 0 ≤ z ∧ At2 x y (d+d) (sumsq d r) z := by
  induction r with
  | nil => exact ⟨0,le_rfl,At2.zero _ _ _⟩
  | cons a l ih =>
    obtain ⟨u,h₁⟩ := row_at d a x y
    obtain ⟨v,hv,h₂⟩ := ih
    exact ⟨_,add_nonneg (mul_self_nonneg u) hv,(h₁.times h₁).plus h₂⟩

def weighted (d : ℕ) (a : Code) (r : Squares) := mul a (sumsq d r)

theorem weighted_ok {x y w : ℝ} {n : ℕ} {a : Code} (h : At2 x y n a w)
    (hw : 0 ≤ w) (d : ℕ) (hd : n+(d+d) ≤ 10) (r : Squares) :
    ∃ z, 0 ≤ z ∧ At2 x y 10 (weighted d a r) z := by
  obtain ⟨v,hv,hv'⟩ := sumsq_ok d r x y
  exact ⟨_,mul_nonneg hw hv,(h.times hv').widen hd⟩

end Pack
end

-- Full.Regions
section
namespace Local
open Pack (Code At2 Squares weighted weighted_ok num mul add sub)

structure Region where
  X : ℕ
  V : ℕ
  H : ℕ
  clip : Bool

def insulin (x v : ℝ) := -x+x^2/2-x^3/6+x^4/24-(256157/100000)*v

structure Point (r : Region) (x v u w : ℝ) : Prop where
  xeq : r.X*u = 1000*x
  veq : r.V*w = 1000*v
  ux : |u| ≤ 1
  vw : |w| ≤ 1
  xlo : -(r.X:ℝ)/1000 ≤ x
  xhi : x ≤ r.H/1000
  cut : r.clip = true → -(7358/10000) ≤ insulin x v ∧ insulin x v ≤ 11134/10000

def F : ℕ := 24000000000000
def Region.Xword (r : Region) := mul (num r.X) (Pack.mon 11)
def Region.Vword (r : Region) := mul (num r.V) Pack.var
def Region.gx (r : Region) :=
  mul (num 24000000) (mul (add r.Xword (num r.X)) (sub (num r.H) r.Xword))
def gv := mul (num F) (sub (num 1) (mul Pack.var Pack.var))
def Region.poly (r : Region) : Code :=
  let x := r.Xword
  let y := mul x x
  let z := mul y x
  let a := sub (mul (num 12000000) y) (mul (num 24000000000) x)
  let b := sub (mul y y) (mul (num 4000) z)
  sub (add a b) (mul (num 61477680000) r.Vword)

def Region.clipL (r : Region) :=
  if r.clip then add r.poly (num (7358*2400000000)) else num 0
def Region.clipH (r : Region) :=
  if r.clip then sub (num (11134*2400000000)) r.poly else num 0

lemma Point.x {r : Region} {x v u w : ℝ} (h : Point r x v u w) :
    At2 u w 0 r.Xword (1000*x) := by
  rw [← h.xeq]
  exact (At2.nat u w r.X).times (At2.x_var u w)

lemma Point.v {r : Region} {x v u w : ℝ} (h : Point r x v u w) :
    At2 u w 1 r.Vword (1000*v) := by
  rw [← h.veq]
  exact (At2.nat u w r.V).times (At2.y_var u w)

lemma Point.gx {r : Region} {x v u w : ℝ} (h : Point r x v u w) :
    ∃ z, 0 ≤ z ∧ At2 u w 0 r.gx z := by
  have hx : 0 ≤ 1000*x+r.X := by linarith only [h.xlo]
  have hh : 0 ≤ r.H-1000*x := by linarith only [h.xhi]
  exact ⟨_,mul_nonneg (Nat.cast_nonneg _) (mul_nonneg hx hh),
    (At2.nat u w 24000000).times ((h.x.plus (At2.nat _ _ _)).times
      ((At2.nat _ _ _).diff h.x))⟩

lemma Point.gv {r : Region} {x v u w : ℝ} (h : Point r x v u w) :
    ∃ z, 0 ≤ z ∧ At2 u w 2 Local.gv z := by
  have hw := h.vw
  have he : w*w ≤ (↑(1:ℕ):ℝ) := by
    rw [Nat.cast_one,← sq,← sq_abs]
    simpa using pow_le_pow_left₀ (abs_nonneg _) hw 2
  have hh := (At2.y_var u w).times (At2.y_var u w)
  exact ⟨_,mul_nonneg (Nat.cast_nonneg _) (sub_nonneg.mpr he),
    (At2.nat u w F).times_left (((At2.nat u w 1).widen (by decide : 0 ≤ 2)).diff hh)⟩

lemma Point.y {r : Region} {x v u w : ℝ} (h : Point r x v u w) :
    At2 u w 1 r.poly (F * insulin x v) := by
  have yy := h.x.times h.x
  have zz := yy.times h.x
  have ha := ((At2.nat u w 12000000).times yy).diff ((At2.nat u w 24000000000).times h.x)
  have hb := (yy.times yy).diff ((At2.nat u w 4000).times zz)
  have hc := (At2.nat u w 61477680000).times h.v
  have hv := ((ha.plus hb).widen (by decide : 0 ≤ 1)).diff hc
  unfold Region.poly
  convert hv using 1
  norm_num [F,insulin]
  ring

lemma Point.clipL {r : Region} {x v u w : ℝ} (h : Point r x v u w) :
    ∃ z, 0 ≤ z ∧ At2 u w 1 r.clipL z := by
  unfold Region.clipL
  split
  next hc =>
    refine ⟨_,?_,h.y.plus ((At2.nat _ _ _).widen (by decide : 0 ≤ 1))⟩
    norm_num [F]
    linarith only [(h.cut hc).1]
  exact ⟨_,le_rfl,At2.zero _ _ _⟩

lemma Point.clipH {r : Region} {x v u w : ℝ} (h : Point r x v u w) :
    ∃ z, 0 ≤ z ∧ At2 u w 1 r.clipH z := by
  unfold Region.clipH
  split
  next hc =>
    refine ⟨_,?_,((At2.nat _ _ _).widen (by decide : 0 ≤ 1)).diff h.y⟩
    norm_num [F]
    linarith only [(h.cut hc).2]
  exact ⟨_,le_rfl,At2.zero _ _ _⟩

structure Cert where
  base : Squares
  glucose : Squares
  velocity : Squares
  lower : Squares
  upper : Squares

def Cert.total (c : Cert) (r : Region) : Code :=
  add (add (add (add (weighted 5 (num F) c.base)
    (weighted 5 r.gx c.glucose)) (weighted 4 gv c.velocity))
    (weighted 4 r.clipL c.lower)) (weighted 4 r.clipH c.upper)

lemma Cert.nonneg (c : Cert) {r : Region} {x v u w : ℝ} (h : Point r x v u w) :
    ∃ z, 0 ≤ z ∧ At2 u w 10 (c.total r) z := by
  obtain ⟨_,hn1,h1⟩ := h.gx
  obtain ⟨_,hn2,h2⟩ := h.gv
  obtain ⟨_,hn3,h3⟩ := h.clipL
  obtain ⟨_,hn4,h4⟩ := h.clipH
  obtain ⟨_,b0,g0⟩ := weighted_ok (At2.nat u w F) (Nat.cast_nonneg _) 5 (by decide) c.base
  obtain ⟨_,b1,g1⟩ := weighted_ok h1 hn1 5 (by decide) c.glucose
  obtain ⟨_,b2,g2⟩ := weighted_ok h2 hn2 4 (by decide) c.velocity
  obtain ⟨_,b3,g3⟩ := weighted_ok h3 hn3 4 (by decide) c.lower
  obtain ⟨_,b4,g4⟩ := weighted_ok h4 hn4 4 (by decide) c.upper
  exact ⟨_,add_nonneg (add_nonneg (add_nonneg (add_nonneg b0 b1) b2) b3) b4,
    (((g0.plus g1).plus g2).plus g3).plus g4⟩

end Local
end

-- Full.Margin
section
namespace Local
open Pack (Code At2 mul sub add num)

def denom : ℕ := 10000000000
def units : ℕ := F * (10^16)^2

def gap (r : Region) (a m : Code) (s δ : ℕ) (c : Cert) : Code :=
  sub (sub (mul (num (units*denom)) a) (mul (num (s*denom)) (c.total r)))
    (mul (num (δ*units*s)) m)

def sufficient (r : Region) (a m : Code) (q s δ ε : ℕ) (c : Cert) : Bool :=
  decide (352*ε < δ) &&
  Pack.residual q (ε*units*s) (gap r a m s δ c)

lemma gap_positive {x z y s u d a b : ℝ} (hs : 0 < s) (hu : 0 < u) (hd : 0 < d)
    (hz : 0 ≤ z) (hy : 0 < y) (hab : 352*b < a)
    (hr : |u*d*(s*x)-s*d*z-a*u*s*y| ≤ 352*(b*u*s)*y) : 0 < x := by
  have hl := (abs_le.mp hr).1
  have hm := mul_lt_mul_of_pos_right hab (show 0 < u*s*y by positivity)
  have ht : 0 < u*d*(s*x) := by linarith only [hl,hm,show 0 ≤ s*d*z by positivity]
  exact pos_of_mul_pos_right (pos_of_mul_pos_right ht (mul_pos hu hd).le) hs.le

lemma strict {r : Region} {x v u w y g : ℝ} (h : Point r x v u w)
    {a m : Code} {q s δ ε : ℕ} {c : Cert}
    (hs : 0 < s) (ha : At2 u w 10 a (s*g)) (hm : At2 u w 10 m y)
    (hy : 0 < y) (he : max |u| |w| ^ q ≤ y) (hv : sufficient r a m q s δ ε c = true) :
    0 < g := by
  simp only [sufficient,Bool.and_eq_true,decide_eq_true_eq] at hv
  obtain ⟨z,hz,hc⟩ := c.nonneg h
  have h₁ := (At2.nat u w (units*denom)).times_left ha
  have h₂ := (At2.nat u w (s*denom)).times_left hc
  have h₃ := (At2.nat u w (δ*units*s)).times_left hm
  have hr := Pack.residual_ok ((h₁.diff h₂).diff h₃) hv.2 h.ux h.vw
  have hu : 0 < (units:ℝ) := Nat.cast_pos.mpr (by decide)
  have hd : 0 < (denom:ℝ) := Nat.cast_pos.mpr (by decide)
  simp only [Nat.cast_mul] at hr
  exact gap_positive (a := δ) (b := ε) (Nat.cast_pos.mpr hs) hu hd hz hy
    (by exact_mod_cast hv.1) (hr.trans (mul_le_mul_of_nonneg_left he (by positivity)))

def fourth : Code :=
  let z := add (mul (Pack.mon 11) (Pack.mon 11)) (mul Pack.var Pack.var)
  mul z z

lemma fourth_ok (u w : ℝ) : At2 u w 10 fourth ((u*u+w*w)*(u*u+w*w)) := by
  have hu := At2.x_var u w
  have hw := At2.y_var u w
  have ht := ((hu.times hu).widen (by decide : 0+0 ≤ 1+1)).plus (hw.times hw)
  exact (ht.times ht).widen (by decide)

lemma fourth_large (u w : ℝ) :
    (max |u| |w|)^4 ≤ (u*u+w*w)*(u*u+w*w) := by
  have hh : (max |u| |w|)^2 ≤ u*u+w*w := by
    rcases le_total |u| |w| with h|h
    · rw [max_eq_right h,sq_abs,sq];exact le_add_of_nonneg_left (mul_self_nonneg _)
    rw [max_eq_left h,sq_abs,sq];exact le_add_of_nonneg_right (mul_self_nonneg _)
  rw [show (4:ℕ) = 2*2 by decide,pow_mul,← sq]
  exact pow_le_pow_left₀ (sq_nonneg _) hh _

lemma fourth_pos {r : Region} {x v u w : ℝ} (h : Point r x v u w) (hn : x ≠ 0 ∨ v ≠ 0) :
    0 < (u*u+w*w)*(u*u+w*w) := by
  apply lt_of_lt_of_le _ (fourth_large u w)
  apply pow_pos
  rcases hn with hn|hn
  · exact lt_of_lt_of_le (abs_pos.mpr (show u ≠ 0 from fun hu =>
      hn (by have he := h.xeq;rw [hu,mul_zero] at he;linarith))) (le_max_left _ _)
  exact lt_of_lt_of_le (abs_pos.mpr (show w ≠ 0 from fun hw =>
    hn (by have he := h.veq;rw [hw,mul_zero] at he;linarith))) (le_max_right _ _)

end Local
end

-- Full.Quad
section
namespace Local
open Pack (Code At2 mul num)
open Freq Spectral

abbrev Vec := Fin 17 → ℝ
abbrev Words := Fin 17 → Code

def VectorBound (u w : ℝ) (d k : ℕ) (a : Words) (f : Vec) :=
  ∀ i, At2 u w d (a i) (k * f i)

def word (a : Words) := share (fun i => a (Fin.ofNat 17 i))

lemma at_word (a : Words) (i : Fin 17) : word a i.val = a i := by
  rw [word,share_eq]
  simp

def dotQ (r : Raw) (a b : Words) : Code :=
  Pack.total (fun i => mul (word a i) (Pack.total (fun j =>
    mul (Pack.lit (r.body i j)) (word b j)) 17)) 17

lemma dotQ_sound {r : Raw} {p : Loop} {Q : Touch.Coeff}
    (h : r.input.Valid scale p Q) {u w : ℝ} {d e k l : ℕ} {a b : Words} {f g : Vec}
    (ha : VectorBound u w d k a f) (hb : VectorBound u w e l b g) :
    At2 u w (d+e) (dotQ r a b) (((scale*k*l:ℕ):ℝ)*bilinear Q f g) := by
  unfold dotQ bilinear
  rw [Finset.mul_sum]
  refine At2.total fun i => ?_
  rw [at_word,Finset.mul_sum]
  have hh : (∑ j, (↑(scale*k*l:ℕ):ℝ) * (Q i j * (f i * g j))) =
      k * f i * ∑ j, (scale * Q i j) * (l * g j) := by
    rw [Finset.mul_sum]
    refine Finset.sum_congr rfl fun j _ => ?_
    push_cast
    ring
  rw [hh]
  refine (ha i).times (At2.total fun j => ?_)
  rw [at_word]
  exact (At2.const (h.hq i j)).times_left (hb j)

def partV (x v : ℝ) : Vec :=
  ![0,0,0,0,0,0,x,v,0,0,0,0,0,0,x^2,0,v^2]
def vecV (x v : ℝ) : Vec :=
  ![0,0,1,0,0,0,x,v,0,0,0,0,0,0,x^2,0,v^2]

def vUnit : ℕ := 1000000
def Region.vectors (r : Region) (e : Bool) : Words :=
  let z := num 0
  let x := r.Xword
  let y := r.Vword
  ![z,z,if e then num vUnit else z,z,z,z,mul x (num 1000),mul y (num 1000),
    z,z,z,z,z,z,mul x x,z,mul y y]

lemma vec_zero (u w : ℝ) (d k : ℕ) : At2 u w d (num 0) ((k:ℝ)*0) := by
  rw [mul_zero]
  exact At2.zero _ _ _

lemma Point.vectors {r : Region} {x v u w : ℝ} (h : Point r x v u w) (e : Bool) :
    VectorBound u w 2 vUnit (r.vectors e) (if e then vecV x v else partV x v) := by
  have hz := vec_zero u w 2 vUnit
  have hu : At2 u w 2 (num vUnit) (vUnit*(1:ℝ)) := by
    rw [mul_one]
    exact (At2.nat u w _).widen (by decide)
  have h₁ : At2 u w 2 (mul r.Xword (num 1000)) (vUnit*x) := by
    convert (h.x.times (At2.nat u w 1000)).widen (show 0+0 ≤ 2 by decide) using 1
    norm_num [vUnit];ring
  have h₂ : At2 u w 2 (mul r.Vword (num 1000)) (vUnit*v) := by
    convert (h.v.times (At2.nat u w 1000)).widen (show 1+0 ≤ 2 by decide) using 1
    norm_num [vUnit];ring
  have h₃ : At2 u w 2 (mul r.Xword r.Xword) (vUnit*x^2) := by
    convert (h.x.times h.x).widen (show 0+0 ≤ 2 by decide) using 1
    norm_num [vUnit];ring
  have h₄ : At2 u w 2 (mul r.Vword r.Vword) (vUnit*v^2) := by
    convert h.v.times h.v using 1
    norm_num [vUnit];ring
  intro i
  cases e <;> fin_cases i
  · exact hz
  · exact hz
  · exact hz
  · exact hz
  · exact hz
  · exact hz
  · exact h₁
  · exact h₂
  · exact hz
  · exact hz
  · exact hz
  · exact hz
  · exact hz
  · exact hz
  · exact h₃
  · exact hz
  · exact h₄
  · exact hz
  · exact hz
  · exact hu
  · exact hz
  · exact hz
  · exact hz
  · exact h₁
  · exact h₂
  · exact hz
  · exact hz
  · exact hz
  · exact hz
  · exact hz
  · exact hz
  · exact h₃
  · exact hz
  · exact h₄

lemma Point.base {r : Region} {x v u w : ℝ} (h : Point r x v u w) :
    VectorBound u w 2 vUnit (r.vectors true) (vecV x v) := h.vectors true
lemma Point.linear {r : Region} {x v u w : ℝ} (h : Point r x v u w) :
    VectorBound u w 2 vUnit (r.vectors false) (partV x v) := h.vectors false

def cScale : ℕ := scale*vUnit*vUnit
def cWord (a : Raw) (r : Region) : Code := Pack.neg (dotQ a (r.vectors true) (r.vectors true))

def cCheck (a : Raw) (r : Region) (δ : ℕ) (c : Cert) :=
  sufficient r (cWord a r) (num 1) 0 cScale δ 1 c

theorem c_negative {a : Raw} {p : Loop} {Q : Touch.Coeff}
    (ha : a.input.Valid scale p Q) {r : Region} {x v u w : ℝ} (h : Point r x v u w)
    {δ : ℕ} {c : Cert} (hv : cCheck a r δ c = true) :
    bilinear Q (vecV x v) (vecV x v) < 0 := by
  have he := ((dotQ_sound ha h.base h.base).minus).widen (by decide : 2+2 ≤ 10)
  rw [← mul_neg] at he
  have hm : At2 u w 10 (num 1) 1 := by
    simpa using (At2.nat u w 1).widen (by decide : 0 ≤ 10)
  exact neg_pos.mp (strict h (by decide : 0 < cScale) he hm one_pos (by rw [pow_zero]) hv)

end Local
end

-- Full.Approx
section
namespace Local
open Pack (Code At2 num mul add)

structure Polys where
  den : List ℤ
  f : List ℤ
  g : List ℤ
  df : List ℤ
  dg : List ℤ
  err : ℕ

structure Values where
  k : ℝ
  f : ℝ
  g : ℝ
  df : ℝ
  dg : ℝ

def M : ℕ := 10^18
def uUnit : ℕ := M * 1000^3

def value (l : List ℤ) (u : ℝ) := Pack.eval (l.map Int.cast) u
def weight (b : Polys) (u : ℝ) := value b.den u / M

structure Approx (b : Polys) (u : ℝ) (z : Values) : Prop where
  eq : z.k = weight b u
  f : |M*z.f - value b.f u| ≤ b.err
  g : |M*z.g - value b.g u| ≤ b.err
  df : |M*z.df - value b.df u| ≤ b.err
  dg : |M*z.dg - value b.dg u| ≤ b.err

def poly : List ℤ → Code
  | [] => num 0
  | a::l => add (Pack.lit (Pack.Ball.int a)) (mul (Pack.mon 11) (poly l))
def withErr (l : List ℤ) (ε : ℕ) := add (poly l) (Pack.lit (Pack.near 0 ε))

lemma poly_ok (x y : ℝ) (l : List ℤ) : At2 x y 0 (poly l) (value l x) := by
  induction l with
  | nil =>
    rw [value,List.map_nil,Pack.eval,poly]
    exact At2.zero _ _ _
  | cons c l ih =>
    rw [value,List.map_cons,Pack.eval,poly]
    exact (At2.int x y c).plus ((At2.x_var x y).times ih)

lemma err_ok {x z : ℝ} {l : List ℤ} {ε : ℕ} (h : |M*z-value l x| ≤ ε) (y : ℝ) :
    At2 x y 0 (withErr l ε) (M*z) := by
  have he : (Pack.near 0 ε).Holds (M*z-value l x) := by
    rwa [Pack.near_iff,Int.cast_zero,sub_zero]
  have hv := (poly_ok x y l).plus (At2.const he)
  rwa [add_sub_cancel] at hv

lemma Approx.den {b : Polys} {u : ℝ} {z : Values} (h : Approx b u z) (w : ℝ) :
    At2 u w 0 (poly b.den) (M*z.k) := by
  rw [h.eq,weight,mul_div_cancel₀ _ (show (M:ℝ) ≠ 0 by norm_num [M])]
  exact poly_ok _ _ _

def L (z : Values) (x v : ℝ) : Vec :=
  ![z.k*x,z.k*v,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0]
def R (z : Values) (x v : ℝ) : Vec :=
  ![0,0,0,z.k*x^2,z.k*x*v,z.k*v^2,0,0,0,0,0,0,0,0,0,0,0]
def N (z : Values) (x v : ℝ) : Vec :=
  ![0,0,0,0,0,0,0,0,x^3*z.f,x^3*z.g,x^2*v*z.df,x^2*v*z.dg,z.k*x^3,z.k*x^2*v,
    z.k*(2*x*v^2-x^3),z.k*v^3,-z.k*x*v^2]

def lw (b : Polys) (r : Region) : Words :=
  let k := mul (poly b.den) (num 1000000)
  let z := num 0
  ![mul k r.Xword,mul k r.Vword,z,z,z,z,z,z,z,z,z,z,z,z,z,z,z]

def rw2 (b : Polys) (r : Region) : Words :=
  let k := mul (poly b.den) (num 1000)
  let z := num 0
  let x := r.Xword
  let v := r.Vword
  ![z,z,z,mul k (mul x x),mul k (mul x v),mul k (mul v v),z,z,z,z,z,z,z,z,z,z,z]

def nw (b : Polys) (r : Region) : Words :=
  let k := poly b.den
  let z := num 0
  let x := r.Xword
  let v := r.Vword
  let a := mul (mul x x) x
  let c := mul (mul x x) v
  let e := mul x (mul v v)
  ![z,z,z,z,z,z,z,z,mul a (withErr b.f b.err),mul a (withErr b.g b.err),
    mul c (withErr b.df b.err),mul c (withErr b.dg b.err),mul k a,mul k c,
    mul k (Pack.sub (mul (num 2) e) a),mul k (mul v (mul v v)),mul (Pack.neg k) e]

def uw (b : Polys) (r : Region) : Words := fun i => add (rw2 b r i) (nw b r i)

end Local
end

-- Full.ExpWords
section
namespace Fixed
def power (a : Fixed) : ℕ → Fixed
  | 0 => ct 1
  | i+1 => (power a i).times a

lemma Holds.power {a : Fixed} {x : ℝ} (h : a.Holds x) (n : ℕ) :
    (a.power n).Holds (x^n) := by
  induction n with
  | zero => simpa [Fixed.power] using ct_ok 1
  | succ n ih => rw [Fixed.power,pow_succ]; exact ih.times h

end Fixed

namespace Jet
open Pack (At Code Ray num mul)

def coefWord (l a : Fixed) (j i : ℕ) :=
  ((Trig.term l (j+i)).times (a.power i)).ball

def table (l a : Fixed) (j : ℕ) : Pack.Book :=
  (List.range 36).map (coefWord l a j) ++ [Pack.near 0 (6*10^33)]

lemma link {l a : ℝ} {L A : Fixed} (hl : L.Holds l) (ha : A.Holds a) (j : ℕ)
    (ks : List ℕ) :
    Pack.Link Fixed.den (ks.map (coefWord L A j)) (ks.map (coeff l a j)) := by
  induction ks with
  | nil => exact .nil
  | cons i ks ih => exact .cons (((Trig.term_ok hl (j+i)).times (ha.power i)).ball) ih

lemma err {r : ℝ} (h : |r| ≤ 1/(10:ℝ)^19) :
    (Pack.near 0 (6*10^33)).Holds (Fixed.den*r) := by
  rw [Pack.near_iff,Int.cast_zero,sub_zero,abs_mul,abs_of_pos Fixed.den_pos]
  exact (mul_le_mul_of_nonneg_left h Fixed.den_pos.le).trans (by norm_num [Fixed.den])

structure Cell where
  neg : Bool
  ray : Ray

def Cell.a (s : Cell) := if s.neg then Pack.neg s.ray.a else s.ray.a
def Cell.b (s : Cell) := mul (num 100) s.ray.b

def Covers (s : Cell) (u : ℝ) :=
  s.ray.has (if s.neg then -(100*u) else 100*u)

lemma maps {s : Cell} {u : ℝ} (h : Covers s u) :
    ∃ t z, 0 ≤ t ∧ 0 < z ∧ At t s.a (u*z) ∧ At t s.b z := by
  obtain ⟨t,d,ht,hd,ha,hb⟩ := Ray.maps h
  have h₁ : At t (num 100) 100 := by simpa using At.nat t 100
  refine ⟨t,100*d,ht,by positivity,?_,h₁.times hb⟩
  unfold Cell.a
  by_cases hn : s.neg = true
  · rw [if_pos hn] at ha ⊢
    have h₂ := ha.minus
    rwa [show -(-(100*u)*d)=u*(100*d) by ring] at h₂
  rw [if_neg hn] at ha ⊢
  rwa [show 100*u*d=u*(100*d) by ring] at ha

def wave (s : Cell) (l a : Fixed) (j : ℕ) := Pack.hom s.a s.b (table l a j)
def one (s : Cell) := mul Freq.unit (Pack.power s.b 37)
def measure (z : ℝ) := Fixed.den*z^37

lemma once {s : Cell} {t z : ℝ} (hb : At t s.b z) :
    At t (one s) (measure z) :=
  (Freq.unit_ok t).times (hb.pow 37)

lemma wave_ok {s : Cell} {t z u : ℝ} (hx : At t s.a (u*z)) (hy : At t s.b z)
    {l a : ℝ} {L A : Fixed} (h₀ : L.Holds l) (h₁ : A.Holds a)
    (hl : |l| ≤ 7) (ha : 0 < a) (ha' : a ≤ 55/100) (hu : |u| ≤ 1)
    (j : ℕ) (hj : j ≤ 3) :
    At t (wave s L A j) (measure z * E l (a*u) j) := by
  obtain ⟨r,hr,he⟩ := analytic hl ha ha' hu hj
  have hcast : Pack.Link Fixed.den (table L A j) (((List.range 36).map (coeff l a j))++[r]) :=
    List.rel_append (link h₀ h₁ j (List.range 36)) (.cons (err hr) .nil)
  have hh := (Pack.hom_ok hcast hx hy).1
  rw [← he,show (table L A j).length = 37 by simp [table]] at hh
  exact hh

def evalInt (s : Cell) (l : List ℤ) := Pack.hom s.a s.b (l.map Pack.Ball.int)

lemma int_link (l : List ℤ) : Pack.Link 1 (l.map Pack.Ball.int) (l.map Int.cast) := by
  induction l with
  | nil => exact .nil
  | cons n l ih => exact .cons (by simpa using Pack.Ball.int_holds n) ih

lemma evalInt_ok {s : Cell} {t z u : ℝ} (hx : At t s.a (u*z)) (hy : At t s.b z)
    (l : List ℤ) :
    At t (evalInt s l) (z^l.length*Local.value l u) := by
  have hh := (Pack.hom_ok (int_link l) hx hy).1
  rw [List.length_map,one_mul] at hh
  exact hh

end Jet
end

-- Full.Vectors
section
namespace Local
open Pack (At2)

set_option maxHeartbeats 2400000
set_option maxRecDepth 4096

lemma unitCast : (uUnit:ℝ) = (M:ℝ)*1000^3 := by
  exact (Nat.cast_mul M (1000^3)).trans (congrArg ((M:ℝ)*·) (by norm_num))

lemma change_value {x y u v : ℝ} {a : Pack.Code} {n : ℕ}
    (h : At2 x y n a u) (he : u = v) : At2 x y n a v := he ▸ h

lemma Approx.lw {b : Polys} {z : Values} {r : Region} {x v u w : ℝ}
    (h : Approx b u z) (p : Point r x v u w) :
    VectorBound u w 1 uUnit (lw b r) (L z x v) := by
  have k := (h.den w).times (At2.nat u w 1000000)
  intro i
  fin_cases i
  · refine change_value ((k.times p.x).widen (show 0 ≤ 1 by decide)) ?_
    simp only [unitCast]
    simp [L]
    ring
  · refine change_value ((k.times p.v).widen (show 1 ≤ 1 by decide)) ?_
    simp only [unitCast]
    simp [L]
    ring
  · exact vec_zero u w 1 uUnit
  · exact vec_zero u w 1 uUnit
  · exact vec_zero u w 1 uUnit
  · exact vec_zero u w 1 uUnit
  · exact vec_zero u w 1 uUnit
  · exact vec_zero u w 1 uUnit
  · exact vec_zero u w 1 uUnit
  · exact vec_zero u w 1 uUnit
  · exact vec_zero u w 1 uUnit
  · exact vec_zero u w 1 uUnit
  · exact vec_zero u w 1 uUnit
  · exact vec_zero u w 1 uUnit
  · exact vec_zero u w 1 uUnit
  · exact vec_zero u w 1 uUnit
  · exact vec_zero u w 1 uUnit

lemma Approx.rw2 {b : Polys} {z : Values} {r : Region} {x v u w : ℝ}
    (h : Approx b u z) (p : Point r x v u w) :
    VectorBound u w 3 uUnit (rw2 b r) (R z x v) := by
  have k := (h.den w).times (At2.nat u w 1000)
  intro i
  fin_cases i
  · exact vec_zero u w 3 uUnit
  · exact vec_zero u w 3 uUnit
  · exact vec_zero u w 3 uUnit
  · refine change_value ((k.times (p.x.times p.x)).widen (show 0 ≤ 3 by decide)) ?_
    simp only [unitCast]
    simp [R]
    ring
  · refine change_value ((k.times (p.x.times p.v)).widen (show 1 ≤ 3 by decide)) ?_
    simp only [unitCast]
    simp [R]
    ring
  · refine change_value ((k.times (p.v.times p.v)).widen (show 2 ≤ 3 by decide)) ?_
    simp only [unitCast]
    simp [R]
    ring
  · exact vec_zero u w 3 uUnit
  · exact vec_zero u w 3 uUnit
  · exact vec_zero u w 3 uUnit
  · exact vec_zero u w 3 uUnit
  · exact vec_zero u w 3 uUnit
  · exact vec_zero u w 3 uUnit
  · exact vec_zero u w 3 uUnit
  · exact vec_zero u w 3 uUnit
  · exact vec_zero u w 3 uUnit
  · exact vec_zero u w 3 uUnit
  · exact vec_zero u w 3 uUnit

lemma Approx.nw {b : Polys} {z : Values} {r : Region} {x v u w : ℝ}
    (h : Approx b u z) (p : Point r x v u w) :
    VectorBound u w 3 uUnit (nw b r) (N z x v) := by
  have k := h.den w
  have a := (p.x.times p.x).times p.x
  have c := (p.x.times p.x).times p.v
  have e := p.x.times (p.v.times p.v)
  have two : At2 u w 0 (Pack.num 2) 2 := by simpa using At2.nat u w 2
  intro i
  fin_cases i
  · exact vec_zero u w 3 uUnit
  · exact vec_zero u w 3 uUnit
  · exact vec_zero u w 3 uUnit
  · exact vec_zero u w 3 uUnit
  · exact vec_zero u w 3 uUnit
  · exact vec_zero u w 3 uUnit
  · exact vec_zero u w 3 uUnit
  · exact vec_zero u w 3 uUnit
  · refine change_value ((a.times (err_ok h.f w)).widen (show 0 ≤ 3 by decide)) ?_
    simp only [unitCast]
    simp [N]
    ring
  · refine change_value ((a.times (err_ok h.g w)).widen (show 0 ≤ 3 by decide)) ?_
    simp only [unitCast]
    simp [N]
    ring
  · refine change_value ((c.times (err_ok h.df w)).widen (show 1 ≤ 3 by decide)) ?_
    simp only [unitCast]
    simp [N]
    ring
  · refine change_value ((c.times (err_ok h.dg w)).widen (show 1 ≤ 3 by decide)) ?_
    simp only [unitCast]
    simp [N]
    ring
  · refine change_value ((k.times a).widen (show 0 ≤ 3 by decide)) ?_
    simp only [unitCast]
    simp [N]
    ring
  · refine change_value ((k.times c).widen (show 1 ≤ 3 by decide)) ?_
    simp only [unitCast]
    simp [N]
    ring
  · refine change_value ((k.times ((two.times e).diff (a.widen (by decide : 0 ≤ 2)))).widen (show 2 ≤ 3 by decide)) ?_
    simp only [unitCast]
    simp [N]
    ring
  · refine change_value ((k.times (p.v.times (p.v.times p.v))).widen (show 3 ≤ 3 by decide)) ?_
    simp only [unitCast]
    simp [N]
    ring
  · refine change_value ((k.minus.times e).widen (show 2 ≤ 3 by decide)) ?_
    simp only [unitCast]
    simp [N]
    ring

lemma Approx.uw {b : Polys} {z : Values} {r : Region} {x v u w : ℝ}
    (h : Approx b u z) (p : Point r x v u w) :
    VectorBound u w 3 uUnit (Local.uw b r) (R z x v + N z x v) := by
  intro i
  rw [Pi.add_apply,mul_add]
  exact (h.rw2 p i).plus (h.nw p i)

end Local
end

-- Full.DPositive
section
namespace Local
open Pack (At2 Code add num mul sub)
open Spectral Freq

def aScale := scale*uUnit*uUnit
def bScale := scale*uUnit*vUnit
def dScale := aScale*cScale

def aWord (k : Raw) (r : Region) (b : Polys) : Code :=
  add (dotQ k (uw b r) (uw b r)) (mul (num 2) (dotQ k (lw b r) (nw b r)))

def bWord (k : Raw) (r : Region) (b : Polys) : Code :=
  add (dotQ k (uw b r) (r.vectors true)) (dotQ k (lw b r) (r.vectors false))

def dWord (k : Raw) (r : Region) (b : Polys) : Code :=
  sub (mul (aWord k r b) (dotQ k (r.vectors true) (r.vectors true)))
    (mul (bWord k r b) (bWord k r b))

def dCheck (a : Raw) (r : Region) (b : Polys) (δ ε : ℕ) (c : Cert) :=
  sufficient r (dWord a r b) fourth 4 dScale δ ε c

def A (Q : Touch.Coeff) (z : Values) (x v : ℝ) :=
  bilinear Q (R z x v+N z x v) (R z x v+N z x v) + 2*bilinear Q (L z x v) (N z x v)
def B (Q : Touch.Coeff) (z : Values) (x v : ℝ) :=
  bilinear Q (R z x v+N z x v) (vecV x v) + bilinear Q (L z x v) (partV x v)
def D (Q : Touch.Coeff) (z : Values) (x v : ℝ) :=
  A Q z x v * bilinear Q (vecV x v) (vecV x v) - (B Q z x v)^2

lemma A_ok {k : Raw} {p : Loop} {Q : Touch.Coeff} (hk : k.input.Valid scale p Q)
    {r : Region} {x v u w : ℝ} (h : Point r x v u w)
    {b : Polys} {z : Values} (ha : Approx b u z) :
    At2 u w 6 (aWord k r b) (aScale * A Q z x v) := by
  have h1 := dotQ_sound hk (ha.uw h) (ha.uw h)
  have h2 := (dotQ_sound hk (ha.lw h) (ha.nw h)).widen (by decide : 1+3 ≤ 6)
  have ht : At2 u w 0 (num 2) 2 := by simpa using At2.nat u w 2
  rw [A,mul_add,mul_left_comm (aScale:ℝ) 2]
  exact h1.plus (ht.times_left h2)

lemma B_ok {k : Raw} {p : Loop} {Q : Touch.Coeff} (hk : k.input.Valid scale p Q)
    {r : Region} {x v u w : ℝ} (h : Point r x v u w)
    {b : Polys} {z : Values} (ha : Approx b u z) :
    At2 u w 5 (bWord k r b) (bScale * B Q z x v) := by
  have h1 := dotQ_sound hk (ha.uw h) h.base
  have h2 := (dotQ_sound hk (ha.lw h) h.linear).widen (by decide : 1+2 ≤ 5)
  rw [B,mul_add]
  exact h1.plus h2

lemma unit_id (a b c : ℝ) :
    (aScale:ℝ)*a*(cScale*c) - bScale*b*(bScale*b) = dScale*(a*c-b^2) := by
  have hm : (dScale:ℝ) = aScale*cScale := Nat.cast_mul _ _
  have hn : (dScale:ℝ) = bScale*bScale := by
    rw [← Nat.cast_mul]; congr 1
  rw [mul_sub,hm,show (aScale:ℝ)*cScale*(b^2) = bScale*bScale*(b^2)
    from congrArg (· * b^2) (hm.symm.trans hn)]
  ring

theorem d_positive {k : Raw} {p : Loop} {Q : Touch.Coeff} (hk : k.input.Valid scale p Q)
    {r : Region} {x v u w : ℝ} (h : Point r x v u w) (hn : x ≠ 0 ∨ v ≠ 0)
    {b : Polys} {z : Values} (ha : Approx b u z)
    {δ ε : ℕ} {c : Cert} (hv : dCheck k r b δ ε c = true) :
    0 < D Q z x v := by
  have h1 := A_ok hk h ha
  have h2 := B_ok hk h ha
  have h3 := h1.times (dotQ_sound hk h.base h.base)
  have he := h3.diff (h2.times h2)
  refine strict h (by decide : 0 < dScale) ?_ (fourth_ok u w)
    (fourth_pos h hn) (fourth_large u w) hv
  exact change_value he (unit_id _ _ _)

end Local
end

-- Full.Cancel
section
namespace Local
open Spectral

structure Structural (Q : Touch.Coeff) : Prop where
  h00 : Q 0 0 = 0
  h01 : Q 0 1 = 0
  h02 : Q 0 2 = 0
  h03 : Q 0 3 = 0
  h04 : Q 0 4 = -Q 1 3
  h05 : Q 0 5 = -Q 1 4
  h10 : Q 1 0 = 0
  h11 : Q 1 1 = 0
  h12 : Q 1 2 = 0
  h15 : Q 1 5 = 0
  symm : ∀ i j, Q i j = Q j i

lemma structural (p : Loop) (r : Touch.Coeff) : Structural (Touch.witness p r) :=
  ⟨rfl,rfl,rfl,rfl,rfl,rfl,rfl,rfl,rfl,rfl,Touch.symmetric _ _⟩

lemma first_pair (Q : Touch.Coeff) (z : Values) (x v : ℝ) (y : Vec) :
    bilinear Q (L z x v) y =
      z.k*x * ∑ j, Q 0 j * y j + z.k*v * ∑ j, Q 1 j * y j := by
  have he (i : Fin 17) : (∑ j, Q i j * (L z x v i * y j)) =
      L z x v i * ∑ j, Q i j * y j := by
    rw [Finset.mul_sum]
    refine Finset.sum_congr rfl fun j _ => ?_
    ring
  simp only [bilinear,he]
  let f := fun i : Fin 17 => ∑ j, Q i j * y j
  change (∑ i : Fin 17, L z x v i * f i) = z.k*x*f 0 + z.k*v*f 1
  have hg (a : Vec) : (∑ i : Fin 17, L z x v i * a i) = z.k*x*a 0+z.k*v*a 1 := by
    simp [L,Fin.sum_univ_succ]
  exact hg f

lemma Structural.cancel {Q : Touch.Coeff} (h : Structural Q) (z : Values) (x v : ℝ) :
    bilinear Q (L z x v) (L z x v) = 0 ∧
    bilinear Q (L z x v) (R z x v) = 0 ∧
    bilinear Q (L z x v) (vecV x v) = bilinear Q (L z x v) (partV x v) := by
  simp only [first_pair]
  simp [L,R,vecV,partV,Fin.sum_univ_succ,h.h00,h.h01,h.h02,h.h03,
    h.h04,h.h05,h.h10,h.h11,h.h12,h.h15]
  ring

lemma bil_add (Q : Touch.Coeff) (u v w : Vec) :
    bilinear Q (u+v) w = bilinear Q u w + bilinear Q v w := by
  simp only [bilinear,Pi.add_apply,add_mul,mul_add,Finset.sum_add_distrib]

lemma bil_scale (Q : Touch.Coeff) (u v : Vec) (a b : ℝ) :
    bilinear Q (fun i => a*u i) (fun i => b*v i) = (a*b)*bilinear Q u v := by
  simp only [bilinear,Finset.mul_sum]
  refine Finset.sum_congr rfl fun i _ => Finset.sum_congr rfl fun j _ => ?_
  ring

def sumVec (z : Values) (x v : ℝ) := L z x v + (R z x v + N z x v)

lemma Structural.reduce {Q : Touch.Coeff} (h : Structural Q) (z : Values) (x v : ℝ) :
    D Q z x v = bilinear Q (sumVec z x v) (sumVec z x v) * bilinear Q (vecV x v) (vecV x v)
      - (bilinear Q (sumVec z x v) (vecV x v))^2 := by
  obtain ⟨hl,hr,hv⟩ := h.cancel z x v
  let l := L z x v
  let r := R z x v
  let n := N z x v
  have ha : bilinear Q l (r+n) = bilinear Q l n := by
    rw [bilinear_swap Q h.symm l,bil_add,bilinear_swap Q h.symm r l,hr,
      zero_add,bilinear_swap Q h.symm n l]
  have h1 : bilinear Q (sumVec z x v) (sumVec z x v) = A Q z x v := by
    change bilinear Q (l+(r+n)) (l+(r+n)) =
      bilinear Q (r+n) (r+n) + 2*bilinear Q l n
    rw [bil_add,bilinear_swap Q h.symm l,bil_add,
      bilinear_swap Q h.symm (r+n) l,bilinear_swap Q h.symm (r+n) (l+(r+n)),bil_add,
      hl,ha]
    ring
  rw [h1,D,sumVec,bil_add,hv,B,add_comm (bilinear Q (L z x v) (partV x v))]

end Local
end

-- Full.Actual
section
namespace Local
open Spectral Freq

structure Represents (p : Loop) (x : ℝ) (z : Values) : Prop where
  f : z.k * (p.f x-x+x^2/2) = x^3*z.f
  g : z.k * (p.h x-x-p.b₂*x^2) = x^3*z.g
  df : z.k * (deriv p.f x-1+x) = x^2*z.df
  dg : z.k * (deriv p.h x-1-2*p.b₂*x) = x^2*z.dg

lemma Represents.linear {p : Loop} {x : ℝ} {z : Values} (h : Represents p x z) (v : ℝ) :
    sumVec z x v = fun i => z.k * p.feature (x,v,0) i := by
  funext i
  fin_cases i <;> simp [sumVec,L,R,N,Loop.feature] <;>
    first | ring1 | exact h.f.symm | exact h.g.symm | (left;ring1) | linear_combination -v*h.df | linear_combination -v*h.dg

lemma accel (p : Loop) (x v : ℝ) :
    vecV x v = fun i => p.feature (x,v,1) i - p.feature (x,v,0) i := by
  funext i
  fin_cases i <;> simp [vecV,Loop.feature] <;> ring

lemma bil_scale_left (Q : Touch.Coeff) (a : ℝ) (u v : Vec) :
    bilinear Q (fun i => a*u i) v = a*bilinear Q u v := by
  simpa using bil_scale Q u v a 1

lemma Represents.D {p : Loop} {x : ℝ} {z : Values} (h : Represents p x z) (v : ℝ)
    {Q : Touch.Coeff} (hq : Structural Q) :
    Local.D Q z x v =
      z.k^2*(realForm Q (p.feature (x,v,0)) * realForm Q (vecV x v)
        - bilinear Q (p.feature (x,v,0)) (vecV x v) ^ 2) := by
  rw [hq.reduce,h.linear v,bil_scale,bil_scale_left]
  change _ = z.k^2 * (bilinear Q (p.feature (x,v,0)) (p.feature (x,v,0)) *
    bilinear Q (vecV x v) (vecV x v) - _)
  ring

lemma local_sign {p : Loop} {z : Values} {x v : ℝ} {Q : Touch.Coeff} (hq : Structural Q)
    {B₀ : ℝ → ℝ} (hp : 0 < B₀ x) (h : Represents p x z)
    (hc : bilinear Q (vecV x v) (vecV x v) < 0)
    (hd : x ≠ 0 ∨ v ≠ 0 → 0 < D Q z x v) : LocalDet p Q B₀ x v := by
  have hv : V B₀ p.feature x v = fun i => B₀ x*vecV x v i := by rw [accel];rfl
  have he : U B₀ p.feature x v = fun i => B₀ x*p.feature (x,v,0) i := rfl
  unfold LocalDet
  dsimp only
  rw [hv,he,form_scale,form_scale,bil_scale]
  constructor
  · exact mul_neg_of_pos_of_neg (sq_pos_of_pos hp) hc
  intro hn
  have hh := hd hn
  rw [h.D v hq] at hh
  have hpos := pos_of_mul_pos_right hh (sq_nonneg z.k)
  apply lt_of_lt_of_eq (mul_pos (pow_pos hp 4) hpos)
  ring

theorem point_test {a : Raw} {p p₀ : Loop} {Q : Touch.Coeff}
    (ha : a.input.Valid scale p₀ Q) (hs : Structural Q)
    {r : Region} {x v u w : ℝ} (h : Point r x v u w)
    {b : Polys} {z : Values} (hz : Approx b u z) (hf : Represents p x z)
    {δc δd ε : ℕ} {c₁ c₂ : Cert} (hc : cCheck a r δc c₁ = true)
    (hd : dCheck a r b δd ε c₂ = true) {B₀ : ℝ → ℝ} (hp : 0 < B₀ x) :
    LocalDet p Q B₀ x v :=
  local_sign hs hp hf (c_negative ha h hc) (fun hn => d_positive ha h hn hz hd)

end Local
end

-- Full.Functions
section
open Real
namespace Jet
open Spectral

def J (g r x : ℝ) := 1+r*E g x 0
def J₂ (g r x : ℝ) :=
  1 + (2*r)*E g x 0 + (r*r)*E (2*g) x 0
def H (g r b x : ℝ) :=
  (1+r)/g * E g x 3 - r*E g x 2 - (r*b)*E g x 1
def H₂ (g r b x : ℝ) :=
  (1+r*r)*E g x 2 - (r*r)*E (2*g) x 2 -
    (4*(b*r))*E g x 1 - (2*(b*(r*r)))*E (2*g) x 1

lemma exp2 (g x : ℝ) : exp (2*g*x) = exp (g*x)^2 := by
  rw [mul_assoc,two_mul,exp_add,sq]

lemma J_pos (g r x : ℝ) (hr : 0 < r) : 0 < J g r x := by
  rw [J,E0]
  positivity

lemma J_sq (g r x : ℝ) : J₂ g r x = J g r x ^ 2 := by
  rw [J₂,J,E0,E0,exp2]
  ring

lemma raw_H {g r b : ℝ} (hg : 0 < g) (hb : 2*b*(1+r) = g*(1-r)) (x : ℝ) :
    x^3 * H g r b x =
      (1+r)*(exp (g*x)-1)/g - (x+b*x^2)*J g r x := by
  have ht : x^3 * H g r b x =
      (1+r)/g * (x^3*E g x 3) - (r*x)*(x^2*E g x 2) -
        (r*b*x^2)*(x*E g x 1) := by unfold H;ring
  rw [ht,E3,E2,E1,J,E0]
  field_simp
  linear_combination (g*x^2)*hb

lemma raw_H₂ {g r b : ℝ} (hb : 2*b*(1+r) = g*(1-r)) (x : ℝ) :
    x^2 * H₂ g r b x = (1+r)^2 * exp (g*x) - (1+2*b*x)*J g r x^2 := by
  have ht : x^2 * H₂ g r b x =
      (1+r*r)*(x^2*E g x 2) - r*r*(x^2*E (2*g) x 2) -
      (4*b*r*x)*(x*E g x 1) - (2*b*r*r*x)*(x*E (2*g) x 1) := by unfold H₂;ring
  rw [ht,E2,E2,E1,E1,J,E0,exp2]
  linear_combination x*(1+r)*hb

lemma h_eq {m : Model} (s : Scale m) : 2*Tight.h2 s*(1+s.ρ) = m.γ*(1-s.ρ) := by
  have hr := s.posρ
  unfold Tight.h2
  field_simp

lemma feedback {m : Model} (s : Scale m) (x : ℝ) :
    x^3*(H m.γ s.ρ (Tight.h2 s) x / J m.γ s.ρ x) =
      s.feedback x - x - Tight.h2 s*x^2 := by
  rw [← mul_div_assoc,raw_H m.hγ (h_eq s),Scale.feedback,J,E0]
  have hr := s.posρ
  have hg := m.hγ
  field_simp
  ring

lemma slope {m : Model} (s : Scale m) (x : ℝ) :
    x^2*(H₂ m.γ s.ρ (Tight.h2 s) x / J₂ m.γ s.ρ x) =
      deriv s.feedback x - 1 - 2*Tight.h2 s*x := by
  rw [← mul_div_assoc,J_sq,raw_H₂ (h_eq s),(Grid.derivative_h s x).deriv,Grid.slopeH,J,E0]
  have hr := s.posρ
  field_simp
  ring

lemma simple (x : ℝ) :
    x^3 * (-E (-1) x 3) = 1-exp (-x)-x+x^2/2 ∧
    x^2 * E (-1) x 2 = deriv (fun t : ℝ => 1-exp (-t)) x - 1 + x := by
  constructor
  · rw [mul_neg,E3,neg_one_mul]
    ring
  have h : HasDerivAt (fun t : ℝ => 1-exp (-t)) (exp (-x)) x := by
    simpa using (((hasDerivAt_id' x).neg.exp).const_sub 1)
  rw [E2,neg_one_mul,h.deriv]
  ring

def trueValues {m : Model} (s : Scale m) (x k : ℝ) : Local.Values where
  k := k
  f := k*(-E (-1) x 3)
  g := k*(H m.γ s.ρ (Tight.h2 s) x / J m.γ s.ρ x)
  df := k*E (-1) x 2
  dg := k*(H₂ m.γ s.ρ (Tight.h2 s) x / J₂ m.γ s.ρ x)

theorem represents {m : Model} (s : Scale m) (x k : ℝ) :
    Local.Represents (s.loop (le_refl (0:ℝ))) x (trueValues s x k) := by
  constructor
  · exact (congrArg (k*·) (simple x).1.symm).trans (mul_left_comm _ _ _)
  · exact (congrArg (k*·) (feedback s x).symm).trans (mul_left_comm _ _ _)
  · exact (congrArg (k*·) (simple x).2.symm).trans (mul_left_comm _ _ _)
  exact (congrArg (k*·) (slope s x).symm).trans (mul_left_comm _ _ _)

end Jet
end

-- Full.JetData
section
namespace Jet
open Pack (Code At num mul add sub)
open Tight (Seed const_one const_two const_four)
open Local (Region)

structure Params where
  γ : Fixed
  ρ : Fixed
  b : Fixed
  A : Fixed

def params (t : Seed) (r : Region) (n : ℕ) : Params :=
  ⟨(Fixed.ct n).div (Fixed.ct 100000),Fixed.around t.ρ 1,t.H,
    (Fixed.ct r.X).div (Fixed.ct 1000)⟩

def radius (r : Region) : ℝ := r.X/1000

structure Valid (p : Params) {m : Model} (s : Scale m) (r : Region) : Prop where
  g : p.γ.Holds m.γ
  rho : p.ρ.Holds s.ρ
  b : p.b.Holds (Tight.h2 s)
  A : p.A.Holds (radius r)
  gp : 0 < p.γ.l
  gmax : m.γ ≤ 7/2
  ap : 0 < radius r
  am : radius r ≤ 55/100

lemma valid_params {m : Model} {s : Scale m} {t : Seed} {r : Region} {n : ℕ}
    (h : Tight.Valid t s) (hg : m.γ = n/100000) (hh : m.γ ≤ 7/2)
    (ha : 0 < radius r) (ha' : radius r ≤ 55/100)
    (hp : 0 < (params t r n).γ.l) : Valid (params t r n) s r := by
  refine ⟨?_,Fixed.around_ok h.rho,Fixed.around_ok h.h2,?_,hp,hh,ha,ha'⟩
  · have hl : (Fixed.ct 100000).Holds 100000 := by simpa using Fixed.ct_ok 100000
    rw [hg]
    exact (Fixed.ofNat n).div hl (by decide)
  have hl : (Fixed.ct 1000).Holds 1000 := by simpa using Fixed.ct_ok 1000
  exact (Fixed.ofNat r.X).div hl (by decide)

def times (c : Fixed) (u : Code) := mul (Pack.lit c.ball) u
def unit (c : Cell) := mul Freq.unit (one c)
def Params.e (p : Params) (c : Cell) (n : ℕ) := wave c p.γ p.A n
def Params.d (p : Params) (c : Cell) (n : ℕ) := wave c ((Fixed.ct 2).times p.γ) p.A n

def Params.J (p : Params) (c : Cell) := add (unit c) (times p.ρ (p.e c 0))
def Params.J₂ (p : Params) (c : Cell) :=
  add (add (unit c) (times ((Fixed.ct 2).times p.ρ) (p.e c 0)))
    (times (p.ρ.times p.ρ) (p.d c 0))

def Params.H (p : Params) (c : Cell) :=
  let a := ((Fixed.ct 1).plus p.ρ).div p.γ
  sub (sub (times a (p.e c 3)) (times p.ρ (p.e c 2)))
    (times (p.ρ.times p.b) (p.e c 1))

def Params.H₂ (p : Params) (c : Cell) :=
  let r := p.ρ.times p.ρ
  let f := (Fixed.ct 4).times (p.b.times p.ρ)
  let g := (Fixed.ct 2).times (p.b.times r)
  sub (sub (sub (times ((Fixed.ct 1).plus r) (p.e c 2))
    (times r (p.d c 2))) (times f (p.e c 1))) (times g (p.d c 1))

def Params.F (p : Params) (c : Cell) (n : ℕ) :=
  mul Freq.unit (wave c (Fixed.ct (-1)) p.A n)

def unitSize (z : ℝ) := Fixed.den * measure z

lemma unit_pos {z : ℝ} (hz : 0 < z) : 0 < unitSize z :=
  mul_pos Fixed.den_pos (mul_pos Fixed.den_pos (pow_pos hz _))

lemma unit_ok {c : Cell} {t z : ℝ} (hb : At t c.b z) :
    At t (unit c) (unitSize z * 1) := by
  rw [mul_one];exact (Freq.unit_ok t).times (once hb)

lemma scaled {t z x y : ℝ} {a : Fixed} {b : Code} (ha : a.Holds x)
    (hb : At t b (measure z*y)) : At t (times a b) (unitSize z*(x*y)) := by
  have h := (At.const ha.ball).times hb
  rw [show (Fixed.den:ℝ)*x*(measure z*y) = unitSize z*(x*y) by unfold unitSize;ring] at h
  exact h

structure Chart (p : Params) {m : Model} (s : Scale m) (r : Region) (c : Cell)
    (t z x u : ℝ) : Prop where
  valid : Valid p s r
  norm : |u| ≤ 1
  link : radius r * u = x
  a : At t c.a (u*z)
  b : At t c.b z

namespace Chart

lemma e {p : Params} {m : Model} {s : Scale m} {r : Region} {c : Cell} {t z x u : ℝ}
    (k : Chart p s r c t z x u) (j : ℕ) (hj : j ≤ 3) :
    At t (p.e c j) (measure z*E m.γ x j) := by
  rw [← k.link]
  have hmax : |m.γ| ≤ 7 := by rw [abs_of_pos m.hγ]; linarith only [k.valid.gmax]
  exact wave_ok k.a k.b k.valid.g k.valid.A hmax k.valid.ap k.valid.am k.norm j hj

lemma d {p : Params} {m : Model} {s : Scale m} {r : Region} {c : Cell} {t z x u : ℝ}
    (k : Chart p s r c t z x u) (j : ℕ) (hj : j ≤ 3) :
    At t (p.d c j) (measure z*E (2*m.γ) x j) := by
  rw [← k.link]
  have hmax : |2*m.γ| ≤ 7 := by
    rw [abs_of_pos (mul_pos (by norm_num : (0:ℝ)<2) m.hγ)];linarith only [k.valid.gmax]
  exact wave_ok k.a k.b (const_two.times k.valid.g) k.valid.A
    hmax k.valid.ap k.valid.am k.norm j hj

lemma simple {p : Params} {m : Model} {s : Scale m} {r : Region} {c : Cell} {t z x u : ℝ}
    (k : Chart p s r c t z x u) (j : ℕ) (hj : j ≤ 3) :
    At t (p.F c j) (unitSize z*E (-1) x j) := by
  rw [← k.link,unitSize,mul_assoc]
  have hn : (Fixed.ct (-1)).Holds (-1) := by simpa using Fixed.ct_ok (-1)
  exact (Freq.unit_ok _).times (wave_ok k.a k.b hn k.valid.A (by norm_num)
    k.valid.ap k.valid.am k.norm j hj)

lemma J_ok {p : Params} {m : Model} {s : Scale m} {r : Region} {c : Cell} {t z x u : ℝ}
    (k : Chart p s r c t z x u) :
    At t (p.J c) (unitSize z * J m.γ s.ρ x) := by
  rw [J,mul_add]
  exact (unit_ok k.b).plus (scaled k.valid.rho (k.e 0 (by decide)))

lemma J₂_ok {p : Params} {m : Model} {s : Scale m} {r : Region} {c : Cell} {t z x u : ℝ}
    (k : Chart p s r c t z x u) :
    At t (p.J₂ c) (unitSize z * J₂ m.γ s.ρ x) := by
  rw [J₂,mul_add,mul_add]
  have h := k.valid.rho
  exact ((unit_ok k.b).plus (scaled (const_two.times h) (k.e 0 (by decide)))).plus
    (scaled (h.times h) (k.d 0 (by decide)))

lemma H_ok {p : Params} {m : Model} {s : Scale m} {r : Region} {c : Cell} {t z x u : ℝ}
    (k : Chart p s r c t z x u) :
    At t (p.H c) (unitSize z * H m.γ s.ρ (Tight.h2 s) x) := by
  rw [H,mul_sub,mul_sub]
  have h := k.valid.rho
  have ha := (const_one.plus h).div k.valid.g k.valid.gp
  exact ((scaled ha (k.e 3 le_rfl)).diff (scaled h (k.e 2 (by decide)))).diff
    (scaled (h.times k.valid.b) (k.e 1 (by decide)))

lemma H₂_ok {p : Params} {m : Model} {s : Scale m} {r : Region} {c : Cell} {t z x u : ℝ}
    (k : Chart p s r c t z x u) :
    At t (p.H₂ c) (unitSize z * H₂ m.γ s.ρ (Tight.h2 s) x) := by
  rw [H₂,mul_sub,mul_sub,mul_sub]
  have h := k.valid.rho
  have hh := h.times h
  have h1 := scaled (const_one.plus hh) (k.e 2 (by decide))
  have h2 := scaled hh (k.d 2 (by decide))
  have h3 := scaled (const_four.times (k.valid.b.times h)) (k.e 1 (by decide))
  have h4 := scaled (const_two.times (k.valid.b.times hh)) (k.d 1 (by decide))
  exact ((h1.diff h2).diff h3).diff h4

end Chart
end Jet
end

-- Full.ApproxCheck
section
namespace Jet
open Pack (At Code mul add sub num Ray)
open Local (Polys Approx Point Region value weight M)

def audit (s : Cell) (b : Polys) (l : List ℤ) (p q : Code) : Bool :=
  let e := mul (mul (Pack.power s.b b.den.length) (num b.err)) q
  let v := sub (mul (evalInt s b.den) p) (mul (evalInt s l) q)
  decide (b.den.length = l.length) &&
    Pack.check 1792 50 (add e v) && Pack.check 1792 50 (sub e v)

lemma scalar {a w p n d k e : ℝ} (ha : 0 < a) (hd : 0 < d) (hk : 0 < k)
    (hp : 0 ≤ k*e*(a*d) + (k*w*(a*n) - k*p*(a*d)))
    (hm : 0 ≤ k*e*(a*d) - (k*w*(a*n) - k*p*(a*d))) :
    |w*(n/d)-p| ≤ e := by
  have ht := mul_pos (mul_pos hk ha) hd
  rw [abs_le]
  constructor
  · apply le_of_mul_le_mul_left _ ht
    rw [mul_sub,mul_left_comm _ w,mul_assoc (k*a) d (n/d),mul_div_cancel₀ _ hd.ne']
    linarith only [hp]
  apply le_of_mul_le_mul_left _ ht
  rw [mul_sub,mul_left_comm _ w,mul_assoc (k*a) d (n/d),mul_div_cancel₀ _ hd.ne']
  linarith only [hm]

lemma audit_ok {s : Cell} {t z u n d : ℝ} {b : Polys} {l : List ℤ} {p q : Code}
    (ht : 0 ≤ t) (hz : 0 < z) (hx : At t s.a (u*z)) (hy : At t s.b z)
    (hp : At t p (unitSize z*n)) (hq : At t q (unitSize z*d)) (hd : 0 < d)
    (h : audit s b l p q = true) :
    |M*(weight b u*(n/d)) - value l u| ≤ b.err := by
  simp only [audit,Bool.and_eq_true,decide_eq_true_eq] at h
  have h₁ := ((hy.pow b.den.length).times (At.nat t b.err)).times hq
  have h₂ := (evalInt_ok hx hy b.den).times hp
  have h₃ := (evalInt_ok hx hy l).times hq
  rw [← h.1.1] at h₃
  have h₄ := h₂.diff h₃
  have h₅ := (h₁.plus h₄).nn ht h.1.2
  have h₆ := (h₁.diff h₄).nn ht h.2
  rw [← mul_assoc,weight,mul_div_cancel₀ _ (show (M:ℝ) ≠ 0 by norm_num [M])]
  exact scalar (unit_pos hz) hd (pow_pos hz _) h₅ h₆

def checkCell (p : Params) (b : Polys) (neg : Bool) (r : Ray) : Bool :=
  let c := Cell.mk neg r
  audit c b b.f (Pack.neg (p.F c 3)) (unit c) &&
    audit c b b.g (p.H c) (p.J c) &&
    audit c b b.df (p.F c 2) (unit c) &&
    audit c b b.dg (p.H₂ c) (p.J₂ c)

lemma on_cell {p : Params} {m : Model} {s : Scale m} {r : Region}
    (h : Valid p s r) {b : Polys} {x v u w : ℝ} (k : Point r x v u w)
    {neg : Bool} {a : Ray} (ha : Covers ⟨neg,a⟩ u)
    (hv : checkCell p b neg a = true) :
    Approx b u (trueValues s x (weight b u)) := by
  simp only [checkCell,Bool.and_eq_true] at hv
  obtain ⟨t,z,ht,hz,hx,hy⟩ := maps ha
  have he : radius r * u = x := by
    rw [radius,div_mul_eq_mul_div,k.xeq,mul_div_cancel_left₀ _ (by norm_num)]
  have hc : Chart p s r ⟨neg,a⟩ t z x u := ⟨h,k.ux,he,hx,hy⟩
  have hj := J_pos m.γ s.ρ x s.posρ
  have hj' : 0 < J₂ m.γ s.ρ x := by rw [J_sq];exact sq_pos_of_pos hj
  have hf := (hc.simple 3 le_rfl).minus
  rw [← mul_neg] at hf
  have h₁ := audit_ok ht hz hx hy hf (unit_ok hy) one_pos hv.1.1.1
  have h₂ := audit_ok ht hz hx hy (hc.simple 2 (by decide)) (unit_ok hy) one_pos hv.1.2
  rw [div_one] at h₁ h₂
  exact ⟨rfl,h₁,audit_ok ht hz hx hy hc.H_ok hc.J_ok hj hv.1.1.2,
    h₂,audit_ok ht hz hx hy hc.H₂_ok hc.J₂_ok hj' hv.2⟩

structure Passed (p : Params) (r : Region) (b : Polys) (endpt : ℕ) : Prop where
  covers : r.H*10000 < endpt*r.X
  negative : Pack.chain (checkCell p b true) 10001 0 [5000] = true
  positive : checkCell p b false ⟨0,endpt⟩ = true

theorem on_region {p : Params} {m : Model} {s : Scale m} {r : Region}
    (h : Valid p s r) {b : Polys} {x v u w : ℝ} (k : Point r x v u w)
    {endpt : ℕ} (hv : Passed p r b endpt) :
    Approx b u (trueValues s x (weight b u)) := by
  rcases le_total u 0 with hn|hu
  · have ht : (Ray.mk 0 10001).has (-(100*u)) := by
      refine ⟨?_,Or.inr ?_⟩
      · norm_num [Pack.at100];linarith
      norm_num [Pack.at100]
      linarith only [(abs_le.mp k.ux).1]
    exact Pack.chain_sound (x := -(100*u)) hv.negative (fun r hr h' =>
      on_cell h k (neg := true) (a := r) hr h') ht
  have hx : 0 < (r.X:ℝ) := by
    have h₀ := h.ap
    unfold radius at h₀
    linarith only [h₀]
  have he : (r.H:ℝ)*10000 < endpt*(r.X:ℝ) := by exact_mod_cast hv.covers
  have ht : (Ray.mk 0 endpt).has (100*u) := by
    refine ⟨by simp [Pack.at100];positivity,Or.inr ?_⟩
    rw [Pack.at100,lt_div_iff₀ (by norm_num)]
    apply lt_of_mul_lt_mul_right _ hx.le
    linarith only [k.xeq,k.xhi,he]
  exact on_cell h k (neg := false) (a := ⟨0,endpt⟩) ht hv.positive

end Jet
end

-- Full.CData7
section
namespace Local
open Freq

set_option maxRecDepth 8192
set_option maxHeartbeats 32000000

def region7 : Region := ⟨550,880,500,false⟩

def c7b0r0 : Pack.Row :=
  [(0,-5538950995256017),(2,1608519250391374),(11,14937376501490948),(12,-10937711792415338),(13,2531627513944845),
   (33,-5738296908605727)]
def c7b0r1 : Pack.Row :=
  [(1,15059156187350702),(13,6458063468755185),(22,13465118506922816),(23,-14246003919475842),(33,5355534867026590)]
def c7b0r2 : Pack.Row :=
  [(13,-6584420960316153),(22,-9392267136527696)]
def c7b1r0 : Pack.Row :=
  [(0,11963962523898240),(1,-8406370865221790),(2,17209239782484300),(11,16055496609905442),(12,-17672919675797980),
   (22,14271257031773530)]
def c7b1r1 : Pack.Row :=
  [(1,-28167673335300220),(11,-14926082522162482)]
def c7b2r0 : Pack.Row :=
  [(11,17809301512044182),(12,1372059042621684)]
def c7b2r1 : Pack.Row :=
  [(0,5287486366130142),(1,44755510834803424)]

def cCert7 : Cert where
  base := [c7b0r0,c7b0r1,c7b0r2]
  glucose := [c7b1r0,c7b1r1]
  velocity := [c7b2r0,c7b2r1]
  lower := []
  upper := []

lemma cTest7 : cCheck raw7 region7 200000000 cCert7 = true := by
  decide +kernel

end Local
end

-- Full.CData27m
section
namespace Local
open Freq

set_option maxRecDepth 8192
set_option maxHeartbeats 32000000

def region27m : Region := ⟨300,420,220,false⟩

def c27mb0r0 : Pack.Row :=
  [(0,-1867693513874553),(2,2036160820948783),(13,1291729209284567)]
def c27mb0r1 : Pack.Row :=
  [(0,5302351588313980),(1,-2229448479528836),(11,-2783066574299680),(12,4227475863648798),(13,-291292926958271),
   (22,-3532285392726348),(33,-1512617008827446)]
def c27mb0r2 : Pack.Row :=
  [(33,950142352313702)]
def c27mb1r0 : Pack.Row :=
  [(0,-26893983103675524),(1,11932745632841316),(11,-9176555947802700),(22,-5954252173451159)]
def c27mb2r0 : Pack.Row :=
  [(0,3747484302276754),(1,1986282810706608),(11,-6531553616816436),(12,1324166122287853)]
def c27mb2r1 : Pack.Row :=
  [(0,-2493241340583112),(1,-7901488169319134),(11,-1096077511846930),(22,-938738127347784)]

def cCert27m : Cert where
  base := [c27mb0r0,c27mb0r1,c27mb0r2]
  glucose := [c27mb1r0]
  velocity := [c27mb2r0,c27mb2r1]
  lower := []
  upper := []

lemma cTest27m : cCheck raw27m region27m 40000000 cCert27m = true := by
  decide +kernel

end Local
end

-- Full.CData27
section
namespace Local
open Freq

set_option maxRecDepth 8192
set_option maxHeartbeats 32000000

def region27 : Region := ⟨465,570,295,true⟩

def c27b0r0 : Pack.Row :=
  [(3,-3134161143812032),(14,-15314752716178),(23,-1908308744459958),(34,-4805365015878466)]
def c27b0r1 : Pack.Row :=
  [(1,3594829451626448),(3,1709701729207675),(11,6431593641207242),(12,-4932824603052861),(22,-4896159481790545),
   (33,-194180225478960),(34,-1401330431864950),(44,649233357339044)]
def c27b0r2 : Pack.Row :=
  [(0,2474201178506248),(1,-5242191733096002),(11,-6088679917575845),(12,2022026723319249),(14,512198879154420),
   (22,2883198503358194),(33,-931952903171694),(34,890111815210223),(44,-4642629293537575)]
def c27b1r0 : Pack.Row :=
  [(1,12210273280271402),(3,1101995233658747),(23,2321622349297275),(33,-10091376957724746)]
def c27b1r1 : Pack.Row :=
  [(0,-24579318332280440),(1,20725372813078452),(2,-7307189919869147),(11,-22599086063654720),(12,-7736844876653081),
   (22,-6263670938789945),(23,-1255301927019768)]
def c27b2r0 : Pack.Row :=
  [(11,-1328528148057147),(22,1767862120505237),(33,3570511880871249)]
def c27b2r1 : Pack.Row :=
  [(1,4940517720600220),(2,-3593414880850024),(33,-3419632854839475)]
def c27b3r0 : Pack.Row :=
  [(0,-3778493747420571),(1,-15233263163215150),(2,-6409533811659407),(11,-1219254964942696),(12,2131399215899663),
   (22,-5671583544273863)]
def c27b4r0 : Pack.Row :=
  [(1,6582651888863101),(2,-4094395481761442),(22,-3098970676527643)]

def cCert27 : Cert where
  base := [c27b0r0,c27b0r1,c27b0r2]
  glucose := [c27b1r0,c27b1r1]
  velocity := [c27b2r0,c27b2r1]
  lower := [c27b3r0]
  upper := [c27b4r0]

lemma cTest27 : cCheck raw27 region27 50000000 cCert27 = true := by
  decide +kernel

end Local
end

-- Full.Domain
section
open Real Set
namespace Local
open Grid

lemma limits {m : Model} {s : Scale m} {l h x v : ℝ}
    (hz : (x,v,0) ∈ s.band l h) (hl : 0 < l) (hh : 0 < h)
    {d : Data} (hp : Profile d s)
    {i j : ℕ} (hi : val i = l) (hj : val j = h)
    {p q : ℝ} (hi' : 1+p ≤ val (d.F true i)) (hj' : val (d.F false j) ≤ 1+q) :
    p ≤ exp (-x)-1-s.w*v ∧ exp (-x)-1-s.w*v ≤ q := by
  have h1 := hi'.trans (hp.lower_F i)
  have h2 := (hp.upper_F j).trans hj'
  rw [hi] at h1
  rw [hj] at h2
  have h3 : exp (-x)-1-s.w*v ∈ Icc (s.K*s.feedback (log l)) (s.K*s.feedback (log h)) := hz.2
  rw [s.z_response hl,s.z_response hh] at h3
  change exp (-x)-1-s.w*v ∈ Icc (s.P l) (s.P h) at h3
  exact ⟨(le_of_add_le_add_left h1).trans h3.1,h3.2.trans (le_of_add_le_add_left h2)⟩

lemma log_interval {l h X H x : ℝ} (hx : x ∈ Icc (Real.log l) (Real.log h))
    (hl : 0 < l) (hh : 0 < h) (hX : |-X| ≤ 1) (hH : |H| ≤ 1)
    (h1 : Grid.series (-X)+Grid.err (-X) ≤ l)
    (h2 : h ≤ Grid.series H-Grid.err H) :
    -X ≤ x ∧ x ≤ H := by
  exact ⟨((Real.le_log_iff_exp_le hl).mpr ((series_bound hX).2.trans h1)).trans hx.1,
    hx.2.trans ((Real.log_le_iff_le_exp hh).mpr (h2.trans (series_bound hH).1))⟩

lemma speed_interval {l h w x v V p q a : ℝ} (hx : x ∈ Icc (Real.log l) (Real.log h))
    (hl : 0 < l) (hh : 0 < h)
    (hv : p ≤ exp (-x)-1-w*v ∧ exp (-x)-1-w*v ≤ q)
    (ha : 0 < a) (hw : a ≤ w) (hV : 0 ≤ V)
    (h1 : 1+q-h⁻¹ ≤ a*V) (h2 : l⁻¹-1-p ≤ a*V) : |v| ≤ V := by
  have hu := Real.exp_le_exp.mpr (neg_le_neg hx.1)
  have hz := Real.exp_le_exp.mpr (neg_le_neg hx.2)
  rw [exp_neg (Real.log l),exp_log hl] at hu
  rw [exp_neg (Real.log h),exp_log hh] at hz
  have hw' := mul_le_mul_of_nonneg_right hw hV
  apply le_of_mul_le_mul_left _ (ha.trans_le hw)
  rw [show w*|v| = |w*v| by rw [abs_mul,abs_of_pos (ha.trans_le hw)],abs_le]
  constructor <;> linarith only [hu,hz,hw',h1,h2,hv.1,hv.2]

lemma insulin_clip {x v : ℝ} (hx : |x| ≤ 465/1000) (hv : |v| ≤ 570/1000)
    (hy : -(7353/10000) ≤ exp (-x)-1-critical27.w*v ∧
      exp (-x)-1-critical27.w*v ≤ 1113/1000) :
    -(7358/10000) ≤ insulin x v ∧ insulin x v ≤ 11134/10000 := by
  have hw : |critical27.w - 256157/100000| ≤ 3/100000 := by
    rw [abs_le]
    constructor <;> linarith only [box27.wl,box27.wu]
  have hf := mul_le_mul hw hv (abs_nonneg _) (by norm_num)
  rw [← abs_mul,abs_le] at hf
  have he := Real.exp_bound (x := -x) (by rw [abs_neg];linarith) (by decide : 0 < 5)
  have he' := he.trans (mul_le_mul_of_nonneg_right (pow_le_pow_left₀
    (abs_nonneg _) (show |-x| ≤ 465/1000 by rwa [abs_neg]) 5) (by positivity))
  norm_num [Finset.sum_range_succ,Nat.factorial,abs_le] at he'
  unfold insulin
  constructor <;> linarith only [he'.1,he'.2,hf.1,hf.2,hy.1,hy.2]

lemma region_point {r : Region} {x v : ℝ} (hX : 0 < (r.X:ℝ)) (hV : 0 < (r.V:ℝ))
    (hh : r.H ≤ r.X) (hx : -(r.X:ℝ)/1000 ≤ x ∧ x ≤ r.H/1000)
    (hv : |v| ≤ r.V/1000)
    (hc : r.clip = true → -(7358/10000) ≤ insulin x v ∧ insulin x v ≤ 11134/10000) :
    ∃ u w, Point r x v u w := by
  refine ⟨1000*x / r.X,1000*v / r.V,mul_div_cancel₀ _ hX.ne',mul_div_cancel₀ _ hV.ne',
    ?_,?_,hx.1,hx.2,hc⟩
  · rw [abs_div,abs_of_pos hX,div_le_iff₀ hX,abs_le]
    have h1 : (r.H:ℝ) ≤ r.X := by exact_mod_cast hh
    constructor <;> linarith only [hx.1,hx.2,h1]
  rw [abs_div,abs_mul,abs_of_pos hV,div_le_iff₀ hV,abs_of_pos (by norm_num : (0:ℝ) < 1000)]
  linarith only [hv]

end Local
end

-- Full.Boxes
section
namespace Local
open Grid

set_option maxHeartbeats 2000000

lemma domain7 {x v : ℝ} (h : (x,v,0) ∈ critical7.band (59/100) (161/100)) :
    ∃ u w, Point region7 x v u w := by
  have ha : 1 + -(751/1000) ≤ val (gridG7.F true 5900000000) := by
    rw [show gridG7.F true 5900000000 = 2503933777 by decide +kernel]
    norm_num [val,unit]
  have hb : val (gridG7.F false 16100000000) ≤ 1 + 1005/1000 := by
    rw [show gridG7.F false 16100000000 = 20045081978 by decide +kernel]
    norm_num [val,unit]
  have hm := limits h (by norm_num) (by norm_num) (profile7 _)
    (by norm_num [val,unit]) (by norm_num [val,unit]) ha hb
  have hx : -(550/1000) ≤ x ∧ x ≤ 500/1000 := by
    apply log_interval h.1 (by norm_num) (by norm_num) (by norm_num) (by norm_num)
    all_goals norm_num [series,err,Finset.sum_range_succ,Nat.factorial]
  have hv : |v| ≤ 880/1000 := by
    apply speed_interval h.1 (by norm_num) (by norm_num) hm _ box7.wl
    all_goals norm_num
  apply region_point (by norm_num [region7]) (by norm_num [region7]) (by decide)
  · simpa [region7,neg_div] using hx
  · simpa [region7] using hv
  simp [region7]

lemma domain27m {x v : ℝ} (h : (x,v,0) ∈ critical27.band (78/100) (120384/100000)) :
    ∃ u w, Point region27m x v u w := by
  have ha : 1 + -(508/1000) ≤ val (gridG27.F true 7800000000) := by
    rw [show gridG27.F true 7800000000 = 4930882453 by decide +kernel]
    norm_num [val,unit]
  have hb : val (gridG27.F false 12038400000) ≤ 1 + 637/1000 := by
    rw [show gridG27.F false 12038400000 = 16357504526 by decide +kernel]
    norm_num [val,unit]
  have hm := limits h (by norm_num) (by norm_num) (profile27 _)
    (by norm_num [val,unit]) (by norm_num [val,unit]) ha hb
  have hx : -(300/1000) ≤ x ∧ x ≤ 220/1000 := by
    apply log_interval h.1 (by norm_num) (by norm_num) (by norm_num) (by norm_num)
    all_goals norm_num [series,err,Finset.sum_range_succ,Nat.factorial]
  have hv : |v| ≤ 420/1000 := by
    apply speed_interval h.1 (by norm_num) (by norm_num) hm _ box27.wl
    all_goals norm_num
  apply region_point (by norm_num [region27m]) (by norm_num [region27m]) (by decide)
  · simpa [region27m,neg_div] using hx
  · simpa [region27m] using hv
  simp [region27m]

lemma domain27 {x v : ℝ} (h : (x,v,0) ∈ critical27.band (63/100) (1337/1000)) :
    ∃ u w, Point region27 x v u w := by
  have ha : 1 + -(7353/10000) ≤ val (gridG27.F true 6300000000) := by
    rw [show gridG27.F true 6300000000 = 2648317293 by decide +kernel]
    norm_num [val,unit]
  have hb : val (gridG27.F false 13370000000) ≤ 1 + 1113/1000 := by
    rw [show gridG27.F false 13370000000 = 21127661082 by decide +kernel]
    norm_num [val,unit]
  have hm := limits h (by norm_num) (by norm_num) (profile27 _)
    (by norm_num [val,unit]) (by norm_num [val,unit]) ha hb
  have hx : -(465/1000) ≤ x ∧ x ≤ 295/1000 := by
    apply log_interval h.1 (by norm_num) (by norm_num) (by norm_num) (by norm_num)
    all_goals norm_num [series,err,Finset.sum_range_succ,Nat.factorial]
  have hv : |v| ≤ 570/1000 := by
    apply speed_interval h.1 (by norm_num) (by norm_num) hm _ box27.wl
    all_goals norm_num
  apply region_point (by norm_num [region27]) (by norm_num [region27]) (by decide)
  · simpa [region27,neg_div] using hx
  · simpa [region27] using hv
  intro _
  apply insulin_clip _ hv hm
  rw [abs_le]
  exact ⟨hx.1,hx.2.trans (by norm_num)⟩

end Local
end

-- Full.Polys7
section
namespace Local

def poly7 : Polys where
  den := [1000000000000000000, -266179629035442684, 690618724195913391, -54856151829891120, 121518795926366929, 11215040854715808, 4362638165301579, 646254927238609, 27427542255393, -218954391062]
  f := [166666666666542198, -67279938174259741, 123723903872931588, -25871441900939413, 23330851244332887, -1219582377205461, 802047327367361, 6041237837974, 495475348712, 70874169]
  g := [-723924910349164495, -199758620078820980, -238921645045431272, -114894382517113076, -20837375127558664, -5320657548578846, -601993221233880, -23934696116823, 221201334609, 63699475172]
  df := [499999999999959489, -224756481184048738, 382313328096055113, -95476223049718084, 74988690988408207, -7224447735752394, 2852089454610570, -117998601941308, 10391005904652, -381969066740]
  dg := [-2171774731047278649, -991728544408100491, -299158939142644776, -224754999855202568, -32743116161154201, -9264910018051480, -1100042993015520, -35152574246814, 98116871139, -185165484593]
  err := 400000

end Local
end

-- Full.Polys27m
section
namespace Local

def poly27m : Polys where
  den := [1000000000000000000, -287275663531363560, 84188325668625331, 8245839795330945, -1468148353820935, 578978369606696, 68143333206050, 2129246756464]
  f := [166666666666575829, -60379277255321282, 18372333410574182, 68995816550470, -272243208278771, 117353583917635, 2864408258793, -15621410]
  g := [606128187437698611, -263719084996801092, 10852644817268170, 4133084189380894, -2609404358307388, -282848791699663, -10467544131172, -187662400194]
  df := [499999999999996519, -193637831765550187, 60207946011074019, -1388780126965542, -754772923351730, 371162152362330, -1134403929865, 205295832260]
  dg := [1818384562313217798, -880750462756135624, -73532558610776504, 5954250192045725, -4912924538745867, -548324297597519, -23679082229002, -786796992525]
  err := 400000

end Local
end

-- Full.Polys27
section
namespace Local

def poly27 : Polys where
  den := [1000000000000000000, -789400419209746931, 473779691439925164, -122177757253875359, 26345117384771048, 50539867024222, 202760626818076, 71516506809383, 4216964558920]
  f := [166666666666555978, -150941736536232727, 96059790037313978, -31104487221566727, 7731251138771334, -796185801580164, 102195166032496, 2991824392396, -89453669]
  g := [606128187437586038, -617347317293962929, 238435930002412503, -60486843144422218, -14751273312280, -737974459712160, -197388755824607, -11114647598475, -64507504047]
  df := [499999999999976851, -472200209604667623, 307077753210817846, -105756680997000584, 27636145234142706, -3569761837688298, 471606770357867, -11762488454278, 717214055465]
  dg := [1818384562313020508, -1990911423921975175, 508213579292813732, -134176433748644958, -856518117550593, -1442859956772128, -402573577661546, -21312813371896, 207134102647]
  err := 400000

end Local
end

-- Full.Validated
section
namespace Jet
open Local

set_option maxHeartbeats 30000000
set_option maxRecDepth 6000

def p7 := params Tight.seed7 region7 331137

lemma valid7 : Valid p7 critical7 region7 :=
  valid_params Tight.anchor7 (by norm_num [subject7]) (by norm_num [subject7])
    (by norm_num [radius,region7]) (by norm_num [radius,region7])
    (by decide +kernel)

lemma passes7 : Passed p7 region7 poly7 9091 := by
  constructor <;> decide +kernel

def p27m := params Tight.seed27 region27m 320000

lemma valid27m : Valid p27m critical27 region27m :=
  valid_params Tight.anchor27 (by norm_num [subject27]) (by norm_num [subject27])
    (by norm_num [radius,region27m]) (by norm_num [radius,region27m])
    (by decide +kernel)

lemma passes27m : Passed p27m region27m poly27m 7334 := by
  constructor <;> decide +kernel

def p27 := params Tight.seed27 region27 320000

lemma valid27 : Valid p27 critical27 region27 :=
  valid_params Tight.anchor27 (by norm_num [subject27]) (by norm_num [subject27])
    (by norm_num [radius,region27]) (by norm_num [radius,region27])
    (by decide +kernel)

lemma passes27 : Passed p27 region27 poly27 6345 := by
  constructor <;> decide +kernel

end Jet
end

-- Full.DData7
section
namespace Local
open Freq

set_option maxRecDepth 8192
set_option maxHeartbeats 32000000

def d7b0r0 : Pack.Row :=
  [(12,-7166484995051242),(13,-10663096141427610),(14,6383024480561720),(15,-6426862473126568),(16,-9151740829633870),
   (22,-2244579542592553),(23,-9073727050374742),(24,-34671004820526544),(25,7663740748870138),(26,20691523665652740),
   (27,8061215732708944),(33,-23573958927423696),(34,-8483869178500973),(35,30891220604654532),(36,13866413097611542),
   (37,-11399079356306752),(38,-10628149485775548),(44,8272054553609509),(46,-8581617940361383),(47,-10172680535342986),
   (48,12804165946215870),(49,9227536174579222),(55,18389230218529788),(57,-12176435599558742),(58,12998534260630684),
   (59,3366363424921086),(60,-11274904677507860),(66,-3262464894959576),(68,-2429261354920471),(69,-7225049393473119),
   (71,4277722196958998),(77,8008904401573373),(78,11547471017659146),(79,-7248767683574672),(80,7520092651649720),
   (81,3999103739929110),(82,-2056196740635640),(88,1392138943407200),(89,-3980070361547140),(90,2156236771809622),
   (92,-2239267539191699),(93,1432590874638330),(99,1603600159447312),(100,3230285656562604),(102,485567515517470),
   (103,648300807291513),(104,-1095345962636362),(110,1824371274044441),(112,433512016705647),(114,-1178257499031510),
   (122,256401085807638),(124,-298330768478740),(144,3377671742690)]
def d7b0r1 : Pack.Row :=
  [(3,17792838160506074),(4,-4787509189270874),(5,-17287846666444492),(12,-4405726999002462),(13,10036560219415522),
   (14,46958248166133672),(15,-11818695418156146),(16,-42241634344839352),(23,9255516900309148),(24,19078733046399772),
   (25,10454721183734240),(27,-4070636359514195),(33,9166774985714910),(34,6823026109565792),(36,25259531006479112),
   (37,-13584031627566508),(38,-17185642634942398),(44,3441870775131106),(45,-23076443541880608),(46,6311574223261350),
   (49,4781846058002980),(55,-10843052695752498),(56,16749646005786746),(60,-5858151889922825),(66,-4403528681125962),
   (69,4088413642201425),(70,-3080721455995657),(77,3346420389824868),(88,-2055543827814748),(89,2962566153732282),
   (91,2203550603593512),(92,-2305330449407052),(93,-588325652809996),(100,-5055450091351886),(101,1448518562587679),
   (102,-2270974655831704),(110,-452667863878911),(112,-1487384140265346),(121,-476294473087109),(122,-1036072286452071),
   (123,261182679957202),(133,16763048515759),(134,-1421710),(143,-62971889),(144,-13886798752076),
   (154,4774052)]
def d7b0r2 : Pack.Row :=
  [(3,56591258482258368),(4,2371135751721446),(5,-53837926418907112),(12,7965907773699941),(13,10640726130268464),
   (14,-23518885394557660),(15,-17031102445416956),(16,26412483450421700),(22,2563208319996432),(23,-9448398259556612),
   (24,-6186778262107625),(25,30166657612505520),(26,5971631127570841),(27,-29643531347179424),(35,10980392440323334),
   (37,-14288234256313980),(38,8126110399433000),(44,4928493957055845),(47,9778254708228182),(49,-11092098903661988),
   (56,-14981305823625088),(57,11832804339349942),(59,-4314187164412270),(67,12001630216896142),(81,-2096728601649583),
   (82,999528940368215),(88,-4835605543334848),(90,-2804969996096409),(91,-2241801398553404),(92,2923368714742984),
   (99,1618578080100546),(101,-1855993401437078),(102,851891002234561),(111,-1445722050299567),(122,416767695433564),
   (124,170022540762506),(134,86381620822022),(143,-4880439404123)]
def d7b1r0 : Pack.Row :=
  [(2,-9254457993981160),(3,42881542138163744),(4,-7779888320441532),(5,-38425310013302416),(12,4039846780569788),
   (13,52589123627275872),(14,21893218041297600),(15,-24061185478110124),(16,-9082992956254754),(22,10710040979486754),
   (23,34399915131695836),(24,56328044790695080),(25,10228981383197276),(27,-8216795655707838),(33,14340092198785132),
   (34,43886160780622064),(35,-42815810313445912),(37,6867600152436340),(44,56990764811909176),(45,-28366010133826804),
   (46,10648039895173346),(47,12020763096061604),(48,-14325347358309698),(49,-5888637319848186),(55,10305062950678380),
   (66,21410668911755908),(67,-4705431545094159),(69,9210999839516612),(70,-3248890436016080),(71,-3194894062389989),
   (77,8327847005296688),(78,-4046546175991704),(80,4972413106330687),(82,-958643588496118),(88,2136238387653099),
   (89,8771436335420419),(90,2680438839479619),(91,370893712183835),(92,-1355642763115109),(99,827495450988702),
   (103,-325399522231901),(110,1206951164360212),(111,1428586109804721),(113,-179488302114170),(121,88107206076890),
   (132,12634317069148),(133,363819601)]
def d7b1r1 : Pack.Row :=
  [(2,-6926808989611066),(3,-46219846231339288),(4,11805125784979186),(5,45509329478385736),(14,81022908478460032),
   (16,-33807687424353364),(22,5270353701872125),(23,43765313699342456),(25,-52196417137848912),(27,41027621052746648),
   (34,-30571003028451448),(35,-17083122625864334),(38,-21136717653776964),(44,8377163356000236),(46,27409203196077924),
   (47,-11103753120796900),(48,-7071569373560269),(49,7120861398157366),(55,-12200341337571334),(57,-19423707994336756),
   (59,5104630626324950),(60,-4086729475080318),(66,11072564396811178),(68,11477536317680660),(70,-4762035636425773),
   (71,1898359519539169),(77,-3911336626784249),(78,5030984292893915),(79,-13271806047149008),(81,3691270972917559),
   (88,2455942532652786),(89,-6956433698567365),(90,7335871711847965),(92,-2157966345774910),(93,-1375056364090145),
   (100,875174388759677),(101,-2010452774526430),(102,-928016667491195),(103,-1451941493909582),(111,-946103806701902),
   (112,630522985550502),(113,-369287744582208),(122,135855929144952),(133,-24377940523000)]
def d7b2r0 : Pack.Row :=
  [(3,25717771259867176),(4,-3146063911348192),(13,42553274161439480),(14,50298670803189272),(15,-12872175135947768),
   (24,33876001263658212),(25,44220976063815376),(26,5277291084795483),(34,4960052695679477),(35,16587807383033204),
   (36,24954230002502596),(37,-6110289142827700),(44,10324340833791600),(47,8570253382794166),(48,7971422416339686),
   (56,17579194768096908),(57,21366666787429316),(58,7267759206534300),(59,-7514166424063192),(66,-12035680379998248),
   (67,14230770080118846),(70,5381908690950822),(77,-2018361686802275),(78,13602249643347610),(79,2407609285000622),
   (80,2198324750131817),(81,-2947617595430373),(91,-1325354375196364),(92,2013222229431167),(100,1862339891003600),
   (101,1134609424622866),(102,2145869490987443),(103,-792352084824531),(112,626723928922190),(113,-866607076081619),
   (122,-376593103040172),(123,-198067975355333),(132,-47099751321001)]
def d7b2r1 : Pack.Row :=
  [(2,1331286079928754),(3,-33037823757855876),(12,-9815796573789418),(13,-10649927640675396),(14,69984634629634936),
   (15,15829262636547770),(23,38817289035046344),(24,10554630439551512),(25,-63848423930123576),(26,-7914695343319260),
   (33,-2066429853389067),(35,-10082531734176390),(36,14561959547263840),(37,11349813185846436),(44,-12313241131514810),
   (45,-14046174655160140),(46,24247831582095820),(47,-18306633149053712),(55,8818967192457260),(56,5085424060858912),
   (57,-9228434003647708),(58,10260324620454294),(59,2683946708932036),(66,4123502516287416),(67,-5680638112686472),
   (68,13224445636690070),(69,-1717163719232512),(78,-2194184988621909),(88,2523998927537782),(91,-1511912097745056),
   (99,-2532697887462409),(101,-1781950621187508),(110,626108899621262),(111,-584006820511986),(121,472492930613409),
   (122,177632564265926),(132,68577342720518),(143,4947820337423)]

def dCert7 : Cert where
  base := [d7b0r0,d7b0r1,d7b0r2]
  glucose := [d7b1r0,d7b1r1]
  velocity := [d7b2r0,d7b2r1]
  lower := []
  upper := []

end Local
end

-- Full.DTest7
section
namespace Local
open Freq

set_option maxHeartbeats 40000000
set_option maxRecDepth 8192

lemma dTest7 :
    dCheck raw7 region7 poly7 50000000 100 dCert7 = true := by
  decide +kernel

end Local
end

-- Full.DData27m
section
namespace Local
open Freq

set_option maxRecDepth 8192
set_option maxHeartbeats 32000000

def d27mb0r0 : Pack.Row :=
  [(2,656908668615458),(3,-167998647802337),(4,-545575940948411),(13,-1544371186949207),(15,1391585390557630),
   (22,-602247771697746),(23,555035050657161),(24,632380429726118),(26,-720398386372214),(33,518656293775475),
   (34,-980197737029551),(44,612278606981128),(47,-298325446457196),(55,456064366711973),(58,-207510773196556),
   (59,357455047991132),(60,963306131032634),(66,325212689834705),(69,-623519614611370),(70,202048042876115),
   (71,214474485040830),(78,795815228301991),(80,782981361920209),(81,-765791408821503),(89,520971970926711),
   (91,730107688247982),(92,125382560445788),(99,-928214810985243),(110,-1364300196367062),(111,-439794567610990),
   (121,-1471286482383685),(132,-676993171856783)]
def d27mb0r1 : Pack.Row :=
  [(13,-395713026625344),(25,-440669069232893),(26,-225933982396396),(27,522327006888442),(33,225411255829284),
   (35,469270165403535),(44,-442836005247540),(46,357641727535596),(48,654528796898114),(55,224071196967276),
   (56,274849862743797),(58,590705479454939),(68,461562944393504),(70,737958987103416),(71,-691360362292430),
   (77,206903072006188),(78,-527197150403046),(80,-547334715601944),(81,-965998845266023),(88,269213374904082),
   (90,837365641819801),(91,-817688767596599),(92,-1713287650394062),(100,949326757316760),(101,-410699774690701),
   (102,-645192706727823),(110,994097592563165),(111,428290299441634),(112,-1621091793030525),(121,-1649507536585114),
   (122,-373516781633141),(132,-1879743977272878)]
def d27mb0r2 : Pack.Row :=
  [(2,432421413832136),(3,131240875305290),(4,-473973083736763),(5,-77107057799005),(13,-627193657537961),
   (14,-597603190636111),(15,757442632536017),(16,382908428267268),(22,-310858682647550),(23,446486866884610),
   (27,-141230071905332),(33,521662809557796),(34,434316309921335),(37,92769977240402),(38,-495585539401665),
   (44,266583587678852),(45,-856912293391164),(47,61663795765321),(48,-181469408220782),(49,-707705411553065),
   (55,-479998900977167),(56,-185522479879913),(57,335517507349329),(58,-968046356132727),(68,-414961924217444),
   (71,1881028846529688),(78,-552421232420123),(80,-2367956110348560),(81,-138087953140197),(82,4076219386410908),
   (88,-258505646124506),(91,535309656340577),(100,-482071744306528),(101,-532265135468173),(102,1140134614300168),
   (111,578801949863407),(112,568490747961308),(122,1464426227330622),(132,416650221550798)]
def d27mb1r0 : Pack.Row :=
  [(3,1181357441323254),(5,-848044153021482),(12,-1238643238544040),(14,1734539627909827),(15,-1479544510713419),
   (23,-1133076118015054),(24,1868408699325390),(25,784450091307805),(26,-1131793603459219),(34,3689158009147996),
   (36,1051003784619103),(44,-1049327563693464),(45,1043096468252078),(46,1127417969187060),(47,3500941637332636),
   (48,-985570491057375),(55,1238226242833547),(59,823215353504189),(60,-5200404597640831),(66,-952004887209024),
   (69,2698091262438884),(71,-8645600589592289),(81,-1356980650827497),(91,-2338308219145148),(101,-2525463359325617),
   (111,-3851796719388931),(121,-3785446776455637)]
def d27mb1r1 : Pack.Row :=
  [(2,-1647744370959229),(3,-1811959262086578),(4,1298260396104104),(5,1810358357050457),(12,-1496712340611897),
   (22,1367454521274674),(23,-1307122529342262),(25,-843089896109326),(27,1388054938623978),(34,2155815626162027),
   (37,-1351592717625621),(44,1412958239284984),(47,-1463817960440587),(55,915479307532260),(56,1942487839859820),
   (59,526942649733580),(60,988579652325118),(66,-1231545283962340),(67,839097093263801),(68,-1187741229773266),
   (69,940871685005329),(77,-1527342051416290),(79,-4243983336688492),(88,-4567422746955494),(99,-8215476975022824),
   (101,2715026746559947),(110,-6961024351029319),(121,-5652619771385814)]
def d27mb2r0 : Pack.Row :=
  [(3,-753865068532366),(13,-588325111217300),(14,913216281782994),(24,375815452628416),(25,-569364991323413),
   (34,-679501014731208),(35,-234344965718010),(45,424931441135758),(48,-505434290680828),(55,297669535867793),
   (56,702128880016394),(57,337309218665819),(58,316092219422138),(59,690754624367272),(69,-466150885415379),
   (70,484188587593360),(77,458284934758964),(79,-848548186627034),(81,1220372429814556),(90,-128183181950449),
   (101,-373274198250075),(110,-1213225956118735),(121,-1665243493932826)]
def d27mb2r1 : Pack.Row :=
  [(2,-243553254447897),(13,592363501921850),(14,-705005134079396),(15,-269690040987608),(22,320707070712331),
   (23,-183430827836489),(26,266509338571649),(33,-385947128350917),(34,107219415745934),(35,344907940662793),
   (36,515246119901325),(37,692726954061779),(46,-579765696276419),(47,452311821885147),(55,397020082453548),
   (57,427662067712302),(58,600219608620144),(59,-319740432441711),(69,-792067186128289),(70,-736058436531272),
   (77,671965703385547),(81,-2898116415669181),(88,-479467433724438),(89,314001277919137),(90,-1344465248269340),
   (91,364330479834470),(101,-1590630286360780),(110,-1477287029317496),(111,-604379452743402),(121,-2405330023894712)]

def dCert27m : Cert where
  base := [d27mb0r0,d27mb0r1,d27mb0r2]
  glucose := [d27mb1r0,d27mb1r1]
  velocity := [d27mb2r0,d27mb2r1]
  lower := []
  upper := []

end Local
end

-- Full.DTest27m
section
namespace Local
open Freq

set_option maxHeartbeats 40000000
set_option maxRecDepth 8192

lemma dTest27m :
    dCheck raw27m region27m poly27m 20000 1 dCert27m = true := by
  decide +kernel

end Local
end

-- Full.DData27
section
namespace Local
open Freq

set_option maxRecDepth 8192
set_option maxHeartbeats 32000000

def d27b0r0 : Pack.Row :=
  [(5,2189270021311323),(12,736235289893194),(13,-810524871090305),(14,-2485693614760134),(15,3606287982937631),
   (16,2984803240346660),(24,3375081995745667),(25,-2858458469801643),(26,-1275036834301492),(27,-1562267222150569),
   (34,-5338347938467184),(35,2431534910477022),(36,2984818854019240),(37,-2624386671640872),(38,2454672244537576),
   (44,973680326783500),(45,924426873946792),(46,-1785385930666016),(48,1155753414911060),(49,-421650600457858),
   (56,3463168133776318),(57,-1807645339651371),(58,818978163336534),(59,-1954125159970983),(60,466488651590269),
   (66,-2592592520694207),(67,1366027732001230),(70,851654529719663),(71,-157630826054821),(78,1280513801523600),
   (79,-1671409303595641),(80,457742498082975),(81,-447656592541065),(89,580860911744683),(92,130331683506363),
   (102,-345601025081887),(103,-22229828150453),(110,984663537199490),(113,168137572660912),(121,-241314457261276),
   (122,180840561985562),(123,-320238192973146),(132,-239048426716393),(133,275015225889885)]
def d27b0r1 : Pack.Row :=
  [(2,-2664940567414298),(3,2204762768612297),(4,7530479353396972),(5,1590265222312047),(12,-2990270733291426),
   (13,3879204204189340),(14,3490497296549994),(15,1138734512559725),(16,2156374953783903),(22,601637975785905),
   (23,-2485773251498179),(25,4294356499952376),(26,-1909758524687391),(27,-1729801735523412),(34,8783527307287310),
   (36,-3535229802201461),(37,1694209335828788),(38,2772627484008476),(44,836000192254367),(47,3419273928917947),
   (48,-1056673546258955),(49,-1116827428714133),(55,-3912554975842499),(56,-1135473896423676),(58,-1191650361964045),
   (60,-11228770841752),(67,1638272857638080),(69,979047752986404),(77,919330143211712),(78,-1370429042306159),
   (82,-240479306462),(88,-1109322859873123),(92,150732144917722),(93,-69888545732),(99,1850723601370266),
   (100,-556129294853142),(101,-293455663245711),(103,-30020255801),(112,208431462395143)]
def d27b0r2 : Pack.Row :=
  [(3,1977207988255156),(5,-5796792020290200),(13,2092880193150504),(14,-5664282357234622),(15,-4028143343908990),
   (16,8985488695277660),(24,-2989575843631030),(25,4499281576519818),(26,2382479280588508),(27,-5297387935339883),
   (36,-1442227584246072),(37,-2825269946846677),(38,3288706827235768),(44,865630817040832),(45,-1906004044078248),
   (47,1069329302825785),(48,1549248154176142),(49,-1262715002668975),(56,2163666117999684),(57,-1460603787739922),
   (59,-1196234193569638),(60,675464157370064),(66,-994568348510750),(77,-1882864987823260),(79,-1225960114945874),
   (82,551053835671),(88,-744192900504101),(91,851322648723453),(101,-444218039229320),(102,-248850240644125),
   (103,19234388169531),(111,85002022593096),(112,584870036732142),(121,635141030297780),(122,-727242513512064),
   (123,-217040189542157),(133,99466019065064)]
def d27b1r0 : Pack.Row :=
  [(2,-1099756381149386),(4,5507509656324110),(5,3727993818046637),(12,-5244057120541335),(14,5643097731889559),
   (15,-5998793153321970),(16,3595311076769204),(22,-1125393637952016),(23,5762083115471974),(24,-9581156140695818),
   (25,6776760351006050),(26,-3348049513461774),(27,-4472824748829574),(33,-597508479483310),(34,27704877403382668),
   (35,2125491593101744),(36,-5184612182851549),(37,-1777590739825203),(38,3102802609905439),(44,5466591241819495),
   (46,2123274985076317),(47,3464304646131205),(49,-1058130498751889),(56,-4812626371500508),(57,-2567171661150654),
   (59,-1558661347276716),(60,344162090714005),(66,2793431883238208),(67,3163128745598960),(69,832042903613087),
   (79,-2236813032051304),(88,1292255701194136),(89,2487976146931978),(92,46347141804523),(99,-1774847128915332),
   (102,-105380453468120),(110,1035648077806187),(122,-226808516706623)]
def d27b1r1 : Pack.Row :=
  [(2,1912896261184612),(4,-4777152918082586),(5,-10456538621740612),(12,3752631320479046),(14,-13565220669777472),
   (15,-4524104202007761),(16,8606061510985471),(25,4290475490247642),(26,7991704923691214),(27,-6512867543683332),
   (34,-13195462474572298),(37,-7120766622336557),(38,2185432385015964),(44,-8505975444078823),(48,5435395353046619),
   (55,2250917274446734),(56,3910147663174179),(59,-1746927264615650),(68,3287621959132406),(70,617538012192548),
   (77,2016291248123993),(80,-584193822377469),(82,135087394060),(91,184112610990641),(100,-1501068751266873),
   (102,-120304065374254),(112,697282163095180),(121,564622983790607),(122,-538490780846068)]
def d27b2r0 : Pack.Row :=
  [(2,842610262683056),(4,-2120087878346550),(13,-5608691309108961),(14,1403096540919493),(15,7262587458928657),
   (22,-425049076766924),(24,5310570221893832),(25,2157177059566926),(26,-4329056226109624),(33,1291918247400126),
   (34,2573676239442811),(35,-1722870772667830),(36,-3300238514674775),(37,4601741039946776),(44,1463346352084898),
   (45,-2214904222679714),(47,1349836196475276),(48,-1329342482391956),(55,-2384911759157462),(56,-1320679333882044),
   (58,-1248581476675653),(59,423377758511663),(66,-2603354699309960),(69,231556247466928),(77,1453212772749363),
   (79,-216866263370435),(89,1268060593577369),(91,148306479070815),(99,-664095084162515),(100,-670703930328538),
   (101,-265690567046265),(102,-20166532772864),(110,93368126089103),(111,496337001684092),(112,133983301719291),
   (121,-411834207091238),(122,-263532283672103),(132,107989968837911)]
def d27b3r0 : Pack.Row :=
  [(2,1054857836674174),(3,5312817234987531),(4,5126692691265683),(12,1027397425267368),(13,4746863546569157),
   (14,-3663802104422408),(15,-8340536665739016),(23,2334966462302952),(24,-1457317704283672),(25,1982121288660291),
   (26,6067965999829450),(33,-809187742559979),(35,2081998135881653),(37,-5387061110288456),(45,-1814802611385526),
   (47,-1561097747438487),(48,2256227232154504),(55,3054959067642532),(56,3496169583907484),(58,837634101219957),
   (59,-1325407611497228),(66,1119000810066830),(70,160054072193562),(77,-1273072253501119),(80,722150088745122),
   (89,-949245131764685),(90,-254436108432506),(110,-336933235234),(121,-29315800613729)]
def d27b4r0 : Pack.Row :=
  [(2,-1219086869402304),(3,6158900891329647),(4,-7290051237972068),(12,-721510678289219),(13,9158407673619590),
   (14,-14403158066167716),(15,5325610729644398),(22,448523391080590),(24,-7813952846587446),(25,9249696567903912),
   (26,-4815275734031916),(33,-956522797229456),(34,-1373959937680934),(35,1746486568909866),(36,-5398550752325436),
   (37,1304946993918955),(45,3087836347847752),(46,-3701397067055920),(47,4680216228360374),(48,-1759117021999806),
   (59,618562115671472),(67,1214991413169480),(68,-1197665958411096),(69,906886486586609),(70,-445049965540055),
   (77,1160184551664557),(80,-146249533171996),(88,-1094252532911218),(91,201241210343989),(99,1114128199391649),
   (101,-373885959796848),(111,6143648239),(121,-29309393144278)]

def dCert27 : Cert where
  base := [d27b0r0,d27b0r1,d27b0r2]
  glucose := [d27b1r0,d27b1r1]
  velocity := [d27b2r0]
  lower := [d27b3r0]
  upper := [d27b4r0]

end Local
end

-- Full.DTest27
section
namespace Local
open Freq

set_option maxHeartbeats 40000000
set_option maxRecDepth 8192

lemma dTest27 :
    dCheck raw27 region27 poly27 800000 10 dCert27 = true := by
  decide +kernel

end Local
end

-- Full.Stability
section
open Freq Local

theorem state7 : StateTest critical7 Q7 (59/100) (161/100) := by
  intro x v h
  obtain ⟨u,w,hp⟩ := domain7 h
  have h₀ := Jet.on_region Jet.valid7 hp Jet.passes7
  exact point_test input7 (structural _ _) hp h₀ (Jet.represents _ _ _)
    cTest7 dTest7 (critical7.weight_pos x)

theorem state27m : StateTest critical27 Q27m (78/100) (120384/100000) := by
  intro x v h
  obtain ⟨u,w,hp⟩ := domain27m h
  have h₀ := Jet.on_region Jet.valid27m hp Jet.passes27m
  exact point_test input27m (structural _ _) hp h₀ (Jet.represents _ _ _)
    cTest27m dTest27m (critical27.weight_pos x)

theorem state27 : StateTest critical27 Q27 (63/100) (1337/1000) := by
  intro x v h
  obtain ⟨u,w,hp⟩ := domain27 h
  have h₀ := Jet.on_region Jet.valid27 hp Jet.passes27
  exact point_test input27 (structural _ _) hp h₀ (Jet.represents _ _ _)
    cTest27 dTest27 (critical27.weight_pos x)

theorem verified7 : Matrix7 := matrix7_of_state state7
theorem verified27 : Matrix27 := matrix27_of_state state27m state27

theorem stability_through_crossing :
    ThroughCrossing critical7 ∧ ThroughCrossing critical27 :=
  stretch_from_matrices verified7 verified27

theorem stretch_goal :
    (∀ τ : ℝ, 0 ≤ τ → τ < critical7.firstDelay → subject7.CompleteGAS τ) ∧
    (∀ τ : ℝ, 0 ≤ τ → τ < critical27.firstDelay → subject27.CompleteGAS τ) :=
  ⟨fun τ ht h => stability_through_crossing.1.2.2 τ ht h.le,
   fun τ ht h => stability_through_crossing.2.2.2 τ ht h.le⟩

theorem at_crossing :
    subject7.CompleteGAS critical7.firstDelay ∧ subject27.CompleteGAS critical27.firstDelay :=
  ⟨stability_through_crossing.1.2.2 _ critical7.first_pos.le le_rfl,
   stability_through_crossing.2.2.2 _ critical27.first_pos.le le_rfl⟩
end

-- Full.Minutes
section
open Tight

lemma minute_interval {m : Model} {s : Scale m} {t : Seed} (h : Tight.Valid t s)
    {l u : ℝ} (h1 : 0 < low t.G 2) (h2 : 0 < low t.w 100) (h3 : 0 ≤ low t.θ 500)
    (hl : l ≤ low t.θ 500/(high t.w 100*(m.b/low t.G 2)))
    (hu : high t.θ 500/(low t.w 100*(m.b/high t.G 2)) ≤ u) :
    l ≤ s.firstDelay ∧ s.firstDelay ≤ u := by
  obtain ⟨a,b⟩ := bracket_critical s h1 h.basal h2 ⟨h.box.wl,h.box.wu⟩ h.phase h3
  exact ⟨hl.trans a,b.trans hu⟩

theorem precise_delays :
    (74882090140508/10^12 ≤ critical7.firstDelay ∧
      critical7.firstDelay ≤ 74882090140509/10^12) ∧
    (254561173659448/10^12 ≤ critical27.firstDelay ∧
      critical27.firstDelay ≤ 254561173659449/10^12) := by
  constructor
  · apply minute_interval anchor7
    all_goals norm_num [seed7,subject7,low,high,Tight.unit]
  apply minute_interval anchor27
  all_goals norm_num [seed27,subject27,low,high,Tight.unit]
end

-- Full.Contract
section
theorem fitted_from_crossing :
    subject7.CompleteGAS (101688/10000) ∧ subject27.CompleteGAS (85/4) :=
  ⟨stability_through_crossing.1.2.2 _ (by norm_num)
    (le_trans (by norm_num) precise_delays.1.1),
   stability_through_crossing.2.2.2 _ (by norm_num)
    (le_trans (by norm_num) precise_delays.2.1)⟩

theorem all_five_at_zero :
    subject7.CompleteGAS 0 ∧ subject27.CompleteGAS 0 ∧ subject6.CompleteGAS 0 ∧
    subject8.CompleteGAS 0 ∧ subject13.CompleteGAS 0 :=
  ⟨stability_through_crossing.1.2.2 0 le_rfl critical7.first_pos.le,
    stability_through_crossing.2.2.2 0 le_rfl critical27.first_pos.le,
    subject6.complete_nonneg le_rfl (transfer6 le_rfl),
    subject8.complete_nonneg le_rfl (transfer8 le_rfl),
    subject13.complete_nonneg le_rfl (transfer13 le_rfl)⟩

theorem all_five_at_fits :
    subject7.CompleteGAS (101688/10000) ∧ subject27.CompleteGAS (85/4) ∧
    subject6.CompleteGAS (33/4) ∧ subject8.CompleteGAS (624999/100000) ∧
    subject13.CompleteGAS 18 :=
  ⟨fitted_from_crossing.1,fitted_from_crossing.2,
    subject6.complete_nonneg (by norm_num) (transfer6 (by norm_num)),
    subject8.complete_nonneg (by norm_num) (transfer8 (by norm_num)),
    subject13.complete_nonneg (by norm_num) (transfer13 (by norm_num))⟩

theorem proof : type_of% @Bio.glucose_insulin_sdm_global_stability.statement :=
  ⟨fitted_from_crossing.1.1,fitted_from_crossing.2.1⟩
end

end Bio.glucose_insulin_sdm_global_stability
end
