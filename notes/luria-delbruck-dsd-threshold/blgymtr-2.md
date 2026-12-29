# Lean: every-order expansion of the thresholds, an analytic branch of radius at least 1/64, and an effective truncation bound

This is a supplementary note for [luria-delbruck-dsd-threshold](https://lefttosolve.com/biology/p/luria-delbruck-dsd-threshold). It does not claim settlement and does not replace the pending main theorem in #6. Every statement below is a Lean theorem about the project's own `gammaSeq` from the statement in #4 and its proof in #6. No hypothesis about the thresholds is assumed. Axioms used: only `propext`, `Classical.choice`, `Quot.sound`.

## Setting

Let $\gamma_i$ be the unique positive solution of $\psi_g(i+1)=\psi_g(i+2)$, as in #4, and put $z_i=1/(i+2)$. With $m=i+2$ the threshold equation becomes
$$(1-z)^{1-g}+(1+z)^{-g}=2-z,\qquad z=1/m .$$
The coefficients $c_n$ are defined in Lean by an explicit rational recursion (`Series.lean`, `table n 0`). It starts $c_0=0$, $c_1=1/2$, $c_2=1/12$, $c_3=1/12$, $c_4=7/360$, $c_5=23/720$, $c_6=239/30240$, $c_7=107/6048$, $c_8=1051/226800$. `root_iff` shows that $c$ is the only sequence satisfying the formal coefficient equations.

## Results

1. **Every order** (`actual_limit`). For every $n\ge0$,
$$\lim_{i\to\infty}\frac{\gamma_i-\sum_{k<n}c_kz_i^k}{z_i^n}=c_n .$$
The proof does not assume that an analytic branch exists. `exact_limit8` is the case $n=8$, with limit $1051/226800$.
2. **Analytic branch** (`radius_bound`, `existence`, `branch_equation`, `initial`, `branch_unique`). The series $G(z)=\sum_k c_kz^k$ has radius of convergence at least $1/64$. On $I=(-1/64,1/64)$ it is real analytic, satisfies $(1-z)^{1-G}+(1+z)^{-G}=2-z$, $G(0)=0$, $G'(0)=1/2$, and $G(z_i)=\gamma_i$ for every $i\ge63$. Any function real analytic on $I$ that agrees with $\gamma_i$ at $z_i$ for all large $i$ equals $G$ on $I$. `actual_taylor` gives the same coefficient identification for any `HasFPowerSeriesAt` germ that interpolates the thresholds.
3. **Effective truncation** (`truncation`, `uniform32`, `one_sided`). `truncation` bounds any solution $u\in(0,1)$ of the equation at $0<z<1/4$. Applied to $\gamma_i$ through `change_variable`, it gives for every $n$ and every $i\ge63$
$$\Bigl|\gamma_i-\sum_{k<n}c_kz_i^k\Bigr|\le8\,(64z_i)^n .$$
For instance $|\gamma_i-\sum_{k<32}c_kz_i^k|\le2^{-29}$ for $i\ge126$. For each fixed $1\le n\le32$, eventually $0<\gamma_i-\sum_{k<n}c_kz_i^k<2c_nz_i^n$; that one-sided statement has no explicit starting index.
4. **Sharp constant for small orders** (`finite_min`, `upper_for_any_constant`, `taylor_sharp32`). With $W_n=n\,c_n\log^2(n+1)$ and $K=(1051/28350)\log^29$: $W_n\ge K$ for $1\le n\le32$, with equality only at $n=8$. No constant larger than $K$ can bound every $W_n$ from below. By `actual_taylor` this applies to the Taylor coefficients of any analytic interpolant of the true thresholds.

## What is not formalized

`combine` (`Sharp.lean`) derives $W_n\ge K$ for every $n\ge1$ only from two hypotheses: the range $33\le n<32768$ (`mid`) and a decomposition for $n\ge32768$ (`Cuts`). Neither is proved here. The full-range statement remains the computer-assisted result of #1174. Radius $1$ and positivity of every coefficient remain the result of #538, Appendix C; this note proves radius at least $1/64$ only. None of the theorems in the four items above uses `combine`, `mid` or `Cuts`.

## Relation to existing pull requests

- **#1057** proves in Lean $|G_n-(\tfrac1{2n}-\tfrac5{12n^2}+\tfrac5{12n^3}-\tfrac{173}{360n^4})|\le n^{-5}$ for all sufficiently large $n$, where $G_n=\gamma_{n-1}$ and the threshold sits between $n$ and $n+1$. Its variable is $1/n$; here it is $z=1/(n+1)$. Substituting $1/n=z/(1-z)$ turns its four coefficients into $1/2,1/12,1/12,7/360$, which are exactly $c_1,\dots,c_4$ above, so the two expansions agree. This note extends it to every order, gives an explicit starting index ($i\ge63$) for the error bound, and proves that the series converges. At fixed order four the error constant in #1057 is much smaller: $1$, against $8\cdot64^5$ here, which holds from $i\ge63$ rather than eventually.
- **#730** proves $(n+1)\gamma_n\to1/2$. That is the case $n=1$ of item 1.
- **#538** proves, on paper with certified computation, radius $1$, positivity of all $c_n$ and the asymptotics of $c_n$. Here the analytic branch, its equation and its interpolation of the true thresholds are proved in Lean, on the smaller disk.
- **#1174** proves $c_n\ge K/(n\log^2(n+1))$ for every $n$, computer-assisted. Here the range $n\le32$ and the tie at $n=8$ are formal, and they are attached to the true thresholds rather than to the formal series.
- **#692** and **#794** treat other objects: maximizers on grids, the single-crossing bracket.

## Proof outline

1. `Bin.lean`, `Tails.lean`. Expand the two binomial powers together. With $B_j(u)=2u+j$ for even $j$ and $-j-2$ for odd $j$, and $P_{j,0}=1$, $P_{j,n+1}=\frac{u+j+1}{j+3}P_{j+1,n}$, set $T_j(z,u)=\sum_nP_{j,n}B_{j+n}(u)z^n$. For $0<z<1/4$, $0<u<1$ the terms are at most $(j+2)2^{-n}$. The threshold equation is $T_0=0$, and $T_j=B_j+z(u+j+1)T_{j+1}/(j+3)$ holds for the convergent sums.
2. `Lift.lean`, `Limits.lean`. Set $R_{0,0}=u$, $R_{0,j}=T_j$ for $j>0$, and $R_{n+1,j}=(R_{n,j}-A_{n,j})/z$, where $A$ is the formal table. `lift_step` is the exact one-step identity. `all_orders` gives $R_{n,j}\to A_{n,j}$ for every column and order; column zero is item 1.
3. `Taylor.lean`, `Actual.lean`. Mathlib's analytic remainder estimate shows that any analytic germ agreeing with the thresholds has the coefficients $c_n$. `change_variable` converts $\psi$ to the equation in $z$.
4. `Major.lean`, `Est.lean`. With $M_0=2$, $M_{n+1}=6(M_n+\sum_{i<n}M_iM_{n-i})$ and $S_m=\sum_{k<m}M_k64^{-k}$, bounding the triangular sum by $S_m^2$ gives $S_m\le4$. Simultaneously $|A_{n,j}|,|R_{n,j}|\le(j+2)M_n$.
5. `Existence.lean`, `Branch.lean`. These bounds control the radius and the truncation error. The error tends to zero geometrically, so the series equals the thresholds. The identity theorem carries the equation from the sequence $z_i\to0$ to all of $I$.
6. `Application.lean`. Finite truncation bounds and the one-sided approximation.
7. `Exact.lean` is generated. It contains one `norm_num` lemma per table entry up to order 32, the bounds `bound_n` and the case split `strict_small`. Each `bound_n` compares rational powers through `compare`, so no floating point and no `native_decide` is used.

## Reproducing

The files below were prepared against the repository pin, Lean 4.33.1 and Mathlib `0df444a360eaa60ab8c11dca51a86af692955474`.

1. `Base.lean` holds the statement of #4 and the proof of #6. It is not copied here. `build.py` reads `Statements/luria-delbruck-dsd-threshold.lean` from #4 and `proofs/luria-delbruck-dsd-threshold.lean` from #6, from the GitHub API or from saved JSON. It checks their SHA-256, `b9779ab6…a9cae` and `3ff08e42…e8415`, and writes the statement with the proof body assigned to `audited`. The expected SHA-256 of `Base.lean` with LF line endings is `ee8eb811b12affc06f977b3b78df3ed571f7422d76f3718e0813a62203fdf3f9`.
2. `Exact.lean` (215 KB) is produced by `python3 gen.py 32 > Exact.lean`. With LF line endings its SHA-256 is `5fa56a3bf0b02e41448bd3c5c7237569a88576b60b9fb6d16c90eb4289a72fdb`.
3. Save the other modules under the names given, then compile in dependency order with Mathlib on `LEAN_PATH`: Series, Bridge, Tail, Exact, Sharp, Base, Bin, Tails, Lift, Limits, Taylor, Actual, Major, Est, Existence, Branch, Application, then run `lean Audit.lean`.

**Local check.** The pinned environment (Lean 4.33.1, Mathlib `0df444a3`) was not available on the checking machine. All seventeen modules were instead compiled with Lean 4.34.0 and Mathlib `v4.34.0` (`5ed2965256430c3649e86755f9576b54eca72435`), with `Base.lean` and `Exact.lean` built from the steps above and matching both hashes. Every module compiled with exit status 0. Apart from five deprecation warnings for `if_pos`, `if_neg` and `if_true`, the only message is an informational `ring` fallback suggestion (`Try this: ring_nf`) printed while compiling `Base.lean`, which comes from the proof in #6. `lean Audit.lean` printed 24 axiom lines, each `[propext, Classical.choice, Quot.sound]`, and no `sorryAx`. A scan of the files finds no `sorry`, `axiom`, `native_decide`, `#eval`, `implemented_by` or `extern`. The package's own log reports the same result on the pinned versions; that run was not repeated here.

## Files

### Series.lean

```lean
import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring
import Mathlib.Tactic.NormNum

namespace Threshold
noncomputable section

def K : ℝ := 1051 / 28350 * Real.log 9 ^ 2
def W (c : ℕ → ℝ) (n : ℕ) := (n:ℝ) * c n * Real.log ((n:ℝ)+1) ^ 2

-- Column n stores c_n at index 0 and [z^n] Q_(j+2) at indices j >= 1.
def init (j : ℕ) : ℝ :=
  if j % 2 = 0 then (j:ℝ) else -((j:ℝ)+2)

def conv (a : ℕ → ℕ → ℝ) (n j : ℕ) : ℝ :=
  ((j:ℝ)+1)*a n (j+1) +
    ∑ k ∈ Finset.range n, a (k+1) 0 * a (n-(k+1)) (j+1)

def next (a : ℕ → ℕ → ℝ) (n j : ℕ) : ℝ :=
  let x := -conv a n 0 / 6
  if j = 0 then x else
    (if j % 2 = 0 then 2*x else 0) + conv a n j / ((j:ℝ)+3)

structure Sol (a : ℕ → ℕ → ℝ) : Prop where
  start : ∀ j, a 0 j = init j
  step : ∀ n j, a (n+1) j = next a n j

theorem eq_before {a b : ℕ → ℕ → ℝ} (n : ℕ) (h : ∀ k ≤ n, a k = b k)
    (j : ℕ) : conv a n j = conv b n j := by
  unfold conv
  rw [h n le_rfl]
  congr 1
  apply Finset.sum_congr rfl
  intro i hi
  rw [h (i+1) (Finset.mem_range.mp hi), h _ (Nat.sub_le n (i+1))]

theorem unique {a b : ℕ → ℕ → ℝ} (ha : Sol a) (hb : Sol b) : a = b := by
  funext n
  induction n using Nat.strong_induction_on with
  | h n ih =>
    funext j
    cases n with
    | zero => rw [ha.start, hb.start]
    | succ m =>
      have hh : ∀ i ≤ m, a i = b i := fun i hi => ih i (Nat.lt_succ_of_le hi)
      rw [ha.step, hb.step]
      unfold next
      rw [eq_before m hh 0, eq_before m hh j]

def build : (n : ℕ) → ((m : ℕ) → m < n → ℕ → ℝ) → ℕ → ℝ
  | 0, _ => init
  | n+1, prev => next (fun k => if h : k ≤ n then prev k (Nat.lt_succ_of_le h) else 0) n

def table : ℕ → ℕ → ℝ := Nat.strongRec (motive := fun _ => ℕ → ℝ) build

theorem valid : Sol table := by
  constructor
  · intro j
    unfold table
    rw [Nat.strongRec_eq]
    rfl
  · intro n j
    have eq : table (n+1) = next (fun k => if k ≤ n then table k else 0) n := by
      unfold table
      rw [Nat.strongRec_eq]
      simp [build]
    have hh : ∀ i ≤ n, (fun k => if k ≤ n then table k else 0) i = table i :=
      fun i hi => if_pos hi
    rw [eq]
    unfold next
    rw [eq_before n hh 0, eq_before n hh j]

def c (n : ℕ) := table n 0

theorem compare (n p q : ℕ) (r : ℝ) (hc : c n = r) (hr : 0 < (n:ℝ)*r)
    (hpow : (9:ℝ)^p ≤ ((n:ℝ)+1)^q) (hq : 0 < (q:ℝ))
    (hnum : (1051:ℝ)/28350*q^2 < (n:ℝ)*r*p^2) : K < W c n := by
  have h := Real.log_le_log (by positivity) hpow
  rw [Real.log_pow,Real.log_pow] at h
  have hl : 0 < Real.log 9 := Real.log_pos (by norm_num)
  have hs := pow_le_pow_left₀ (mul_nonneg (Nat.cast_nonneg p) hl.le) h 2
  rw [mul_pow, mul_pow (q:ℝ)] at hs
  unfold W K
  rw [hc]
  apply lt_of_mul_lt_mul_right _ (show (0:ℝ) ≤ (q:ℝ)^2 by positivity)
  linarith only [mul_lt_mul_of_pos_right hnum (sq_pos_of_pos hl),
    mul_le_mul_of_nonneg_left hs hr.le]

end
end Threshold
```

### Bridge.lean

```lean
import Series

namespace Threshold
noncomputable section

-- Coefficients of the nested normalized binomial series, finite at each order.
-- j=0 corresponds to twice H, j=1 to Q_3, etc.
def Q (f : ℕ → ℝ) : ℕ → ℕ → ℝ
  | 0, j => init j
  | n+1, j =>
    (if j % 2 = 0 then 2*f (n+1) else 0) +
    (((j:ℝ)+1)*Q f n (j+1) +
      ∑ k ∈ Finset.range n, f (k+1)*Q f (n-(k+1)) (j+1)) / ((j:ℝ)+3)
termination_by n _ => n
decreasing_by all_goals omega

def Root (f : ℕ → ℝ) : Prop := f 0 = 0 ∧ ∀ n, Q f n 0 = 0

def pack (f : ℕ → ℝ) (n j : ℕ) := if j = 0 then f n else Q f n j

theorem expand (f : ℕ → ℝ) (n j : ℕ) :
    Q f (n+1) j = (if j % 2 = 0 then 2*f (n+1) else 0) +
      conv (pack f) n j / ((j:ℝ)+3) := by
  rw [Q]
  simp [conv, pack]

theorem solve {f : ℕ → ℝ} (hf : Root f) : Sol (pack f) := by
  constructor
  · intro j
    by_cases h : j = 0
    · subst j; simp [pack, hf.1, init]
    · simp [pack, h, Q]
  · intro n j
    have a := hf.2 (n+1)
    rw [expand] at a
    norm_num at a
    have b : f (n+1) = -conv (pack f) n 0 / 6 := by linarith
    by_cases h : j = 0
    · subst j; simp [pack, next, b]
    · rw [show pack f (n+1) j = Q f (n+1) j by simp [pack,h], expand, b]
      simp [next,h]

theorem canonical (n : ℕ) : pack c n = table n := by
  induction n using Nat.strong_induction_on with
  | h n ih =>
    funext j
    by_cases hj : j = 0
    · simp [hj, pack, c]
    cases n with
    | zero => rw [valid.start]; simp [pack, hj, Q]
    | succ m =>
      have hh : ∀ i ≤ m, pack c i = table i := fun i hi => ih i (Nat.lt_succ_of_le hi)
      rw [show pack c (m+1) j = Q c (m+1) j by simp [pack,hj], expand,
        eq_before m hh j, valid.step]
      have he : c (m+1) = -conv table m 0 / 6 := by
        unfold c
        rw [valid.step]
        simp [next]
      rw [he]
      simp [next,hj]

theorem is_root : Root c := by
  constructor
  · unfold c; rw [valid.start]; norm_num [init]
  · intro n
    cases n with
    | zero => rw [Q]; norm_num [init]
    | succ m =>
      rw [expand, show pack c = table from funext canonical]
      have he : c (m+1) = -conv table m 0 / 6 := by
        unfold c
        rw [valid.step]
        simp [next]
      rw [he]
      norm_num
      ring

theorem root_iff (f : ℕ → ℝ) : Root f ↔ f = c := by
  refine ⟨fun hf => ?_, by rintro rfl; exact is_root⟩
  funext n
  have h := congrFun (congrFun (unique (solve hf) valid) n) 0
  simpa [pack,c] using h

#print axioms root_iff
end
end Threshold
```

### Tail.lean

```lean
import Series
namespace Threshold

theorem k_bounds : 0 < K ∧ K < 21/100 := by
  have l := Real.log_pos (show (1:ℝ) < 9 by norm_num)
  have h := Real.log_le_log (show (0:ℝ) < 9 ^ 4 by norm_num)
      (show (9:ℝ)^4 ≤ (11/10:ℝ)^93 by norm_num)
  rw [Real.log_pow, Real.log_pow] at h
  have t := Real.log_lt_sub_one_of_pos (show (0:ℝ) < 11/10 by norm_num)
    (by norm_num)
  norm_num at h t
  have e : Real.log 9 < 93/40 := by linarith
  unfold K
  constructor
  · positivity
  · linarith [pow_lt_pow_left₀ e l.le (by norm_num : (2:ℕ) ≠ 0)]

-- r, l and e denote the three contributions after multiplication by n log² n.
theorem tail_step {f : ℕ → ℝ} {n : ℕ} (hn : 32768 ≤ n) {r l e : ℝ}
    (hr : (49:ℝ)/100 * (85/100) / (154/100) ≤ r)
    (hl : -(57:ℝ)/1000 ≤ l) (he : -(1:ℝ)/1000000 ≤ e)
    (h : (n:ℝ) * f n * Real.log (n:ℝ)^2 = r + l + e) :
    K < W f n := by
  have h1 : (1:ℝ) < n := by exact_mod_cast (show 1 < n by omega)
  have a : 21/100 < (n:ℝ) * f n * Real.log (n:ℝ)^2 := by linarith
  have b : 0 < (n:ℝ) * f n :=
    pos_of_mul_pos_left (by linarith : 0 < (n:ℝ)*f n * Real.log (n:ℝ)^2) (sq_nonneg _)
  have d := Real.log_le_log (by linarith : 0 < (n:ℝ))
    (by linarith : (n:ℝ) ≤ (n:ℝ)+1)
  exact lt_of_lt_of_le (lt_trans k_bounds.2 a) (mul_le_mul_of_nonneg_left
    (pow_le_pow_left₀ (Real.log_pos h1).le d 2) b.le)

#print axioms tail_step
end Threshold
```

### Sharp.lean

```lean
import Exact
import Bridge
import Tail

namespace Threshold

theorem at_eight {f : ℕ → ℝ} (hf : Root f) :
    f 8 = 1051/226800 ∧ W f 8 = K := by
  rw [(root_iff f).mp hf]
  exact ⟨exact8,attains⟩

theorem upper_for_any_constant {f : ℕ → ℝ} (hf : Root f) {B : ℝ}
    (hb : ∀ n : ℕ, 0 < n → B ≤ W f n) : B ≤ K := by
  exact (hb 8 (by decide)).trans_eq (at_eight hf).2

theorem finite_min {f : ℕ → ℝ} (hf : Root f) {n : ℕ} (hn : 0 < n) (hm : n ≤ 32) :
    K ≤ W f n ∧ (W f n = K ↔ n = 8) := by
  rw [(root_iff f).mp hf]
  by_cases he : n = 8
  · simp [he, attains]
  have h := strict_small n hn hm he
  exact ⟨h.le, iff_of_false h.ne' he⟩

theorem finite_bound {f : ℕ → ℝ} (hf : Root f) {n : ℕ} (hn : 0 < n) (hm : n ≤ 32) :
    0 < f n ∧ K / ((n:ℝ) * Real.log ((n:ℝ)+1)^2) ≤ f n := by
  have ha := (finite_min hf hn hm).1
  have hp : 0 < (n:ℝ) := by exact_mod_cast hn
  have hl : 0 < Real.log ((n:ℝ)+1) := Real.log_pos (by linarith)
  have hd : 0 < (n:ℝ)*Real.log ((n:ℝ)+1)^2 := by positivity
  have h : K / ((n:ℝ)*Real.log ((n:ℝ)+1)^2) ≤ f n := by
    apply (div_le_iff₀ hd).mpr
    unfold W at ha
    linarith
  exact ⟨lt_of_lt_of_le (div_pos k_bounds.1 hd) h,h⟩

-- These are external analytic and finite verification obligations.
def Cuts (f : ℕ → ℝ) : Prop := ∀ n : ℕ, 32768 ≤ n → ∃ r l e : ℝ,
    (49:ℝ)/100 * (85/100) / (154/100) ≤ r ∧
    -(57:ℝ)/1000 ≤ l ∧ -(1:ℝ)/1000000 ≤ e ∧
    (n:ℝ) * f n * Real.log (n:ℝ)^2 = r + l + e

theorem combine {f : ℕ → ℝ} (hf : Root f)
    (mid : ∀ n : ℕ, 33 ≤ n → n < 32768 → K < W f n)
    (cuts : Cuts f) (n : ℕ) (hn : 0 < n) :
    K ≤ W f n ∧ (W f n = K ↔ n = 8) := by
  by_cases hm : n ≤ 32
  · exact finite_min hf hn hm
  have h : K < W f n := by
    by_cases ht : 32768 ≤ n
    · obtain ⟨r,l,e,hr,hl,he,hs⟩ := cuts n ht
      exact tail_step ht hr hl he hs
    exact mid n (by omega) (by omega)
  exact ⟨h.le, iff_of_false h.ne' (by omega)⟩

#print axioms at_eight
#print axioms upper_for_any_constant
#print axioms finite_min
#print axioms finite_bound
#print axioms combine
end Threshold
```

### Bin.lean

```lean
import Series
import Mathlib.Analysis.Analytic.Binomial
import Mathlib.Tactic.FieldSimp
open Filter Topology
namespace Threshold
noncomputable section

def B (u : ℝ) (j : ℕ) := init j + if j % 2 = 0 then 2*u else 0
def ratio (u : ℝ) (j : ℕ) := (u+j+1)/(j+3:ℝ)
def P (u : ℝ) (j : ℕ) : ℕ → ℝ
  | 0 => 1
  | n+1 => ratio u j * P u (j+1) n

lemma last (u : ℝ) (j n : ℕ) : P u j (n+1) = P u j n * ratio u (j+n) := by
  induction n generalizing j with
  | zero => simp [P]
  | succ n ih =>
    rw [P, ih, show P u j (n+1) = ratio u j * P u (j+1) n from rfl, mul_assoc, show j+1+n = j+(n+1) by omega]

lemma choose_step (x : ℝ) (n : ℕ) :
    Ring.choose x (n+1) = Ring.choose x n * (x-n) / ((n:ℝ)+1) := by
  have h := Ring.descPochhammer_eq_factorial_smul_choose x (n+1)
  rw [descPochhammer_succ_right, Polynomial.smeval_mul,
      Ring.descPochhammer_eq_factorial_smul_choose, Polynomial.smeval_sub,
      Polynomial.smeval_X, Polynomial.smeval_natCast, Nat.factorial_succ] at h
  simp only [nsmul_eq_mul, pow_one,pow_zero, mul_one,Nat.cast_mul,Nat.cast_succ] at h
  apply (eq_div_iff (by positivity : (n:ℝ)+1 ≠ 0)).mpr
  apply mul_left_cancel₀ (show (n.factorial:ℝ) ≠ 0 by positivity)
  linarith

lemma pair (u : ℝ) (n : ℕ) :
    Ring.choose (1-u) (n+2) * (-1:ℝ)^(n+2) = u/2*P u 0 n*(u-1) ∧
    Ring.choose (-u) (n+2) = u/2*P u 0 n*(u+n+1)*(-1:ℝ)^n := by
  induction n with
  | zero =>
    norm_num [choose_step (1-u) 1, choose_step (-u) 1, P]
    constructor <;> ring
  | succ n ih =>
    rw [show n.succ+2 = n+2+1 by omega, choose_step _ (n+2), choose_step _ (n+2),
      last, Nat.zero_add, pow_succ, pow_succ, ih.2]
    unfold ratio
    push_cast
    constructor
    · rw [show (n:ℝ)+2+1 = n+3 by ring]
      field_simp
      linear_combination 2 * (u+n+1) * ih.1
    · rw [show (n:ℝ)+2+1 = n+3 by ring]
      field_simp
      ring

lemma bin (x u : ℝ) (hx : |x| < 1) :
    HasSum (fun n => Ring.choose u n * x^n) ((1+x)^u) := by
  have hm : x ∈ Metric.eball (0:ℝ) 1 := by
    rw [← ENNReal.ofReal_one, Metric.eball_ofReal]
    simpa using hx
  have h := (Real.one_add_rpow_hasFPowerSeriesOnBall_zero (a:=u)).hasSum hm
  simpa only [binomialSeries, FormalMultilinearSeries.ofScalars_apply_eq, smul_eq_mul,
    zero_add] using h

def term (z u : ℝ) (j n : ℕ) := P u j n * B u (j+n) * z^n
def tail (z u : ℝ) (j : ℕ) := ∑' n, term z u j n

lemma coeffPair (z u : ℝ) (n : ℕ) :
    u/2*z^2 * term z u 0 n =
      Ring.choose (1-u) (n+2) * (-z)^(n+2) + Ring.choose (-u) (n+2)*z^(n+2) := by
  have h := pair u n
  rw [show -z=(-1:ℝ)*z by ring,mul_pow,← mul_assoc,h.1,h.2]
  unfold term B init
  rw [Nat.zero_add, pow_add]
  split_ifs with he
  · rw [Even.neg_one_pow (even_iff_two_dvd.mpr (Nat.dvd_of_mod_eq_zero he))]
    ring
  · rw [Odd.neg_one_pow (Nat.odd_iff.mpr (by omega : n % 2 = 1))]
    ring

lemma zero_tail {z u : ℝ} (hz : 0 < z) (hs : z < 1) (hu : 0 < u)
    (eq : (1-z)^(1-u)+(1+z)^(-u)=2-z) : tail z u 0 = 0 := by
  have h := (bin (-z) (1-u) (by rw [abs_neg,abs_of_pos hz]; exact hs)).add
    (bin z (-u) (by rwa [abs_of_pos hz]))
  have t := (hasSum_nat_add_iff' 2).mpr h
  simp only [Finset.sum_range_succ,Finset.sum_range_zero,Ring.choose_zero_right,
    Ring.choose_one_right,pow_zero,pow_one,← sub_eq_add_neg,eq] at t
  have e : HasSum (fun n => u/2*z^2 * term z u 0 n) 0 := by
    have ht := t.congr_fun (coeffPair z u)
    ring_nf at ht ⊢
    exact ht
  have hh := e.tsum_eq
  rw [tsum_mul_left] at hh
  exact (mul_eq_zero.mp hh).resolve_left (by positivity)
end
end Threshold
```

### Tails.lean

```lean
import Bin
open Filter Topology
namespace Threshold
noncomputable section

lemma term_succ (z u : ℝ) (j n : ℕ) :
    term z u j (n+1) = z * ratio u j * term z u (j+1) n := by
  unfold term
  rw [P,show j+(n+1)=j+1+n by omega,pow_succ]
  ring

lemma major {z u : ℝ} (hz : 0 < z) (hs : z < 1/4) (hu : 0 < u) (hh : u < 1)
    (j n : ℕ) : ‖term z u j n‖ ≤ ((j:ℝ)+2)*(1/2:ℝ)^n := by
  induction n generalizing j with
  | zero =>
    simp only [term,P,B,init,Nat.add_zero,pow_zero,one_mul,mul_one,Real.norm_eq_abs]
    split <;> rw [abs_le] <;> constructor <;> linarith
  | succ n ih =>
    rw [term_succ,norm_mul,Real.norm_eq_abs, abs_of_pos (by unfold ratio; positivity)]
    apply le_trans (mul_le_mul_of_nonneg_left (ih (j+1)) (by unfold ratio; positivity))
    unfold ratio
    push_cast
    rw [pow_succ]
    have t : z*(u+j+1) ≤ ((j:ℝ)+2)/2 := by
      nlinarith [mul_nonneg (show 0 ≤ (j:ℝ) by positivity) (show 0 ≤ 1/4-z by linarith)]
    have h := mul_le_mul_of_nonneg_right t (show (0:ℝ) ≤ (1/2:ℝ)^n by positivity)
    rw [show (j:ℝ)+1+2 = j+3 by ring]
    convert h using 1 <;> field_simp

lemma aux_sum {z u : ℝ} (hz : 0 < z) (hs : z < 1/4) (hu : 0 < u) (hh : u < 1)
    (j : ℕ) : Summable (term z u j) ∧ ‖tail z u j‖ ≤ ((j:ℝ)+2)*2 := by
  have a := (hasSum_geometric_of_lt_one (by norm_num : (0:ℝ) ≤ 1/2)
    (by norm_num : (1:ℝ)/2 < 1)).mul_left ((j:ℝ)+2)
  have h : Summable (term z u j) := .of_norm_bounded a.summable (major hz hs hu hh j)
  refine ⟨h, le_trans (norm_tsum_le_tsum_norm h.norm) ?_⟩
  have b := h.norm.tsum_le_tsum (major hz hs hu hh j) a.summable
  rw [a.tsum_eq] at b
  norm_num at b
  exact b

lemma unfold_tail {z u : ℝ} (hz : 0 < z) (hs : z < 1/4) (hu : 0 < u) (hh : u < 1)
    (j : ℕ) : tail z u j = B u j + z * ratio u j * tail z u (j+1) := by
  unfold tail
  rw [(aux_sum hz hs hu hh j).1.tsum_eq_zero_add]
  simp only [term_succ,tsum_mul_left]
  simp [term,P]

def Small (z u : ℕ → ℝ) : Prop :=
  ∀ᶠ i in atTop, 0 < z i ∧ z i < 1/4 ∧ 0 < u i ∧ u i < 1

lemma tail_lim {z u : ℕ → ℝ} (hz : Tendsto z atTop (𝓝 0)) (hu : Tendsto u atTop (𝓝 0))
    (hs : Small z u) (j : ℕ) :
    Tendsto (fun i => tail (z i) (u i) j) atTop (𝓝 (init j)) := by
  have hb : Tendsto (fun i => B (u i) j) atTop (𝓝 (init j)) := by
    unfold B
    by_cases h : j % 2 = 0
    · simpa [h] using (hu.const_mul 2).const_add (init j)
    · simp [h]
  have hr : Tendsto (fun i => ratio (u i) j) atTop (𝓝 (ratio 0 j)) :=
    ((hu.add_const _).add_const _).div_const _
  have ht : Tendsto (fun i => z i * ratio (u i) j * tail (z i) (u i) (j+1))
      atTop (𝓝 0) := by
    refine squeeze_zero_norm' (a := fun i => ‖z i * ratio (u i) j‖ * ((↑(j+1 : ℕ):ℝ)+2)*2) ?_ ?_
    · filter_upwards [hs] with i h
      rw [norm_mul, mul_assoc]
      exact mul_le_mul_of_nonneg_left (aux_sum h.1 h.2.1 h.2.2.1 h.2.2.2 _).2 (norm_nonneg _)
    · simpa using (((hz.mul hr).norm.mul_const ((↑(j+1 : ℕ):ℝ)+2)).mul_const 2)
  apply (show Tendsto _ _ (𝓝 (init j)) from (add_zero (init j)) ▸ hb.add ht).congr'
  filter_upwards [hs] with i h
  exact (unfold_tail h.1 h.2.1 h.2.2.1 h.2.2.2 j).symm

end
end Threshold
```

### Lift.lean

```lean
import Tails
open Filter Topology
namespace Threshold
noncomputable section
def R (z u : ℝ) : ℕ → ℕ → ℝ
  | 0, j => if j = 0 then u else tail z u j
  | n+1, j => (R z u n j - table n j)/z

def D (z u : ℝ) (n j : ℕ) :=
  ((j:ℝ)+1)*R z u n (j+1) + R z u n 0 * tail z u (j+1) +
  ∑ i ∈ Finset.range n, table i 0 * R z u (n-i) (j+1)

lemma conv_alt (n j : ℕ) : conv table n j =
    ((j:ℝ)+1)*table n (j+1) + table n 0 * table 0 (j+1) +
    ∑ i ∈ Finset.range n, table i 0 * table (n-i) (j+1) := by
  have h := Finset.sum_range_succ' (fun i => table i 0 * table (n-i) (j+1)) n
  rw [Finset.sum_range_succ, Nat.sub_self] at h
  have e : table 0 0 = 0 := by rw [valid.start]; norm_num [init]
  rw [e, zero_mul,add_zero] at h
  unfold conv
  linarith

lemma unfoldR {z : ℝ} (hz : 0 < z) (u : ℝ) (n j : ℕ) :
    z * R z u (n+1) j = R z u n j - table n j := by
  rw [R,mul_div_cancel₀ _ hz.ne']

lemma unfoldD {z : ℝ} (hz : 0 < z) (u : ℝ) (n j : ℕ) :
    z * D z u (n+1) j = D z u n j - conv table n j := by
  have h : z*(∑ i ∈ Finset.range n, table i 0 * R z u (n+1-i) (j+1)) =
      (∑ i ∈ Finset.range n, table i 0 * R z u (n-i) (j+1)) -
      ∑ i ∈ Finset.range n, table i 0 * table (n-i) (j+1) := by
    rw [Finset.mul_sum, ← Finset.sum_sub_distrib]
    apply Finset.sum_congr rfl
    intro i hi
    have := Finset.mem_range.mp hi
    rw [show n+1-i=n-i+1 by omega, mul_left_comm, unfoldR hz, mul_sub]
  unfold D
  rw [Finset.sum_range_succ, show n+1-n=1 by omega, conv_alt]
  have t := unfoldR hz u 0 (j+1)
  rw [show R z u 0 (j+1) = tail z u (j+1) by simp [R]] at t
  linear_combination h + ((j:ℝ)+1)*unfoldR hz u n (j+1) +
    tail z u (j+1)*unfoldR hz u n 0 + table n 0*t

def upd (d : ℕ → ℝ) (j : ℕ) :=
  if j = 0 then -d 0 / 6 else
    (if j % 2 = 0 then 2*(-d 0 / 6) else 0) + d j / ((j:ℝ)+3)

lemma first {z u : ℝ} (hz : 0 < z) (hs : z < 1/4) (hu : 0 < u) (hh : u < 1)
    (eq : (1-z)^(1-u)+(1+z)^(-u)=2-z) (j : ℕ) :
    R z u 1 j = upd (D z u 0) j := by
  have base (k : ℕ) : D z u 0 k = (u+k+1)*tail z u (k+1) := by
    simp [D,R]; ring
  have h := unfold_tail hz hs hu hh 0
  rw [zero_tail hz (by linarith) hu eq] at h
  norm_num [B,init,ratio] at h
  have t : -D z u 0 0 / 6 = u/z := by
    rw [base,eq_div_iff hz.ne']
    push_cast
    linarith
  unfold upd
  rw [t, show R z u 1 j = (R z u 0 j - table 0 j)/z from rfl, valid.start]
  by_cases e : j = 0
  · subst j; simp [R,init]
  rw [if_neg e, show R z u 0 j = tail z u j by simp [R,e],
    unfold_tail hz hs hu hh, base]
  unfold B ratio
  split <;> field_simp <;> ring

lemma lift_step {z u : ℝ} (hz : 0 < z) (hs : z < 1/4) (hu : 0 < u) (hh : u < 1)
    (eq : (1-z)^(1-u)+(1+z)^(-u)=2-z) (n j : ℕ) :
    R z u (n+1) j = upd (D z u n) j := by
  induction n with
  | zero => exact first hz hs hu hh eq j
  | succ n ih =>
    apply mul_left_cancel₀ hz.ne'
    rw [unfoldR hz,ih, valid.step]
    change upd (D z u n) j - upd (conv table n) j = _
    have h (k : ℕ) : D z u n k = z * D z u (n+1) k + conv table n k := by
      rw [unfoldD hz]; ring
    unfold upd
    rw [h 0,h j]
    split_ifs <;> ring

end
end Threshold
```

### Limits.lean

```lean
import Lift
open Filter Topology
namespace Threshold
noncomputable section

def Equation (z u : ℕ → ℝ) := ∀ᶠ i in atTop,
  (1-z i)^(1-u i)+(1+z i)^(-u i)=2-z i

theorem all_orders {z u : ℕ → ℝ} (hz : Tendsto z atTop (𝓝 0)) (hu : Tendsto u atTop (𝓝 0))
    (hs : Small z u) (he : Equation z u) (n j : ℕ) :
    Tendsto (fun i => R (z i) (u i) n j) atTop (𝓝 (table n j)) := by
  induction n using Nat.strong_induction_on generalizing j with
  | h n ih =>
    cases n with
    | zero =>
      rw [valid.start]
      by_cases e : j = 0
      · subst j; simpa [R,init] using hu
      · simpa [R,e] using tail_lim hz hu hs j
    | succ m =>
      have hD (k : ℕ) : Tendsto (fun i => D (z i) (u i) m k) atTop (𝓝 (conv table m k)) := by
        rw [conv_alt,valid.start (k+1)]
        apply Tendsto.add
        · apply Tendsto.add
          · exact (ih m (by omega) (k+1)).const_mul _
          · exact (ih m (by omega) 0).mul (tail_lim hz hu hs (k+1))
        · apply tendsto_finsetSum
          intro a _
          exact (ih (m-a) (by omega) (k+1)).const_mul _
      rw [valid.step]
      change Tendsto _ _ (𝓝 (upd (conv table m) j))
      have hd : Tendsto (fun i => upd (D (z i) (u i) m) j) atTop (𝓝 (upd (conv table m) j)) := by
        unfold upd
        split_ifs
        · exact (hD 0).neg.div_const _
        · exact (((hD 0).neg.div_const _).const_mul _).add ((hD j).div_const _)
        · exact tendsto_const_nhds.add ((hD j).div_const _)
      apply hd.congr'
      filter_upwards [hs,he] with i h e
      exact (lift_step h.1 h.2.1 h.2.2.1 h.2.2.2 e m j).symm

def remainder (z u : ℝ) (a : ℕ → ℝ) (n : ℕ) :=
  (u - ∑ k ∈ Finset.range n, a k * z^k)/z^n

lemma residual {z : ℝ} (hz : 0 < z) (u : ℝ) (n : ℕ) :
    remainder z u c n = R z u n 0 := by
  induction n with
  | zero => simp [remainder,R]
  | succ n ih =>
    rw [R,← ih, ← show c n = table n 0 from rfl]
    unfold remainder
    rw [Finset.sum_range_succ, pow_succ]
    field_simp
    ring

theorem asymptotic {z u : ℕ → ℝ} (hz : Tendsto z atTop (𝓝 0)) (hu : Tendsto u atTop (𝓝 0))
    (hs : Small z u) (he : Equation z u) (n : ℕ) :
    Tendsto (fun i => remainder (z i) (u i) c n) atTop (𝓝 (c n)) := by
  apply (all_orders hz hu hs he n 0).congr'
  filter_upwards [hs] with i h
  exact (residual h.1 _ _).symm

#print axioms asymptotic
end
end Threshold
```

### Taylor.lean

```lean
import Limits
open Filter Topology
namespace Threshold

theorem analytic_coeff {z u : ℕ → ℝ} (hz : Tendsto z atTop (𝓝 0)) (hu : Tendsto u atTop (𝓝 0))
    (hs : Small z u) (he : Equation z u)
    {g : ℝ → ℝ} {p : FormalMultilinearSeries ℝ ℝ ℝ}
    (hp : HasFPowerSeriesAt g p 0) (hi : ∀ᶠ i in atTop, g (z i) = u i) :
    p.coeff = c := by
  funext n
  induction n using Nat.strong_induction_on with
  | h n ih =>
    obtain ⟨C,hC⟩ := (hp.isBigO_sub_partialSum_pow (n+1)).bound
    have hlim : Tendsto (fun i => remainder (z i) (u i) c n - p.coeff n) atTop (𝓝 0) := by
      refine squeeze_zero_norm' (a := fun i => C*z i) ?_ (by simpa using hz.const_mul C)
      filter_upwards [hs, hi, hz.eventually hC] with i h e b
      have ht : p.partialSum (n+1) (z i) =
          (∑ k ∈ Finset.range n, c k * z i ^ k) + p.coeff n * z i ^ n := by
        simp only [FormalMultilinearSeries.partialSum, Finset.sum_range_succ,
          FormalMultilinearSeries.apply_eq_prod_smul_coeff, Finset.prod_const,
          Finset.card_univ,Fintype.card_fin, smul_eq_mul]
        congr 1
        · apply Finset.sum_congr rfl
          intro k hk
          rw [ih k (Finset.mem_range.mp hk),mul_comm]
        · ring
      have hpos := h.1
      simp only [zero_add,e,ht,Real.norm_eq_abs,abs_of_pos hpos,
        abs_of_pos (pow_pos hpos (n+1))] at b
      unfold remainder
      rw [div_sub' (pow_ne_zero n hpos.ne'), norm_div, Real.norm_eq_abs,
        Real.norm_eq_abs,abs_of_pos (pow_pos hpos n),div_le_iff₀ (pow_pos hpos n)]
      rw [sub_sub, mul_comm (z i ^ n), mul_assoc C, ← pow_succ']
      exact b
    have hl := hlim.add_const (p.coeff n)
    simp only [sub_add_cancel, zero_add] at hl
    exact tendsto_nhds_unique hl (asymptotic hz hu hs he n)

#print axioms analytic_coeff
end Threshold
```

### Actual.lean

```lean
import Taylor
import Sharp
import Base
open Filter Topology Bio.luria_delbruck_dsd_threshold
namespace Threshold
noncomputable section

def zeta (i : ℕ) : ℝ := 1 / ((i:ℝ)+2)

theorem zm : Tendsto zeta atTop (𝓝 0) := by
  have h := tendsto_inv_atTop_zero.comp (Filter.tendsto_atTop_add_const_right _ (2 : ℝ)
    tendsto_natCast_atTop_atTop)
  unfold zeta
  simpa only [Function.comp_def,one_div] using h

theorem little : Small zeta gammaSeq := by
  filter_upwards [zm.eventually (gt_mem_nhds (by norm_num : (0:ℝ)<1/4))] with i h
  exact ⟨by unfold zeta; positivity, h,gammaSeq_pos i,gammaSeq_lt_one i⟩

lemma change_variable (m g : ℝ) (hm : 1 < m)
    (h : psi g (m-1) = psi g m) :
    (1-1/m)^(1-g)+(1+1/m)^(-g)=2-1/m := by
  have a : 0 < m := by linarith
  have b : 0 < m-1 := by linarith
  have d : 0 < m+1 := by linarith
  have t : 0 < m^(-g) := Real.rpow_pos_of_pos a _
  unfold psi at h
  rw [sub_add_cancel] at h
  rw [show 1-1/m=(m-1)/m by field_simp,
      show 1+1/m=(m+1)/m by field_simp,
      Real.div_rpow b.le a.le,Real.div_rpow d.le a.le,
      show 1-g=(-g)+1 by ring,Real.rpow_add_one b.ne',Real.rpow_add_one a.ne']
  field_simp
  linarith

theorem true_eq : Equation zeta gammaSeq := by
  apply Eventually.of_forall
  intro i
  apply change_variable _ _ (by linarith [Nat.cast_nonneg (α:=ℝ) i])
  have h := gammaSeq_root i
  push_cast at h
  rwa [show (i:ℝ)+2-1=i+1 by ring]

theorem actual_limit (n : ℕ) :
    Tendsto (fun i => remainder (zeta i) (gammaSeq i) c n) atTop (𝓝 (c n)) :=
  asymptotic zm gammaSeq_tendsto_zero little true_eq n

theorem actual_taylor {g : ℝ → ℝ} {p : FormalMultilinearSeries ℝ ℝ ℝ}
    (hp : HasFPowerSeriesAt g p 0) (hi : ∀ᶠ i in atTop, g (zeta i) = gammaSeq i) :
    p.coeff = c :=
  analytic_coeff zm gammaSeq_tendsto_zero little true_eq hp hi

theorem exact_limit8 :
    Tendsto (fun i => remainder (zeta i) (gammaSeq i) c 8) atTop (𝓝 (1051/226800)) := by
  rw [← exact8]; exact actual_limit 8

theorem taylor_sharp32 {g : ℝ → ℝ} {p : FormalMultilinearSeries ℝ ℝ ℝ}
    (hp : HasFPowerSeriesAt g p 0) (hi : ∀ᶠ i in atTop, g (zeta i) = gammaSeq i)
    (n : ℕ) (hn : 0 < n) (hm : n ≤ 32) :
    K ≤ W p.coeff n ∧ (W p.coeff n = K ↔ n = 8) := by
  rw [actual_taylor hp hi]
  exact finite_min is_root hn hm

#print axioms actual_limit
#print axioms actual_taylor
#print axioms exact_limit8
#print axioms taylor_sharp32
end
end Threshold
```

### Major.lean

```lean
import Lift
namespace Threshold
noncomputable section

def rawM : ℕ → ℝ
  | 0 => 2
  | n+1 => 6 * (rawM n + ∑ i ∈ Finset.range n, rawM (min i n) * rawM (n-i))
termination_by n => n
decreasing_by all_goals omega
abbrev M := rawM
lemma mstep (n : ℕ) : M (n+1) = 6 * (M n + ∑ i ∈ Finset.range n, M i * M (n-i)) := by
  unfold M
  rw [rawM]
  congr 2
  apply Finset.sum_congr rfl
  intro i hi
  rw [min_eq_left (Finset.mem_range.mp hi).le]

lemma mp (n : ℕ) : 0 ≤ M n := by
  induction n using Nat.strong_induction_on with
  | h n ih =>
    cases n with
    | zero => rw [M,rawM]; norm_num
    | succ n =>
      rw [mstep]
      apply mul_nonneg (by norm_num)
      apply add_nonneg (ih n (by omega))
      apply Finset.sum_nonneg
      intro i hi
      have := Finset.mem_range.mp hi
      exact mul_nonneg (ih i (by omega)) (ih _ (by omega))

def w (n : ℕ) := M n * (1/64:ℝ)^n
lemma wp (n : ℕ) : 0 ≤ w n := mul_nonneg (mp _) (by positivity)
def S (m : ℕ) := ∑ i ∈ Finset.range m, w i

lemma wstep (n : ℕ) :
    w (n+1) = 6/64 * (w n + ∑ i ∈ Finset.range n, w i * w (n-i)) := by
  unfold w
  rw [mstep, pow_succ,show (∑ i ∈ Finset.range n, M i * (1/64:ℝ)^i * (M (n-i) * (1/64:ℝ)^(n-i))) =
    (∑ i ∈ Finset.range n, M i * M (n-i)) * (1/64:ℝ)^n from ?_]
  · ring
  rw [Finset.sum_mul]
  apply Finset.sum_congr rfl
  intro i hi
  have h := Finset.mem_range.mp hi
  rw [mul_mul_mul_comm,←pow_add, Nat.add_sub_of_le h.le]

lemma tri (m : ℕ) :
    (∑ n ∈ Finset.range m, ∑ i ∈ Finset.range n, w i * w (n-i)) ≤ S m * S m := by
  let a (n i : ℕ) := if i ≤ n then w i * w (n-i) else 0
  calc
    _ ≤ ∑ n ∈ Finset.range m, ∑ i ∈ Finset.range m, a n i := by
      apply Finset.sum_le_sum
      intro n hn
      calc
        _ = ∑ i ∈ Finset.range n, a n i := by
          apply Finset.sum_congr rfl
          intro i hi
          exact (if_pos (Finset.mem_range.mp hi).le).symm
        _ ≤ _ := by
          apply Finset.sum_le_sum_of_subset_of_nonneg
            (Finset.range_mono (Finset.mem_range.mp hn).le)
          intro i _ _
          unfold a
          split
          · exact mul_nonneg (wp _) (wp _)
          · exact le_rfl
    _ ≤ _ := by
      rw [Finset.sum_comm,show S m * S m = ∑ i ∈ Finset.range m, w i * S m from
        Finset.sum_mul _ _ _]
      apply Finset.sum_le_sum
      intro i hi
      have h := (Finset.mem_range.mp hi).le
      conv_lhs => rw [←Nat.add_sub_of_le h, Finset.sum_range_add]
      rw [Finset.sum_eq_zero (fun j hj => if_neg (not_le.mpr (Finset.mem_range.mp hj))),
        zero_add]
      simp only [a, Nat.le_add_right, if_true, Nat.add_sub_cancel_left, ←Finset.mul_sum]
      apply mul_le_mul_of_nonneg_left _ (wp _)
      exact Finset.sum_le_sum_of_subset_of_nonneg (Finset.range_mono (Nat.sub_le m i))
        (fun k _ _ => wp k)

lemma sum_bound (m : ℕ) : S m ≤ 4 := by
  induction m with
  | zero => simp [S]
  | succ m ih =>
    have hs : 0 ≤ S m := Finset.sum_nonneg (fun k _ => wp k)
    have h : S (m+1) = 6/64 * (S m +
        ∑ n ∈ Finset.range m, ∑ i ∈ Finset.range n, w i * w (n-i)) + 2 := by
      unfold S
      rw [Finset.sum_range_succ']
      simp only [wstep,←Finset.mul_sum,Finset.sum_add_distrib]
      rw [show w 0 = 2 by simp [w,M,rawM]]
    rw [h]
    nlinarith [tri m]

lemma mb (n : ℕ) : M n * (1/64:ℝ)^n ≤ 4 :=
  le_trans (Finset.single_le_sum (f:=w) (fun i _ => wp i)
    (Finset.mem_range.mpr (Nat.lt_succ_self n))) (sum_bound (n+1))
end
end Threshold
```

### Est.lean

```lean
import Major
namespace Threshold
noncomputable section

def Good (a : ℕ → ℕ → ℝ) (n : ℕ) := ∀ j, |a n j| ≤ ((j:ℝ)+2)*M n

lemma update_bound (n : ℕ) (a : ℕ → ℕ → ℝ) (d : ℕ → ℝ)
    (ha : ∀ k ≤ n, Good a k)
    (ht : ∀ k ≤ n, Good table k)
    (he : ∀ j, d j = ((j:ℝ)+1)*a n (j+1) + a n 0 * a 0 (j+1) +
      ∑ i ∈ Finset.range n, table i 0 * a (n-i) (j+1))
    (j : ℕ) : |upd d j| ≤ ((j:ℝ)+2)*M (n+1) := by
  let L := ∑ i ∈ Finset.range n, M i * M (n-i)
  have lp : 0 ≤ L := Finset.sum_nonneg fun _ _ => mul_nonneg (mp _) (mp _)
  have hp := mp n
  have h (k : ℕ) : |d k| ≤ ((k:ℝ)+3)*(((k:ℝ)+5)*M n+2*L) := by
    rw [he]
    have hs : |∑ i ∈ Finset.range n, table i 0 * a (n-i) (k+1)| ≤
        2*((k:ℝ)+3)*L := by
      refine (Finset.abs_sum_le_sum_abs _ _).trans ?_
      unfold L
      rw [Finset.mul_sum]
      apply Finset.sum_le_sum
      intro i hi
      rw [abs_mul]
      apply (mul_le_mul (ht i (Finset.mem_range.mp hi).le 0)
        (ha _ (Nat.sub_le n i) (k+1)) (abs_nonneg _) (by have := mp i; positivity)).trans
      push_cast
      exact le_of_eq (by ring)
    have h1 := mul_le_mul_of_nonneg_left (ha n le_rfl (k+1))
      (by positivity : 0 ≤ (k:ℝ)+1)
    have h2 := mul_le_mul (ha n le_rfl 0) (ha 0 (Nat.zero_le n) (k+1))
      (abs_nonneg _) (by positivity)
    rw [show M 0 = 2 by rw [M,rawM]] at h2
    push_cast at h1 h2
    refine (abs_add_le _ _).trans (le_trans (add_le_add (abs_add_le _ _) hs) ?_)
    rw [abs_mul, abs_of_pos (by positivity : 0 < (k:ℝ)+1), abs_mul]
    linarith
  have h0 : |-d 0 / 6| ≤ (5*M n+2*L)/2 := by
    rw [abs_div,abs_neg,abs_of_pos (by norm_num : (0:ℝ)<6)]
    have := h 0
    norm_num at this
    linarith
  have hd : |d j / ((j:ℝ)+3)| ≤ ((j:ℝ)+5)*M n+2*L := by
    rw [abs_div,abs_of_pos (by positivity : 0 < (j:ℝ)+3), div_le_iff₀ (by positivity),mul_comm]
    exact h j
  rw [mstep]
  change |upd d j| ≤ ((j:ℝ)+2)*(6*(M n+L))
  have h3 := mul_nonneg (Nat.cast_nonneg (α:=ℝ) j) hp
  have h4 := mul_nonneg (Nat.cast_nonneg (α:=ℝ) j) lp
  unfold upd
  split
  · linarith
  · refine (abs_add_le _ _).trans ?_
    split
    · rw [abs_mul,abs_of_pos (by norm_num : (0:ℝ)<2)]
      linarith
    · rw [abs_zero]; linarith

lemma board (n : ℕ) : Good table n := by
  induction n using Nat.strong_induction_on with
  | h n ih =>
    intro j
    cases n with
    | zero =>
      rw [valid.start,show M 0 = 2 by rw [M,rawM]]
      unfold init
      split <;> rw [abs_le] <;> constructor <;> linarith
    | succ m =>
      rw [valid.step]
      have t := fun k (hk : k ≤ m) => ih k (Nat.lt_succ_of_le hk)
      exact update_bound m table (conv table m) t t (conv_alt m) j

lemma rest {z u : ℝ} (hz : 0 < z) (hs : z < 1/4) (hu : 0 < u) (hh : u < 1)
    (eq : (1-z)^(1-u)+(1+z)^(-u)=2-z) (n : ℕ) : Good (R z u) n := by
  induction n using Nat.strong_induction_on with
  | h n ih =>
    intro j
    cases n with
    | zero =>
      rw [R,show M 0 = 2 by rw [M,rawM]]
      split
      · rw [abs_of_pos hu]; linarith
      · exact (Real.norm_eq_abs _).symm.trans_le (aux_sum hz hs hu hh j).2
    | succ m =>
      rw [lift_step hz hs hu hh eq]
      apply update_bound m (R z u) _ (fun k hk => ih k (Nat.lt_succ_of_le hk))
        (fun k _ => board k)
      intro k
      simp [D,R]
end
end Threshold
```

### Existence.lean

```lean
import Actual
import Est
open Filter Topology Bio.luria_delbruck_dsd_threshold
open scoped NNReal ENNReal
namespace Threshold
noncomputable section
def series : FormalMultilinearSeries ℝ ℝ ℝ := FormalMultilinearSeries.ofScalars ℝ c
def rad : ℝ≥0 := ⟨1/64, by norm_num⟩

theorem radius_bound : (rad : ℝ≥0∞) ≤ series.radius := by
  apply series.le_radius_of_bound 8
  intro n
  unfold series
  rw [FormalMultilinearSeries.ofScalars_norm, Real.norm_eq_abs]
  have h := mul_le_mul_of_nonneg_right (board n 0)
    (show (0:ℝ) ≤ (1/64:ℝ)^n by positivity)
  change |table n 0| * (1/64:ℝ)^n ≤ 8
  push_cast at h
  linarith [mb n]

lemma positive_radius : 0 < series.radius := lt_of_lt_of_le
  (ENNReal.coe_pos.mpr (show 0 < rad by change (0:ℝ) < 1/64; norm_num)) radius_bound

theorem truncation {z u : ℝ} (hz : 0 < z) (hs : z < 1/4) (hu : 0 < u) (hh : u < 1)
    (eq : (1-z)^(1-u)+(1+z)^(-u)=2-z) (n : ℕ) :
    |u - ∑ k ∈ Finset.range n, c k*z^k| ≤ 8 * (64*z)^n := by
  have h := rest hz hs hu hh eq n 0
  rw [← residual hz u n] at h
  unfold remainder at h
  rw [abs_div,abs_of_pos (pow_pos hz n),div_le_iff₀ (pow_pos hz n)] at h
  push_cast at h
  have t := mb n
  rw [one_div,inv_pow,←div_eq_mul_inv, div_le_iff₀ (by positivity)] at t
  rw [mul_pow]
  linarith [mul_le_mul_of_nonneg_right t (pow_pos hz n).le]

theorem matches_eq {z u : ℝ} (hz : 0 < z) (hs : z < 1/64) (hu : 0 < u) (hh : u < 1)
    (eq : (1-z)^(1-u)+(1+z)^(-u)=2-z) : series.sum z = u := by
  have hz' : z ∈ Metric.eball 0 series.radius := by
    apply Metric.eball_subset_eball radius_bound
    rw [ENNReal.coe_nnreal_eq,Metric.eball_ofReal,Metric.mem_ball,dist_zero_right,
      Real.norm_eq_abs,abs_of_pos hz]
    exact hs
  have h := (series.hasSum hz').tendsto_sum_nat
  simp only [series,FormalMultilinearSeries.ofScalars_apply_eq, smul_eq_mul] at h
  refine tendsto_nhds_unique h ?_
  rw [tendsto_iff_norm_sub_tendsto_zero]
  have hpow := tendsto_pow_atTop_nhds_zero_of_lt_one (by positivity : 0 ≤ 64*z)
    (by linarith : 64*z < 1)
  refine squeeze_zero (fun _ => norm_nonneg _) ?_
    (show Tendsto (fun n : ℕ => 8*(64*z)^n) atTop (𝓝 0) by simpa using hpow.const_mul 8)
  intro n
  rw [Real.norm_eq_abs,abs_sub_comm]
  exact truncation hz (by linarith) hu hh eq n

theorem interpolate (i : ℕ) (hi : 63 ≤ i) :
    series.sum (zeta i) = gammaSeq i := by
  have hz : 0 < zeta i := by unfold zeta; positivity
  have hs : zeta i < 1/64 := by
    unfold zeta
    apply one_div_lt_one_div_of_lt (by norm_num)
    linarith [show (63:ℝ) ≤ i by exact_mod_cast hi]
  apply matches_eq hz hs (gammaSeq_pos i) (gammaSeq_lt_one i)
  apply change_variable _ _ (by linarith [Nat.cast_nonneg (α:=ℝ) i])
  have h := gammaSeq_root i
  push_cast at h
  rwa [show (i:ℝ)+2-1=i+1 by ring]

theorem existence :
    ∃ g : ℝ → ℝ, HasFPowerSeriesAt g series 0 ∧
      (∀ i : ℕ, 63 ≤ i → g (zeta i) = gammaSeq i) ∧
      (∀ n : ℕ, 0 < n → n ≤ 32 → K ≤ W series.coeff n ∧
        (W series.coeff n = K ↔ n = 8)) := by
  have hp := (series.hasFPowerSeriesOnBall positive_radius).hasFPowerSeriesAt
  exact ⟨series.sum,hp,interpolate,taylor_sharp32 hp
    ((eventually_ge_atTop 63).mono fun i hi => interpolate i hi)⟩

#print axioms radius_bound
#print axioms truncation
#print axioms matches_eq
#print axioms interpolate
#print axioms existence
end
end Threshold
```

### Branch.lean

```lean
import Existence
import Mathlib.Analysis.Analytic.IsolatedZeros
open Filter Topology Bio.luria_delbruck_dsd_threshold
namespace Threshold
noncomputable section

def I := Set.Ioo (-(1/64:ℝ)) (1/64)
def G := series.sum

lemma accumulation {f g : ℝ → ℝ} (h : ∀ᶠ i in atTop, f (zeta i) = g (zeta i)) :
    ∃ᶠ x in 𝓝[≠] (0:ℝ), f x = g x := by
  have t : Tendsto zeta atTop (𝓝[≠] (0:ℝ)) :=
    tendsto_nhdsWithin_iff.mpr ⟨zm,Eventually.of_forall fun i =>
      show zeta i ≠ 0 from ne_of_gt (by unfold zeta; positivity)⟩
  intro hn
  obtain ⟨i,hi,hne⟩ := (h.and (t.eventually hn)).exists
  exact hne hi

theorem is_analytic : AnalyticOnNhd ℝ G I := by
  intro x hx
  apply (series.hasFPowerSeriesOnBall positive_radius).analyticOnNhd
  apply Metric.eball_subset_eball radius_bound
  rw [ENNReal.coe_nnreal_eq,Metric.eball_ofReal,Metric.mem_ball,dist_zero_right,
    Real.norm_eq_abs,abs_lt]
  exact hx

theorem branch_unique {g : ℝ → ℝ} (ha : AnalyticOnNhd ℝ g I)
    (hi : ∀ᶠ i in atTop, g (zeta i) = gammaSeq i) : Set.EqOn g G I := by
  apply ha.eqOn_of_preconnected_of_frequently_eq is_analytic isPreconnected_Ioo
    (show (0:ℝ) ∈ I by norm_num [I]) (accumulation ?_)
  filter_upwards [hi,eventually_ge_atTop 63] with i h h'
  exact h.trans (interpolate i h').symm

lemma pow_an {x : ℝ} {f g : ℝ → ℝ} (hf : AnalyticAt ℝ f x) (hg : AnalyticAt ℝ g x)
    (hp : 0 < f x) : AnalyticAt ℝ (fun t => f t ^ g t) x := by
  apply (((hf.log hp).mul hg).rexp).congr
  filter_upwards [hf.continuousAt.eventually (lt_mem_nhds hp)] with t ht
  exact (Real.rpow_def_of_pos ht _).symm

theorem branch_equation {x : ℝ} (hx : x ∈ I) :
    (1-x)^(1-G x)+(1+x)^(-G x) = 2-x := by
  let L : ℝ → ℝ := fun z => (1-z)^(1-G z)+(1+z)^(-G z)
  let U : ℝ → ℝ := fun z => 2-z
  have a : AnalyticOnNhd ℝ L I := by
    intro y hy
    have hg := is_analytic y hy
    have h1 : AnalyticAt ℝ (fun z : ℝ => 1-z) y := analyticAt_const.sub analyticAt_id
    have h2 : AnalyticAt ℝ (fun z : ℝ => 1+z) y := analyticAt_const.add analyticAt_id
    exact (pow_an h1 (analyticAt_const.sub hg) (by linarith [hy.2])).add
      (pow_an h2 hg.neg (by linarith [hy.1]))
  have b : AnalyticOnNhd ℝ U I := fun _ _ => analyticAt_const.sub analyticAt_id
  have hh : ∀ᶠ i in atTop, L (zeta i) = U (zeta i) := by
    filter_upwards [true_eq,eventually_ge_atTop 63] with i hi ht
    unfold L G U
    rw [interpolate i ht]
    exact hi
  exact a.eqOn_of_preconnected_of_frequently_eq b isPreconnected_Ioo
    (show (0:ℝ) ∈ I by norm_num [I]) (accumulation hh) hx

theorem initial : G 0 = 0 ∧ HasDerivAt G (1/2) 0 := by
  have h := (series.hasFPowerSeriesOnBall positive_radius).hasFPowerSeriesAt
  have h0 : series.coeff 0 = 0 := by
    rw [series,FormalMultilinearSeries.coeff_ofScalars]
    exact is_root.1
  have h1 : series.coeff 1 = 1/2 := by
    rw [series,FormalMultilinearSeries.coeff_ofScalars]
    exact t1_0
  constructor
  · exact (h.coeff_zero (fun _ => 1)).symm.trans h0
  · rw [←h1]
    exact h.hasDerivAt

#print axioms branch_equation
#print axioms branch_unique
#print axioms initial
end
end Threshold
```

### Application.lean

```lean
import Branch
open Filter Topology Bio.luria_delbruck_dsd_threshold
namespace Threshold
noncomputable section

def approxAt (i n : ℕ) := ∑ k ∈ Finset.range n, c k * zeta i ^ k

theorem one_sided (n : ℕ) (hn : 0 < n) (hm : n ≤ 32) :
    ∀ᶠ i in atTop, approxAt i n < gammaSeq i ∧
      gammaSeq i < approxAt i n + 2 * c n * zeta i ^ n := by
  have hc := (finite_bound is_root hn hm).1
  have h := actual_limit n
  filter_upwards [h.eventually (lt_mem_nhds hc),
    h.eventually (gt_mem_nhds (show c n < 2*c n by linarith))] with i hi hj
  have hp : 0 < zeta i ^ n := pow_pos (by unfold zeta; positivity) _
  change 0 < (gammaSeq i - approxAt i n) / zeta i ^ n at hi
  change (gammaSeq i - approxAt i n) / zeta i ^ n < 2 * c n at hj
  rw [lt_div_iff₀ hp] at hi
  rw [div_lt_iff₀ hp] at hj
  constructor <;> linarith

theorem uniform32 (i : ℕ) (hi : 126 ≤ i) :
    |gammaSeq i - approxAt i 32| ≤ 1 / (536870912:ℝ) := by
  have hz : 0 < zeta i := by unfold zeta; positivity
  have hs : zeta i ≤ 1/128 := by
    unfold zeta
    apply one_div_le_one_div_of_le (by norm_num)
    linarith [show (126:ℝ) ≤ i by exact_mod_cast hi]
  have he : (1-zeta i)^(1-gammaSeq i)+(1+zeta i)^(-gammaSeq i) = 2-zeta i := by
    apply change_variable _ _ (by linarith [Nat.cast_nonneg (α:=ℝ) i])
    have h := gammaSeq_root i
    push_cast at h
    rwa [show (i:ℝ)+2-1=i+1 by ring]
  apply le_trans (truncation hz (by linarith) (gammaSeq_pos i) (gammaSeq_lt_one i) he 32)
  have hb := pow_le_pow_left₀ (by positivity : 0 ≤ 64*zeta i)
    (show 64*zeta i ≤ 1/2 by linarith) 32
  linarith

#print axioms one_sided
#print axioms uniform32
end
end Threshold
```

### Audit.lean

```lean
import Application
import Branch
import Sharp
#print axioms Threshold.valid
#print axioms Threshold.root_iff
#print axioms Threshold.exact8
#print axioms Threshold.attains
#print axioms Threshold.strict_small
#print axioms Threshold.upper_for_any_constant
#print axioms Threshold.finite_min
#print axioms Threshold.finite_bound
#print axioms Threshold.tail_step
#print axioms Threshold.combine
#check Threshold.finite_min
#check Threshold.upper_for_any_constant
#check Threshold.combine
#print axioms Threshold.zero_tail
#print axioms Threshold.actual_limit
#print axioms Threshold.actual_taylor
#print axioms Threshold.exact_limit8
#print axioms Threshold.taylor_sharp32
#print axioms Threshold.radius_bound
#print axioms Threshold.truncation
#print axioms Threshold.interpolate
#print axioms Threshold.existence
#print axioms Threshold.branch_equation
#print axioms Threshold.branch_unique
#print axioms Threshold.initial
#check Threshold.actual_limit
#check Threshold.actual_taylor
#check Threshold.truncation
#check Threshold.existence
#check Threshold.branch_equation
#check Threshold.branch_unique
#print axioms Threshold.one_sided
#print axioms Threshold.uniform32
#check Threshold.one_sided
#check Threshold.uniform32
```

### gen.py

```python
from fractions import Fraction as F
import sys
N=int(sys.argv[1])
A={}
def fmt(x):return f'({x.numerator} / {x.denominator} : ℝ)'
print('''import Series
namespace Threshold
set_option maxHeartbeats 2000000
''')
for n in range(N+1):
 for j in range(N-n+1):
    def conv(k):
        return (k+1)*A[n-1,k+1]+sum(A[i,0]*A[n-1-i,k+1] for i in range(1,n))
    if n==0:x=F(j if j%2==0 else -j-2)
    elif j==0:x=-conv(0)/6
    else:x=(2*A[n,0] if j%2==0 else 0)+conv(j)/(j+3)
    A[n,j]=x
    print(f'theorem t{n}_{j} : table {n} {j} = {fmt(x)} := by')
    if n==0: print('  rw [valid.start]; norm_num [init]')
    else:
        deps=[f't{i}_{k+1}' for k in set([0,j]) for i in range(n)]+[f't{i}_0' for i in range(1,n)]
        print(f'  rw [show table {n} {j} = next table {n-1} {j} from valid.step {n-1} {j}]')
        print('  norm_num [next, conv, Finset.sum_range_succ, '+', '.join(deps)+']')
print('end Threshold')
print('namespace Threshold')
for n in range(1,N+1):
 if n==8:continue
 for q in range(1,201):
    p=next(k for k in range(1,5*q+1) if 9**k>(n+1)**q)-1
    if n*A[n,0]*p*p>F(1051,28350)*q*q:break
 else:raise ValueError(n)
 print(f'''theorem bound_{n} : K < W c {n} := by
  apply compare {n} {p} {q} {fmt(A[n,0])} t{n}_0 <;> norm_num''')
print('''theorem exact8 : c 8 = (1051:ℝ)/226800 := t8_0
theorem attains : W c 8 = K := by
  unfold W K
  rw [exact8]
  norm_num
''')
print(f'''theorem strict_small (n : ℕ) (hp : 0 < n) (hn : n ≤ {N}) (hne : n ≠ 8) :
    K < W c n := by''')
for n in range(1,N+1):
 if n!=8: print(f'  by_cases h{n} : n = {n}\n  · subst n; exact bound_{n}')
print('  omega\n#print axioms exact8\n#print axioms strict_small\n#print axioms attains\nend Threshold')
```

### build.py

```python
"""Rebuild the local Lean audit file from the two public PRs or cached JSON."""
from pathlib import Path
import hashlib, json, sys, urllib.request
def fetch(i,key,expected):
    if len(sys.argv)==3:
        raw=Path(sys.argv[1 if i==4 else 2]).read_bytes()
    else:
        url=f'https://api.github.com/repos/lefttosolve-bio/left-to-solve-biology/pulls/{i}/files'
        raw=urllib.request.urlopen(url,timeout=60).read()
    patch=next(x['patch'] for x in json.loads(raw) if x['filename'].startswith(key))
    code=''.join(l[1:]+'\n' for l in patch.splitlines()[1:])
    if hashlib.sha256(code.encode()).hexdigest()!=expected:
        raise ValueError(f'PR {i}: unexpected content')
    return code
s=fetch(4,'Statements/','b9779ab6dd33c4d569e79fb28bfb3ac6f1c51d5f7bd640ed9212628ee7aa9cae')
p=fetch(6,'proofs/','3ff08e42553f0a355f7ee195ce30e54e86d88321a285cf0ab266bb36d22e8415')
ns='Bio.luria_delbruck_dsd_threshold'
imports='''import Mathlib.Analysis.SpecialFunctions.Pow.Deriv
import Mathlib.Analysis.SpecialFunctions.Log.Deriv
import Mathlib.Analysis.Calculus.Deriv.MeanValue
import Mathlib.Analysis.Calculus.LocalExtr.Rolle
import Mathlib.Analysis.Convex.SpecificFunctions.Basic
import Mathlib.Tactic.FunProp
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring
import Mathlib.Tactic.GCongr
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.LinearCombination
'''
target=s.split('theorem statement :')[1].split(':= by')[0]
base=imports+s.split('import Mathlib\n')[1].split('theorem statement :')[0]
base+=p.split('namespace '+ns)[1].split('theorem proof :')[0]
base+='theorem audited :'+target+':= statement_proof_body\n#print axioms audited\nend '+ns+'\n'
if 'sorry' in base: raise ValueError('unexpected hole')
Path('Base.lean').write_text(base)
```
