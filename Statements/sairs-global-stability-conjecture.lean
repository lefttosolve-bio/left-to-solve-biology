import Mathlib.Analysis.Calculus.Deriv.Basic
import Mathlib.Topology.Order.Real
/-!
Ottaviano, Sensi and Sottile, Conjecture 15 (arXiv:2109.05122), system (1).
https://lefttosolve.com/biology/p/sairs-global-stability-conjecture

We use the relative interior of the four-compartment unit simplex. Only the
initial condition is required to be interior. A forward solution is continuous
from time zero and obeys all four differential equations for positive time.
The stability condition uses the maximum of the four absolute errors.

Only μ and α must be strictly positive. The other six rates are nonnegative.
The threshold implies that at least one transmission rate is positive.
The endemic state has positive S, A and I. Its R coordinate
is positive whenever there is a positive flow into R, and may be zero in
the degenerate case of no recovery and no vaccination.
-/
open Filter Topology Set
noncomputable section
namespace Bio.sairs_global_stability_conjecture

structure Rates where
  μ : ℝ
  ν : ℝ
  γ : ℝ
  α : ℝ
  δA : ℝ
  δI : ℝ
  βA : ℝ
  βI : ℝ
  hμ : 0 < μ
  hν : 0 ≤ ν
  hγ : 0 ≤ γ
  hα : 0 < α
  hδA : 0 ≤ δA
  hδI : 0 ≤ δI
  hβA : 0 ≤ βA
  hβI : 0 ≤ βI

namespace Rates

def R0 (q : Rates) : ℝ :=
  (q.βA + q.α*q.βI/(q.δI+q.μ)) * (q.γ+q.μ) /
    ((q.α+q.δA+q.μ)*(q.ν+q.γ+q.μ))

def dS (q : Rates) (S A I R : ℝ) : ℝ := q.μ - (q.βA*A+q.βI*I)*S - (q.μ+q.ν)*S + q.γ*R
def dA (q : Rates) (S A I : ℝ) : ℝ := (q.βA*A+q.βI*I)*S - (q.α+q.δA+q.μ)*A
def dI (q : Rates) (A I : ℝ) : ℝ := q.α*A - (q.δI+q.μ)*I
def dR (q : Rates) (S A I R : ℝ) : ℝ := q.δA*A+q.δI*I+q.ν*S - (q.γ+q.μ)*R

def Interior (s a i r : ℝ) : Prop :=
  0 < s ∧ 0 < a ∧ 0 < i ∧ 0 < r ∧ s+a+i+r = 1

def Endemic (q : Rates) (s a i r : ℝ) : Prop :=
  0 < s ∧ 0 < a ∧ 0 < i ∧ 0 ≤ r ∧ s+a+i+r = 1 ∧
  q.dS s a i r = 0 ∧ q.dA s a i = 0 ∧ q.dI a i = 0 ∧ q.dR s a i r = 0

structure Forward (q : Rates) (S A I R : ℝ → ℝ) : Prop where
  init : Interior (S 0) (A 0) (I 0) (R 0)
  cS : ContinuousOn S (Ici 0)
  cA : ContinuousOn A (Ici 0)
  cI : ContinuousOn I (Ici 0)
  cR : ContinuousOn R (Ici 0)
  s' : ∀ t : ℝ, 0 < t → HasDerivAt S (q.dS (S t) (A t) (I t) (R t)) t
  a' : ∀ t : ℝ, 0 < t → HasDerivAt A (q.dA (S t) (A t) (I t)) t
  i' : ∀ t : ℝ, 0 < t → HasDerivAt I (q.dI (A t) (I t)) t
  r' : ∀ t : ℝ, 0 < t → HasDerivAt R (q.dR (S t) (A t) (I t) (R t)) t

def Stable (q : Rates) (s a i r : ℝ) : Prop :=
  ∀ ε : ℝ, 0 < ε → ∃ δ : ℝ, 0 < δ ∧ ∀ S A I R : ℝ → ℝ, q.Forward S A I R →
    |S 0-s| < δ ∧ |A 0-a| < δ ∧ |I 0-i| < δ ∧ |R 0-r| < δ →
    ∀ t : ℝ, 0 ≤ t → |S t-s| < ε ∧ |A t-a| < ε ∧ |I t-i| < ε ∧ |R t-r| < ε

def Attracts (q : Rates) (s a i r : ℝ) : Prop :=
  ∀ S A I R : ℝ → ℝ, q.Forward S A I R →
    Tendsto S atTop (𝓝 s) ∧ Tendsto A atTop (𝓝 a) ∧
    Tendsto I atTop (𝓝 i) ∧ Tendsto R atTop (𝓝 r)

end Rates

theorem statement :
    ∀ q : Rates, 1 < q.R0 →
      (∀ x y z u : ℝ, Rates.Interior x y z u →
        ∃ S A I R : ℝ → ℝ, S 0 = x ∧ A 0 = y ∧ I 0 = z ∧ R 0 = u ∧ q.Forward S A I R) ∧
      (∀ S A I R : ℝ → ℝ, q.Forward S A I R →
        ∀ t : ℝ, 0 ≤ t → Rates.Interior (S t) (A t) (I t) (R t)) ∧
      ∃ s a i r : ℝ,
      q.Endemic s a i r ∧
      (∀ x y z u : ℝ, q.Endemic x y z u → x = s ∧ y = a ∧ z = i ∧ u = r) ∧
      (0 < q.δA + q.δI + q.ν → 0 < r) ∧
      q.Stable s a i r ∧ q.Attracts s a i r := by
  sorry

end Bio.sairs_global_stability_conjecture
end
