# Supplement to the rank-swap saving proof

The accompanying README proves two inequalities for horizontal paths in nondecreasing rank order. The Python check below covers the first three ranks of every odd construction. The Lean proof covers any number of subsequent two-rank blocks, including the blocks that form the entire even construction. The final section gives an independent, unrestricted breadth-first search for the nine-leaf example.

## The first three ranks of the odd construction

For $n=2k+5$ with $k\ge 2$, let $c$ be the number of moves through phase 3. At that boundary, let $f$ count leaves outside the three cherries whose parents differ from their source parents. Set $z=[p(3)\ne 7]$ and let $L_1$ indicate that **both** ranks 4 and 5 already have their target children. The claim in (2) is

$$
c\ge 5+f+z+L_1.
$$

### Why a finite check covers every size

Record the phase $v\in\{1,2,3\}$ and the two child slots at each of ranks $1,2,3,4,5,7$. Sort each pair. The initial pairs read `AA BB CC 23 XX .1`. Digits name internal ranks, the letters A, B, C distinguish the three cherries, X denotes either leaf of $X_1$, and a dot denotes any other leaf. The first three target pairs are `BB CC AA`. Advance past a phase only when the pairs through that phase agree with the target. Higher moves preserve those child sets.

Pool all unlisted parents, including rank 6. The pool contains any missing copies of the named symbols and allows arbitrarily many dots. This can give the search extra choices. Every real move is still represented, since the only internal vertices that can change parent during these phases have ranks at most 3.

For a move at $v$, choose a child $x$ to promote and a graft site $y$ of rank below $v$ with parent $j>v$. In the three old slots replace $v$ by $x$, $x$ by $y$, and $y$ by $v$ simultaneously. Ignore writes to the pool and sort the pairs again. If the two upper slots share a parent, they remain distinct slots.

### A local certificate

Give weight zero to a graft of X from 5 or of a dot from 7 or the pool. All other moves have weight one. Every displaced outside leaf must first have been grafted from its original parent, since that parent lies above phase 3. These $f$ distinct grafts all have weight zero. Further discounts are harmless, so the total weight satisfies $W\le c-f$.

Let $\Phi$ count A, B and C leaves whose parents exceed their respective target ranks 3, 1 and 2. Charge a move $s\to t$ of weight $w$ the amount

$$
a=w+\Phi(t)-\Phi(s).
$$

Promotion cannot decrease $\Phi$. A graft can decrease it by at most one, and only when its weight is one. Thus every charge is nonnegative. Phase advances cost zero. Since $\Phi$ starts at 4 and ends at 0, the total charge is $W-4$.

The generator in `run.py` uses parent ranks to propose an in-memory table of values $d\in\{0,1,2\}$. Give every omitted state value 3. A separate checker uses the child slots above to verify three facts.

1. The starting value is zero.
2. For every move or phase advance from a listed state, $d(t)\le d(s)+a$.
3. Every listed endpoint satisfies $d\ge 1+z+L_1$. Rank 7 determines $z$, and ranks 4 and 5 must read `XX 12` for $L_1=1$.

The last two tests hold automatically for omitted starting states because $d\le 3$, $a\ge 0$, and $1+z+L_1\le 3$. Thus even an incomplete search by the generator would suffice if its table passes these tests. Induction along any successful prefix gives

$$
1+z+L_1\le d(\text{endpoint})\le W-4\le c-f-4.
$$

This proves (2). The checker visits **9,251 listed states**, testing 155,766 move substitutions and 721 phase advances. Distinct substitutions can produce the same successor.

## The repeated two-rank inequality in Lean 4

Name each internal vertex by its rank and assign distinct natural numbers outside that range to leaves. Extend the parent map by zero at the root and unused names. A completed subtree keeps its root's name. In particular, rank 3 belongs to $X_2$ in the odd construction and has home rank 7.

A `Block` has ranks $a<b$ starting under a common parent $h$, target child pairs $X$ at $a$ and $Y$ at $b$, and a list $U$ of the members of all later $X_j$ in block order. Give each member of $X_j$ the same home $b_j$ throughout the chain. The predicate `binary` limits a parent to two children. Each actual move satisfies `Edit`, including preservation of the parent of $b$ during phase $a$. The formalization allows extra edits by dropping some rank tests. A lower bound in this larger class applies to the original paths.

Write $F$ for the number of members of $U$ away from home, and $D$ for $F$ plus the number of current $X$ members outside $b$. The indicator `ready` is $L_i$. For phase lengths $m$ and $\ell$, `twoRanks` proves

$$
F_{\rm end}+3+\mathrm{bothAway}_{\rm end}
\le D_{\rm start}+\mathrm{ready}_{\rm start}+m+\ell.
$$

Here `bothAway` requires both $a$ and $b$ to finish away from $h$. This is enough to pay for an already completed next block, whose lower rank is $h$ and whose higher rank must then have children $a,b$. The lemma `carry` proves this implication together with the transfer of $F$ to the next $D$. For any nonempty compatible chain of $k$ blocks of total length $T$, `telescope` proves the summed form of (1)

$$
3k\le T+D_1+L_1.
$$

The initial correction is zero for the even construction and $f+z+L_1$ after the odd prefix.

**Scope.** Translating tree paths to these hypotheses, ordering the moves, constructing the swap path and proving the universal upper bound remain mathematical arguments in the README. The conclusions `evenResult` and `oddResult` assume the swap path bound on $R$ and the universal bound $H\le R+(n-2)$. The odd case also assumes (2). Lean checks the block proof and these conditional deductions.

### Reproduce the Lean check

Save the following block as `Repeated.lean` and run `lean Repeated.lean` with Lean 4.14.0. It imports only `Std`. The five axiom reports each list `propext`, `Classical.choice` and `Quot.sound`.

```lean
/- Independent audit of the repeated two-rank inequality.
   Lean 4.14.0, Std only.  Labels are naturals. A parent map is read at
   a vertex name, and returns its parent's internal rank. Active internal
   vertices are named by their own ranks. We allow MORE than genuine moves.
   See README.md for the correspondence and what is outside the proof. -/
import Std
namespace Audit
abbrev Parents := Nat → Nat

structure Pair where
  l : Nat
  r : Nat
  diff : l ≠ r

def Pair.has (u : Pair) (t : Nat) : Prop := t = u.l ∨ t = u.r
def Pair.atRank (u : Pair) (p : Parents) (v : Nat) : Prop := p u.l = v ∧ p u.r = v
def Pair.off (u : Pair) (p : Parents) (v : Nat) : Nat :=
  (if p u.l = v then 0 else 1) + (if p u.r = v then 0 else 1)

-- Each future member t has home rank home t. U is a duplicate-free list.
def load (home p : Parents) : List Nat → Nat
  | [] => 0
  | t :: ts => (if p t = home t then 0 else 1) + load home p ts

structure Block where
  a : Nat
  b : Nat
  h : Nat
  X : Pair
  Y : Pair
  U : List Nat
  home : Parents
  ab : a < b
  bh : b < h
  xNe : ¬ X.has a
  yNe : ¬ Y.has a
  uniq : U.Nodup
  far : ∀ t ∈ U, b < home t
  away : ∀ t ∈ U, t ≠ a ∧ t ≠ b ∧ ¬ X.has t ∧ ¬ Y.has t

def binary (p : Parents) (v : Nat) : Prop :=
  ∀ i j k, p i = v → p j = v → p k = v → i = j ∨ i = k ∨ j = k

-- The active node v promotes x and takes y as a child.
-- In an a-step the higher vertex b cannot change parent.
structure Edit (d : Block) (v : Nat) (p q : Parents) (x y : Nat) : Prop where
  bin : binary p v
  up : p v > v
  before : p x = v
  graft : p y > v
  promoted : q x = p v
  attached : q y = v
  moved : q v = p y
  keep : ∀ t, t ≠ x → t ≠ y → t ≠ v → q t = p t
  higher : v = d.a → q d.b = p d.b

inductive Path (d : Block) (v : Nat) : Parents → Parents → Nat → Prop
  | nil (p) : Path d v p p 0
  | snoc {p q t n x y} : Path d v p q n → Edit d v q t x y → Path d v p t (n+1)

variable {d : Block} {v x y t n : Nat} {p q s : Parents}

-- Only the graft site can become newly displaced among future members.
theorem future (e : Edit d v p q x y) (hv : v ≤ d.b)
    (us : List Nat) (nd : us.Nodup)
    (good : ∀ t ∈ us, d.b < d.home t ∧ t ≠ v) :
    load d.home q us ≤ load d.home p us + (if y ∈ us then 1 else 0) := by
  induction us with
  | nil => simp [load]
  | cons t ts ih =>
    obtain ⟨ht,hnd⟩ := List.nodup_cons.mp nd
    have g := good t (by simp)
    have k := ih hnd (fun z m => good z (by simp [m]))
    have old : t ≠ y → p t = d.home t → q t = d.home t := by
      intro ne orig
      have nx : t ≠ x := by
        intro eq
        rw [eq, e.before] at orig
        rw [eq] at g
        omega
      rw [e.keep t nx ne g.2, orig]
    simp only [load, List.mem_cons]
    by_cases ty : t = y
    · subst t
      simp [ht] at k ⊢
      split <;> split <;> omega
    · by_cases o : p t = d.home t
      · simp [o, old ty o, Ne.symm ty]
        omega
      · simp [o, Ne.symm ty]
        split <;> omega

def F (d : Block) (p : Parents) := load d.home p d.U
def D (d : Block) (p : Parents) := F d p + d.X.off p d.b

theorem futureStep (e : Edit d v p q x y) (hv : v = d.a ∨ v = d.b) :
    F d q ≤ F d p + (if y ∈ d.U then 1 else 0) := by
  have := d.ab
  apply future e (by omega) d.U d.uniq
  intro t ht
  exact ⟨d.far t ht, by have u := d.away t ht; omega⟩

-- At a, among the two X members only a graft from b can increase D.
theorem astep (e : Edit d d.a p q x y) :
    D d q ≤ D d p + 1 ∧
    (d.X.has y → q d.a ≠ d.b → D d q ≤ D d p) := by
  have k := futureStep e (.inl rfl)
  have g : ∀ t, t ≠ d.a → p t = d.b → q t ≠ d.b → t = y ∧ q d.a = d.b := by
    intro t neA old now
    have nx : t ≠ x := by
      intro h
      rw [h,e.before] at old
      have := d.ab
      omega
    have neq : t = y := by
      by_cases ne : t = y
      · exact ne
      · exact False.elim (now ((e.keep t nx ne neA).trans old))
    subst t
    exact ⟨rfl, e.moved.trans old⟩
  have ne := d.xNe
  unfold Pair.has at ne
  have a := g d.X.l (by omega)
  have b := g d.X.r (by omega)
  have c := d.X.diff
  have u : y ∈ d.U → ¬ d.X.has y := fun m => (d.away y m).2.2.1
  unfold Pair.has at u
  unfold D Pair.off Pair.has
  by_cases m : y ∈ d.U
  · simp [m] at k u
    split <;> split <;> split <;> split <;> omega
  · simp [m] at k
    split <;> split <;> split <;> split <;> omega

def risk (d : Block) (p : Parents) : Nat :=
  if p d.a ≠ d.h ∧ (p d.a ≠ d.b ∨ p d.b ≠ d.h) ∧
       (p d.Y.l = d.b ∨ p d.Y.r = d.b) then 1 else 0
def bothAway (d : Block) (p : Parents) : Nat :=
  if p d.a ≠ d.h ∧ p d.b ≠ d.h then 1 else 0
def ready (d : Block) (p : Parents) : Nat :=
  if (p d.X.l = d.a ∧ p d.X.r = d.a) ∧ (p d.Y.l = d.b ∧ p d.Y.r = d.b) then 1 else 0

theorem aPath (a : Path d d.a p q n) :
    D d q ≤ D d p + n ∧ q d.b = p d.b := by
  induction a with
  | nil => simp
  | snoc _ e ih =>
    exact ⟨by have h := (astep e).1; omega, (e.higher rfl).trans ih.2⟩

theorem finishA (a : Path d d.a p q n) (init : p d.a = d.h ∧ p d.b = d.h)
    (endX : d.X.atRank q d.a) (cap : binary q d.a) :
    F d q + risk d q + 2 ≤ D d p + n ∧
    (q d.a ≠ d.b → F d q + 3 ≤ D d p + n ∨ p = q) := by
  have off : D d q = F d q + 2 := by
    have h1 : q d.X.l ≠ d.b := by rw [endX.1]; exact Nat.ne_of_lt d.ab
    have h2 : q d.X.r ≠ d.b := by rw [endX.2]; exact Nat.ne_of_lt d.ab
    simp [D, Pair.off, h1, h2]
  have f := aPath a
  have hi := init.1
  have hj := init.2
  have qb := f.2.trans hj
  cases a with
  | nil =>
    simp [risk, hi]
    omega
  | @snoc r _ m x y past e =>
    have hy : d.X.has y := by
      have eq := cap y d.X.l d.X.r e.attached endX.1 endX.2
      exact eq.elim Or.inl (fun alt => Or.inr (alt.resolve_right d.X.diff))
    have pay : q d.a ≠ d.b → F d q + 3 ≤ D d p + (m+1) := by
      intro ne
      have h := (astep e).2 hy ne
      have b := (aPath past).1
      omega
    refine ⟨?_, fun ne => Or.inl (pay ne)⟩
    by_cases w : q d.a = d.b
    · simp [risk,w,qb]
      omega
    · have h := pay w
      unfold risk
      split <;> omega

-- One child t stays at b as y is grafted. If a ends away from h
-- without being grafted, then before the move it was already at risk.
theorem retained (e : Edit d d.b p q x y)
    (na : y ≠ d.a) (out : q d.a ≠ d.h)
    (member : d.Y.has t) (ty : t ≠ y) (qt : q t = d.b) :
    risk d p = 1 := by
  have ta : t ≠ d.a := by intro h; exact d.yNe (h ▸ member)
  have tx : t ≠ x := by
    intro h
    rw [h,e.promoted] at qt
    exact (Nat.ne_of_gt e.up) qt
  have tb : t ≠ d.b := by
    intro h
    rw [h,e.moved] at qt
    exact (Nat.ne_of_gt e.graft) qt
  have pt : p t = d.b := (e.keep t tx ty tb).symm.trans qt
  have a : p d.a ≠ d.h ∧ (p d.a ≠ d.b ∨ p d.b ≠ d.h) := by
    by_cases ax : d.a = x
    · rw [ax] at out ⊢
      rw [e.promoted] at out
      rw [e.before]
      exact ⟨Nat.ne_of_lt d.bh, Or.inr out⟩
    · rw [e.keep _ ax (Ne.symm na) (Nat.ne_of_lt d.ab)] at out
      refine ⟨out, Or.inl ?_⟩
      intro h
      have r := e.bin d.a x t h e.before pt
      exact tx (r.resolve_left ax |>.resolve_left (Ne.symm ta) |>.symm)
  have inb : p d.Y.l = d.b ∨ p d.Y.r = d.b := by
    rcases member with h|h
    · exact Or.inl (h ▸ pt)
    · exact Or.inr (h ▸ pt)
  exact if_pos ⟨a.1,a.2,inb⟩

theorem bStep (e : Edit d d.b p q x y) :
    F d q + risk d q ≤ F d p + risk d p + 1 := by
  have f := futureStep e (.inr rfl)
  by_cases yu : y ∈ d.U
  · have ha := (d.away y yu).1
    have hy := (d.away y yu).2.2.2
    unfold Pair.has at hy
    simp [yu] at f
    unfold risk at *
    split
    · next h =>
        have r : risk d p = 1 := by
          rcases h.2.2 with u|u
          · exact retained e ha h.1 (Or.inl rfl) (by omega) u
          · exact retained e ha h.1 (Or.inr rfl) (by omega) u
        unfold risk at r
        omega
    · omega
  · simp [yu] at f
    have r : risk d q ≤ 1 := by unfold risk; split <;> omega
    omega

theorem bPath (b : Path d d.b p q n) :
    F d q + risk d q ≤ F d p + risk d p + n := by
  induction b with
  | nil => simp
  | snoc _ e ih => have := bStep e; omega

-- The last b-move supplies a Y. If both active ranks end away from h
-- it must also have preserved another Y with a already at risk.
theorem finishB (b : Path d d.b p q n) (nonempty : n ≠ 0)
    (endY : d.Y.atRank q d.b) (cap : binary q d.b) :
    F d q + bothAway d q + 1 ≤ F d p + risk d p + n := by
  cases b with
  | nil => contradiction
  | @snoc r _ m x y past e =>
    have hy : d.Y.has y := by
      have eq := cap y d.Y.l d.Y.r e.attached endY.1 endY.2
      exact eq.elim Or.inl (fun alt => Or.inr (alt.resolve_right d.Y.diff))
    have yu : y ∉ d.U := fun h => (d.away y h).2.2.2 hy
    have na : y ≠ d.a := fun h => d.yNe (h ▸ hy)
    have loadStep := futureStep e (.inr rfl)
    simp [yu] at loadStep
    have k := bPath past
    unfold bothAway
    split
    · next moved =>
        have z : risk d r = 1 := by
          rcases hy with l|h
          · exact retained e na moved.1 (Or.inr rfl)
              (by rw [l]; exact Ne.symm d.Y.diff) endY.2
          · exact retained e na moved.1 (Or.inl rfl)
              (by rw [h]; exact d.Y.diff) endY.1
        omega
    · omega

-- Full two-rank theorem. Pairs may start arbitrarily displaced. This
-- actually charges bothAway even if the next block is unfinished.
theorem twoRanks {t : Parents} {m : Nat}
    (init : p d.a = d.h ∧ p d.b = d.h)
    (first : Path d d.a p q m) (second : Path d d.b q t n)
    (endX : d.X.atRank q d.a) (endY : d.Y.atRank t d.b)
    (capA : binary q d.a) (capB : binary t d.b) :
    F d t + 3 + bothAway d t ≤ D d p + ready d p + m + n := by
  have A := finishA first init endX capA
  by_cases h : n = 0
  · subst n
    cases second
    have nb : q d.a ≠ d.b := by
      intro eq
      have alt := capB d.a d.Y.l d.Y.r eq endY.1 endY.2
      exact d.yNe (alt.elim Or.inl (fun z => Or.inr (z.resolve_right d.Y.diff)))
    have h0 : bothAway d q = 0 := by
      have bh := (aPath first).2.trans init.2
      simp [bothAway, bh]
    rcases A.2 nb with yes|eq
    · omega
    · subst p
      have r : ready d q = 1 := if_pos ⟨endX,endY⟩
      omega
  · have hB := finishB second h endY capB
    omega

-- The next member uses the previous active pair as its Y pair.
-- Its X pair and all the still later pairs are exactly the old U.
structure Follows (d e : Block) : Prop where
  next : d.h = e.a
  yL : e.Y.l = d.a
  yR : e.Y.r = d.b
  rest : d.U = e.X.l :: e.X.r :: e.U
  agree : d.home = e.home
  homeL : d.home e.X.l = e.b
  homeR : d.home e.X.r = e.b

theorem carry {e : Block} (h : Follows d e) (q : Parents) :
    D e q + ready e q ≤ F d q + bothAway d q := by
  have same : F d q = D e q := by
    unfold F D Pair.off
    unfold F
    rw [h.rest]
    simp only [load, h.homeL, h.homeR, h.agree, Nat.add_assoc]
    omega
  rw [same]
  unfold ready bothAway
  rw [h.yL,h.yR,h.next]
  have := e.ab
  split <;> split <;> omega

-- A segment consists of a pair of paths, including the empty cases.
structure Segment (d : Block) (p t : Parents) (cost : Nat) : Prop where
  initial : p d.a = d.h ∧ p d.b = d.h
  parts : ∃ q m j, Path d d.a p q m ∧ Path d d.b q t j ∧ cost = m + j ∧
      d.X.atRank q d.a ∧ d.Y.atRank t d.b ∧ binary q d.a ∧ binary t d.b

theorem localCost {t : Parents} {cost : Nat} (seg : Segment d p t cost) :
    3 + F d t + bothAway d t ≤ cost + D d p + ready d p := by
  obtain ⟨mid,m,j,a,b,h,x,y,u,w⟩ := seg.parts
  have := twoRanks seg.initial a b x y u w
  omega

-- Chain stores actual compatible parent-map paths. It does not assume
-- any per-segment cost inequality. k counts ordinary blocks.
inductive Chain : Block → Parents → Nat → Nat → Prop
  | one {d p t c} : Segment d p t c → Chain d p 1 c
  | add {d e p t c k tail} : Segment d p t c → Follows d e →
      Chain e t k tail → Chain d p (k+1) (c+tail)

theorem telescope {k total : Nat} (hs : Chain d p k total) :
    3*k ≤ total + D d p + ready d p := by
  induction hs with
  | one a => have := localCost a; omega
  | @add _ _ _ t _ _ _ a f _ ih =>
    have k := localCost a
    have u := carry f t
    omega

-- These two conditional consequences require the construction/path to
-- have been identified, plus the universal upper bound and swap path.
-- The odd case additionally needs the initial three-rank inequality.
theorem evenResult {H R k : Nat}
    (path : Chain d p k H) (initial : D d p + ready d p = 0)
    (swaps : R ≤ k) (bound : H ≤ R+2*k) :
    H = 3*k ∧ R = k ∧ H = R + 2*k := by
  have := telescope path
  omega

theorem oddResult {H R k prefCost : Nat}
    (firstThree : 5 + D d p + ready d p ≤ prefCost)
    (rest : Chain d p k n)
    (length : H = prefCost + n)
    (swaps : R ≤ k+2) (bound : H ≤ R+2*k+3) :
    H = 3*k+5 ∧ R = k+2 ∧ H = R + (2*k+3) := by
  have := telescope rest
  omega

#print axioms twoRanks
#print axioms carry
#print axioms telescope
#print axioms evenResult
#print axioms oddResult
end Audit
```


## Independent full-graph verification at nine leaves

The following optional C++17 program searches every labelled tree from the source in the [proof](../../evidence/ranked-spr-hspr-diameter/n8butcher-debug-1/README.md). It permits the move ranks in any order. It found $H(S,T)=11$, with $T$ one of six farthest trees from $S$. This is a single-source eccentricity computation. The numbers of vertices at distances 0 through 11 were

```text
1 56 1512 25682 292340 2189912 9929576 22707979 18832692 3140012 33832 6
```

To reproduce the check, save the code as `full.cpp` and run the two commands at its top. The independent program is supplementary to the sandboxed Python certificate.

Each vertex consists of eight unordered pairs of children. The search uses all
nine leaf labels, permits every rank at every step and starts at the source
printed by the submission. An active set starts with nine leaves. For each rank
in increasing order, two active components merge and their root replaces
them. With n active components and children at zero-based positions i < j
among them, the number j(j−1)/2 + i indexes the pair uniquely from 0 through
n(n−1)/2 − 1. Reading those digits in their respective radices indexes the
entire tree uniquely. There are 57,153,600 such sequences.

At each rank v, both children can be promoted and every other active component
can serve as a graft site. The program updates the child sets of v and the two
old parents directly. It checks that each expanded tree has 56 moves. An
atomic first visit assigns the next distance to each newly found index, and
a synchronization separates successive distance layers. The search ends when
all 57,153,600 indices have a finite distance. Starting at the target, the
program finds a route by taking any neighbour one layer nearer the source
until it reaches the source.

```cpp
// g++ -std=c++17 -O3 -march=native -fopenmp full.cpp -o full
// OMP_NUM_THREADS=4 ./full
// Full labelled 9-leaf HSPR BFS. Each tree has eight two-bit child sets,
// with bits 0..8 for leaves and 9..15 for internal ranks 1..7.
#include <algorithm>
#include <array>
#include <atomic>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <vector>
#include <omp.h>
using namespace std;
using Tree=array<uint16_t,8>;
using Parents=array<int,16>;
constexpr int V=57153600;
static atomic<uint8_t> dist[V];
static inline int bit(int j){return 1<<j;}
static inline int first(int x){return __builtin_ctz(unsigned(x));}
Tree unpack(const Parents& p){
    Tree t{};
    for(int i=0;i<16;i++){
        assert(p[i]>=1 && p[i]<=8 && i<8+p[i]);
        t[p[i]-1]|=bit(i);
    }
    for(auto m:t)assert(__builtin_popcount(m)==2);
    return t;
}
Parents pack(const Tree& t){
    Parents p{};
    for(int i=0;i<8;i++){
        int m=t[i];
        p[first(m)]=p[first(m&(m-1))]=i+1;
    }
    return p;
}
// Mixed-radix index. For an active set of size n, an unordered pair
// whose two zero-based positions are lo < hi has digit C(hi,2)+lo.
// The pair at the last rank has no choice. All input states are valid
// by construction. Thus equality is exact and no hash is used.
static inline int index_of(const Tree& t){
    int active=511, id=0;
    #pragma GCC unroll 7
    for(int r=0;r<7;r++){
        int m=t[r], n=9-r;
        int hi=__builtin_popcount(active&((m&(m-1))-1));
        int lo=__builtin_popcount(active&(m-1))-1;
        id=id*(n*(n-1)/2)+hi*(hi-1)/2+lo;
        active=(active^m)|bit(9+r);
    }
    return id;
}
template<class F> static inline void neighbors(Tree t,F f){
    auto p=pack(t);
    int active=511, count=0;
    for(int r=0;r<7;r++){
        const int v=bit(9+r), h=p[9+r]-1;
        int children=t[r];
        active^=children;
        for(int a=children;a;a&=a-1){
            int x=a&-a;
            for(int b=active;b;b&=b-1){
                int y=b&-b,j=p[first(b)]-1;
                // Promote x to parent h. Move v to the old slot of y.
                // Give y to v. The two changes at h and j can overlap.
                t[h]^=v^x; t[r]^=x^y; t[j]^=y^v;
                f(t);
                count++;
                t[h]^=v^x; t[r]^=x^y; t[j]^=y^v;
            }
        }
        active|=v;
    }
    assert(count==56);
}
int main(){
    Tree S=unpack({1,1,2,2,3,3,5,5,7,7,4,4,6,6,8,8});
    Tree T=unpack({3,3,1,1,2,2,4,4,6,5,5,6,7,7,8,8});
    const double start=omp_get_wtime();
    for(auto& x:dist)x.store(255,memory_order_relaxed);
    int threads=omp_get_max_threads();
    vector<vector<Tree>> frontier(threads);
    frontier[0].push_back(S);
    dist[index_of(S)]=0;
    int Vseen=1;
    cout<<"layer vertices cumulative\n0 1 1"<<endl;
    for(int d=1;Vseen<V;d++){
        vector<vector<Tree>> next(threads);
        #pragma omp parallel
        {
            auto& local=next[omp_get_thread_num()];
            for(const auto& batch:frontier){
                #pragma omp for schedule(static) nowait
                for(size_t i=0;i<batch.size();i++){
                    neighbors(batch[i],[&](const Tree& q){
                        auto& cell=dist[index_of(q)];
                        uint8_t expected=255;
                        if(cell.load(memory_order_relaxed)==255 &&
                           cell.compare_exchange_strong(expected,d,memory_order_relaxed))
                            local.push_back(q);
                    });
                }
            }
        }
        size_t count=0;
        for(auto& a:next)count+=a.size();
        assert(count>0 && Vseen+count<=V);
        Vseen+=count;
        cout<<d<<" "<<count<<" "<<Vseen<<endl;
        cerr<<"seconds: "<<omp_get_wtime()-start<<endl;
        frontier.swap(next);
    }
    for(auto& x:dist)assert(x!=255);
    const int distance=dist[index_of(T)];
    cout<<"H(S,T) = "<<distance<<endl;
    vector<Tree> path={T};
    for(int d=distance;d;--d){
        bool found=false;
        neighbors(path.back(),[&](const Tree& q){
            if(!found && dist[index_of(q)]==d-1){
                path.push_back(q);found=true;
            }
        });
        assert(found);
    }
    reverse(path.begin(),path.end());
    assert(path.front()==S && path.back()==T);
    cout<<"Shortest path, parent ranks of leaves 1..9 then ranks 1..7\n";
    for(auto& t:path){
        auto p=pack(t);
        assert(unpack(p)==t);
        for(int i=0;i<16;i++)cout<<(i?" ":"")<<p[i];
        cout<<'\n';
    }
    assert(distance==11);
}
```
