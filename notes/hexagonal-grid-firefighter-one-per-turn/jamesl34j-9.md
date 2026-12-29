# Two unguarded sites suffice to finish on the honeycomb

Partial Lean result by jamesl34j using Codex GPT-6 for [one firefighter per turn](https://lefttosolve.com/biology/p/hexagonal-grid-firefighter-one-per-turn).

After any legal opening, draw a finite enclosure containing all the fire. Its boundary consists of all neighbors outside, including sites in holes. **If at most two boundary sites lack guards, one can keep every move already made and finish with at most five additional protections.** At most four sites outside the enclosure need burn. The enclosure may include already protected sites, and unburned sites inside it need never burn.

Allowing three holes would already include the very first position with just the source inside. Whether a two-hole position can ever be reached from the source is still open.

There is a finite test for the hypothesis on a given position, even if guard placements far in advance are essential. It only requires testing for three units of integral flow.

## Game and statement

Use the game of [gabriellignelli #81](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/81), as in [#1281](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1281) and [#1373](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1373). Vertex $(i,j,0)$ has neighbors $(i,j,1),(i-1,j,1),(i,j-1,1)$ and edges are undirected. Start with $(0,0,0)$ alone burning. Protect up to one nonburning site, then spread to every unprotected neighbor. Requesting a burning or already protected site has no effect.

Write $S$ for the burnt set at date $t$ and $P$ for **all** guards then. Let $S\subseteq U$ be finite with $\lvert\partial U\setminus P\rvert\le 2$. All Lean names here are under Bio.hexagonal_grid_firefighter_one_per_turn.Deadlines.Barrier.

- Seal.close_two preserves the strategy itself on every earlier turn, on all inputs. It gives a continuation with no new protections after $t+5$ and at most $\lvert P\rvert+5$ total. The fire never exceeds $\lvert U\rvert+4$ sites. Containment holds by date $t+5+\lvert U\rvert-\lvert S\rvert$.
- Seal.game_iff makes this test an exact characterization when quantified over all legal prefixes. Any eventual win also satisfies the test at its end.
- Seal.test_window and Seal.win_on_cut implement the finite reduction below in Lean. The Python routine below is optional.

## How to close the gap

If there are two holes, guard one of them next. If there is just one, pass. Call the remaining hole $x$, with neighbor $z\in U$. After this move the fire is contained in $U\cup\{x\}$. The invariant is that the current fire is inside this union and every boundary site of $U$ other than $x$ has a guard. It does not require $x$ to be burning.

Take a face $z,x,a,b,c,d,z$. At $x$, protect the third neighbor, other than $z$ and $a$, if needed. Absorb $x$ into the region and let $a$ be the new hole. This works because any new exterior neighbor must come from $x$. A proposed defense that is already burning is inside the enlarged region and can be omitted. Repeat at $a,b,c$.

The final potential hole $d$ is adjacent to $z$. Therefore it is inside the original region, the first hole itself, or on the original boundary already guarded. The enlarged region is sealed. The face choices for all six oriented edge types are explicit in Gate39. The invariant and iterations are Seal.run, Seal.next and Seal.chain. With no holes the region is already sealed. Let the remaining spread inside the seal run to completion. Each step through a still-live date adds at least one burning vertex, proving the time estimate.

## The finite network

Take the six signed coordinate bounds of $S\cup P\cup N(P)$ where $N(P)$ denotes the union of neighbor sets. For $(i,j,b)$ use the three coordinates $i,j,i+j+b$. Let $W$ consist of the vertices meeting all these bounds. In Lean one filters a box big enough for the given finite set.

Split each site in $W\cup N(W)$ into an input and output. Give the input-to-output arc capacity zero on paid sites and one otherwise. Give capacity three to all remaining arcs. Connect the source directly to each burning **output**, every output to the inputs of its neighbors in the graph, and every output beyond $W$ to the sink. Test for three units of flow. This test only needs three augmentations.

A cut of cost below three gives an enclosure by taking the sites whose outputs are on the source side. All their neighbors' inputs must be on the source side as well. Conversely an enclosure inside $W$ gives a cut of cost exactly the number of unguarded exterior neighbors. The result follows from the integral flow theorem of [Desk 21766](https://github.com/jamesl34j/left-to-solve-biology/blob/2e53782d0749e1aa1f2923ad51109d4da9f46ee1/notes/hexagonal-grid-firefighter-one-per-turn/jamesl34j-7.md). In the optional implementation outputs in the outer ring connect directly to the sink and need no other outgoing arcs, because they already have enough sink capacity.

It remains to justify searching only this finite window. Delete the guards from any proposed enclosure, which cannot increase its unguarded boundary. Keep the burnt set and every remaining site next to a guard as anchors. Choose a minimum total boundary completion of those anchors avoiding guards. Every guarded site on the former boundary is still on the new boundary, so the number of unguarded boundary sites cannot increase. The clipping result of Desk 21766 puts the minimum completion within the anchors' six coordinate bounds. See Seal.clip.

A successful three-unit flow rules out this particular shortcut for this prefix. Further play could still reach a winning position.

## When earlier guards may be rescheduled

There is a related stronger test if only the burning history and exposed protections must be kept. Reuse the deadline notation of [Desk 21751](https://github.com/jamesl34j/left-to-solve-biology/blob/98124a483f80decc51e5df17cebb875f2f58c8cf/notes/hexagonal-grid-firefighter-one-per-turn/jamesl34j-4.md) and Desk 21766. Let $\kappa_t$ be the minimum total exterior boundary of a finite enclosure containing the fire and avoiding all guards exposed through date $t$. Exposure counts a guard when the fire first attempts to cross that site.

- A single enclosure witnessing $\kappa_t\le t+2$ suffices for a win with at most $t+5$ boundary guards. This removes the two-different-boundaries condition of Desk 21766 at the cost of up to three more guards. See escape_any and one_fence. Gate39 proves existence via the same face trick in deadline inequalities. To see why the opening can be kept, spend the first $t$ turns on the boundary in order of exposure, filling unused slots with other boundary sites. At most two holes remain, so apply Seal.close_two. The formal statement of escape_any only asserts existence within budget.
- Suppose no win with $t+5$ boundary guards exists. Then $\kappa_t\ge t+3$. For any $P'$ containing the exposed guards and disjoint from the fire, the residual network with those sites disabled must carry at least $(t+3-\lvert P'\rvert)_+$ units, using that threshold on the high-capacity arcs. See toll and Seal.charge.
- Write $E_j$ for the number of exposed guards after $j$ turns. If no win with $t+4$ boundary guards exists, every strategy burns at least

$$
1+2t+\sum_{j=1}^t(j-E_j)+\sum_{j=0}^{t-1}(\kappa_j-j-3)_+
$$

sites by turn $t$. Indeed each boundary site of the current fire is either covered by the next exposure count or joins the next wave. See wave_price, two_wave and tally. In particular, a legal turn with at most one newly burning site anywhere implies existence of a win. The single_wave equivalence alone decides neither direction.

## Reproduction

Follow the pinned dependency instructions of [Desk 21766](https://github.com/jamesl34j/left-to-solve-biology/blob/2e53782d0749e1aa1f2923ad51109d4da9f46ee1/notes/hexagonal-grid-firefighter-one-per-turn/jamesl34j-7.md) through Flat39, using the prior work there, including [retiredrats #1367](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1367), thatoneguy006's deadline ideas, TheBeems and drdedge. No Part or Rise computation is needed. Use Lean and Mathlib v4.33.1. Save each Lean block below under its heading in the same directory. With that directory and dependencies on LEAN_PATH, compile in order with

    lean -j2 -DautoImplicit=false -DrelaxedAutoImplicit=false -DwarningAsError=true -o X.olean X.lean

All displayed axiom reports should use only propext, Classical.choice and Quot.sound.

## Optional independent implementation

Save as finish.py and run with Python 3.10 or later and assertions enabled. Calling extend(history) either returns a complete checkable continuation of that list of moves, or returns None if this shortcut fails. The self-test compares 643 window tests against 165,248 direct enclosures and exercises 473 continuations. Fixtures with preset guards are synthetic and establish no reachability claim.

```python
"""Three-unit residual test and finite continuation. Python 3.10+.

Run without -O so all cross-checks are active. A move of None is a no-op
as in the Lean model. The self-test uses synthetic positions as well
as the legal starting position. No winning opening is supplied.
"""
from collections import deque
from itertools import combinations

O = (0, 0, 0)

def adj(v):
    x, y, b = v
    d = 2*b-1
    return ((x,y,1-b), (x+d,y,1-b), (x,y+d,1-b))

def nbr(S):
    return {u for v in S for u in adj(v)}

def rim(S):
    return nbr(S) - S

def window(S, P):
    B = S | P | nbr(P)
    def coord(v):
        x,y,b = v
        return x, y, x+y+b
    (i,I),(j,J),(k,K) = [(min(t),max(t)) for t in zip(*map(coord,B))]
    return {(x,y,b) for x in range(i,I+1) for y in range(j,J+1)
            for b in (0,1) if k <= x+y+b <= K}

def cut(S, P, W=None, demand=3):
    """Return (flow, None) at demand, or (flow, a best enclosure)."""
    assert S and not S & P and demand > 0
    if W is None:
        W = window(S, P)
    assert S <= W
    g = {}
    def edge(a,b,c):
        g.setdefault(a,{})[b] = c
        g.setdefault(b,{}).setdefault(a,0)
    s,t = 'source','sink'
    for x in sorted(W | rim(W)):
        edge((x,0),(x,1),int(x not in P))
        if x in S:
            edge(s,(x,1),demand)
        if x in W:
            for y in adj(x):
                edge((x,1),(y,0),demand)
        else:
            edge((x,1),t,demand)
    for r in range(demand):
        parent = {s:None}
        q = deque([s])
        while q and t not in parent:
            u = q.popleft()
            for v,c in g[u].items():
                if c and v not in parent:
                    parent[v] = u
                    q.append(v)
        if t not in parent:
            U = {x for x in W if (x,1) in parent}
            assert S <= U and len(rim(U)-P) == r
            return r,U
        a = t
        while a != s:
            b = parent[a]
            g[b][a] -= 1
            g[a][b] += 1
            a = b
    return demand,None

def face(z,x):
    """One of the two incident hexagons, without the closing edge."""
    def find(path):
        if len(path) == 6:
            return path if z in adj(path[-1]) else None
        for a in adj(path[-1]):
            if a not in path:
                ans = find(path+[a])
                if ans is not None:
                    return ans
    cells = find([z,x])
    assert cells and x in adj(z)
    return cells

def step(S,P,v):
    if v is not None:
        assert v not in S
        P = P | {v}
    return S | (nbr(S)-P), P

def continuation(S,P,U):
    """Complete any qualifying opening. Return up to five guard requests
    followed by no-ops through containment, plus the final burning set."""
    assert S and S <= U and not S & P
    A, Q = set(S), set(P)
    holes = sorted(rim(U)-P)
    assert len(holes) <= 2
    plan = []
    fence = set(U)
    if holes:
        x = holes[0]
        z = min(U.intersection(adj(x)))
        path = face(z,x)
        plan.append(holes[1] if len(holes)==2 else None)
        for a,b,c in zip(path,path[1:],path[2:]):
            v, = set(adj(b)) - {a,c}
            plan.append(v)
            fence.add(b)
    assert len(plan)<=5 and len(fence-U)<=4
    moves = []
    for v in plan:
        if rim(A) <= Q:
            return moves,A
        if v in A or v in Q:
            v = None
        A,Q = step(A,Q,v)
        moves.append(v)
        assert A <= fence
    assert rim(fence)<=Q
    while not rim(A)<=Q:
        A,Q = step(A,Q,None)
        moves.append(None)
        assert A <= fence and len(moves) <= 5+len(U-S)
    return moves,A

def extend(history):
    """Preserve all opening moves. None as a result means only that the
    two-hole test does not certify a win on this opening."""
    S,P = {O},set()
    for v in history:
        S,P = step(S,P,v)
    _,U = cut(S,P)
    if U is None:
        return None
    extra,final = continuation(S,P,U)
    return list(history)+extra,final

def subsets(xs):
    xs = sorted(xs)
    for n in range(len(xs)+1):
        yield from map(set,combinations(xs,n))

def selftest():
    assert __debug__
    assert extend([]) is None
    A = {O}
    W = A | rim(A)
    W = W | rim(W)
    cuts = direct = runs = 0
    for P in subsets(W-A):
        if len(P)>3:
            continue
        for B in subsets(rim(A)-P):
            S = A | B
            # No disjointness requirement on the trial enclosure here.
            score = min(len(rim(S|E)-P) for E in subsets(W-S))
            direct += 2**len(W-S)
            value,U = cut(S,P,W,3)
            assert value == min(score,3)
            cuts += 1
            if U is not None:
                continuation(S,P,U)
                runs += 1
    # Force both colors, all three incoming edges and every choice of
    # a zero-, one- or two-hole fence. These are synthetic fixtures.
    count = 0
    for eps in (0,1):
        S = {(0,0,eps)}
        for J in subsets(rim(S)):
            U = S | J
            for H in subsets(rim(U)):
                if len(H)<=2:
                    continuation(S, rim(U)-H, U)
                    count += 1
    print(cuts,'finite flow tests,',direct,'enclosures,',
          runs+count,'continuations')

if __name__ == '__main__':
    selftest()
```

## Gate39.lean

```lean
import Flat39
/-!
Admit a single boundary vertex, then follow a hexagonal face. If the game
cannot be won by the next budget, every prospective exit must be entirely
new. A turn around the face makes that impossible.
-/
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Deadlines.Barrier
open Finset Shadow Front
variable {A U W : Finset V} {z x y : V} {t n K : ℕ}

theorem face (e : x ∈ nbrs z) :
    ∃ a b c d, a ∈ nbrs x ∧ b ∈ nbrs a ∧ c ∈ nbrs b ∧ d ∈ nbrs c ∧
      d ∈ nbrs z ∧ z ≠ a ∧ x ≠ b ∧ a ≠ c ∧ b ≠ d := by
  rcases z with ⟨i,j,k⟩
  fin_cases k
  · simp [nbrs] at e
    rcases e with rfl|rfl|rfl
    · exact ⟨(i+1,j,0),(i+1,j-1,1),(i+1,j-1,0),(i,j-1,1),by simp [nbrs]; omega⟩
    · exact ⟨(i-1,j,0),(i-1,j-1,1),(i,j-1,0),(i,j-1,1),by simp [nbrs]; omega⟩
    · exact ⟨(i,j-1,0),(i-1,j-1,1),(i-1,j,0),(i-1,j,1),by simp [nbrs]; omega⟩
  · simp [nbrs] at e
    rcases e with rfl|rfl|rfl
    · exact ⟨(i-1,j,1),(i-1,j+1,0),(i-1,j+1,1),(i,j+1,0),by simp [nbrs]; omega⟩
    · exact ⟨(i+1,j,1),(i+1,j+1,0),(i,j+1,1),(i,j+1,0),by simp [nbrs]⟩
    · exact ⟨(i,j+1,1),(i+1,j+1,0),(i+1,j,1),(i+1,j,0),by simp [nbrs]⟩

def Gate (U : Finset V) (t : ℕ) (x : V) : Prop :=
  PrefixOK U t ∧ (rim U).card ≤ t+2 ∧ x ∈ rim U ∧ x ∉ due U t

theorem boundary_step (U : Finset V) (x : V) :
    rim (insert x U) ⊆ (rim U).erase x ∪ (nbrs x \ closed U) := by
  intro v h
  obtain ⟨out,w,m,k⟩ := mem_rim.mp h
  have old : v ∉ U := fun l => out (mem_insert_of_mem l)
  by_cases near : v ∈ U.biUnion nbrs
  · exact mem_union_left _ (mem_erase.mpr ⟨fun j => out (j ▸ mem_insert_self x U),
      mem_sdiff.mpr ⟨near,old⟩⟩)
  have e : w = x := (mem_insert.mp m).resolve_right fun a => near (mem_biUnion.mpr ⟨w,a,k⟩)
  subst w
  exact mem_union_right _ (mem_sdiff.mpr ⟨k,fun l => near ((mem_union.mp l).resolve_left old)⟩)

theorem gate_step (a : Gate U t x) (u : z ∈ U) (e : x ∈ nbrs z)
    (k : y ∈ nbrs x) (ne : z ≠ y) (no : ¬ Wins (t+2)) :
    Gate (insert x U) (t+1) y ∧ y ∉ closed U := by
  obtain ⟨p,b,g,r⟩ := a
  have c : Encloses U t (insert x U) := by
    refine ⟨(inner p.1 _).trans (subset_insert _ _),disjoint_left.mpr ?_⟩
    intro v m h
    rcases mem_insert.mp m with rfl|s
    · exact r h
    exact outside h s
  have old : due (insert x U) (t+1) ⊆ (rim U).erase x := by
    rw [price c]
    intro v h
    obtain ⟨d,f⟩ := mem_sdiff.mp h
    obtain ⟨w,i,j⟩ := mem_biUnion.mp d
    exact mem_erase.mpr ⟨fun a => f (a ▸ mem_insert_self x U),
      mem_rim.mpr ⟨fun l => f (mem_insert_of_mem l),w,inner p.1 _ i,j⟩⟩
  have eq := card_erase_add_one g
  have p' : PrefixOK (insert x U) (t+1) := by
    refine ⟨base c,fun j l => ?_⟩
    rcases (Nat.le_succ_iff.mp l) with h|rfl
    · rw [same_due c h]
      exact p.2 _ h
    exact (card_le_card old).trans (by omega)
  have sz := (card_le_card (boundary_step U x)).trans (card_union_le _ _)
  have cnt := card_sdiff_add_card_inter (nbrs x) (closed U)
  rw [three] at cnt
  have zc : z ∈ nbrs x ∩ closed U := mem_inter.mpr ⟨reverse_nbr e,mem_union_left _ u⟩
  have pos := card_pos.mpr ⟨z,zc⟩
  have lo := lower p' (self p'.1 _) no
  have fresh : y ∉ closed U := by
    intro h
    have pair : ({z,y} : Finset V) ⊆ nbrs x ∩ closed U := by
      intro v m
      rcases mem_insert.mp m with rfl|s
      · exact zc
      rw [mem_singleton.mp s]
      exact mem_inter.mpr ⟨k,h⟩
    have := (card_pair ne).symm.le.trans (card_le_card pair)
    omega
  refine ⟨⟨p',by omega,mem_rim.mpr ⟨?_,x,mem_insert_self _ _,k⟩,?_⟩,fresh⟩
  · intro f
    rcases mem_insert.mp f with rfl|v
    · exact fresh (mem_union_right _ (mem_biUnion.mpr ⟨z,u,e⟩))
    exact fresh (mem_union_left _ v)
  intro h
  exact fresh (mem_union_right _ (mem_sdiff.mp (mem_erase.mp (old h)).2).1)

theorem escape (p : PrefixOK U t) (cap : (rim U).card ≤ t+2) : Wins (t+5) := by
  by_contra no
  have lo := lower p (self p.1 t) (fun h => no (wins_mono h (by omega)))
  obtain ⟨x,g,r⟩ : ∃ x ∈ rim U, x ∉ due U t := by
    by_contra! all
    have h : rim U ⊆ due U t := fun v e => all v e
    have := (card_le_card h).trans (p.2 t le_rfl)
    omega
  obtain ⟨_,z,u,e⟩ := mem_rim.mp g
  obtain ⟨a,b,c,d,i,j,k,l,w,q,s,f,v⟩ := face e
  have ga := (gate_step ⟨p,cap,g,r⟩ u e i q (fun h => no (wins_mono h (by omega)))).1
  have gb := (gate_step ga (mem_insert_self x U) i j s (fun h => no (wins_mono h (by omega)))).1
  have gc := (gate_step gb (mem_insert_self a _) j k f (fun h => no (wins_mono h (by omega)))).1
  have out := (gate_step gc (mem_insert_self b _) k l v no).2
  exact out (mem_union_right _ (mem_biUnion.mpr ⟨z,
    mem_insert_of_mem (mem_insert_of_mem (mem_insert_of_mem u)),w⟩))

theorem escape_any (p : PrefixOK A t) (c : Encloses A t U)
    (cap : (rim U).card ≤ t+2) : Wins (t+5) :=
  escape ⟨base c,fun j h => by rw [same_due c h]; exact p.2 j h⟩ cap

theorem toll (no : ¬ Wins (n+5)) (s : Strategy) : n+3 ≤ perimeter s n := by
  by_contra! lt
  exact no (escape_any (possible s n) (keep s n) (Nat.le_of_lt_succ lt))

theorem one_fence :
    (∃ (s : Strategy) (m : ℕ), Contained (play s m)) ↔
      ∃ (s : Strategy) (n : ℕ), perimeter s n ≤ n+2 := by
  constructor
  · rintro ⟨s,m,h⟩
    exact ⟨s,(rim (burn s m)).card,(final_upper h _).trans (by omega)⟩
  rintro ⟨s,n,k⟩
  obtain ⟨q,m,h,_⟩ := escape_any (possible s n) (keep s n) k
  exact ⟨q,m,h⟩

#print axioms face
#print axioms gate_step
#print axioms escape
#print axioms escape_any
#print axioms toll
#print axioms one_fence
end Bio.hexagonal_grid_firefighter_one_per_turn.Deadlines.Barrier
```

## Seal40.lean

```lean
import Gate39
/-! A constructive continuation which keeps every previous move. -/
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Deadlines.Barrier.Seal
open Finset Front
variable {s q r : Strategy} {t i j : ℕ} {U W : Finset V} {x y z : V}

def Keeps (s q : Strategy) (t : ℕ) : Prop := ∀ k < t, q k = s k

theorem same (h : Keeps s q t) (le : i ≤ t) : play q i = play s i := by
  induction i with
  | zero => rfl
  | succ i ih =>
    rw [play,play,ih (by omega)]
    unfold step
    rw [h i le]

theorem join (a : Keeps s q t) (b : Keeps q r i) (le : t ≤ i) :
    Keeps s r t := fun k hk => (b k (by omega)).trans (a k hk)

theorem old (h : Keeps s q t) (le : t ≤ j) : walls s t ⊆ walls q j := by
  have e : walls q t = walls s t := congrArg Prod.snd (same h le_rfl)
  rw [←e]
  exact walls_mono q le

def choose (s : Strategy) (t : ℕ) (w : V) : Strategy :=
  fun k => if k < t then s k else fun _ _ => if k = t then w else origin

theorem kept (s : Strategy) (t : ℕ) (w : V) : Keeps s (choose s t w) t := by
  intro k l
  simp [choose,l]

theorem paid (s : Strategy) (t : ℕ) {w : V} (free : w ∉ burn s t) :
    w ∈ walls (choose s t w) (t+1) := by
  have e : burn (choose s t w) t = burn s t := congrArg Prod.fst (same (kept s t w) le_rfl)
  rw [wall_step,e]
  simp [choose,free]

def Guide (s : Strategy) (t : ℕ) (U : Finset V) (x : V) : Prop :=
  burn s t ⊆ insert x U ∧ rim U ⊆ insert x (walls s t)

theorem run (b : burn s t ⊆ U) (h : rim U ⊆ insert y (insert x (walls s t))) :
    Guide (choose s t y) (t+1) U x := by
  let q := choose s t y
  have k : Keeps s q t := kept _ _ _
  have e : burn q t = burn s t := congrArg Prod.fst (same k le_rfl)
  have g : rim U ⊆ insert x (walls q (t+1)) := by
    intro v m
    rcases mem_insert.mp (h m) with rfl|v'
    · exact mem_insert_of_mem (paid s t fun p => (mem_rim.mp m).1 (b p))
    rcases mem_insert.mp v' with rfl|n
    · exact mem_insert_self _ _
    exact mem_insert_of_mem (old k (Nat.le_succ _) n)
  refine ⟨?_,g⟩
  change burn q (t+1) ⊆ _
  rw [burn_step,e]
  refine union_subset (b.trans (subset_insert _ _)) ?_
  intro v m
  by_cases a : v ∈ U
  · exact mem_insert_of_mem a
  obtain ⟨u,p,n⟩ := mem_biUnion.mp (mem_sdiff.mp m).1
  have r := g (mem_rim.mpr ⟨a,u,b p,n⟩)
  rw [(mem_insert.mp r).resolve_right (mem_sdiff.mp m).2]
  exact mem_insert_self _ _

theorem spare (A : Finset V) (sm : A.card ≤ 1) : ∃ v : V, ∀ w ∈ A, w = v := by
  by_cases h : A.Nonempty
  · obtain ⟨v,m⟩ := h
    exact ⟨v,fun w n => card_le_one.mp sm w n v m⟩
  exact ⟨origin,fun w n => (h ⟨w,n⟩).elim⟩

theorem next (g : Guide s t U x) (a : z ∈ U) (b : x ∈ nbrs z)
    (c : y ∈ nbrs x) (d : z ≠ y) :
    ∃ q, Keeps s q t ∧ Guide q (t+1) (insert x U) y := by
  have two : ({z,y} : Finset V) ⊆ nbrs x := by
    intro v h
    rcases mem_insert.mp h with rfl|r
    · exact reverse_nbr b
    rwa [mem_singleton.mp r]
  have e := card_sdiff_of_subset two
  rw [card_pair d,three] at e
  obtain ⟨w,m⟩ := spare (nbrs x \ {z,y}) (by omega)
  refine ⟨choose s t w,kept _ _ _,run g.1 ?_⟩
  intro v h
  rcases mem_union.mp (boundary_step U x h) with r|r
  · obtain ⟨ne,rv⟩ := mem_erase.mp r
    exact mem_insert_of_mem (mem_insert_of_mem ((mem_insert.mp (g.2 rv)).resolve_left ne))
  obtain ⟨f,l⟩ := mem_sdiff.mp r
  by_cases eq : v = y
  · exact mem_insert_of_mem (mem_insert.mpr (Or.inl eq))
  refine mem_insert.mpr (Or.inl (m _ (mem_sdiff.mpr ⟨f,?_⟩)))
  intro p
  rcases mem_insert.mp p with rfl|n
  · exact l (mem_union_left _ a)
  exact eq (mem_singleton.mp n)

def Locked (s : Strategy) (t : ℕ) (U : Finset V) : Prop :=
  burn s t ⊆ U ∧ rim U ⊆ walls s t

theorem chain (g : Guide s t U x) (h : x ∈ rim U) :
    ∃ q B, Keeps s q t ∧ U ⊆ B ∧ B.card ≤ U.card+4 ∧ Locked q (t+4) B := by
  obtain ⟨_,z,u,e⟩ := mem_rim.mp h
  obtain ⟨a,b,c,d,i,j,k,l,w,p,f,v,r⟩ := face e
  obtain ⟨q,hq,ga⟩ := next g u e i p
  obtain ⟨q',hq',gb⟩ := next ga (mem_insert_self x U) i j f
  obtain ⟨q'',hq'',gc⟩ := next gb (mem_insert_self a _) j k v
  obtain ⟨s',hs,gd⟩ := next gc (mem_insert_self b _) k l r
  have keep := join (join (join hq hq' (by omega)) hq'' (by omega)) hs (by omega)
  let B := insert c (insert b (insert a (insert x U)))
  have sub : U ⊆ B := fun _ m => mem_insert_of_mem (mem_insert_of_mem
    (mem_insert_of_mem (mem_insert_of_mem m)))
  have done : d ∈ B ∨ d ∈ walls s' (t+4) := by
    by_cases m : d ∈ U
    · exact Or.inl (sub m)
    rcases mem_insert.mp (g.2 (mem_rim.mpr ⟨m,z,u,w⟩)) with rfl|n
    · exact Or.inl (mem_insert_of_mem (mem_insert_of_mem
        (mem_insert_of_mem (mem_insert_self _ _))))
    exact Or.inr (old keep (by omega) n)
  refine ⟨s',B,keep,sub,?_,?_,?_⟩
  · have s1 := card_insert_le x U
    have s2 := card_insert_le a (insert x U)
    have s3 := card_insert_le b (insert a (insert x U))
    have s4 := card_insert_le c (insert b (insert a (insert x U)))
    unfold B
    omega
  · intro y m
    rcases mem_insert.mp (gd.1 m) with rfl|n
    · exact done.resolve_right (disjoint_left.mp (burn_free s' _) m)
    exact n
  intro y m
  rcases mem_insert.mp (gd.2 m) with rfl|n
  · exact done.resolve_left (mem_rim.mp m).1
  exact n

#print axioms chain
end Bio.hexagonal_grid_firefighter_one_per_turn.Deadlines.Barrier.Seal
```

## Pocket40.lean

```lean
import Seal40
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Deadlines.Barrier.Seal
open Finset Front
variable {s q : Strategy} {t i j : ℕ} {U W : Finset V} {x y z : V}

/-- Once fenced, every continuation stays inside even when no guards
    are placed. The pocket need not have burned throughout. -/
theorem holds (c : Locked s t U) (le : t ≤ i) : Locked s i U := by
  induction i,le using Nat.le_induction with
  | base => exact c
  | succ k lo prev =>
    have guard := prev.2.trans (walls_mono s (Nat.le_succ _))
    refine ⟨?_,guard⟩
    rw [burn_step]
    refine union_subset prev.1 ?_
    intro v m
    obtain ⟨h,b⟩ := mem_sdiff.mp m
    obtain ⟨w,n,y⟩ := mem_biUnion.mp h
    by_contra a
    exact b (guard (mem_rim.mpr ⟨a,w,prev.1 n,y⟩))

theorem cover (sub : burn s t ⊆ U) (gap : (rim U \ walls s t).card ≤ 2) :
    ∃ q B, Keeps s q t ∧ U ⊆ B ∧ B.card ≤ U.card+4 ∧ Locked q (t+5) B := by
  by_cases non : (rim U \ walls s t).Nonempty
  · obtain ⟨x,m⟩ := non
    have eq := card_erase_add_one m
    obtain ⟨w,k⟩ := spare ((rim U \ walls s t).erase x) (by omega)
    have names : rim U ⊆ insert w (insert x (walls s t)) := by
      intro y h
      by_cases hy : y ∈ walls s t
      · exact mem_insert_of_mem (mem_insert_of_mem hy)
      by_cases ne : y = x
      · exact mem_insert_of_mem (mem_insert.mpr (Or.inl ne))
      exact mem_insert.mpr (Or.inl (k _ (mem_erase.mpr ⟨ne,mem_sdiff.mpr ⟨h,hy⟩⟩)))
    obtain ⟨q,B,keep,ins,sz,h⟩ := chain (run sub names) (mem_sdiff.mp m).1
    exact ⟨q,B,join (kept _ _ _) keep (by omega),ins,sz,h⟩
  have locked : Locked s t U := ⟨sub, fun v a => by
    by_contra h
    exact non ⟨v,mem_sdiff.mpr ⟨a,h⟩⟩⟩
  exact ⟨s,U,fun _ _ => rfl,Subset.rfl,by omega,holds locked (by omega)⟩

def rest (s : Strategy) (t : ℕ) : Strategy := fun k => if k < t then s k else fun _ _ => origin

theorem rest_keeps (s : Strategy) (t : ℕ) : Keeps s (rest s t) t :=
  fun k l => by simp [rest,l]

theorem stationary (s : Strategy) (le : t ≤ i) :
    walls (rest s t) i = walls s t := by
  induction i,le using Nat.le_induction with
  | base => exact congrArg Prod.snd (same (rest_keeps s t) le_rfl)
  | succ k lo ih =>
    rw [wall_step]
    have e : rest s t k = fun _ _ => origin := if_neg (not_lt_of_ge lo)
    rw [e,if_pos (origin_burn (rest s t) k)]
    exact ih

/-- A win while keeping even unexposed advance placements, placing
    guards at most five more times, and adding at most four sites to U. -/
theorem close_two (sub : burn s t ⊆ U) (gap : (rim U \ walls s t).card ≤ 2) :
    ∃ q, Keeps s q t ∧ (∀ i, t+5 ≤ i → walls q i = walls q (t+5)) ∧
      Contained (play q (t+5+(U.card - (burn s t).card))) ∧
      (∀ i, (burn q i).card ≤ U.card+4) ∧
      (∀ i, (walls q i).card ≤ (walls s t).card+5) := by
  obtain ⟨r,B,k,inc,sm,c⟩ := cover sub gap
  let q := rest r (t+5)
  have h : Keeps r q (t+5) := rest_keeps _ _
  have keep : Keeps s q t := join k h (by omega)
  have fixed : ∀ i, t+5 ≤ i → walls q i = walls q (t+5) :=
    fun i l => (stationary r l).trans (stationary r (le_refl (t+5))).symm
  have lock : Locked q (t+5) B := by
    unfold Locked burn walls
    rw [same h le_rfl]
    exact c
  have size (i : ℕ) : (burn q i).card ≤ U.card+4 := by
    rcases le_total i (t+5) with m|m
    · exact (card_le_card ((burn_mono q m).trans lock.1)).trans sm
    exact (card_le_card (holds lock m).1).trans sm
  refine ⟨q,keep,fixed,?_,size,?_⟩
  · by_contra late
    have a := slopes late (show t ≤ t+5+(U.card - (burn s t).card) by omega)
    have e : burn q t = burn s t := congrArg Prod.fst (same keep le_rfl)
    rw [e] at a
    have y := size (t+5+(U.card - (burn s t).card))
    omega
  intro i
  have e : walls q t = walls s t := congrArg Prod.snd (same keep le_rfl)
  have cost (j : ℕ) (lo : t ≤ j) : (walls q j).card + t ≤ (walls s t).card+j := by
    induction j,lo using Nat.le_induction with
    | base => rw [e]
    | succ j _ ih =>
      rw [wall_step]
      split
      · omega
      have := card_insert_le (q j (burn q j) (walls q j)) (walls q j)
      omega
  have b := cost (t+5) (by omega)
  rcases le_total i (t+5) with l|l
  · exact (card_le_card (walls_mono q l)).trans (by omega)
  rw [fixed i l]
  omega

theorem game_iff :
    (∃ (s : Strategy) (m : ℕ), Contained (play s m)) ↔
      ∃ s t U, burn s t ⊆ U ∧ (rim U \ walls s t).card ≤ 2 := by
  constructor
  · rintro ⟨s,m,h⟩
    exact ⟨s,m,burn s m,Subset.rfl,by rw [sdiff_eq_empty_iff_subset.mpr (rim_walls h)];decide⟩
  rintro ⟨s,t,U,h,g⟩
  obtain ⟨q,_,_,b,_⟩ := close_two h g
  exact ⟨q,_,b⟩

#print axioms cover
#print axioms close_two
#print axioms game_iff
end Bio.hexagonal_grid_firefighter_one_per_turn.Deadlines.Barrier.Seal
```

## Water40.lean

```lean
import Pocket40
/-!
Residual escape network, where paid sites have capacity zero.
Arbitrary threshold, independent of the horizon.
-/
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Deadlines.Barrier.Seal
open Finset HoneycombFlow Port
def arc (W S P : Finset V) (K : ℕ) : Port → Port → ℤ
  | source, gateOut x => if x ∈ S then K else 0
  | gateOut x, sink => if x ∈ W then 0 else K
  | gateOut x, gateIn y => if y ∈ nbrs x then K else 0
  | gateIn x, gateOut y => if x = y ∧ x ∉ P then 1 else 0
  | _, _ => 0

variable {W S U P : Finset V} {K : ℕ} {D : Finset Port} {x : V}

theorem positive_arc (W S P : Finset V) (K : ℕ) (i j : Port) :
    0 ≤ arc W S P K i j := by
  cases i <;> cases j <;> simp only [arc] <;> omega

def protect (W S P : Finset V) (K : ℕ) :=
  Block (graph W) (arc W S P K) source sink (K)

theorem row_pay (W S P : Finset V) (K : ℕ) (D : Finset Port) (i j : Port)
    (out : j ∈ graph W \ D) :
    arc W S P K i j ≤ ∑ v ∈ graph W \ D, arc W S P K i v :=
  single_le_sum (f:=arc W S P K i) (fun v _ => positive_arc _ _ _ _ _ v) out

theorem no_cross (small : across (graph W) (arc W S P K) D < (K:ℤ))
    {i j : Port} (a : i ∈ D) (b : j ∈ graph W)
    (e : arc W S P K i j = K) : j ∈ D := by
  by_contra miss
  have cap : arc W S P K i j ≤ across (graph W) (arc W S P K) D :=
    (row_pay W S P K D i j (mem_sdiff.mpr ⟨b,miss⟩)).trans
      (single_le_sum (f:=fun r => ∑ v ∈ graph W \ D, arc W S P K r v)
        (fun _ _ => sum_nonneg fun _ _ => positive_arc _ _ _ _ _ _) a)
  omega

theorem decode (fit : S ⊆ W) (cheap : protect W S P K) :
    ∃ U ⊆ W, S ⊆ U ∧ (rim U \ P).card < K := by
  obtain ⟨D,_,a,b,lt⟩ := cheap
  let U := W.filter (fun x => gateOut x ∈ D)
  have take : ∀ x, gateOut x ∈ D → x ∈ W := by
    intro x h
    by_contra miss
    exact b (no_cross lt h (dst W) (by simp [arc,miss]))
  have inU : S ⊆ U := by
    intro x h
    exact mem_filter.mpr ⟨fit h,no_cross lt a (right_node (mem_union_left _ (fit h)))
      (by simp [arc,h])⟩
  have sub : U ⊆ W := filter_subset _ _
  have inside : ∀ x ∈ rim U, gateIn x ∈ D ∧ gateOut x ∈ graph W \ D := by
    intro x e
    obtain ⟨away,v,j,r⟩ := mem_rim.mp e
    have z : x ∈ closed W := mem_union_right _ (mem_biUnion.mpr ⟨v,sub j,r⟩)
    refine ⟨no_cross lt (mem_filter.mp j).2 (left_node z) (by simp [arc,r]),?_⟩
    exact mem_sdiff.mpr ⟨right_node z,fun h => away (mem_filter.mpr ⟨take x h,h⟩)⟩
  refine ⟨U,sub,inU,?_⟩
  let row := fun i => ∑ v ∈ graph W \ D, arc W S P K i v
  have low : ((rim U \ P).card:ℤ) ≤ ∑ i ∈ (rim U \ P).image gateIn, row i := by
    rw [sum_image (by intro x _ y _ e;exact Port.gateIn.inj e)]
    have card : ((rim U \ P).card:ℤ) = ∑ _x ∈ rim U \ P, (1:ℤ) := by simp
    rw [card]
    refine sum_le_sum ?_
    intro x h
    have z := row_pay W S P K D (gateIn x) (gateOut x) (inside x (mem_sdiff.mp h).1).2
    simpa [row,arc,(mem_sdiff.mp h).2] using z
  have part : (rim U \ P).image gateIn ⊆ D := by
    intro i e
    obtain ⟨x,h,rfl⟩ := mem_image.mp e
    exact (inside x (mem_sdiff.mp h).1).1
  have hi : (∑ i ∈ (rim U \ P).image gateIn, row i) ≤ across (graph W) (arc W S P K) D :=
    sum_le_sum_of_subset_of_nonneg part (fun _ _ _ => sum_nonneg fun _ _ =>
      positive_arc _ _ _ _ _ _)
  omega

theorem null_pay (a : S ⊆ U) (sub : U ⊆ W)
    {i j : Port} (mem : i ∈ bank U) (miss : i ∉ (rim U \ P).image gateIn)
    (out : j ∉ bank U) : arc W S P K i j = 0 := by
  cases i with
  | source =>
    cases j with
    | gateOut x =>
      have : x ∉ S := fun h => out (out_bank.mpr (a h))
      simp [arc,this]
    | _ => rfl
  | sink => rfl
  | gateIn x =>
    cases j with
    | gateOut y =>
      by_cases ne : x = y ∧ x ∉ P
      · obtain ⟨rfl,off⟩ := ne
        have f : x ∉ U := fun h => out (out_bank.mpr h)
        have v : x ∈ rim U := mem_sdiff.mpr ⟨(mem_union.mp (in_bank.mp mem)).resolve_left f,f⟩
        exact (miss (mem_image_of_mem _ (mem_sdiff.mpr ⟨v,off⟩))).elim
      simp [arc,ne]
    | _ => rfl
  | gateOut x =>
    have k := out_bank.mp mem
    cases j with
    | sink => simp [arc,sub k]
    | gateIn y =>
      have no : y ∉ nbrs x := fun h => out (in_bank.mpr
        (mem_union_right _ (mem_biUnion.mpr ⟨x,k,h⟩)))
      simp [arc,no]
    | _ => rfl

theorem bank_pay (P : Finset V) (a : S ⊆ U) (sub : U ⊆ W) (K : ℕ) :
    across (graph W) (arc W S P K) (bank U) = (rim U \ P).card := by
  have part : (rim U \ P).image gateIn ⊆ bank U := by
    intro i e
    obtain ⟨z,h,rfl⟩ := mem_image.mp e
    exact in_bank.mpr (rim_closed (mem_sdiff.mp h).1)
  unfold across
  rw [←sum_subset part (fun i hi miss =>
    sum_eq_zero (fun _ hv => null_pay a sub hi miss (mem_sdiff.mp hv).2))]
  rw [sum_image (by intro x _ y _ e;exact Port.gateIn.inj e)]
  have card : ((rim U \ P).card:ℤ) = ∑ _x ∈ rim U \ P, (1:ℤ) := by simp
  rw [card]
  refine sum_congr rfl ?_
  intro x h
  have out : gateOut x ∈ graph W \ bank U := mem_sdiff.mpr
    ⟨right_node (closed_mono sub (rim_closed (mem_sdiff.mp h).1)),fun e => (mem_rim.mp (mem_sdiff.mp h).1).1 (out_bank.mp e)⟩
  rw [sum_eq_single_of_mem (gateOut x) out]
  · simp [arc,(mem_sdiff.mp h).2]
  intro j _ ne
  cases j with
  | gateOut y =>
    have k : x ≠ y := fun e => ne (congrArg gateOut e.symm)
    simp [arc,k]
  | _ => rfl

def Route (W S P : Finset V) (K : ℕ) :=
  ∃ f, Carries (graph W) (arc W S P K) source sink K f

theorem route_iff (fit : S ⊆ W) :
    (∃ U ⊆ W, S ⊆ U ∧ (rim U \ P).card < K) ↔ ¬ Route W S P K := by
  rw [←show protect W S P K ↔ ¬ Route W S P K from
    mincut (positive_arc W S P K) (src W) sink K]
  constructor
  · rintro ⟨_,h,a,r⟩
    refine ⟨bank _,bank_graph h,mem_insert_self _ _,by simp [bank],?_⟩
    rw [bank_pay P a h]
    exact_mod_cast r
  exact decode fit


/-- Every position of a non-winnable game has three residual flow units
    through any finite observation window that contains the fire. -/
theorem robust :
    (¬ ∃ (s : Strategy) (m : ℕ), Contained (play s m)) ↔
    ∀ (s : Strategy) (t : ℕ) (W : Finset V), burn s t ⊆ W →
      Route W (burn s t) (walls s t) 3 := by
  rw [game_iff]
  constructor
  · intro no s t W sub
    by_contra cut
    obtain ⟨U,_,h,g⟩ := (route_iff sub).mpr cut
    exact no ⟨s,t,U,h,by omega⟩
  rintro all ⟨s,t,U,h,g⟩
  exact (route_iff h).mp ⟨U,Subset.rfl,h,by omega⟩ (all s t U h)

/-- An early shortage can be exploited even with fewer than t defenses
    exposed. Here we are allowed to retime defenses already requested. -/
theorem charge (s : Strategy) (t : ℕ) (W : Finset V) (h : burn s t ⊆ W)
    (P : Finset V) (inc : exposed s t ⊆ P) (avoid : Disjoint (burn s t) P)
    (no : ¬Wins (t+5)) : Route W (burn s t) P (t+3-P.card) := by
  by_contra cut
  obtain ⟨U,_,f,g⟩ := (route_iff h).mpr cut
  have c : Encloses (burn s t) t (U \ P) := by
    unfold Encloses
    rw [inside_game s le_rfl,exact_exposed]
    exact ⟨fun x a => mem_sdiff.mpr ⟨f a,fun b => disjoint_left.mp avoid a b⟩,
      disjoint_left.mpr fun _ a b => (mem_sdiff.mp a).2 (inc b)⟩
  have sub : rim (U \ P) ⊆ (rim U \ P) ∪ P := by
    intro x e
    obtain ⟨out,z,m,k⟩ := mem_rim.mp e
    by_cases p : x ∈ P
    · exact mem_union_right _ p
    exact mem_union_left _ (mem_sdiff.mpr ⟨mem_rim.mpr
      ⟨fun a => out (mem_sdiff.mpr ⟨a,p⟩),z,(mem_sdiff.mp m).1,k⟩,p⟩)
  have := (card_le_card sub).trans (card_union_le _ _)
  exact no (escape_any (possible s t) c (by omega))

#print axioms charge
#print axioms route_iff
#print axioms robust
end Bio.hexagonal_grid_firefighter_one_per_turn.Deadlines.Barrier.Seal
```

## Window40.lean

```lean
import Water40
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Deadlines.Barrier.Seal
open Finset Front
variable {U W S P : Finset V} {n k : ℕ}

/-- Retain all visits to the guards when replacing U by a
    minimum boundary completion of the smaller anchored set. -/
theorem clip (fit : S ∪ closed P ⊆ Geom.box n) (sep : Disjoint S P)
    (sub : S ⊆ U) :
    ∃ B ⊆ hull (Geom.box n) (S ∪ closed P), S ⊆ B ∧ Disjoint B P ∧
      (rim B \ P).card ≤ (rim U \ P).card := by
  let V₀ := U \ P
  have clean : Disjoint V₀ P := disjoint_left.mpr fun _ x y => (mem_sdiff.mp x).2 y
  have hit : S ⊆ V₀ := fun x m => mem_sdiff.mpr ⟨sub m,fun p => disjoint_left.mp sep m p⟩
  let T := S ∪ (V₀ ∩ closed P)
  have stay : T ⊆ V₀ := union_subset hit inter_subset_left
  have box : T ⊆ S ∪ closed P := union_subset_union (Subset.refl _) inter_subset_right
  obtain ⟨B,o⟩ := outer_exists (Disjoint.mono_left stay clean)
  have key : T ⊆ B := o.1.1.1
  have outside : Disjoint B P := o.1.1.2
  have best : (rim B).card ≤ (rim V₀).card := o.1.2 V₀ ⟨stay,clean⟩
  have inBox := inside_hull o.1 (box.trans fit)
  have range : B ⊆ hull (Geom.box n) (S ∪ closed P) := by
    intro x m
    obtain ⟨a,b⟩ := mem_filter.mp (inBox m)
    refine mem_filter.mpr ⟨a,fun d => ?_⟩
    obtain ⟨y,h,k⟩ := b d
    exact ⟨y,box h,k⟩
  have count : rim V₀ ∩ P ⊆ rim B ∩ P := by
    intro x m
    obtain ⟨a,b⟩ := mem_inter.mp m
    obtain ⟨_,y,h,k⟩ := mem_rim.mp a
    have t : y ∈ T := mem_union_right _ (mem_inter.mpr
      ⟨h,mem_union_right _ (mem_biUnion.mpr ⟨x,b,reverse_nbr k⟩)⟩)
    exact mem_inter.mpr ⟨mem_rim.mpr ⟨fun f => disjoint_left.mp outside f b,y,key t,k⟩,b⟩
  have lose : rim V₀ \ P ⊆ rim U \ P := by
    intro x m
    obtain ⟨a,b⟩ := mem_sdiff.mp m
    obtain ⟨d,y,h,k⟩ := mem_rim.mp a
    exact mem_sdiff.mpr ⟨mem_rim.mpr ⟨fun f => d (mem_sdiff.mpr ⟨f,b⟩),
      y,(mem_sdiff.mp h).1,k⟩,b⟩
  refine ⟨B,range,fun _ h => key (mem_union_left _ h),outside,?_⟩
  have := card_sdiff_add_card_inter (rim B) P
  have := card_sdiff_add_card_inter (rim V₀) P
  have := card_le_card count
  have := card_le_card lose
  omega

theorem test_window (fit : S ∪ closed P ⊆ Geom.box n) (sep : Disjoint S P) :
    (∃ U, S ⊆ U ∧ (rim U \ P).card < k) ↔
     ¬ Route (hull (Geom.box n) (S ∪ closed P)) S P k := by
  have h : S ⊆ hull (Geom.box n) (S ∪ closed P) :=
    Subset.trans subset_union_left (encl fit)
  rw [←route_iff h]
  constructor
  · rintro ⟨U,s,c⟩
    obtain ⟨B,m,l,_,v⟩ := clip fit sep s
    exact ⟨B,m,l,lt_of_le_of_lt v c⟩
  rintro ⟨U,_,s,c⟩
  exact ⟨U,s,c⟩

theorem win_on_cut {s : Strategy} {t : ℕ}
    (fit : burn s t ∪ closed (walls s t) ⊆ Geom.box n)
    (cut : ¬Route (hull (Geom.box n) (burn s t ∪ closed (walls s t)))
      (burn s t) (walls s t) 3) :
    ∃ q, Keeps s q t ∧ (∀ i, t+5 ≤ i → walls q i = walls q (t+5)) ∧
      ∃ m, Contained (play q m) ∧ (walls q m).card ≤ (walls s t).card+5 := by
  obtain ⟨U,h,g⟩ := (test_window fit (burn_free s t)).mpr cut
  obtain ⟨q,a,b,c,_,p⟩ := close_two h (by omega)
  exact ⟨q,a,b,_,c,p _⟩

#print axioms clip
#print axioms test_window
#print axioms win_on_cut
end Bio.hexagonal_grid_firefighter_one_per_turn.Deadlines.Barrier.Seal
```

## Sparks40.lean

```lean
import Gate39
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Deadlines.Barrier
open Finset Shadow Front
variable {s : Strategy} {n t m K : ℕ}

/-- The difference between the actual boundary and its cheapest finite
    completion is allowed. No assumption on optimality of the play. -/
theorem wave_price (s : Strategy) (n : ℕ) :
    (burn s n).card + perimeter s n ≤ (burn s (n+1)).card + (seen s n).card := by
  have cost : perimeter s n ≤ (rim (burn s n)).card := by
    apply (outer_zone s n).1.2
    exact ⟨Subset.rfl, known s n⟩
  have inc : closed (burn s n) ⊆ burn s (n+1) ∪ seen s n := by
    intro x h
    rcases mem_union.mp h with a|a
    · exact mem_union_left _ (burn_mono s (Nat.le_succ _) a)
    obtain ⟨v,l,j⟩ := mem_biUnion.mp a
    rcases spread l j with b|b
    · exact mem_union_left _ b
    exact mem_union_right _ (mem_inter.mpr ⟨a,b⟩)
  have z := (card_le_card inc).trans (card_union_le _ _)
  rw [closed_count] at z
  omega

theorem two_wave (no : ¬ Wins (n+5)) (s : Strategy) :
    (burn s n).card + 2 + (n+1-(seen s n).card) +
      (perimeter s n - (n+3)) ≤ (burn s (n+1)).card := by
  have := wave_price s n
  have := toll no s
  have := seen_le s n
  omega

def unused (s : Strategy) (t : ℕ) := ∑ j ∈ range t, (j+1-(seen s j).card)

noncomputable def excess (s : Strategy) (t : ℕ) := ∑ j ∈ range t, (perimeter s j - (j+3))

theorem tally (no : ¬ Wins (t+4)) (s : Strategy) :
    1 + 2*t + unused s t + excess s t ≤ (burn s t).card := by
  induction t with
  | zero =>
    have h := card_pos.mpr ⟨origin,origin_burn s 0⟩
    simpa [unused,excess] using h
  | succ n ih =>
    have base := ih (fun h => no (wins_mono h (by omega)))
    have step := two_wave (n:=n) no s
    unfold unused excess at *
    rw [sum_range_succ,sum_range_succ]
    omega

theorem single_wave :
    (∃ (s : Strategy) (m : ℕ), Contained (play s m)) ↔
      ∃ (s : Strategy) (t : ℕ), (burn s (t+1) \ burn s t).card ≤ 1 := by
  constructor
  · rintro ⟨s,m,h⟩
    exact ⟨s,m,by rw [freeze h (Nat.le_succ _),sdiff_self];decide⟩
  rintro ⟨s,n,h⟩
  by_contra no
  have bad : ¬ Wins (n+5) := by
    rintro ⟨q,m,c,_⟩
    exact no ⟨q,m,c⟩
  have j := two_wave bad s
  rw [card_sdiff_of_subset (burn_mono s (show n ≤ n+1 by omega))] at h
  omega

theorem dichotomy :
    (¬ ∃ (s : Strategy) (m : ℕ), Contained (play s m)) ↔
      ∀ (s : Strategy) (t : ℕ), 1 + 2*t + unused s t + excess s t ≤ (burn s t).card := by
  constructor
  · intro no s t
    exact tally (by rintro ⟨q,m,h,_⟩;exact no ⟨q,m,h⟩) s
  rintro all ⟨s,m,h⟩
  have := all s (burn s m).card
  have := card_le_card (Deadlines.upper h (burn s m).card)
  omega

#print axioms wave_price
#print axioms two_wave
#print axioms tally
#print axioms single_wave
#print axioms dichotomy
end Bio.hexagonal_grid_firefighter_one_per_turn.Deadlines.Barrier
```
