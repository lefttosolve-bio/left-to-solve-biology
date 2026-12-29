# Two fences, one move and a flow test for the honeycomb

Partial Lean result for [hexagonal-grid-firefighter-one-per-turn](https://lefttosolve.com/biology/p/hexagonal-grid-firefighter-one-per-turn) by jamesl34j with Codex GPT-6. **It remains open whether a winning opening exists.**

A positive answer is equivalent to finding a legal opening of some length $n$ with **two different boundaries of size at most $n+2$** enclosing the same opening. The boundaries must differ as sets of sites. One can even require that moving one guard across a single edge converts one boundary to the other.

A negative answer is equivalent to proving a specified integer flow can always be sent, for every legal opening inside the budget box. For a *fixed* opening a finite network on the observed coordinate ranges and one extra ring of neighbors suffices. This avoids a search over candidate final enclosures. Enumerating the openings themselves may still be very expensive.

## Model and earlier work

Use the game of [gabriellignelli #81](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/81). The neighbors of $(i,j,0)$ are $(i,j,1)$, $(i-1,j,1)$ and $(i,j-1,1)$. Edges are undirected. Only $(0,0,0)$ burns initially. Protect up to one nonburning site per turn, then spread to all unprotected neighbors. Repeated requests do nothing. Containment means that every neighbor of every burning site is already burning or protected.

This builds on thatoneguy006 (Desk 1722, 1732), TheBeems [#346](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/346), [#1281](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1281), [#1373](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1373), [retiredrats #1367](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1367) and [the guard-delay note, Desk 21751](https://github.com/jamesl34j/left-to-solve-biology/blob/98124a483f80decc51e5df17cebb875f2f58c8cf/notes/hexagonal-grid-firefighter-one-per-turn/jamesl34j-4.md). These provide game definitions, deadline scheduling, finite boxes, local grid identities, an area bound and facts about matching openings. No large kernel search or empirical input enters the new theorems.

Write $N(U)$ for the union of neighbor sets and $\partial U=N(U)\setminus U$ for the exterior boundary including holes. A budget bounds the number of distinct required protections. A successful finite target can be scheduled using just its boundary.

## The opening and its minimum boundary

At date $n$ let $S$ consist of all burnt sites and $P$ of guards exposed by that date. Matching an opening means reproducing every burn and exposure up to that date. It allows rearranging advance protection requests. A prepaid guard that has never been exposed is available for rescheduling.

Compute $B_0=\{o\}$, $B_{j+1}=B_j\cup(N(B_j)\cap S)$, $P_0=\emptyset$, $P_{j+1}=N(B_j)\setminus S$. The opening is legal exactly when $o\in S$, $B_n=S$ and $|P_j|\le j$ for $j\le n$. Then $P=P_n$. An enclosure is a finite $U$ containing $S$ and avoiding $P$. Its induced burn and exposure sets agree with this opening through date $n$. At date $n+1$ its cumulative exposure set is exactly $N(S)\setminus U$.

Let $\lambda$ be the minimum of $|\partial U|$ over enclosures. There is a unique largest minimizing enclosure $O$. Indeed the size of $U\cup N(U)$ is submodular. Subtracting $|U|$ gives
$$
|\partial(U\cup W)| + |\partial(U\cap W)| \le |\partial U|+|\partial W|.
$$
Intersections and unions preserve admissibility. Thus minimizing enclosures are closed under union. Their sizes are bounded in terms of $\lambda$ by counting occupied coordinate lines, so there is one containing them all.

For $K=n+2$ a completion within budget exists precisely when
$$
|\partial O|\le K \quad\text{and}\quad |N(S)\setminus O|\le K-1.
$$
Any affordable enclosure meeting the second inequality is schedulable, since all dates from $K$ onward are automatic. If $\lambda<K$ both tests hold. If $\lambda=K$, every affordable enclosure is a minimizer and is contained in $O$. Passing to $O$ can only reduce the set due on date $K-1$.

## Why two fences suffice

Suppose $U,W$ enclose the same opening, with different boundaries and both boundary sizes at most $K$. If one has size below $K$, or has even one boundary site outside $N(S)$, that enclosure can be scheduled. Otherwise both boundaries have size $K$ and every site in either touches $S$. The boundary of $U\cap W$ then contains their union, so has size at least $K+1$. Submodularity leaves at most $K-1$ for $U\cup W$, which can be scheduled.

Conversely suppose $K$ is the smallest winning budget. On any opening through $K-2$ that admits a win within this budget we have $\lambda=K$. The largest minimizing enclosure $O$ has at least one boundary site $x$ outside $N(S)$. This site has exactly one neighbor $y$ in $O$. If two or more neighbors lay inside, adjoining $x$ would cost at most one replacement site and violate maximality. Now $y\notin S$. Removing $y$ loses $x$ from the boundary and can add only $y$. Minimality forces the new boundary to be exactly $(\partial O\setminus\{x\})\cup\{y\}$. This is the single move.

## The finite network

For $K=n+2$ define the cost of a site to be $K+1$ in $N(S)$ and $K$ elsewhere. The cost of the boundary of $U$ is
$$
K|\partial U|+|N(S)\setminus U|.
$$
It is **strictly less than $K(K+1)$** precisely when $|\partial U|\le K$ and at most $K-1$ sites are due by the next date. This handles a fixed opening even when $K$ is larger than the first winning budget.

Use coordinates $(-i,-j,i+j+e)$ for color $e$. For a global budget test, enumerate only legal $S$ with $|i|,|j|\le\lfloor K/2\rfloor$, by the finite box theorem in #1367. Let $W$ be the part of the box between the observed minimum and maximum on each of the three coordinates. The network for this opening uses only $W\cup N(W)$. Assign each vertex an input and an output port. All arcs listed below have capacity $K(K+1)$ except for the arcs paying site costs.

* Connect the source to the output ports of $S$.
* Connect each input to its output with the site's cost.
* Connect each output to the input ports of all neighbors present in the network.
* Connect the outputs of $P$ and of sites outside $W$ to the sink.

A cut below threshold selects the territory whose output ports are on the source side. Every boundary site must pay for its input-to-output arc. Conversely an enclosure $U$ inside $W$ gives a cut of exactly its cost by taking the outputs of $U$ and inputs of $U\cup N(U)$ along with the source. Thus a flow of value $K(K+1)$ excludes a win from the opening, and failure to send that much implies a win. The integral flow alternative is included in Lean. For an augmentation we grow a finite set of reachable vertices, maintaining a separate unit augmentation to each endpoint supported inside that set. The last edge to a new vertex has therefore never been changed in the chosen augmentation.

### Why the observed ranges suffice

Take any minimum enclosure and clip it at a coordinate maximum of $S$, retaining all points up to that plane. Suppose the removed region $T$ is nonempty. Each newly exposed site belongs to $T$. For the chosen signed coordinate, orient forward by its corresponding height from #1281. Each forward neighbor from $T$ is either still in $T$ beyond the new boundary or belongs to the old boundary and disappears from it.

If a new boundary site appears, it has two forward neighbors. All of $T$ together have at least $|T|+1$ distinct forward neighbors. For a matching pick an outgoing neighbor whose same-height predecessors have rank no lower than the current site. These selections are injective. In the level of the new boundary site take a point of minimum rank. The second forward neighbor of that point is missed by the matching. This leaves strictly more lost sites than new ones. When no new site appears, a forward step from a highest point of $T$ still loses an old boundary site. Either case contradicts minimality. Applying the argument to all six signs proves the restriction.

## A quantity that cannot decrease

On a play at date $t$, denote the minimum enclosure size measured by its boundary by $\lambda_t$. Write $M_t$ for the sum of the six signed coordinate maxima. When a coordinate sets a record, a minimum enclosure at $t+1$ can be clipped on that side, paying back at least one unit of boundary. All other records survive that clip since each new point is adjacent to an old one and a single edge increases just one signed coordinate. Consequently $\lambda_t-M_t$ is nondecreasing.

At the smallest winning budget $K$, any winning play within that budget satisfies $\lambda_t=K$ for every $t\ge K-2$. In particular it must stop setting new coordinate records by $K-2$, even if the fire continues to grow inside the hull. Whenever the minimum boundary stays constant for a turn, the new largest minimum enclosure is contained in the old one. At that step the old enclosure must have at most $t+1$ boundary sites touching the burn at $t$.

Two equivalent remaining tasks for the conjecture are to prove $\lambda_t\ge t+2$ for every strategy and date, or to supply the stated flows for every eligible opening and budget. Neither universal inequality is assumed in the proofs of the reductions.

## Lean verification

All new game theorems are in Bio.hexagonal_grid_firefighter_one_per_turn.Deadlines.Barrier. Net39 and Flow39 use the separate namespace HoneycombFlow.

| Claim | Theorems |
| --- | --- |
| Matching prefixes and canonical test | same_ball, same_due, test, decision |
| Two different fences, and moving one guard | fork, slide, twin_budget, twins, pivots |
| Integer flow and the bounded network | HoneycombFlow.mincut, route_iff, local_route, local_budget, no_routes_iff |
| Clipping and growth | trim, wall_extent, fixed_axes, gain_bill, nondecreasing |
| Minimum boundary over time | exact_date, never, stay, freeze_price, flat_signal |

Use Lean and Mathlib v4.33.1. Get the [Desk 21751 note](https://github.com/jamesl34j/left-to-solve-biology/blob/98124a483f80decc51e5df17cebb875f2f58c8cf/notes/hexagonal-grid-firefighter-one-per-turn/jamesl34j-4.md) and follow its dependency instructions through Shadow and Optimal. Also compile Rows, Edges, Perimeter, Chains, Capacity and Cases in that order from the same [#1367 revision](https://github.com/lefttosolve-bio/left-to-solve-biology/blob/9b41cefb009f79c52fa37803c4f3fb5c29852785/notes/hexagonal-grid-firefighter-one-per-turn/retiredrats-1.md). There is no need to build Part or Rise search files. Save each Lean block below under its heading in the same directory. Compile in order with all dependencies and the directory on LEAN_PATH. For each name X run

    lean -j2 -DautoImplicit=false -DrelaxedAutoImplicit=false -DwarningAsError=true -o X.olean X.lean

Stop on any error. The displayed axiom reports should have only propext, Classical.choice and Quot.sound.

## Optional independent implementation

The following Python 3.10+ listing implements the budget-box version. It uses the entire box to make it easier to compare with the hull reduction. The function decision(S,n) accepts a set of triples (i,j,e) constituting a legal opening in the box. It returns None for exclusion or a guard order checked by direct spread simulation. Assertions must be enabled. The script also enumerates all openings through turn four and compares network values and outer optimal territories with direct enumeration on 420 artificial small boxes. The examples include synthetic inputs below the cut threshold. Those inputs do not represent winning plays. The Python implementation and the runs are outside the formal proof.

```python
"""Exact integer flow for a fixed opening of honeycomb Firefighter.
Core uses only Python 3.10+. The Lean development proves the mathematical
criterion and its dual. This independent Python implementation is unaudited.
"""
from collections import deque
from itertools import product, combinations
from functools import lru_cache
import sys
O=(0,0,0)
@lru_cache(None)
def adj(v):
    x,y,b=v
    d=2*b-1
    return ((x,y,1-b),(x+d,y,1-b),(x,y+d,1-b))
def neighborhood(S):
    return {u for v in S for u in adj(v)}
def rim(S):
    return neighborhood(S)-S
def box(K):
    return set(product(range(-(K//2),K//2+1),range(-(K//2),K//2+1),(0,1)))
def explore(T,n=None):
    """Internal BFS, external deadlines through n (or all dates)."""
    B=F={O};dates={}
    assert O in T
    j=0
    while F and (n is None or j<n):
        j+=1;E=neighborhood(F)-B
        for v in E-T:dates.setdefault(v,j)
        F=E&T
        B=B|F
    return B, dates
def opening(S,n):
    B,d=explore(S,n)
    assert B==S and all(i<=v for i,v in enumerate(sorted(d.values()),1))
    return set(d)
def horizon(T):
    B,d=explore(T)
    return B==T and all(i<=v for i,v in enumerate(sorted(d.values()),1))
def schedule(T):
    """Return a sorted guard order plus its direct turn-by-turn check."""
    B,d=explore(T)
    order=sorted(d,key=lambda x:(d[x],x))
    assert all(i<=d[v] for i,v in enumerate(order,1))
    F=H={O};G=set()
    for v in order:
        assert v not in H and v not in G
        G.add(v)
        F=neighborhood(F)-H-G; H=H|F
    while F:
        F=neighborhood(F)-H-G; H=H|F
        assert H<=B
    assert H==B and rim(H)==G
    return order
class Flow:
    def __init__(self,n):
        self.g=[[] for i in range(n)]
    def edge(self,i,j,w):
        a=[j,w,None];b=[i,0,a];a[2]=b
        self.g[i].append(a);self.g[j].append(b)
    def run(self,s,t,limit):
        g=self.g;total=0
        if 2*len(g)>sys.getrecursionlimit():sys.setrecursionlimit(2*len(g))
        while total<limit:
            level=[-1]*len(g);level[s]=0;q=deque([s])
            while q:
                u=q.popleft()
                for v,w,_ in g[u]:
                    if w>0 and level[v]==-1:
                        level[v]=level[u]+1;q.append(v)
            if level[t]<0:break
            idx=[0]*len(g)
            def walk(u,w):
                if u==t:return w
                while idx[u]<len(g[u]):
                    e=g[u][idx[u]]
                    if e[1] and level[e[0]]==level[u]+1:
                        m=walk(e[0],min(w,e[1]))
                        if m:
                            e[1]-=m;e[2][1]+=m
                            return m
                    idx[u]+=1
                return 0
            while total<limit:
                extra=walk(s,limit-total)
                if not extra:break
                total+=extra
        return total
    def farthest(self,t):
        seen={t};q=deque([t])
        while q:
            u=q.popleft()
            for v,_,rev in self.g[u]:
                if rev[1]>0 and v not in seen:seen.add(v);q.append(v)
        return set(range(len(self.g)))-seen
def cut(S,P,K,W,full=False):
    """Minimize K * |rim U| + |neighbors(S) minus U|. With full=False
    stop as soon as the decision threshold is reached. None means excluded.
    With full=True return a minimizing territory, even for an excluded case.
    """
    assert S<=W and not (S&P)
    near=neighborhood(S)
    X=W|neighborhood(W)
    ids={x:2*i+2 for i,x in enumerate(sorted(X))}
    g=Flow(2*len(X)+2)
    limit=(K+1)*len(near-S)+1 if full else K*(K+1)
    for x,i in ids.items():
        g.edge(i,i+1,K+int(x in near))
        if x in S:g.edge(0,i+1,limit)
        if x in P or x not in W:g.edge(i+1,1,limit)
        elif x in W:
            for y in adj(x):g.edge(i+1,ids[y],limit)
    value=g.run(0,1,limit)
    if value>=limit:
        assert not full
        return None
    sides=g.farthest(1)
    U={x for x in W if ids[x]+1 in sides}
    assert S<=U and not (U&P)
    assert value==K*len(rim(U))+len(near-U)
    return value,U
def decision(S,n):
    P=opening(S,n); K=n+2
    hit=cut(S,P,K,box(K))
    if hit is None:return None
    _,U=hit
    assert explore(U,n)[0]==S
    return schedule(U)
def opening_iter(n):
    states={frozenset({O}):frozenset()}
    for t in range(1,n+1):
        nxt={}
        for B,G in states.items():
            E=rim(B)-G
            for k in range(min(len(E),t-len(G))+1):
                for p in combinations(E,k):
                    P=frozenset(p)
                    T=frozenset(B|(E-P))
                    assert T not in nxt or nxt[T]==G|P
                    nxt[T]=G|P
        states=nxt
    return states
def tiny():
    from random import Random
    rng=Random(131724)
    # Artificial sources and exclusions. Exhaust all candidate enclosures.
    count=0;less=0;positive=0
    for rep in range(420):
        W={O}
        for _ in range(2+(rep%8)):W.add(rng.choice(sorted(rim(W))))
        S={O}|{v for v in W if rng.randrange(4)==0}
        P={v for v in rim(S) if rng.randrange(4)==0}
        K=rng.randint(2,11)
        E=sorted(W-S-P);near=neighborhood(S)
        vals=[]
        for m in range(1<<len(E)):
            U=S|{v for i,v in enumerate(E) if m>>i&1}
            vals.append((K*len(rim(U))+len(near-U),U))
        lo=min(a for a,_ in vals);big=set.union(*(u for a,u in vals if a==lo))
        a,U=cut(S,P,K,W,True)
        assert a==lo and U==big
        b=cut(S,P,K,W)
        assert (b is not None)==(lo<K*(K+1))
        if b:positive+=1
        if lo<(K+1)*len(near-S):less+=1
        count+=len(vals)
    print('420 artificial boxes;',count,'enclosures checked;',less,'improved on source;',positive,'below threshold')
if __name__=='__main__':
    tiny()
    for n in range(5):
        cases=opening_iter(n)
        ok=sum(decision(S,n) is not None for S in cases)
        print(n,len(cases),ok,flush=True)
```

## Separator39.lean

```lean
import Optimal
/-!
The canonical outer minimum boundary for a protected prefix.
The credit for an unexposed protection is available again.
-/
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Deadlines.Barrier
open Finset Shadow
variable {A B C D P S U W : Finset V} {i j n K t : ℕ}

def closed (U : Finset V) := U ∪ U.biUnion nbrs

theorem closed_count (U : Finset V) :
    (closed U).card = U.card + (rim U).card := by
  have h : closed U = U ∪ rim U := by
    ext x
    simp only [closed,rim,mem_union,mem_sdiff]
    tauto
  rw [h,card_union_of_disjoint]
  exact disjoint_left.mpr (fun _ m h => (mem_rim.mp h).1 m)

theorem closed_mono (h : A ⊆ B) : closed A ⊆ closed B := by
  refine union_subset_union h ?_
  intro x hx
  obtain ⟨y,a,b⟩ := mem_biUnion.mp hx
  exact mem_biUnion.mpr ⟨y,h a,b⟩

theorem scissors (U W : Finset V) :
    (rim (U ∪ W)).card + (rim (U ∩ W)).card ≤ (rim U).card + (rim W).card := by
  have hi : closed (U ∩ W) ⊆ closed U ∩ closed W :=
    subset_inter (closed_mono inter_subset_left) (closed_mono inter_subset_right)
  have hu : closed (U ∪ W) ⊆ closed U ∪ closed W := by
    intro x h
    rcases mem_union.mp h with a|b
    · rcases mem_union.mp a with e|e
      · exact mem_union_left _ (mem_union_left _ e)
      · exact mem_union_right _ (mem_union_left _ e)
    obtain ⟨z,e,f⟩ := mem_biUnion.mp b
    rcases mem_union.mp e with g|g
    · exact mem_union_left _ (mem_union_right _ (mem_biUnion.mpr ⟨z,g,f⟩))
    · exact mem_union_right _ (mem_union_right _ (mem_biUnion.mpr ⟨z,g,f⟩))
  have h := Nat.add_le_add (card_le_card hu) (card_le_card hi)
  rw [card_union_add_card_inter,closed_count,closed_count,closed_count,closed_count] at h
  have := card_union_add_card_inter U W
  omega

def Allowed (S P U : Finset V) := S ⊆ U ∧ Disjoint U P
def Least (S P U : Finset V) :=
  Allowed S P U ∧ ∀ W, Allowed S P W → (rim U).card ≤ (rim W).card

def Outer (S P U : Finset V) :=
  Least S P U ∧ ∀ W, Least S P W → W ⊆ U

theorem uncross (a : Least S P U) (b : Least S P W) :
    Least S P (U ∪ W) ∧ Least S P (U ∩ W) := by
  have au : Allowed S P (U ∪ W) :=
    ⟨a.1.1.trans subset_union_left,disjoint_union_left.mpr ⟨a.1.2,b.1.2⟩⟩
  have ai : Allowed S P (U ∩ W) :=
    ⟨subset_inter a.1.1 b.1.1,Disjoint.mono_left inter_subset_left a.1.2⟩
  have z := scissors U W
  have x := a.2 _ ai
  have y := b.2 _ au
  exact ⟨⟨au,fun X h => le_trans (by omega) (b.2 X h)⟩,
    ⟨ai,fun X h => le_trans (by omega) (a.2 X h)⟩⟩

theorem outer_exists (sep : Disjoint S P) : ∃ U, Outer S P U := by
  classical
  have ex : ∃ k : ℕ, ∃ U, Allowed S P U ∧ (rim U).card = k :=
    ⟨_,S,⟨Subset.rfl,sep⟩,rfl⟩
  obtain ⟨Y,ok,eq⟩ := Nat.find_spec ex
  have low : Least S P Y :=
    ⟨ok,fun W h => by rw [eq];exact Nat.find_min' ex ⟨W,h,rfl⟩⟩
  let bound := (rim Y).card * ((rim Y).card * 2)
  have large : ∃ k : ℕ, ∃ U, Least S P U ∧ bound - U.card = k :=
    ⟨_,Y,low,rfl⟩
  obtain ⟨U,minU,delta⟩ := Nat.find_spec large
  refine ⟨U,minU,?_⟩
  intro W minW
  have minUW := (uncross minU minW).1
  have lim : (U ∪ W).card ≤ bound := rectangle (minUW.2 _ ok)
  have hi : Nat.find large ≤ bound - (U ∪ W).card := Nat.find_min' large ⟨_,minUW,rfl⟩
  have eq' : U = U ∪ W := eq_of_subset_of_card_le subset_union_left (by omega)
  exact (show W ⊆ U ∪ W from subset_union_right).trans eq'.symm.subset

theorem unique (a : Outer S P U) (b : Outer S P W) : U = W :=
  Subset.antisymm (b.2 _ a.1) (a.2 _ b.1)

#print axioms scissors
#print axioms outer_exists
end Bio.hexagonal_grid_firefighter_one_per_turn.Deadlines.Barrier
```

## Cap39.lean

```lean
import Separator39
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Deadlines.Barrier
open Finset Shadow
variable {A B U W : Finset V} {j n K t : ℕ}

/-- The finite observed part of a schedule. A need not be connected. -/
def PrefixOK (A : Finset V) (n : ℕ) := origin ∈ A ∧ Fits A n

/-- A completion reproduces the prefix of burns and actually exposed guards.
    The order of advance protection is allowed to change. -/
def Encloses (A : Finset V) (n : ℕ) := Allowed (ball A n) (due A n)

def Completion (A : Finset V) (n K : ℕ) :=
  ∃ U, Encloses A n U ∧ (rim U).card ≤ K ∧ Eligible U K

def Wins (K : ℕ) :=
  ∃ (s : Strategy) (m : ℕ), Contained (play s m) ∧ (rim (burn s m)).card ≤ K

theorem wins_of (ok : Eligible A K) : Wins K := by
  obtain ⟨s,m,h,b,_⟩ := realize_normal ok 0
  exact ⟨s,m,h,b⟩

theorem self (o : origin ∈ A) (n : ℕ) : Encloses A n A :=
  ⟨inner o _,disjoint_left.mpr fun _ a e => outside e a⟩

theorem outer (o : origin ∈ A) (n : ℕ) :
    ∃ U, Outer (ball A n) (due A n) U :=
  outer_exists (Disjoint.mono_left (self o n).1 (self o n).2)

theorem base (c : Encloses A n U) : origin ∈ U :=
  c.1 (balls A (Nat.zero_le n) (mem_singleton_self _))

theorem same_ball (c : Encloses A n U) (le : j ≤ n) :
    ball U j = ball A j := by
  refine Subset.antisymm (prior_ball c.2 le) ?_
  induction j with
  | zero => exact Subset.rfl
  | succ j ih =>
    intro x hx
    have u := c.1 (balls A le hx)
    rw [ball] at hx ⊢
    rcases mem_union.mp hx with e|e
    · exact mem_union_left _ (ih (by omega) e)
    obtain ⟨y,a,b⟩ := mem_biUnion.mp (mem_inter.mp e).1
    exact mem_union_right _ (mem_inter.mpr ⟨mem_biUnion.mpr ⟨y,ih (by omega) a,b⟩,u⟩)

theorem same_due (c : Encloses A n U) (le : j ≤ n) :
    due U j = due A j := by
  cases j with
  | zero => rfl
  | succ j =>
    rw [due,same_ball c (by omega)]
    exact Subset.antisymm (fun x e => by
      obtain ⟨a,b⟩ := mem_sdiff.mp e
      exact mem_sdiff.mpr ⟨a,fun h => b (c.1 (balls A le (by
        rw [ball];exact mem_union_right _ (mem_inter.mpr ⟨a,h⟩))))⟩)
      (fun x e => mem_sdiff.mpr ⟨(mem_sdiff.mp e).1,
        fun h => disjoint_left.mp c.2 h (obligations _ le e)⟩)

theorem price (c : Encloses A n U) :
    due U (n+1) = (ball A n).biUnion nbrs \ U := by
  rw [due,same_ball c le_rfl]

theorem ready (p : PrefixOK A n) (c : Encloses A n U)
    (lim : (rim U).card ≤ n+2) (next : (due U (n+1)).card ≤ n+1) :
    Eligible U (rim U).card := by
  refine ⟨base c,fun t => ⟨?_,rim_cap (base c) t⟩⟩
  rcases le_or_gt t n with h|h
  · rw [same_due c h]
    exact p.2 t h
  by_cases eq : t = n+1
  · exact eq ▸ next
  have := rim_cap (base c) t
  omega

/-- A single canonical test. Only one deadline check after the prefix. -/
theorem test (p : PrefixOK A n) (o : Outer (ball A n) (due A n) U) :
    Completion A n (n+2) ↔ (rim U).card ≤ n+2 ∧
      ((ball A n).biUnion nbrs \ U).card ≤ n+1 := by
  have c : Encloses A n U := o.1.1
  rw [←price c]
  constructor
  · rintro ⟨W,w,b,h⟩
    have cheap := o.1.2 W w
    refine ⟨cheap.trans b,?_⟩
    by_cases small : (rim U).card ≤ n+1
    · exact (rim_cap (base c) _).trans small
    have sub := o.2 W ⟨w,fun T g => le_trans (by omega) (o.1.2 T g)⟩
    refine le_trans (card_le_card ?_) (h.2 (n+1)).1
    rw [price c,price w]
    exact sdiff_subset_sdiff (Subset.refl _) sub
  rintro ⟨b,r⟩
  have h := ready p c b r
  exact ⟨U,c,b,h.1,fun t => ⟨(h.2 t).1,(h.2 t).2.trans b⟩⟩

theorem decision (n : ℕ) :
    Wins (n+2) ↔ ∃ A U, PrefixOK A n ∧ Outer (ball A n) (due A n) U ∧
      (rim U).card ≤ n+2 ∧ ((ball A n).biUnion nbrs \ U).card ≤ n+1 := by
  constructor
  · rintro ⟨s,m,h,b⟩
    have e := eligible_of h b
    have p : PrefixOK (burn s m) n := ⟨e.1,fun t _ => (e.2 t).1⟩
    obtain ⟨U,o⟩ := outer e.1 n
    exact ⟨_,_,p,o,(test p o).mp ⟨_,self e.1 n,b,e⟩⟩
  rintro ⟨_,_,p,o,b,q⟩
  obtain ⟨_,_,_,h⟩ := (test p o).mpr ⟨b,q⟩
  exact wins_of h

#print axioms same_ball
#print axioms same_due
#print axioms test
#print axioms decision
end Bio.hexagonal_grid_firefighter_one_per_turn.Deadlines.Barrier
```

## Tight39.lean

```lean
import Cap39
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Deadlines.Barrier
open Finset Shadow
variable {A B U W : Finset V} {n K : ℕ}

theorem wins_mono (w : Wins n) (le : n ≤ K) : Wins K := by
  obtain ⟨s,m,h,b⟩ := w
  exact ⟨s,m,h,b.trans le⟩

theorem lower (p : PrefixOK A n) (c : Encloses A n U) (no : ¬ Wins (n+1)) :
    n+2 ≤ (rim U).card := by
  by_contra! lt
  have e := ready p c (by omega) ((rim_cap (base c) _).trans (by omega))
  exact no (wins_mono (wins_of e) (by omega))

theorem off (U S : Finset V) (sub : S ⊆ U) :
    ((S.biUnion nbrs) \ U).card < (rim U).card ↔ ∃ x ∈ rim U, x ∉ S.biUnion nbrs := by
  have f : (S.biUnion nbrs) \ U ⊆ rim U := by
    intro x e
    obtain ⟨y,h,k⟩ := mem_biUnion.mp (mem_sdiff.mp e).1
    exact mem_rim.mpr ⟨(mem_sdiff.mp e).2,y,sub h,k⟩
  constructor
  · intro lt
    by_contra! all
    have g : rim U ⊆ (S.biUnion nbrs) \ U :=
      fun x e => mem_sdiff.mpr ⟨all x e,(mem_rim.mp e).1⟩
    exact lt.not_ge (card_le_card g)
  rintro ⟨x,h,k⟩
  apply card_lt_card
  refine ⟨f,fun b => k (mem_sdiff.mp (b h)).1⟩

def Signal (n : ℕ) : Prop :=
  ∃ A U, PrefixOK A n ∧ Outer (ball A n) (due A n) U ∧
    (rim U).card = n+2 ∧ ∃ x ∈ rim U, x ∉ (ball A n).biUnion nbrs

theorem detect (no : ¬ Wins (n+1)) : Wins (n+2) ↔ Signal n := by
  rw [decision]
  constructor
  · rintro ⟨A,U,p,o,h,k⟩
    have x := lower p o.1.1 no
    exact ⟨A,U,p,o,by omega,(off _ _ o.1.1.1).mp (by omega)⟩
  rintro ⟨A,U,p,o,h,k⟩
  have a := (off _ _ o.1.1.1).mpr k
  exact ⟨A,U,p,o,h.le,by omega⟩

theorem force (p : PrefixOK A n) (c : Encloses A n U)
    (tight : (rim U).card = n+2) (no : ¬ Wins (n+2)) :
    rim U ⊆ (ball A n).biUnion nbrs := by
  intro x hx
  by_contra miss
  have lt := (off _ _ c.1).mpr ⟨x,hx,miss⟩
  have h := ready p c tight.le (by rw [price c];omega)
  exact no (wins_mono (wins_of h) tight.le)

theorem unrestricted : (∃ (s : Strategy) (m : ℕ), Contained (play s m)) ↔ ∃ n, Signal n := by
  classical
  constructor
  · rintro ⟨s,m,h⟩
    have ex : ∃ n, Wins (n+2) := ⟨(rim (burn s m)).card,s,m,h,by omega⟩
    let n := Nat.find ex
    have w : Wins (n+2) := Nat.find_spec ex
    have no : ¬ Wins (n+1) := by
      rintro ⟨q,k,z,b⟩
      have large := Front.unconditional61 z
      have eq : n-1+2 = n+1 := by omega
      apply Nat.find_min ex (show n-1 < n by omega)
      exact ⟨q,k,z,by omega⟩
    exact ⟨n,(detect no).mp w⟩
  rintro ⟨n,A,U,p,o,h,k⟩
  have a := (off _ _ o.1.1.1).mpr k
  obtain ⟨s,m,x,_⟩ := (decision n).mpr ⟨A,U,p,o,h.le,by omega⟩
  exact ⟨s,m,x⟩

#print axioms force
#print axioms detect
#print axioms unrestricted
end Bio.hexagonal_grid_firefighter_one_per_turn.Deadlines.Barrier
```

## Two39.lean

```lean
import Tight39
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Deadlines.Barrier
open Finset
variable {A U W S P : Finset V} {x y : V} {n : ℕ}

/-- There are two ways to pay at most n+2 for this prefix with different
    boundary sets. Without any assumption of optimality this suffices. -/
theorem fork (p : PrefixOK A n) (c : Encloses A n U) (d : Encloses A n W)
    (hu : (rim U).card ≤ n+2) (hw : (rim W).card ≤ n+2) (ne : rim U ≠ rim W) :
    Wins (n+2) := by
  by_contra no
  have old : ¬ Wins (n+1) := fun h => no (wins_mono h (by omega))
  have h := lower p c old
  have k := lower p d old
  have u : Encloses A n (U ∪ W) :=
    ⟨c.1.trans subset_union_left,disjoint_union_left.mpr ⟨c.2,d.2⟩⟩
  have i : Encloses A n (U ∩ W) :=
    ⟨subset_inter c.1 d.1,Disjoint.mono_left inter_subset_left c.2⟩
  have a := lower p u old
  have b := lower p i old
  have z := scissors U W
  have left : rim U ⊆ rim (U ∩ W) := by
    intro v hv
    obtain ⟨r,j,l⟩ := mem_biUnion.mp (force p c (by omega) no hv)
    exact mem_rim.mpr ⟨fun m => (mem_rim.mp hv).1 (mem_inter.mp m).1,r,i.1 j,l⟩
  have right : rim W ⊆ rim (U ∩ W) := by
    intro v hv
    obtain ⟨r,j,l⟩ := mem_biUnion.mp (force p d (by omega) no hv)
    exact mem_rim.mpr ⟨fun m => (mem_rim.mp hv).1 (mem_inter.mp m).2,r,i.1 j,l⟩
  exact ne ((eq_of_subset_of_card_le left (by omega)).trans
    (eq_of_subset_of_card_le right (by omega)).symm)

/-- A free boundary site of the outer optimum has exactly one inside
    neighbour. Otherwise admitting it would cost at most one replacement. -/
theorem unique_in (o : Outer S P U) (g : x ∈ rim U) (free : x ∉ P)
    (h : y ∈ U) (e : x ∈ nbrs y) :
    ∀ z ∈ U, x ∈ nbrs z → z = y := by
  intro z k f
  by_contra ne
  have a : Allowed S P (insert x U) := by
    refine ⟨o.1.1.1.trans (subset_insert _ _),disjoint_left.mpr ?_⟩
    intro v m r
    rcases mem_insert.mp m with rfl|t
    · exact free r
    exact disjoint_left.mp o.1.1.2 t r
  have sub : rim (insert x U) ⊆ (rim U).erase x ∪ (nbrs x \ U) := by
    intro b hb
    obtain ⟨out,v,p,q⟩ := mem_rim.mp hb
    have old : b ∉ U := fun l => out (mem_insert_of_mem l)
    rcases mem_insert.mp p with rfl|t
    · exact mem_union_right _ (mem_sdiff.mpr ⟨q,old⟩)
    exact mem_union_left _ (mem_erase.mpr ⟨fun j => out (j ▸ mem_insert_self x U),
      mem_rim.mpr ⟨old,v,t,q⟩⟩)
  have two : ({z,y} : Finset V) ⊆ nbrs x ∩ U := by
    intro v m
    rcases mem_insert.mp m with rfl|s
    · exact mem_inter.mpr ⟨reverse_nbr f,k⟩
    rw [mem_singleton.mp s]
    exact mem_inter.mpr ⟨reverse_nbr e,h⟩
  have lo := (card_pair ne).symm.le.trans (card_le_card two)
  have ct := card_sdiff_add_card_inter (nbrs x) U
  rw [three] at ct
  have size := (card_le_card sub).trans (card_union_le _ _)
  have eq := card_erase_add_one g
  have w : Least S P (insert x U) :=
    ⟨a,fun W l => le_trans (by omega) (o.1.2 W l)⟩
  exact (mem_rim.mp g).1 (o.2 _ w (mem_insert_self _ _))

theorem slide (o : Outer S P U) (locked : P ⊆ S.biUnion nbrs)
    (g : x ∈ rim U) (late : x ∉ S.biUnion nbrs) :
    ∃ y ∈ U, x ∈ nbrs y ∧ Least S P (U.erase y) ∧
      rim (U.erase y) = insert y ((rim U).erase x) ∧ rim (U.erase y) ≠ rim U := by
  obtain ⟨out,y,h,e⟩ := mem_rim.mp g
  have f := unique_in o g (fun m => late (locked m)) h e
  have miss : y ∉ S := fun k => late (mem_biUnion.mpr ⟨_,k,e⟩)
  have l : Allowed S P (U.erase y) := by
    refine ⟨?_,Disjoint.mono_left (erase_subset _ _) o.1.1.2⟩
    intro v hv
    exact mem_erase.mpr ⟨fun q => miss (q ▸ hv),o.1.1.1 hv⟩
  have b : rim (U.erase y) ⊆ insert y ((rim U).erase x) := by
    intro z hz
    obtain ⟨away,u,m,t⟩ := mem_rim.mp hz
    obtain ⟨ny,um⟩ := mem_erase.mp m
    by_cases eq : z = y
    · exact mem_insert.mpr (.inl eq)
    refine mem_insert_of_mem (mem_erase.mpr ⟨?_,mem_rim.mpr
      ⟨fun s => away (mem_erase.mpr ⟨eq,s⟩),u,um,t⟩⟩)
    exact fun a => ny (f u um (a ▸ t))
  have ub := card_insert_le y ((rim U).erase x)
  have rm := card_erase_add_one g
  have c := card_le_card b
  have a := o.1.2 _ l
  refine ⟨y,h,e,⟨l,fun W m => le_trans (by omega) (o.1.2 W m)⟩,
    eq_of_subset_of_card_le b (by omega),?_⟩
  intro eq
  have k := b (show x ∈ rim (U.erase y) from eq.symm ▸ g)
  rcases mem_insert.mp k with r|r
  · exact out (r.symm ▸ h)
  exact (mem_erase.mp r).1 rfl

#print axioms fork
#print axioms slide
end Bio.hexagonal_grid_firefighter_one_per_turn.Deadlines.Barrier
```

## Twin39.lean

```lean
import Two39
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Deadlines.Barrier
open Finset
variable {A U S P : Finset V} {n : ℕ}

theorem locked (A : Finset V) (n : ℕ) :
    due A n ⊆ (ball A n).biUnion nbrs := by
  cases n with
  | zero => exact empty_subset _
  | succ n =>
    intro x h
    obtain ⟨y,a,b⟩ := mem_biUnion.mp (mem_sdiff.mp h).1
    exact mem_biUnion.mpr ⟨y,balls A (Nat.le_succ _) a,b⟩

def Twin (n : ℕ) :=
  ∃ A U W, PrefixOK A n ∧ Encloses A n U ∧ Encloses A n W ∧
    (rim U).card ≤ n+2 ∧ (rim W).card ≤ n+2 ∧ rim U ≠ rim W

def Pivot (n : ℕ) :=
  ∃ A U, PrefixOK A n ∧ Outer (ball A n) (due A n) U ∧
    (rim U).card = n+2 ∧
    ∃ x ∈ rim U, ∃ y ∈ U, x ∈ nbrs y ∧
      Least (ball A n) (due A n) (U.erase y) ∧
      rim (U.erase y) = insert y ((rim U).erase x) ∧ rim (U.erase y) ≠ rim U

theorem to_pivot (s : Signal n) : Pivot n := by
  obtain ⟨A,U,p,o,k,x,h,off⟩ := s
  exact ⟨A,U,p,o,k,x,h,slide o (locked A n) h off⟩

theorem to_twin (s : Pivot n) : Twin n := by
  obtain ⟨A,U,p,o,k,x,h,y,b,adj,m,_,ne⟩ := s
  exact ⟨A,_,_,p,m.1,o.1.1,(m.2 U o.1.1).trans k.le,k.le,ne⟩

theorem to_win (s : Twin n) : Wins (n+2) := by
  obtain ⟨_,_,_,p,c,d,h,w,ne⟩ := s
  exact fork p c d h w ne

theorem twin_budget (no : ¬Wins (n+1)) :
    (Wins (n+2) ↔ Pivot n) ∧ (Wins (n+2) ↔ Twin n) := by
  have a := (detect no).mp
  exact ⟨⟨fun w => to_pivot (a w),fun s => to_win (to_twin s)⟩,
    ⟨fun w => to_twin (to_pivot (a w)),to_win⟩⟩

theorem twins :
    (∃ (s : Strategy) (m : ℕ), Contained (play s m)) ↔ ∃ n, Twin n := by
  constructor
  · intro h
    obtain ⟨n,r⟩ := unrestricted.mp h
    exact ⟨n,to_twin (to_pivot r)⟩
  rintro ⟨n,r⟩
  obtain ⟨s,m,h,_⟩ := to_win r
  exact ⟨s,m,h⟩

theorem pivots :
    (∃ (s : Strategy) (m : ℕ), Contained (play s m)) ↔ ∃ n, Pivot n := by
  constructor
  · intro h
    obtain ⟨n,r⟩ := unrestricted.mp h
    exact ⟨n,to_pivot r⟩
  rintro ⟨n,r⟩
  exact twins.mpr ⟨n,to_twin r⟩

#print axioms twin_budget
#print axioms twins
#print axioms pivots
end Bio.hexagonal_grid_firefighter_one_per_turn.Deadlines.Barrier
```

## Rate39.lean

```lean
import Twin39
import Cases
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Deadlines.Barrier
open Finset Geom
variable {S U A : Finset V} {n K : ℕ}

def weightAt (K : ℕ) (S : Finset V) (x : V) : ℕ :=
  K + if x ∈ S.biUnion nbrs then 1 else 0

def priceOf (K : ℕ) (S U : Finset V) : ℕ :=
  ∑ x ∈ rim U, weightAt K S x

theorem formula (sub : S ⊆ U) (K : ℕ) :
    priceOf K S U = K * (rim U).card + (S.biUnion nbrs \ U).card := by
  have eq : (rim U).filter (fun x => x ∈ S.biUnion nbrs) = S.biUnion nbrs \ U := by
    ext x
    rw [mem_filter,mem_rim,mem_sdiff]
    constructor
    · rintro ⟨⟨h,_⟩,b⟩;exact ⟨b,h⟩
    rintro ⟨a,b⟩
    obtain ⟨v,g,j⟩ := mem_biUnion.mp a
    exact ⟨⟨b,v,sub g,j⟩,a⟩
  unfold priceOf weightAt
  rw [sum_add_distrib,←sum_filter,eq]
  simp [Nat.mul_comm]

theorem affordable (c : Encloses A n U) :
    priceOf (n+2) (ball A n) U < (n+2)*(n+3) ↔
      (rim U).card ≤ n+2 ∧ (due U (n+1)).card ≤ n+1 := by
  rw [formula c.1,←price c]
  constructor
  · intro lt
    have small : (rim U).card ≤ n+2 := by
      by_contra! e
      have := Nat.mul_le_mul_left (n+2) (by omega : n+3 ≤ (rim U).card)
      omega
    refine ⟨small,?_⟩
    rcases lt_or_eq_of_le small with h|h
    · exact (rim_cap (base c) _).trans (by omega)
    rw [h] at lt
    have z : (n+2)*(n+3) = (n+2)*(n+2)+(n+2) := by ring
    omega
  rintro ⟨h,k⟩
  have x := Nat.mul_le_mul_left (n+2) h
  have z : (n+2)*(n+3) = (n+2)*(n+2)+(n+2) := by ring
  omega

/-- Fix a prefix. One weighted vertex-cut test decides whether this
    prefix can be completed with at most n+2 guards. -/
theorem exact_cut (p : PrefixOK A n) :
    Completion A n (n+2) ↔ ∃ U, Encloses A n U ∧
      priceOf (n+2) (ball A n) U < (n+2)*(n+3) := by
  constructor
  · rintro ⟨U,c,b,h⟩
    exact ⟨U,c,(affordable c).mpr ⟨b,(h.2 _).1⟩⟩
  rintro ⟨U,c,lt⟩
  obtain ⟨b,h⟩ := (affordable c).mp lt
  have e := ready p c b h
  exact ⟨U,c,b,e.1,fun t => ⟨(e.2 t).1,(e.2 t).2.trans b⟩⟩

theorem cap_from (p : PrefixOK A n) (c : Encloses A n U)
    (lt : priceOf (n+2) (ball A n) U < (n+2)*(n+3)) : Wins (n+2) := by
  obtain ⟨_,_,_,e⟩ := (exact_cut p).mpr ⟨U,c,lt⟩
  exact wins_of e

/-- The candidate prefix itself can be encoded by the burn set at n. -/
theorem prefix_of (o : origin ∈ A) (n : ℕ) :
    Encloses A n (ball A n) :=
  ⟨Subset.rfl,Disjoint.mono_left (inner o n) (self o n).2⟩

theorem bounded_cut (n : ℕ) :
    Wins (n+2) ↔ ∃ S ⊆ box (n+2), PrefixOK S n ∧ ball S n = S ∧
      ∃ U ⊆ box (n+2), S ⊆ U ∧ Disjoint U (due S n) ∧
        priceOf (n+2) S U < (n+2)*(n+3) := by
  constructor
  · rintro ⟨s,m,h,b⟩
    let T := burn s m
    have e : Eligible T (n+2) := eligible_of h b
    have f := prefix_of e.1 n
    have z := inner e.1 n
    have w := covered b
    have key := (affordable (self e.1 n)).mpr ⟨b,(e.2 (n+1)).1⟩
    exact ⟨_,z.trans w,⟨base f,fun j a => by rw [same_due f a];exact (e.2 j).1⟩,
      same_ball f le_rfl,T,w,z,by rw [same_due f le_rfl];exact (self e.1 n).2,key⟩
  rintro ⟨S,_,p,e,U,_,sub,h,k⟩
  apply cap_from p (show Encloses S n U from ⟨e.subset.trans sub,h⟩)
  rwa [e]

#print axioms formula
#print axioms exact_cut
#print axioms bounded_cut
end Bio.hexagonal_grid_firefighter_one_per_turn.Deadlines.Barrier
```

## Net39.lean

```lean
import Mathlib.Data.Finset.Card
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Data.Int.Interval
import Mathlib.Tactic.Push

/-!
An integral max-flow threshold lemma. Instead of extracting a simple
augmenting path, grow a set D of reachable vertices. For every target in D
keep a separate unit augmentation supported on D. On adding a new vertex
the last edge is necessarily untouched by the earlier augmentation.
-/
namespace HoneycombFlow
open Finset
variable {α : Type} [DecidableEq α]
variable {X S : Finset α} {c f g : α → α → ℤ} {s t x y : α} {m : ℤ}

def divAt (X : Finset α) (f : α → α → ℤ) (x : α) := ∑ y ∈ X, f x y

def Legal (c f : α → α → ℤ) :=
  (∀ x y, f x y = -f y x) ∧ ∀ x y, f x y ≤ c x y

def inOut (s t x : α) (m : ℤ) :=
  (if s = x then m else 0) - (if t = x then m else 0)

def Carries (X : Finset α) (c : α → α → ℤ) (s t : α) (m : ℤ) (f : α → α → ℤ) :=
  Legal c f ∧ ∀ x ∈ X, divAt X f x = inOut s t x m

def across (X : Finset α) (f : α → α → ℤ) (S : Finset α) :=
  ∑ x ∈ S, ∑ y ∈ X \ S, f x y

theorem cut_value (ok : Carries X c s t m f) (sub : S ⊆ X) (a : s ∈ S) (b : t ∉ S) :
    across X f S = m := by
  have zero : (∑ x ∈ S, ∑ y ∈ S, f x y) = 0 := by
    have eq : (∑ x ∈ S, ∑ y ∈ S, f x y) = ∑ x ∈ S, ∑ y ∈ S, -f y x := by
      apply sum_congr rfl
      intro x _
      exact sum_congr rfl (fun y _ => ok.1.1 x y)
    simp only [sum_neg_distrib] at eq
    have flip : (∑ x ∈ S, ∑ y ∈ S, f y x) = ∑ y ∈ S, ∑ x ∈ S, f y x := sum_comm
    rw [flip] at eq
    omega
  have e : across X f S + (∑ x ∈ S, ∑ y ∈ S, f x y) = ∑ x ∈ S, divAt X f x := by
    unfold across divAt
    rw [←sum_add_distrib]
    exact sum_congr rfl fun x _ => sum_sdiff sub
  rw [zero,add_zero] at e
  rw [e,sum_congr rfl (fun x h => ok.2 x (sub h))]
  simp [inOut,sum_sub_distrib,a,b]

theorem weak (ok : Carries X c s t m f) (sub : S ⊆ X) (a : s ∈ S) (b : t ∉ S) :
    m ≤ across X c S := by
  rw [←cut_value ok sub a b]
  exact sum_le_sum fun x _ => sum_le_sum fun y _ => ok.1.2 x y

def push (f : α → α → ℤ) (x y u v : α) :=
  f u v + (if x = u ∧ y = v then (1:ℤ) else 0) -
    (if y = u ∧ x = v then (1:ℤ) else 0)

theorem push_ok (h : Legal c g) (gap : g x y < c x y) :
    Legal c (push g x y) := by
  constructor
  · intro u v
    have e := h.1 u v
    unfold push
    simp only [and_comm (a:=x=v),and_comm (a:=y=v)]
    omega
  intro u v
  have e := h.2 u v
  unfold push
  by_cases h : x = u ∧ y = v
  · obtain ⟨rfl,rfl⟩ := h
    split_ifs <;> omega
  rw [if_neg h]
  split <;> omega

theorem push_div (g : α → α → ℤ) (a : x ∈ X) (b : y ∈ X) (u : α) :
    divAt X (push g x y) u = divAt X g u + inOut x y u 1 := by
  unfold divAt push inOut
  rw [sum_sub_distrib,sum_add_distrib]
  by_cases h : x = u <;> by_cases k : y = u <;> simp [h,k,a,b]
  omega

def Reach (X : Finset α) (c f : α → α → ℤ) (s : α) (S : Finset α) :=
  s ∈ S ∧ S ⊆ X ∧ ∀ x ∈ S, ∃ g,
    Legal c g ∧ (∀ v ∈ X, divAt X g v = divAt X f v + inOut s x v 1) ∧
      ∀ u v, v ∉ S → g u v = f u v

theorem add_reach (r : Reach X c f s S) (a : x ∈ S) (b : y ∈ X \ S)
    (gap : f x y < c x y) : Reach X c f s (insert y S) := by
  obtain ⟨yx,ys⟩ := mem_sdiff.mp b
  refine ⟨mem_insert_of_mem r.1,insert_subset yx r.2.1,?_⟩
  intro z h
  rcases mem_insert.mp h with e|e
  · subst z
    obtain ⟨g,lg,d,supp⟩ := r.2.2 x a
    rw [←supp _ _ ys] at gap
    refine ⟨push g x y,push_ok lg gap,?_,?_⟩
    · intro v m
      rw [push_div _ (r.2.1 a) yx,d v m]
      unfold inOut
      omega
    intro u v away
    have nx : x ≠ v := fun h => away (mem_insert_of_mem (h ▸ a))
    have ny : y ≠ v := fun h => away (mem_insert.mpr (.inl h.symm))
    simp [push,nx,ny,supp u v (fun h => away (mem_insert_of_mem h))]
  obtain ⟨g,l,d,supp⟩ := r.2.2 z e
  exact ⟨g,l,d,fun u v k => supp u v (fun h => k (mem_insert_of_mem h))⟩

end HoneycombFlow
```

## Flow39.lean

```lean
import Net39
namespace HoneycombFlow
open Finset
variable {α : Type} [DecidableEq α]
variable {X S : Finset α} {c f : α → α → ℤ} {s t : α} {m : ℤ}

theorem sealed (r : Reach X c f s S) :
    ∃ D, Reach X c f s D ∧ ∀ x ∈ D, ∀ y ∈ X \ D, c x y ≤ f x y := by
  classical
  have h : ∃ k, ∃ D, Reach X c f s D ∧ X.card-D.card = k := ⟨_,S,r,rfl⟩
  obtain ⟨D,q,eq⟩ := Nat.find_spec h
  refine ⟨D,q,?_⟩
  intro x a y b
  by_contra! e
  have big := add_reach q a b e
  have le := Nat.find_min' h ⟨_,big,rfl⟩
  have cap := card_le_card big.2.1
  rw [card_insert_of_notMem (mem_sdiff.mp b).2] at le cap
  omega

def Block (X : Finset α) (c : α → α → ℤ) (s t : α) (m : ℤ) :=
  ∃ D ⊆ X, s ∈ D ∧ t ∉ D ∧ across X c D < m

theorem step_flow (a : s ∈ X) (ok : Carries X c s t m f) :
    (∃ g, Carries X c s t (m+1) g) ∨ Block X c s t (m+1) := by
  have start : Reach X c f s {s} := by
    refine ⟨mem_singleton_self _,singleton_subset_iff.mpr a,?_⟩
    intro x e
    refine ⟨f,ok.1,?_,fun _ _ _ => rfl⟩
    intro v _
    simp [mem_singleton.mp e,inOut]
  obtain ⟨D,q,closed⟩ := sealed start
  by_cases p : t ∈ D
  · obtain ⟨g,h,d,_⟩ := q.2.2 t p
    refine .inl ⟨g,h,?_⟩
    intro v b
    rw [d v b,ok.2 v b]
    unfold inOut
    split_ifs <;> omega
  have e : across X c D ≤ across X f D :=
    sum_le_sum fun x hx => sum_le_sum fun y hy => closed x hx y hy
  rw [cut_value ok q.2.1 q.1 p] at e
  exact .inr ⟨D,q.2.1,q.1,p,by omega⟩

theorem threshold (c : α → α → ℤ) (nn : ∀ i j, 0 ≤ c i j)
    (a : s ∈ X) (t : α) (k : ℕ) :
    (∃ g, Carries X c s t k g) ∨ Block X c s t k := by
  induction k with
  | zero =>
    left
    refine ⟨fun _ _ => 0,⟨by simp,nn⟩,?_⟩
    intro v _
    simp [divAt,inOut]
  | succ k ih =>
    rw [Nat.cast_succ]
    rcases ih with ⟨f,h⟩|⟨D,sub,e,g,low⟩
    · exact step_flow a h
    exact .inr ⟨D,sub,e,g,by omega⟩

theorem mincut (nn : ∀ i j, 0 ≤ c i j) (a : s ∈ X) (t : α) (k : ℕ) :
    Block X c s t k ↔ ¬ ∃ g, Carries X c s t k g := by
  constructor
  · rintro ⟨D,d,u,v,low⟩ ⟨g,h⟩
    exact low.not_ge (weak h d u v)
  exact (threshold c nn a t k).resolve_left

#print axioms mincut
end HoneycombFlow
```

## Wire39.lean

```lean
import Flow39
import Rate39
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Deadlines.Barrier
open Finset HoneycombFlow

inductive Port
| source
| sink
| gateIn (x : V)
| gateOut (x : V)
deriving DecidableEq

open Port

/-- W is the permitted box. The extra ring lets the cut charge sites
    one step beyond W when necessary. -/
def graph (W : Finset V) :=
  insert source (insert sink ((closed W).image gateIn ∪ (closed W).image gateOut))

def ceilingAt (K : ℕ) := K*(K+1)

def arc (W S P : Finset V) (K : ℕ) : Port → Port → ℤ
  | source, gateOut x => if x ∈ S then ceilingAt K else 0
  | gateOut x, sink => if x ∈ W ∧ x ∉ P then 0 else ceilingAt K
  | gateOut x, gateIn y => if y ∈ nbrs x then ceilingAt K else 0
  | gateIn x, gateOut y => if x = y then weightAt K S x else 0
  | _, _ => 0

variable {W S U P : Finset V} {K : ℕ} {D : Finset Port} {x : V}

theorem positive_arc (W S P : Finset V) (K : ℕ) (i j : Port) :
    0 ≤ arc W S P K i j := by
  cases i <;> cases j <;> simp only [arc] <;> omega

theorem src (W : Finset V) : source ∈ graph W := mem_insert_self _ _
theorem dst (W : Finset V) : sink ∈ graph W := mem_insert_of_mem (mem_insert_self _ _)

theorem left_node (h : x ∈ closed W) : gateIn x ∈ graph W :=
  mem_insert_of_mem (mem_insert_of_mem (mem_union_left _ (mem_image_of_mem _ h)))

theorem right_node (h : x ∈ closed W) : gateOut x ∈ graph W :=
  mem_insert_of_mem (mem_insert_of_mem (mem_union_right _ (mem_image_of_mem _ h)))

def protect (W S P : Finset V) (K : ℕ) :=
  Block (graph W) (arc W S P K) source sink (ceilingAt K)

theorem row_pay (W S P : Finset V) (K : ℕ) (D : Finset Port) (i j : Port)
    (out : j ∈ graph W \ D) :
    arc W S P K i j ≤ ∑ v ∈ graph W \ D, arc W S P K i v :=
  single_le_sum (f:=arc W S P K i) (fun v _ => positive_arc _ _ _ _ _ v) out

theorem no_cross (small : across (graph W) (arc W S P K) D < (ceilingAt K:ℤ))
    {i j : Port} (a : i ∈ D) (b : j ∈ graph W)
    (e : arc W S P K i j = ceilingAt K) : j ∈ D := by
  by_contra miss
  have cap : arc W S P K i j ≤ across (graph W) (arc W S P K) D :=
    (row_pay W S P K D i j (mem_sdiff.mpr ⟨b,miss⟩)).trans
      (single_le_sum (f:=fun r => ∑ v ∈ graph W \ D, arc W S P K r v)
        (fun _ _ => sum_nonneg fun _ _ => positive_arc _ _ _ _ _ _) a)
  omega

theorem decode (fit : S ⊆ W) (cheap : protect W S P K) :
    ∃ U ⊆ W, Allowed S P U ∧ priceOf K S U < ceilingAt K := by
  obtain ⟨D,_,a,b,lt⟩ := cheap
  let U := W.filter (fun x => gateOut x ∈ D)
  have take : ∀ x, gateOut x ∈ D → x ∈ W ∧ x ∉ P := by
    intro x h
    by_contra miss
    exact b (no_cross lt h (dst W) (by simp [arc,miss]))
  have inU : S ⊆ U := by
    intro x h
    exact mem_filter.mpr ⟨fit h,no_cross lt a (right_node (mem_union_left _ (fit h)))
      (by simp [arc,h])⟩
  have sep : Disjoint U P :=
    disjoint_left.mpr (fun x h p => (take x (mem_filter.mp h).2).2 p)
  have sub : U ⊆ W := filter_subset _ _
  have inside : ∀ x ∈ rim U, gateIn x ∈ D ∧ gateOut x ∈ graph W \ D := by
    intro x e
    obtain ⟨away,v,j,r⟩ := mem_rim.mp e
    have z : x ∈ closed W := mem_union_right _ (mem_biUnion.mpr ⟨v,sub j,r⟩)
    refine ⟨no_cross lt (mem_filter.mp j).2 (left_node z) (by simp [arc,r]),?_⟩
    exact mem_sdiff.mpr ⟨right_node z,fun h => away (mem_filter.mpr ⟨(take x h).1,h⟩)⟩
  refine ⟨U,sub,⟨inU,sep⟩,?_⟩
  let row := fun i => ∑ v ∈ graph W \ D, arc W S P K i v
  have low : (priceOf K S U:ℤ) ≤ ∑ i ∈ (rim U).image gateIn, row i := by
    rw [sum_image (by intro x _ y _ e;exact Port.gateIn.inj e)]
    unfold priceOf
    rw [Nat.cast_sum]
    refine sum_le_sum ?_
    intro x h
    have z := row_pay W S P K D (gateIn x) (gateOut x) (inside x h).2
    simpa [row,arc] using z
  have part : (rim U).image gateIn ⊆ D := by
    intro i e
    obtain ⟨x,h,rfl⟩ := mem_image.mp e
    exact (inside x h).1
  have hi : (∑ i ∈ (rim U).image gateIn, row i) ≤ across (graph W) (arc W S P K) D :=
    sum_le_sum_of_subset_of_nonneg part (fun _ _ _ => sum_nonneg fun _ _ =>
      positive_arc _ _ _ _ _ _)
  omega

#print axioms decode
end Bio.hexagonal_grid_firefighter_one_per_turn.Deadlines.Barrier
```

## Encode39.lean

```lean
import Wire39
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Deadlines.Barrier
open Finset HoneycombFlow Port
variable {W S U P : Finset V} {K : ℕ} {x : V}

def bank (U : Finset V) :=
  insert source ((closed U).image gateIn ∪ U.image gateOut)

@[simp] theorem in_bank : gateIn x ∈ bank U ↔ x ∈ closed U := by
  simp [bank]
@[simp] theorem out_bank : gateOut x ∈ bank U ↔ x ∈ U := by
  simp [bank]

theorem bank_graph (sub : U ⊆ W) : bank U ⊆ graph W := by
  intro i a
  cases i with
  | source => exact src _
  | sink => simp [bank] at a
  | gateIn x => exact left_node (closed_mono sub (in_bank.mp a))
  | gateOut x => exact right_node (mem_union_left _ (sub (out_bank.mp a)))

theorem null_pay (a : Allowed S P U) (sub : U ⊆ W)
    {i j : Port} (mem : i ∈ bank U) (miss : i ∉ (rim U).image gateIn)
    (out : j ∉ bank U) : arc W S P K i j = 0 := by
  cases i with
  | source =>
    cases j with
    | gateOut x =>
      have : x ∉ S := fun h => out (out_bank.mpr (a.1 h))
      simp [arc,this]
    | _ => rfl
  | sink => rfl
  | gateIn x =>
    have h : x ∈ U := by
      rcases mem_union.mp (in_bank.mp mem) with e|e
      · exact e
      by_contra k
      exact miss (mem_image_of_mem _ (show x ∈ rim U from mem_sdiff.mpr ⟨e,k⟩))
    cases j with
    | gateOut y =>
      have ne : x ≠ y := fun e => out (out_bank.mpr (e ▸ h))
      simp [arc,ne]
    | _ => rfl
  | gateOut x =>
    have k := out_bank.mp mem
    cases j with
    | sink => simp [arc,sub k,show x ∉ P from fun h => disjoint_left.mp a.2 k h]
    | gateIn y =>
      have no : y ∉ nbrs x := fun h => out (in_bank.mpr
        (mem_union_right _ (mem_biUnion.mpr ⟨x,k,h⟩)))
      simp [arc,no]
    | _ => rfl

theorem rim_closed (h : x ∈ rim U) : x ∈ closed U :=
  mem_union_right _ (mem_sdiff.mp h).1

theorem bank_pay (a : Allowed S P U) (sub : U ⊆ W) (K : ℕ) :
    across (graph W) (arc W S P K) (bank U) = priceOf K S U := by
  have part : (rim U).image gateIn ⊆ bank U := by
    intro i e
    obtain ⟨z,h,rfl⟩ := mem_image.mp e
    exact in_bank.mpr (rim_closed h)
  unfold across
  rw [←sum_subset part (fun i hi miss =>
    sum_eq_zero (fun _ hv => null_pay a sub hi miss (mem_sdiff.mp hv).2))]
  rw [sum_image (by intro x _ y _ e;exact Port.gateIn.inj e)]
  unfold priceOf
  rw [Nat.cast_sum]
  refine sum_congr rfl ?_
  intro x h
  have out : gateOut x ∈ graph W \ bank U := mem_sdiff.mpr
    ⟨right_node (closed_mono sub (rim_closed h)),fun e => (mem_rim.mp h).1 (out_bank.mp e)⟩
  rw [sum_eq_single_of_mem (gateOut x) out]
  · simp [arc]
  intro j _ ne
  cases j with
  | gateOut y =>
    have k : x ≠ y := fun e => ne (congrArg gateOut e.symm)
    simp [arc,k]
  | _ => rfl

theorem encode (a : Allowed S P U) (sub : U ⊆ W)
    (rate : priceOf K S U < ceilingAt K) : protect W S P K := by
  refine ⟨bank U,bank_graph sub,mem_insert_self _ _,by simp [bank],?_⟩
  rw [bank_pay a sub]
  exact_mod_cast rate

def Route (W S P : Finset V) (K : ℕ) :=
  ∃ f, Carries (graph W) (arc W S P K) source sink (ceilingAt K) f

theorem route_iff (fit : S ⊆ W) :
    (∃ U ⊆ W, Allowed S P U ∧ priceOf K S U < ceilingAt K) ↔ ¬ Route W S P K := by
  rw [←show protect W S P K ↔ ¬ Route W S P K from
    mincut (positive_arc W S P K) (src W) sink (ceilingAt K)]
  constructor
  · rintro ⟨_,h,a,r⟩
    exact encode a h r
  exact decode fit

theorem flow_budget (n : ℕ) :
    Wins (n+2) ↔ ∃ S ⊆ Geom.box (n+2), PrefixOK S n ∧ ball S n = S ∧
      ¬ Route (Geom.box (n+2)) S (due S n) (n+2) := by
  rw [bounded_cut]
  constructor
  · rintro ⟨S,fit,p,e,U,h,m,k,r⟩
    exact ⟨S,fit,p,e,(route_iff fit).mp ⟨U,h,⟨m,k⟩,r⟩⟩
  rintro ⟨S,fit,p,e,no⟩
  obtain ⟨U,h,⟨m,k⟩,r⟩ := (route_iff fit).mpr no
  exact ⟨S,fit,p,e,U,h,m,k,r⟩

#print axioms bank_pay
#print axioms route_iff
#print axioms flow_budget
end Bio.hexagonal_grid_firefighter_one_per_turn.Deadlines.Barrier
```

## Trim39.lean

```lean
import Separator39
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Deadlines.Barrier
open Front Finset
variable {d : D} {S U T A P : Finset V} {p y : V}

def leads (T : Finset V) (d : D) := T.biUnion fun x => forward x d

theorem height_next (e : y ∈ forward p d) : height d y = height d p + 1 := by
  obtain ⟨h,r⟩ := mem_filter.mp e
  have := (local_step d h).1
  omega

/-- Matching along one forward edge per point of T, leaving an extra
    destination wherever T includes a branching point. -/
theorem two_steps (e : p ∈ T) (br : branches p d) :
    T.card < (leads T d).card := by
  classical
  choose f out best using forward_one d
  have eq {x z y : V} (a : y ∈ forward x d) (b : y ∈ forward z d) :
      height d x = height d z := by
    have := height_next a
    have := height_next b
    omega
  have inject : Function.Injective f := by
    intro x z h
    have ex := out x
    have ez := out z
    rw [←h] at ez
    have m := eq ex ez
    have u := best x z (reverse_nbr (mem_filter.mp ez).1) m.symm
    have v := best z x (by rw [←h];exact reverse_nbr (mem_filter.mp ex).1) m
    exact tie (reverse_nbr (mem_filter.mp ex).1) (reverse_nbr (mem_filter.mp ez).1)
      (le_antisymm u v)
  let band := T.filter fun v => height d v = height d p
  obtain ⟨x,h,low⟩ := exists_min_image band rank
    ⟨p,mem_filter.mpr ⟨e,rfl⟩⟩
  obtain ⟨xt,hx⟩ := mem_filter.mp h
  have bx : branches x d := by
    have sc := side d x
    have sp := side d p
    unfold branches at *
    unfold height at hx
    rcases sc.1 with h|h <;> rw [h] at hx ⊢ <;> rw [h] at br <;> omega
  have extra : ∃ v ∈ forward x d, v ≠ f x := by
    by_contra! all
    have sub : forward x d ⊆ {f x} := fun v m => mem_singleton.mpr (all v m)
    have k := card_le_card sub
    rw [card_singleton] at k
    have := pair_gives_two bx
    omega
  obtain ⟨v,a,b⟩ := extra
  have miss : v ∉ T.image f := by
    intro h
    obtain ⟨z,t,rfl⟩ := mem_image.mp h
    have m := eq a (out z)
    have r := best z x (reverse_nbr (mem_filter.mp a).1) m
    have l := low z (mem_filter.mpr ⟨t,m.symm.trans hx⟩)
    have same : x = z := tie (reverse_nbr (mem_filter.mp a).1)
      (reverse_nbr (mem_filter.mp (out z)).1) (le_antisymm l r)
    exact b (congrArg f same.symm)
  have s : T.image f ⊆ leads T d := by
    intro v hv
    obtain ⟨z,t,rfl⟩ := mem_image.mp hv
    exact mem_biUnion.mpr ⟨z,t,out z⟩
  have lt := card_lt_card (show T.image f ⊂ leads T d from
    ⟨s,fun r => miss (r (mem_biUnion.mpr ⟨x,xt,a⟩))⟩)
  rwa [card_image_of_injective _ inject] at lt

theorem separated_height (h : value d p < value d y) :
    height d p < height d y := by
  have s := side d p
  have r := side d y
  unfold height
  rcases s.1 with h|h <;> rw [h] <;> omega

theorem edge_branch (h : value d p < value d y) (e : y ∈ nbrs p) : branches y d := by
  have s := side d p
  have r := side d y
  have le := (local_step d e).1
  unfold branches
  unfold height at le
  rcases s.1 with u|u <;> rw [u] at le ⊢ <;> omega

theorem outside_leads (sep : ∀ x ∈ A, ∀ v ∈ T, value d x < value d v) (e : y ∈ leads T d) :
    y ∉ rim A ∧ y ∉ A := by
  obtain ⟨p,w,h⟩ := mem_biUnion.mp e
  have inc := height_next h
  constructor
  · intro t
    obtain ⟨_,x,u,b⟩ := mem_rim.mp t
    have step := (local_step d b).1
    have low := separated_height (sep x u p w)
    omega
  intro a
  have := separated_height (sep y a p w)
  omega

theorem trim (sub : A ⊆ U) (ne : (U \ A).Nonempty)
    (sep : ∀ x ∈ A, ∀ v ∈ U \ A, value d x < value d v) :
    (rim A).card < (rim U).card := by
  let T := U \ A
  let F := rim A \ rim U
  have old : F ⊆ T := by
    intro x h
    obtain ⟨f,b⟩ := mem_sdiff.mp h
    obtain ⟨a,y,p,q⟩ := mem_rim.mp f
    exact mem_sdiff.mpr ⟨by by_contra k;exact b (mem_rim.mpr ⟨k,y,sub p,q⟩),a⟩
  rcases eq_empty_or_nonempty F with nil|non
  · obtain ⟨x,t,big⟩ := exists_max_image T (height d) ne
    obtain ⟨v,j,_⟩ := forward_one d x
    have ext := outside_leads sep (show v ∈ leads T d from mem_biUnion.mpr ⟨x,t,j⟩)
    have out : v ∉ U := by
      intro r
      have h := big v (mem_sdiff.mpr ⟨r,ext.2⟩)
      have g := height_next j
      omega
    have y : v ∈ rim U := mem_rim.mpr
      ⟨out,x,(mem_sdiff.mp t).1,(mem_filter.mp j).1⟩
    exact card_lt_card ⟨sdiff_eq_empty_iff_subset.mp nil,fun e => ext.1 (e y)⟩
  obtain ⟨x,h⟩ := non
  obtain ⟨_,v,z,f⟩ := mem_rim.mp (mem_sdiff.mp h).1
  have inc := two_steps (old h) (edge_branch (sep v z x (old h)) f)
  have book : leads T d ⊆ (T \ F) ∪ (rim U \ rim A) := by
    intro y hy
    have ext := outside_leads sep hy
    by_cases b : y ∈ U
    · exact mem_union_left _ (mem_sdiff.mpr ⟨mem_sdiff.mpr ⟨b,ext.2⟩,
        fun m => ext.1 (mem_sdiff.mp m).1⟩)
    obtain ⟨w,c,l⟩ := mem_biUnion.mp hy
    exact mem_union_right _ (mem_sdiff.mpr ⟨mem_rim.mpr
      ⟨b,w,(mem_sdiff.mp c).1,(mem_filter.mp l).1⟩,ext.1⟩)
  have charge := (card_le_card book).trans (card_union_le _ _)
  have count := card_sdiff_add_card_eq_card old
  have a := card_sdiff_add_card_inter (rim A) (rim U)
  have b := card_sdiff_add_card_inter (rim U) (rim A)
  rw [inter_comm] at b
  unfold F at count charge
  omega

#print axioms trim
end Bio.hexagonal_grid_firefighter_one_per_turn.Deadlines.Barrier
```

## Hull39.lean

```lean
import Encode39
import Trim39

namespace Bio.hexagonal_grid_firefighter_one_per_turn.Deadlines.Barrier
open Front Finset
variable {W U A B P S : Finset V} {n t : ℕ} {x : V}

theorem wall_extent (l : Least S P U) (h : x ∈ U) (d : D) :
    ∃ y ∈ S, value d x ≤ value d y := by
  by_contra! top
  let T := U.filter fun y => value d y < value d x
  have sub : T ⊆ U := filter_subset _ _
  have ok : Allowed S P T :=
    ⟨fun z hz => mem_filter.mpr ⟨l.1.1 hz,top z hz⟩,Disjoint.mono_left sub l.1.2⟩
  refine (l.2 T ok).not_gt (trim (d:=d) sub
    ⟨x,mem_sdiff.mpr ⟨h,fun a => (lt_irrefl _ (mem_filter.mp a).2)⟩⟩ ?_)
  intro a g b k
  have e := mem_sdiff.mp k
  have f : ¬value d b < value d x := fun p => e.2 (mem_filter.mpr ⟨e.1,p⟩)
  exact lt_of_lt_of_le (mem_filter.mp g).2 (le_of_not_gt f)

def hull (W S : Finset V) :=
  W.filter fun z => ∀ d : D, ∃ v ∈ S, value d z ≤ value d v

theorem encl (fit : S ⊆ W) : S ⊆ hull W S :=
  fun x h => mem_filter.mpr ⟨fit h,fun _ => ⟨x,h,le_rfl⟩⟩

theorem inside_hull (l : Least S P U) (fit : S ⊆ Geom.box n) :
    U ⊆ hull (Geom.box n) S := by
  intro x h
  have ext := wall_extent l h
  have range (y : V) (hy : y ∈ S) :
      (-((n/2:ℕ):ℤ) ≤ y.1 ∧ y.1 ≤ ((n/2:ℕ):ℤ)) ∧
      (-((n/2:ℕ):ℤ) ≤ y.2.1 ∧ y.2.1 ≤ ((n/2:ℕ):ℤ)) :=
    ⟨mem_Icc.mp (mem_product.mp (fit hy)).1,
      mem_Icc.mp (mem_product.mp (mem_product.mp (fit hy)).2).1⟩
  refine mem_filter.mpr ⟨?_,ext⟩
  obtain ⟨a,k,u⟩ := ext 0
  obtain ⟨b,r,v⟩ := ext 1
  obtain ⟨c,e,w⟩ := ext 3
  obtain ⟨d,f,z⟩ := ext 4
  have aa := range a k
  have bb := range b r
  have cc := range c e
  have dd := range d f
  simp [value,X,Y] at u v w z
  exact mem_product.mpr ⟨mem_Icc.mpr (by omega),mem_product.mpr
    ⟨mem_Icc.mpr (by omega),mem_univ _⟩⟩

/-- The network may be restricted to the observed hexagonal hull and
    its first exterior ring. This is exact even for a fixed prefix. -/
theorem local_route (p : PrefixOK A n) (fit : ball A n ⊆ Geom.box (n+2)) :
    Completion A n (n+2) ↔ ¬Route (hull (Geom.box (n+2)) (ball A n))
      (ball A n) (due A n) (n+2) := by
  rw [←route_iff (encl fit)]
  constructor
  · intro alt
    obtain ⟨U,o⟩ := outer p.1 n
    obtain ⟨b,y⟩ := (test p o).mp alt
    have c : Encloses A n U := o.1.1
    rw [←price c] at y
    exact ⟨U,inside_hull o.1 fit,c,(affordable c).mpr ⟨b,y⟩⟩
  rintro ⟨U,_,c,h⟩
  exact (exact_cut p).mpr ⟨U,c,h⟩

theorem local_budget (n : ℕ) :
    Wins (n+2) ↔ ∃ S ⊆ Geom.box (n+2), PrefixOK S n ∧ ball S n = S ∧
      ¬Route (hull (Geom.box (n+2)) S) S (due S n) (n+2) := by
  constructor
  · intro win
    obtain ⟨S,fit,p,e,U,_,m,k,r⟩ := (bounded_cut n).mp win
    refine ⟨S,fit,p,e,?_⟩
    have a := local_route p (e.subset.trans fit)
    rw [e] at a
    apply a.mp
    apply (exact_cut p).mpr
    exact ⟨U,⟨e.subset.trans m,k⟩,by rwa [e]⟩
  rintro ⟨S,fit,p,e,k⟩
  have a := local_route p (e.subset.trans fit)
  rw [e] at a
  obtain ⟨_,_,_,f⟩ := a.mpr k
  exact wins_of f

/-- Every global winner at the smallest budget has stopped setting
    new coordinate records two turns before its full boundary count.
    The fire may still be growing inside the hull. -/
theorem fixed_axes (no : ¬ Wins (n+1)) {s : Strategy} {m : ℕ}
    (stop : Contained (play s m)) (b : (rim (burn s m)).card ≤ n+2)
    (d : D) (h : x ∈ burn s m) :
    ∃ y ∈ burn s n, value d x ≤ value d y := by
  have e := eligible_of stop b
  have p : PrefixOK (burn s m) n := ⟨e.1,fun j _ => (e.2 j).1⟩
  have l : Least (ball (burn s m) n) (due (burn s m) n) (burn s m) :=
    ⟨self e.1 n,fun _ w => b.trans (lower p w no)⟩
  have late : n ≤ m := by
    have r := lower p (self e.1 n) no
    have f := (card_le_card (rim_walls stop)).trans (walls_card s m)
    omega
  have z := wall_extent l h d
  rwa [inside_game s late] at z

#print axioms wall_extent
#print axioms local_route
#print axioms local_budget
#print axioms fixed_axes
end Bio.hexagonal_grid_firefighter_one_per_turn.Deadlines.Barrier
```

## RiseCost39.lean

```lean
import Hull39
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Deadlines.Barrier
open Front Finset
variable {s : Strategy} {n m : ℕ} {U W S P : Finset V} {d e : D} {x y : V}

/- Across one edge, just one of the signed coordinates increases. -/
set_option maxHeartbeats 1000000 in
theorem one_edge (h : y ∈ nbrs x) (a : value d x < value d y)
    (b : value e x < value e y) : d = e := by
  rcases x with ⟨i,j,q⟩
  fin_cases q <;> simp [nbrs] at h <;> rcases h with rfl|rfl|rfl
  all_goals
    fin_cases d <;> simp [value,X,Y,Z,bit] at a <;>
      fin_cases e <;> simp [value,X,Y,Z,bit] at b ⊢ <;> omega

/-- Clip the new extremes in any order. Each seed is adjacent to S,
    so it survives every clip made on another axis. -/
theorem gain_bill (l : Least S P U) (A : Finset D) (ok : Allowed S P W)
    (advance : ∀ i ∈ A, ∃ y ∈ W, y ∈ S.biUnion nbrs ∧ gained S i y) :
    (rim U).card + A.card ≤ (rim W).card := by
  induction A using Finset.induction_on generalizing W with
  | empty => simpa using l.2 _ ok
  | @insert d A off ih =>
    obtain ⟨p,pw,_,ex⟩ := advance d (mem_insert_self _ _)
    let T := W.filter fun y => value d y < value d p
    have sub : T ⊆ W := filter_subset _ _
    have allow : Allowed S P T :=
      ⟨fun z hz => mem_filter.mpr ⟨ok.1 hz,ex z hz⟩,Disjoint.mono_left sub ok.2⟩
    have smaller : (rim T).card < (rim W).card := by
      refine trim (d:=d) sub ⟨p,mem_sdiff.mpr ⟨pw,fun a => lt_irrefl _ (mem_filter.mp a).2⟩⟩ ?_
      intro x g y k
      have e := mem_sdiff.mp k
      have f : ¬value d y < value d p := fun r => e.2 (mem_filter.mpr ⟨e.1,r⟩)
      exact lt_of_lt_of_le (mem_filter.mp g).2 (le_of_not_gt f)
    have next : ∀ i ∈ A, ∃ y ∈ T, y ∈ S.biUnion nbrs ∧ gained S i y := by
      intro i hi
      obtain ⟨y,yw,nb,h⟩ := advance i (mem_insert_of_mem hi)
      obtain ⟨x,g,j⟩ := mem_biUnion.mp nb
      have cap : value d y ≤ value d x :=
        le_of_not_gt (fun v => off ((one_edge j v (h x g)).symm ▸ hi))
      exact ⟨y,mem_filter.mpr ⟨yw,lt_of_le_of_lt cap (ex _ g)⟩,nb,h⟩
    have := ih allow next
    rw [card_insert_of_notMem off]
    omega

def exposed (s : Strategy) : ℕ → Finset V
  | 0 => ∅
  | j+1 => seen s j

theorem known (s : Strategy) (n : ℕ) : Disjoint (burn s n) (exposed s n) := by
  cases n with
  | zero => exact disjoint_empty_right _
  | succ n => exact Disjoint.mono_right inter_subset_right (burn_free s (n+1))

theorem rises (s : Strategy) (n : ℕ) : exposed s n ⊆ exposed s (n+1) := by
  cases n with
  | zero => exact empty_subset _
  | succ n => exact seen_mono s (Nat.le_succ _)

noncomputable def zone (s : Strategy) (n : ℕ) :=
  Classical.choose (outer_exists (known s n))

theorem outer_zone (s : Strategy) (n : ℕ) :
    Outer (burn s n) (exposed s n) (zone s n) :=
  Classical.choose_spec (outer_exists (known s n))

noncomputable def perimeter (s : Strategy) (n : ℕ) := (rim (zone s n)).card

theorem increases (s : Strategy) (n : ℕ) :
    perimeter s n + (plus s n univ).card ≤ perimeter s (n+1) := by
  have next := (outer_zone s (n+1)).1.1
  have a : Allowed (burn s n) (exposed s n) (zone s (n+1)) :=
    ⟨(burn_mono s (Nat.le_succ n)).trans next.1,Disjoint.mono_right (rises s n) next.2⟩
  apply gain_bill (outer_zone s n).1 _ a
  intro i hi
  obtain ⟨p,j⟩ := (mem_filter.mp hi).2
  obtain ⟨h,g⟩ := mem_filter.mp j
  refine ⟨p,next.1 h,?_,g⟩
  rw [burn_step] at h
  rcases mem_union.mp h with f|f
  · exact (lt_irrefl _ (g _ f)).elim
  exact (mem_sdiff.mp f).1

theorem nondecreasing (s : Strategy) :
    Monotone fun n => (perimeter s n : ℤ) - mass s n univ := by
  apply monotone_nat_of_le_succ
  intro i
  have a := plus_mass s i univ
  have b := increases s i
  omega

#print axioms gain_bill
#print axioms increases
#print axioms nondecreasing
end Bio.hexagonal_grid_firefighter_one_per_turn.Deadlines.Barrier
```

## Flat39.lean

```lean
import RiseCost39
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Deadlines.Barrier
open Front Finset
variable {s : Strategy} {n t m K : ℕ}

theorem exact_exposed (s : Strategy) (n : ℕ) : due (burn s n) n = exposed s n := by
  cases n with
  | zero => rfl
  | succ j =>
    rw [due,inside_game s (Nat.le_succ j)]
    ext x
    rw [exposed,seen,mem_inter,mem_sdiff]
    constructor
    · rintro ⟨a,b⟩
      obtain ⟨u,g,h⟩ := mem_biUnion.mp a
      exact ⟨a,(spread g h).resolve_left b⟩
    exact fun h => ⟨h.1,fun e => disjoint_left.mp (burn_free s _) e h.2⟩

theorem possible (s : Strategy) (n : ℕ) : PrefixOK (burn s n) n :=
  ⟨origin_burn s n,fun _ a => necessary s a⟩

theorem keep (s : Strategy) (n : ℕ) : Encloses (burn s n) n (zone s n) := by
  unfold Encloses
  rw [inside_game s le_rfl,exact_exposed]
  exact (outer_zone s n).1.1

theorem pressure (no : ¬ Wins (n+1)) (s : Strategy) : n+2 ≤ perimeter s n :=
  lower (possible s n) (keep s n) no

theorem final_upper (stop : Contained (play s m)) (t : ℕ) :
    perimeter s t ≤ (rim (burn s m)).card := by
  refine (outer_zone s t).1.2 _ ⟨upper stop t,disjoint_left.mpr ?_⟩
  intro x h k
  cases t with
  | zero => exact notMem_empty _ k
  | succ t =>
    rw [exposed,seen_as_due stop] at k
    exact outside k h

theorem exact_date (n : ℕ) :
    Wins (n+1) ↔ ∃ s, perimeter s n ≤ n+1 := by
  constructor
  · rintro ⟨s,m,h,k⟩
    exact ⟨s,(final_upper h n).trans k⟩
  rintro ⟨s,cheap⟩
  by_contra no
  have := pressure no s
  omega

theorem never :
    (¬ ∃ (s : Strategy) (m : ℕ), Contained (play s m)) ↔
      ∀ (s : Strategy) (n : ℕ), n+2 ≤ perimeter s n := by
  constructor
  · intro no s n
    refine pressure ?_ s
    rintro ⟨p,m,h,_⟩
    exact no ⟨p,m,h⟩
  rintro all ⟨s,m,h⟩
  have hi := final_upper h (rim (burn s m)).card
  have lo := all s (rim (burn s m)).card
  omega

theorem stay (eq : perimeter s (n+1) = perimeter s n) :
    zone s (n+1) ⊆ zone s n ∧
    ((burn s n).biUnion nbrs \ zone s n).card ≤ n+1 ∧ plus s n univ = ∅ := by
  have a := (outer_zone s (n+1)).1.1
  have b : Allowed (burn s n) (exposed s n) (zone s (n+1)) :=
    ⟨(burn_mono s (Nat.le_succ _)).trans a.1,Disjoint.mono_right (rises s n) a.2⟩
  have sub : zone s (n+1) ⊆ zone s n := (outer_zone s n).2 _
    ⟨b,fun W h => eq.le.trans ((outer_zone s n).1.2 W h)⟩
  refine ⟨sub,?_,?_⟩
  · refine le_trans (card_le_card ?_) (seen_le s n)
    intro x h
    obtain ⟨v,e⟩ := mem_sdiff.mp h
    obtain ⟨y,k,q⟩ := mem_biUnion.mp v
    exact mem_inter.mpr ⟨v,(spread k q).resolve_left (fun h => e (sub (a.1 h)))⟩
  have := increases s n
  exact card_eq_zero.mp (by omega)

theorem freeze_price (no : ¬ Wins (n+1)) (stop : Contained (play s m))
    (cap : (rim (burn s m)).card ≤ n+2) (late : n ≤ t) : perimeter s t = n+2 := by
  have up := (final_upper stop t).trans cap
  have mono : Monotone (perimeter s) :=
    monotone_nat_of_le_succ fun x => (Nat.le_add_right _ _).trans (increases s x)
  exact le_antisymm up ((pressure no s).trans (mono late))

theorem flat_signal (no : ¬Wins (n+1)) :
    Wins (n+2) ↔ ∃ s, perimeter s n = n+2 ∧ perimeter s (n+1) = perimeter s n := by
  constructor
  · rintro ⟨s,m,h,b⟩
    have g := freeze_price no h b le_rfl
    exact ⟨s,g,(freeze_price no h b (Nat.le_succ _)).trans g.symm⟩
  rintro ⟨s,e,h⟩
  exact (exact_date (n+1)).mpr ⟨s,by omega⟩

theorem no_routes_iff :
    (∃ (s : Strategy) (m : ℕ), Contained (play s m)) ↔
      ∃ n, ∃ S ⊆ Geom.box (n+2), PrefixOK S n ∧ ball S n = S ∧
        ¬Route (hull (Geom.box (n+2)) S) S (due S n) (n+2) := by
  constructor
  · rintro ⟨s,m,h⟩
    exact ⟨(rim (burn s m)).card,(local_budget _).mp ⟨s,m,h,by omega⟩⟩
  rintro ⟨n,w⟩
  obtain ⟨s,m,h,_⟩ := (local_budget n).mpr w
  exact ⟨s,m,h⟩

#print axioms exact_date
#print axioms never
#print axioms stay
#print axioms freeze_price
#print axioms flat_signal
#print axioms no_routes_iff
end Bio.hexagonal_grid_firefighter_one_per_turn.Deadlines.Barrier
```
