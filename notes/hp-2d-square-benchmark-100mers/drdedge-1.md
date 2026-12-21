# S100a at 49 contacts • a residual chain flow test

> [Follow-up review](#follow-up-review) · The new standalone verifier excludes all 54 disconnected S100b summaries. The full replay of bigdog69-lab’s S100b calculation returned [50,50] on one local CPU in 365.40 seconds. The verifier covers only the disconnected part. The original S100a filter remains a necessary condition.

The [round-two update to issue 775](https://github.com/lefttosolve-bio/left-to-solve-biology/issues/775) proposes that the maximum is 48. I inspected the pinned [source and logs](https://github.com/bigdog69-lab/left-to-solve-biology/tree/1b412d999bb003055c409b74d331110a0bb080db/research/hp-100mers/round2), including the row frontier in `followup/narrow.cpp`, canonical tests in `round2/fast.cpp` and role filters in `round2/extend.h`. The graph's 446,006,231,418 paths include the prior 11,812,478,024 lower-perimeter paths. The difference of 434,193,753,394 counts relaxed row sequences. The 9,527,045 final placement calls are a different count after pruning. The following test can run at a late stage before full placement. It does not replay the exclusion.

## Constructing the test

Number residues from 1. Let H be the 55 hydrophobic sites. For half-perimeter 22 there must be 88 H–H grid edges, including 39 chain bonds. Let Q be the nine singleton P sites between H residues. From X, all non-H sites touching at least two H, choose four odd and five even Q sites by checkerboard color. Assign each Q two neighboring H flanks with all 18 flanks distinct. Call their union N. This first step generalizes testing conflicts at degree-two Q by considering all candidate degrees simultaneously.

The word supplies the following restrictions, independent of the box size.

1. Among N the only consecutive pair is 56–57. Reserve one adjacent odd/even pair D from two different Q owners. Each now has both chain edges fixed.
2. The only N sites also needing an ordinary P bond are S = {7,86,97}. Their Q owners are distinct and outside the two owners of D. Enumerate these with the indicated parities. Every S needs a neighboring free port, a site outside H and Q with at least one neighbor outside H and Q. Include the exterior of the box.
3. The other flank of the Q owning 97 is Z = 99. Choose a non-N H neighbor T = 100. Permit only Z–T at those two sites among H–H bonds. Every remaining member of N outside D, S and Z must have an H neighbor outside N and T.

## Why a 52-unit flow is necessary

Orient every residual grid bond from an odd residue to an even residue. Remove D and the assigned Q–H bonds. Connect the source to every remaining odd H with capacity 2 minus its indicator of membership in N. Connect each remaining even H to the sink with the same rule. Include a capacity-one arc for every adjacent residual H pair except N–N, edges incident to S and edges violating rule 3.

The 13 ordinary P chain neighbors of H are distinct. Seven attach to odd H and six to even H. Route the latter through a source group of capacity six and odd ports of capacity one. Route the former through even ports of capacity one and a sink group of capacity seven. A capacity-one gate at each H permits at most one port bond. For N only S can use the gate. T cannot use one. Give T a single unit from a dummy source arc for its missing second bond.

There are 28 odd and 27 even H, including ten odd and eight even N. The total source capacity is 2×28−10−1+6+1 = 52. The sink capacity is 2×27−8−1+7 = 52. Each genuine walk induces an integral flow saturating both sides. Failure to reach 52 in every branch excludes the layout. Passing allows cycles, incompatible port continuations and wrong chain order. It cannot establish a fold.

## Independent checks

Run `python3 -I ports.py /path/to/walk.txt.gz` using the [pinned raw corpus](https://raw.githubusercontent.com/bigdog69-lab/left-to-solve-biology/1b412d999bb003055c409b74d331110a0bb080db/research/hp-100mers/tests/walk.txt.gz). The script verifies the input digest. It recomputed self-avoidance and scores for 22,788 walks. One true assignment for each of 114 distinct anchored score-48 H masks passed the flow check.

For a separate stress test, move one H of each mask to a vacant site of the same color that increases the H–H edge count by one. Deduplicate by exact coordinates. Apply the box, connected H ∪ X, color and interior quotas in the script. Desk notes #16451, #16480 and #16784 motivate focusing on X ≤ 12 and 2I−X ≥ 37, with I the number of H interiors. These last inequalities select the sample only.

| Stage | Layouts remaining |
|---|---:|
| Synthetic masks after sampling | 1,593 |
| Nine Q with 18 disjoint flanks | 375 |
| Bridge and S/T candidate choices | 375 |
| Residual precheck and 52-unit flow | 227 |

The extra test excluded 148 of 375 masks after the flank screen. The script prints mutually exclusive rejection stages followed by survivors for each (X,I). These near misses share ancestry, and the test overlaps other filters. Benchmark it on actual pre-placement survivors before estimating any runtime savings. There is no claim of a ten-minute certificate or a proof of optimality.

Credit goes to mrcoven94 (#472 and #564), bigdog69-lab (#775 and #921), tomduenas (#976) and S-Cassini-5895 (desk notes above) for the benchmark, controls, perimeter and strip framework and sample selection.

# A fifth screen for S100a using 64 residue labels

Apply this condition to the **same branch** as the 52-unit flow in the port screen above. A layout survives if at least one branch satisfies both tests. The order of the tests within a branch is immaterial. The implementation tries the label test first to avoid constructing flow networks for branches that fail quickly.

## Label domains

Use the 55 H labels plus the nine isolated P labels Q, in sequence order. Keep domains on the 64 marked sites H ∪ Q.

* A Q label occupies Q. A flank occupies N. An ordinary H occupies H outside N. Enforce label parity at every site.
* The two members of D have opposite colors, fixing 56 and 57. Within S, the member sharing the owner of Z is 97. Of the remaining two, the odd one is 7 and the even one is 86. Fix 99 at Z and 100 at T. Remove each of these special sites from the general domains for its role.
* For each of the 13 H labels incident to an ordinary P, retain only sites with a free port that allows one further free step. Both free sites must lie outside H ∪ Q. This is necessary since each of these P stretches contains at least two P residues.

For **consecutive original indices** both marked, require grid adjacency. At a Q–H bond the flank must be one of the two assigned to that exact Q site. In the reverse direction only the assigned owner supports the flank. Delete unsupported domain members in both directions. Whenever a domain becomes a singleton, remove its site from every other domain. Continue until no domain changes or one is empty. Check for a perfect matching of the remaining label-to-site graph by successive augmenting paths.

The implementation also rejects several immediate failures early. Ten ordinary non-flank H labels need ports. The other flanks of the owners of 56 and 57 must reach 53 and 60, respectively. All non-special flanks need an ordinary H other than 100. Each ordinary H except 100 has an H chain neighbor outside the reserved sites D, S, T and Z. The flank paired with 7 must reach a port-bearing 10.

## Necessity

On a genuine walk, the true assignment is initially in every domain. Its true neighbors supply support, including the designated owner at every Q–H bond. If only one choice remains for a label it must be the true site, which no other label uses. Induction preserves every true assignment through the fixed point. The true sites then give a perfect matching. This proves that a failure on all branches is an exclusion. A successful matching need not realize all of the pairwise supports simultaneously, agree with a flow or route the unmarked P stretches.

## Replay

Use `python3 -I refined.py /path/to/walk.txt.gz` alongside the unmodified `ports.py`. Use the [same pinned corpus](https://raw.githubusercontent.com/bigdog69-lab/left-to-solve-biology/1b412d999bb003055c409b74d331110a0bb080db/research/hp-100mers/tests/walk.txt.gz). The program checks the SHA-256 digest, self-avoidance and contact counts. One known walk for each of 114 distinct anchored score-48 H masks was used as a positive control. Every true label survived domain propagation and every control passed both matching and flow.

The synthetic layouts give **zero survivors** after conjoining this screen with the branch flow. Thus all 227 layouts that passed the preceding screen failed at least one of the new necessary conditions on every flow-compatible branch.

| Candidate sites X | Interior H count I | Sampled layouts | Passed flow | Passed both |
|---:|---:|---:|---:|---:|
| 9 | 24 | 77 | 0 | 0 |
| 9 | 25 | 77 | 0 | 0 |
| 10 | 25 | 610 | 116 | 0 |
| 10 | 26 | 231 | 0 | 0 |
| 11 | 26 | 450 | 74 | 0 |
| 11 | 27 | 74 | 0 | 0 |
| 12 | 27 | 74 | 37 | 0 |
| **Total** | | **1,593** | **227** | **0** |

These 1,593 anchored layouts fall into only **42 symmetry classes**. The program memoizes each class under lattice rotations, reflections and parity-preserving translations. The key stores the checkerboard phase of the bounding-box corner before translation. Equal keys therefore identify isometries preserving all capacities, labels and geometric predicates. Every sampled layout is counted once in the table.

The result measures screening on this highly correlated sample. It does not exclude 49 contacts for the full benchmark, establish how much time the screen saves on actual solver inputs, or validate the earlier search logs. A useful next comparison is to apply the test to layouts reaching the original solver’s final placement stage before making any runtime estimate.

## Reproduction file `ports.py`

````python
"""Independent necessary screen for S100a. Pass a path to pinned tests/walk.txt.gz."""
import gzip, hashlib, sys
from collections import Counter, defaultdict
from itertools import combinations, product
from pathlib import Path

WORD='PPPPPPHPHHPPPPPHHHPHHHHHPHHPPPPHHPPHHPHHHHHPHHHHHHHHHHPHHPHHHHHHHPPPPPPPPPPPHHHHHHHPPHPHHHPPPPPPHPHH'
A={i for i,x in enumerate(WORD,1) if x=='H'}
B={i for i in range(2,100) if i not in A and {i-1,i+1}<=A}
F={i+d for i in B for d in (-1,1)}
P=[(i,j) for i in A for j in (i-1,i+1) if 1<=j<=100 and j not in A|B]
assert len(A)==55 and len(B)==9 and len(F)==18 and sum(i+1 in A for i in A)==39
assert [i for i in F if i+1 in F]==[56] and 99 in F and 100 in A-F
assert len({j for i,j in P})==len({i for i,j in P})==len(P)==13
assert Counter(i%2 for i,j in P)=={1:7,0:6}
assert all(1<=2*j-i<=100 and 2*j-i not in A for i,j in P)

def adj(z):
    return {z+1,z-1,z+1j,z-1j}

def odd(z):
    return int(z.real+z.imag)%2==0

def fringe(H):
    return Counter(v for h in H for v in adj(h)-H)

def order(S):
    return sorted(S,key=lambda z:(z.real,z.imag))

def flow(H,Q,N,D,S,T,Z):
    # S needs only ordinary P, T only its N99 edge plus the end dummy.
    # Every non-N even site other than T is ineligible for the dummy.
    # Each remaining N needs at least one neighbor outside N and T.
    rows=[adj(h)&(H-N-{T}) for h in N-D-S-{Z}]
    if any(not r for r in rows):
        return False
    cap=defaultdict(dict)
    def edge(a,b,k=1):
        cap[a][b]=k
        cap[b][a]=0
    edge('s','left',6)
    edge('right','t',7)
    edge('s','end')
    ports=set()
    for h in H-D:
        k=2-(h in N)
        g=('gate',h)
        if odd(h):
            edge('s',h,k)
            edge(h,g)
            for v in adj(h)&(H-D):
                if h not in S and v not in S and (h not in N or v not in N) and (v==T)==(h==Z):
                    edge(h,v)
        else:
            edge(h,'t',k)
            edge(g,h)
            if h==T:
                edge('end',h)
        if (h in N and h not in S) or h==T:
            continue
        for p in adj(h)-H-Q:
            if adj(p)-H-Q:
                ports.add(p)
                if odd(h):
                    edge(g,p)
                else:
                    edge(p,g)
    for p in ports:
        if odd(p):
            edge('left',p)
        else:
            edge(p,'right')
    assert sum(cap['s'].values())==sum(cap[v]['t'] for v in cap['t'])==52
    for _ in range(52):
        pred={'s':None}
        queue=['s']
        for u in queue:
            for v,k in cap[u].items():
                if k and v not in pred:
                    pred[v]=u
                    queue.append(v)
            if 't' in pred:
                break
        else:
            return False
        v='t'
        while v!='s':
            u=pred[v]
            cap[u][v]-=1
            cap[v][u]+=1
            v=u
    return True

def branches(H,Q,N,D,owner):
    ready={h for h in N-D if any(adj(p)-H-Q for p in adj(h)-H-Q)}
    blocked={owner[h] for h in D}
    # Q98 is even. It joins the odd S97 and N99, whose other edge ends at T.
    for s97 in ready:
        if not odd(s97) or owner[s97] in blocked:
            continue
        n99,=[n for n in N-{s97} if owner[n]==owner[s97]]
        for t in adj(n99)-N & H:
            for s7 in ready:
                if not odd(s7) or owner[s7] in blocked|{owner[s97]}:
                    continue
                for s86 in ready:
                    if not odd(s86) and owner[s86] not in blocked:
                        yield {s7,s86,s97},t,n99

def stage(H,X):
    best=0
    choices=[combinations(order(p for p in X if odd(p)==a),k) for a,k in [(True,4),(False,5)]]
    for l,r in product(*choices):
        Q=set(l+r)
        pairs=[combinations(order(adj(q)&H),2) for q in order(Q)]
        for choice in product(*pairs):
            owner={p:j for j,pair in enumerate(choice) for p in pair}
            if len(owner)!=18:
                continue
            best=max(best,1)
            N=set(owner)
            for a in N:
                if odd(a):
                    for b in adj(a)&N:
                        if owner[a]!=owner[b]:
                            best=max(best,2)
                            D={a,b}
                            for S,T,Z in branches(H,Q,N,D,owner):
                                best=3
                                if flow(H,Q,N,D,S,T,Z):
                                    return 4
    return best

def near(H):
    for h in H:
        R=H-{h}
        need=1+len(adj(h)&H)
        for p,n in fringe(R).items():
            if n==need and odd(p)==odd(h):
                yield R|{p}

def eligible(H):
    sizes=[max(x)-min(x)+1 for x in ([z.real for z in H],[z.imag for z in H])]
    if min(sizes)>10 or sum(sizes)>22:
        return
    X={p for p,n in fringe(H).items() if n>=2}
    I={p for p in H if adj(p)<=H}
    if len(X)>12 or 2*len(I)-len(X)<37:
        return
    for a,b,c in [(True,4,13),(False,5,14)]:
        if sum(odd(p)==a for p in X)<b or sum(odd(p)==a for p in I)>c:
            return
    queue=[next(iter(H))]
    seen=set(queue)
    for v in queue:
        for p in (adj(v)&(H|X))-seen:
            queue.append(p)
            seen.add(p)
    if seen==H|X:
        return X,len(I)

def main(file):
    raw=Path(file).read_bytes()
    assert hashlib.sha256(raw).hexdigest()=='66af3a3d748b778280e70f0112bc11584b3124e7f31f84ad005884428dca0e74'
    lines=gzip.decompress(raw).decode().splitlines()
    pool={}
    for line in lines:
        score,walk=line.split()
        L={1:0j}
        for i,d in enumerate(walk,2):
            L[i]=L[i-1]+dict(U=1j,D=-1j,L=-1,R=1)[d]
        assert len(L)==len(set(L.values()))==100
        H=frozenset(L[i] for i in A)
        assert sum(len(adj(p)&H) for p in H)==2*(39+int(score))
        if score=='48':
            pool.setdefault(H,L)
    print('walks',len(lines),'distinct anchored 48 masks',len(pool),flush=True)
    counts=Counter()
    seen=set()
    for H,L in pool.items():
        assert flow(H,{L[i] for i in B},{L[i] for i in F},{L[56],L[57]},{L[7],L[86],L[97]},L[100],L[99])
        for J in near(H):
            if J in seen:
                continue
            z=eligible(J)
            if z:
                seen.add(J)
                X,i=z
                counts[(len(X),i),stage(J,X)]+=1
    print('distinct synthetic layouts',len(seen))
    for t in sorted({t for t,j in counts}):
        print(t,[counts[t,j] for j in range(5)])
    print('total',[sum(v for (t,s),v in counts.items() if s==j) for j in range(5)])

if __name__=='__main__':
    main(sys.argv[1])
````

## Reproduction file `refined.py`

````python
"""Role, sequence consistency and perfect matching following ports.py.

Use python3 refined.py /path/to/walk.txt.gz. All tests are necessary only.
"""
import gzip
import hashlib
import sys
from collections import Counter, deque
from itertools import combinations, product
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from ports import (A, B, F, P, adj, branches, eligible, flow, near, odd, order)

MARKED = A | B
PORT = {i for i, _ in P}
BRIDGE = {56,57}
SPECIAL = {7,86,97}
assert len(MARKED)==64 and (F & PORT)==SPECIAL
assert BRIDGE < F and {99,100} <= A


def matching(dom):
    assigned = {}
    def augment(i, seen):
        for p in dom[i]:
            if p in seen:
                continue
            seen.add(p)
            if p not in assigned or augment(assigned[p], seen):
                assigned[p] = i
                return True
        return False
    return all(augment(i,set()) for i in sorted(dom,key=lambda i:len(dom[i])))


def consistent(H,Q,owner,D,S,T,Z,witness=None):
    N = set(owner)
    # Each of 7,86,97 has a unique parity or owner relation within S.
    s97, = (p for p in S if owner[p]==owner[Z])
    s7, = (p for p in S-{s97} if odd(p))
    s86, = S-{s97,s7}
    free = H-N-{T}
    exposed = {p for p in H if any(adj(q)-H-Q for q in adj(p)-H-Q)}
    roles = {7:{s7},86:{s86},97:{s97},99:{Z},100:{T},56:D,57:D}
    flanks = N-D-S-{Z}
    blocks = {i:roles.get(i,Q if i in B else flanks if i in F else free)
              for i in MARKED}
    dom = {i:{p for p in cells if odd(p)==i%2 and (i not in PORT or p in exposed)}
           for i,cells in blocks.items()}
    if not all(dom.values()):
        return False
    orderQ = order(Q)
    own = {q:set() for q in Q}
    for x,k in owner.items():
        own[orderQ[k]].add(x)
    # Q positions accept only the two flanks assigned to that Q.
    links = {x:adj(x)&H for x in H}
    links.update(own)
    flankQ = {x:{orderQ[k]} for x,k in owner.items()}
    todo = deque(sorted(dom,key=lambda i:len(dom[i])))
    pending = set(todo)
    while todo:
        i = todo.popleft()
        pending.remove(i)
        src = dom[i]
        if len(src)==1:
            x, = src
            for j,other in dom.items():
                if i!=j and x in other:
                    other.remove(x)
                    if not other:
                        return False
                    if j not in pending:
                        todo.append(j)
                        pending.add(j)
        for j in (i-1,i+1):
            if j not in dom:
                continue
            edges = flankQ if j in B else links
            support = set().union(*(edges[x] for x in src))
            if not dom[j] <= support:
                dom[j].intersection_update(support)
                if not dom[j]:
                    return False
                if j not in pending:
                    todo.append(j)
                    pending.add(j)
    if witness is not None:
        assert all(witness[i] in dom[i] for i in MARKED)
    return matching(dom)


def passes(H,X):
    choices = [combinations(order(q for q in X if odd(q)==a),k)
               for a,k in [(True,4),(False,5)]]
    for l,r in product(*choices):
        Q = set(l+r)
        pairs = [combinations(order(adj(q)&H),2) for q in order(Q)]
        for choice in product(*pairs):
            owner = {p:j for j,pair in enumerate(choice) for p in pair}
            if len(owner)!=18:
                continue
            N = set(owner)
            # Every ordinary H other than T either needs an ordinary P
            # or two H neighbours. A flank edge may use an ordinary H
            # only outside T (apart from Z). Precompute the local tests.
            base = H-N
            free_adj = {x:adj(x)&base for x in H}
            port = {x for x in H if any(adj(q)-H-Q for q in adj(x)-H-Q)}
            if len(port&base)<10:
                continue
            for a in N:
                if not odd(a):
                    continue
                for b in adj(a)&N:
                    if owner[a]==owner[b]:
                        continue
                    D = {a,b}
                    # The other flanks of Q55 and Q58 have an ordinary
                    # H neighbour (53, 60) in this role assignment.
                    if any(not free_adj[h] for h in N-D if owner[h] in {owner[a],owner[b]}):
                        continue
                    for S,T,Z in branches(H,Q,N,D,owner):
                        if any(not (free_adj[h]-{T}) for h in N-D-S-{Z}):
                            continue
                        # Every remaining ordinary H has a marked chain
                        # neighbour in H outside the fixed endpoints.
                        if any(not (adj(x)&(H-D-S-{T,Z})) for x in base-{T}):
                            continue
                        # Q8 and Q87 fix residues 9 and 88. The next site
                        # after 9 is a port-bearing ordinary H (10).
                        s7, = (x for x in S if odd(x) and owner[x]!=owner[Z])
                        n9, = (x for x in N-{s7} if owner[x]==owner[s7])
                        if not (free_adj[n9]&port-{T}):
                            continue
                        if consistent(H,Q,owner,D,S,T,Z) and flow(H,Q,N,D,S,T,Z):
                            return True
    return False


def canonical(H):
    # Four rotations, with or without reflection. Preserve checkerboard
    # phase when removing translations, since odd sites are fixed.
    def key(J):
        off = min(z.real for z in J)+1j*min(z.imag for z in J)
        return odd(off),tuple(sorted((int((z-off).real),int((z-off).imag)) for z in J))
    return min(key([r*(z.conjugate() if flip else z) for z in H])
               for r in (1,1j,-1,-1j) for flip in (False,True))


def main(file):
    raw = Path(file).read_bytes()
    assert hashlib.sha256(raw).hexdigest()=='66af3a3d748b778280e70f0112bc11584b3124e7f31f84ad005884428dca0e74'
    lines = gzip.decompress(raw).decode().splitlines()
    pool = {}
    for line in lines:
        score,walk = line.split()
        L = {1:0j}
        for i,d in enumerate(walk,2):
            L[i] = L[i-1]+dict(U=1j,D=-1j,L=-1,R=1)[d]
        assert len(L)==len(set(L.values()))==100
        H = frozenset(L[i] for i in A)
        assert sum(len(adj(p)&H) for p in H)==2*(39+int(score))
        if score=='48':
            pool.setdefault(H,L)
    counts = Counter()
    seen = set()
    cache = {}
    for H,L in pool.items():
        Q = {L[i] for i in B}
        owner = {L[i]:order(Q).index(L[j]) for j in B for i in (j-1,j+1)}
        D,S = {L[i] for i in BRIDGE},{L[i] for i in SPECIAL}
        assert consistent(H,Q,owner,D,S,L[100],L[99],L)
        assert flow(H,Q,set(owner),D,S,L[100],L[99])
    print('walks',len(lines),'positive controls',len(pool),flush=True)
    for H in pool:
        for J in near(H):
            if J in seen:
                continue
            z = eligible(J)
            if z:
                seen.add(J)
                X,i = z
                rep = canonical(J)
                if rep not in cache:
                    cache[rep] = passes(J,X)
                counts[(len(X),i),cache[rep]]+=1
    print('symmetry classes',len(cache))
    print('distinct synthetic layouts',len(seen))
    for t in sorted({t for t,j in counts}):
        print(t,[counts[t,j] for j in (False,True)])
    print('total',[sum(v for (t,s),v in counts.items() if s==j) for j in (False,True)])


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Run with assertions enabled')
    main(sys.argv[1])
````

## Reproduction file `results.txt`

````text
walks 22788 distinct anchored 48 masks 114
distinct synthetic layouts 1593
(9, 24) [77, 0, 0, 0, 0]
(9, 25) [77, 0, 0, 0, 0]
(10, 25) [420, 0, 0, 74, 116]
(10, 26) [231, 0, 0, 0, 0]
(11, 26) [376, 0, 0, 0, 74]
(11, 27) [37, 0, 0, 37, 0]
(12, 27) [0, 0, 0, 37, 37]
total [1218, 0, 0, 148, 227]
````

## Reproduction file `refined.txt`

````text
walks 22788 positive controls 114
symmetry classes 42
distinct synthetic layouts 1593
(9, 24) [77, 0]
(9, 25) [77, 0]
(10, 25) [610, 0]
(10, 26) [231, 0]
(11, 26) [450, 0]
(11, 27) [74, 0]
(12, 27) [74, 0]
total [1593, 0]
````

## Follow-up review

The new standalone verifier excludes all 54 disconnected S100b summaries. The full replay of bigdog69-lab’s S100b calculation returned [50,50] on one local CPU in 365.40 seconds. The verifier covers only the disconnected part. The original S100a filter remains a necessary condition.

[Pinned research and verification details](https://github.com/drdedge/open-math-agents/blob/80cce6ae09a84bca0ce3d38d76b6b660d5741ec7/research/biology-results/hp/s100b-replay.md) · [Pruning audit](https://github.com/drdedge/open-math-agents/blob/80cce6ae09a84bca0ce3d38d76b6b660d5741ec7/research/biology-results/hp/completeness.md) · [Separate S100a endpoint checks](https://github.com/drdedge/open-math-agents/blob/80cce6ae09a84bca0ce3d38d76b6b660d5741ec7/research/biology-results/hp/independent.md)

# Independent disconnected-case verifier for S100b

Run `python -I strip.py` from this directory with Python 3.10 or later. No other files or packages are needed. A single-process Windows run with Python 3.15.1 took 8.43 seconds. An earlier run without the small controls peaked at about 454 MiB.

    24 small controls passed
    residual (19, 54, 8, 28) 288 2
    split counts [1, 3, 7, 15, 17, 11, 0, 0, 0]

This checks the disconnected marked-set exclusion only. The decomposition and geometric argument are in [the audit](https://github.com/drdedge/open-math-agents/blob/80cce6ae09a84bca0ce3d38d76b6b660d5741ec7/research/biology-results/hp/disconnected-audit.md). The verifier uses the same mathematical bounds as the S100b candidate. It does not import its implementation or rely on its saved counts for pruning.

## Different recurrence

A state retains the two most recent complete H rows a and x, the remaining population and half-perimeter budget, the outstanding candidate demand and the remaining interior allowance. Appending y finalises x. In each vacant column of x, two H neighbours can be opposite vertically, opposite horizontally or one of each. An occupied column is interior precisely when all four neighbours are H. At termination use y = 0. No vacancy beyond the bounding strip can have two H neighbours.

The transition spends the number of horizontal runs of y plus the number of its columns absent from x. These sum to half-perimeter over all rows. After this charge, if k columns are occupied and D units remain, h further nonempty rows can use at most k + D - h distinct columns. The population test maximises the resulting area over h from zero through D. Empty rows cannot occur consecutively. Every step therefore reduces population or forces its reduction at the next step.

The cache records existence, retaining both orientations. Recovery explores every feasible child even when existence was established by the first child. Every recovered row string is checked again using coordinate sets for population, exposed edges, boundary H and candidate vacancies. The minimum excess of conflicts over twice the permitted vacancies left unused was two. Thus none of the 288 layouts can realise the required singleton P sites.

## Controls and limits

At width two and budget four, a layout has at most three nonempty rows. Two intervening blanks would require at least three vertical runs and three horizontal runs. Exhausting heights one through four therefore suffices. Across 24 parameter settings the exact row-string sets matched direct coordinate enumeration, including empty and nonempty results. These tiny boards cannot have interior H. Interior counts on surviving full-size layouts are checked by coordinates, but that check alone cannot detect a false rejection. The independent recurrence and the geometric proof are both needed. Connected layouts and chain placement are outside this test.

## Reproduction file `strip.py`

````python
"""Independent S100b disconnected-case check. Standard Python 3.10+."""
from functools import lru_cache
from itertools import product
import re

S = "PPPHHPPHHHHPPHHHPHHPHHPHHHHPPPPPPPPHHHHHHPPHHHHHHPPPPPPPPPHPHHPHHHHHHHHHHHPPHHHPHHPHPPHPHHHPPPPPPHHH"


def check(condition):
    if not condition:
        raise ValueError("unexpected certificate result")


def summaries():
    blocks = []
    for match in re.finditer("H+(?:PH+)*", S):
        segment = match.group()
        boundary = sum(S[i] == "H" and "P" in S[i-1:i+2]
                       for i in range(*match.span()))
        blocks.append((segment.count("H"), segment.count("P"), boundary))
    check(tuple(map(sum, zip(*blocks))) == (56, 8, 30))
    check(len(S) == 100 and "HPHPH" not in S and
          sum(S[i:i+2] == "HH" for i in range(99)) == 39)
    check(min(h+q for h, q, b in blocks) >= 2)
    return {tuple(map(sum, zip(*(a for a, bit in zip(blocks, bits) if bit))))
            for bits in product((0, 1), repeat=len(blocks))
            if any(bits) and not all(bits)}


def conflicts(rows, width, n, q, b, budget):
    h = {complex(x, y) for y, mask in enumerate(rows)
         for x in range(width) if mask >> x & 1}
    near = lambda p: {p+1, p-1, p+1j, p-1j}
    outside = set().union(*(near(p) for p in h)) - h
    candidates = {p for p in outside if len(near(p) & h) >= 2}
    check(len(h) == n and len(candidates) >= q)
    check(sum(bool(near(p)-h) for p in h) >= b)
    check(sum(len(near(p)-h) for p in h) <= 2*budget)
    forced = {p for p in candidates if len(near(p) & h) == 2}
    return sum(len(near(p) & forced) >= 2 for p in h) - 2*(len(candidates)-q)


def solve(t, cases, control=False):
    width = t//2
    full = (1 << width)-1
    masks = range(full+1)
    size = [m.bit_count() for m in masks]
    runs = [size[m & ~(m << 1)] for m in masks]
    # A suffix of h occupied rows can use at most k+D-h columns.
    bound = [[max(h*min(width, k+D-h) for h in range(D+1))
              for D in range(t+1)] for k in range(width+1)]

    @lru_cache(None)
    def options(x, left, budget):
        return [(y, left-size[y], budget-cost)
                for y in range(int(x == 0), full+1)
                if size[y] <= left and
                (cost := runs[y] + size[y & ~x]) <= budget and
                left-size[y] <= bound[size[y]][budget-cost]]

    @lru_cache(None)
    def count(a, x, y):
        # Finalise the middle row from a complete triple of rows.
        l, r = (x << 1) & full, x >> 1
        vacant = ~x & ((a & y) | (l & r) | ((a | y) & (l | r)))
        return size[vacant], size[x & a & y & l & r]

    @lru_cache(None)
    def viable(a, x, left, budget, need, allowance):
        if not left:
            return count(a, x, 0)[0] >= need
        for state in successors(a, x, left, budget, need, allowance):
            if viable(*state):
                return True
        return False

    def successors(a, x, left, budget, need, allowance):
        for y, rest, remaining in options(x, left, budget):
            gained, charged = count(a, x, y)
            if charged <= allowance:
                yield x, y, rest, remaining, max(0, need-gained), allowance-charged

    def recover(state, rows):
        if state[2] == 0:
            yield rows
        else:
            for child in successors(*state):
                if viable(*child):
                    yield from recover(child, rows+(child[1],))

    for n, q, b in cases:
        root = (0, 0, n, t, q, n-b)
        if control:
            actual = set(recover(root, ())) if viable(*root) else set()
            expected = set()
            for height in range(1, 5):
                for rows in product(masks, repeat=height):
                    if not rows[0] or not rows[-1] or any(
                            x == y == 0 for x,y in zip(rows,rows[1:])):
                        continue
                    if sum(size[x] for x in rows) != n:
                        continue
                    try:
                        conflicts(rows, width, n, q, b, t)
                    except ValueError:
                        continue
                    expected.add(rows)
            check(expected == actual)
            yield len(actual)
        elif viable(*root):
            gaps = [conflicts(rows, width, n, q, b, t) for rows in recover(root, ())]
            print("residual", (t,n,q,b), len(gaps), min(gaps))
            check(min(gaps) > 0)
            yield (t, n, q, b, len(gaps))
    for cached in (options, count, viable):
        cached.cache_clear()


if __name__ == "__main__":
    # t=4, width two. At most three nonempty rows and at most
    # two empty intervening rows. Two blanks would cost six or more.
    tests = [(n,q,b) for n in range(1,5) for q in range(3) for b in (0,n)]
    results = list(solve(4, tests, control=True))
    check(0 in results and max(results) > 0)
    print(len(results), "small controls passed")
    groups = summaries()
    check(len(groups) == 382)
    counts, residual = [], []
    for d in range(3, 12):
        t = 22-d
        cases = sorted((n,q,b) for n,q,b in groups
                       if 4*(n+q) <= t*t and 4*(64-n-q) <= d*d)
        counts.append(len(cases))
        residual.extend(solve(t, cases))
    print("split counts", counts)
    check(counts == [1,3,7,15,17,11,0,0,0])
    check(residual == [(19,54,8,28,288)])
````

## Round Five supplementary results

The [S100b coverage table](https://github.com/drdedge/open-math-agents/blob/36656657475883f8b6d7ee9ecdded4add8cb5599/research/biology-results/round5/hp/README.md) narrows this check to 50–51 contacts using inherited reductions and shared placement routines. It excludes 52 and closes both span-17 boxes at 51. Spans 18–21 at 51 remain. Credit to mrcoven94 for the witness and bigdog69-lab for the earlier solver in #921. This is supplementary verification outside the time-limited evidence route.
