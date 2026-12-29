# A thirteen-character obstruction cannot consist entirely of two-block characters

**Status.** Mathematical reduction for review, for the five-state part of the [perfect phylogeny problem](https://lefttosolve.com/biology/p/perfect-phylogeny-local-obstructions-four-states). This gives no new lower-bound witness or certified interval. The mixed case and the value of f(5) remain open here.

## Statement

A block is a state with at least two taxa. A gap is a taxon alone in its state. We use complete characters with at most five states. Thus a character with exactly two blocks is a partial split with at most three gaps. A family is **7-local** if every subfamily of at most seven characters has a display.

**Theorem.** Minimise, in order, the number k of characters, the number n of taxa, and the total number of states among 7-local incompatible families. If k = 13 and n ≥ 13, at least one character has three or more blocks.

The same exclusion holds when the minimisation itself is restricted to families with at most two blocks per character. All the reductions below stay in that class. In particular, assuming the small-taxon computation of [#1280](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1280), a smallest counterexample within this restricted class would have 8 ≤ k ≤ 12. The theorem with n ≥ 13 has no computational dependency.

The starting point is the merger count of [greenpendulum, #1284, §6](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1284). The point of the argument below is to use its equality case on the two sides of an edge, then reduce the remaining case to a connected graph.

## 1. Rigidity in a display with one character omitted

Use unrooted trees with taxa on distinct leaves. A display means that for each character the minimal subtrees (hulls) of its states are pairwise vertex-disjoint. Labels can be placed on pendant leaves, and vertices of high degree resolved, since at most one hull of a given character uses a vertex being resolved. With just two blocks a display is equivalent to an edge separating them. A gap leaf cannot interfere with either hull. A character with fewer than two blocks imposes no constraint and can be dropped.

Suppose all thirteen characters have two blocks. Every deletion of a character or taxon is compatible by minimality. For a character c with blocks A, B and gap x, say that an omission j other than c permits x on A if some display without j has an edge separating A from B with x on the A side.

Merging x into A strengthens c and reduces the number of states. The modified family remains incompatible, so it has an incompatible subfamily of size at most seven. That subfamily must contain the modified c and every j permitting x on A. Indeed, otherwise a display without j with the indicated edge would display the subfamily. Hence at most six omissions permit x on A. The same holds for B. There are twelve omissions and every one permits at least one choice. Therefore **each side occurs six times, and in a given omission all displays and all separating edges agree on the side of every gap**.

We use the following consequence. For two characters, form the 2 by 2 table of intersections between their blocks, temporarily ignoring gaps. Four occupied cells are impossible since two edge splits in a tree have an empty intersection among the four. If exactly three cells are occupied, say the missing intersection is U with V, then U is contained in the block opposite V, and V in the block opposite U. Indeed, a member of U that was a gap of the other character could be assigned to V in six omissions, at least five of them retaining both characters. That would fill the fourth cell. Interchange the characters for the other containment. We call this the **three-cell rule**.

## 2. A character with two blocks of size at least four is impossible

Suppose d has blocks P, D of size at least four each. Take a display without d and select one separating edge for each retained character. At least one selected edge cuts **both** P and D, meaning that each meets both sides. Otherwise contract unselected internal edges, keeping pendant edges. The P and D hulls now share no edge, since a shared edge would cut both. If they meet at one vertex, split that vertex to separate the incident branches used by the two hulls. The selected splits persist and d can be displayed, a contradiction.

Let c supply such a selected edge. Its sides are S and T. At least n − 6 ≥ 7 taxa are in blocks of both c and d. There cannot be three occupied cells in their intersection table, because the three-cell rule keeps the missing cell empty even after assigning the gaps of c to sides. Both rows of d are occupied since c has at most three gaps. Thus there are exactly two occupied cells, one in each row. Rename the rows and sides so that an intersection of size at least four is in row P and on side T.

It follows that M = P ∩ S consists entirely of gaps of c. It is nonempty since the edge cuts P. It has at most two taxa. Indeed D also meets both sides but has only one occupied cell, so at least one gap of c belongs to D. Also |P ∩ T| ≥ 4, and D meets T.

**No retained block E contained in S meets both M and S outside M.** To see this, suppose E does and write E' for the other block of its character e. Then E meets P and E' meets P as well, since at least four P taxa are in T and e has at most three gaps. At least one of E, E' meets D, since |D| ≥ 4. They cannot both meet D. If E meets D, the three-cell rule gives D contained in E, impossible since D meets T. If E' meets D, the rule gives E contained in P, hence E contained in M, again impossible.

Now detach the leaves in M and reattach them at a subdivision of the selected edge, as a single leaf or a cherry. Degree-two vertices may be suppressed afterwards. Here are all possibilities for a retained block meeting M.

* If contained in S, it lies wholly in M by the preceding paragraph. Its new hull lies on the new pendant branch.
* Otherwise it meets T. Its connections to the unmoved taxa now start at the subdivision point, so outside the new pendant branch its hull is contained in the old hull with the edge subdivided. At most one block of a character can do this, since it used the selected edge.
* With at most two moved leaves, a block wholly inside M uses both leaves, so it cannot coexist in the same character with a second block meeting M. Singleton leaves impose no restriction.

The changed tree still displays every retained character. The two edges on either side of the attachment now both separate the blocks of c, putting M on opposite sides in the same omission. This contradicts rigidity.

## 3. Small blocks give a graph contradiction

Every character i now has a small block A_i of size two or three and a large block B_i of size at least n − 6. Every two large blocks intersect in at least n − 12 ≥ 1 taxa.

In any display of any nonempty subfamily, the large-block hulls therefore have a common vertex r, by the Helly property of subtrees. For completeness, root the tree anywhere and choose the deepest of the vertices nearest the root in the respective hulls. For each other hull a point of intersection with the chosen hull has both nearest vertices on its root path, so the deeper one lies in both hulls.

Root the display at r. For each i and every two distinct a, a' in A_i and b in B_i, it must then display the rooted triple aa'|b. This means some cluster of descendants contains a and a' but excludes b. Indeed, the hull of A_i is disjoint from the paths from r to all members of B_i. Conversely, if a rooted tree displays all these triples, the cluster at the lowest common ancestor of A_i contains no member of B_i. Take a pair of A_i leaves attaining that ancestor. Its triples exclude every b in B_i. Thus forgetting the root gives the required unrooted display. If necessary use an internal root by moving a common leaf root to its neighbour, which belongs to every large hull containing that leaf.

Here is the rooted-triple graph test, including the direction used for isolated taxa. For each subset Y of at least two taxa form H(Y) with vertex set Y and an edge aa' of colour i whenever a, a' are distinct members of A_i in Y and **some b in B_i also lies in Y**. A rooted display exists exactly when every H(Y) is disconnected. In a display the branches below the lowest common ancestor of Y give a nontrivial partition with no edge across it. Conversely, recursively split the current set into graph components and hang their trees below a new root. For any required triple, its paired taxa stay together until the third taxon separates from them. This is the usual BUILD argument for rooted triples.

Incompatibility therefore gives a Y with H(Y) connected. Every spanning tree of H(Y) needs all thirteen colours, since otherwise a proper subfamily would already have a connected graph on Y. Thus |Y| ≥ 14 and n ≥ 14. After deleting any one taxon the large blocks still intersect pairwise, since before deletion their pairwise intersections have size at least n − 12 ≥ 2. Hence compatibility after that deletion still implies rooted compatibility. If Y omitted a taxon, deleting that taxon would preserve H(Y), a contradiction. So Y is the entire taxon set.

Finally delete a leaf of a spanning tree of H(Y). Each remaining tree edge retains a witness in its large block, since each large block had at least n − 6 members. The resulting graph is still connected, contradicting compatibility after taxon deletion. This proves the theorem.

For the conditional numerical corollary, a smallest family restricted to two blocks cannot have k ≥ 14 either. The merger bound in §1 gives k − 1 ≤ 12 whenever a gap exists. With no gaps all characters are full splits, and pairwise compatible full splits are jointly compatible. To see the latter, orient each split away from a fixed taxon. The resulting subsets are nested or disjoint, and their inclusion tree with singleton leaves displays them all.

## Scope and checks

This argument does not eliminate a mixture of two-block characters and characters with three or more blocks. In particular, picking just one separating edge per retained character in §2 relies on the two-block assumption. No claim is made about the status of the other proposed bounds on this problem.

The optional replay below checks the two incidence arguments and independently tests the leaf move on every labelled unrooted binary tree on six and seven leaves. For this test both orientations of every eligible edge are considered, as are all choices of one or two moving leaves leaving at least two taxa on their original side. It tests each retained two-block character with at most three gaps that is displayed before the move and meets the stated no-mixing condition. The negative control counts losses if that condition is dropped. It does not check the theorem on thirteen taxa by enumeration. The proof above does not use this code.

Background and credit. The question and the known seven-character lower bound are described by [Shutters, Vakati and Fernández-Baca](https://arxiv.org/abs/1205.5779), who also discuss the rooted-triple bound. The equality argument starts from [#1284, §6](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1284). The conditional small-taxon input is [#1280](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1280), which I have not independently recomputed. The public team survey in desk note #20990 motivated the choice of k = 13. This note and the Python cross-check were developed with OpenAI Codex (GPT-6) for Alex-Bouchet. Independent mathematical review requested.

<details>
<summary>Optional Python 3.12 replay and expected output</summary>

```python
"""Finite cross-checks for the two-block note. Python 3.12, standard library.
The mathematical argument does not depend on these tests.
"""
from itertools import product

def tables():
    # Order of the entries is row-major. The bottom row and last column
    # aggregate singleton taxa. Interior counts clipped at 7 preserve the tests.
    for a,b,c,d in product(range(8),repeat=4):
        for u,v,w,t,z in borders:
            yield ((a,b,u),(c,d,v),(w,t,z))

borders=[p for p in product(range(4),repeat=5)
         if sum(p[2:])<=3 and p[0]+p[1]+p[4]<=3]

def legal(m):
    # Directly require every individual gap can move to either side
    # without creating four occupied core intersections. For each move
    # the remaining gaps are still free.
    support=sum(bool(m[i][j]) for i in range(2) for j in range(2))
    if support==4:return False
    if support<=2:return True
    for i,j in product(range(2),repeat=2):
        if not m[i][j] and (m[2][j] or m[i][2]):return False
    return True

def check_tables():
    first=second=0
    for m in tables():
        if min(sum(m[i]) for i in range(2))<4:continue
        if min(sum(row[j] for row in m) for j in range(2))<2:continue
        if not legal(m):continue
        # Row P, D. Column E, E'. E contains some P, E' some P
        # and some D. A mixed E would meet the moved set and its complement.
        if m[0][0] and m[0][1] and m[1][1]:
            second+=1
            assert not m[1][0] and not m[2][0],m
        # Row P,D. Columns the two blocks of c. Complete just the
        # c gaps to obtain two sides of the actual split.
        if sum(sum(row[:2]) for row in m[:2])<7:continue
        for i,j in product(range(m[0][2]+1),range(m[1][2]+1)):
            cut=((m[0][0]+i,m[0][1]+m[0][2]-i),
                 (m[1][0]+j,m[1][1]+m[1][2]-j))
            if min(sum(cut,()))==0:continue
            first+=1
            assert any(m[r][s]==0 and cut[r][1-s]>=4 and cut[r][s]<=2
                       for r,s in product(range(2),repeat=2)),(m,cut)
    assert first and second
    print('Incidence tables: cut cases',first,'nested cases',second)

def trees(n):
    # Both orientations of every edge, including pendant edges.
    if n==3:
        yield frozenset(range(1,7))
        return
    x=1<<(n-1)
    for tree in trees(n-1):
        for side in tree:
            if side&1:continue
            other=x-1-side
            yield frozenset({x,x-1,side,other,side|x,other|x}|
                {u if u&side==u or u&other==u else u|x for u in tree})

def check_trees(n):
    whole=(1<<n)-1
    blocks=[a for a in range(1,whole) if a.bit_count()>=2]
    chars=[(a,b) for a in blocks for b in blocks if a<b and not a&b
           and (whole^a^b).bit_count()<=3]
    # One bit per character for simultaneous checks.
    accepts={s:sum(1<<i for i,(a,b) in enumerate(chars)
                   if (a&s==a and not b&s) or (b&s==b and not a&s))
             for s in range(1,whole)}
    def display(t):
        result=0
        for s in t: result|=accepts[s]
        return result
    good={}
    for s in blocks:
        if (whole^s).bit_count()<2:continue
        for m in range(1,whole):
            if m&s!=m or m.bit_count()>2 or (s^m).bit_count()<2:continue
            good[s,m]=sum(1<<i for i,ab in enumerate(chars)
                if not any(w&s==w and w&m and w&(s^m) for w in ab))
    total=moves=tests=negative=0
    for tree in trees(n):
        total+=1
        assert len(tree)==4*n-6
        before=display(tree)
        for s in tree:
            if (whole^s).bit_count()<2 or s.bit_count()<3:continue
            # Orient the old subtrees away from the split edge.
            away={u for u in tree if u&s in (u,0)}
            for m in range(1,whole):
                if (s,m) not in good:continue
                after=display(({u&~m for u in away}-{0})|{m})
                applicable=before&good[s,m]
                assert not applicable&~after,(n,tree,s,m)
                moves+=1
                tests+=applicable.bit_count()
                negative+=(before&~after).bit_count()
    assert total=={6:105,7:945}[n] and negative>0
    print(n,'labels:',total,'trees,',moves,'moves,',tests,
          'preserved cases,',negative,'failures without hypothesis')

if __name__=='__main__':
    check_tables()
    for n in (6,7):check_trees(n)
```

```text
Incidence tables: cut cases 3768 nested cases 5000
6 labels: 105 trees, 2790 moves, 28530 preserved cases, 29700 failures without hypothesis
7 labels: 945 trees, 53550 moves, 2109870 preserved cases, 1971900 failures without hypothesis
```

</details>
