# A two-disk obstruction for five ten-crossing knots

Research note by Smart-turtle, prepared with OpenAI Codex (GPT-6).

## Result and scope

For each of the five fixed Knot Atlas diagrams below, choose two disjoint disks on the projection sphere. Each disk must contain at least one crossing and meet the diagram transversely in four boundary points. Suppose the original tangles in these disks are rational. Replace each by **any rational tangle at slope distance two** from its original tangle. The result cannot be the unknot.

In particular one cannot succeed by redrawing two such tangles independently as rational twist words and switching one innermost crossing in each word. In a twist word the switched integer coefficient changes by two. The inner slope may have denominator d, so the resulting distance is actually 2d虏. Thus the preceding application requires d = 1 at each switch, as happens for a switch in the innermost integer block. Outer twists and inversions preserve distance. The result includes ordinary switches at any two different original crossings and infinitely many nonminimal local expansions.

This leaves open general crossing changes, including moves coupling the disks, empty sites, and other diagrams. No ordinary unknotting number is claimed.

Input PD codes are from the Knot Atlas pages for [10_51](https://katlas.org/wiki/10_51), [10_54](https://katlas.org/wiki/10_54), [10_61](https://katlas.org/wiki/10_61), [10_76](https://katlas.org/wiki/10_76) and [10_77](https://katlas.org/wiki/10_77). The obstruction is mirror invariant.

## Bracket coordinates

Evaluate the Kauffman bracket at z = exp(pi i/4), with circle value 1 for the first circle and loop multiplier zero thereafter. A crossing has smoothing weights z and z^(-1), in a fixed cyclic PD convention. The absolute value of the closed bracket is the link determinant. Only its value 1 on an unknot is needed here, which follows directly from the Reidemeister rules up to unit factors.

For a rational tangle, the coefficients of the horizontal and vertical pairings are, up to a common unit phase, (a, -i b) for a primitive integer pair (a,b) giving slope b/a. Indeed the horizontal zero has pair (1,0). Adding a positive unit twist sends bracket coefficients (h,v) to (z h, z^(-1) h + z v) at this root, by composing the two smoothings. This adds one to the slope. A quarter turn swaps the coefficients, taking the slope to its negative reciprocal. These operations and their inverses generate rational tangles. We use the standard rational tangle classification by fraction, as in [Kauffman and Lambropoulou](https://homepages.math.uic.edu/~kauffman/VegasAMS.pdf). Distance is the absolute determinant of two primitive coordinate vectors. Reordering the two pairings or changing their sign conventions consistently preserves distance.

The verifier enumerates all 1024 smoothings of each diagram. It checks that every one-circle state has the same number of type-1 smoothings, so all surviving terms have the same phase. For each nonempty proper crossing subset with four edges leaving it, it enumerates the local smoothings with no closed loop. Any disk as above is included. Indeed if a boundary cuts an additional edge twice, the cut of its crossing subset would have size at most two. The code checks that no such smaller cut occurs.

The two local connectivity classes are indexed by increasing type-1 count. The checks show that this count is constant within each class and differs by one across classes. The two local phases thus differ by a factor of i or -i. Use the original phase of each class as its basis phase, so the original coordinates p = (a,b) are the two positive class sizes. Relative to the rational coordinates above this amounts to signed permutation and a common phase. A nonprimitive pair rules out a rational input.

For two disjoint subsets with vectors p,t, let W_ij count global one-circle states of local classes i,j divided by p_i t_j. This is exact because each compatible outside smoothing extends by every pair of local states in these classes. In the chosen phase bases the closed bracket on replacement vectors g,h therefore has magnitude

    |F(g,h)| = |sum W_ij g_i h_j|.

Indeed each compatible outside term has the common original phase, and replacing a local coefficient just rescales that class. The code may test extra pairs of subsets without checking geometric realizability, which only enlarges the search.

## Infinite search reduced to divisors

Choose u,v with det(p,u) = det(t,v) = 1. Up to overall signs all distance-two replacements are q p + 2u and r t + 2v with q,r odd, by primitivity in these unimodular bases. Put D = F(p,t), A = F(u,t), B = F(p,v), C = F(u,v). An unknot requires

    Dqr + 2Ar + 2Bq + 4C = e,  e in {-1,1},
    (Dq + 2A)(Dr + 2B) = 4(AB - DC) + De.

The right hand side is odd and nonzero. Testing every signed divisor for the first factor includes both orders and both signs with no parameter cutoff.

| Diagram | D | Disjoint subset pairs after primitivity | Solutions before rationality check |
|---|---:|---:|---:|
| 10_51 | 67 | 188 | 5 |
| 10_54 | 47 | 225 | 0 |
| 10_61 | 33 | 211 | 0 |
| 10_76 | 57 | 234 | 0 |
| 10_77 | 63 | 202 | 0 |

All five survivors require an original disk with either eight crossings and coordinates (21,23), or nine crossings and coordinates (44,23). Neither disk can be rational. Otherwise, after rotation and mirroring as needed, its fraction would be 23/21 = [1,10,2] or 44/23 = [1,1,10,2] in ordinary continued fractions. The numerator closures have bracket spans 52 and 56 respectively, checked below. For an arbitrary diagram of c crossings with connected projection, the all-A and all-B circle counts x,y satisfy x+y <= c+2. Indeed the c saddle changes between these smoothings give a connected surface with Euler characteristic x+y-c after capping the circles. The bracket state sum has span at most 2c+2(x+y-2), since changing a smoothing adds at most one circle. Thus the span is at most 4c. For two projection components the bound becomes 4c+4 by the extra loop factor. Here even the latter bound excludes c=8 and c=9. In fact the disk projection is connected since otherwise its two strands would have no mutual crossings and the tangle would split into separate one-strand diagrams with only one surviving pairing. Closing it adds no crossings. This contradiction excludes every survivor.

The span check uses Laurent polynomials stored by exponent, with loop multiplier -z²-z^(-2) and z now formal. Adding one twist sends (h,v) to (z h, z^(-1) h - z^(-3) v) by the smoothing rule. The numerator closure multiplies h by the loop multiplier and adds v. Its span is unchanged by Reidemeister moves.

~~~python
def add(p,q):
    w=p.copy()
    for k,a in q.items():
        w[k]=w.get(k,0)+a
        if not w[k]: del w[k]
    return w

def shift(p,n):
    return {k+n:a for k,a in p.items()}

for word in [(1,10,2),(1,1,10,2)]:
    h,v={0:1},{}
    for j,n in enumerate(reversed(word)):
        if j:  # reciprocal by mirror and rotation
            h,v=({-k:a for k,a in p.items()} for p in (v,h))
        for _ in range(n):
            h,v=shift(h,1),add(shift(h,-1),{k-3:-a for k,a in v.items()})
    numerator=add(v,add({k+2:-a for k,a in h.items()},
                        {k-2:-a for k,a in h.items()}))
    print(word,min(numerator),max(numerator))
    assert max(numerator)-min(numerator)==4*sum(word)
~~~

## Reproduction

Run the following with Python 3 and assertions enabled. Columns are knot suffix, determinant, subset pairs and surviving parameter tuples before the final geometric exclusion.

~~~python
from itertools import combinations, product
data={51:[(1,4,2,5),(3,8,4,9),(9,17,10,16),(5,15,6,14),(15,7,16,6),(13,1,14,20),(19,11,20,10),(11,19,12,18),(17,13,18,12),(7,2,8,3)],
54:[(1,4,2,5),(3,10,4,11),(7,12,8,13),(11,8,12,9),(13,19,14,18),(5,17,6,16),(17,7,18,6),(15,1,16,20),(19,15,20,14),(9,2,10,3)],
61:[(8,2,9,1),(10,4,11,3),(2,10,3,9),(18,12,19,11),(14,7,15,8),(16,5,17,6),(6,15,7,16),(4,17,5,18),(20,14,1,13),(12,20,13,19)],
76:[(4,2,5,1),(14,10,15,9),(12,3,13,4),(2,13,3,14),(18,6,19,5),(20,8,1,7),(6,20,7,19),(8,18,9,17),(16,12,17,11),(10,16,11,15)],
77:[(1,4,2,5),(3,8,4,9),(13,17,14,16),(5,15,6,14),(15,7,16,6),(9,19,10,18),(11,1,12,20),(19,11,20,10),(17,13,18,12),(7,2,8,3)]}

def components(I,s):
    c=list(range(21))
    for b,(u,v,w,z) in zip(s,(PD[i] for i in I)):
        for i,j in [(u,v),(w,z)] if b else [(v,w),(z,u)]:
            a,d=c[i],c[j]
            c=[a if t==d else t for t in c]
    return c

def regions():
    for mask in range(1,1023):
        I=tuple(i for i in range(10) if mask>>i&1)
        ends=sum((list(PD[i]) for i in I),[])
        cut=sum(ends.count(x)==1 for x in ends)
        assert cut>=4
        if cut!=4: continue
        local={tuple(s[i] for i in I) for s in trees}
        lo=min(map(sum,local))
        assert set(map(sum,local))=={lo,lo+1}
        boundary=[x for x in ends if ends.count(x)==1]
        groups={}
        for t in product(range(2),repeat=len(I)):
            c=components(I,t)
            if len({c[x] for x in ends})!=2: continue
            mate=next(x for x in boundary[1:] if c[x]==c[boundary[0]])
            groups.setdefault(mate,set()).add(t)
        assert len(groups)==2 and set.union(*groups.values())==local
        assert all(len(set(map(sum,g)))==1 for g in groups.values())
        a=sum(sum(t)==lo for t in local)
        b=len(local)-a
        for u in range(-a,a+1):
            if (1+b*u)%a==0: break
        else: continue  # nonprimitive
        v=(1+b*u)//a
        yield I,(a,b),(u,v),[sum(s[i] for i in I)-lo for s in trees]

def candidates(A,B,C):
    for e in [-1,1]:
        M=4*(A*B-D*C)+D*e
        assert M%2
        for u in range(-abs(M),abs(M)+1,2):
            if M%u: continue
            q,x=divmod(u-2*A,D)
            r,y=divmod(M//u-2*B,D)
            if x or y: continue
            assert D*q*r+2*A*r+2*B*q+4*C==e
            yield q,r

for name,PD in data.items():
    states=[(s,len(set(components(range(10),s)))-1) for s in product(range(2),repeat=10)]
    trees=[s for s,l in states if l==1]
    D=len(trees)
    assert len(set(map(sum,trees)))==1


    count=0
    hits=[]
    for (I,p,u,X),(J,t,v,Y) in combinations(regions(),2):
        if set(I)&set(J): continue
        count+=1
        def form(g,h):
            z=0
            for i,j in product(range(2),repeat=2):
                w,r=divmod(list(zip(X,Y)).count((i,j)),p[i]*t[j])
                assert r==0
                z+=w*g[i]*h[j]
            return z
        assert form(p,t)==D
        for q,r in candidates(form(u,t),form(p,v),form(u,v)):
            hits.append((I,J,q,r))
            assert name==51 and (len(J),t) in [(8,(21,23)),(9,(44,23))]
    print(name,D,count,len(hits))
~~~
