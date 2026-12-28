# Stable CTLN supports near the standard weights

This supplementary note extends the counting construction of [bigdog69-lab, PR 268](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/268) for the [CTLN problem](https://lefttosolve.com/biology/p/ctln-target-free-clique-smallest-counterexample). Standard-weight existence already follows from [jaykobdetar, PR 54](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/54). The minimum order is unchanged by this work. The last section gives a separate repeating block. All checks below use integer or rational arithmetic and require mathematical review.

## Result

For every $n\ge 28$, let $m=\lceil n/3\rceil$ and $b=3m-n$. There is an explicit graph on $n$ neurons with exactly

$$
2^b3^{m-b}+3^{m-5}
$$

strictly stable supports for every positive common drive and throughout the box

$$
\varepsilon=(1+p)/4,\quad \delta=(1+q)/2,\quad |p|,|q|\le r_-=0.00854421683739.
$$

The first term is the maximum possible number of target-free cliques on $n$ vertices ([Curto, Geneson and Morrison, Theorem 1.10](https://arxiv.org/pdf/1909.02947)). In these graphs that many supports are noncliques. The second term counts the clique supports. This is a lower bound on the maximum total over all graphs.

The second term triples relative to the formula in PR 268 at sizes 28–30 and 34–45. The counts agree at 31–33 and from 46 onward. The common relative radius certified in PR 268 at these sizes was 0.0032. The guarantee here is sharp for this family within $10^{-14}$ in radius. At $r_+=0.00854421683740$, the corner $p=-r_+,q=r_+$ loses the full-position option for $m=13$.

| Neurons | PR 268 | This construction |
|---:|---:|---:|
| 28 | 26,325 | 26,487 |
| 30 | 59,130 | 59,292 |
| 36 | 532,170 | 533,628 |
| 39 | 1,596,510 | 1,600,884 |
| 45 | 14,368,590 | 14,407,956 |

## Position graphs

Use the problem's convention for $W$. Set $N_{ij}=1$ for a missing arc from $j$ to $i$, zero otherwise, with zero diagonal. Row masks use bit $j$ and indices start at zero. Appended rows read only the core, so appended columns of $N$ are zero. The core templates and group replacement build on PR 268 and [woud420, PR 253](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/253).

* For $m=10,11,12$ start with B = (66,24,10,64,132,66,144,10,41) and append (64), (64,128) or (64,64,132), respectively. The core clique is {0,3,4,5}.
* For $m\ge13$ start with M = (6,32,80,33,3,68,3,21), append (0,128,128,128,160), and then the first $m-13$ terms of the periodic sequence (0,129,80,33). The core clique is {1,2,3}.

Write $t=1+\delta/\varepsilon$, $s=1/\varepsilon-1$ and $J$ for the all-ones matrix. Both boxes lie in the legal region, with $2.96\le t\le3.04$. On the active set stability requires positive real parts for the eigenvalues of $(I-W)/\varepsilon=I+tN+sJ$, as well as strict inactive inequalities.

At equilibrium, $\lambda=\theta/\varepsilon-s\sum_i x_i$ is positive because an active coordinate gives $\lambda=x_i+t(Nx)_i$. There is at least one active coordinate since $\theta>0$. Normalizing by $y=x/\lambda$ gives

$$
y_i=\max(0,1-t(Ny)_i),\qquad
\lambda=(\theta/\varepsilon)/(1+s\sum_i y_i).
$$

The core cannot be empty. Given its response, every appended row has a unique response. For each of the 511 or 255 nonempty core masks $S$, solve $D y_S=\mathbf1$ for $D=I+tN_{SS}$. The function `classify` checks the determinant, active Cramer numerators and inactive margins $tN_{iS}y_S-1$. For a polynomial $f$ of degree at most $d$, a strict common coefficient sign of

$$
(25+25u)^d f((74+76u)/(25+25u))
$$

suffices on the whole interval including endpoints. All determinants have certified sign. A strictly failed inequality suffices for exclusion, even when another test is inconclusive.

Masks 253 on B and 254 on M have negative determinant. Adding active appended rows preserves that determinant by triangularity. On any feasible choice, adding $sJ$ multiplies it by the positive number $1+s\sum_i y_i$, which leaves stability impossible. Only the full core and the displayed clique remain. Both activate every appended row. The extended clique is target-free since each outsider misses a selected input, and the active matrix is $I+sJ$.

## Full-position stability

Let $a=1/t$, $h=s/t$, $X=z+a$. We need $\det(XI+N+hJ)$ to have all roots in the open left half-plane of $z$. For the core $N_0$ define $P=\det(XI+N_0)$, $V=\operatorname{adj}(XI+N_0)\mathbf1$ and $Q=\mathbf1^TV$. With $L$ appended rows $r_i$, the determinant is

$$
X^{L-1}\left[XP+h\left(XQ+\sum_i(P-r_iV)\right)\right].
$$

Indeed the inverse applied to ones before adding $hJ$ gives $V/P$ on the core and $(1-r_iV/P)/X$ on each other coordinate. Use the determinant lemma and then polynomial continuation. The discarded roots $-a$ are stable.

For $m=13+4l+j$ with $0\le j<4$, retain the first $j$ cycle terms with the seed and split off $l$ complete cycles. The bracket is $A(X)+hB(X)+vC(X)$ where $C$ sums the four contributions in one cycle and $v=lh$. For sizes 10–12 take $v=C=0$. This gives seven monic polynomials of degree $d=9$ or $10$, considering $v$ as an independent nonnegative parameter when present.

Write $c_i$ for the coefficient of $z^{d-i}$, zero outside the range. Check the Hurwitz minors $\Delta_k=\det(c_{2j-i})_{1\le i,j\le k}$ through $d-1$. The constant is positive at the actual parameters by the full core determinant, triangular extension and positive rank-one multiplier above, so $\Delta_d=c_d\Delta_{d-1}>0$ there. Each minor has degree at most $k$ in each of $h,v$ and at most $k(k+1)/2$ in $a$ by the sum of indices in each determinant product. The code recovers these integer polynomials by finite differences on grids starting at zero.

Put $r=r_-$ and $a_0=(1-r)/(3+r)$. Then $0\le a-a_0\le8r/(9-r^2)<1/100$. We have $h=(1-a)/\delta-a=(1/\varepsilon-1)a$. Bounding the first expression with the largest delta and the second with the smallest epsilon gives lines through $(a_0,1)$ with slopes greater than $-3$ and less than $4$, respectively. Thus one can write

$$
a=a_0+u+w,\quad h=1-3u+4w,\quad u,w\ge0,\quad u+w\le1/100.
$$

For each coefficient of a power of $v$, the checker expands in $u,w$ and clears a positive denominator. Keep the constant and bound each negative term of degree $e$ below by its coefficient times $100^{-e}$, discarding other terms. In the $v^0$ coefficient of $\Delta_8$ for the 13-position seed, instead keep both positive linear terms and use $(u+w)100^{1-e}$ for the negative terms. The resulting lower bounds are strictly positive. At the failing corner of the larger box $a=(1-r_+)/(3+r_+)$ and $h=1$. The same eighth minor is strictly negative at $v=0$. All other support exclusions still apply.

## Counting

Replace each position by a group of three neurons, except for the first $b$ positions outside the extended clique, which get two. Put no arcs inside each group and copy each arc between groups to all corresponding pairs. Two active neurons in a group yield a difference eigenvector of the active Jacobian with eigenvalue $\delta>0$. With a single representative $i$, an unused copy has input $-\delta x_i<0$. Thus every stable position support lifts by independently choosing one representative from each active group, with no other stable possibilities. This gives $2^b3^{m-b}$ choices on the full set and $3^{m-5}$ on the extended clique.

## A separate 63-neuron repeating block

The `REGULAR` masks below modify the graph M21 in [woud420, PR 343](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/343). All rows have six missing inputs and {8,12,14} is a target-free clique. The checker tests all Hurwitz minors of $\det(zI+100I+313N)$, hence $I+tN$ has eigenvalues of positive real part for $0<t\le3.13$ by affine rescaling.

Following [bigdog69-lab, PR 377](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/377), join $k$ copies with all arcs both ways across copies. Choose the full set or the clique in each. In a selected block of size $m_i$ and missing row count $d_i=6$ or $0$, normalized activity is $1/(1+td_i)$. Each omitted position misses a unit input. For $\Re z\ge0$ the block determinants before adding $sJ$ are nonzero, and the rank-one multiplier

$$
1+s\sum_i m_i/(z+1+td_i)
$$

has positive real part. Tripling gives at least $(3^{21}+3^3)^k$ stable supports on $63k$ neurons for legal $t\le3.13$. This uses a smaller block than the 66-neuron example in PR 377 and has a lower asymptotic rate per neuron.

## Reproduction

Save the following single block as `verify.py` and run `python3 -I -S verify.py` with Python 3.10 or newer and assertions enabled. No inputs or external packages are needed. The first part checks the polynomial inequalities above. The second part uses the original weights and a separate Routh calculation for selected sizes and the two corners. The table uses the group count proved above. The checks should terminate normally with the last two stability flags True and False, in that order.

```python
"""Exact checks for stable patterns at and near standard CTLN weights.
Python 3.10+ with assertions enabled. See the accompanying note for the proof.
"""
from math import comb, factorial

B = (66, 24, 10, 64, 132, 66, 144, 10, 41)
M = (6, 32, 80, 33, 3, 68, 3, 21)
SMALL = [(64,), (64,128), (64,64,132)]
SEED = (0,128,128,128,160)
CYCLE = (0,129,80,33)
REGULAR = (671758,296212,1266176,143508,280676,149772,17573,9509,8789,
           529553,527137,1049355,525395,70754,35466,12897,21585,1100416,
           1127488,43274,53346)

def positions(m):
    if m<10:
        raise ValueError("Need at least ten positions")
    if m<=12:
        return B + SMALL[m-10]
    k,r=divmod(m-13,4)
    return M + SEED + CYCLE*k + CYCLE[:r]

def adj(N):
    return [[j for j in range(len(N)) if row>>j&1] for row in N]

def principal(N,I):
    return tuple(sum(((N[i]>>j)&1)<<k for k,j in enumerate(I)) for i in I)

def characteristic(N):
    # Faddeev-LeVerrier for -N. v[j] gives coefficient j in adj(I+tN) 1.
    n=len(N)
    edges=adj(N)
    X=[[int(i==j) for j in range(n)] for i in range(n)]
    p=[1]
    v=[]
    for k in range(1,n+1):
        v.append(list(map(sum,X)))
        Y=[[-sum(X[j][l] for j in row) for l in range(n)] for row in edges]
        q,r=divmod(-sum(Y[i][i] for i in range(n)),k)
        assert not r
        p.append(q)
        for i in range(n): Y[i][i]+=q
        X=Y
    assert not any(any(row) for row in X)
    return p,list(map(list,zip(*v)))

def det(A):
    n=len(A)
    a=[r[:] for r in A]
    old=sgn=1
    for k in range(n-1):
        if not a[k][k]:
            t=next((i for i in range(k+1,n) if a[i][k]),None)
            if t is None:return 0
            a[k],a[t]=a[t],a[k]
            sgn=-sgn
        p=a[k][k]
        for i in range(k+1,n):
            for j in range(k+1,n):
                a[i][j],r=divmod(a[i][j]*p-a[i][k]*a[k][j],old)
                assert not r
        old=p
    return sgn*a[-1][-1]

def sign(p):
    """Sign on [74/25,76/25], ascending coefficients.
    Compute coefficients of (25+25u)^d p((74+76u)/(25+25u)).
    """
    d=len(p)-1
    a=[0]*(d+1)
    for i,x in enumerate(p):
        for j in range(i+1):
            v=x*25**(d-i)*comb(i,j)*74**(i-j)*76**j
            for k in range(d-i+1):
                a[j+k]+=v*comb(d-i,k)
    if min(a)>0:
        return 1
    if max(a)<0:
        return -1
    return 0

def validate(N):
    assert all(0<=r<1<<len(N) and not (r>>i&1) for i,r in enumerate(N))

def clique(N,c):
    for i,row in enumerate(N):
        assert bool(c>>i&1) != bool(row&c)

def classify(N,C,U,tails):
    validate(N)
    clique(N,C)
    assert len(N)-C.bit_count()==5
    good=[]
    for mask in range(1,1<<len(N)):
        I=[i for i in range(len(N)) if mask>>i&1]
        p,V=characteristic(principal(N,I))
        orientation=sign(p)
        assert orientation, ('singular?',mask,p)
        def margin(row):
            return [-p[0]]+[sum(V[j][k] for j,i in enumerate(I) if row>>i&1)-p[k+1]
                            for k in range(len(I))]
        signs=[orientation*sign(v) for v in V]
        signs.extend(orientation*sign(margin(r)) for i,r in enumerate(N) if i not in I)
        if -1 in signs:
            continue
        if mask==U:
            assert orientation==-1
            continue
        assert all(x==1 for x in signs),(mask,signs)
        good.append(mask)
        for r in set(tails):
            assert 0<=r<1<<len(N) and not r&C
            assert orientation*sign(margin(r))==-1
    assert good==[C,(1<<len(N))-1]
    print('Core size',len(N),'masks surviving sign and determinant tests',good)

def minor(p,k):
    return det([[p[2*j+1-i] if 0<=2*j+1-i<len(p) else 0
                 for j in range(k)] for i in range(k)])

def interpolate(values):
    # Return factorial(d) times ascending coefficients from samples at 0,...,d.
    d=len(values)-1
    ans=[0]*(d+1)
    term=[1]
    for i in range(d+1):
        for j,t in enumerate(term):
            ans[j]+=t*values[0]*(factorial(d)//factorial(i))
        values=[b-a for a,b in zip(values,values[1:])]
        term=[a-i*b for a,b in zip([0]+term,term+[0])]
    return ans

def reduction(N,tails):
    """Keep one tail factor X and collect the terms independent of and linear in h."""
    p,V=characteristic(N)
    a=p+[0]
    b=[0]+list(map(sum,zip(*V)))+[0]
    d=b.copy()
    for r in tails:
        u,v=characteristic(N+(r,))
        assert u==a
        b=[x+y-z for x,y,z in zip(b,[0]+list(map(sum,zip(*v))),d)]
    return a,b
def moved(p,x):
    n=len(p)-1
    return [sum(p[i]*comb(n-i,j-i)*x**(j-i) for i in range(j+1)) for j in range(n+1)]
def raw(A,B,C,k):
    """Interpolate Hurwitz minor k in (a,h,v) on integer grids."""
    m=k*(k+1)//2
    r=k if any(C) else 0
    out={}
    for a in range(m+1):
        p,q,c=[moved(v,a) for v in (A,B,C)]
        rows=[]
        for h in range(k+1):
            vals=[minor([x+h*y+v*z for x,y,z in zip(p,q,c)],k)for v in range(r+1)]
            rows.append(interpolate(vals))
        for j,v in enumerate(zip(*rows)):
            for i,w in enumerate(interpolate(list(v))):
                if w:out.setdefault((i,j),[0]*(m+1))[a]=w
    result={}
    for (h,v),t in out.items():
        for i,x in enumerate(interpolate(t)):
            if x:
                quotient,remainder=divmod(x,factorial(k)*factorial(r)*factorial(m))
                assert not remainder
                result[i,h,v]=quotient
    return result
def transform(F,s,t):
    """Substitute a=s/t+u+w, h=1-3u+4w and clear a common denominator."""
    R={}
    m=max(i for i,j,k in F)
    for (i,j,k),x in F.items():
        for p in range(i+1):
            w=x*comb(i,p)*s**(i-p)*t**(m-i+p)
            for q in range(j+1):
                R[p,q,k]=R.get((p,q,k),0)+w*comb(j,q)
    D={}
    for (p,q,k),x in R.items():
        for l in range(p+1):
            for r in range(q+1):
                X=l+r,p+q-l-r,k
                D[X]=D.get(X,0)+x*comb(p,l)*comb(q,r)*(-3)**r*4**(q-r)
    return D

DENO = 10**14
LOW = 854421683739

def certify(core,tails,cycle):
    A,B=reduction(core,tails)
    _,G=reduction(core,tails+cycle)
    C=[y-x for x,y in zip(B,G)]
    s,t=DENO-LOW,3*DENO+LOW
    # Each power of the cycle variable has a coefficient on the u,w triangle.
    for k in range(1,len(A)-1):
        F=raw(A,B,C,k)
        D=transform(F,s,t)
        lim=k*(k+1)//2
        for z in range(k+1 if cycle else 1):
            assert all(i+j<=lim for i,j,l in D)
            neg=sum(x*100**(lim-i-j) for (i,j,l),x in D.items() if l==z and x<0)
            const=D[0,0,z]
            if len(core+tails)==13 and k==8 and z==0:
                # Near the boundary, bound negative terms by a multiple of u+v.
                assert const>0
                assert min(D[1,0,0],D[0,1,0])*100**(lim-1)+neg>0
                hi=transform(F,s-1,t+1)
                assert hi[0,0,0]<0
                print("13 positions: eighth determinant changes sign across bracket")
            else:
                assert const*100**lim+neg>0
    print("Hurwitz passed for",len(core+tails),"positions", "+ 4k" if cycle else "")

def repeat():
    validate(REGULAR)
    assert all(row.bit_count()==6 for row in REGULAR)
    clique(REGULAR,(1<<8)|(1<<12)|(1<<14))
    p,_=characteristic(REGULAR)
    # Integer check even at t=313/100.
    n=len(REGULAR)
    coeff=[sum(x*313**i*comb(n-i,j-i)*100**(j-i)
               for i,x in enumerate(p[:j+1])) for j in range(n+1)]
    for k in range(1,n+1):
        assert minor(coeff,k)>0
    print('Regular 21-position block passed at t=313/100')

if __name__=='__main__':
    if not __debug__:
        raise SystemExit("Assertions must be enabled.")
    classify(B,57,253,sum(SMALL,()))
    classify(M,14,254,SEED+CYCLE)
    for t in SMALL:
        certify(B,t,())
    for i in range(4):
        certify(M,SEED+CYCLE[:i],CYCLE)
    repeat()

# Direct checks in the original weights
from math import gcd, prod
from fractions import Fraction as Q

def determinant(matrix):
    a = [row[:] for row in matrix]
    n = len(a)
    previous = 1
    parity = 1
    for i in range(n-1):
        if not a[i][i]:
            j = next((j for j in range(i+1, n) if a[j][i]), None)
            if j is None:
                return 0
            a[i], a[j] = a[j], a[i]
            parity = -parity
        for j in range(i+1, n):
            for k in range(i+1, n):
                v = a[j][k]*a[i][i] - a[j][i]*a[i][k]
                a[j][k], rem = divmod(v, previous)
                assert rem == 0
        previous = a[i][i]
    return parity*a[-1][-1]


def routh(a):
    # Interpolate det(zI + a) by Newton divided differences at 0,...,n.
    n = len(a)
    values = [determinant([[x + (i == j)*z for j, x in enumerate(row)]
                           for i, row in enumerate(a)]) for z in range(n+1)]
    coeff = [0]*(n+1)
    basis = [1]
    for i in range(n+1):
        for j, v in enumerate(basis):
            coeff[j] += values[0]*v
        basis = [x-i*y for x, y in zip([0]+basis, basis+[0])]
        differences = [y-x for x, y in zip(values, values[1:])]
        assert all(v % (i+1) == 0 for v in differences)
        values = [v//(i+1) for v in differences]
    assert coeff[-1] == 1
    p = coeff[::-1]
    a, b = p[::2], p[1::2]
    while b:
        if b[0] <= 0:
            return False
        c = [a[i]*b[0] - a[0]*(b[i] if i < len(b) else 0) for i in range(1,len(a))]
        common = gcd(*c) or 1
        a, b = b, [x//common for x in c]
    return True


def check(rows, active, offset=0):
    # epsilon=(1-offset)/4, delta=(1+offset)/2. Drive is one.
    r = Q(offset, 10**14)
    eps, delta = (1-r)/4, (1+r)/2
    assert 0 < eps < delta/(1+delta)
    scale = 4*10**14
    W = [[0 if i == j else scale*(-1-delta if row >> j & 1 else -1+eps)
          for j in range(len(rows))] for i, row in enumerate(rows)]
    assert all(x == int(x) for row in W for x in row)
    a = [[scale*(i == j)-int(W[i][j]) for j in active] for i in active]
    d = determinant(a)
    x = [Q(determinant([[scale if j == l else v for j,v in enumerate(row)]
                         for row in a]), d) for l in range(len(a))]
    assert min(x) > 0
    for i in range(len(rows)):
        drive = scale+sum(W[i][j]*v for j,v in zip(active,x))
        if i in active:
            assert drive == scale*x[active.index(i)]
        else:
            assert drive < 0
    return routh(a)


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Run with assertions enabled')
    for m in (10,11,12,13,14,15,16,17,20,21,24):
        rows = positions(m)
        assert len(rows) == m
        clique = [0,3,4,5]+list(range(9,m)) if m <= 12 else [1,2,3]+list(range(8,m))
        assert check(rows, list(range(m))) and check(rows, clique)
        if m <= 15:
            for n in range(3*m-2, 3*m+1):
                groups = [3]*m
                for i in [j for j in range(m) if j not in clique][:3*m-n]:
                    groups[i] = 2
                assert sum(groups) == n
                total = prod(groups)+prod(groups[j] for j in clique)
                older = prod(groups)+3**(m-(5 if m == 11 else 6))
                print(n, 'neurons:', total, 'difference vs PR 268:', total-older)
    reg = REGULAR
    assert check(reg, list(range(21))) and check(reg, [8,12,14])
    print('Both options pass on the 21-position repeating block')
    for value, expected in [(854421683739, True), (854421683740, False)]:
        outcome = check(positions(13), list(range(13)), value)
        assert outcome == expected
        print('13 positions, relative perturbation', Q(value,10**14), 'stable:', outcome)
```
