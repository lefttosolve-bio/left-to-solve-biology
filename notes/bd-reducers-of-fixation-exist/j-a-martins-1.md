# The complete fitness sign diagram for two equal-cross pairs

**Supplementary mathematical note.** This treats two arbitrary nonnegative chord weights, including the one-chord diamond. It classifies the gap throughout the fitness axis, rather than only testing whether a graph is a strict reducer. The proof uses a finite Markov chain and an exact polynomial identity. It makes no claim to priority, acceptance or biological prediction.

## Statement

Take four sites in two pairs. All four edges between pairs have weight one. The two edges within pairs have weights \(w,v\ge0\), either of which may vanish. Under birth–death updating with mutant fitness \(r>0\), resident fitness one, and uniform initial placement of one mutant, let

\[
G(r)=\frac{r^3}{(1+r)(1+r^2)}-\Phi(r),
\]

where \(\Phi\) is the fixation probability on this graph. Set
\[
p=1/(w+2),\quad q=1/(v+2),\quad z=p+q,\quad u=(p-q)^2.
\]
Thus \(0<p,q\le 1/2\), \(0<z\le1\), \(0\le u<1/4\), \(u<z^2\), \(u\le(1-z)^2\). These last three bounds and the range of \(z\) are also sufficient, by \(p,q=(z\pm\sqrt u)/2\).

If \(u=0\), the gap vanishes identically; this includes both chords absent. Otherwise define
\[
J=1+z-2u,\quad L=\frac{2+3z-z^2-u}{J},\qquad
A=(1-4u)(6u-8z^2+3z+2),\quad h=-2J(9u+7z^2-4),\quad
D=\frac{hL-A}{7}.
\]
The following rules give the complete sign diagram.

1. \(G(1)=0\). If \(A=h=0\), then \(G\equiv0\). For unequal weights this occurs precisely at \(z=14/19,\ u=8/361\), equivalently \(\{p,q\}=\{(7+\sqrt2)/19,(7-\sqrt2)/19\}\).
2. If \(AD<0\), there is a unique \(r_*>0\) solving
   \[
   A(r_*-1)(7r_*^2+1)+h[7r_*^2+(7-L)r_*+L]=0.
   \]
   Then \(\operatorname{sgn}G(r)=\operatorname{sgn}[A(r-1)(r-r_*)]\). The root is below, at or above one according as \(Ah\) is positive, zero or negative. It is simple in the bracketed cubic; if it coincides with neutrality, the gap has a double zero.
3. Otherwise, excluding the identity case, the sign is \(\operatorname{sgn}[A(r-1)]\) if \(A\ne0\), and \(\operatorname{sgn}[h(r-1)]\) if \(A=0\). \(D=0\) alone is a boundary at zero fitness, not another positive crossing.

In particular, away from equality there is **at most one non-neutral positive crossing**. On \(h=0\) (the conic \(4p^2-pq+4q^2=1\)),
\[
A=(1-4u)(2z+1)(14-19z)/3.
\]
This gives strict reduction for \(z<14/19\), strict increase for \(z>14/19\), and exact equality at \(z=14/19\), always excluding the equal-weight case. On this conic, \(u=(4-7z^2)/9\) and for \(u>0\) the admissible range is \(5/8\le z<2/\sqrt7\): the lower endpoint is the one-chord weight-six graph, and the upper endpoint would have equal chords.

## Exact identity

The two mutant counts \((i,j)\in\{0,1,2\}^2\) give seven nonabsorbing states after deleting \((0,0)\) and \((2,2)\). The within-pair swaps preserve all transition probabilities. Cancel the common total fitness in each first-step equation. The four type-change rates, ordered by gain and loss in the first and then second pair, are

\[
r(2-i)[i(1-2p)+jq],\quad i[(2-i)(1-2p)+(2-j)q],
\]
\[
r(2-j)[j(1-2q)+ip],\quad j[(2-j)(1-2q)+(2-i)p].
\]

Build \(M\) with the exit-rate sum on its diagonal and negatives of transition rates to other transient states off-diagonal. Let \(b\) list the rates to full fixation. Write \(e\) for the column indicator of the two states with \(i+j=1\), \(U=\det M\) and
\[
V=\det\begin{pmatrix}M&b\\-e^\top&0\end{pmatrix}.
\]
The graph is connected even if both chords are absent. At every physical parameter point a sequence of positive-rate steps reaches absorption from every nonabsorbing state. The embedded finite jump chain is transient: there are a common finite step bound and positive lower probability for absorption within that bound. Its transient matrix \(R\) satisfies \(\rho(R)<1\). After factoring out the positive total exit rate from each row, \(M\) has factor \(I-R\); \(\det(I-tR)\) stays nonzero for \(0\le t\le1\) and starts at one, so **\(U>0\)**. By the Schur complement and equal mass of the singleton states, \(\Phi=V/(2U)\).

Put \(d(r)=7r^2+(7-L)r+L\) and \(7P=A(r-1)(7r^2+1)+hd(r)\). The polynomial identity is
\[
2r^3U-(1+r)(1+r^2)V=16r^3u(r-1)(r+1)P.
\]
Dividing by \(2U(1+r)(1+r^2)>0\) proves the claimed sign reduction. The right-hand side is polynomial: \(hL=-2(9u+7z^2-4)(2+3z-z^2-u)\). The identity was obtained by symbolic elimination and independently tested by exact integer determinant interpolation in the companion verifier.

Each of the seven rate rows is at most linear in each of \(p,q,r\) separately. The border row is constant. Thus the left side has degree at most \((7,7,10)\) in \((p,q,r)\), and the right side at most \((6,6,8)\). The verifier scales the seven rate rows by 20 and checks the identity at \(p,q\in\{1/20,\dots,8/20\}\), \(r\in\{1,\dots,11\}\), 704 exact points. Successive univariate interpolation proves the identity everywhere, including the omitted physical boundaries. The checker uses only Python's standard library. Save the standalone Python block below and run it without optimization. An independently implemented 14-state labelled chain also checks the sign at 1,000 exact parameter points, including zero and equal chords; those additional points test the stochastic interpretation, not the polynomial degree argument.

## The monotonicity step

We have \(J>0\). Also
\[
J(L-2)=z(1-z)+3u\ge0,\qquad J(3-L)=1+z^2-5u\ge0.
\]
For the latter bound, use \(u\le z^2\) if \(z\le1/2\) and \(u\le(1-z)^2\) otherwise. The residuals are \(1-4z^2\) and \((2z-1)(4-2z)\). Thus \(2\le L\le3\), and \(d(r)>0\).

Set \(T(r)=(r-1)(7r^2+1)/d(r)\). Direct differentiation gives
\[
\frac{d(r)^2T'(r)}7
=7r^4+8r^3+(2r-1)^2+2(3-L)r(r-1)^2>0.
\]
Consequently \(7P/d=A T+h\) is strictly monotone when \(A\ne0\), constant otherwise. At \(r\downarrow0\) its limit is \(7D/L\); at \(r=1\) it equals \(h\); at infinity \(T(r)\sim r\). This proves the classification, including equality cases. On the conic the displayed factorization of \(A\) follows by substitution. For the range on that conic, \(u<z^2\) forces \(z>1/2\) and \(u\le(1-z)^2\) then forces \(z\ge5/8\).

## One chord and prior scope

For \(v=0\), \(q=1/2,\ p=1/(w+2)\). Direct substitution gives \(P=4P_{\rm one}/(w+2)^4\), where
\[
P_{\rm one}=(w+1)(3w^2+w-12)r^3-(2w^3+3w^2+23w+36)r^2
+(w^3+2w^2-25w-36)r-w^2-9w-12.
\]
The constant coefficient is negative. The leading coefficient changes sign at \(a=(\sqrt{145}-1)/6\), so a positive root exists exactly when \(w>a\); it equals one only at \(w=6\). The extra crossing decreases strictly with \(w\): for fixed \(r>0\), the cubic \(P_{\rm one}\) in \(w\) has positive leading coefficient \(r(3r^2-2r+1)\), negative linear and constant coefficients, hence just one positive root. As \(w\downarrow a\), this root tends to infinity, and as \(w\to\infty\), it tends to zero. Moreover, \(w r_*\to1\), since \(P_{\rm one}(w,c/w)/w^2\to c-1\) for every fixed \(c>0\). The case \(w=0\) is separately covered by \(u=0\). Exchanging pairs covers \(w=0,v>0\).

[The challenge](https://lefttosolve.com/biology/p/bd-reducers-of-fixation-exist) concerns existence. [PR #17](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/17) supplies a witness. [PR #164](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/164) already classifies strict reducers for exactly these equal cross edges, by a seven-state determinant and the necessary conic. [PR #284](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/284) allows split cross weights and classifies signs on its tangent locus; outside it, its stated result gives a change of sign at neutrality. Its symbols specialize to \(x=2p,\ y=2q,\ t=1/2,\ g=(9u+7z^2-4)/4\). The refinement here is the **complete off-conic sign rule and positive-crossing count** in the equal-cross family. Neither the existence result nor the tangent-locus classification should be submitted as new. This note does not assume the same crossing bound for split cross weights.

## Standalone exact checker

```python
from fractions import Fraction as F

def det(M):
    M=[a[:] for a in M]
    n=len(M)
    prev=1
    for j in range(n-1):
        a=M[j][j]
        assert a>0
        for i in range(j+1,n):
            for k in range(j+1,n):
                M[i][k], rem=divmod(a*M[i][k]-M[i][j]*M[j][k],prev)
                assert rem==0
        prev=a
    return M[-1][-1]

def check(x,y,r):
    K=20
    S=[(i,j) for i in range(3) for j in range(3) if 0<i+j<4]
    T=[[0]*8 for _ in S]
    for k,(i,j) in enumerate(S):
        rates=[((i+1,j),r*(2-i)*(i*(K-2*x)+j*y)),
               ((i-1,j),i*((2-i)*(K-2*x)+(2-j)*y)),
               ((i,j+1),r*(2-j)*(j*(K-2*y)+i*x)),
               ((i,j-1),j*((2-j)*(K-2*y)+(2-i)*x))]
        for s,a in rates:
            T[k][k]+=a
            if s in S: T[k][S.index(s)]-=a
            if s==(2,2): T[k][-1]+=a
    U=det([row[:7] for row in T])
    V=det(T+[[-int(i+j==1) for i,j in S]+[0]])
    assert U>0 and V>0
    z,u=F(x+y,K),F((x-y)**2,K*K)
    A=(1-4*u)*(6*u-8*z*z+3*z+2)
    J=1+z-2*u
    B=-u-z*z+3*z+2
    P7=A*(r-1)*(7*r*r+1)-2*(9*u+7*z*z-4)*(7*J*r*(r+1)+B*(1-r))
    assert 7*(2*r**3*U-(r+1)*(r*r+1)*V) == K**7*16*r**3*u*(r*r-1)*P7

for x in range(1,9):
    for y in range(1,9):
        for r in range(1,12):
            check(x,y,r)
print("704 exact determinant identities, degree bound (7,7,10).")

# Independent full-state sign tests.
def fixation(K, x, y, r):
    # This is the row-normalized edge matrix scaled by K, labelled vertices.
    W = [[0,K-2*x,x,x],[K-2*x,0,x,x],
         [y,y,0,K-2*y],[y,y,K-2*y,0]]
    mat = [[0]*15 for _ in range(14)]
    for S in range(1,15):
        for u, row in enumerate(W):
            for v, weight in enumerate(row):
                old, new = (S>>v)&1, (S>>u)&1
                if old == new or weight == 0: continue
                q = weight*(r.numerator if new else r.denominator)
                T = (S | (1<<v)) if new else (S & ~(1<<v))
                mat[S-1][S-1] += q
                if T == 15: mat[S-1][-1] += q
                elif T: mat[S-1][T-1] -= q
    a = det([row[:-1] for row in mat])
    b = det(mat+[[-int(S.bit_count()==1) for S in range(1,15)]+[0]])
    return F(b,4*a)

def formula_sign(K,x,y,r):
    p,q = F(x,K),F(y,K)
    z,u = p+q,(p-q)**2
    J = 1+z-2*u
    L = (2+3*z-z*z-u)/J
    A = (1-4*u)*(6*u-8*z*z+3*z+2)
    h = -2*J*(9*u+7*z*z-4)
    d = 7*r*r+(7-L)*r+L
    return sign(u*(r-1)*(A*(r-1)*(7*r*r+1)+h*d))

def sign(x):
    return int(x>0)-int(x<0)

checked = 0
for x in range(1,11):
    for y in range(1,11):
        for r in map(F,['1/32','1/4','1/2','9/10','1','11/10','3/2','2','4','32']):
            checked += 1
            g = F(r**3,(1+r)*(1+r*r))-fixation(20,x,y,r)
            assert sign(g)==formula_sign(20,x,y,r), (x,y,r)
print(checked, "labelled-chain exact sign checks, including zero and equal chords.")
```

---

## Three non-neutral crossings on four sites: a sharp bound for split cross weights

**Supplementary result.** A statement about a finite Markov chain under uniform initialization. The calculation is exact. It is not a claim of publication priority, challenge acceptance, or prediction about living systems.

### The result in one example

On sites \(A_0,A_1,B_0,B_1\) take this symmetric matrix of undirected edge weights:

\[
W=\begin{pmatrix}
0&1&2&12\\1&0&12&2\\2&12&0&20\\12&2&20&0
\end{pmatrix}.
\]

Under birth–death updating a parent is chosen in proportion to its fitness and replaces one neighbour selected in proportion to the edge weights. Starting with one uniformly placed mutant of fitness \(r>0\) against residents of fitness one, write
\[
G(r)=\frac{r^3}{(1+r)(1+r^2)}-\Phi_W(r)
\]
for the well-mixed fixation probability minus that on the graph. The sign of this gap is exactly the sign of
\[
(r-1)\left(9737169042r^3-7978500416r^2+1862674039r-104005413\right).
\]
The following signs were checked both on the polynomial and by an independent solve of all 14 transient configurations with exact rational one-step probabilities, including holding events.

| \(r\) | \(1/20\) | \(1/10\) | \(1/3\) | \(1/2\) | \(1\) | \(2\) |
| --- | --- | --- | --- | --- | --- | --- |
| \(G(r)\) | + | − | + | − | 0 | + |

The cubic therefore has exactly three distinct positive roots, one in each of \((1/20,1/10),(1/10,1/3),(1/3,1/2)\). All are simple. There is also the neutral crossing. This behaviour cannot occur with equal cross weights, even if both within-pair weights are allowed to vary.

**Sharp theorem.** For every connected loopless symmetric four-site graph invariant under simultaneously swapping the two A sites and the two B sites, either \(G\equiv0\) or:
- At most three distinct positive zeros other than neutrality are possible.
- Any such zeros lie on the same side of one. There is at most one above one. Thus two or more non-neutral zeros must all fall below one.
- The example above attains three, and all three are sign changes. The example is not isolated: the four strict signs at the positive test points below one persist on an open neighbourhood of these weights.

The rest of the note proves the theorem, including degenerate parameter cases, and gives a rule for determining the signs at any fitness.

### Parameterization and exact polynomial certificate

Give the pairs internal weights \(w,v\ge0\), the two \(A_i B_i\) edges weight \(c\ge0\), and the other two cross edges weight \(e\ge0\). Connectivity requires \(c+e>0\). If a cross weight is zero, at least one internal edge must also be present. Put
\[
x=\frac{c+e}{w+c+e},\qquad y=\frac{c+e}{v+c+e},\qquad t=\frac{c}{c+e},\qquad
\alpha=t(1-t),\quad b=2-\alpha,\quad s=x+y,\quad u=(x-y)^2.
\]
Then \(0<x,y\le1,\ 0\le\alpha\le1/4,\ 0<s\le2,\ 0\le u<1\). Define
\[
\begin{aligned}
K&=2(4-s)(s-u+2),\\
C&=4-2s^2-2u+\alpha(s^2-u),\\
N&=\alpha(s^3-2s^2+su+4u)-2s^2+4s-2u+8,\\
A&=4(1-u)[\alpha(s^2+su)+s^3-5s^2-su+2s+3u+4],\\
P(r)&=A(r-1)(br^2+\alpha)+C[Kb\,r(r+1)+N(1-r)].
\end{aligned}
\]
The gap has sign \(\operatorname{sgn}[u(r-1)P(r)]\).

To verify this identity without numerical inference, index each configuration by the mask of its mutant vertices, using bit 0 for \(A_0\) through bit 3 for \(B_1\). The simultaneous swap preserves all transition rates. The eight transient orbits are
\[
\{1,2\},\{4,8\},\{3\},\{12\},\{5,10\},\{6,9\},\{7,11\},\{13,14\}.
\]
The normalized replacement probabilities of parents in A are \(1-x\) within A and \(xt,x(1-t)\) across pairs, and likewise with \(y\) for B. For each orbit representative the rate to change the type of a site is the parent's fitness times the appropriate replacement probability. The common reproduction normalizer cancels row by row. Let \(M\) contain the sum of exit rates on the diagonal and negatives of transition rates to other transient orbits off-diagonal. Let \(f\) be the column of rates to full fixation and \(l\) the column indicating the first two orbits. Set
\[
U=\det M,\qquad V=\det\begin{pmatrix}M&f\\-l^\top&0\end{pmatrix}.
\]
Every transient state has a positive-rate path to absorption, by connectivity. Finiteness gives a common finite time bound and positive lower probability for absorption within that bound. The transient jump matrix \(R\) thus has spectral radius below one, and \(\det(I-\lambda R)>0\) on \([0,1]\) by continuity from one and nonsingularity. Positive row scaling gives \(U>0\). The two singleton orbits have equal initial mass, so the Schur complement yields \(\Phi_W=V/(2U)\).

The polynomial identity checked by the companion program is
\[
b\,[2r^3U-(1+r)(1+r^2)V]
 = r^3(r-1)(r+1)^2u\,P(r).
\]
The left side is \(2bU(1+r)(1+r^2)G(r)\), with positive multiplier. Each of the eight rows contributing rates is separately affine in \(x,y,t,r\); the border row is constant. The left side consequently has individual degrees at most \((8,8,10,11)\). On the right, \(A\) has degree at most five, \(K,N\) at most three, and \(C\) at most two in either of \(x,y\). With the outer \(u\) the bound is seven in each. Dependence on \(t\) is at most quadratic in \(\alpha\), hence degree four, and degree in \(r\) is at most nine. It therefore suffices to check a rectangular grid of 9, 9, 11 and 12 distinct nodes respectively. The verifier uses \(x,y=1/9,\ldots,9/9\), \(t=1/12,\ldots,11/12\), \(r=1,\ldots,12\); multiplying eight rows by 108 multiplies both determinants by \(108^8\). The 10,692 exact checks establish the identity by repeated univariate interpolation, including at the physical boundaries. For the example \(x=14/15,\ y=14/34,\ t=2/14\); \(P\) is the displayed integer cubic times the positive factor \(256b/1078203909375\).

### Why all the extra crossings are on one side

The case \(u=0\) gives equality. Otherwise set \(L=N/K\). We have \(K>0\) and \(1/2\le L<1\), since
\[
N-\tfrac12 K=s(2-s)(1-\alpha s)+u[(2-s)+\alpha(s+4)]\ge0
\]
and
\[
K-N=8-(6-2s)u+\alpha[s^2(2-s)-(s+4)u]
\ge 8-6-\tfrac64>0.
\]
In particular \(d(r)=b r^2+(b-L)r+L>0\). Hence
\[
P(r)/d(r)=A T(r)+CK,\qquad T(r)=\frac{(r-1)(br^2+\alpha)}{d(r)}.
\]
If \(A=0\) the sign is constant after dividing out \(r-1\), unless \(C=0\) as well, when the gap vanishes identically. If \(A\ne0\), any extra root solves \(T(r)=-CK/A\). The sign of \(T\) is precisely the sign of \(r-1\) on the positive axis. All extra roots therefore lie on the same side of neutrality; if \(C=0\), none is non-neutral. Also \(P\) is cubic for \(A\ne0\), proving the three-root bound.

For an exact count on each side differentiate:
\[
\frac{d(r)^2 T'(r)}b =
W_*(r)=b r^4+2(b-L)r^3+2(2L-1)r^2-2(L-\alpha)r+\alpha.
\]
For \(r\ge1\) combine the first and fourth terms to bound their sum below by \((2+\alpha-2L)r>0\). The other terms are nonnegative. Thus \(T\) is strictly increasing from zero to infinity above neutrality. When \(AC<0\) exactly one root is above one; when \(AC>0\) only subneutral roots are possible.

For \(0<r<1\), \(W_*''(r)>0\), \(W_*'(0)<0\) and \(W_*'(1)>0\). There is one minimum. If it is nonnegative, \(T\) is strictly increasing. If it is negative and \(\alpha>0\), there are two interior critical points of \(T\), a local maximum and a local minimum in that order. If \(\alpha=0\), only the interior minimum of \(T\) remains, since \(W_*(0)=0\) and \(W_*'(0)<0\). Compare \(-CK/A\) to \(T(0)=-\alpha/L\), the interior extremal values and \(T(1)=0\) on these monotone intervals. Endpoints at zero and one are excluded for non-neutral roots; equality at an interior extremum counts once and gives tangency. This provides a sign/count rule without fitting a curve or relying on floating-point sampling.

### Same labelled degrees, every possible crossing count

Even knowing the entire degree list, the topology and both internal edge weights does not determine the number of extra crossings. Keep \(w=2,\ v=124,\ e=50-c\) and choose \(c\in\{1,2,3,4\}\). In every case this is a complete graph on four sites with weights summing to **52, 52, 174, 174** at the labelled vertices. Here \(x=50/52,\ y=50/174,\ t=c/50\). Write \(P(r)=a_3 r^3+a_2 r^2+a_1 r+a_0\). The following are exact tests, not approximate root searches.

| \(c\) | Signs of \(P\), in the order of the listed \(r\)-values | Upper bound certificate | Non-neutral crossings |
| --- | --- | --- | --- |
| 1 | \(−,+\) at \(1,2\) | Coefficient signs \(+,−,−,−\) | 1 above one |
| 2 | \(−,+,−,+\) at \(1/1000,1/20,1/10,9/10\) | Degree three | 3 below one |
| 3 | \(+,−,+\) at \(1/3,1/2,9/10\) | Coefficient signs \(+,−,+,+\) | 2 below one |
| 4 | Positive for every \(r>0\) | \(a_3,a_0>0,\ a_2^2<4a_3a_1\) | 0 |

Each adjacent opposite-sign pair forces a root in the intervening interval. Descartes' rule gives the matching upper bounds for rows 1 and 3. In row 4, \(P=r(a_3r^2+a_2r+a_1)+a_0\) is strictly positive by the negative discriminant of the quadratic. These four examples exhaust the possible counts in the theorem while varying only the split of the cross weights. Their inequality certificates are strict, so small common perturbations of the internal weights preserve the contrast.

### Relation to prior work and reproduction

Multiple changes of evolutionary regime in general are already established. [Alcalde Cuesta, González Sequeiros and Lozano Rojo (2018)](https://doi.org/10.1371/journal.pone.0200670) study transitions for advantageous mutants, defining their threshold above one. [Allen et al. (2021)](https://doi.org/10.1371/journal.pcbi.1008695) explicitly warn that weak-selection analysis cannot characterize multiple switches away from neutrality. The distinction here is the sharp **subneutral** crossing count in this weighted four-site family and the degree-preserving examples, not the broad phenomenon of regime changes.

[The challenge](https://lefttosolve.com/biology/p/bd-reducers-of-fixation-exist) asks for existence of a strict reducer. [PR #17](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/17) supplies a witness. [PR #164](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/164) treats minimum order and equal cross edges. [PR #284](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/284) supplies the eight-orbit framework and classifies the tangent locus. In its notation \(C=-4g\); its statement for unequal degrees off that locus gives the change of sign near neutrality. The question pursued here is distinct: how many *other* sign changes can a fixed graph have along the positive fitness axis? The upper bound and the sharp three-crossing witness concern the indicated symmetry family, not all four-site graphs. Priority beyond the inspected material remains to be checked.

Save the following standard-library block as `verify_split_crossings.py` and run:

    python3 -I verify_split_crossings.py

```python
"""Exact interpolation certificate and independent labelled check (Python 3)."""
from fractions import Fraction as F

# Eight orbits under the simultaneous transposition (0 1)(2 3).
ORBIT = [(1, 2), (4, 8), (3,), (12,), (5, 10), (6, 9), (7, 11), (13, 14)]
INDEX = {mask: j for j, pair in enumerate(ORBIT) for mask in pair}


def require(ok, message):
    if not ok:
        raise ArithmeticError(message)


def determinants(B):
    """Fraction-free elimination of the eight rows and one border row."""
    M = [row[:] for row in B] + [[-1, -1, 0, 0, 0, 0, 0, 0, 0]]
    previous = 1
    for j in range(8):
        pivot = M[j][j]
        require(pivot > 0, "nonpositive transient pivot")
        for i in range(j+1, 9):
            c = M[i][j]
            for k in range(j+1, 9):
                M[i][k], rem = divmod(pivot*M[i][k] - c*M[j][k], previous)
                require(not rem, "inexact elimination")
        previous = pivot
    return previous, M[8][8]


def quotient_rows(i, j, k):
    """Return the two coefficients in B0+r*B1, with all eight rows scaled by 108."""
    rates = [
        [0, 12*(9-i), i*k, i*(12-k)],
        [12*(9-i), 0, i*(12-k), i*k],
        [j*k, j*(12-k), 0, 12*(9-j)],
        [j*(12-k), j*k, 12*(9-j), 0],
    ]
    blocks = [[[0]*9 for _ in ORBIT] for _ in range(2)]
    for row, orbit in enumerate(ORBIT):
        mask = orbit[0]
        for src in range(4):
            kind = (mask >> src) & 1
            B = blocks[kind][row]
            for dst, rate in enumerate(rates[src]):
                if ((mask >> dst) & 1) == kind:
                    continue
                target = mask ^ (1 << dst)
                B[row] += rate
                if target == 15:
                    B[8] += rate
                elif target:
                    B[INDEX[target]] -= rate
    return blocks


def polynomial(x, y, t):
    """Return alpha, u and coefficients in increasing r-order for the bracket."""
    s, u, a = x+y, (x-y)**2, t*(1-t)
    b = 2-a
    K = 2*(4-s)*(s-u+2)
    C = 4-2*s*s-2*u+a*(s*s-u)
    N = a*(s**3-2*s*s+s*u+4*u)-2*s*s+4*s-2*u+8
    A = 4*(1-u)*(a*(s*s+s*u)+s**3-5*s*s-s*u+2*s+3*u+4)
    coeff = [C*N-a*A, C*(K*b-N)+a*A, b*(C*K-A), b*A]
    return a, u, coeff


def interpolate():
    count = 0
    for i in range(1, 10):
        for j in range(1, 10):
            for k in range(1, 12):
                B0, B1 = quotient_rows(i, j, k)
                a, u, coeff = polynomial(F(i,9), F(j,9), F(k,12))
                for r in range(1, 13):
                    M = [[c+r*d for c, d in zip(row0, row1)]
                         for row0, row1 in zip(B0, B1)]
                    U, V = determinants(M)
                    P = sum(c*r**m for m, c in enumerate(coeff))
                    left = (2-a)*(2*r**3*U - (1+r)*(1+r*r)*V)
                    right = 108**8 * r**3 * (r-1) * (r+1)**2 * u * P
                    require(left == right, ("identity", i, j, k, r))
                    count += 1
    print(count, "exact eight-orbit identities; degrees (8,8,10,11).")


def labelled_gap(r, w=1, v=20, c=2, e=12):
    """Independent 14-state rational solve using unscaled one-step probabilities."""
    W = [[0, w, c, e], [w, 0, e, c], [c, e, 0, v], [e, c, v, 0]]
    matrix = []
    for S in range(1, 15):
        fit = [r if S & (1 << k) else F(1) for k in range(4)]
        row = [F(0)]*15
        row[S-1] = F(1)
        for parent in range(4):
            for child, w in enumerate(W[parent]):
                if not w:
                    continue
                prob = fit[parent]/sum(fit) * F(w, sum(W[parent]))
                T = S | (1 << child) if S & (1 << parent) else S & ~(1 << child)
                if T == 15:
                    row[-1] += prob
                elif T:
                    row[T-1] -= prob
        matrix.append(row)
    for k in range(14):
        v = matrix[k][k]
        matrix[k] = [x/v for x in matrix[k]]
        for j in range(14):
            if j != k:
                z = matrix[j][k]
                matrix[j] = [x-z*y for x,y in zip(matrix[j], matrix[k])]
    phi = sum(matrix[(1 << k)-1][-1] for k in range(4))/4
    return r**3/((1+r)*(1+r*r)) - phi


def witness():
    a, _, P = polynomial(F(14,15), F(14,34), F(2,14))
    Z = [-104005413, 1862674039, -7978500416, 9737169042]
    require(P == [(2-a)*F(256,1078203909375)*c for c in Z], "wrong cubic")
    for r, sign in [(F(1,20),1), (F(1,10),-1), (F(1,3),1), (F(1,2),-1),
                    (F(1),0), (F(2),1)]:
        gap = labelled_gap(r)
        require((gap > 0)-(gap < 0) == sign, ("labelled", r))
        test = (r-1)*sum(c*r**m for m,c in enumerate(Z))
        require((test > 0)-(test < 0) == sign, ("cubic", r))
        print("r =", str(r), "labelled gap sign =", sign)


def same_degrees():
    """Four complete graphs, same vertex degrees and different positive root counts."""
    tests = {
        1: ([F(1), F(2)], [-1, 1]),
        2: ([F(1,1000), F(1,20), F(1,10), F(9,10)], [-1, 1, -1, 1]),
        3: ([F(1,3), F(1,2), F(9,10)], [1, -1, 1]),
        4: ([], []),
    }
    for c, (points, signs) in tests.items():
        _, _, coeff = polynomial(F(50,52), F(50,174), F(c,50))
        D, E, B, A = coeff
        require(A > 0, "leading sign")
        for r, sign in zip(points, signs):
            require(sign*sum(z*r**m for m,z in enumerate(coeff)) > 0, "bracket")
            gap = labelled_gap(r, 2, 124, c, 50-c)
            require((gap > 0)-(gap < 0) == sign*((r > 1)-(r < 1)), "full sign")
        if c == 1:
            require(B < 0 and E < 0 and D < 0, "Descartes one")
        if c == 3:
            require(B < 0 and E > 0 and D > 0, "Descartes two")
        if c == 4:
            require(D > 0 and B*B < 4*A*E, "positive quadratic")
        print("Matched cross weight", c, "extra crossings:", max(0, len(points)-1))


if __name__ == "__main__":
    witness()
    same_degrees()
    interpolate()
    print("All checks passed.")

```

---

## Why four sites are necessary for the three-crossing example

**Minimum-order supplement.** This is an analytic minimum-order argument for the examples in the split-crossing analysis above, not an additional claim about reducer existence.

### A reciprocal quadratic on three sites

Consider any strongly connected loopless three-site replacement matrix \(W\) with nonnegative entries and row sums one. It need not be symmetric or reversible. As in the companion note, use birth–death updating, fitnesses \(r>0\) and one, and uniformly place the initial mutant. Define \(G(r)=r^2/(1+r+r^2)-\Phi(r)\).

**Theorem.** Either the gap vanishes identically or it has at most one non-neutral positive zero on each side of one. If either exists then both exist, are simple, and are reciprocals. The undirected path with edge weights 2 and 1 attains this bound. Consequently **four is the smallest number of sites that can support two distinct isolated non-neutral zeros on the same side of one, or three anywhere**, even when directed loopless replacements are admitted for the lower bound. Four-site attainability holds with symmetric, strictly positive off-diagonal weights. The upper bound of three in the companion note concerns its particular four-site symmetry family, not arbitrary four-site graphs.

For site \(i\), let \(f_i\) be fixation probability from a singleton mutant there and \(e_i\) fixation probability from the complementary doubleton. Set \(\tau_i=\sum_j W_{ji}>0\). For \(i\ne j\) put \(Q_{ij}=W_{ik}\), where \(k\) is the remaining site, and \(Q_{ii}=0\). The rows of \(Q\) sum to one; column \(j\) sums to \(2-\tau_j\), because the two sites different from \(j\) each distribute unit mass between the other two. Dropping the common reproduction normalizer from each row, the first-step equations are
\[
(r+\tau_i)f_i=r\sum_j Q_{ij} e_j,\qquad
(1+r\tau_i)e_i=r\tau_i+\sum_jQ_{ij} f_j .
\]
Write \(F=\sum_i f_i,\ E=\sum_i e_i\). Summing each system and eliminating the weighted sums gives
\[
(r+2)F-(2r+1)E=-3r.
\]
Complementation gives \(E(r)=3-F(1/r)\), hence
\[
(r+2)F(r)+(2r+1)F(1/r)=3(r+1).
\]
The well-mixed expression \(3r^2/(1+r+r^2)\) satisfies the same identity. Subtracting and using \(\Phi=F/3\) yields \((r+2)G(r)+(2r+1)G(1/r)=0\).

Let \(U\) denote the determinant of the six equations on their left after all unknowns are moved there. This is nonsingular for \(r>0\) by finite-state absorption. Complementation swaps both block rows and block columns while replacing \(r\) by \(1/r\) and multiplying each row by \(r\). Thus \(U(r)=r^6U(1/r)\). By Cramer's rule,
\[
H(r)=3U(r)(1+r+r^2)G(r)
\]
is polynomial of degree at most eight. The two reciprocity relations imply the polynomial identity
\[
(r+2)H(r)+(2r+1)r^8H(1/r)=0 .
\]
At zero, \(U(0)=\prod_i\tau_i>0\); the solution is analytic there and all \(e_i(0)=f_i(0)=0\). The first equation then gives \(f_i=O(r^2)\), so \(r^2\) divides \(H\). Consequently the second summand of the polynomial identity has degree at most seven, forcing \(\deg H\le6\) unless \(H=0\). Substituting \(r=1\) and \(r=-1/2\) shows both are roots. Write \(H=r^2(r-1)(2r+1)P\). The identity reduces to \(P(r)=r^2P(1/r)\), i.e.
\[
P(r)=A(r^2+1)+Br
\]
for real constants depending only on the replacement matrix. For \(r>0\) divide by \(r\): \(r+1/r\) decreases strictly from infinity to two, then increases strictly back to infinity. This proves the theorem, including degenerate \(A=0\). With one site or two loopless sites the uniform fixation probability matches the well-mixed expression identically.

### A sharp path example, and the transition interval

For an undirected path, label the centre first. The probabilities of centre-to-leaf replacement are \(a\) and \(1-a\), \(0<a<1\). Each leaf replaces the centre with probability one when selected. Write
\[
m=a(1-a),\quad D_1=a+r(1-a)(r+a),\quad D_2=1-a+ra(r+1-a).
\]
The leaf singleton probabilities are \(f_1=r^2(1-a)/D_1,\ f_2=r^2a/D_2\). The centre singleton probability is \([a(r+a)f_1+(1-a)(r+1-a)f_2]/(r+2)\). Substituting in the gap gives
\[
G(r)=\frac{r^2(r-1)[2(m^2-5m+1)(r^2+1)+(5m^2-22m+5)r]}
{3(1+r+r^2)(r+2)D_1D_2}.
\]
Inside the square brackets the leading coefficient vanishes at \(m_0=(5-\sqrt{21})/2\) and the value at one vanishes at \(m_1=(7-2\sqrt{10})/3\), using the smaller root in the physical interval \(0<m\le1/4\). Since \(0<m_0<m_1<1/4\), the two reciprocal non-neutral roots exist exactly when \(m_0<m<m_1\). At \(a=2/3\), the square bracket is \(-(2r-5)(5r-2)/81\), giving the two extra crossings \(2/5\) and \(5/2\).

The companion standard-library verifier solves the labelled one-step equations including self-transitions. After clearing the common reproduction normalizer, direct Cramer polynomials for the gap have degree at most \((6,8)\) in \((a,r)\). The displayed expression has numerator and denominator degrees at most \((4,7)\). Cross-multiplication therefore requires degree bounds only \((10,15)\); equality on the 11 by 16 grid certifies the path identity. The general three-site theorem above does not rely on the checker.

    python3 -I verify_three_site.py

### Relation to the earlier argument

[PR #164](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/164) already gives a reciprocal-fitness identity for undirected three-site graphs and uses it to exclude strict reducers. The proof here recovers it by summing the equations, allows nonsymmetric loopless transition probabilities, and uses the determinant degree to reduce the remaining sign problem to a reciprocal quadratic. The minimum-order claim here is about the number and location of crossings, not about the existence of reducers.


Save the following block as `verify_three_site.py` to replay the path check.

```python
"""Exact path-polynomial check; the general three-site theorem has an analytic proof."""
from fractions import Fraction as F


def require(ok, msg):
    if not ok:
        raise ArithmeticError(msg)


def path_gap(a, r):
    # Direct labelled solve, with normalized probabilities and holding events.
    W = [[0, a, 1-a], [1, 0, 0], [1, 0, 0]]
    mat = []
    for S in range(1,7):
        row = [F(0)]*7
        row[S-1] = F(1)
        fit = [r if S & (1 << i) else F(1) for i in range(3)]
        for i in range(3):
            for j in range(3):
                prob = fit[i] * W[i][j] / sum(fit)
                T = S | (1 << j) if S & (1 << i) else S & ~(1 << j)
                if T == 7:
                    row[-1] += prob
                elif T:
                    row[T-1] -= prob
        mat.append(row)
    for k in range(6):
        pivot = mat[k][k]
        mat[k] = [v/pivot for v in mat[k]]
        for i in range(6):
            if i != k:
                z = mat[i][k]
                mat[i] = [v-z*u for v,u in zip(mat[i], mat[k])]
    return r**2/(1+r+r*r) - sum(mat[i][-1] for i in (0,1,3))/3


def residual(a, r):
    m = a*(1-a)
    return 2*(m*m-5*m+1)*(r*r+1) + (5*m*m-22*m+5)*r


def proposed_gap(a, r):
    d1 = a + r*(1-a)*(r+a)
    d2 = 1-a + r*a*(r+1-a)
    return r**2*(r-1)*residual(a,r)/(3*(1+r+r*r)*(r+2)*d1*d2)


def main():
    count = 0
    for i in range(1,12):
        a = F(i,12)
        for j in range(1,17):
            r = F(j,4)
            require(path_gap(a,r) == proposed_gap(a,r), ("path",a,r))
            count += 1
    print(count, "exact path identities; cross-multiplied degrees at most (10,15).")
    for r in [F(2,5), F(1), F(5,2)]:
        require(path_gap(F(2,3),r) == 0, ("root",r))
    for r in [F(1), F(2), F(3)]:
        require(residual(F(2,3),r) == -(2*r-5)*(5*r-2)/81, ("factor",r))
    print("Verified the 2:1 path roots 2/5, 1, 5/2.")


if __name__ == "__main__":
    main()

```
