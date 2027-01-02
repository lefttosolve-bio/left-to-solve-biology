# A single optimal reducer for every non-neutral fitness in the equal-cross two-pair family

## Result and scope

The existence question was already answered by [PR #17](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/17). [PR #164](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/164) classifies strict reducers in the equal-cross two-pair family, and [PR #536](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/536) derives its full fitness-sign diagram. Sungwoo Kang's [preprint](https://doi.org/10.5281/zenodo.24369653) also identifies the weight-six diamond as a Bd reducer. We build on these results rather than claiming their discovery.

**Additional theorem.** Among *all strict reducers* in the family of two pairs of vertices with all four cross edges of unit weight and nonnegative chord weights, the graph with one chord absent and the other of weight six is the unique (up to exchanging pairs) pointwise optimum: it minimizes mutant fixation probability for **every** fitness r>0, r≠1. The same graph maximizes the absolute and relative reduction compared to the well-mixed value at every such r. If both chords must be strictly positive, the optimum is a supremum approached by rational chord weights, but is not attained. This statement does not compare against other graph families or assert clinical efficacy.

## Model and exact fixation function

A parent is chosen with probability proportional to its fitness; the parent replaces a neighbor with probability proportional to edge weight. Residents have fitness 1 and a single uniformly positioned initial mutant has fitness r>0. Let w,v denote the two chord weights, and define

    p=1/(w+2), q=1/(v+2), z=p+q.

Thus 0<p,q≤1/2. Counts (i,j) in the two pairs are a sufficient Markov state by pair exchange symmetry. There are seven transient states (i,j) in {0,1,2}² except (0,0) and (2,2). Cancel the common total fitness of the parents in each first-step equation. The four non-holding rates, in order of gain/loss in A and gain/loss in B, are

    r(2-i)[i(1-2p)+jq],  i[(2-i)(1-2p)+(2-j)q],
    r(2-j)[j(1-2q)+ip],  j[(2-j)(1-2q)+(2-i)p].

Let M be the seven-by-seven matrix with total non-holding rate on each diagonal, negative rates to other transient states off-diagonal, and b the vector of rates to fixation. Let D=det M and P be the sum of the two determinants with the respective singleton-state columns replaced by b. Cramer's rule gives Φ=P/(2D). All physical parameters give a connected finite graph with positive paths to absorption from every mixed state. Factoring positive exit rates from M gives I-R with R the transient substochastic jump matrix. The spectral radius is <1 by finite-state transience; det(I-tR) stays nonzero on [0,1], beginning at 1, so D>0. The well-mixed fixation probability is Φ₀=r³/(1+r+r²+r³).

We independently verify the necessary tangency from PR #164. With G=2r³D−(1+r+r²+r³)P, its derivative at r=1 is

    G'(1)=512(p-q)²(4p²-pq+4q²-1)[2(p-q)²-p-q-1].

The last factor is strictly negative in the physical square (0,1/2]². The regular case p=q has the well-mixed fixation function since the rate ratio across each cut is r. A strict reducer must have G'(1)=0 because G(1)=0 and G is positive on both sides. Hence it lies on the conic 4p²-pq+4q²=1 with p≠q.

On the conic, writing (p−q)²=(4−7z²)/9 and noting that 0<p,q≤1/2 gives 5/8≤z≤2/√7. Indeed positivity of pq gives z>1/2 and (p−q)²≤(1−z)² gives 16z²−18z+5≥0, forcing z≥5/8. Equality occurs precisely at {p,q}={1/2,1/8}, i.e. {w,v}={0,6}.

The exact fixation gap on the conic is

    Δ(z,r)=Φ₀−Φ
          = r³(r−1)²(7r²+1)(14−19z)(4−7z²)
            / [2(r+1)(r²+1)H(z,r)],

where H is the palindromic polynomial in r with coefficients (ascending powers of r):

    H_0=H_6=−42+105z−42z²
    H_1=H_5=−44+46z+56z²+56z³
    H_2=H_4=298−449z−448z²+875z³
    H_3=−424+548z+700z²−686z³.

In particular, 243D=16(r+1)(2z−1)(2z+1)²H and D>0, so H>0. The sign formula verifies that the strict reducer branch is exactly 5/8≤z<14/19. It reduces to the sign result in prior work.

## New optimality proof

Let C(z)=(14−19z)(4−7z²). The derivative of Δ with respect to z has the sign of C'H−CH_z for every fixed positive r≠1. Set N=CH_z−C'H, a polynomial of degree four in z and degree six in r. To prove strict positivity over the *entire* reducer interval, substitute

    z=(5/8+(14/19)x)/(1+x), x≥0.

After multiplying N by (1+x)^4, the result has 35 terms x^i r^j (0≤i≤4, 0≤j≤6), and **all 35 coefficients are strictly positive**. The smallest coefficient is 326592/6859. In particular it is positive even at x=0, and the leading x coefficients also certify the limiting upper endpoint. This is an exact polynomial coefficient certificate, not a sampling argument. Thus Δ is strictly decreasing in z throughout the branch simultaneously for all positive non-neutral fitness. The minimum feasible z is 5/8, giving the unique optimizer. Chord weights for rational t>0 approaching 0 in the parametrization below are rational and strictly positive, and their gaps converge to the diamond gap, establishing the nonattained supremum in the strictly positive case.

For example at r=2, the optimum absolute gap is 493/58665 ≈0.00840365 (about 1.58% of the well-mixed fixation probability 8/15). The theorem applies to all r, not just that numerical example.

## Reproduction and error analysis

Run `python3 -I run.py` from this directory. It uses only standard-library exact rational/integer arithmetic and prints `["1","1"]` for existence, with the new optimum proven by the separate certificate above. No numerical tolerances, external data, or stochastic estimates enter the proof.

1. We reconstruct M and b independently from the four rate formulas. Determinants use exact rational elimination. The affine-in-r rate rows give separate polynomial degrees at most 7 in p and q and 10 in r for G. The verifier evaluates G at 11 integer fitness values for each of 64 rational (p,q), obtains G'(1) by the exact Newton forward formula, and matches the factorization. An 8×8 grid proves the derivative identity identically by successive univariate interpolation.
2. The conic is parametrized by t=(1/2−p)/q, 0≤t≤3/4, with h=4t²+t+4, p=(4−4t²)/(2h), q=(8t+1)/(2h). These formulas follow by substitution and cover all physical points on the conic (including both orientations of the diamond). Scale all seven rate rows by L=2h; now every entry is polynomial of degree ≤2 in t and ≤1 in r. Hence scaled D and G have degree ≤14 in t, with r-degree bounded by 7 and 10 respectively. The verifier independently evaluates both polynomial identities at 15 distinct rational t and 11 distinct r points. The proposed expressions for 243D and 27G, multiplied by L⁷, are polynomials of no greater degree in either variable. The equality at the rectangular grid consequently proves the formulas identically, not just at those nodes.
3. An exact bivariate polynomial convolution constructs N. The binomial theorem performs the stated substitution; the program verifies the complete support and positivity of every one of the 35 coefficients using Fraction. No sign is inferred from approximate arithmetic.
4. A separately implemented 14-state labelled Markov chain, constructed from the physical symmetric edge weights rather than the count rates, solves the full absorption equations with exact fractions. It checks the formula at 49 rational (t,r) combinations including the missing-chord boundaries and neutral fitness. These are independent sanity checks, not a substitute for the identity proof.

Priorities: the identity and conic classification are credited to #164 and #536; the contribution is the uniform pointwise optimization over the reducer branch. We did not find this additional monotonicity claim in those prior results or the Kang preprint, but do not assert literature priority without independent review.

## Standalone exact verifier

```python
#!/usr/bin/env python3
"""Exact certificate: uniform optimality of the one-chord reducer in the equal-cross two-pair family.
Python standard library only; independent of external files and network.
"""
from fractions import Fraction as F
from itertools import product
from math import comb
import json

STATES = tuple((i,j) for i,j in product(range(3), repeat=2) if 0<i+j<4)
IDX = {x:i for i,x in enumerate(STATES)}


def det(a):
    """Exact determinant by rational elimination; also defined at singular nodes."""
    a = [[F(x) for x in row] for row in a]
    result = F(1)
    for j in range(len(a)):
        k = next((k for k in range(j,len(a)) if a[k][j]),None)
        if k is None: return F(0)
        if j != k: a[j],a[k]=a[k],a[j]; result=-result
        pivot=a[j][j]; result *= pivot
        for k in range(j+1,len(a)):
            factor=a[k][j]/pivot
            for l in range(j+1,len(a)): a[k][l]-=factor*a[j][l]
            a[k][j]=0
    return result


def cauchy(p,q,r,scale=1):
    """D and P = sum of singleton Cramer determinants, rates scaled uniformly."""
    M=[[F(0) for _ in STATES] for _ in STATES]; b=[F(0) for _ in STATES]
    for k,(i,j) in enumerate(STATES):
        rates=(((i+1,j),r*(2-i)*(i*(1-2*p)+j*q)),
               ((i-1,j),i*((2-i)*(1-2*p)+(2-j)*q)),
               ((i,j+1),r*(2-j)*(j*(1-2*q)+i*p)),
               ((i,j-1),j*((2-j)*(1-2*q)+(2-i)*p)))
        for dest,rate in rates:
            rate *= scale
            if not rate:continue
            M[k][k]+=rate
            if dest==(2,2):b[k]+=rate
            elif dest!=(0,0):M[k][IDX[dest]]-=rate
    D=det(M); P=0
    for start in [(1,0),(0,1)]:
        j=IDX[start]; C=[row[:] for row in M]
        for i in range(7): C[i][j]=b[i]
        P+=det(C)
    return D,P

# H coefficients, ascending r and ascending z. Exact D factor on the conic:
# 243 D = 16(r+1)(2z-1)(2z+1)^2 H.
H = ((-42,105,-42,0),(-44,46,56,56),(298,-449,-448,875),
     (-424,548,700,-686),(298,-449,-448,875),(-44,46,56,56),(-42,105,-42,0))


def H_val(z,r):return sum(c*z**i*r**j for j,row in enumerate(H) for i,c in enumerate(row))


def conic(t):
    h=4*t*t+t+4
    return (4-4*t*t)/(2*h),(8*t+1)/(2*h),2*h


def necessity_check():
    # Off-conic: G is a polynomial in p,q,r of separate degrees <=7,7,10.
    # G'(1) must vanish for a two-sided strict reducer. Interpolate the derivative
    # from 11 consecutive integer nodes using the Newton forward formula.
    for x,y in product(range(1,9),repeat=2):
        p,q=F(x,20),F(y,20)
        vals=[]
        for r in range(1,12):
            D,P=cauchy(p,q,F(r))
            vals.append(2*r**3*D-(1+r+r*r+r**3)*P)
        assert vals[0]==0
        der=F(0)
        for k in range(1,11):
            vals=[b-a for a,b in zip(vals,vals[1:])]
            der+=F((-1)**(k-1),k)*vals[0]
        assert der==512*(p-q)**2*(4*p*p-p*q+4*q*q-1)*(2*(p-q)**2-p-q-1)
    print('704 exact determinant evaluations verify the necessary tangency factor.')


def symbolic_identity_check():
    # Degree after scaling seven rows: <=14 in t, <=7 in r (D), <=10 in r (G).
    # All RHS powers multiplied by scale**7 are likewise polynomials of these degrees.
    for a in range(15):
        t=F(a,20); p,q,L=conic(t); z=p+q
        assert 4*p*p-p*q+4*q*q==1
        for r in range(1,12):
            D,P=cauchy(p,q,F(r),L)
            assert D>0
            G=2*r**3*D-(1+r+r*r+r**3)*P
            assert 243*D==L**7*16*(r+1)*(2*z-1)*(2*z+1)**2*H_val(z,r)
            assert 27*G==L**7*16*r**3*(p-q)**2*(r-1)**2*(r+1)*(7*r*r+1)*(2*z-1)*(2*z+1)**2*(14-19*z)
    print('165 exact determinant checks; degree bounds establish the rational function on the entire conic.')


def mul(a,b):
    o={}
    for (i,j),v in a.items():
        for (k,l),w in b.items():
            ix=(i+k,j+l);o[ix]=o.get(ix,0)+v*w
    return {k:v for k,v in o.items() if v}


def diff(a):return {(i-1,j):i*v for (i,j),v in a.items() if i and v}


def sub(a,b):
    o=a.copy()
    for k,v in b.items():o[k]=o.get(k,0)-v
    return {k:v for k,v in o.items() if v}


def pos_derivative_certificate():
    # Gap = positive r-only factor times C(z)/H(z,r), where C=(14-19z)(4-7z^2).
    # Prove C*H_z - C_z*H > 0, i.e. gap strictly decreases with z.
    hp={(i,j):v for j,row in enumerate(H) for i,v in enumerate(row) if v}
    C={(0,0):56,(1,0):-76,(2,0):-98,(3,0):133}
    N=sub(mul(C,diff(hp)),mul(diff(C),hp))
    degree=max(i for i,j in N); assert degree==4
    # z=(lo+hi*x)/(1+x), x>=0; multiply by (1+x)^degree.
    lo,hi=F(5,8),F(14,19)
    coeff={}
    for (i,j),v in N.items():
        for k in range(i+1):
            for l in range(degree-i+1):
                key=(k+l,j)
                coeff[key]=coeff.get(key,F(0))+v*comb(i,k)*lo**(i-k)*hi**k*comb(degree-i,l)
    assert set(coeff)==set(product(range(5),range(7)))
    assert all(v>0 for v in coeff.values()),coeff
    # x=infinity is the upper endpoint; its leading coefficients are positive too.
    print('All 35 exact transformed derivative coefficients strictly positive.')
    print('Smallest coefficient:',min(coeff.values()))


def full_fixation(weights,r):
    """Independent directly labelled chain; exact rational arithmetic."""
    M=[[F(0)]*14 for _ in range(14)]; b=[F(0)]*14
    for mask in range(1,15):
        for u,row in enumerate(weights):
            for v,w in enumerate(row):
                if not w or bool(mask&(1<<u))==bool(mask&(1<<v)):continue
                rate=F(w,sum(row))*(r if mask&(1<<u) else 1)
                target=mask^(1<<v)
                M[mask-1][mask-1]+=rate
                if target==15:b[mask-1]+=rate
                elif target:M[mask-1][target-1]-=rate
    # Exact linear solve.
    a=[row+[y] for row,y in zip(M,b)]
    for k in range(14):
        pivot=a[k][k];assert pivot>0
        for i in range(k+1,14):
            c=a[i][k]/pivot
            for j in range(k+1,15):a[i][j]-=c*a[k][j]
            a[i][k]=0
    x=[F(0)]*14
    for k in reversed(range(14)):x[k]=(a[k][-1]-sum(a[k][j]*x[j] for j in range(k+1,14)))/a[k][k]
    return sum(x[(1<<i)-1] for i in range(4))/4


def gap(z,r):return r**3*(r-1)**2*(7*r*r+1)*(14-19*z)*(4-7*z*z)/(2*(r+1)*(r*r+1)*H_val(z,r))


def main():
    necessity_check(); symbolic_identity_check(); pos_derivative_certificate()
    for t in [F(0),F(1,50),F(1,20),F(1,10),F(1,5),F(1,3),F(3,4)]:
        p,q,_=conic(t);z=p+q;w,v=1/p-2,1/q-2
        weights=((0,w,1,1),(w,0,1,1),(1,1,0,v),(1,1,v,0))
        for r in [F(1,10),F(1,2),F(9,10),F(1),F(11,10),F(2),F(10)]:
            d=r**3/(1+r+r*r+r**3)-full_fixation(weights,r)
            assert d==gap(z,r),(t,r,d,gap(z,r))
    print('49 independent exact labelled-chain comparisons passed, including missing-edge boundary.')
    # The graph with w=0, v=6 achieves the maximum. Strictly positive weights
    # approach it but do not attain it; if missing edges allowed it is unique up to pair swap.
    assert gap(F(5,8),F(2))>0
    print('At r=2 diamond absolute gap:',gap(F(5,8),F(2)))
    print(json.dumps({'interval':['1','1']}))

if __name__=='__main__':main()
```
