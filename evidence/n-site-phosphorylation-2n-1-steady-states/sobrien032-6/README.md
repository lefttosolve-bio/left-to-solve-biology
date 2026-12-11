# 10-site phosphorylation with 19 nondegenerate positive steady states

For the sequential, distributive mass-action network with 10 sites, the rates and totals below give **exactly 19 positive steady states in one stoichiometric compatibility class**. All 19 are nondegenerate. The degree-21 elimination polynomial has 20 positive roots. Its largest positive root gives a negative free substrate concentration.

Run `time python3.12 -I run.py` in this folder. The program prints the exact rational root brackets, admissibility signs and determinant signs. Its last line is `{"interval": ["19", "19"]}`.

## Rates and compatibility class

The table specifies all 60 rate constants. Put $P_i=2^{p_i}$, $G_i=2^{g_i}$ and $T_i=2^{t_i}$ where the exponents are given. Set $T_{-1}=T_{9}=0$. For each site $0\le i<10$, let $a_i=G_i-T_{i-1}$ and $b_i=G_i-T_i$.

| $i$ | $p_i$ | $g_i$ | $t_i$ |
|---:|---:|---:|---:|
| 0 | 0 | -128 | -142 |
| 1 | 124 | -16 | -22 |
| 2 | 252 | 96 | 82 |
| 3 | 348 | 176 | 170 |
| 4 | 444 | 256 | 242 |
| 5 | 508 | 304 | 298 |
| 6 | 572 | 352 | 338 |
| 7 | 604 | 368 | 362 |
| 8 | 636 | 384 | 370 |
| 9 | 636 | 384 | — |
| 10 | 642 | — | — |

In binding, unbinding, catalysis order, the rates for $S_i+E\rightleftharpoons ES_i\to S_{i+1}+E$ and $S_{i+1}+F\rightleftharpoons FS_{i+1}\to S_i+F$ are

$$
(k_{\rm on},k_{\rm off},k_{\rm cat})_i
=\left(2a_i b_i/P_i,\ b_i,\ b_i\right),\qquad
(\ell_{\rm on},\ell_{\rm off},\ell_{\rm cat})_i
=\left(2a_i b_i/P_{i+1},\ a_i,\ a_i\right).
$$

The totals are $F_T=2^{284}$, $E_T=(999999/1000000)F_T$ and $S_T=2F_T$. The program constructs the actual rates, checks every rate and total is positive, and rebuilds the elimination polynomial from those rates. The exponent scales extend the scout's five- through seven-site construction.

## Reduction to one variable

Write $s_i=[S_i]$, $c_i=[ES_i]$, $d_j=[FS_j]$, and let $e,f$ be the free enzyme concentrations. Set $s=s_0$ and $u=e/f$. At steady state the derivatives of the enzyme–substrate complexes vanish and the two catalytic fluxes across each step are equal. These equations give

$$
c_i=s_i e/K_i,\quad d_{i+1}=s_{i+1}f/L_i,\quad
s_{i+1}=\lambda_i u s_i,\quad
\lambda_i=\frac{k_{{\rm cat},i} L_i}{\ell_{{\rm cat},i}K_i}.
$$

Here $K_i=(k_{{\rm off},i}+k_{{\rm cat},i})/k_{{\rm on},i}$ and $L_i=(\ell_{{\rm off},i}+\ell_{{\rm cat},i})/\ell_{{\rm on},i}$. Define $\Lambda_0=1$, $\Lambda_{i+1}=\lambda_i\Lambda_i$. Then $s_i=s\Lambda_i u^i$. The Wang–Sontag reduction uses

$$
P=\sum_{i=0}^n\Lambda_i u^i,\qquad
A=\sum_{i=0}^{n-1}\Lambda_i u^i/K_i,\qquad
B=\sum_{i=0}^{n-1}\Lambda_{i+1}u^{i+1}/L_i.
$$

The three conservation laws become $E_T=uf(1+sA)$, $F_T=f(1+sB)$ and $S_T=sP+sf(uA+B)$. Write $r=E_T/F_T$, $H=rB-uA$ and $D=B-A$. The two enzyme equations imply $sH=u-r$. In this witness $D(u)=(u-1)\sum_i G_i u^i$, since $\Lambda_i=P_i$, $A$ has coefficients $a_i$ and $B/u$ has coefficients $b_i$. Thus $D(r)<0$ and $H(r)=rD(r)\ne0$, both checked at the exact rational $r$. A positive steady state can have neither $H=0$ nor $u=r$.

Consequently $s=(u-r)/H$ is positive precisely when $(u-r)H>0$. On that set, $1+sB=uD/H>0$ and $f=F_T/(1+sB)>0$. Substituting these expressions into the substrate-total residual gives $Q/(HD)$, where

$$
Q=(u-r)PD+F_T(u-r)(A+B/u)H-S_THD.
$$

Here $B/u$ is a polynomial. Every admissible positive root therefore reconstructs one positive steady state satisfying the three totals, and every positive steady state in the class gives such a root. The ratio $e/f$ distinguishes the reconstructed states.

## Root isolation and signs

The verifier clears a positive common denominator and divides by the positive integer content of $Q$. The initial interval is $[0,R]$, where $R=2+\max_{i<m}\lfloor |q_i/q_m|\rfloor$ strictly exceeds the Cauchy bound for the degree-$m$ polynomial. On an interval $[a,b]$ it takes $p(x)$ proportional, by a positive factor, to $Q(a+(b-a)x)$. Descartes' rule applies to $(1+t)^{21}p(1/(1+t))$. Its coefficient sign variations ignore zeros. Zero variations exclude roots in $(a,b)$. One variation proves exactly one root there, counted with multiplicity. Higher variations trigger midpoint bisection. The program checks both outer endpoints and every subdivision point for equality to zero. For this polynomial all these points are nonroots.

This isolates 20 distinct simple positive roots, also equal to the sign variations of $Q$ on the full positive half-line. Exact sign bisection refines each bracket to width at most $2^{-256}$ times its lower endpoint. The signs below hold on the closed refined brackets. The program evaluates the three factors separately.

| Roots in increasing $u$ | $u-r$ | $H$ | $D$ | Consequence |
|---|---:|---:|---:|---|
| 1 through 19 | − | − | − | $s_0>0$ |
| 20 | + | − | + | $s_0<0$ |

For each admissible bracket the program encloses all 33 concentrations with strictly positive lower endpoints. It also checks the rates of formation and loss of each complex, the catalytic flux balances and the three conservation totals by interval substitution.

## Nondegeneracy on the compatibility class

Let $Y_j$ be the total substrate at levels $j$ through $n$, including bound substrate at those levels, for $j=1,\ldots,n$. The complexes, the $Y_j$ and the three totals form invertible linear coordinates on species space. Differences of successive $Y_j$ recover the individual level totals, and $S_T-Y_1$ gives level zero. Binding reactions independently change each complex coordinate. A kinase catalytic reaction at site $i$ loses one $c_i$ and increases only $Y_{i+1}$ among the level-sum coordinates. These directions span the $3n$-dimensional kernel of the three totals. Positive states with the specified totals thus lie in one compatibility class.

The $3n$ kinetic equations in those coordinates are $\dot c_i=0$, $\dot Y_{i+1}=k_{{\rm cat},i}c_i-\ell_{{\rm cat},i}d_{i+1}=0$ and $\dot d_{i+1}=0$. At fixed $(s,f,u)$ they solve successively for $(c_i,d_{i+1},s_{i+1})$ at each site, with pivots $-(k_{{\rm off},i}+k_{{\rm cat},i})$, $-\ell_{{\rm cat},i}$ and $\ell_{{\rm on},i}f$. All are nonzero. The kinetic Jacobian therefore has rank $3n$ and its kernel is the tangent space of the three-parameter steady-state manifold. The full species Jacobian has the same kernel because the three remaining coordinate derivatives are identically zero. Its restriction to the class is nonsingular exactly when the differential of the three totals is injective on that tangent space.

`certify_state` checks this last condition directly. In the local coordinates $(\log s,\log f,\log u)$, the derivative of a concentration monomial in each column is its value times the corresponding exponent. Put $C=\sum c_i$, $M=\sum d_j$, $w_c=\sum(i+1)c_i$, $w_d=\sum j d_j$ and $w_s=\sum i s_i$. At the reconstructed state the derivative of the totals is

$$
J_{\rm tot}=\begin{pmatrix}
C & E_T & e+w_c\\
M & F_T & w_d\\
S_T & C+M & w_s+w_c+w_d
\end{pmatrix}.
$$

Rational interval evaluation of its determinant excludes zero at every admissible root. In increasing $u$ the signs alternate from negative at the first root to negative at root 19.

There is also a scalar check of the determinant sign. In ordinary $(s,f,u)$ coordinates, replace the kinase-total residual by the kinase residual minus $r$ times the phosphatase residual. This row becomes $f(u-r-sH)$. Together with the phosphatase row, its $(s,f)$ block at a root has determinant $-fH(1+sB)=-F_T H$. Eliminating these two variables leaves the substrate residual $Q/(HD)$, whose derivative there is $Q'/(HD)$. Multiplying the three columns by $s,f,u$ gives

$$
\det J_{\rm tot}=-sfuF_T\,Q'(u)/D(u)
$$

for the displayed, unscaled $Q$. The primitive integer polynomial has the same derivative sign at each root. The program encloses that derivative on the root bracket and checks this identity's sign against the interval matrix determinant.

## Error analysis

Polynomial coefficients, Descartes transformations, bisection comparisons and interval endpoints use exact integers or rational numbers. Interval products use all four endpoint products. Every divisor interval is checked to exclude zero before inversion. The determinant enclosure therefore contains the determinant at the exact algebraic steady state. A failed sign, balance, or determinant check raises an error before the program can print a claim.
