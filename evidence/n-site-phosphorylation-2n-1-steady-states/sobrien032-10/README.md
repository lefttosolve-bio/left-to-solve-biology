# 14-site phosphorylation with 27 nondegenerate positive steady states

The rates and totals below give exactly **27 nondegenerate positive steady states in one stoichiometric compatibility class** of the sequential distributive 14-site model. The degree-29 elimination polynomial has 28 positive roots. Its largest positive root gives a negative free substrate concentration. All other positive roots give positive steady states.

Run `time python3.12 -I run.py` from this directory. The program prints a rational isolating interval and sign checks for every positive root. Its last line is `{"interval": ["27", "27"]}`.

## Rational rates and totals

Use $P_i=2^{p_i}$, $G_i=2^{g_i}$ and $T_i=2^{t_i}$ for the entries in the table. Set $T_{-1}=T_{13}=0$. For each reaction step $i=0,\ldots,13$, define $a_i=G_i-T_{i-1}$ and $b_i=G_i-T_i$.

| $i$ | $p_i$ | $g_i$ | $t_i$ |
|---:|---:|---:|---:|
| 0 | 0 | -192 | -206 |
| 1 | 188 | -16 | -22 |
| 2 | 380 | 160 | 146 |
| 3 | 540 | 304 | 298 |
| 4 | 700 | 448 | 434 |
| 5 | 828 | 560 | 554 |
| 6 | 956 | 672 | 658 |
| 7 | 1052 | 752 | 746 |
| 8 | 1148 | 832 | 818 |
| 9 | 1212 | 880 | 874 |
| 10 | 1276 | 928 | 914 |
| 11 | 1308 | 944 | 938 |
| 12 | 1340 | 960 | 946 |
| 13 | 1340 | 960 | — |
| 14 | 1346 | — | — |

The two ordered triples at step $i$ are the binding, unbinding and catalytic rate constants, respectively, for $S_i+E\rightleftharpoons ES_i\to S_{i+1}+E$ and $S_{i+1}+F\rightleftharpoons FS_{i+1}\to S_i+F$.

$$
(k_{{\rm on},i},k_{{\rm off},i},k_{{\rm cat},i})
=\left(2a_ib_i/P_i,\ b_i,\ b_i\right),\qquad
(\ell_{{\rm on},i},\ell_{{\rm off},i},\ell_{{\rm cat},i})
=\left(2a_ib_i/P_{i+1},\ a_i,\ a_i\right).
$$

This specifies all 84 positive rational rates. The total phosphatase, kinase and substrate are $F_T=2^{412}$, $E_T=(999999/1000000)F_T$ and $S_T=2F_T$. The verifier constructs the rates, checks their positivity and computes the following reduction from them.

## Univariate reduction and admissibility

Write $e,f$ for free enzyme concentrations, $s_i=[S_i]$, $c_i=[ES_i]$ and $d_{i+1}=[FS_{i+1}]$. Put $u=e/f$ and $s=s_0$. At steady state the complex balances give $c_i=s_i e/K_i$ and $d_{i+1}=s_{i+1} f/L_i$, where
$K_i=(k_{{\rm off},i}+k_{{\rm cat},i})/k_{{\rm on},i}$ and
$L_i=(\ell_{{\rm off},i}+\ell_{{\rm cat},i})/\ell_{{\rm on},i}$.
The catalytic flux balance across step $i$ is $k_{{\rm cat},i}c_i=\ell_{{\rm cat},i}d_{i+1}$. It gives $s_i=s\Lambda_i u^i$, where $\Lambda_0=1$ and
$\Lambda_{i+1}=\Lambda_i k_{{\rm cat},i}L_i/(\ell_{{\rm cat},i}K_i)$.
These balances characterize all positive kinetic steady states, as the level-sum coordinates below show.

In the Wang–Sontag reduction the polynomials collecting the free and bound substrates are

$$
P=\sum_{i=0}^{n}\Lambda_i u^i,\qquad
A=\sum_{i=0}^{n-1}\Lambda_i u^i/K_i,\qquad
B=\sum_{i=0}^{n-1}\Lambda_{i+1}u^{i+1}/L_i,\qquad n=14.
$$

The totals are $E_T=uf(1+sA)$, $F_T=f(1+sB)$ and $S_T=sP+sf(uA+B)$. Put $r=E_T/F_T$, $H=rB-uA$ and $D=B-A$. Subtracting $r$ times the phosphatase equation from the kinase equation gives $sH=u-r$. The table yields $\Lambda_i=P_i$, with coefficient lists $(a_i)$ for $A$ and $(b_i)$ for $B/u$. Telescoping gives $D=(u-1)\sum_{i=0}^{n-1}G_i u^i$. In particular $D(r)<0$ and $H(r)=rD(r)\ne0$, as can also be checked directly from the rates. At a positive steady state $u=r$ would force $s=0$, and $H=0$ would force $u=r$. Thus this elimination covers every positive steady state in the class.

For $u>0$ with $s=(u-r)/H>0$, we have $1+sB=uD/H>0$ and $f=F_T/(1+sB)>0$. Substitution into the substrate total gives the residual $Q/(HD)$ with

$$
Q=(u-r)PD+F_T(u-r)(A+B/u)H-S_THD .
$$

Here $B/u$ is a polynomial. Each positive root with $(u-r)H>0$ reconstructs one steady state via the formulas above, and different roots give different $e/f$. This identity proves the exact balances at the algebraic root.

## Exact root isolation

The verifier multiplies $Q$ by a positive scalar to give a primitive integer polynomial $q$. If $m=\deg q$, the integer $R=2+\max_{i<m}\lfloor |q_i/q_m|\rfloor$ strictly exceeds the Cauchy bound on every root modulus. For an interval $[a,b]\subseteq[0,R]$, let $p(x)$ be a positive multiple of $q(a+(b-a)x)$. Descartes' rule of signs applied to $(1+t)^m p(1/(1+t))$ counts possible roots for $a<u<b$. Zero variations exclude roots. One variation certifies exactly one root counted with multiplicity. The code bisects when there are more variations and checks the initial endpoints and every split point for roots. All subdivision endpoints in this witness are nonroots.

The resulting 28 isolating intervals also saturate the 28 sign variations of $q$ on the full positive half-line. Each root is simple. Exact sign bisection then gives a bracket with width at most $2^{-256}$ times its positive lower endpoint. Rational interval evaluation gives the following signs on the refined closed brackets.

| Roots in increasing $u$ | $u-r$ | $H$ | $D$ | Free substrate |
|---|---:|---:|---:|---|
| 1 through 27 | − | − | − | $s_0>0$ |
| 28 | + | − | + | $s_0<0$ |

For every admissible root the verifier encloses all 45 species concentrations with strictly positive lower endpoints. It also substitutes these enclosures into every complex balance, catalytic flux balance and conservation law as a consistency check.

## Nondegeneracy in the compatibility class

Let $Y_j$ count all substrate at levels $j$ through $n$, free and bound, for $1\le j\le n$. The $2n$ complexes, the $n$ quantities $Y_j$ and the three totals give invertible linear coordinates on species space. Differences of consecutive level sums recover substrate at each level, including level zero via $S_T-Y_1$. Binding reactions independently span all complex directions. A forward catalytic reaction at step $i$ decreases $c_i$ and increases only $Y_{i+1}$ among the level sums. Hence the stoichiometric subspace is the full $3n$-dimensional kernel of the totals, so all positive states with these totals lie in one class.

The independent kinetic rows are $\dot c_i$, $\dot Y_{i+1}=k_{{\rm cat},i}c_i-\ell_{{\rm cat},i}d_{i+1}$ and $\dot d_{i+1}$. At fixed $(s,f,u)$ these equations are successively triangular in $(c_i,d_{i+1},s_{i+1})$, in order of increasing $i$. Their diagonal entries are $-(k_{{\rm off},i}+k_{{\rm cat},i})$, $-\ell_{{\rm cat},i}$ and $\ell_{{\rm on},i}f$. All are nonzero. The kernel of the kinetic Jacobian is therefore exactly the tangent space to the steady-state manifold parametrized by $(s,f,u)$. Its intersection with the stoichiometric subspace is trivial precisely when the three totals have nonsingular derivative on this manifold. This is equivalent to nonsingularity of the mass-action Jacobian restricted to the class.

Put $C=\sum_i c_i$, $M=\sum_j d_j$, $w_c=\sum_i(i+1)c_i$, $w_d=\sum_j j d_j$ and $w_s=\sum_i i s_i$. Differentiating the concentration monomials in $(\log s,\log f,\log u)$ gives the following matrix for the derivative of the totals at a reconstructed state.

$$
J_{\rm tot}=
\begin{pmatrix}
C&E_T&e+w_c\\
M&F_T&w_d\\
S_T&C+M&w_s+w_c+w_d
\end{pmatrix}.
$$

Interval evaluation of its determinant excludes zero at all 27 admissible roots. The signs alternate, beginning and ending with a negative determinant. The verifier also compares each sign to a second formula. In ordinary $(s,f,u)$ coordinates replace the kinase-total residual by the kinase residual minus $r$ times the phosphatase residual. This row is $f(u-r-sH)$. Its $(s,f)$ block together with the phosphatase row has determinant $-fH(1+sB)=-F_T H$ at the root. After solving those two equations the derivative of the remaining substrate residual is $Q'/(HD)$. The block determinant formula and the three log-coordinate factors therefore give $\det J_{\rm tot}=-sfuF_T\,Q'/D$ for the displayed $Q$. The derivative of the primitive polynomial $q$ has the same sign as $Q'$.

## Error analysis

All coefficients, sign evaluations and interval endpoints are exact integers or fractions. Interval products take the minimum and maximum of all four endpoint products. Inversion requires that the interval exclude zero. The enclosures contain the values at the exact root even when expressions reuse the same variable. A sign check succeeds only if the whole closed interval lies strictly on one side of zero. Any inconclusive concentration or determinant sign aborts the run before it prints a count.
