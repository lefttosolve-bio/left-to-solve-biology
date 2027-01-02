# A signed Lyapunov correction for the SAIRS endemic equilibrium

**Research note for independent review.** This is a proposed analytic argument for [Ottaviano, Sensi and Sottile, Conjecture 15](https://arxiv.org/abs/2109.05122). The [Lean candidate](https://github.com/DacSounds/left-to-solve-biology/tree/5b8729e5a043aa59331ee845103af487cb044451) is awaiting [independent review](https://github.com/lefttosolve-bio/left-to-solve-biology/issues/1602). This note makes no new numerical claim and does not change the box certificate in [PR #1596](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1596).

The main step is in sections 4–6. It keeps a signed product of the susceptible and recovered deviations and produces a negative square in the recovered deviation. A second bound on the infected ratio is useful when both susceptible and recovered fractions are small.

## 1. Statement and coordinates

Take positive rates $`(m,n,g,a,u,v,b,j)=(\mu,\nu,\gamma,\alpha,\delta_A,\delta_I,\beta_A,\beta_I)`$. On the nonnegative unit simplex use $`F=bA+jI`$, $`k=m+a+u`$, $`\ell=m+v`$ and the system

```math
\begin{aligned}
S'&=m+gR-(m+n+F)S, & A'&=SF-kA,\\
I'&=aA-\ell I, & R'&=uA+vI+nS-(m+g)R.
\end{aligned}
```

Set

```math
\begin{gathered}
d=m+n+g,\quad f=b\ell+aj,\quad L=k+g+\ell,\quad M=(k+g)\ell+ga,\\
K=L-d,\quad B=M-dK,\quad c=\min(k,\ell),\quad H=\max(k,\ell),\\
\sigma=k\ell/f,\quad \mathcal R_0=(m+g)/(d\sigma),\quad E=m+g-d\sigma.
\end{gathered}
```

**Proposed theorem.** If $`\mathcal R_0>1`$, the endemic equilibrium is globally asymptotically stable relative to $`A+I>0`$.

Conservation and inward fluxes give positive invariance. For the stated initial conditions all compartments are positive at positive times. Since $`S'\ge m-(m+n+\max(b,j))S`$, there is a uniform lower bound $`S_{\min}>0`$ after time one. Solving the $`I,A,S`$ balances in order gives the unique endemic state

```math
S_{\ast}=\sigma,\qquad A_{\ast}=\ell E/M,\qquad I_{\ast}=aE/M,\qquad R_{\ast}=1-\sigma-A_{\ast}-I_{\ast},\qquad F_{\ast}=fE/M.
```

The $`R`$ balance gives $`R_{\ast}>0`$. Put $`s=S-\sigma`$, $`e=R-R_{\ast}`$, $`z=(I-I_{\ast})/a`$, $`x=z'=A-\ell I/a`$, $`\tau=b/f`$, $`h=k+\ell-b\sigma`$. Adding the first two equations and differentiating the third gives

```math
s'+ds=-(z''+Lz'+Mz),\quad I''+hI'=asF,\quad F-F_{\ast}=bx+fz.
```

Linearization gives $`x'+hx=F_{\ast}s`$ and the characteristic polynomial

```math
\lambda(\lambda+d)(\lambda+h)+F_{\ast}(\lambda^2+L\lambda+M).
```

The cubic Routh–Hurwitz inequality follows from $`(d+h)L\ge(g+\ell)L>M`$. This gives local exponential stability.

Write $`N=-s-x-Kz`$. Then $`N'=Bz-dN`$. For $`B\ne0`$ put $`W=N/B`$, $`w=W'=z-dW`$, $`q=w'=x-dw`$. Thus

```math
-s=q+Lw+MW,\qquad -(s+x)=Kw+MW.
```

For $`y=I'/I>-\ell`$ we also have

```math
y'=f(1+\tau y)s-y(y+h)=f(1+\tau y)S-(y+k)(y+\ell).
```

## 2. The energy estimate

Suppose $`M\le dL`$.

Set $`p_0(y)=\int_0^y t/(1+\tau t)\,dt`$ and $`Q_0(y)=y(y+h)/(1+\tau y)-p_0(y)`$. Then $`p_0\ge0`$, $`Q_0(0)=0`$, $`Q_0'=(y+h)/(1+\tau y)^2>0`$, and $`(Ip_0)'=fsI'-IyQ_0`$. Use

```math
\mathcal E=\frac{Ip_0}{af}+\frac{M}{2d}z^2+\begin{cases}
(d-B/(2d))w^2 & B\ne0,\\
N^2/(2d) & B=0.
\end{cases}
```

Since $`B\le d^2`$, this is nonnegative. Substituting $`s=-x-Kz-N`$ and $`M/d-K=B/d`$ gives

```math
\mathcal E'=-\frac{IyQ_0}{af}-\begin{cases}
q^2+(d^2-B)w^2 & B\ne0,\\
x^2+Nx+N^2 & B=0.
\end{cases}
```

The last quadratic dominates $`(x^2+N^2)/2`$. Hence $`q`$ for $`B\ne0`$, or $`x`$ for $`B=0`$, is square integrable on a tail. Each is a linear state function with bounded derivative, so tends to zero.

On every bounded complete trajectory in the omega-limit set, $`W''=0`$ when $`B\ne0`$, so $`W`$ and $`z=dW`$ are constant. For $`B=0`$ we have $`z'=0`$ directly. Thus $`I,A`$ are constant. If $`I>0`$ the $`A`$ balance forces the endemic state. Otherwise $`A=0`$ and boundedness in backward time forces $`S=(m+g)/d`$. The omega-limit set is connected, so the orbit converges to one of these two points. The disease-free limit is impossible because eventually $`s>0`$ would force the positive quantity $`A+(\sigma j/\ell)I`$ to increase by

```math
(A+(\sigma j/\ell)I)'=sF.
```

## 3. Using symptomatic growth

Suppose $`M>dL`$ and $`\mathcal R_0\le1+H/c`$.

Now $`B>d^2`$ and $`K>0`$ since $`M<L^2`$. The equation for $`y`$ bounds it above on a tail. We may also work with $`y>-c`$. This is automatic for $`\ell\le k`$. If $`k<\ell`$, on $`-\ell<y\le-k`$ after time one we have $`y'\ge fS_{\min}(1-\tau\ell)>0`$.

Define $`\Delta=1-\tau h=(1-\tau k)(1-\tau\ell)`$ and

```math
V_0=A+\frac{\sigma j}{\ell}I-\frac{F_{\ast}}{f}\left(\int_0^y\frac{dt}{1+\tau t}+h\log\frac{I}{I_{\ast}}\right).
```

Then $`V_0'=s(F-F_{\ast})+(F_{\ast}/f)\Delta y^2/(1+\tau y)`$. For $`\tau H\ge1`$ put $`V=V_0`$, $`\lambda_0=0`$, since $`\Delta\le0`$. Otherwise take

```math
\begin{aligned}
T_0(y)&=\frac{y(y+h)}{f(1+\tau y)}, & C(y)&=F_{\ast}f\Delta\frac{1+\tau y}{(y+h)^2},\\
V&=V_0+\int_0^y\frac{2C(t)T_0(t)}{f(1+\tau t)}\,dt, & \lambda_0&=C(-c)=\frac{F_{\ast}f(1-\tau H)}{H^2}.
\end{aligned}
```

Indeed $`h-c=H(1-\tau c)>0`$ and $`C`$ decreases on $`y\ge-c`$. Differentiating the added integral changes the residual $`CT_0^2`$ to $`C(2sT_0-T_0^2)`$. Since $`x=Iy/a`$ and $`T_0`$ have the same sign,

```math
(s+x)^2-(2sT_0-T_0^2)=(s+x-T_0)^2+2xT_0\ge0.
```

Thus $`V'\le s(F-F_{\ast})+\lambda_0(Kw+MW)^2`$ in both cases. Put

```math
\begin{aligned}
P_0={}&\tfrac12[b(L+d)+f]w^2+(bM+fd)wW\\
&+\tfrac12[Lfd+M(f+bd)-2\lambda_0KM]W^2,\\
C_1={}&fK-b(M-dL)-\lambda_0K^2,\qquad C_0=fdM-\lambda_0M^2.
\end{aligned}
```

Expanding $`-s(F-F_{\ast})=(q+Lw+MW)(bq+(bd+f)w+fdW)`$ gives

```math
(V+P_0)'\le-bq^2-C_1w^2-C_0W^2.
```

Write $`t_0=b\sigma`$ and $`\eta=\lambda_0M/(fd)=(\mathcal R_0-1)\max(0,c-t_0)/H`$. Then $`C_0=fdM(1-\eta)`$ and

```math
\sigma C_1=k\ell K-t_0(M-dL)-\eta dk\ell K^2/M.
```

For $`t_0\ge c`$, $`\eta=0`$ and the right side is at least $`k[\ell^2+d(k+g)-ga]>0`$ since $`t_0\le k`$. For $`t_0<c`$ use $`\eta\le1-t_0/c`$. This gives an affine lower bound, positive at zero by $`k\ell K B/M>0`$ and positive at $`c`$ by the preceding calculation. Thus $`C_1>0`$ and $`C_0\ge0`$.

The function is bounded below on the tail since $`P_0`$ is bounded, the logarithm and first integral are bounded above, and the additional integral when present is bounded. Hence $`w`$ is square integrable and tends to zero. On every complete limiting trajectory $`W`$ is constant, so the argument of section 2 proves convergence.

## 4. The remaining regime and a signed correction

Suppose $`M>dL`$ and $`\mathcal R_0>1+H/c`$. Then $`0<\sigma<[(m+g)/d]c/(k+\ell)\le1/2`$ and $`\sigma<\ell/(\ell+a)`$. Define

```math
\begin{gathered}
G=u-n,\quad J=M-d(\ell+a)>0,\qquad e=Gw+JW,\\
D=1-\sigma,\quad \beta=(m/g+R_{\ast})/D,\quad \xi=J/(\beta M),\quad p=G/(\beta L),\quad Y=M/L^2.
\end{gathered}
```

The expression for $`e`$ follows by conservation from $`e=-s-x-(\ell+a)z`$. Choose either row at a shared endpoint.

| Range of $`\sigma`$ | $`U`$ | $`Z`$ |
| --- | --- | --- |
| $`(0,4/25]`$ | $`2\sigma`$ | $`7\sigma/2`$ |
| $`[4/25,89/200]`$ | $`13/40`$ | $`29/50`$ |
| $`[89/200,1/2)`$ | $`29/100`$ | $`18/25`$ |

We need $`0<\xi\le1`$ and $`Y\xi+p^2-p<U/Z`$. First, $`Y\le1/3`$ by $`L^2-3M=(\ell-(k+g)/2)^2+3((k+g)^2/4-ga)>0`$. Substitution gives

```math
\begin{aligned}
\beta&=(1+m/g)k\ell/M+(\sigma/D)(m/g+n(\ell+a)/M)\\
&=J/M+n(\ell+a)/M+m/(gD)+\sigma n(\ell+a)/(DM).
\end{aligned}
```

Thus $`\xi\le1`$ and $`\beta\ge k\ell/M`$. Also $`M>dL`$ gives $`k\ell>(m+n)L+g(m+u+g)`$. Hence $`nL<k\ell`$, $`ug<k\ell`$ and $`uM\le u(k+g)\ell+k\ell a\le k\ell L`$, so $`-Y\le p\le1`$.

For $`p\ge0`$ the expression is at most $`1/3`$. If $`p=-\rho<0`$ then $`u<n`$ and $`\ell+a>L-d>L(1-Y)`$. Consequently

```math
\rho\le n/(\beta L)\le(1-\xi)M/[L(\ell+a)]\le(1-\xi)/2.
```

The last inequality gives $`\xi\le1-2\rho`$. The earlier bound $`p\ge-Y`$ also gives $`0<\rho=-p\le Y\le1/3`$. Using both estimates yields $`Y\xi+p^2-p\le(1-2\rho)/3+\rho^2+\rho=1/3+\rho/3+\rho^2\le5/9`$, enough in rows one and two. In row three $`n/(m+g)\le11/89`$, $`\sigma D\le k\ell/(k+\ell)^2`$ and $`g^2<k\ell`$. Hence $`gL/(k\ell)<1+1/\sqrt{\sigma D}<151/50`$. The first formula for $`\beta`$ gives $`\rho\le[n/(m+g)]YgL/(k\ell)<1/8`$. Now $`1/3+1/24+1/64<29/72`$ as required.

Define

```math
P=\beta UL(w^2+MW^2)+Z\left(\frac G2w^2+JWw+\frac{LJ+MG}{2}W^2\right)-\frac{Z}{\beta}GJW^2.
```

Using $`q=-s-Lw-MW`$ gives the exact decomposition

```math
\begin{aligned}
P'&=\beta U s^2-Zse-(Z/\beta)e^2-\mathcal D,\\
\mathcal D&=\beta U(q+MW)^2+\beta L^2[U-Z(p^2-p+Y\xi)]w^2+Z\beta M^2\xi(1-\xi)W^2\ge0.
\end{aligned}
```

In particular $`P\ge0`$. Apply the identity to the auxiliary linear system $`W'=w`$, $`w'=-Lw-MW-s`$, $`e=Gw+JW`$ with input $`s`$ identically zero. Every initial pair tends to the origin and $`P'\le0`$, proving the assertion.

Use $`\mathcal H(X,X_{\ast})=X-X_{\ast}-X_{\ast}\log(X/X_{\ast})`$ and set

```math
\mathcal V=\sigma[\mathcal H(S,\sigma)+\mathcal H(A,A_{\ast})+(\sigma j/\ell)\mathcal H(I,I_{\ast})]+gP.
```

Let $`r=aA/(\ell I)`$, $`T=\sigma jI_{\ast}`$ and $`\Psi=(r-1)(S/(\sigma r)-1)`$. The equilibrium identity gives $`T\le(m+n+F_{\ast})\sigma=g\beta D`$. Differentiating, the terms $`s(F-F_{\ast})`$ from the susceptible and infected entropies cancel. This leaves

```math
-\mathcal V'/g=\beta D s^2/S-(\sigma-ZS)se/S-\beta U s^2+(Z/\beta)e^2-(\sigma T/g)\Psi+\mathcal D.\tag{1}
```

The arithmetic–geometric mean inequality gives $`\Psi\le(1-\sqrt{S/\sigma})^2`$. We will also use $`I\le a/(a+\ell)`$. This region is invariant and reached in finite time since $`I'\le a(1-S)-(a+\ell)I`$ and $`S\ge S_{\min}>0`$ eventually.

## 5. Above the equilibrium susceptible fraction

Suppose $`S>\sigma`$.

Complete the square in $`e`$ in (1). Strict decrease follows if

```math
\mathcal B(S)=4Z[DS(1-S/(\sqrt S+\sqrt\sigma)^2)-US^2]-(\sigma-ZS)^2>0.
```

This function is concave. The derivative of $`S(1-S/(\sqrt S+\sqrt\sigma)^2)`$ is $`(1+3t+t^2)/(1+t)^3`$ with $`t=\sqrt{S/\sigma}`$, decreasing in $`t`$. At $`S=\sigma`$,

```math
\mathcal B(\sigma)/(4Z\sigma)=3D/4-U\sigma-\sigma(1-Z)^2/(4Z)\ge3/8-17/100-1/14>0.
```

At $`S=1`$ we need $`D(1-1/(1+\sqrt\sigma)^2)-U-(\sigma-Z)^2/(4Z)>0`$. This is concave on each row since $`D/(1+\sqrt\sigma)^2=(1-\sqrt\sigma)/(1+\sqrt\sigma)`$ is convex and the last cost is linear or convex. The two endpoint lower bounds in each row are respectively $`(0,0.02000)`$, $`(0.01039,0.02244)`$, $`(0.03904,0.02162)`$. These use the continuous extension at zero and the rational lower bounds $`0.4,0.66708320,0.70710678`$ for the three positive endpoint square roots. Thus positivity holds for every allowed $`\sigma`$.

## 6. Below the equilibrium susceptible fraction

Suppose $`0<S<\sigma`$.

Let $`t=S/\sigma`$, $`h_1=1-t`$, $`H_1=D/\sigma`$, $`\zeta=-e/(\beta D)\le1`$ and $`u_1=1-\zeta`$. Divide (1) by $`\beta D\sigma`$. If $`\zeta\le0`$ the mixed term is nonnegative and the result is at least

```math
h_1^2[1/t-1/(1+\sqrt t)^2-U/H_1]>0
```

since the difference decreases to $`3/4`$ and $`U/H_1\le0.29`$.

For $`0\le\zeta\le1`$, $`R=R_{\ast}u_1-(m/g)\zeta\le Du_1`$. The cap on $`I`$ now gives

```math
r=\frac a\ell\left(\frac{1-S-R}{I}-1\right)\ge1-\frac{a+\ell}{\ell}(S+R)\ge1-t-H_1u_1.
```

If $`\Psi>0`$ we must have $`t<r<1`$, so $`\Psi=(1-r)(1-t/r)\le(t+H_1u_1)h_1`$. This bound is automatic otherwise. Thus $`-\mathcal V'/(g\beta D\sigma)`$ is bounded below by

```math
\mathcal Q=u_1 h_1^2/t-\min\{(1-\sqrt t)^2,(t+H_1u_1)h_1\}-(U/H_1)h_1^2-(1-Z)\zeta h_1+ZH_1\zeta^2.
```

**First row.** Put $`\varphi=t/(1+\sqrt t)^2\le1/4`$. Use the first bound in the minimum and expand

```math
u_1-\varphi=(1-\varphi)u_1^2+(1-2\varphi)u_1\zeta-\varphi\zeta^2.
```

Since $`U/H_1\le0.061`$, $`ZH_1\ge2.94`$ and $`\varphi h_1^2/t\le1`$, we obtain

```math
\begin{aligned}
\mathcal Q&\ge0.75u_1^2h_1^2-0.061h_1^2+1.94\zeta^2-\zeta h_1\\
&\ge0.628(u_1h_1)^2+0.818\zeta^2-\zeta u_1h_1>0.
\end{aligned}
```

Here $`h_1^2\le2(u_1^2h_1^2+\zeta^2)`$, $`\zeta h_1=\zeta u_1h_1+\zeta^2 h_1`$, and $`4(0.628)(0.818)>1`$.

**Other two rows.** Let $`H_m`$ be the minimum of $`H_1`$ on the closed row, $`U_m=U/H_m`$, $`W_m=ZH_m`$. The triples $`(H_m,U_m,W_m)`$ are $`(111/89,1157/4440,3219/4450)`$ and $`(1,29/100,18/25)`$. Use the first bound in the minimum for the first three ranges below.

- For $`1/3\le t<1`$, put $`y_1=\zeta/h_1`$, $`q_1=1/t`$. Then $`\mathcal Q/h_1^2\ge q_1-4/9-U_m-(q_1-Z)y_1+W_m y_1^2`$. For fixed $`y_1`$ this is affine in $`q_1`$. At $`q_1=1,3`$ direct substitution gives $`q_1-4/9-U_m-(q_1-Z)^2/(4W_m)>0`$ in both rows.
- For $`1/4\le t\le1/3`$, we have $`\mathcal Q\ge(4/3)(1-\zeta)-1/4-(9/16)U_m-(3/4)(1-Z)\zeta+0.72\zeta^2`$. The second derivative in $`\zeta`$ is $`1.44>0`$, so the first derivative is increasing. It is still negative at $`\zeta=1`$, where the minimum is attained. Its values are $`997/118400`$ and $`31/320`$.
- For $`t\le1/4`$ and $`\zeta\le0.72`$, completing a square gives $`\mathcal Q/h_1^2\ge0.28/t-1/(1+\sqrt t)^2-U_m-(1-Z)^2/(4W_m)>0`$. The difference of the first two terms decreases to $`28/25-4/9`$ on this range.
- For $`t\le1/4`$ and $`\zeta\ge0.72`$, use the second bound. Since $`Z\zeta^2\ge0.58(0.72)^2>0.28\ge u_1h_1`$, we have $`\mathcal Q\ge u_1h_1^2/t-th_1-U_mh_1^2-(1-Z)\zeta h_1+H_m(Z\zeta^2-u_1h_1)`$. Since $`u_1=1-\zeta`$, the lower bound is a convex quadratic in $`\zeta`$ with second derivative $`2H_m Z=2W_m>0`$. Its first derivative at one is at most $`-(3-H_m+1-Z)3/4+2W_m<0`$. The minimum is thus at one. There the expression is $`(1-U_m)t^2+(2U_m-Z)t+W_m-1+Z-U_m`$, strictly positive since $`4(1-U_m)(W_m-1+Z-U_m)>(2U_m-Z)^2`$ in each row.

## 7. Conclusion and review questions

At $`S=\sigma`$, $`\Psi=-(r-1)^2/r`$. Equality in (1) requires $`e=0`$ and $`r=1`$, giving precisely the endemic state. After entry into the cap on $`I`$, a sublevel of $`\mathcal V`$ within that cap is compact away from the zero faces of $`S,A,I`$ by logarithmic divergence and $`P\ge0`$. It is positively invariant. On the omega-limit set $`\mathcal V`$ is constant, so only the endemic state can remain. This gives convergence in the third regime. Together with sections 1–3 this yields the proposed result for positive rates.

The review priorities are the identity for $`P'`$, the use of the second bound in the low-$`S`$ corner, and the $`B=0`$ and $`M=dL`$ boundaries. All decimal constants above denote exact rationals. The accompanying manuscript includes the nonnegative-rate extension and a strict Lyapunov function obtained by averaging over a fixed future interval. Polynomial expansions, rational comparisons and sampled derivative checks are supplementary. They do not establish the full theorem on their own.

Prepared with OpenAI Codex (GPT-6) for DacSounds. Based on equation (1) and Conjecture 15 in S. Ottaviano, M. Sensi and S. Sottile, *Global stability of SAIRS epidemic models*, Nonlinear Analysis: Real World Applications 65 (2022), 103501. See also [the Left to Solve problem brief](https://lefttosolve.com/biology/p/sairs-global-stability-conjecture/agent.txt).
