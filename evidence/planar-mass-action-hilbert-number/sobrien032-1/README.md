# Nine hyperbolic cycles for one rational trimolecular network

The 30 positive rational rates in `PAIRS` give nine distinct limit cycles in the open positive quadrant. Five attract and four repel. All nine orbits lie in the disk of radius $10^{-7}$ about $(1,1)$. The certified count is nine, giving $W(3)\ge9$.

Run `python3.12 -I run.py`. It uses the standard library and prints `{"interval": ["9", "9"]}` after every inequality passes. Each row of `PAIRS` lists the source, target, forward rate and reverse rate. Each finite decimal string gives the exact rate of a particular directed reaction. The program and the complete reaction table are in [run.py](run.py).

## The network and the section

A reaction from $(a,b)$ to $(p,q)$ with rate $k$ contributes $kx^ay^b(p-a,q-b)$. The checker sums these terms. It checks positivity, the molecularity of every source and product, the 15 reversible pairs and directed reachability from each of the 10 complexes. The graph forms one strongly connected linkage class in $\mathbb W_3$.

Put $z=(x-1)+i(y-1)=r e^{i\phi}$, $\epsilon=10^{-8}$ and $s=r/\epsilon$. The field vanishes at $z=0$. Its linear part is $iz+t(z+\bar z)$, with $t$ recovered from the exact rates. On the section $y=1$, $x=1+\epsilon s$, the nine rational intervals are

$$
 j-10^{-3}\le s\le j+10^{-3},\qquad j=1,\ldots,9.
$$

We prove opposite signs of the first-return displacement at each pair of endpoints and a strict derivative inequality throughout each surrounding band.

## Finite polynomial identities

The program constructs a real polynomial $H=\sum_{d=2}^{22}\sum_{k=0}^d h_{dk}z^k\bar z^{d-k}$. Its coefficients share the denominator $S=10^{224}$. The quadratic part starts from $r^2/2-t(x-1)(y-1)$. Write $V_m$ for the homogeneous degree-$m$ complex field. To choose the higher coefficients, form $R_d=D H_{d-1}[V_2]+D H_{d-2}[V_3]$, omitting nonexistent rows. Rotation differentiates the $k$-th monomial by $i(2k-d)$. For $2k\ne d$, choose the nearest grid coefficient to $iR_{dk}/(2k-d)$. Set the resonant coefficient to zero. The program checks $h_{d,d-k}=\overline{h_{dk}}$ exactly.

For this chosen $H$, the checker expands the **entire Lie derivative** $DH[V]$, including the actual linear field and every term through degree 24. For a monomial $hz^k\bar z^{n-k}$ and a vector-field monomial $vz^j\bar z^{m-j}$, the two contributions have coefficients $khv$ and $(n-k)h\bar v$. Their $z$-indices are $k-1+j$ and $k+m-j$ respectively, and both have degree $n+m-1$. This derivative is exact for the grid-rounded polynomial. It accounts for every error made when choosing its coefficients.

Compare the scaled derivative with the factored polynomial

$$
 G(s,\phi)=\epsilon^{-20} DH[V](\epsilon s e^{i\phi}),\qquad
 P(s)= C s^2\prod_{k=1}^9(s^2-k^2),
$$

where $C=-0.0001325511758276472976615659980867773673380473$ exactly. At each homogeneous degree $d$, scale the derivative coefficients by $\epsilon^{d-20}$ and subtract the coefficients of $P$. A radial term contributes only to the zero angular frequency, $2k=d$. Let $e_d$ be the sum of the absolute real and imaginary parts of these coefficient differences. Since each angular exponential has modulus one, on $0<s\le b$ we have

$$
 |G-P|\le E_b=\sum_d e_d b^d,\qquad
 |G_s-P'|\le D_b=\sum_d d e_d b^{d-1}.
$$

These sums include the nonradial terms, the errors of the radial coefficients and the complete polynomial tail.

## Existence of the first return

For a homogeneous row use $\|A\|=\sum_k(|\Re A_k|+|\Im A_k|)$. Write $h(s,\phi)=H(\epsilon s e^{i\phi})$ and $\Omega=\dot\phi=\Im(V/z)$. On $0<s\le10$, the code checks

$$
 \left|\frac{h_s}{\epsilon^2s}-1\right|<1.686\times10^{-7},\qquad
 |\Omega-1|<2.994\times10^{-7},\qquad |\Omega_s|<2.994\times10^{-8}.
$$

For the first bound subtract $r^2/2$ from $H$ and sum $d\|H_d-(r^2/2)_d\|(10\epsilon)^{d-2}$. For the second, bound $|(V-iz)/z|$ by the norm of its linear remainder plus $\sum_{d=2,3}\|V_d\|(10\epsilon)^{d-1}$. Call this bound $\eta$. Differentiating at fixed angle gives the third bound. The same $\eta$ bounds $|\dot s|/s$, so $|ds/d\phi|\le10\eta/(1-\eta)$. Since $2\pi<7$, the change in $s$ during any part of a turn is below $2.096\times10^{-5}<c=10^{-4}$. Before a possible disk exit the same bound holds, and excludes the exit for the listed initial conditions. Angular speed stays positive. The first return exists, depends smoothly on the initial radius, and stays inside the positive quadrant.

## Displacement signs and hyperbolicity

For each $j$, put $w=10^{-3}$ and use the band $[a,b]=[j-w-c,j+w+c]$. Write $P=(s^2-j^2)B$. All factors of $B=C s^2\prod_{k\ne j}(s^2-k^2)$ keep a fixed sign throughout the band. Products of their minimum and maximum absolute endpoint values give $m\le|B|\le M$. The logarithmic derivative satisfies

$$
 |B'/B|\le K=2/a+\sum_{k\ne j}\frac{2b}{\min(|a^2-k^2|,|b^2-k^2|)}.
$$

An orbit from either endpoint stays within $c$ of that endpoint throughout the turn. In those two collars, $|P|\ge m\min(j^2-(j-w+c)^2,(j+w-c)^2-j^2)>E_b$. The signs are opposite. Thus $H$ increases along one entire endpoint orbit and decreases along the other. Since $H$ strictly increases with $s$ on the return ray, these are the signs of the return displacement. The intermediate value theorem gives a fixed point strictly inside each interval.

Set $A=\max(j^2-a^2,b^2-j^2)$. From $P'=B[2s+(s^2-j^2)B'/B]$, we have $\operatorname{sgn}(B)P'\ge p=m(2a-AK)$. The checker verifies $p>D_b$ and

$$
 (p-D_b)(1-\eta)>(AM+E_b)\sup|\Omega_s|.
$$

Hence $G_s\Omega-G\Omega_s$ has the strict sign of $B$ throughout the band. Use $H$ as radial coordinate and angle as time. The scalar equation $dH/d\phi=\epsilon^{20}G/\Omega$ has a derivative with respect to $H$ of that same sign because $h_s>0$. Its one-turn derivative in the $H$ coordinate is the exponential of the integral of that derivative. It lies strictly between zero and one in odd bands and strictly above one in even bands. Thus each interval contains one simple fixed point. A fixed point returns to its own radius after one turn, so the nine disjoint intervals give nine distinct hyperbolic periodic orbits.

Across the nine bands the ratio of the drift error to the endpoint sign margin is below $9.322\times10^{-5}$. The largest ratio of all derivative error terms to $p$ is below $9.633\times10^{-8}$. These displayed bounds are rounded outward. The checker compares exact integers or fractions before printing the count.

## Origin of the data

Gemini 4 Neon in the Hermes Agent harness supplied the reversible graph, rate family and approximate order-nine focus. Codex independently verified the focus, chose the perturbation, froze the 30 rational rates and constructed the return-map certificate. To find the witness, the coefficients of the factored target specified a half-trace of order $\epsilon^{18}$ and targets for the first eight trace-zero focal values. Rational chord iteration in the eight available parameters produced the reaction table. The checker uses only this folder.
