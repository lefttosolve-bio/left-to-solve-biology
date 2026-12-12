# Every binary itinerary in the Hodgkin–Huxley first return

This supplements the [Python certificate and proof](../../evidence/hodgkin-huxley-fold-of-cycles/bigdog69-lab-3/README.md) on the chaos question of [the Hodgkin–Huxley problem](https://lefttosolve.com/biology/p/hodgkin-huxley-fold-of-cycles). The two results answer different questions. The Python check proves a conjugacy, including hyperbolicity, for a restricted family of paths. Here we obtain **unrestricted coding at every return**, without a claim of uniqueness for each code.

**Proposed theorem.** Set $J_0=7.8575827403$ µA/cm² and $E_L=10.613$ mV in the 1952 space-clamped equations of the README. At every fixed $|J-J_0|\le 10^{-8}$, the first upward return $P$ to $u=4.5$ mV admits a compact invariant set factoring onto the full two-sided binary shift. Both symbols can be followed by either symbol. The time to the next crossing lies strictly between 15 and 17 ms from A and between 17 and 19 ms from B. Thus the symbols can also be recovered solely by comparing return times with 17 ms. These are section crossings, with no claim that they correspond to full action potentials.

Every periodic word has a periodic realization, including a point of every least positive return period. The lower bound on topological entropy is $\log 2$ nats per return. The flow on the lifted compact invariant set has entropy greater than 0.038549 nats per millisecond. These are existence statements for special trajectories of the model. There is no inference here about a chaotic attractor, the basin boundary, or typical trajectories.

**How to check this note.** The argument uses four covering relations in the chart proposed in [Chase Hendrick's numerical investigation](https://github.com/ChaseHendrick/hh-dynamics/blob/7c19e93d2c24bfd289e62b82dcbe0047a17dfe5e/work/chaos/REPORT.md), following [Guckenheimer and Oliva](https://doi.org/10.1137/S1111111101394040). Two complete C++ implementations are supplied for separate review outside the project's Python sandbox. Each uses its own rate enclosures, time remainder argument, treatment of accumulated error and first-hit procedure. They share the equations, chart data, computer arithmetic assumptions and topological deduction. Run the rational geometry check in `chart.py` for either route. The source notice and full Apache 2.0 license in the [README](../../evidence/hodgkin-huxley-fold-of-cycles/bigdog69-lab-3/README.md#source-notice-for-the-return-chart) apply to the adapted chart data here as well.

| Verification | Current half-width around $J_0$ | Method |
|---|---:|---|
| I | $10^{-11}$ | Degree three in the initial parameters, interval current, time Taylor remainder and backward error propagation |
| II | $10^{-8}$ | Degree four including the current, power series tail bounds and a moving error basis |

Each proof can stand alone for its indicated band. Only verification II is used for the outer part of the wider band. Code for both is included literally below. These programs are separate from the 27-edge `run.py` check. The conclusions about chaos require mathematical review even if all checks pass.

## Geometry of the two regions

The upward section is $u=4.5$ mV, with gate vector $x=(m,n,h)$, center current $J_0=7.8575827403$ µA/cm² and leak reversal $10.613$ mV. Following [Hendrick, §5.3](https://github.com/ChaseHendrick/hh-dynamics/blob/7c19e93d2c24bfd289e62b82dcbe0047a17dfe5e/work/chaos/REPORT.md), let $x=x_0+Ec$ and define two chart maps $H_i$, $i=A,B$, by

$$
c=(z_i(s)+w_i(s)\xi,\;-0.002+0.0028s,\;10^{-6}\zeta),
\qquad (\xi,s,\zeta)\in[-1,1]^3.
$$

Write $N_i$ for the image of $H_i$. The origin, basis and polynomials use the exact decimals of [the chart file](https://github.com/ChaseHendrick/hh-dynamics/blob/7c19e93d2c24bfd289e62b82dcbe0047a17dfe5e/work/chaos/data/horseshoe_Jgo.json). The proof works with these definitions regardless of the accuracy of the numerical fit. The chart file's stored integration current and leak potential do not enter these tests.

The function `verify_charts()` works in the rationals. For a degree-at-most-$n$ polynomial with $p(2t-1)=\sum_i a_i t^i$, the degree-$n$ Bernstein controls are $b_k=\sum_{i\le k}a_i\binom{k}{i}/\binom{n}{i}$. Expanding each $t^i$ by multiplying it by $(t+1-t)^{n-i}$ gives the Bernstein identity. The Bernstein basis on $[0,1]$ is nonnegative and sums to one, so these controls bound $p$ over the whole interval $[-1,1]$.

* $\det E\in(-0.067,-0.066)$ and $\|E^{-1}\|_\infty<19$ by the adjugate check. Each $w_i>4.75\cdot10^{-8}$, making the chart inverse explicit and continuous.
* Set $L_i=z_i-w_i$ and $R_i=z_i+w_i$. On the whole interval, $L_B-R_A>3\cdot10^{-6}$ and $|R_A'|<42\cdot10^{-6}$. Thus for $x\in N_A$, $y\in N_B$, with coordinates $c,d$ respectively,

$$
3\cdot10^{-6} < |d_1-c_1|+\frac{42\cdot10^{-6}}{0.0028}|d_2-c_2|
\le 1.015\cdot19\,\|y-x\|_\infty.
$$

Indeed $d_1\ge L_B(s_y)>R_A(s_y)+3\cdot10^{-6}$ while $c_1\le R_A(s_x)$. Hence the compact sets are separated by more than $1.5\cdot10^{-7}$ in the gate maximum norm.

* Both strips fit in $-3.2\cdot10^{-6}<c_1<4.1\cdot10^{-5}$. Applying the affine gate map to this enclosing interval with the full $c_2,c_3$ ranges bounds each gate strictly between zero and one. At $u=4.5$ the voltage derivative is $J+120(110.5)m^3h-36(16.5)n^4+0.3(6.113)$. Monotonicity on the gate box gives $1.203<\dot u<1.352$ on both initial strips even after allowing the wider current half-width.

## From the validated return enclosures to symbolic dynamics

Fix one current in the verified interval. Each calculation verifies the following on **both full closed cubes**, including the boundaries.

1. The first upward return exists, is transverse, and occurs in the time interval in the theorem. There is a strictly rising departure and one transverse downward crossing before that return. Smooth dependence and the implicit function theorem give continuity of the first return and its time. Around any given orbit the crossings persist and the remaining compact flight segments stay away from the section.
2. On the whole source the returned coordinates obey $-0.0048<c'_2<0.0008$ and $|c'_3|<10^{-6}$. In particular $s'=(c'_2+0.002)/0.0028$ and $\zeta'=10^6c'_3$ are strictly internal.
3. The two faces $\xi=\pm1$ go strictly to opposite horizontal sides of **both** targets, to the left of every $L_j$ and right of every $R_j$, respectively, with the roles interchanged on B. Put $\sigma_A=1$ and $\sigma_B=-1$. The programs check bounds beyond the entire horizontal range, so no monotonicity assumption on a face or in the interior is needed.

Here is a direct argument by Brouwer's fixed point theorem. See also [Zgliczyński and Gidea](https://ww2.ii.uj.edu.pl/~zgliczyn/papers/wts/cov.pdf) for the general covering method.

Take any cyclic word $i_0,\ldots,i_{k-1}$ and independent chart points $q_r=(\xi_r,s_r,\zeta_r)$ per letter. Read indices cyclically. Write $c'_{1,r},s'_r,\zeta'_r$ for the returned coordinates of $P(H_{i_r}(q_r))$. Set

$$
D_r=c'_{1,r}-z_{i_{r+1}}(s'_r)-w_{i_{r+1}}(s'_r)\xi_{r+1}.
$$

On the product of the $k$ cubes define a continuous self-map by taking the new stable coordinates at position $r+1$ to be $s'_r,\zeta'_r$, and the new horizontal coordinate at $r$ to be the projection of $\xi_r-\sigma_{i_r}D_r$ onto $[-1,1]$. Every coordinate gets exactly one update even for $k=1$. At a Brouwer fixed point, no horizontal coordinate is at an endpoint. At the left endpoint the strict face inequality gives $\sigma_{i_r}D_r<0$, so the update increases that coordinate. At the right endpoint it decreases. Hence $D_r=0$ for every $r$. The fixed point equations are precisely the matching conditions for a cyclic orbit. A primitive word gives least return period $k$ because the boxes are disjoint. Use $A^{k-1}B$ for each $k$.

For any prescribed bi-infinite word repeat its finite central windows periodically. Compactness and a diagonal subsequence give a full orbit with that itinerary, since the return equation and membership in closed regions pass to the limit. Let $\Lambda$ consist of points on all such full orbits in the union of the regions. It is compact by the same argument and $P(\Lambda)=\Lambda$. The first return is injective there. By flow uniqueness two predecessors would lie on one trajectory and the earlier would have an intervening upward crossing. Thus $P|_\Lambda$ is a homeomorphism. Coding by region membership is continuous by separation and maps onto the full shift. The check of membership in the README additionally places its hyperbolic subsystem inside $\Lambda$ on the common parameter range.

Choose one point for each binary word of length $n$. There are $2^n$ such words and two different ones separate by more than $1.5\cdot10^{-7}$ in gate maximum norm at some iterate before $n$. This gives the return entropy bound. Distinct trajectories might carry the same code. No uniform hyperbolicity is asserted for all of $\Lambda$.

### Counting distinct periodic orbits

Write $p_n$ for the number of binary words with primitive period $n$ among words of length $n$, when repeated. Sorting all words by primitive period gives $p_n=2^n-\sum_{d\mid n,\ d<n}p_d$. Each primitive cycle has $n$ distinct choices of starting point, so at least $p_n/n$ distinct orbits have least return period $n$. Two inequivalent codes cannot be on the same closed flow orbit because the first upward crossings list every such section hit in order.

| Least return period | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 12 | 20 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Minimum number of orbits | 2 | 1 | 2 | 3 | 6 | 9 | 18 | 30 | 335 | 52,377 |

In particular the bound through period eight sums to 71, the number of primitive symbolic cycles in Hendrick's numerical search. This proves existence by code, without identifying any particular floating-point approximation as the corresponding orbit. The same argument applies at arbitrary periods.

### Time-one map

Lift $\Lambda$ by filling in the arcs up to each next return, giving a compact invariant flow set. Assign costs 17 and 19 to A and B. Let $s_*>0$ solve $e^{-17s_*}+e^{-19s_*}=1$. This solution exceeds 0.038549. Indeed at the latter rational value the sum of the two Taylor polynomials through degree nine exceeds one and both are lower bounds by Taylor's theorem.

For horizon $T>0$ take the finite words that first reach total cost at least $T$ with their last symbol. They are prefix-free, exhaustive for one-sided paths, and have probabilities at most $e^{-s_*T}$ for the independent symbol probabilities $e^{-17s_*},e^{-19s_*}$. Thus there are at least $e^{s_*T}$ such words. Choose one realizing trajectory for each, starting on the section. Any two have a first differing symbol whose preceding common prefix costs less than $T$. Both trajectories reach this differing section index before $T$.

There is a uniform $0<b<5$ ms such that in the interval $[-b,b]$ about any hit the voltage increases strictly, with a uniform positive lower bound on its derivative, and the gate vector moves less than one third of the separation bound. This follows from compactness and transversality. At the two offsets voltage lies on opposite sides of the section with uniform margins. Two section trajectories sufficiently close throughout $[0,T+b]$ must therefore have matching positive hits to within $b$ for hits by time $T$. Indeed each such hit forces a nearby upward hit of the other by continuity of both voltage and its derivative. Pairings are unique and ordered by the 15 ms minimum spacing. If both $k$th hits are by $T$, the first $k$ hits on either side have ordered partners, so the $k$th partner index is at least $k$ in each direction. This places the two $k$th hits within $b$ of each other. Their states then differ by less than the separation bound. The initial hits already have matching times. This contradicts different symbols at the first differing index.

By uniform continuity of the flow over $[0,1]$ on the lifted compact set, sufficiently close states at integer times through $\lceil T+b\rceil$ would give the required continuous-time closeness. Thus these trajectories are separated for the time-one map at a fixed scale. The bound of $s_*$ nats per millisecond follows by letting $T$ increase.

## Verification I. Cubic models and propagation of correlated errors

This check uses the input band $|J-7.8575827403|\le10^{-11}$ at the stated leak potential. It partitions two initial coordinates, always retaining the whole third coordinate. The program propagates the entire gate box to the next upward section crossing. No guessed point orbit or derivative of a numerical fit enters the covering tests.

### Reproduction

Use a fresh directory and save the two code blocks below as `chart.py` and `cover.cpp`. Use Python 3.12 and GNU C++17 on x86-64 Linux with IEEE round-to-nearest arithmetic, binary64 double, 64-bit significand extended precision long double, default gradual underflow and floating point exceptions masked. I used GCC 14.2.0. Compile without reassociation, contraction or fast math. The Python step runs the rational geometry checks, verifies conversion of the chart data and its inverse, and creates `chart.h`. No external data files are required.

```sh
python3 -I chart.py
g++ -O3 -std=c++17 -ffp-contract=off -fno-fast-math -fopenmp -march=native cover.cpp -o cover
OMP_NUM_THREADS=3 ./cover
```

Require exit 0, both aggregate lines with zero failures and area 1073741824, and the final PASS line. Different thread counts only permute partial log lines. The validation conditions are tested internally before printing. Decimal summaries in the log are rounded diagnostics.

### Arithmetic

A scalar ball `B` represents $c+[-r,r]$. `W` serves the same purpose in extended precision for setup. A `T` is a polynomial in three normalized parameters with total degree at most three, plus four linear terms in normalized error coordinates, plus an interval of radius $r$. Every independent variable has absolute value at most one. Ranging by summing absolute coefficients always suffices. The linear error coordinates can be correlated as described below. An enclosing interval already allows parameter-dependent errors.

* For exact inputs $a,b$ with ball errors $r,s$, bound the product error by $|a|s+r(|b|+s)$. For an inverse use $|1/a|r/(|a|-r)$ after checking $|a|>r$. Negation is exact. For polynomial products the same ball rule applies with coefficient sums for magnitudes. All discarded products of nonconstant terms are added in absolute value. `bsum` in the degree-$d$ block contains all terms of the right operand of degree greater than $3-d$, plus the noise terms. All products of left noise with nonconstant terms are discarded too.
* Unit roundoff is $2^{-53}$ for double and at most $2^{-64}$ for the setup type. The arithmetic charges $1.2\cdot10^{-16}$ or $10^{-19}$, respectively, times the magnitude of a rounded center for one operation. This exceeds unit roundoff divided by one minus unit roundoff. `up` pads each small scalar radius calculation by more than 16 double units of roundoff before the final rounding. Its inputs use fewer than ten operations along any chain of nonnegative terms, including the divisor gap for a reciprocal. `W` uses a relative pad of $10^{-17}$. Decimal constants use a relative allowance of $3\cdot10^{-16}$ via `lit`, also sufficient for the correctly rounded quotient of an exact binary step by a small integer. The direct drive radius $1.001\cdot10^{-11}$ covers the stated band plus rounding of 11.0414827403. The generated chart entries instead use exact rational comparisons to the hexadecimal literals emitted.
* For addition, subtraction or scaling of 24 coefficients, sum the absolute rounded coefficients and charge the same $1.2\cdot10^{-16}$ factor. The relative summation error below $3\cdot10^{-15}$ fits in the slack of that factor. A product coefficient has at most eight contributing pairs for degree three in three variables, or two for a noise term. The constant uses a single product. The code charges all nonconstant input products with $24\cdot1.2\cdot10^{-16}$ times their absolute mass, covering products and sums even with cancellation. The usual bound $ku/(1-ku)$ for $k$ rounding stages with unit roundoff $u$ suffices. For the larger positive sums in ranging, scaling by a ball, and multiplication, the relative pads $10^{-13}$ and $2\cdot10^{-13}$ cover fewer than 150 operations per term.
* These arguments concern the specified build. The implementation also pads by tiny absolute quantities and rejects underflow, overflow, invalid and divide-by-zero flags during setup and every accepted integration. It checks finiteness of ranges. Strict comparisons of rounded endpoints against an exactly representable threshold are sound by monotonicity of rounding. Non-dyadic decimal thresholds in the final inequalities are tightened by more than their rounding error. Failed attempts give no evidence and must be replaced by a complete partition.

### Controlling the six rate functions

`init` tabulates the two quantities $\alpha_g,\alpha_g+\beta_g$ for each gate, expanded in $d=(u-U)/16$ at 257 centers $U=-10,-9.875,\ldots,22$. For an exponential with argument $x+bd$ the degree-$j$ coefficient is $b^j/j!$ times $\sum_i x^i/i!$. For the integral $L$ defined in the README the summands acquire a divisor $i+j+1$. Each center satisfies $|x|<5$. After $i=75$ both sums have absolute remainder at most $2\cdot5^{76}/76!<10^{-52}$ before the factor. A reciprocal series uses its constant inverse followed by the convolution identity for product one. In particular the removable singularities cause no division by zero.

All six functions are holomorphic and bounded by 64 on the complex unit disk in $d$, including its boundary. In the two $L$ arguments $\Re z\ge-2.8$, $|\Im z|\le1.6$. Rotating the integral by $-\Im z/2$ gives real part at least $\cos(0.8)e^{-2.8}$. For $1+e^z$ the same rotation gives at least $\cos(0.8)$. Thus $|1/L|<40$ and $|1/(1+e^z)|<1.5$. Also $4e^{26/18}<21$ bounds the largest of the remaining exponential rates. These estimates use $e<3$ and $\cos(0.8)\ge0.68$. Cauchy's coefficient estimate gives the common bound 64.

At each step `rates` proves a bound $|d|\le r<0.14$. To shift coefficient $k$ to the actual starting voltage, sum the binomial expansion through shift order $H$. The first omitted term is bounded by $64\binom{k+H+1}{k}r^{H+1}$. The ratio of successive majorants is at most $r(k+H+2)/(H+2)$, checked below 0.49 with room to use 0.5. This gives the factor 128. The binomials through order 36 are exact binary integers, and the short power recurrence is padded by $10^{-13}$ in this tail. This supplies interval enclosures, including for voltage ranges in the step remainder check.

### Each time step and the error coordinates

For fixed step length $h$ chosen by the program, use normalized time $t\in[0,1]$. `Tay` applies the ODE by convolution. Coefficient $k+1$ is $h/(k+1)$ times the right-hand side at degree $k$. Powers of the voltage increment divided by 16 start at time degree one per factor. A trial tube contains the range of the degree-16 polynomial plus a positive padding per coordinate. The recurrence repeated with scalar balls at arbitrary states in this tube bounds the scaled degree-17 coefficient there. Its absolute value must be strictly less than the padding. Taylor's theorem up to any hypothetical first exit and boundedness of the field therefore validate the full step. The endpoint adds this coefficient interval and interior evaluation multiplies it by $t^{17}$. Different components can have different Taylor remainder points.

Keep the initial parameter polynomials through the whole flight. After each step the remaining error obeys an inclusion $e_{k+1}=M_k e_k+v_k$ with $|v_k|\le r_k$ componentwise. This starts at $e_0=0$. Suppose $|e_{k,j}|\le R_j$. The input linear coordinates are $e_{k,j}/R_j$. For output coefficient $a$, `project` stores the rounded $a/R_j$ and charges $2\cdot10^{-16}|a|$ to the radius, or stores zero and charges $|a|$ if $R_j\le10^{-90}$. This gives one row of $M_k$ and the new independent error radius. The initial chart errors enter in the same manner.

`cost` bounds a row applied to any such error. Work backwards, adding $\sum_i|l_i|r_{k,i}$ and replacing the row by $lM_k$. In each column charge the four-term dot product error to the previous bound $R_j$, using $10^{-15}$ times the sum of absolute products plus an absolute pad. This covers the product and summation errors since $4u/(1-4u)<5\cdot10^{-16}$. Fewer than 1200 lines each contribute eight nonnegative terms, so the relative pad $10^{-11}$ covers the accumulated sum. The coordinate rows give the next $R_j$. The same evaluation for a final linear combination keeps correlations through every step. All error bounds apply to every initial parameter triple.

### The first hit and partition

The departure step is strictly rising. Until an endpoint is strictly below the section, every subsequent step whose tube can meet the section must be strictly falling. Once below, each step either stays below, is strictly falling, or is strictly rising. A rising step ending strictly below cannot hit. The first remaining possible upward step must pass the following test. No numerical estimate used to choose the step length is assumed accurate.

Let $t$ be any trial polynomial produced by the ten iterations of `hit`, with its radius reset to zero. The tests require both its range and the interval

$$
t-\rho/V,\qquad \rho=u(t)-4.5,\qquad V=h\dot u(\text{tube})>0
$$

to lie strictly inside $(0,1)$. For each parameter point the bounds imply opposite signs at the step endpoints by the mean value theorem. For example a positive residual is smaller than $t\inf V$, so the left endpoint lies below. A negative residual gives the analogous right endpoint test. This proves a unique hit. Its correction from the trial time is enclosed by $-\rho/V$. For any gate coordinate in the inverse chart add the product of this correction and the corresponding interval derivative over the tube. The elapsed times are accumulated in balls. The whole hitting step must lie inside the indicated time band.

Variable `s` is the vertical parameter and `x` the horizontal one, in units of $1/32768$. The outer loop covers each of the 16 bands per source exactly once, then enumerates adjacent closed patches covering that band. A failed patch is bisected with integer half-widths, or the verification fails. Each half-width to be bisected is an even integer and a power of two in grid units. Full coverage is also checked by summing products of half-widths, recovering $32768^2$ for each source. Both stable inequalities are checked for every accepted patch, and the relevant horizontal inequality for every patch touching an exit face. Source B exchanges the signs.

### Aggregate diagnostic output from verification I

```text
side 0 s [-32768,32768] leaves 301 splits 5 fails 0 steps 78038 area 1073741824 c2 [-0.001979942112774, 0.0002274434640235] abs3 9.004314953723e-07 low -5.818207282437e-05 high 5.915032841435e-05
side 1 s [-32768,32768] leaves 515 splits 3 fails 0 steps 148601 area 1073741824 c2 [-0.004335304132041,-0.002853649263621] abs3 9.818770226069e-07 low -6.632047100385e-05 high 4.276932228504e-05
PASS both source charts, full cubes and faces
```

### `chart.py`

```python
def verify_charts():
    """Exact static checks for the two HH section regions. Return rational chart data."""
    from fractions import Fraction as Q
    from math import comb
    import json

    # Chase Hendrick, hh-dynamics, Copyright 2026, Apache-2.0. See README for NOTICE and license.
    # Subset of work/chaos/data/horseshoe_Jgo.json, commit 7c19e93d2c24bfd289e62b82dcbe0047a17dfe5e.
    # SHA256 of the full source file: c7404054f7f83f96ceba2dfe281196ae2d3ed8c03859b1a245f48c998c4ffbda
    # Use A, E and the two polynomial chart definitions only. No sampled returns enter.
    d = json.loads("""{
      "A": [
        0.08508337679997968,
        0.37698374722391487,
        0.43727280151327774
      ],
      "E": [
        [
          -0.03471111563696471,
          0.017288667914616557,
          0.9972341638577219
        ],
        [
          -0.19172658145319724,
          0.12514163129176065,
          0.06653703415285836
        ],
        [
          -0.9808343674726676,
          0.9919882429138841,
          -0.03311865820246419
        ]
      ],
      "hsets": [
        {
          "name": "N_A",
          "c2_range": [
            -0.0048,
            0.0008
          ],
          "r3": 1e-06,
          "z_coeffs_in_s": [
            5.835445253503095e-06,
            -1.645657236275609e-05,
            1.1784435295728329e-05,
            -3.0212264358436116e-07,
            8.133111471922402e-08,
            -4.327616250486811e-10,
            -1.4293962429941098e-08,
            -5.377319542431261e-08,
            4.269050323074407e-08
          ],
          "w_coeffs_in_s": [
            2.5e-06
          ],
          "s": "(c2 - -0.002)/0.0028"
        },
        {
          "name": "N_B",
          "c2_range": [
            -0.0048,
            0.0008
          ],
          "r3": 1e-06,
          "z_coeffs_in_s": [
            2.341853944412306e-05,
            -4.337233511389157e-06,
            1.2736080237999294e-05,
            -5.070230774168565e-08,
            -7.473377941296209e-08,
            3.1221604187533014e-10,
            1.4296017451670677e-08,
            5.3773201025085406e-08,
            -4.269048964468951e-08
          ],
          "w_coeffs_in_s": [
            1.0325612255568681e-07,
            -9.139630431196906e-08,
            5.601463354360232e-08,
            -3.580016461401824e-08,
            2.324104496720695e-08,
            -1.084526549273834e-10,
            -4.2884362077108405e-09,
            -1.6131986306516422e-08,
            1.280710817589424e-08
          ],
          "s": "(c2 - -0.002)/0.0028"
        }
      ]
    }""", parse_float=Q)

    def need(cond, label):
        if not cond:
            raise ArithmeticError(label)

    def bounds(p):
        # Bernstein controls for p(2t-1), t in [0,1]. Ascending input powers.
        n = len(p)-1
        a = [2**i * sum(p[j] * comb(j,i) * (-1)**(j-i) for j in range(i,n+1))
             for i in range(n+1)]
        b = [sum(a[i] * Q(comb(k,i),comb(n,i)) for i in range(k+1))
             for k in range(n+1)]
        return min(b), max(b)

    def add(p,q,sign=1):
        return [x+sign*y for x,y in zip(p+[0]*max(len(q)-len(p),0),
                                         q+[0]*max(len(p)-len(q),0),strict=True)]

    E = d["E"]
    (a,b,c),(f,g,h),(k,l,m) = E
    adj = [[g*m-h*l,c*l-b*m,b*h-c*g],
           [h*k-f*m,a*m-c*k,c*f-a*h],
           [f*l-g*k,b*k-a*l,a*g-b*f]]
    det = sum(row[0]*x for row,x in zip(adj,E[0],strict=True))
    need(Q("-.067") < det < Q("-.066"), "chart determinant")
    for i,row in enumerate(adj):
        for j,col in enumerate(zip(*E,strict=True)):
            need(sum(x*y for x,y in zip(row,col,strict=True)) == det*(i==j), "adjugate")
        need(sum(map(abs,row)) < 19*abs(det), "inverse norm")

    left,right = [],[]
    for i,r in enumerate(d["hsets"]):
        need(r["name"]==("N_A","N_B")[i], "chart label")
        need(r["c2_range"]==[Q("-.0048"),Q(".0008")] and r["r3"]==Q("1e-6"),
             "stable coordinates")
        z,w = r["z_coeffs_in_s"],r["w_coeffs_in_s"]
        u,v = bounds(w)
        need(Q("4.75e-8") < u <= v <= Q("2.5e-6"), "width")
        left.append(add(z,w,-1))
        right.append(add(z,w))
    need(bounds(add(left[1],right[0],-1))[0] > Q("3e-6"), "horizontal gap")
    da = [i*x for i,x in enumerate(right[0])][1:]
    need(max(map(abs,bounds(da))) < Q("42e-6"), "right edge slope")
    need(Q("1.5e-7") * 19 * (1+Q("42e-6")/Q(".0028")) < Q("3e-6"), "separation")

    lo,hi = Q("-3.2e-6"),Q("4.1e-5")
    need(lo < bounds(left[0])[0] and bounds(right[1])[1] < hi, "horizontal range")
    # An enclosing rectangular prism in c coordinates covers both regions.
    box = [(lo,hi),(Q("-.0048"),Q(".0008")),(Q("-1e-6"),Q("1e-6"))]
    gates = []
    for origin,row in zip(d["A"],E,strict=True):
        L,H = [origin+sum(f(x*a,x*b) for x,(a,b) in zip(row,box,strict=True))
               for f in (min,max)]
        need(0 < L < H < 1, "gate interval")
        gates.append((L,H))
    (m,M),(n,N),(h,H) = gates

    def voltage_rate(m,n,h):
        return (Q("7.8575827403") + 120*m**3*h*Q("110.5") - 36*n**4*Q("16.5")
                + Q(".3")*Q("6.113"))

    need(Q("1.203")+Q("1e-8") < voltage_rate(m,N,h) <= voltage_rate(M,n,H) < Q("1.352")-Q("1e-8"),
         "initial upward crossings")
    print("PASS static charts: widths > 4.75e-8, gate separation > 1.5e-7, 1.203 < du/dt < 1.352")
    return d


from fractions import Fraction as F
from pathlib import Path
d=verify_charts()
def det(m):
 if len(m)==1:return m[0][0]
 return sum((-1)**k*v*det([r[:k]+r[k+1:] for r in m[1:]]) for k,v in enumerate(m[0]))
def inv(m):
 return [[(-1)**(i+j)*det([r[:i]+r[i+1:] for k,r in enumerate(m) if k!=j])/det(m) for j in range(3)] for i in range(3)]
def arr(a):
 if isinstance(a,list):return '{'+','.join(map(arr,a))+'}'
 c=float(a)
 r=abs(c)*3e-16
 if F.from_float(r)<abs(F.from_float(c)-F(a)):
  raise ArithmeticError("conversion")
 return 'B('+c.hex()+','+r.hex()+')'
lines=[]
for name,a in [('A[3]',d['A']),('E[3][3]',d['E']),('I[3][3]',inv(d['E'])),('z[2][9]',[h['z_coeffs_in_s'] for h in d['hsets']]),('w[2][9]',[h['w_coeffs_in_s'] for h in d['hsets']])]:
 lines.append('const B '+name+'='+arr(a)+';')

Path('chart.h').write_text('\n'.join(lines)+'\n')
```

### `cover.cpp`

```cpp
// Rigorous Taylor transport for the HH Poincare map at |J-7.8575827403|<=1e-11 and E_l=10.613.
// Compile using g++ -std=c++17 -O3 -ffp-contract=off (no fast-math).
#include <cstdio>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <algorithm>
#include <array>
#include <vector>
#include <exception>
#include <limits>
#include <cfenv>
using namespace std;
using std::abs;
#ifdef __FAST_MATH__
#error unsafe
#endif
struct Error{const char* reason;};
constexpr int bad=FE_UNDERFLOW|FE_OVERFLOW|FE_INVALID|FE_DIVBYZERO;
inline void must(bool a,const char*s){if(!a)throw Error{s};}
const double tiny=1e-100;
inline double up(double x){return x*1.000000000000002+tiny;}
struct B{
 double c,r;
 B(double c_=0,double r_=0):c(c_),r(r_){}
 double norm()const{return abs(c)+r;}
 double sup()const{return up(norm());}
 double lo()const{return c-r;}
 double hi()const{return c+r;}
 void ok()const{must(isfinite(norm()) && r>=0 && norm()<1e60,"invalid interval");}
};
B lit(double x){return B(x,abs(x)*3e-16+tiny);}
inline B operator+(B a,B b){double c=a.c+b.c;return B(c,up(a.r+b.r+1.2e-16*abs(c)));}
inline B operator-(B a){return B(-a.c,a.r);}
inline B operator-(B a,B b){return a+(-b);}
inline B operator*(B a,B b){double c=a.c*b.c;return B(c,up(abs(a.c)*b.r+a.r*b.norm()+1.2e-16*abs(c)));}
inline B operator*(B a,double b){double c=a.c*b;return B(c,up(a.r*abs(b)+1.2e-16*abs(c)));}
inline B inv(B x){must(abs(x.c)>x.r,"inv");double c=1/x.c;return B(c,up((x.r/(abs(x.c)-x.r)+1.2e-16)*abs(c)));}
inline B operator/(B a,B b){return a*inv(b);}
#include "chart.h"
#ifndef ORDER
#define ORDER 16
#endif
#ifndef DEG
#define DEG 3
#endif
static_assert(ORDER==16 && DEG==3);
constexpr int N=ORDER, D=DEG, M=N+20;
constexpr int P(int d){return (d+1)*(d+2)*(d+3)/6;}
constexpr int K=P(D);
constexpr int offset(int d){return d==0?0:P(d-1);}
constexpr int index(int i,int j,int k){return offset(i+j+k)+(j+k)*(j+k+1)/2+k;}
static_assert(index(1,0,0)==1&&index(0,1,0)==2&&index(0,0,1)==3);
struct T{
 double c[K+4],r;
 T():c{},r(0){}
 explicit T(double a):c{a},r(0){}
 explicit T(B a):c{a.c},r(a.r){}
 double norm()const{double v=r;for(int i=0;i<K+4;i++)v+=abs(c[i]);return v;}
 B range()const{double v=r;for(int i=1;i<K+4;i++)v+=abs(c[i]);B a(c[0],v*(1+1e-13)+tiny);a.ok();return a;}
 double mid()const{return c[0];}
};
inline T operator+(const T&a,const T&b){
 T v; double s=0;for(int i=0;i<K+4;i++){v.c[i]=a.c[i]+b.c[i];s+=abs(v.c[i]);}
 v.r=up(a.r+b.r+1.2e-16*s);return v;}
inline T operator-(const T&a,const T&b){
 T v; double s=0;for(int i=0;i<K+4;i++){v.c[i]=a.c[i]-b.c[i];s+=abs(v.c[i]);}
 v.r=up(a.r+b.r+1.2e-16*s);return v;}
inline T operator*(const T&a,double b){
 T v;double s=0;for(int i=0;i<K+4;i++){v.c[i]=a.c[i]*b;s+=abs(v.c[i]);}
 v.r=up(a.r*abs(b)+1.2e-16*s);return v;}
inline T operator*(const T&a,B b){
 T v;double s=0;for(int i=0;i<K+4;i++){v.c[i]=a.c[i]*b.c;s+=abs(a.c[i]);}
 v.r=(a.r*b.norm()+s*(b.r+1.2e-16*abs(b.c)))*(1+1e-13)+tiny;return v;}
inline T operator*(const T&a,const T&b){
 T v;
 for(int i=0;i<K+4;i++)v.c[i]=a.c[i]*b.c[0];
 for(int i=1;i<K+4;i++)v.c[i]+=b.c[i]*a.c[0];
 for(int i=0;i<D;i++)for(int j=0;j<D-i;j++)for(int k=0;k<D-i-j;k++){
  int d=i+j+k;if(!d)continue;
  for(int u=0;u<=D-d;u++)for(int t=0;t<=D-d-u;t++)for(int l=0;l<=D-d-u-t;l++){
   if(u+t+l)v.c[index(i+u,j+t,k+l)]+=a.c[index(i,j,k)]*b.c[index(u,t,l)];
  }
 }
 double high=0, s=0,sa=0,sb=0;
 for(int i=K;i<K+4;i++){sa+=abs(a.c[i]);sb+=abs(b.c[i]);}
 double bsum=sb;
 for(int d=1;d<=D;d++){
  double x=0;for(int j=offset(d);j<P(d);j++)x+=abs(a.c[j]);
  for(int j=offset(D+1-d);j<P(D+1-d);j++)bsum+=abs(b.c[j]);
  high+=x*bsum;s+=x;
 }
 high+=sa*bsum;
 double a0=abs(a.c[0]), b0=abs(b.c[0]);
 double an=s+sa,bn=bsum;
 double rounded=1.2e-16*(a0*b0)+(K+4)*1.2e-16*(an*(bn+b0)+a0*bn);
 v.r=(high+a.r*(b0+bn+b.r)+(an+a0)*b.r+rounded)*(1+2e-13)+tiny;
 return v;
}
B range(B v){v.ok();return v;}
B range(const T&v){return v.range();}
using V=array<B,4>;
using X=array<T,4>;
// Precompute jets of the six voltage rates about centers every 1/8 mV.
// The input variable is (u-u_center)/16. No division through removable poles.
constexpr int L=75;
struct W{
 long double c,r;
 W(long double u=0,long double v=0):c(u),r(v){}
};
W operator+(W a,W b){long double c=a.c+b.c;return W(c,(a.r+b.r+1e-19L*abs(c))*(1+1e-17L)+1e-240L);}
W operator-(W a){return W(-a.c,a.r);}
W operator*(W a,W b){long double c=a.c*b.c;return W(c,(a.r*abs(b.c)+b.r*(abs(a.c)+a.r)+1e-19L*abs(c))*(1+1e-17L)+1e-240L);}
W recip(W a){must(abs(a.c)>a.r,"rate inv");auto c=1/a.c;return W(c,(a.r/(abs(a.c)-a.r)+1e-19L)*abs(c)*(1+1e-17L)+1e-240L);}
B cv(W v){return B((double)v.c,up(double(v.r+1.2e-16L*abs(v.c))));}
using Ws=array<W,M+1>;
using Table=array<array<B,M+1>,6>;
Table table[257]; // -10 to 22
double binom[M+1][M+1];
Ws series(W x,W slope,bool isE,bool plus,bool inverse){
 must(abs(x.c)+x.r<5,"series arg");
 Ws g;W a[L+1];a[0]=W(1);
 for(int i=1;i<=L;i++)a[i]=a[i-1]*x*recip(W(i));
 W f(1);
 for(int j=0;j<=M;j++){
  W t(0,1e-52L); // 2*5^76/76! < 1e-52
  for(int i=L;i>=0;i--)t=t+(isE?a[i]*recip(W(i+j+1)):a[i]);
  g[j]=f*t;
  f=f*slope*recip(W(j+1));
 }
 if(plus)g[0]=g[0]+W(1);
 if(!inverse)return g;
 Ws h;h[0]=recip(g[0]);
 for(int j=1;j<=M;j++){W t;for(int k=1;k<=j;k++)t=t+g[k]*h[j-k];h[j]=(-t)*h[0];}
 return h;
}
void init(){
 must(fegetround()==FE_TONEAREST&&numeric_limits<double>::is_iec559&&numeric_limits<long double>::digits>=64,"floating point");
 for(int n=0;n<=M;n++){binom[n][0]=binom[n][n]=1;for(int j=1;j<n;j++)binom[n][j]=binom[n-1][j]+binom[n-1][j-1];}
 for(int i=0;i<=256;i++){
  W U(i*0.125L-10),b=recip(W(10)),q=W(-16)*b;
  Ws am=series((W(25)+(-U))*b,q,true,false,true),an=series((W(10)+(-U))*b,q,true,false,true),
  bh=series((W(30)+(-U))*b,q,false,true,true);
  auto ex=[&](int n){return series((-U)*recip(W(n)),W(-16)*recip(W(n)),false,false,false);};
  Ws bm=ex(18),bn=ex(80),ah=ex(20);
  for(int j=0;j<=M;j++){
   W z[6]={am[j],am[j]+W(4)*bm[j],b*an[j],b*an[j]+W(.125L)*bn[j],W(7)*recip(W(100))*ah[j],W(7)*recip(W(100))*ah[j]+bh[j]};
   for(int f=0;f<6;f++)table[i][f][j]=cv(z[f]);
  }
 }
}
template<class S,int O> void rates(const S& u,S (&g)[6][O]){
 B U=range(u);
 must(abs(U.c)<64,"center");
 int i=lround((U.c+10)*8);must(0<=i&&i<=256,"mesh");
 S d=(u-S(i*.125-10))*.0625;
 B dd=range(d);
 double r=max(1e-10,dd.sup());must(r<.14,"recentring");
 constexpr bool tm=is_same_v<S,T>;
 int H=tm?10:18;
 if constexpr(tm){if(r>.02)H=14;}
 S p[21];p[0]=S(1);p[1]=d;
 for(int k=2;k<=H;k++)p[k]=p[k-1]*d;
 double tail=128;
 for(int k=0;k<=H;k++)tail*=r;
 for(int k=0;k<O;k++){
  must(k+H+1<=M && (k+H+2)*r<.49*(H+2),"tail");
  for(int f=0;f<6;f++){
   S s(table[i][f][k]);
   for(int j=1;j<=H;j++)s=s+p[j]*(table[i][f][k+j]*binom[k+j][k]);
   s.r=up(s.r+tail*binom[k+H+1][k]*(1+1e-13)+tiny);
   g[f][k]=s;
  }
 }
}
template<class S,int O> struct Tay{
 S a[4][O+1];
 Tay(const array<S,4>&x,double h){
  S g[6][O];rates(x[0],g);
  S pw[O][O],r[6][O],m2[O],m3[O],m3h[O],n2[O],n4[O],us[O],ub[O];
  auto &u=a[0],&m=a[1],&n=a[2],&y=a[3];
  for(int i=0;i<4;i++)a[i][0]=x[i];
  auto cv=[](S*a,S*b,int k){S s=a[0]*b[k];for(int j=1;j<=k;j++)s=s+a[j]*b[k-j];return s;};
  for(int k=0;k<O;k++){
   if(k){
    pw[1][k]=u[k]*.0625;
    for(int j=2;j<=k;j++){
     S s=pw[1][1]*pw[j-1][k-1];
     for(int l=2;l<=k-j+1;l++)s=s+pw[1][l]*pw[j-1][k-l];
     pw[j][k]=s;
    }
   }
   for(int f=0;f<6;f++){
    if(!k)r[f][k]=g[f][0];
    else{S s=pw[1][k]*g[f][1]; for(int j=2;j<=k;j++)s=s+pw[j][k]*g[f][j];r[f][k]=s;}
   }
   m2[k]=cv(m,m,k);m3[k]=cv(m2,m,k);m3h[k]=cv(m3,y,k);
   n2[k]=cv(n,n,k);n4[k]=cv(n2,n2,k);
   us[k]=k?u[k]:u[k]-S(115);ub[k]=k?u[k]:u[k]+S(12);
   S v=cv(m3h,us,k)*(-120)-cv(n4,ub,k)*36-u[k]*lit(.3);
   if(!k)v=v+S(B(11.0414827403,1.001e-11));
   B q=lit(h/(k+1));
   u[k+1]=v*q;m[k+1]=(r[0][k]-cv(r[1],m,k))*q;n[k+1]=(r[2][k]-cv(r[3],n,k))*q;y[k+1]=(r[4][k]-cv(r[5],y,k))*q;
  }
 }
};
// Track e_j = M_j e_{j-1} + v_j with |v_j|<=r_j. Re-evaluate a linear functional
// of the errors backward. Charge every dot product rounding to the earlier component bounds.
struct Zono{
 struct Line{double a[4][4],r[4],R[4];};
 vector<Line> lines;
 double cost(double row[4]) const{
  double s=0;
  for(int k=(int)lines.size()-1;k>=0;k--){
   auto &m=lines[k];double v[4]={},w[4]={};
   for(int i=0;i<4;i++){
    s+=abs(row[i])*m.r[i];
    for(int j=0;j<4;j++){double x=row[i]*m.a[i][j];v[j]+=x;w[j]+=abs(x);}
   }
   for(int j=0;j<4;j++){s+=(1e-15*w[j]+tiny)*m.R[j];row[j]=v[j];}
  }
  must(s>=0&&s<1e70&&lines.size()<1200,"zono");
  return s*(1+1e-11)+1e-98;
 }
 double R[4]={};
 double project(const T& t,double row[4])const{
  double s=t.r;
  for(int j=0;j<4;j++){
   double a=t.c[K+j];
   row[j]=R[j]>1e-90?a/R[j]:0;
   s+=(R[j]>1e-90?2e-16:1)*abs(a);
  }
  return up(s);
 }
 B image(const T& t)const{
  double v[4];double a=project(t,v);a+=cost(v);
  for(int j=1;j<K;j++)a+=abs(t.c[j]);
  B b(t.c[0],a*(1+1e-13)+tiny);b.ok();return b;
 }
 void push(X& x){
  Line l;
  for(int i=0;i<4;i++){l.r[i]=project(x[i],l.a[i]);l.R[i]=R[i];}
  lines.push_back(l);
  for(int i=0;i<4;i++){
   double v[4]={};v[i]=1;R[i]=cost(v);must(R[i]<1e20,"R cap");
   x[i].r=0;
   for(int j=0;j<4;j++)x[i].c[K+j]=i==j?R[i]:0;
  }
 }
};
struct Patch{
 int side;
 double s,ds,x,dx,z0,dz;
 X initial()const{
  T v(s),y(x),e(z0);v.c[1]=ds;y.c[2]=dx;e.c[3]=dz;
  auto poly=[&](const B* q){T w(q[8]);for(int j=7;j>=0;j--)w=w*v+T(q[j]);return w;};
  T a=poly(z[side])+y*poly(w[side]);
  T b=v*lit(.0028)-T(lit(.002)),c=e*lit(.000001);
  X start;start[0]=T(4.5);
  for(int j=0;j<3;j++)start[j+1]=T(A[j])+a*E[j][0]+b*E[j][1]+c*E[j][2];
  return start;
 }
};
struct Step{
 Tay<T,N> tr;
 V tube,rem,vel;
 double h;
 Step(const X& x,double h_):tr(x,h_),h(h_){
  double rad[4];
  for(int i=0;i<4;i++){
   B q=range(tr.a[i][0]);
   for(int j=1;j<=N;j++)q=q+range(tr.a[i][j])*B(.5,.5);
   q.ok();
   rad[i]=1e-8+.008*q.r;
   tube[i]=B(q.c,up(q.r+rad[i]));
  }
  Tay<B,N+1> bound(tube,h_);
  for(int i=0;i<4;i++){
   vel[i]=bound.a[i][1];vel[i].ok();
   rem[i]=bound.a[i][N+1];rem[i].ok();must(rem[i].sup()<rad[i],"tube");
  }
 }
 X end()const{
  X v;
  for(int i=0;i<4;i++){
   T x(rem[i]);for(int k=N;k>=0;k--)x=x+tr.a[i][k];v[i]=x;
  }
  return v;
 }
 T at(int i,const T& t)const{
  T x(rem[i]);for(int k=N;k>=0;k--)x=x*t+tr.a[i][k];return x;
 }
 // Choose an approximate crossing in the parameter algebra. Check that it is
 // within the step. Use the first-order mean value theorem for the residual.
 V hit(const Zono& g,bool debug)const{
  must(vel[0].lo()>0,"hit monotone");
  T t(.5);
  double hmid=0;
  for(int l=0;l<10;l++){
   T v=at(0,t)-T(4.5);
   hmid=0;
   for(int k=N;k>0;k--)hmid=t.c[0]*hmid+k*tr.a[0][k].c[0];
   t=t-v*(1/hmid);t.r=0;
  }
  B trange=g.image(t);
  if(debug)fprintf(stderr," root %.6g + %.6g",trange.c,trange.r);
  must(trange.lo()>0&&trange.hi()<1,"hit time");
  T ru=at(0,t)-T(4.5);
  B rho=g.image(ru);
  B tt=trange-rho/vel[0];
  must(tt.lo()>0&&tt.hi()<1,"no root guaranteed");
  V y;T val[3];
  for(int j=0;j<3;j++)val[j]=at(j+1,t)-T(A[j]);
  for(int i=0;i<3;i++){
   T a; B b;
   for(int j=0;j<3;j++){a=a+val[j]*I[i][j];b=b+vel[j+1]*I[i][j];}
   y[i+1]=g.image(a)-rho*b/vel[0];y[i+1].ok();
  }
  y[0]=tt;
  if(debug)fprintf(stderr," Ures %.3g ",rho.sup());
  return y;
 }
};
struct Stats{int n=0;double maxr[4]={};double tail[4]={};};
double H=0.0625;
V run(Patch p,bool debug,Stats& q){
 X x=p.initial(); Zono g; g.push(x);
 int phase=0; B elapsed;
 for(int n=0;n<700;n++){
  double h=H;
  B u=x[0].range();
  // If the midpoint would hit the section in less than a step, aim for a centered landing.
  if(phase==2&&u.c>3.92&&x[1].c[0]<.1){
   double m=x[1].c[0],y=x[2].c[0],b=x[3].c[0];
   double du=11.0414827403-120*m*m*m*b*(u.c-115)-36*y*y*y*y*(u.c+12)-.3*u.c;
   double target=(4.5-u.c)/du;
   if(target<.181&&target>.103)h=target-.082;
   if(target<=.103)h=.170;
  }
  must(h>0&&h<.19,"step");
  Step st(x,h);q.n++;
  auto y=st.end();
  auto end=y[0].range();
  for(int j=0;j<4;j++){
   q.maxr[j]=max(q.maxr[j],g.R[j]);q.tail[j]=max(q.tail[j],st.rem[j].sup());}
  if(debug&&(n%20==0||u.c>4&&u.c<5)){
   fprintf(stderr,"%3d ph%d U %8.5g+%.3g m %.6g+%.3g r=%g %g %g %g rem=%g\n",n,phase,u.c,u.r,x[1].c[0],x[1].range().r,g.R[0],g.R[1],g.R[2],g.R[3],st.rem[0].sup());
  }
  if(phase==0){
   must(st.vel[0].lo()>0&&end.lo()>4.5,"departure");phase=1;
  }else if(phase==1){
   if(st.tube[0].lo()<=4.5) {must(st.vel[0].hi()<0,"down");if(end.hi()<4.5)phase=2;}
  }else if(st.tube[0].hi()>=4.5&&st.vel[0].hi()>=0){
   must(st.vel[0].lo()>0,"up");
   if(end.hi()>=4.5){
    must(elapsed.lo()>(p.side?17:15) && (elapsed+B(h)).hi()<(p.side?19:17),"time");
    return st.hit(g,debug);
   }
  }
  elapsed=elapsed+B(h);x=y;g.push(x);
 }
 throw Error{"return"};
}
#include <omp.h>
using U64=unsigned long long;
constexpr int ticks=32768;
struct Result{
 int leaves=0,fails=0,splits=0;
 U64 steps=0,area=0;
 double min2=10,max2=-10,abs3=0,low=-10,high=10;
 void add(Result r){
  leaves+=r.leaves;fails+=r.fails;splits+=r.splits;steps+=r.steps;area+=r.area;
  min2=min(min2,r.min2);max2=max(max2,r.max2);abs3=max(abs3,r.abs3);low=max(low,r.low);high=min(high,r.high);
 }
};
Result verify(int b,int s,int ds,int x,int dx,int dep=0){
 Patch p{b,double(s)/ticks,double(ds)/ticks,double(x)/ticks,double(dx)/ticks,0.,1.};
 Result res;
 Stats q;
 bool left=x-dx==-ticks,right=x+dx==ticks;
 bool neg=(b?right:left),pos=(b?left:right);
 try{
  must(fegetround()==FE_TONEAREST && !feclearexcept(FE_ALL_EXCEPT),"fenv");
  V v=run(p,false,q);
  must(v[2].lo()>-.004799999999&&v[2].hi()<.000799999999,"stable");
  must(v[3].sup()<.00000099999999,"thin");
  if(neg){must(v[1].hi()<-3.200001e-6,"low");res.low=v[1].hi();}
  if(pos){must(v[1].lo()>4.1000001e-5,"high");res.high=v[1].lo();}
  must(!fetestexcept(bad),"float");
  res.leaves=1;res.steps=q.n;res.area=(U64)ds*dx;
  res.min2=v[2].lo();res.max2=v[2].hi();res.abs3=v[3].sup();
  return res;
 }catch(Error e){
  if(strcmp(e.reason,"float")==0||dep>=10||ds<2||dx<2){
   fprintf(stderr,"FAIL %d %d %d %d %d %s\n",b,s,ds,x,dx,e.reason);
   res.fails=1;return res;
  }
  bool hor=strcmp(e.reason,"high")==0||strcmp(e.reason,"low")==0;
  int shift=((b==1&&s>-ticks/2)||(!b&&s>0))?2:1;
  if(hor)shift=1;
  res=Result{};res.splits++;
  if(ds*shift>=dx){
   int r=ds/2;res.add(verify(b,s-r,r,x,dx,dep+1));res.add(verify(b,s+r,r,x,dx,dep+1));
  }else{
   int r=dx/2;res.add(verify(b,s,ds,x-r,r,dep+1));res.add(verify(b,s,ds,x+r,r,dep+1));
  }
  return res;
 }
}
void logrow(int b,int lo,int hi,Result r){
 printf("side %d s [%d,%d] leaves %d splits %d fails %d steps %llu area %llu c2 [% .13g,% .13g] abs3 %.13g low %.13g high %.13g\n",b,lo,hi,r.leaves,r.splits,r.fails,r.steps,r.area,r.min2,r.max2,r.abs3,r.low,r.high);fflush(stdout);
}
int main(){
 must(!feclearexcept(FE_ALL_EXCEPT),"fenv");
 init();must(!fetestexcept(bad),"float init");
 Result all[2];
 // 16 exact equal s bands per source, subdivided further within each band
 #pragma omp parallel for schedule(dynamic,1)
 for(int k=0;k<32;k++){
  int b=1-k%2;
  int l=k/2;
  int i=(l%2==0?15-l/2:l/2);
  int a=-ticks+i*(ticks/8);
  int ds=(b||i<7)?ticks/32:ticks/16;
  int dx=(b||i<7)?ticks/16:ticks/8;
  Result r;
  for(int s=a+ds;s<a+ticks/8;s+=ds*2)
   for(int x=-ticks+dx;x<ticks;x+=dx*2)r.add(verify(b,s,ds,x,dx));
  #pragma omp critical
  {logrow(b,a,a+ticks/8,r);all[b].add(r);}
 }
 for(int b:{0,1}){
  logrow(b,-ticks,ticks,all[b]);
  must(all[b].area==U64(ticks)*ticks&&!all[b].fails,"incomplete");
 }
 puts("PASS both source charts, full cubes and faces");
}
```

## Verification II. Quartic models in the initial point and drive

For every **constant** drive

$$
D_0=J+0.3 E_l=11.0414827403+10^{-8}\lambda,\qquad |\lambda|\leq 1,
$$

this separate checker verifies all four relations on the same two closed sets.
At $E_l=10.613$ this includes the full closed interval
$7.8575827303\le J\le 7.8575827503$.
Time itself distinguishes the two source symbols, with $15<T_A<17$ and
$17<T_B<19$ ms, for every point of the respective sets.
The argument is computer assisted and uses the arithmetic assumptions below.

### Coordinates and inequalities

Use $\eta=s$ for the initial vertical coordinate of the chart. The section is $u=4.5$ with increasing $u$. Write $x=(m,n,h)=A+Ec$.
The vector field implemented by `Series::build` and `solve` is

$$
\begin{aligned}
u'&=D_0-0.3u+120m^3h(115-u)-36n^4(u+12),\\
m'&=(1-m)\psi(2.5-0.1u)-4m e^{-u/18},\\
n'&=0.1(1-n)\psi(1-0.1u)-0.125n e^{-u/80},\\
h'&=0.07(1-h)e^{-u/20}-h/(1+e^{3-0.1u}),
\end{aligned}
$$

where $\psi(v)=v/(e^v-1)$, extended by $\psi(0)=1$.
For each chart $i=A,B$ use the full closed unit cube and

$$
c=(z_i(\eta)+w_i(\eta)\xi,\ 0.0028\eta-0.002,\ 10^{-6}\zeta).
$$

The generator includes the exact decimal $A,E,z_i,w_i$ from
[Chase Hendrick's chart file](https://github.com/ChaseHendrick/hh-dynamics/blob/7c19e93d2c24bfd289e62b82dcbe0047a17dfe5e/work/chaos/data/horseshoe_Jgo.json).
It checks the inverse matrix over the rationals. The coefficient lists start
at degree zero. The proof uses no claims about the quality of the fit,
eigenvalues, or locations of periodic points. On 256 closed, equal, adjacent
$\eta$ intervals, `charts()` verifies

$$
w_A,w_B>0,\quad z_A+w_A<z_B-w_B,\quad
-4\cdot10^{-6}<z_i-w_i\le z_i+w_i<4.2\cdot10^{-5}.
$$

For **every** point of both charts the return satisfies
$-0.0048<c_2'<0.0008$ and $|c_3'|<10^{-6}$.
The two faces $A\colon\xi=-1$ and $B\colon\xi=1$ have
$c_1'<-4\cdot10^{-6}$.
The other two exit faces have $c_1'>4.2\cdot10^{-5}$.
Thus the stable coordinates are strictly interior for either target and
the exit coordinates strictly straddle **both** targets, in the required
orientations. These are the inequalities needed in the topological argument.

### Taylor models in the initial point and drive

For a box normalize $\eta,\xi,\zeta$ by its center and radii. Zero radius
fixes a face. The fourth variable $\lambda$ always covers $[-1,1]$.
A `TM` encloses a scalar as a degree-four polynomial in these four variables
(70 monomials), plus four linear terms in shared auxiliary variables of
absolute value at most one, plus a scalar error of absolute value at most
`r`. The polynomial variables persist throughout the orbit. In particular,
the *same* fourth variable occurs at every step, added in the constant
term in **time** of $u'$. Absolute coefficient sums plus error bound values
on the whole cube.

Multiplication retains the polynomial convolution through total degree four
and the auxiliary terms times the opposite constant. Write $A_i,B_i$ for
the two degree-$i$ coefficient sums, $a,b$ for the respective auxiliary
sums, and $n_A=a+\sum_{i=1}^4 A_i$, similarly for $n_B$. Discarded products
are bounded by

$$
a n_B+\sum_{i=1}^4 A_i\left(b+\sum_{j>4-i} B_j\right)
+r_A(B_0+n_B+r_B)+r_B(A_0+n_A).
$$

For division choose a tentative polynomial plus auxiliary terms $v$.
Use the resulting residual bound $\|x-yv\|/\inf|y|$ as the error, requiring
a positive denominator. The method for choosing $v$ need not converge.
For the exponential write $x=c+z$ with $c$ the stored constant, $|c|\le5$,
and $R=\|z\|<0.3$. Multiply the scalar exponential enclosure by the degree
12 Taylor sum in $z$ with additional radius $2R^{13}/13!$.

### Proof of convergence for each time step

Use physical step $d=1/8$ ms and normalized time $|s|\le1$, in either direction.
Set $P=17$. For fixed initial variables, auxiliary variables and admissible
errors, take the formal time series of the ODE. The first $P$ coefficients
of each node of the field expression tree are enclosed by the preceding
arithmetic using Cauchy products, the quotient identity, the exponential
recurrence, and $X_{k+1}=d F_k/(k+1)$ for the state and its field.
The following tail test proves these series really give the solution.

For each node $x$, let $M_{x,k}$ bound the absolute value of coefficient
$k<P$ and let $R_x$ bound the sum of absolute values from $P$ through
**any given finite cutoff** $K\ge P-1$. Define

$$
S_x(j)=R_x+\sum_{k=j}^{P-1} M_{x,k},\qquad
H_x(j)=R_x+\sum_{k=j}^{P-1}(k/P)M_{x,k}.
$$

Given candidate tail bounds for the four state variables, `check` propagates
the following bounds through the tree at that same cutoff. Linear combinations
use the triangle inequality. For $v=xy$, take

$$
R_v=R_x S_y(0)+\sum_{k=0}^{P-1}M_{x,k} S_y(P-k).
$$

For $v=x/y$, move the constant denominator times the high coefficients of
$v$ to the left in $yv=x$. Terms involving a high coefficient of $v$
and a positive degree of $y$ contribute at most $R_v S_y(1)$, giving

$$
R_v=\frac{R_x+\sum_{k=0}^{P-1} M_{v,k} S_y(P-k)}
{\inf|y_0|-S_y(1)}.
$$

For $v=\exp x$, the recurrence $n v_n=\sum_{j=1}^n j x_j v_{n-j}$
gives, since $j/n\le\min(1,j/P)$ when $n\ge P$,

$$
R_v=\frac{\sum_{k=0}^{P-1} M_{v,k} H_x(P-k)}{1-H_x(1)}.
$$

Both denominators must pass a strict positive lower bound test.
In both estimates one may first put the actual *finite* high sum on both
sides and then divide. There is no assumption that an infinite tail is
finite.

Near the removable singularity the `PSI` node uses the polynomial
$Q(v)=1-v/2+\sum_{j=1}^8 B_{2j} v^{2j}/(2j)!$ with the displayed rational
coefficients in the code. It requires $S_v(0)<0.6$.
Here is an elementary remainder check. Let $D(v)=(e^v-1)/v$ extended
by $1$ at the origin, $D_{18}$ its polynomial through degree 18, and
use the weighted absolute coefficient norm at radius $r=3/5$.
The omitted norm is bounded by $2r^{19}/20!$ by a geometric sum.
The generator checks by rational arithmetic that
$\|D-1\|<0.371$ and $\|1-QD\|<1.20\cdot10^{-18}$
using this bound and the explicit product $QD_{18}$. The geometric
series for $1/D$ gives $\|1/D-Q\|<2\cdot10^{-18}$.
By submultiplicativity the same estimate holds for the absolute sum of
the omitted time coefficients after substitution of any argument of norm
at most $0.6$, including an argument truncated at any cutoff.
Each low coefficient gets $8\cdot10^{-18}$
extra radius, as does the entire high sum. For a low coefficient of order
$k$ one needs the argument only through order $k$, already bounded at
that stage of the recurrence. The final checked norm also dominates
every such partial norm. Elsewhere the direct quotient is validated.

Start at $K=P-1$ with empty state tails. If the proposed state bounds hold
through $K$, the above estimates hold for the field through $K$.
For each component the test requires

$$
(d/P)S_{F_i}(P-1)<R_{X_i}.
$$

The integrated series therefore satisfies the proposed bounds through
$K+1$. Induction and monotone limits give absolute summability, uniformly
bounded for all admissible data. Evaluating the convergent series and
integrating termwise on $[-1,1]$ gives the ODE solution by uniqueness.
The code evaluates it at $1$, at a predicted time in the interval, or bounds
a whole step by the zeroth coefficient enlarged by $S(1)$.

### Controlling accumulated errors

After each step scale voltage by $1/64$ and collect the four auxiliary
columns into $V$. The residual vector lies in a coordinate box of scaled
radii $r$. A numerical Gram-Schmidt procedure merely proposes a square
matrix $Q$. Treat its entries as exact binary numbers. The checked
entry bounds $|Q_{ij}|\le2$ and computed Gram matrix deviation below
$10^{-12}$ entrywise imply $\|Q^TQ-I\|_\infty<5\cdot10^{-12}$.
Indeed the absolute error of a length-four dot product is at most
$2\cdot10^{-15}$ times its absolute product sum, plus negligible
underflow. Enclose $Q^T(Ve+\delta)$ componentwise by

$$
b_j=\sum_k |(Q^TV)_{jk}|+\sum_i |Q_{ij}|r_i,\qquad
\|e\|_\infty\le1,\quad |\delta_i|\le r_i .
$$

Include the dot product error explicitly. By the Neumann series
$\|(Q^TQ)^{-1}-I\|_\infty<10^{-11}$. Thus new columns
$Q_{:j}(b_j+10^{-11}\max b)$ suffice. Undo scaling, enclose the
rounding error in the new columns and retain all primary polynomial
coefficients unchanged. The new auxiliary variables may depend on
all the previous variables, which is allowed by the enclosure.

### First return and its projection

The departure steps have strictly positive velocity until an endpoint
is strictly above the section. Before reaching an endpoint strictly
below, each slab is entirely above, strictly descending, or rising from
strictly above. Thus any hit there is transverse and downward. Starting
below, each subsequent slab is entirely below or descending until a
possible upward crossing, after which `last` requires *all* remaining
slabs to have strictly positive velocity.

At the final center time $t$, choose a tentative normalized time model
$p$ by nine corrections. The trial corrections need no error guarantee.
The final model must satisfy $\|p\|<1$. Recompute the residual
$g=4.5-u(t+dp)$, take a positive lower bound $m$ for velocity over the
whole signed step, and set $\epsilon=\|g\|/m$. The check
$\|p\|+\epsilon/d<1$ proves a unique hit within physical time
$\epsilon$ of $t+dp$ by monotonicity. A negative offset is allowed.
The backward part agrees with the preceding step by uniqueness, and
the preceding exclusions or the contiguous increasing slabs ensure
this hit is the first upward return. The code encloses $t+dp$ enlarged
by $\epsilon$ and tests the two claimed time bands.

For chart component $C_j=(E^{-1}(x-A))_j$ and derivative
$G_j=(E^{-1}x')_j$, choose any fixed binary number $q$ near the ratio
of $G_j$ to $u'$. Integrating $G_j-q u'$ between the predicted and
true times gives the enclosure

$$
C_j(T)\in C_j(t+dp)+qg+
[-\epsilon,\epsilon]\,\sup_{|s|\le1}|G_j(t+ds)-q u'(t+ds)|.
$$

This retains cancellation between time and state errors.
In the checker `clean()` drops error only for trial models verified
by residuals, or to represent the exact starting voltage $4.5$.

### Rounding contract and error budgets

The reference run uses Linux x86-64, GCC 14.2, binary64 rounded to
nearest with gradual underflow, correctly rounded decimal literals and
basic arithmetic, and extended precision `long double` with at least 64
significand bits. Compile without contraction, reassociation or fast
math. The checker requires round-to-nearest and rejects invalid,
overflow and division-by-zero exceptions. It uses no library
transcendentals for bounds. The square root helps choose $Q$ and has
no role in validating it.

* Write $u_*=2^{-53}$. For positive magnitudes `up` inflates by
  $1+10^{-9}$ and adds $10^{-260}$. For lower estimates `down`
  subtracts $10^{-9}$ times the absolute value and $10^{-260}$.
  In a nonnegative sum of products or quotients the relative loss
  on any path of $n$ operations is bounded by $nu_* /(1-nu_*)$
  apart from underflow. Between outward pads even 1000 roundings
  is an overestimate. The longest sums are over 74 coefficients,
  17 time indices, or their grouped positive subtotals. The same pad
  covers the final rounded subtraction in a lower bound, where the
  operands have already been bounded in the requisite directions.
  Signed polynomial arithmetic has its *own* absolute error terms below.
* Constants get radius $3\cdot10^{-16}$ times their magnitude.
  The generator verifies the relative error of each emitted chart
  number including $E^{-1}$ against $u_*$ exactly. Each scalar
  multiplier in the field or Taylor formulas is a literal or a single
  division of exactly representable numbers. In particular the large
  integer in the last coefficient of $Q$ is exactly representable.
  A scalar product includes $4\cdot10^{-16}$ times the sum of
  absolute rounded coefficients, covering both the multiplier
  conversion and the multiplication. Propagation of the input radius
  also has the outward pad. The separate $10^{-8}$ drive coefficient
  gets $10^{-23}$ absolute error.
* For sums and differences use $1.5\cdot10^{-16}$ times the sum
  of absolute **results**, since a rounded addition has relative error
  at most $u_* /(1-u_*)$ measured against its result. The same rule
  covers the single product for the constant coefficient. For all
  nonconstant products allow
  $10^{-14}(A_0 n_B+B_0 n_A+n_A n_B)$ in addition to the truncation
  error. Each retained coefficient sums at most 16 products, checked by
  the generator. Even 32 roundings per dot product need less than
  $4\cdot10^{-15}$ times the corresponding absolute product sum.
  Replacing a scaled auxiliary column by its rounded entries adds
  $2\cdot10^{-16}$ times their absolute sum per state component.
* Under gradual underflow one can add $2^{-1074}$ absolute error per
  basic binary64 operation to the relative model. The floor
  $10^{-260}$ covers these terms. In particular the convolution
  multiplies before summing, the roundoff allowance for the constant
  uses the **already multiplied** coefficient, scale changes are
  powers of two of magnitude at most 64, and division in the tail
  estimates uses denominators greater than $10^{-20}$.
  Thus tiny lost products in these sums have at most a single such
  division before padding. Positive sums of binary64 magnitudes require
  no absolute error when subnormal, since subnormal sums are exact.
* For the scalar exponential evaluate the positive Taylor polynomial
  through degree 48 at $|c|$ by Horner's rule in extended precision,
  reciprocating for $c<0$. Its truncation error is at most
  $e^5 5^{49}/49!<5\cdot10^{-27}$. Fewer than 150 extended
  roundings on positive expressions, the possible reciprocal, and
  conversion to binary64 are covered by the relative radius
  $2\cdot10^{-15}$.

### Exhaustion of the cubes and reproduction

The initial closed boxes for $A$ form a $16\times8$ grid in
$(\eta,\xi)$ and 16 strips in $\eta$ on each exit face. For $B$ these
counts are $32\times16$ and 32 respectively. All leave $\zeta$ and
$\lambda$ unrestricted. Where a test does not succeed the checker
bisects $\eta$ or $\xi$ and requires both children to succeed. Centers
and radii are exact dyadics throughout. A failure at depth eight or a
missing part of the verification prevents a successful exit.

Save the two source blocks below as `tm_gen.py` and `tm_verify.cpp`
in the same directory. The sole generated file is `tm_model.h`.
Use Python 3 with assertions enabled. The generator checks the header
digest. Optionally pass it the original `horseshoe_Jgo.json` as its
one argument to check the input digest and the extracted data too.
Neither a download nor prior numerical integration is needed for replay.

```sh
set -eu
python3 tm_gen.py > tm_model.h
g++ -std=c++17 -Wall -Wextra -O3 -march=native -ffp-contract=off -fno-fast-math tm_verify.cpp -o tm_verify
./tm_verify
```

The printed extrema are rounded diagnostics. The proof uses the strict
comparisons in the program. Side 0 is $A$, side 1 is $B$.
Face 0 denotes the whole closed cube, faces $-1,+1$ hold $\xi$ fixed.
The step count includes all accepted leaves and excludes failed parents.

#### Reference run

```text
side=0 face=-1 boxes=16 c1=[-0.0001306236077,-7.246733963e-05] c2=[-0.001597533656,0.0002158697768] maxc3=3.926980612e-07 T=[15.734279,16.404491]
side=0 face=0 boxes=159 c1=[-0.0001653697018,0.0001481218862] c2=[-0.00199249198,0.0002276048435] maxc3=9.688539029e-07 T=[15.733943,16.795285]
side=0 face=1 boxes=18 c1=[5.446286424e-05,0.0001453652901] c2=[-0.001997941635,0.0002273062953] maxc3=7.435106472e-07 T=[15.821671,16.795399]
side=1 face=-1 boxes=33 c1=[4.477810962e-05,0.0001273045798] c2=[-0.003679045131,-0.002854713678] maxc3=1.234370521e-07 T=[17.36225,18.348917]
side=1 face=0 boxes=537 c1=[-0.0002312969667,0.0001410867571] c2=[-0.004393055278,-0.002811269532] maxc3=9.765047753e-07 T=[17.361298,18.658297]
side=1 face=1 boxes=32 c1=[-0.0001954758823,-4.618601742e-05] c2=[-0.004375261098,-0.003373844182] maxc3=4.712791318e-07 T=[17.668827,18.65886]
initial=736 attempts=854 leaves=795 steps=112687 fails=0 PASS
```

#### `tm_gen.py`

```python
#!/usr/bin/env python3
"""Produce tm_model.h, optionally checking the pinned source file first.
Chart data adapted from Chase Hendrick, copyright 2026, Apache 2.0.
Extract A, E and hsets, invert E exactly and generate C++ arithmetic.
"""
from fractions import Fraction
from hashlib import sha256
from pathlib import Path
import contextlib, io, json, sys

# Values here are exact decimal rationals including exponents.
q=json.loads(r'''{"A":[0.08508337679997968,0.37698374722391487,0.43727280151327774 ],
"E":[[-0.03471111563696471,0.017288667914616557,0.9972341638577219],[-0.19172658145319724,0.12514163129176065,0.06653703415285836],[-0.9808343674726676,0.9919882429138841,-0.03311865820246419] ],
"hsets":[{"name":"N_A","c2_range":[-0.0048,0.0008 ],
"r3":1e-06,"z_coeffs_in_s":[5.835445253503095e-06,-1.645657236275609e-05,1.1784435295728329e-05,-3.0212264358436116e-07,8.133111471922402e-08,-4.327616250486811e-10,-1.4293962429941098e-08,-5.377319542431261e-08,4.269050323074407e-08 ],
"w_coeffs_in_s":[2.5e-06 ],
"s":"(c2 - -0.002)/0.0028"},{"name":"N_B","c2_range":[-0.0048,0.0008 ],
"r3":1e-06,"z_coeffs_in_s":[2.341853944412306e-05,-4.337233511389157e-06,1.2736080237999294e-05,-5.070230774168565e-08,-7.473377941296209e-08,3.1221604187533014e-10,1.4296017451670677e-08,5.3773201025085406e-08,-4.269048964468951e-08 ],
"w_coeffs_in_s":[1.0325612255568681e-07,-9.139630431196906e-08,5.601463354360232e-08,-3.580016461401824e-08,2.324104496720695e-08,-1.084526549273834e-10,-4.2884362077108405e-09,-1.6131986306516422e-08,1.280710817589424e-08 ],
"s":"(c2 - -0.002)/0.0028"}]}''',parse_float=Fraction)
if len(sys.argv)==2:
    data=Path(sys.argv[1]).read_bytes()
    assert sha256(data).hexdigest()=="c7404054f7f83f96ceba2dfe281196ae2d3ed8c03859b1a245f48c998c4ffbda"
    raw=json.loads(data,parse_float=Fraction)
    assert all(v==raw[k] for k,v in q.items())
elif len(sys.argv)!=1:
    raise SystemExit("python3 tm_gen.py [horseshoe_Jgo.json] > tm_model.h")
assert [a["name"] for a in q["hsets"]]==["N_A","N_B"]
assert all(a["c2_range"]==[Fraction("-0.0048"),Fraction("0.0008")] and
           a["r3"]==Fraction("1e-6") for a in q["hsets"])
A,E=q['A'],q['E']

def inv(M):
    a=[r+[Fraction(int(i==j)) for i in range(3)] for j,r in enumerate(M)]
    for k in range(3):
        a[k]=[x/a[k][k] for x in a[k]]
        for i in range(3):
            if i!=k:
                a[i]=[x-a[i][k]*y for x,y in zip(a[i],a[k])]
    return [r[3:] for r in a]

def emit(x):
    if isinstance(x,list):
        return '{'+','.join(map(emit,x))+'}'
    assert abs(Fraction(float(x))-x)<=abs(x)*Fraction(1,2**53)
    return repr(float(x))

J=inv(E)
assert all(sum(E[i][k]*J[k][j] for k in range(3))==int(i==j)
           for i in range(3) for j in range(3))
# Independently bound the psi approximation by exact rational arithmetic.
from math import factorial
F=Fraction
r=F(3,5)
D18=[F(1,factorial(k+1)) for k in range(19)]
Q=[F(0)]*17
Q[0],Q[1]=F(1),F(-1,2)
Q[2::2]=[F(1,12),F(-1,720),F(1,30240),F(-1,1209600),F(1,47900160),
         F(-691,1307674368000),F(1,74724249600),F(-3617,10670622842880000)]
res=[F(1)]+[F(0)]*34
for i,a in enumerate(Q):
    for j,b in enumerate(D18):
        res[i+j]-=a*b
def norm(p):
    return sum(abs(c)*r**i for i,c in enumerate(p))
tail=2*r**19/factorial(20)
assert norm(D18)-1+tail<F('.371') and norm(Q)<F('1.34')
assert norm(res)+norm(Q)*tail<F('1.20e-18')
assert F('1.20e-18')/(1-F('.371'))<F('2e-18')

D=4
L=[(i-j,k,j-k-l,l) for i in range(D+1) for j in range(i+1)
   for k in range(j,-1,-1) for l in range(j-k+1)]
assert len(set(L))==len(L)==70
assert L[1:5]==[(1,0,0,0),(0,1,0,0),(0,0,1,0),(0,0,0,1)]
with contextlib.redirect_stdout(io.StringIO()) as stream:
    print('constexpr double Ax[3]=',emit(A),', E[3][3]=',emit(E),', I[3][3]=',emit(J),';')
    for name in 'zw':
        print('constexpr double '+name+'p[2][9]=',emit([a[name+'_coeffs_in_s'] for a in q['hsets']]),';')
    offsets=[sum(1 for a in L if sum(a)<k) for k in range(D+2)]
    print('constexpr int D=',D,',N=',len(L),',nr[D+2]=',emit(offsets).replace('.0',''),';')
    print('inline void mulpoly(double * __restrict__ r,const double *a,const double *b){')
    for m,p in enumerate(L):
        t=['a[%d]*b[%d]'%(i,j) for i,b in enumerate(L) for j,c in enumerate(L)
           if tuple(x+y for x,y in zip(b,c))==p]
        assert len(t)<=16
        print('r[%d]='%m+'+'.join(t)+';')
    print('}')
header=stream.getvalue().encode('ascii')
assert sha256(header).hexdigest()=="1ac975b973eda03e17eb97137c05ab20773bf8a7dc94c656cfae3ce0c5d3aa24"
sys.stdout.buffer.write(header)
```

#### `tm_verify.cpp`

```cpp
/* C++17 validated Poincare return enclosures. Compile g++ -std=c++17 -O3 -march=native -ffp-contract=off -fno-fast-math
 * Models are finite jets in normalized initial parameters plus four linear noise columns and an l1 remainder.
 */
#include <cstdio>
#include <cfloat>
#include <cmath>
#include <algorithm>
#include <limits>
#include <fenv.h>
#include "tm_model.h"
#ifdef __FAST_MATH__
#error Unsafe compiler settings
#endif
using namespace std;
static_assert(numeric_limits<double>::is_iec559 && D==4 && N==70 && numeric_limits<double>::digits==53 && FLT_EVAL_METHOD==0);
constexpr double TIP=1.000000001, SMALL=1.e-260;
constexpr int L=N+4;
struct fail{const char* what;};
inline void req(bool b,const char*s="failed"){if(!b)throw fail{s};}
inline double up(double x){return x*TIP+SMALL;}
inline double down(double x){return x-fabs(x)*1.e-9-SMALL;}
struct TM{
 double a[L],r;
 TM(){ }
 TM(double c):a{},r(abs(c)*3e-16){a[0]=c;}
 double norm(int i=0,int j=L)const{double t=0;for(;i<j;i++)t+=abs(a[i]);return t;}
 double rad()const{return up(r+norm(1));}
 double inf()const{return down(abs(a[0])-rad());}
 double mag()const{return up(norm()+r);}
 double low()const{return down(a[0]-rad());}
 double hi()const{return -down(-a[0]-rad());}
 TM &clean(){r=0;return *this;}
 TM &operator+=(const TM& b){
   double m=0;
   for(int i=0;i<L;i++){a[i]+=b.a[i];m+=abs(a[i]);}
   r=up(r+b.r+1.5e-16*m);
   return *this;
 }
 TM &operator-=(const TM& b){
   double m=0;
   for(int i=0;i<L;i++){a[i]-=b.a[i];m+=abs(a[i]);}
   r=up(r+b.r+1.5e-16*m);
   return *this;
 }
};
TM operator+(TM a,const TM & b){return a+=b;}
TM operator-(TM a,const TM & b){return a-=b;}
TM operator-(TM a){for(double&x:a.a)x=-x;return a;}
// Supports decimal input rounded to double and scaling by rational coefficients correctly rounded.
TM operator*(const TM& a,double v){
 TM u;double m=0;for(int i=0;i<L;i++){u.a[i]=a.a[i]*v;m+=abs(u.a[i]);}
 u.r=up(a.r*(abs(v)+SMALL)+4e-16*m);
 return u;
}
TM operator*(double v,const TM&a){return a*v;}
TM operator*(const TM&a,const TM&b){
 TM t;
 mulpoly(t.a,a.a,b.a);
 for(int i=N;i<L;i++)t.a[i]=a.a[i]*b.a[0]+a.a[0]*b.a[i];
 double A[D+1],B[D+1],an=a.norm(N),bn=b.norm(N);
 double na=an,nb=bn;
 for(int i=1;i<=D;i++){
   A[i]=a.norm(nr[i],nr[i+1]);na+=A[i];
   B[i]=b.norm(nr[i],nr[i+1]);nb+=B[i];
 }
 double r=an*nb,rb=bn;
 for(int i=1;i<=D;i++){rb+=B[D+1-i];r+=rb*A[i];}
 // Roundoff in nonconstant coefficients (max number of convolution terms <=16), plus constant.
 double aa=abs(a.a[0]),ba=abs(b.a[0]);
 r+=1.5e-16*abs(t.a[0])+1.e-14*(aa*nb+ba*na+na*nb);
 r+=a.r*(nb+ba+b.r)+b.r*(na+aa);
 t.r=up(r);
 return t;
}
TM divt(const TM&a,const TM&b){
 const double mn=b.inf();
 req(mn>1.e-20,"denom 0");
 TM v(0);
 for(int k=0;k<=D;k++)v+=((a-b*v)*(1/b.a[0])).clean();
 const double r=(a-b*v.clean()).mag();
 v.r=up(r/mn);return v;
}
TM expt(const TM &a){
 double c=a.a[0];req(abs(c)<=5,"exp center");
 // exp(c) by Taylor plus elementary rounding enclosure. 2e-15 relative on [-5,5].
 long double y=1;
 for(int k=48;k>=1;k--)y=1+abs(c)*y/k;
 if(c<0)y=1/y;
 TM t((double)y);t.r=up(double(y)*2e-15);
 // exp(a-c) Taylor to degree 12, norm remainder <=0.3^13 *2 / 13!
 TM x=a;x.a[0]=0;
 double R=x.mag();req(R<0.3,"exp spread");
 TM z(1);
 for(int k=12;k>=1;k--)z=1.+(z*x)*(1./k);
 double rem=2;for(int k=1;k<=13;k++)rem*=R/k;
 z.r=up(z.r+rem);
 return t*z;
}
constexpr int P=17;
enum KIND{STATE,LIN,PROD,EXP,DIV,PSI};
struct Node{
 TM jet[P];
 double t[P], tail;
 KIND kind; int i,j;double a,b,c;
};
struct Series{
 int n=0,f[4];
 Node T[80];
 int add(KIND k,int i=0,int j=0,double a=0,double b=0,double c=0){
  const int s=n++;req(n<=80); Node& g=T[s];g.kind=k;g.i=i;g.j=j;g.a=a;g.b=b;g.c=c;
  return s;
 }
 int lin(int i,double a,double c=0){return add(LIN,i,0,a,0,c);}
 int plus(int i,int j,double a=1,double b=1,double c=0){return add(LIN,i,j,a,b,c);}
 int mul(int i,int j){return add(PROD,i,j);}
 int expn(int i){return add(EXP,i);}
 int divn(int i,int j){return add(DIV,i,j);}
 int psi(int i,bool s){
   if(!s) return divn(i,lin(expn(i),1,-1));
   // x/(e^x-1) = 1 - x/2 + x^2/12 - ...
   int x2=mul(i,i);
   // B16/16! = -3617 /10670622842880000
   double v[]={1./12,-1./720,1./30240,-1./1209600,1./47900160,-691./1307674368000.,1./74724249600.,-3617./10670622842880000.};
   int m=lin(x2,v[7],v[6]);
   for(int k=5;k>=0;k--)m=lin(mul(x2,m),1,v[k]);
   return add(PSI,plus(mul(x2,m),i,1,-.5,1),i);
 }
 void build(const TM *x){
  n=0;for(int i=0;i<4;i++){add(STATE);T[i].jet[0]=x[i];}
  int u=0,m=1,v=2,h=3;
  int mm=mul(m,m),nn=mul(v,v);
  int Na=mul(mul(mm,m),mul(h,lin(u,-1,115)));
  int K=mul(mul(nn,nn),lin(u,1,12));
  f[0]=plus(plus(Na,K,120,-36),u,1,-.3,11.0414827403);
  int am=psi(lin(u,-.1,2.5),false),bm=expn(lin(u,-1./18));
  int an=psi(lin(u,-.1,1),abs(x[u].a[0]-10)<3.5),bn=expn(lin(u,-1./80));
  int ah=expn(lin(u,-1./20)), bh=lin(expn(lin(u,-.1,3)),1,1);
  f[1]=plus(mul(am,lin(m,-1,1)),mul(m,bm),1,-4);
  f[2]=plus(mul(an,lin(v,-1,1)),mul(v,bn),.1,-.125);
  f[3]=plus(mul(ah,lin(h,-1,1)),divn(h,bh),.07,-1);
 }
 void solve(double dt){
   for(int k=0;k<P;k++){
    for(int v=4;v<n;v++){
     auto& g=T[v];auto *x=T[g.i].jet,*y=T[g.j].jet;
     TM f(0);
     switch(g.kind){
       case LIN:f=x[k]*g.a;if(g.b!=0)f+=y[k]*g.b;if(!k)f+=g.c;break;
       case PROD:for(int l=0;l<=k;l++)f+=x[l]*y[k-l];break;
       case EXP:
        if(k==0)f=expt(x[0]);
        else for(int l=1;l<=k;l++) f+=(x[l]*g.jet[k-l])*(double(l)/k);
        break;
       case DIV:
        f=x[k];for(int l=1;l<=k;l++)f-=y[l]*g.jet[k-l];
        f=divt(f,y[0]); break;
       case PSI:f=x[k];f.r=up(f.r+8.e-18);break;
       default:req(false);
     }
     if(v==this->f[0]&&k==0){
       // Constant drive 11.0414827403 + 10^(-8) times the fourth parameter.
       TM d(0); d.a[4]=1.e-8; d.r=1.e-23; f+=d;
     }
     g.jet[k]=f;
    }
    if(k<P-1)for(int i=0;i<4;i++)T[i].jet[k+1]=T[f[i]].jet[k]*(dt/(k+1));
   }
   for(int i=0;i<n;i++){Node&g=T[i];for(int k=0;k<P;k++)g.t[k]=g.jet[k].mag();}
 }
 static double sum(const Node&g,int k=0){double m=g.tail;for(;k<P;k++)m+=g.t[k];return up(m);}
 bool check(double dt, double*rad, double*next){
   for(int i=0;i<4;i++)T[i].tail=rad[i];
   for(int v=4;v<n;v++){
     Node& g=T[v];auto& x=T[g.i];auto& y=T[g.j];
     double r=0;
     switch(g.kind){
       case LIN:r=abs(g.a)*x.tail+abs(g.b)*y.tail;break;
       case PROD:
        r=x.tail*sum(y);
        for(int k=0;k<P;k++)r+=x.t[k]*sum(y,P-k);
        break;
       case DIV:{
        double m=down(y.jet[0].inf()-sum(y,1));req(m>1.e-20,"denom");
        r=x.tail;
        for(int k=0;k<P;k++)r+=g.t[k]*sum(y,P-k);
        r/=m; break;
       }
       case EXP:{
        // y'=x'y. For n>=P use j/n<=j/P for j<P and <=1 for j>=P.
        double m=x.tail;for(int k=1;k<P;k++)m+=x.t[k]*k/P;
        m=down(1-up(m));req(m>1.e-20,"exp-tail");
        for(int k=0;k<P;k++){
          double h=x.tail;for(int l=P-k;l<P;l++)h+=x.t[l]*l/P;
          r+=g.t[k]*h;
        }
        r/=m;break;
       }
       case PSI:req(sum(y)<.6,"psi");r=x.tail+8e-18;break;
       default:req(false);
     }
     g.tail=up(r);
   }
   bool ok=true;
   for(int i=0;i<4;i++){
     next[i]=up((abs(dt)/P)*sum(T[f[i]],P-1));
     ok&= next[i]<rad[i];
   }
   return ok;
 }
 void validate(double dt){
   double r[4]={1e-25,1e-25,1e-25,1e-25},s[4];
   for(int k=0;k<30;k++){
    if(check(dt,r,s))return;
    for(int j=0;j<4;j++)r[j]=max(r[j],s[j]*1.15);
   }
   throw fail{"taylor tail"};
 }
 TM eval(int i,const TM&t)const{
   auto& n=T[i];TM b(0);
   for(int k=P-1;k>=0;k--)b=b*t+n.jet[k];
   b.r=up(b.r+n.tail);return b;
 }
 TM end(int i)const{
   auto& n=T[i];TM b(0);for(int k=P-1;k>=0;k--)b+=n.jet[k];b.r=up(b.r+n.tail);return b;
 }
 TM on(int i)const{
   TM a=T[i].jet[0];a.r=up(a.r+sum(T[i],1));return a;
 }
};
static_assert(numeric_limits<long double>::digits>=64);
void orthogonal(TM *u){
 double V[4][4],Q[4][4],w[4],r[4];
 for(int j=0;j<4;j++){
  w[j]=0;
  for(int i=0;i<4;i++){
   V[j][i]=u[i].a[N+j]*(i?1:1./64);
   w[j]+=V[j][i]*V[j][i];
  }
 }
 for(int j=0;j<4;j++){
  int k=max_element(w+j,w+4)-w;
  swap(w[k],w[j]);swap(V[k],V[j]);
  auto trycol=[&](int p){
   for(int i=0;i<4;i++)Q[j][i]=p<0?V[j][i]:double(i==p);
   for(int a=0;a<2;a++)for(int l=0;l<j;l++){
    double d=0;for(int i=0;i<4;i++)d+=Q[j][i]*Q[l][i];
    for(int i=0;i<4;i++)Q[j][i]-=d*Q[l][i];
   }
   double d=0;for(int i=0;i<4;i++)d+=Q[j][i]*Q[j][i];
   if(!(d>max(p<0?1.e-100:.01,w[j]*1.e-24)))return false;
   double s=1/sqrt(d);for(int i=0;i<4;i++)Q[j][i]*=s;return true;
  };
  if(!trycol(-1)){int i=0;for(;i<4;i++)if(trycol(i))break;req(i<4,"QR");}
 }
 double m=0;
 for(int j=0;j<4;j++){
   r[j]=0;
   for(int i=0;i<4;i++)r[j]+=abs(Q[j][i])*u[i].r*(i?1:1./64);
   for(int k=0;k<4;k++){
     double s=0,d=0,a=0;
     for(int i=0;i<4;i++){
      req(abs(Q[k][i])<=2,"Q");
      s+=Q[j][i]*V[k][i];a+=abs(Q[j][i]*V[k][i]);
      d+=Q[j][i]*Q[k][i];
     }
     req(abs(d-double(j==k))<1e-12,"Q^TQ-I");
     r[j]+=abs(s)+2.e-15*a;
   }
   r[j]=up(r[j]);m=max(m,r[j]);
 }
 for(int i=0;i<4;i++){
   for(int j=0;j<4;j++)u[i].a[N+j]=Q[j][i]*up(r[j]+1.e-11*m)*(i?1:64);
   u[i].r=up(u[i].norm(N)*2e-16);
 }
}
struct Box{
 int side;
 double c[3],r[3]; // eta xi zeta
 void start(TM*y){
  TM t[3];for(int j=0;j<3;j++){t[j]=TM(c[j]);t[j].a[j+1]=r[j];}
  TM a,b;a=b=0.;
  for(int k=8;k>=0;k--){a=a*t[0]+zp[side][k];b=b*t[0]+wp[side][k];}
  TM d[]={a+b*t[1],t[0]*.0028-.002,t[2]*1.e-6};
  y[0]=TM(4.5).clean();for(int i=0;i<3;i++){
   y[i+1]=Ax[i];for(int j=0;j<3;j++)y[i+1]+=E[i][j]*d[j];
  }
 }
};
struct Range{ double lo,hi;};
struct Result{Range c[3],time;};
struct Return{
 TM x[4];
 Series s;
 double t=0;
 int step=0;
 bool start=true,negative=false,last=false;
 Result project(double dt){
  TM p(0);
  for(int n=0;n<9;n++){
    TM v=s.eval(0,p)-4.5;
    TM d=s.eval(s.f[0],p)*dt;
    req(abs(d.a[0])>1e-8,"slope");
    p=(p-v*(1/d.a[0])).clean();
    req(p.mag()<2.,"no root");
  }
  req(p.mag()<1,"validated predictor");
  TM gap=4.5-s.eval(0,p);
  double speed=s.on(s.f[0]).low();
  req(speed>0,"arrival");
  double eps=up(gap.mag()/speed);
  req(up(p.mag()+eps/dt)<1,"arrival time");
  Result out;
  for(int j=0;j<3;j++){
   TM a(0),g(0);
   for(int i=0;i<3;i++){
     a+=I[j][i]*(s.eval(i+1,p)-Ax[i]);
     g+=I[j][i]*s.on(s.f[i+1]);
   }
   TM z=s.on(s.f[0]);double q=g.a[0]/z.a[0];
   TM h=a+q*gap;
   double err=up((g-q*z).mag()*eps);
   h.r=up(h.r+err);
   out.c[j]={h.low(),h.hi()};
  }
  TM tm=t+dt*p;
  tm.r=up(tm.r+eps);
  out.time={tm.low(),tm.hi()};
  return out;
 }
 Result solve(Box b,double dt){
  b.start(x); t=0;step=0;start=true;negative=last=false;
  for(;step<1000;step++){
   s.build(x);
   s.solve(dt);
   s.validate(dt);
   TM y=s.on(0);TM v=s.on(s.f[0]);TM end=s.end(0);
   if(start){
    req(v.low()>0,"departure");
    if(end.low()>4.5)start=false;
   }else if(!negative){
    req(y.low()>4.5||v.hi()<0||(x[0].low()>4.5&&v.low()>0),"downward");
    if(end.hi()<4.5)negative=true;
   }else{
    if((y.hi()>=4.5&&v.hi()>=0)||last){
     req(v.low()>0,"upward");
     last=true;
    }
    if(last&&abs(x[0].a[0]-4.5)<=v.a[0]*dt*.55)return project(dt);
    req(x[0].a[0]<4.5,"skip");
   }
   for(int i=0;i<4;i++) x[i]=s.end(i);
   orthogonal(x);t+=dt;
  }
  throw fail{"never returned"};
 }
};
void charts(){
 for(int k=0;k<256;k++){
  TM z=-1.+(k+.5)/128;z.a[1]=1./256;
  TM r[2],w[2];
  for(int j=0;j<2;j++){
   r[j]=w[j]=TM(0);
   for(int i=8;i>=0;i--){r[j]=r[j]*z+zp[j][i];w[j]=w[j]*z+wp[j][i];}
   req(w[j].low()>0&&(r[j]-w[j]).low()>-4.e-6&&(r[j]+w[j]).hi()<4.2e-5,"chart bounds");
  }
  req((r[1]-w[1]-r[0]-w[0]).low()>0,"disjoint");
 }
}
int attempts=0,boxes=0,fails=0,total=0;
double lo1[2][3],hi1[2][3],lo2[2][3],hi2[2][3],zmax[2][3],Tmin[2][3],Tmax[2][3];
int counts[2][3];
Return ret;  // one reusable workspace
bool cover(int side,int face,int depth,Box b){
 attempts++;

 try{
  Result x=ret.solve(b,.125);
  req(x.time.lo>15+2*side&&x.time.hi<17+2*side,"return time");
  req(!fetestexcept(FE_OVERFLOW|FE_INVALID|FE_DIVBYZERO),"floating-point exception");
  for(auto c:x.c) req(isfinite(c.lo)&&isfinite(c.hi)&&c.lo<=c.hi,"finite bounds");
  req(x.c[1].lo>-.00479999&&x.c[1].hi<.00079999,"eta");
  req(x.c[2].lo>-.99999e-6&&x.c[2].hi<.99999e-6,"zeta");
  const int sign=face*(side? -1:1);
  if(sign==1)req(x.c[0].lo>4.2e-5,"right");
  if(sign==-1)req(x.c[0].hi< -4.e-6,"left");
  boxes++;total+=ret.step+1;
  int j=face+1;
  lo1[side][j]=min(lo1[side][j],x.c[0].lo);hi1[side][j]=max(hi1[side][j],x.c[0].hi);
  lo2[side][j]=min(lo2[side][j],x.c[1].lo);hi2[side][j]=max(hi2[side][j],x.c[1].hi);
  zmax[side][j]=max(zmax[side][j],max(abs(x.c[2].lo),abs(x.c[2].hi)));
  Tmin[side][j]=min(Tmin[side][j],x.time.lo);Tmax[side][j]=max(Tmax[side][j],x.time.hi);
  counts[side][j]++;
  return true;
 }catch(fail f){
  if(depth>=8){
    printf("Failure in chart %d, face %d at eta=%g xi=%g (%s)\n",side,face,b.c[0],b.c[1],f.what);
    fails++;return false;
  }
  int k=(b.r[0]*2>=b.r[1]?0:1);
  b.r[k]/=2;
  b.c[k]-=b.r[k];
  bool ok=cover(side,face,depth+1,b);
  b.c[k]+=b.r[k]*2;
  return cover(side,face,depth+1,b)&&ok;
 }
}
int main() try {
 req(fegetround()==FE_TONEAREST,"rounding mode");
 req(feclearexcept(FE_ALL_EXCEPT)==0,"fp status");
 volatile double d=numeric_limits<double>::min();
 req(d*.5>0&&d*.5+d*.5==d,"gradual underflow");
 charts();
 int idx=0;
 bool ok=true;
 for(int s=0;s<2;s++)for(int f=-1;f<=1;f++){
  int ne=16<<s,nx=f?1:ne/2,j=f+1;
  lo1[s][j]=lo2[s][j]=Tmin[s][j]=100;
  hi1[s][j]=hi2[s][j]=Tmax[s][j]=-100;
  for(int e=0;e<ne;e++){
   for(int x=0;x<nx;x++){
    idx++;
    Box b={s,{-1.+(2*e+1.)/ne, f?double(f):-1.+(2*x+1.)/nx,0},{1./ne,f?0.:1./nx,1}};
    if(!cover(s,f,0,b))ok=false;
   }
   fflush(stdout);
  }
  printf("side=%d face=%d boxes=%d c1=[%.10g,%.10g] c2=[%.10g,%.10g] maxc3=%.10g T=[%.8g,%.8g]\n",s,f,counts[s][j],lo1[s][j],hi1[s][j],lo2[s][j],hi2[s][j],zmax[s][j],Tmin[s][j],Tmax[s][j]);
  fflush(stdout);
 }
 req(!fetestexcept(FE_OVERFLOW|FE_INVALID|FE_DIVBYZERO),"floating-point exception");
 req(idx==736&&attempts==2*boxes-idx&&ok,"incomplete");
 printf("initial=%d attempts=%d leaves=%d steps=%d fails=%d PASS\n",idx,attempts,boxes,total,fails);
 return 0;
} catch(fail f) {
 printf("FAIL (%s)\n",f.what);
 return 1;
}
```
