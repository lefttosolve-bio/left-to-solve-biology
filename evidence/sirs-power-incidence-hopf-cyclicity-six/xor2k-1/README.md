# Five is the maximum for strict SIRS Hopf cyclicity

I obtain the interval [5,5]. The upper bound is an exclusion by polynomial inequalities. The lower bound has its own existence and rank certificate. The reference for the question and the previously known lower bound is Yu, Tang & Zeng, arXiv:2609.38874, Conjecture 5.9, as cited in the problem. The computation derives the focus conditions directly. It does not import focus formulas or numerical parameters from that reference.

## Rate convention and reduction

Here are the model assumptions used in the proof, stated explicitly to fix the meaning of admissibility. Use the recovered removal rate as time unit and the positive infective equilibrium as population unit. With x infective and y recovered the equations are

    x' = K(x)(N-x-y) - m x,      y' = n x - y,
    K(x) = k x^p/(1+alpha x^q),       0 < n < m.

Indeed the recovery flow is part of total infective removal. In the usual constant-population notation n is recovery divided by (death + immunity loss), m is (death + recovery) divided by that same denominator. The scale of x is absorbed into k, alpha and N. We use only positive rates, alpha >= 0, p > 0, q >= 0, and the ordinary Hopf conditions of trace zero and positive determinant. No additional genericity restriction is needed for exclusion. The example below has both power terms present and strict rate inequalities. We concern ourselves with local cycles at an interior Hopf equilibrium.

Write h(x)=m x/K(x), h1=h(1), so N=1+n+h1. Divide the vector field by K and set u=N-x-y-h(x). Then

    x' = u,      u' = -Fraw_x u - Graw_x,
    Fraw_x = 1+h_x+h/(m x),
    Graw_x = h [(1+n)(x-1)+h-h1]/(m x).

Take both primitives zero at 1. Thus Fraw_x(1)=0 and Graw_xx(1)>0. Put r=h_x(1)/h1 < 0, e=1/(1-r), R=1-e, x=exp(e t), H(t)=h(x)/h1, E(t)=exp(e t). The variable t here is a space coordinate. We have H(0)=1 and H'(0)=-R. Define

    S=e/h1,    A=S/R,    L=1/((1+n)S-R).

Trace zero gives S+e/m=R, and positive determinant gives L>0. Hence 0<R,A<1. H is a convex combination of two exponentials with exponents e(1-p), e(1-p+q). Call the variance of their exponents v. Write the two exponents as -R plus roots of s²-w s-v=0. This follows by centering the two-point distribution. For v=0 a zero-weight exponent can be chosen freely. Thus

    H'' = a H' + b H,   a=w-2R,   b=v+R(w-R).

Multiplying each primitive by its own positive constant so that F''(0)=G''(0)=1 gives

    F' = [S(E-H)+H'+R H]/(S+v),
    G' = H D,      D = (1+R L)(E-1)/e + L(H-1).

Indeed the raw t derivative of the first primitive divided by h1 is the numerator, and the second is proportional to H times the bracket in Graw_x. In particular S+v>0.

## Why these coefficients count cycles

With Y=u+Fraw and U the signed square root of 2 Graw, a positive analytic time change gives

    U' = Y - Fraw(x(U)),     Y' = -U.

Constant positive normalizations of the primitives only rescale the argument and value of the damping primitive. In this form the first nonzero odd term c U^(2j+1) in the damping primitive gives a return displacement of order 2j+1 with nonzero coefficient. To see this, retain just its even part first. Reflection U -> -U reverses time, giving a center by the two successive crossings of U=0. For the full system use polar radius rho and clockwise angle theta with U=rho cos(theta). The radial equation divided by angular speed has leading change from the even system

    -c rho^(2j+1) cos(theta)^(2j+2) + O(rho^(2j+2)).

This follows from radial velocity -cos(theta) Fraw and angular speed 1+O(rho), whose change is O(rho^(2j)). The unperturbed radial equation starts at degree two, so the change in the return coefficient is the integral of the displayed leading term over a turn. This also proves triangular equivalence with nonzero diagonal of the successive odd coefficients and focus conditions. The trace supplies the independent linear condition.

Equivalently test whether G is a series in F through degree 2j+1. In the signed square root coordinate of G, the even terms of F form a series in G with invertible linear coefficient. Composing with its inverse preserves the degree of the first odd discrepancy and multiplies its coefficient by a unit. The coordinate t also has invertible linear term. Thus one may successively cancel even degrees of G by powers of F and test the intervening odd degrees. This argument works on each preceding zero locus and preserves rank at common zeros.

The cubic test is F'''=G'''=1-3R+T where T=L(R+v)>0. In fact

    (S+v) F''' = S(1-2R-v)+v(w-2R).

For v>0 set B=v/S and X=(T-R)/B. Solving this test gives

    v=R A B,    T=R+B X,    w=1+R A+(1+B)X.

For v=0 the test gives T=R and the same parametrization works with B=0 and arbitrary X. Another necessary condition follows from n<m using m=(1-R)/(R-S) and (1+n)S=R+(R+v)/T. With tau=T/R it is

    tau [A(1-R)-R(1-A)^2] > (1+AB)(1-A).                (1)

## Polynomial construction in run.py

All series arrays store derivatives at zero. F' is a combination of the three exponentials with characteristic polynomial (s-e)(s²-a s-b). This gives the three-term recurrence starting from F'=0, F''=1 and the cubic test. The array named B during series construction contains derivatives of (R+v)D. The initial residual array G represents (R+v)(G-F). Products use the binomial rule. For m=2 through 5, Q is the series of F^m. Multiply the residual by Q[2m]>0 and subtract a multiple of Q cancelling degree 2m. Only higher entries are needed. Save entry 2m+1. This gives four integer polynomials P_i, i=m-2, after dividing out positive content. They test focus values two through five.

The code checks the support and groups terms as

    P_i = R² U_i(R) + R B X^(3+2i) V_i(R,B,A,1/X),
    U_0 = 4+2R-2R² > 0.

The formula at X=0 means polynomial continuation. In particular B=0 is impossible. In the signed coordinate z=1/X use the equations

    g = R z³ U_0 + B V_0,
    W_i = U_0 V_i - U_i V_0 z^(2i),     i=1,2,3.

Positive contents of the W are again removed. This is invertible triangular elimination when B>0 and X is finite and nonzero. Below H0 denotes P_0/R in the original X coordinate.

## Compact covering

For a polynomial on a box the routine bern converts monomials to tensor Bernstein coefficients, scaled by a common positive integer. In degree d on [l,r] the coefficient of index k for x^j is

    sum_h binom(j,h) l^(j-h) (r-l)^h binom(k,h)/binom(d,h).

This follows by expanding in the unit coordinate and using the binomial theorem. The basis is nonnegative, sums to one and is strictly positive in the interior. All initial conversions use Python integers and Fractions.

* For 0<=X<1/2, H0 has nonnegative coefficients on the unit ranges of R,B,A and this X interval, with some positive. The code checks a positive coefficient on the joint face B=1, X=0, sufficient also for either individual face. For B>=1 use B^(-3) H0 in 1/B, including a positive coefficient on the 1/B=1 face. For X>=1/2 and B>=1 the reversed polynomial B^(-3) g is strictly positive on 0<=z<=2. This leaves B<1, 0<z<=2, where V_0 must be negative.
* For X<0 put h=-BX/R=1-tau in (0,1), reusing h as a scalar. By (1), A>1/(2-h)>1/2. Form J=B² H0(R,B,A,-Rh/B)/R. Its reversal B^(-4) J in 1/B is positive for B>=1. To exclude -X<=1/16, bound 256 J/B² below termwise. Drop positive terms with B exponent below two before division. In every negative term R^a B^b A^c h^d replace (Rh)^j by (B/16)^j for j=min(a,d). The resulting polynomial lower bound is positive by Bernstein coefficients for h in (0,3/4) and for h in [3/4,1) with A>3/4, checking the shared face. Thus use z=1/(-X) in (0,16], substituting -z into g,W. Since B<Rz, the equation g=0 requires V_0(-z)>z² U_0. Also (1) implies

      C = (1-A)(1+AB)Rz - (Rz-B)A(1-R) < 0.

The last two necessary inequalities and the positive branch sign test are the first two slots of each subdivision system (one unused slot is -1).

## A boundary zero

For the negative branch the point R=B=1/3, A=z=1 needs care. Introduce coordinates

    r=R-1/3,    b=B-R,    c=1-A,    d=z-1.

Here c>=0. The routine trans translates the signed equations, then two exact Gaussian pivots eliminate the B and c linear coefficients in the other rows. The routine shift implements B-1/3=r+b. The resulting polynomials L[0], L[2]=p, L[3]=q have zero constants and linear parts 0, b-d/3, c-2d. The inequality polynomial h=C-2p/3 has linear part 4c/9 and is negative at any candidate.

Let M=max(|r|,|b|,|c|,|d|)<=delta=1/2048. M=0 violates strictness. Given |b|,|c|,|d|<=m M, the sum bd(f,m) bounds all terms of degree >=2 in f divided by M, by absolute values. Consequently bounds on c/M, |d|/M, |b|/M in that order are

    C1=9 bd(h,m)/4,    D1=(C1+bd(q,m))/2,    bd(p,m)+D1/3.

Starting at m=1, ten repetitions rounded upward to multiples of 1/100000 give m<1, so |r|=M. If lead is the absolute coefficient of r² in L[0], the certified inequality bd(L[0],m)<2 delta lead says that after removing r² the remaining absolute sum divided by M² is less than lead. Thus L[0] cannot vanish. Boxes skipped by this argument lie within delta/2 in each original coordinate of the boundary point, ensuring the required bound on b as well.

## Integer subdivision and rounding proof

The routine test exhausts a binary subdivision tree, using exact rational endpoints. The initial exact Bernstein tensor for each polynomial is rescaled by a positive constant to peak magnitude 2^61 and rounded down to int64. Splitting uses de Casteljau midpoint averages along one axis, rounding down by arithmetic right shift. Each step is convex and adds less than one unit of error. Degrees are at most 11, so each stored coefficient underestimates the exact one by at most err=1+11 depth. All averages before halving and all pairwise differences have magnitude at most 2^62. Direct sign checks use these one-sided bounds.

To accelerate exclusion, separate proposes a linear combination of the four equations. Floating point only chooses integer weights and subdivision axes. Every accepted sign is checked independently by integer arithmetic. Shift each tensor down s bits so its magnitude is at most 2^39. Elevate to common multidegree (11,8,9,9) by convex averaging. For degree n elevated to d the weights at index i are binom(n,j) binom(d-n,i-j)/binom(d,i), by multiplication by the Bernstein partition of unity. Numerators sum to at most 462, so the integer dot products are safe. The initial shift and four floor divisions give total error at most floor(err/2^s)+6. Weights have magnitude at most 2^20, hence the four weighted tensors sum within 2^61 in magnitude. A positive minimum exceeding the sum of absolute weights times their error bounds certifies exclusion, since arbitrary positive rescalings preserve the common zero set. The assertions on depth and node count abort on incomplete coverage. This proves impossibility of five simultaneous zero focus values.

## Attainment and cyclicity

The final calculation fixes A=103/250 and encloses (R,B,z) in a box of radius 10^(-24) about the exact decimal center in run.py, approximately (0.02656055496,0.00635024413,0.46022442842). Here X=1/z>0 and tau>1. The code bounds m and n by rational endpoint substitution using n=(1-A)/A+(1+AB)/(A(R+B/z)). It verifies 0<n<m<n+1, in particular (1). For g,W_1,W_2 form the constant cofactor preconditioning matrix from their center Jacobian. After positive denominator clearing and row sign choices, Bernstein coefficients certify opposite strict signs on each corresponding pair of faces. The Poincaré–Miranda theorem gives a zero. The four signed directional derivative tests per row certify positive diagonal entries exceeding the sum of absolute off-diagonal entries throughout the box. Thus the product Jacobian is invertible and so are both factors. W_3 is strictly negative.

To reconstruct the rates take S=RA, h1=e/S, m=e/(R-S), n=(R+1/L)/S-1, L=T/(R+v), N=1+n+h1. Then 0<n<m. Let lambda_- < lambda_+ be the two exponents of H above. Their convex weights u_- and u_+ are uniquely chosen for mean -R and strictly positive since v>0. Set p=1-lambda_-/e>1, q=(lambda_+-lambda_-)/e>0, alpha=u_+/u_-, k=m/(h1 u_-). The equilibrium has positive susceptible population h1. For the standard constant-population SIRS model choose normalized death m-n, recovery n and immunity loss 1-(m-n), all strictly positive.

The three independent tests on the cubic zero locus extend to four by varying w independently at fixed R,S,v,T (cubic derivative v/(S+v)), and to five by varying m at fixed h1,H,n while adjusting k proportionally (trace condition S+e/m-R). All these changes are smooth interior variations. The odd return coefficients through degree nine thus have full rank, and the degree eleven coefficient is nonzero. Successively perturb the degree nine, seven, five, three and one coefficients to arbitrarily small values of alternating sign, keeping the lower coefficients zero at each stage. The first nonzero coefficient controls the sign sufficiently near zero, and previously chosen signs at finitely many larger radii persist by continuity. This gives five isolated positive return zeros arbitrarily close to the equilibrium.

Conversely every Hopf point here has return displacement of order at most eleven. On a signed transverse line each nearby small cycle gives two distinct zeros of the full-turn displacement, in addition to the persistent equilibrium zero. The analytic signed return is obtained by integrating the polar equation through a full turn around the continued equilibrium. Its derivative of the first nonzero order remains nonzero locally under small parameter changes. Rolle's theorem bounds the number of zeros by that order. This proves the claimed upper bound of five.
