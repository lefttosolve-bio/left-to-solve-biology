# A uniform large-delay bound in the Nicholson gap

For the [Nicholson Smith conjecture, part (b)](https://lefttosolve.com/biology/p/nicholson-blowflies-smith-conjecture), the positive equilibrium attracts every positive solution throughout 8,192 closed rational rectangles with \(0<c-1<10^{-22}\). The singleton interval in the claim is their exact total area, approximately \(4.436876604285159\cdot10^{-11}\). The contribution is the large-delay regime and an explicit curve usable all the way down to \(c=1\) from above. It does not resolve the full conjecture.

Write \(e=c-1\), \(K=c+1\), \(f(x)=x\exp(K-x)\). A sufficient condition certified here is
\[
 0<e\le 0.022,\qquad
 0<\tau\le \frac{\pi(1-2e)}{\sqrt{2e}}-1.
\]
The difference between the right endpoint and the Hopf delay is \(O(\sqrt e)\) as \(e\downarrow0\), by writing the latter as \((\pi-\arctan v)/v\) with \(v=\sqrt{2e+e^2}\). Only the finite list of rational rectangles counts toward the submitted area.

## Published criteria

We use two published theorems. All the dynamical implications are applications of these theorems. The remaining checks below bound their scalar inputs.

1. [Liz and Röst, *On the global attractor of delay differential equations with unimodal feedback*, Lemma 7 and Corollary 9](https://arxiv.org/pdf/0807.3022#page=7). Here the mortality coefficient is one. The unimodality hypothesis (U) holds since \(f(0)=0\), \(f'(0)>1\), the sole critical point is 1, \(f''(x)<0\) on \([0,1]\), and \(K>1\). Put \(G(x)=e^{-\tau}K+(1-e^{-\tau})f(x)\). These results place the limiting range of a positive solution in \([G(G(1)),G(1)]\). The program checks \(\exp(1.022)<2.8\) by a Taylor sum with geometric tail. Thus \(K\le G(1)\le f(1)<2.8\), and \(f(G(1))\ge f(2.8)\ge2.8\exp(-0.8)>1\). In particular \(G(G(1))>1\). Every sufficiently late history lies in \(x>1\).

2. [Wigren, *Constraints on nonlinear L2-stable networked control*, Lemma 2, Fig. 4 and (37)](https://doi.org/10.1049/iet-cta.2015.0580), quoting Vidyasagar, *Nonlinear Systems Analysis*, Theorem 6.7.63. See also the [author manuscript, §§4.2–4.3 and Appendix (A.3)](https://www.diva-portal.org/smash/get/diva2%3A1869830/FULLTEXT01.pdf). Restart at a sufficiently late time, with differentiable history. For \(y=x-K\) put \(W(y)=K-f(K+y)\) on \(y\ge1-K\), extending to the left by the constant endpoint value. Then \(W(0)=0\) and the slope on the original branch is nonnegative and bounded by \(\exp(c-1)\), since \((x-1)\exp(K-x)\) on \(x\ge1\) is maximal at 2. On a slab \(c\le b\), writing \(k=1/(2-b)\), this gives \(0\le yW(y)\le k y^2\) by \(\exp(b-1)<k\). The extension is Lipschitz and agrees on the entire restarted trajectory.

In the theorem use \(v(t)=y(t-\tau)\), static nonlinearity \(W\), first input zero, and kernel \(g(t)=\mathbf1_{t\ge\tau}\exp(-(t-\tau))\). Variation of constants gives \(v=u_2-g*W(v)\), where \(u_2\) is the starting delayed history for \(0\le t<\tau\) and \(e^{-(t-\tau)}y(0)\) thereafter. This input is continuous with both it and its weak derivative in \(L^2\). Both \(g\) and \(g'=\delta_\tau-g\) belong to the class in Definition 4. The frequency bound below gives (37), so the theorem yields \(v\in L^2\). Its bounded derivative, from the bounded trajectory and equation, gives uniform continuity and hence convergence to zero.

## Interval inequality for the frequency input

The transfer is \(P(iw)=\exp(-i\tau w)/(1+iw)\). For any upper delay \(H\), choose \(B>k\), put \(a^2=B^2-1\), and test
\[
 a^2\big((H+1)^2+\pi^2/4\big)<\pi^2. \tag{1}
\]
This is an elementary enclosure of the real part for **all** \(w\ge0\), with no sampling. For \(w>a\), \(|P(iw)|<1/B\). For \(0\le w\le a\) the phase magnitude \(\phi=w\tau+\arctan w\) is at most \(w(H+1)\). By Cauchy–Schwarz and (1),
\[
 \phi+\frac{\pi}{2}\sqrt{a^2-w^2}<\pi.
\]
Concavity of sine on \([0,\pi/2]\) gives \(1+\cos\phi\ge2(\pi-\phi)^2/\pi^2>(a^2-w^2)/2\). Since
\(B-\sqrt{1+w^2}=(a^2-w^2)/(B+\sqrt{1+w^2})\),
this implies \(\Re P(iw)>-1/B\). Thus (37) holds with both positive multiplier and positive margin equal to \((1/k-1/B)/2\), because \(w|P(iw)|\le1\).

For the displayed continuous curve, take \(e=b-1\) and \(B=(1+e^2)/(1-e)\). On \(0<e\le0.022\), \(B^2-1\le2e(1+3e)\), by \(1-10e+5e^2>0\). Substituting the curve into (1) gives a left side divided by \(\pi^2\) bounded by
\((1+3e)((1-2e)^2+e/2)=1+e(-1/2-13e/2+12e^2)<1\).
The program checks these coefficient bounds and independently checks (1) for each actual rectangle with a rational lower bound for \(\pi\).

## Exact boxes, gap and comparison

Run the Python program without arguments. Its two finite loops give the full list. For \(j=0,\ldots,31\), \(i=256,\ldots,511\), set \(d_i=i/(512\cdot2^j(10^{11}+1))\). The rectangles are
\[
 [1+d_i^2,1+d_{i+1}^2]\times
 [1000,\lfloor D L(1-2d_{i+1}^2)/d_{i+1}\rfloor/D-1],
\]
where \(D=10^{80}\) and \(L\) is the rational lower bound for \(\pi/\sqrt2\) in the program. Machin's identity with alternating arctangent bounds, integer square root and exact fractions suffice. The code checks adjacent horizontal endpoints, positive heights and the sum of rectangle areas.

For \(c\ge c_0>1\) the LTT expression \(c\log(1+(c-1)/(c^2+1))\) is at least \((c-1)/(c+1)\), by \(\log(1+u)\ge u/(1+u)\). The program checks the stronger \(2^{-1000}<(c_0-1)/(c_0^2+c_0)\), so \(e^{-\tau}\) lies strictly below the LTT expression. Also \(v=\sqrt{c^2-1}<a\), hence (1) gives \(\tau v<\pi-v<\pi-\arctan v\), strictly inside the Hopf boundary.

The use of the two published stability criteria follows [TheBeems #191](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/191) and [woud420's public candidate #3456](https://github.com/woud420/left-to-solve-biology/commit/1e0017aecdf7acfff09e44177ae92ed84229b459). Here (1) replaces a search for a multiplier and frequency subdivision. The smallest \(c-1\) in the [#191 comparison and extension data](https://github.com/lefttosolve-bio/left-to-solve-biology/blob/801fd8001a90c7ba364601d81f37026392860ab1/evidence/nicholson-blowflies-smith-conjecture/TheBeems-1/run.py), including [#185](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/185), is \(10^{-22}\). The first horizontal cut in #3456 is above \(1+1.73\cdot10^{-22}\) (their integer scale \(10^{44}\), first tangent argument \(26009600000000000000000\)). These earlier finite lists therefore have no overlap with this list. Only the new area is claimed.
