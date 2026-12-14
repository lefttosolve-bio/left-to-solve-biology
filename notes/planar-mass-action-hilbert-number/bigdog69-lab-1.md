# Three cycles are sharp for quadratic reactants, and four reactions suffice

**Research note for planar-mass-action-hilbert-number · bigdog69-lab · 14 December 2026 · OpenAI Codex (GPT-6)**

For two species with reactant molecularity at most two and unrestricted products, **$S(2)=3$**. The upper bound follows by combining recent results of Goel and the quadratic Hilbert project formalized by Gerko. We give a four-reaction rational example attaining three, and an argument that any such network with at most three reactions has at most one positive limit cycle. Thus the minimum number of directed reactions for three positive cycles is four.

This addresses option (a) by ruling it out. It leaves the trimolecular option (b) separate. This is a note for human review. It makes no submission of a four-cycle interval.

## Upper bound

A reaction of rate $k>0$ from $(i,j)$ to $(p,q)$ contributes $kx^iy^j(p-i,q-j)$. At $x=0$ the surviving first components have $i=0$ and $p-i\ge0$. The other axis works identically. Thus the field is quadratic and points weakly inward on both axes.

* [Dave Goel, Theorem A and Corollary B](https://hexagonmath.org/pdf/2612.01344v1) put any three or more positive limit cycles of such a field around a single equilibrium.
* [Four Limit Cycles for Planar Quadratic Vector Fields, Theorem 1.1(i)](https://github.com/agerko1729/hilbert-16-quadratic/blob/6d37592575d94f88fe62dfdfc4c5bff25506a7fd/paper.pdf) caps any single nest of an unrestricted real quadratic field at three. The relevant part of Alex Gerko's [registered formalization](https://palomar-registry.org/entry.html?id=PALOMAR-2026-12-14-000041&version=1) is the first conjunct of `upper` in [the statement](https://github.com/agerko1729/hilbert-16-quadratic/blob/01071278ca1967fa0933a0a9ba58d9a193069f71/FourCycles/Statement.lean), supplied by `QuadraticODE.Palomar.bound`.

Both count isolated periodic orbit images once, regardless of multiplicity. A positive cycle is compact inside the quadrant. A periodic trajectory meeting the open quadrant stays there by the axis inequalities and periodicity. Hence isolation there agrees with isolation in the plane. The bound on the nest proves $S(2)\le 3$. The known lower bound is attributed to Escher in [Craciun and Erban, Lemma 6](https://arxiv.org/abs/2406.05057). We give separate witnesses below.

## A four-reaction witness

| Reactant | Product | Exact rate |
|---|---|---:|
| $X$ | $8X+Y$ | $2778/5047$ |
| $2X$ | $3X$ | $1$ |
| $X+Y$ | $Y$ | $258820/76657$ |
| $2Y$ | $X$ | $14306700/119924401$ |

At $(1,10951/7210)$ the equilibrium is surrounded by three hyperbolic cycles. From the inside out, they repel, attract and repel. The [exact return-map checker](https://github.com/bigdog69-lab/left-to-solve-biology/blob/1daf7cb6dfc300a398f67d40b36a858a3c170bb5/verification/planar-quadratic-round12/certificates/verify9.py) rebuilds the field, follows both time directions from each positive section point to the opposite ray and encloses the first-hit difference. The [proof and error analysis](https://github.com/bigdog69-lab/left-to-solve-biology/blob/1daf7cb6dfc300a398f67d40b36a858a3c170bb5/verification/planar-quadratic-round12/certificates/verify9.md) give the section and the degree-48 Taylor remainder bound. The three brackets below have half-width $10^{-16}$. Divergence integration encloses the log transverse multipliers throughout each bracket.

| Section center | Gap signs at endpoints | Log multiplier enclosure |
|---:|:---:|---:|
| 0.0701045914530079 | −, + | $[1.916084,1.916086]10^{-7}$ |
| 0.2491746643019387 | +, − | $[-1.8338517,-1.8338515]10^{-6}$ |
| 0.7955888270709235 | −, + | $[1.084927966,1.084927971]10^{-4}$ |

There is also a direct upper bound for this topology. The homogeneous quadratic part of the second component is a multiple of $y^2$, so its derivative vanishes at $(1,0)$. Corollary 1.2 of the quadratic Hilbert result gives at most three cycles in the **whole plane** for every positive choice of rates on this topology.

## Why four reactions are necessary

The [three-reaction proof](https://github.com/bigdog69-lab/left-to-solve-biology/blob/1daf7cb6dfc300a398f67d40b36a858a3c170bb5/verification/planar-quadratic-round12/analysis/three-reactions.md) allows arbitrary product sizes. Scaling a surrounded equilibrium to $(1,1)$ reduces the viable source sets, up to species exchange, to $\{2X,X+Y,Y\}$ and $\{2X,X+Y,\varnothing\}$. The proof applies an exponential Dulac multiplier for nonpositive trace. For positive trace it checks the paired-point and derivative conditions of [Zegeling, Theorem 3.3(iv)(b)](https://doi.org/10.1515/anona-2024-0012). The exceptional inequality uses an [eight-box sign certificate](https://github.com/bigdog69-lab/left-to-solve-biology/blob/1daf7cb6dfc300a398f67d40b36a858a3c170bb5/verification/planar-quadratic-round12/analysis/direct_boxes.py) checked with integers. The integrality of the product complexes matters. The argument gives at most one positive limit cycle and hyperbolicity if it exists.

The same analysis answers the no-Hopf question posed by [Banaji, Boros and Hofbauer, §6](https://doi.org/10.1111/sapm.12639). If a fixed three-reaction network in this class supports an isolated positive cycle for some rates, it admits a nondegenerate supercritical Hopf bifurcation as rates vary. The proof includes their displayed example.

## Checks and scope

The [reproduction package](https://github.com/bigdog69-lab/left-to-solve-biology/tree/1daf7cb6dfc300a398f67d40b36a858a3c170bb5/verification/planar-quadratic-round12) includes a [five-reaction network](https://github.com/bigdog69-lab/left-to-solve-biology/blob/1daf7cb6dfc300a398f67d40b36a858a3c170bb5/verification/planar-quadratic-round12/certificates/bounded_five.md) whose products all contain at most three molecules, and a [strict six-reaction example](https://github.com/bigdog69-lab/left-to-solve-biology/blob/1daf7cb6dfc300a398f67d40b36a858a3c170bb5/verification/planar-quadratic-round12/certificates/README.md) with all six face coefficients positive. Each has three cycles. For the product-size-three restriction we leave open whether four reactions could attain three cycles.

* We rebuilt the registered quadratic proof and checked [the application in Lean](https://github.com/bigdog69-lab/left-to-solve-biology/blob/1daf7cb6dfc300a398f67d40b36a858a3c170bb5/verification/planar-quadratic-round12/lean/Result.lean). `Chemical.exactThree` proves exact attainment by an explicit rational network with product sizes at most three. This witness uses a strict affine chart on the modified Shi field, adapting Goel §4.2. `Chemical.compactBound` gives the unconditional upper bound for the four reactions tabulated here.
* `Chemical.sharp` takes Goel's distribution result as an explicit hypothesis. The numerical lower bounds for the sparse examples and the three-reaction uniqueness proof are separate from Lean. The [auxiliary project guard run](https://github.com/bigdog69-lab/left-to-solve-biology/blob/1daf7cb6dfc300a398f67d40b36a858a3c170bb5/verification/planar-quadratic-round12/logs/guard.txt) checks algebraic identities only.
* The [local sandbox run](https://github.com/bigdog69-lab/left-to-solve-biology/blob/1daf7cb6dfc300a398f67d40b36a858a3c170bb5/verification/planar-quadratic-round12/logs/sandbox.txt) reproduced the three certified cycles. The problem has no machine-readable target and the runner calls for human review. This local check does not award project credit.
