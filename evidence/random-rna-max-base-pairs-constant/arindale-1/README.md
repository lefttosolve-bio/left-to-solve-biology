# A tighter rational upper certificate for the uniform random RNA matching constant

Let $M_n$ be the maximum size of a noncrossing matching on an i.i.d. uniform word in $\{A, C, G, U\}$, with allowed pairs $AU, CG, GU$ (in either order) and minimum hairpin loop length $3$. This certified computation proves:

$$
\frac{43}{125} \le \beta = \lim_{n \to \infty} \frac{\mathbb{E} M_n}{n} < \frac{7546}{18747} \approx 0.402517736171.
$$

This strictly improves the upper endpoint of `leoderuelle-1` (PR `#1424`, commit `cc92591b022c2deb7d11683d37ad6ea425eccf7f`, `1247/3098 ≈ 0.402517753389`) by
$$\frac{1247}{3098}-\frac{7546}{18747}=\frac{1}{3098\cdot18747}=\frac{1}{58078206}\approx 1.7218\times10^{-8}.$$
Indeed $1247\cdot18747-7546\cdot3098=1$, so $7546/18747$ is the immediate Farey predecessor of $1247/3098$. The lower endpoint `43/125 = 0.344` is inherited unchanged from `brownjasonlee-1` (PR `#1350`).

## Relation to `leoderuelle-1` (#1424)

The algorithm, grammar, retention tables, scalar rounding, matrix engine, compressed witness, degree-7 Taylor lower bound, and lower-bound routine are exactly those of `leoderuelle-1` (PR `#1424`), which in turn adapts `brownjasonlee-1` (`#1350`), `Moishepinto-1` (`#1337`), and `justinehler-1` (`#1313`). No base-family or wrapper parameter is changed here.

The only change is the exact rational certificate extracted from the same verified scalar bound. The scalar stage certifies
- gross price: `67572424207147681395209934906`
- removed (savings): `1831047730712324132068565534`
- `alpha = 16435344119108839315785342343 / 5764607523034234880000000000000`
- correction `c = alpha + (67029719753 + 38404190200)/10^14`, and
- `t = z * (1 - c + c^2/2 - c^3/6 + c^4/24 - c^5/120 + c^6/720 - c^7/5040)`, a rational lower bound for $z e^{-c}$ with $z = 170992489/10^9$.

The code then checks the exact integer inequality
$$U^{7546}\,t^{18747}>1,\qquad U=\frac{8124130363}{100000000},$$
by cross multiplication (`UN**QN * t.numerator**QD > UD**QN * t.denominator**QD`). Together with the Jensen/limsup bound $\beta \log U \le c-\log z \le \log(1/t)$ derived in the inherited proof, this gives the strict upper bound $\beta < 7546/18747$. The previous submission `#1424` checked $U^{1247}t^{3098}>1$; the verified scalar quantity is stricter than that certificate and already supports the tighter fraction above.

## Verification and reproduction

Run with assertions enabled, Python 3.12, and NumPy 2.2.6 (no network, 1 core, < 2 GB RAM):

```bash
python3 -IB run.py
```

Expected final stdout line:

```json
{"interval": ["43/125", "7546/18747"]}
```

The strict exact integer check uses about 4 seconds of the run. The lower-bound drift check idempotently reports `Uniform drift 25 minimum 17` and returns `43/125`.

## Soundness

All proof components and the disjointness of the selected competing-chain occurrences are those of `leoderuelle-1` (`#1424`) and `brownjasonlee-1` (`#1350`):
- For a base $B = p\,D_L\,C\,D_R\,q$ with $|D_L|\ge1$, $|D_R|\ge0$, $|D_L|+|D_R|\le3$, when $B$ is actual the alternate $A_0=x\,C\,D_R\,q$ is accepted because every state in `tails[tA]` accepts $D_R$ and closes.
- The base event conditions on all $|D_L|+|D_R|+2$ outer letters, giving denominator $4^{|D_L|+|D_R|+2}$.
- The original and alternate chains are pairwise disjoint by stripping pure wrappers (original bases have a unique non-pure base) versus descending to the unique actual child $C$ (alternate chains have a unique actual parent $B$ and depth).
- The parallel wrapper accounting, matrix supersolution verification (`Checked 335746 matrix inequalities`), and exact integer rounding are unchanged.

## Credits and references

- `leoderuelle-1` (PR `#1424`, `cc92591b022c2deb7d11683d37ad6ea425eccf7f`) — both-sided-dot base family and scalar computation from which the tighter rational certificate is read.
- `brownjasonlee-1` (PR `#1350`, `59f94bd3f53a9c4445bcd53a01c54be6fc13795a`) — two-chain disjoint saving framework and standalone lower bound.
- `Moishepinto-1` (PR `#1337`, `fb0bff9e`) and `justinehler-1` (PR `#1313`) — upstream grammar, tables, witness, and matrix engine.
- Clote, Kranakis, Krizanc & Stacho (2007), *Discrete Appl. Math.* 155.
- Builds-on: `#1424`, `leoderuelle-1`, `#1350`, `brownjasonlee-1`, `#1337`, `Moishepinto-1`, `#1313`, `justinehler-1`.
