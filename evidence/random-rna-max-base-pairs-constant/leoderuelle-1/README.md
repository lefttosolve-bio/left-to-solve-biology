# Both-sided-dot competing chains for the uniform random RNA matching constant

Let $M_n$ be the maximum size of a noncrossing matching on an i.i.d. uniform word in $\{A, C, G, U\}$, with allowed pairs $AU, CG, GU$ (in either order) and minimum hairpin loop length $3$. This certified computation proves:

$$
\frac{43}{125} \le \beta = \lim_{n \to \infty} \frac{\mathbb{E} M_n}{n} < \frac{1247}{3098} \approx 0.402517753389.
$$

This strictly improves the upper endpoint of `brownjasonlee-1` (PR `#1350`, commit `59f94bd3f53a9c4445bcd53a01c54be6fc13795a`, `2302/5719 ≈ 0.402517922714`) by **`3/17717462 ≈ 1.6932 × 10^-7`**. The standalone lower bound `43/125 = 0.344` is inherited unchanged from `brownjasonlee-1`.

## Extension: unconditional both-sided-dot bases (`p D_L C D_R q`)

In `brownjasonlee-1` (`#1350`), a qualifying base $B \in \mathcal{P}$ has form $p\,D_L\,C\,q$ with $1 \le |D_L| \le 3$ and no right dots ($D_R = \emptyset$), where the last left dot $x$ is compatible with $q$, yielding alternate root $A_0 = x\,C\,q$.

We extend this family to all qualifying bases of form $B = p\,D_L\,C\,D_R\,q$ with:
- $|D_L| \ge 1$, $|D_R| \ge 0$, $|D_L| + |D_R| \le 3$,
- $x = D_L[-1]$ compatible with $q$,
- child index $k \in \{1, \dots, 100\}$ and output gap $d \le 16$,
- for $|D_R| \ge 1$: under the alternate opener $(x, q)$, the child call enters the exact exterior state `starts[zA]`, **and every state `sA` in `tails[tA]` accepts the physical right dots $D_R$ (in $x$'s local frame) and closes (`rows[sA][0][0] >= 0`)**.

This yields **824 additional bases** (`2,274` total vs `1,450` in `brownjasonlee-1`, **`+56.8%`**).

### Soundness & disjointness
1. **Acceptance of $A_0 = x\,C\,D_R\,q$ when $B \in \mathcal{A}$**: since $B$ is actual in the canonical optimum, its child $C$ is standalone canonical and therefore accepted by `starts[zA]`. Because **every** return state in `tails[tA]` accepts $D_R$ and closes, $A_0 \in \mathcal{P}$ unconditionally, regardless of which report $C$ emits inside $A_0$.
2. **Incoming gaps and probability weight**: $B$ has gap increment `add_l + add_r` (with `add_l = 3(|D_L| + e_L)`, `add_r = 3(|D_R| + e_R)`), while $A_0$ has gap increment `add_r`. The base event conditions on `p, q`, all $|D_L|$ left dots, and all $|D_R|$ right dots — `len(delayed) + |D_R| + 2` independent uniform letters outside $C$ — so the saving denominator is `4**(len(delayed) + |D_R| + 2)`.
3. **Disjointness across all `2,274` bases**: identical three-line proof as `brownjasonlee-1` (`#1350`):
   - Stripping pure wrappers from an original chain member recovers its unique non-pure base $B = p\,D_L\,C\,D_R\,q$.
   - Descending from an alternate chain member to the first actual rooted subtree hits $C$ (every intervening root, including $A_0$, pairs $q$ with $x$ and contradicts $(p, q)$), whose unique actual parent recovers $B$ and whose descent depth recovers the layer.
   - Every original member contains its non-actual non-pure base $B$, while every non-pure subtree of a selected alternate member is actual (inside $C'$).
4. **Parallel wrapper chains**: `parallel`, `alternative`, `surround` (`more = 9, extra = 4`) are completely unchanged, as the left exposed queue `delayed` and right endpoint `q` are identical for $B$ and $A_0$.
5. **Unchanged components**: grammar `build`, `minimize`, `productive`, retention tables, scalar rounding, matrix engine, compressed witness, degree-7 Taylor lower bound for $e^{-c}$, and standalone lower bound `lower()` (`43/125`) are inherited verbatim from `brownjasonlee-1`.

## Verification & Reproduction

Run with assertions enabled, Python 3.12, and NumPy 2.2.6 (no network, 1 core, < 2 GB RAM):

```bash
python3 -IB run.py
```

Expected final stdout line:

```json
{"interval": ["43/125", "1247/3098"]}
```

Exact scalar totals (divisor `2^61 * 10^13`):
- Gross price: `67572424207147681395209934906`
- Removed (savings): `1831047730712324132068565534` (up from `1817461792782434085804046940`)
- `alpha = 16435344119108839315785342343 / 5764607523034234880000000000000`
- Strict check `U^1247 * t^3098 > 1` verified in exact integer arithmetic (degree-7 Taylor lower bound for $e^{-c}$).

## Credits & References
- `brownjasonlee-1` (PR `#1350`, `59f94bd3f53a9c4445bcd53a01c54be6fc13795a`) — two-chain disjoint saving framework and standalone lower bound.
- `Moishepinto-1` (PR `#1337`, `fb0bff9e`) and `justinehler-1` (PR `#1313`) — upstream grammar, tables, witness, and matrix engine.
- Clote, Kranakis, Krizanc & Stacho (2007), *Discrete Appl. Math.* 155.
- Builds-on: `#1350`, `brownjasonlee-1`, `#1337`, `Moishepinto-1`, `#1313`, `justinehler-1`.
