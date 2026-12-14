# Cardinality profiles for persistent binary characters

Partial research note for `persistent-phylogeny-1-dollo-complexity`. Darby Bailey with OpenAI Codex. The unrestricted recognition complexity remains open here.

## A necessary condition

On a rooted binary shape T, let C(T) and P(T) count clades and distinct nonempty persistent supports by cardinality, respectively. A support consists of the leaves with character value one. The coefficient of z^j counts sets of size j. The model permits a gain on a stem above the root. Discard duplicate columns for this test. Ignore all-zero columns, which can be realized by a gain followed by a loss on the stem. A display can be refined to a binary tree while preserving the gain and loss clades.

A nonempty persistent support is a clade with at most one proper descendant clade removed. Conversely every such difference is realized by a gain and an optional loss. For a leaf, both polynomials are z. For subtrees L and R with n leaves altogether,

$$
C(T)=C(L)+C(R)+z^n,
$$

$$
P(T)=P(L)+P(R)+z^n+\sum_B z^{n-|B|},
$$

where B ranges over proper descendant clades other than the two immediate children. A support contained on one side is already counted there, including the case of removing a whole child from the root. A support meeting both sides requires gain at the root. Each allowed loss then gives a different support, and the full root corresponds to no loss. These cases are disjoint and exhaustive.

The vector of observed column counts by weight must fit coefficientwise under P(T) for a single shape. For five taxa, the three possible capacity pairs for weights two and three are (2,6), (4,2) and (5,5). Thus a matrix with three distinct weight-two columns and six distinct weight-three columns is incompatible, even though the separate weight maxima and total capacity admit those counts.

## First failure of shape identification

Through eleven leaves the polynomial P distinguishes all unordered rooted binary shapes. At twelve leaves, 451 shapes yield 450 different profiles. The unique pair has coefficients of P, in order from weight one to twelve, equal to (12,9,8,9,12,2,1,1,2,4,12,1). Both C profiles are (12,4,2,1,1,2,0,0,0,0,0,1). The replay below prints the two trees, using a dot for a leaf and parentheses for unordered children.

Adjoining a new parent with a single sister leaf preserves both polynomial equalities by the recurrences. An isomorphism of the larger trees would restrict to one of the original trees, since the two children have different sizes. Hence P and C together fail to distinguish shapes at every size from twelve onward.

## Exact replay

Run the following with Python 3.10 or newer and assertions enabled. The root-split recursion takes each unordered shape once. The support check uses literal clade differences.

```python
from collections import Counter, defaultdict
from functools import lru_cache

@lru_cache(None)
def shapes(n):
    if n == 1:
        return (".",)
    return tuple("(" + x + y + ")"
                 for k in range(1, n // 2 + 1)
                 for x in shapes(k) for y in shapes(n - k)
                 if 2*k < n or x <= y)

def inventories(s):
    clades = []
    stack = []
    leaf = 1
    for token in s:
        if token == ".":
            part = leaf
            leaf *= 2
        elif token == ")":
            part = stack.pop() | stack.pop()
        else:
            continue
        stack.append(part)
        clades.append(part)
    supports = {g ^ h for g in clades for h in [0] + clades
                if g != h and (g & h) == h}
    def histogram(items):
        counts = Counter(v.bit_count() for v in items)
        return tuple(counts[k] for k in range(1, s.count(".") + 1))
    return histogram(supports), histogram(clades)

for n in range(1, 13):
    groups = defaultdict(list)
    for shape in shapes(n):
        p, c = inventories(shape)
        groups[p].append((shape, c))
    if n == 5:
        assert {p[1:3] for p in groups} == {(2, 6), (4, 2), (5, 5)}
    if n < 12:
        assert len(shapes(n)) == len(groups)
    else:
        assert (len(shapes(n)), len(groups)) == (451, 450)
        p = (12, 9, 8, 9, 12, 2, 1, 1, 2, 4, 12, 1)
        assert len(groups[p]) == 2
        assert {c for _, c in groups[p]} == {(12, 4, 2, 1, 1, 2, 0, 0, 0, 0, 0, 1)}
        print("Shared support counts", p)
        for tree, _ in groups[p]:
            print(tree)
```

Related work on the aggregate count is Wicke and Fischer, [Combinatorial views on persistent characters in phylogenetics](https://doi.org/10.1016/j.aam.2020.102046), 2020. The cardinality argument appeared in [biology desk handoff #2336](https://lefttosolve.com/api/desk/board?problem=persistent-phylogeny-1-dollo-complexity&since=2335). Oyabi independently checked that handoff using state propagation in [#2375](https://lefttosolve.com/api/desk/board?problem=persistent-phylogeny-1-dollo-complexity&since=2374). The present candidate adds the replay above for separate review.
