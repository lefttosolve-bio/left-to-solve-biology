# Closed three-braid unknotting number is three for $10_{47}$, $10_{79}$, and $10_{100}$

**Scope.** Among the ten unresolved 10-crossing knots, exactly three have braid index $3$: $10_{47}$, $10_{79}$, and $10_{100}$. We prove that for each of these three knots, **no closed three-strand braid word of any (unbounded) length** can be converted to a three-strand braid representative of the unknot by two crossing (letter) switches. Since three switches suffice on the standard 10-crossing braid words, the closed three-braid unknotting number is **exactly $3$** for $10_{47}$, $10_{79}$, and $10_{100}$.

This is a **restricted** unknotting obstruction, submitted as a standalone mathematical research note for maintainer review (not an ordinary unknotting-number interval for the certified-computation contract). The ordinary unknotting numbers $u(10_{47}), u(10_{79}), u(10_{100}) \in \{2, 3\}$ remain open: any two-crossing unknotting sequence for these three knots must leave the class of closed three-braid diagrams (e.g., passing through a non-3-braid diagram or stabilizing to $\ge 4$ strands). This complements [PR #314 (`TheBeems-1.md`)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/314), which proved the analogous restricted minimum of $3$ within two-bridge knots for $10_6$ and $10_{11}$.

## 1. Standard 3-braid words and Birman–Menasco reduction

Let $B_3 = \langle a, b \mid aba = bab \rangle$ be the three-strand Artin braid group (writing $a = \sigma_1$, $b = \sigma_2$). From KnotInfo (`braid_notation`), the three braid-index-$3$ targets have standard 10-crossing 3-braid words:

| Knot | Standard 3-braid word $g$ | Exponent sum $E(g)$ | Determinant $\det(K)$ | Reduced Burau $\Delta_K(t)$ coefficients |
|---|---|---:|---:|---|
| $10_{47}$ | $a^{-5} b a^{-2} b^2$ | $-4$ | $41$ | `[1, -3, 6, -7, 7, -7, 6, -3, 1]` |
| $10_{79}$ | $a^{3} b^{-2} a^{2} b^{-3}$ | $0$ | $61$ | `[1, -3, 7, -12, 15, -12, 7, -3, 1]` |
| $10_{100}$ | $a^{-3} b a^{-2} b a^{-2} b$ | $-4$ | $65$ | `[1, -4, 9, -12, 13, -12, 9, -4, 1]` |

Each knot is prime with crossing number $10$, bridge number $3$, braid index $3$, and determinant $> 10$ (so none is a $(2, k)$ torus knot, unlink, or split/composite link). By the **Birman–Menasco classification of closed 3-braids** (*Pacific J. Math.* 161 (1993), Theorem 1; restated in [arXiv:0802.1072](https://arxiv.org/pdf/0802.1072)), every 3-braid representative of an oriented link of braid index $3$ belongs to a unique conjugacy class in $B_3$ up to braid-preserving flypes $a^u b^v a^w b^e \leftrightarrow a^u b^e a^w b^v$ ($e = \pm 1$). Notice that a flype reverses the word up to cyclic rotation: $\operatorname{rev}(a^u b^v a^w b^e) = b^e a^w b^v a^u \sim a^u b^e a^w b^v$. Reversing a word preserves the crossing-switch problem; reversing knot orientation corresponds to word reversal composed with generator swap $a \leftrightarrow b$ (which is inner in $B_3$, conjugation by $\Delta = aba$); and taking the mirror image negates every letter and every switch sign, also preserving the switch problem. Thus every closed 3-braid diagram of $K$ (of arbitrary unbounded word length) represents a conjugacy class in $B_3$ equivalent under these symmetries to $g$.

By the same classification, every closed 3-braid representative of the unknot destabilizes to a 2-braid unknot and is therefore conjugate in $B_3$ to one of $a^{\pm 1} b^{\pm 1}$, with exponent sum in $\{-2, 0, +2\}$.

## 2. Group equation and passage to $C_2 * C_3$

Switching a single letter $x \in \{a^{\pm 1}, b^{\pm 1}\}$ to $x^{-1}$ inside a braid word $w = P x Q$ produces $P x^{-1} Q = (P x^{-2} P^{-1}) w$. Since $a$ and $b$ are conjugate in $B_3$ (via $\Delta = aba$), any two letter switches of original signs $s, t \in \{+1, -1\}$ transforming a conjugate of $g$ into a 3-braid unknot $U$ yield an identity in $B_3$ of the form

$$
g^{-1} \cdot (c_1 a^{2s} c_1^{-1}) \cdot (c_2 a^{2t} c_2^{-1}) \cdot (c_3 U c_3^{-1}) = 1
$$

for some $c_1, c_2, c_3 \in B_3$ (the order of the conjugate factors is immaterial because $AB = B(B^{-1}AB)$). Taking exponent sums gives

$$
E(U) = E(g) - 2s - 2t \equiv E(g) \pmod{4}.
$$

Since $E(U) \in \{-2, 0, +2\}$ and $E(g) \in \{-4, 0\}$, this forces $E(U) = 0$ in all three cases — hence $U$ is conjugate in $B_3$ to $a b^{-1}$ (note $(aba)(a b^{-1})(aba)^{-1} = b a^{-1} \sim a^{-1} b$) — and forces the unordered switch signs:
- for $10_{47}$ and $10_{100}$ ($E(g) = -4$): $s = t = -1$, so the four boundary conjugacy classes are $(g^{-1},\, a^{-2},\, a^{-2},\, a b^{-1})$;
- for $10_{79}$ ($E(g) = 0$): $\{s, t\} = \{+1, -1\}$, so the four boundary conjugacy classes are $(g^{-1},\, a^{2},\, a^{-2},\, a b^{-1})$.

Now set $X = aba$ and $Y = ab$, giving the presentation $B_3 = \langle X, Y \mid X^2 = Y^3 \rangle$. Quotienting by the central element $\Delta^2 = X^2 = Y^3$ produces the modular group

$$
B_3 / \langle \Delta^2 \rangle \cong C_2 * C_3 = \langle X, Y \mid X^2 = 1,\; Y^3 = 1 \rangle,
$$

in which $a = Y^{-1} X$, $a^{-1} = X Y$, $b = X Y^{-1}$, $b^{-1} = Y X$. In $C_2 * C_3$, every cyclically reduced non-trivial boundary word alternates $X Y^{r_1} X Y^{r_2} \cdots X Y^{r_k}$ with $r_j \in \{+1, -1\}$. The cyclically reduced $Y$-exponent gap tuples for our three knots are:

- $10_{47}$: `((-1,-1,-1,-1,1,1,-1,-1,1,-1), (1,1), (1,1), (1,-1))` (total $16$ occurrences of $X$)
- $10_{79}$: `((-1,-1,1,1,-1,-1,1,1,1,-1), (-1,-1), (1,1), (1,-1))` (total $16$ occurrences of $X$)
- $10_{100}$: `((-1,-1,1,-1,-1,1,-1,-1,1,-1), (1,1), (1,1), (1,-1))` (total $16$ occurrences of $X$)

## 3. Oriented 4-punctured sphere / planar ribbon-graph obstruction

Suppose a product of four conjugates $\prod_{j=0}^3 c_j w_j c_j^{-1} = 1$ holds in $C_2 * C_3$. Let $K = \mathbb{R}P^2 \vee K_3$ be the wedge at a basepoint $*$ of the presentation 2-complexes of $\langle X \mid X^2 \rangle$ and $\langle Y \mid Y^3 \rangle$. Realize the relation as a continuous map $f: \Sigma \to K$ from the oriented 4-punctured sphere $\Sigma = S^2 \setminus \bigsqcup_{j=0}^3 \mathring{D}_j$ whose oriented boundary loops read $w_0, w_1, w_2, w_3$.

Let $\ell \subset \mathbb{R}P^2 \setminus \{*\}$ be a projective line crossed transversely once by the generator loop $X$. Putting $f$ in general position near $\ell$, the preimage $f^{-1}(\ell)$ is a closed 1-submanifold properly embedded in $\Sigma$: a disjoint union of simple closed curves and $E = n/2 = 8$ properly embedded arcs pairing the $n = 16$ occurrences of $X$ on $\partial\Sigma$.

Cap the four boundary circles with vertex disks ($V = 4$) and thicken the $E = 8$ arcs into untwisted ribbons in the oriented sphere $S^2$, obtaining a planar ribbon graph $R$ with $c$ connected components. By Euler's formula on $S^2$, each component has genus $0$, so $R$ has exactly

$$
F = E - V + 2c = 4 + 2c
$$

boundary cycles, computed by iterating $i \mapsto \operatorname{mate}[\operatorname{succ}[i]]$ around the oriented boundary gaps. The complementary connected components $P_1, \dots, P_m$ of $S^2 \setminus R$ form a bipartite incidence graph with the $c$ components of $R$ (with $F$ edges corresponding to the $F$ boundary cycles). Since $S^2$ is connected and simply connected, this bipartite graph is a tree, so $m = F - c + 1$; equivalently, partitioning the $F$ boundary cycles into the $m$ pieces requires exactly $c - 1$ merges, never merging two cycles from the same ribbon component, and yielding a connected incidence graph.

Finally, compose $f$ with the quotient map $\pi: \mathbb{R}P^2 \vee K_3 \to K_3$ collapsing all of $\mathbb{R}P^2$ to $*$. Every cut arc (and every circle component of $f^{-1}(\ell)$) maps into $\mathbb{R}P^2$ and hence to $*$. Thus on each piece $P_k$, the map $\pi \circ f|_{P_k}: (P_k, \partial P_k \setminus \text{gaps}) \to (K_3, *)$ sends the boundary homology class $[\partial P_k] = 0 \in H_1(P_k; \mathbb{Z})$ to zero in $H_1(K_3; \mathbb{Z}) \cong \mathbb{Z}/3\mathbb{Z}$. Hence **every complementary piece $P_k$ must have total $Y$-exponent sum $\equiv 0 \pmod{3}$**.

## 4. Exhaustive verification and exact upper bound of 3

We enumerate all $(16 - 1)!! = 2{,}027{,}025$ perfect matchings of the $16$ occurrences of $X$:
- Exactly $90{,}090$ matchings satisfy the planar ribbon-graph Euler count $F = 4 + 2c$.
- After the preliminary nonzero-residue count filter ($\le 2(c - 1)$ nonzero cycles): `0` survive for $10_{47}$, `22` for $10_{79}$, and `0` for $10_{100}$.
- After requiring a valid connected tree grouping of the $F$ cycles into $F - c + 1$ zero-residue pieces: **`0` survive for all three knots** (`{47: 0, 79: 0, 100: 0}`).

Two positive controls with known 2-switch unknottings — $a^{-5} b$ (exponent sum $-4$, switching positions 1, 2) and $a^3 b^{-3}$ (exponent sum $0$, switching positions 1, 4) — pass the exact same verifier with `80` and `44` surviving planar groupings, respectively.

For the upper bound of $3$, switching 1-based positions `(1, 2, 3)` in $10_{47}$, `(1, 2, 8)` in $10_{79}$, and `(1, 2, 5)` in $10_{100}$ produces words conjugate in $C_2 * C_3$ to $ab$, $a^{-1} b^{-1}$, and $ab$ respectively, with matching exponent sums ($+2$, $-2$, $+2$). Because the kernel $\langle \Delta^2 \rangle = \langle X^2 \rangle$ of $B_3 \to C_2 * C_3$ has exponent sum $6$ per generator, matching cyclic normal form in $C_2 * C_3$ together with equal exponent sum certifies exact conjugacy in $B_3$.

## 5. Independent reproducible verifiers

Both verifiers below use exact integer arithmetic only (zero floating-point operations).

- **Python verifier (`three_braid_obstruction.py`)**: tested in the official network-disabled 1-CPU Python 3.12 Docker sandbox (`lts-biology-run:ba0c7bb96b07`), completing in `14.3 s` with zero survivors for $10_{47}, 10_{79}, 10_{100}$ and verifying both positive controls and all three 3-switch unknotting sequences.
- **Independent C++ verifier (`crosscheck.cpp`)**: independently enumerates all `2,027,025` matchings using reversed boundary orientation and direct set-partition search over the $F$ cycles (`clang++ -std=c++17 -O3 crosscheck.cpp -o crosscheck && ./crosscheck`), reproducing `2027025 90090` and `(raw, grouped) = (0, 0), (22, 0), (0, 0)` in `3.7 s`.

### Verifier 1: `three_braid_obstruction.py` (pure Python 3.12 stdlib)

```python
from itertools import combinations

WORDS = {
    47: (-1, -1, -1, -1, -1, 2, -1, -1, 2, 2),
    79: (1, 1, 1, -2, -2, 1, 1, -2, -2, -2),
    100: (-1, -1, -1, 2, -1, -1, 2, -1, -1, 2),
}


def exponent(w):
    return sum(1 if x > 0 else -1 for x in w)


def inverse(w):
    return tuple(-a for a in reversed(w))


def cyclic(w):
    # X is encoded by 0. Nonzero entries are powers of Y.
    gen = {1: (-1, 0), -1: (0, 1), 2: (0, -1), -2: (1, 0)}
    v = [s for a in w for s in gen[a]]
    while len(v) > 1:
        for i in range(len(v)):
            if bool(v[i - 1]) == bool(v[i]):
                v = v[i:] + v[:i]
                a, b = v.pop(), v.pop(0)
                if a and a == b:
                    v.append(-a)
                break
        else:
            break
    return min((tuple(v[i:] + v[:i]) for i in range(len(v))), default=())


def gaps(w):
    v = cyclic(w)
    assert len(v) >= 2 and len(v) % 2 == 0
    if v[0]:
        v = v[1:] + v[:1]
    assert all(a == 0 for a in v[::2]) and all(v[1::2])
    return v[1::2]


def boundary(w):
    s = {0: 1, -4: -1}[exponent(w)]
    words = (inverse(w), (s, s), (-1, -1), (1, -2))
    assert sum(map(exponent, words)) == 0
    return tuple(map(gaps, words))


def matchings(unused, mate):
    if not unused:
        yield mate
        return
    i, rest = unused[0], unused[1:]
    for k, j in enumerate(rest):
        mate[i], mate[j] = j, i
        yield from matchings(rest[:k] + rest[k + 1 :], mate)


def partitions(faces, merges):
    # A face carries the bit mask of its ribbon component and a residue.
    if not merges:
        yield faces
        return
    for i, (a, r) in enumerate(faces):
        for j in range(i):
            b, s = faces[j]
            if a & b:
                continue  # would make a cycle in the incidence tree
            yield from partitions(
                faces[:j] + faces[j + 1 : i] + faces[i + 1 :] + [(a | b, (r + s) % 3)],
                merges - 1,
            )


def connected(groups):
    reached = 1
    for _ in range(4):
        for mask, _ in groups:
            if reached & mask:
                reached |= mask
    return reached == 15


def test(words):
    rows = {k: boundary(w) for k, w in words.items()}
    lengths = tuple(map(len, next(iter(rows.values()))))
    assert all(tuple(map(len, row)) == lengths for row in rows.values())
    residues = {k: sum(row, ()) for k, row in rows.items()}
    vertex, succ = [], []
    for j, length in enumerate(lengths):
        h = len(vertex)
        vertex.extend([j] * length)
        succ.extend([h + (i + 1) % length for i in range(length)])
    n = len(vertex)
    total = planar = 0
    raw = dict.fromkeys(words, 0)
    passes = dict.fromkeys(words, 0)
    for mate in matchings(tuple(range(n)), [0] * n):
        total += 1
        components = [1, 2, 4, 8]
        for i in range(lengths[0], n):
            a, b = components[vertex[i]], components[vertex[mate[i]]]
            if a != b:
                components = [x | a | b if x & (a | b) else x for x in components]
        c = len(set(components))
        need = n // 2 - 4 + 2 * c
        remaining = (1 << n) - 1
        cycles = []
        while remaining:
            j = (remaining & -remaining).bit_length() - 1
            cycle = []
            while remaining & (1 << j):
                remaining ^= 1 << j
                cycle.append(j)
                j = mate[succ[j]]
            cycles.append(cycle)
            if len(cycles) + remaining.bit_count() < need:
                break
        if remaining or len(cycles) != need:
            continue
        planar += 1
        for k, r in residues.items():
            faces = [
                (components[vertex[f[0]]], sum(r[i] for i in f) % 3) for f in cycles
            ]
            if sum(bool(z) for _, z in faces) > 2 * (c - 1):
                continue
            raw[k] += 1
            if any(
                all(z == 0 for _, z in group) and connected(group)
                for group in partitions(faces, c - 1)
            ):
                passes[k] += 1
    count = 1
    for i in range(1, n, 2):
        count *= i
    assert total == count
    print(
        "matchings",
        total,
        "planar",
        planar,
        "after residue count",
        raw,
        "after grouping",
        passes,
        flush=True,
    )
    return passes


def upper(w, changes):
    for indices in combinations(range(len(w)), changes):
        v = tuple(-x if i in indices else x for i, x in enumerate(w))
        for u in [(1, 2), (1, -2), (-1, 2), (-1, -2)]:
            if exponent(v) == exponent(u) and cyclic(v) == cyclic(u):
                return tuple(i + 1 for i in indices), u
    raise ValueError("no switch set")


if __name__ == "__main__":
    # Controls with two known switches, one for each exponent case.
    for w in [(-1,) * 5 + (2,), (1,) * 3 + (-2,) * 3]:
        print("control", w, upper(w, 2))
        assert test({0: w})[0] > 0
    for k, w in WORDS.items():
        print(k, boundary(w), "three switches (one-based), unknot word", upper(w, 3))
    results = test(WORDS)
    if any(results.values()):
        raise ValueError("obstruction failed")
    print("Restricted minimum is three for all three knots.")
```

### Verifier 2: `crosscheck.cpp` (independent C++17 enumerator)

```cpp
// Independent enumeration using reversed boundary cycles and explicit set partitions.
#include <algorithm>
#include <iostream>
using namespace std;

int partner[16], nextpos[16], cnt[3], nmap, nplane, raw[3];
int vertex(int j) { return j < 10 ? 0 : (j - 8) / 2; }
const char *seq[3] = {
    "-----+--++++++-+",
    "+++--++-----++-+",
    "---+--+--+++++-+",
};
int component[4], face[16], fcount, chosen[16], value[16];

bool group(int i, int count, int limit) {
    if (count > limit || count + fcount - i < limit) return false;
    if (i == fcount) {
        int sums[16] = {}, reached = 1;
        for (int j = 0; j < 16; j++) sums[chosen[face[j]]] += value[j];
        for (int x : sums) if (x % 3) return false;
        for (int k = 0; k < 4; k++) {
            for (int j = 0; j < 16; j++) if (reached >> vertex(j) & 1) {
                reached |= 1 << vertex(partner[j]);
                for (int h = 0; h < 16; h++)
                    if (chosen[face[h]] == chosen[face[j]])
                        reached |= 1 << vertex(h);
            }
        }
        return reached == 15;
    }
    for (int h = 0; h <= count; h++) {
        chosen[i] = h;
        if (group(i + 1, count + (h == count), limit)) return true;
    }
    return false;
}

void check() {
    nmap++;
    for (int i = 0; i < 4; i++) component[i] = i;
    for (int i = 0; i < 16; i++) {
        int a = component[vertex(i)], b = component[vertex(partner[i])];
        for (int &j : component) if (j == a) j = b;
    }
    int cc = 0;
    for (int i = 0; i < 4; i++) cc += component[i] == i;
    fill(face, face + 16, -1);
    fcount = 0;
    for (int i = 0; i < 16; i++) if (face[i] < 0) {
        int j = i;
        do { face[j] = fcount; j = partner[nextpos[j]]; } while (i != j);
        fcount++;
    }
    if (fcount != 4 + 2 * cc) return;
    nplane++;
    for (int k = 0; k < 3; k++) {
        int sums[16] = {};
        for (int j = 0; j < 16; j++)
            sums[face[j]] += (value[j] = seq[k][j] == '+' ? 1 : -1);
        int nr = 0;
        for (int x : sums) nr += x % 3 != 0;
        if (nr <= 2 * (cc - 1)) raw[k]++;
        if (group(0, 0, fcount - cc + 1)) cnt[k]++;
    }
}

void generate(int m) {
    if (!m) { check(); return; }
    int i = __builtin_ctz(m);
    m ^= 1 << i;
    for (int j = m; j; j &= j - 1) {
        int h = __builtin_ctz(j);
        partner[i] = h;
        partner[h] = i;
        generate(m ^ (1 << h));
    }
}

int main() {
    for (int i = 0; i < 16; i++) nextpos[i] = i < 10 ? (i + 1) % 10 : i ^ 1;
    generate(65535);
    cout << nmap << " " << nplane << "\n";
    for (int k = 0; k < 3; k++) cout << raw[k] << " " << cnt[k] << "\n";
}
```
