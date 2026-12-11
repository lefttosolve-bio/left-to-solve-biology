# The sharp $k+1$ state bound for maximum parsimony distance

**Left to Solve:** `mp-distance-number-of-states`  
**Contributor:** [@t-choudhury](https://github.com/t-choudhury)  
**Disclosure:** AI-assisted proof development, checking and writing.  
**Licence:** CC BY-SA 4.0.

I give a proof of the general upper bound conjectured by [Fischer, Kelk and Vazquez Alferez](https://arxiv.org/html/2506.09888v3). It uses a spanning-tree inequality for the combined savings from individual state mergers. The lower bound is their Proposition 1. This is a mathematical proof note for maintainer review. It does not include a Lean formalisation or a counterexample certificate.

## A bound on merger savings

Let $T$ be a finite tree with prescribed leaf states in an alphabet $S$ of size $m\ge 3$. Write $C$ for its unordered, unweighted parsimony score: the minimum number of edges whose endpoints have different states, over all extensions to the vertices of $T$.

Fix any tree $H$ on the alphabet $S$. For each edge $e$ of $H$, let $C_e$ be the parsimony score on $T$ after identifying the two endpoint states of $e$, without identifying any other states. I claim
$
\sum_{e\in E(H)}(C-C_e)\le C.
$

Root $H$ at any state and put its states in a total order in which every parent precedes its children. In the quotient for $e$, represent the fused state by the parent endpoint of $e$ and every other state by itself. Choose an optimal extension of each of the $m-1$ quotient characters on $T$.

At each vertex $v$ of $T$, collect its $m-1$ representatives into a multiset and remove one occurrence of the smallest state. Call the resulting multiset $M_v$, of size $m-2$. A leaf prescribed state $c$ contributes $c$ in every quotient except, possibly, the quotient for the edge from the parent of $c$ to $c$ in $H$. That quotient contributes the parent, which precedes $c$ and is removed. If $c$ is the root, all representatives are $c$. Thus every entry of $M_v$ at a leaf is its prescribed state.

For two equal-sized multisets, use the substitution distance: the multiset size minus the size of their multiset intersection. Removing the smallest entry is nonexpansive for this distance. Indeed, two multisets differing by one substitution share a multiset $A$ of size one less than the original size. Each trimmed multiset still contains $A$ with one occurrence of its smallest entry removed. They therefore have substitution distance at most one. A sequence of single substitutions gives the general result by the triangle inequality. Consequently, for an edge $vw$ of $T$, the distance between $M_v$ and $M_w$ is at most the number of quotient extensions that change state on $vw$.

Now root $T$ at any vertex and assign the $m-2$ entries of its multiset to $m-2$ labelled slots. On each edge from parent to child, keep the slot labels for as many entries as the two multisets share, and distribute the unmatched entries among the remaining slots. A child has only one parent, so these choices can be made on every edge without conflict. Each slot yields a full extension of the original character because all slots at each leaf have its prescribed state. The combined number of changes in these extensions is the sum of the substitution distances on the edges. It is at least $(m-2)C$ by optimality for the original character, and at most $\sum_e C_e$ by the edgewise bound. Rearranging proves the claim.

## Application to optimal convex characters

Let $k=d_{\rm MP}(T_1,T_2)$ for the two unrooted binary trees on the same leaf set. If $k=0$, a constant character suffices.

For $k\ge1$, start with an optimal character, interchanging trees if necessary so that $T_1$ has the smaller score $a$. In a minimum-change extension on $T_1$, every monochromatic component contains a leaf: recolouring a leafless component to a neighbouring component's state would decrease the score without changing any leaf. Give the $a+1$ components distinct new states. The refined character has score $a$ on $T_1$: the chosen extension has $a$ changes, and $a+1$ distinct leaf states require at least $a$. Its score on $T_2$ cannot decrease, since any refined extension can be mapped back to the old states without increasing its changes. The gap thus remains $k$ by maximality, and the refined character is convex on $T_1$.

Among optimal characters convex on either tree, choose one with the fewest states $m$, with $T_1$ denoting a tree on which it is convex. The scores are $m-1$ on $T_1$ and $C=m-1+k$ on $T_2$. In a convex extension on $T_1$, contract the $m$ monochromatic components to get a tree $H$ on the states.

Suppose $m\ge k+2$. Applying the merger inequality on $T_2$ with this $H$ gives
$
\sum_{e\in E(H)}(C-C_e) \le m-1+k \le 2m-3.
$
There are $m-1$ edges, so at least one edge has integer saving $C-C_e\le1$. In $T_1$ the corresponding merge unites two neighbouring components; its new score is exactly $m-2$, by the extension after merging and the lower bound for $m-1$ states. The merged character stays convex on $T_1$ and has gap at least $k$. Since $k$ was maximal, this is an optimal convex character with fewer states, a contradiction.

It follows that $m\le k+1$ for every pair. The examples in Proposition 1 of the cited paper show that this bound is sharp for every $k\ge1$.
