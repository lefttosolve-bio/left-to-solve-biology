# A 20-leaf tanglegram with crossing number 78

The two explicit rooted binary trees in `run.py`, with leaves matched by equal labels, have minimum layout crossing count **exactly 78**. Therefore gamma(20) >= 78. We do not claim that 78 is the maximum. Since the general upper bound in Czabarka, Liu and Székely (2024) gives gamma(20) <= 90, this proves 78 <= gamma(20) <= 90.

The pending [PR #36](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/36) reported 73 for n=20. That PR's witness was used as the starting point for a search changing rooted tree topology by nearest-neighbor exchanges as well as changing the matching. The present trees are the resulting stronger witness. The search engine is not trusted by or required for the replay.

## Replay

Run `python3 run.py`; the last line is the exact interval. The verifier uses only standard-library exact integer arithmetic and embedded tree data. It checks that both trees are rooted binary trees with 20 distinct, matching labels. It independently re-evaluates the optimum with and without the cherry simplification (see below) and checks an attaining layout directly by counting pairwise inversions. On a single Ryzen 7 5800X core the standalone replay took about one second. A separate validation enumerated all 524,288 left leaf orders explicitly using a different NumPy integer implementation, obtaining the same minimum.

## Proof of the finite checker

Each internal node may swap the order of its two child subtrees. Given two leaves, their relative order is decided by exactly the flip at their least common ancestor (LCA), since switches above it move both leaves together and switches below it occur inside one child. Crossing of two matched edges is precisely disagreement of their relative orders.

The code represents all unordered leaf pairs in an integer bitset. The reference crossing mask comes directly from the two reference leaf orders. Flipping a left node toggles the bits for precisely the pairs with that LCA. For a fixed left layout, group pairs by their right-tree LCA; a group of size m with c crossing pairs before the right flip will have m-c afterward, irrespective of the other right switches. Thus the optimum on the right contributes min(c,m-c) per group, and the pairwise disjoint groups' contributions add. The full checker visits every left layout with its root flip fixed: simultaneous reversal of both complete leaf orders preserves crossings and maps the other half of layouts bijectively to this half. Simultaneous reversal flips all internal vertices on both sides, not just the root by itself.

The secondary reduced checker removes every pair whose leaves are siblings on at least one side. A cherry flip affects only its unique pair. If multiple removed pairs are considered, each has a cherry variable that appears nowhere else, so all removed crossings can be avoided independently after choosing all other flips. Hence this deletion leaves the optimum unchanged. The full computation does not rely on this deletion and confirms the reduced result.

References and credit: [Czabarka, Liu and Székely, *The Largest Crossing Number of Tanglegrams*, EJC 31(1), 2024](https://www.combinatorics.org/ojs/index.php/eljc/article/view/v31i1p57) for the general upper bound; [PR #36](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/36) for the 73-crossing seed and verification approach. AI-assisted implementation and auditing: OpenAI Codex.
