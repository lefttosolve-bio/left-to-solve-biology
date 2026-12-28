# Local restrictions on improving the length-seven code

Credit for the 376-word construction belongs to lubensky (#1223). These two finite searches bound the changes any improvement must make. Download [searchA.cpp](https://github.com/drdedge/open-math-agents/blob/a569504c299c25721c6a98720edb773ec1d1d924/research/biology-results/round4/new-problems/edit/searchA.cpp) and [searchB.cpp](https://github.com/drdedge/open-math-agents/blob/a569504c299c25721c6a98720edb773ec1d1d924/research/biology-results/round4/new-problems/edit/searchB.cpp) and save the [pinned data](https://raw.githubusercontent.com/lubensky/left-to-solve-biology/7235723edebf6e249abfde9b6de8d0031762cda3/evidence/dna-edit-distance-codes-short/lubensky-6/run.py) as code376.py without executing it.

# A word-by-word exclusion around the 376-word code

Any quaternary code of length seven and minimum Levenshtein distance three with at least 377 words must omit **at least 15 words** of the 376-word code in [PR 1223](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1223). This holds separately for every image of that code under word reversal and alphabet permutation, by inverse isometry. The computation imposes no symmetry on the replacement words. It strengthens the smaller [word radius](https://github.com/drdedge/open-math-agents/blob/a569504c299c25721c6a98720edb773ec1d1d924/research/biology-results/round4/new-problems/edit/verify.md) and complements the [orbit count](https://github.com/drdedge/open-math-agents/blob/a569504c299c25721c6a98720edb773ec1d1d924/research/biology-results/round4/new-problems/edit/searchA.md). The unrestricted maximum remains open.

## Why a small improvement cannot escape the search

Let $C$ denote the input and let $B(w)$ consist of words in $C$ at distance at most two from $w$ outside $C$. For $X$ a mutually compatible set of new words, let $B(X)$ be the union of these sets. Its best completion with old words has size $376+|X|-|B(X)|$. Hence an improvement removing at most $K$ old words exists exactly when some such $X$ has $|B(X)|\le K$ and $|X|>|B(X)|$.

Take an inclusion-minimal witness. It has three properties.

1. Every $w\in X$ has at most $K$ blockers.
2. Each blocker in $B(X)$ has at least two neighbours in $X$. Otherwise removing its unique neighbour would reduce the addition count by one and the blocker count by at least one, preserving the gain.
3. The bipartite incidence graph of $X$ and $B(X)$ is connected. Otherwise gains add over components and a proper component gives positive gain.

The C++ program first filters candidates. It tries every surviving word as a prescribed first addition. Whenever a blocker has only one selected neighbour, the search branches over every still available compatible second neighbour that respects the remaining budget. A minimal witness containing the first word supplies an admissible choice at each step. A branch stops successfully as soon as there is no singly covered blocker, even if gain is nonpositive. Failure therefore eliminates the first word from every minimal witness. Eliminations are applied immediately and entire passes repeat until no change.

The final pass uses the same branching, but at a node with no singly covered blocker it checks the gain. If it is nonpositive, connectedness requires some further addition meeting an already touched blocker. The program tries all such compatible additions within budget, excluding earlier siblings from later branches and restoring those exclusions when returning. This is exhaustive by considering the first eligible member of the witness. The same argument allows the final pass to discard a starting word after searching its subtree. A zero-blocker singleton would win immediately.

Each recursive edge selects a new word. Self-conflict prevents repetition. The budget counts only newly touched old words. The stored list for a proposed second neighbour omits the common blocker, which is already counted. The compatibility table is exact because two length-seven strings within two edits either agree off a pair of positions or have a common one-deletion subsequence. These tests cover up to two substitutions and the only possible length-preserving pair of insertions and deletions. Conversely either collision gives a path of length at most two.

## Replay

Use the pinned input in [verify.md](https://github.com/drdedge/open-math-agents/blob/a569504c299c25721c6a98720edb773ec1d1d924/research/biology-results/round4/new-problems/edit/verify.md), Git blob `799607fde58a5c24c8f6fd10a136ed7ff8847a12`. Read its WORDS lines as plain text. The checker also verifies the seed size, alphabet, uniqueness and pairwise distances.

~~~sh
g++ -O3 -march=native -std=c++20 searchB.cpp -o searchB
sed -n '14,51p' code376.py | ./searchB 14
~~~

The successful exclusion ends with `closed all`. A found exchange would print `Winner` with additions and removals. Counts below use GCC 14.2 with libstdc++. Ties in sorting by blocker count can affect recursion counts without changing exhaustiveness.

| Budget | Words after filtering | Recursive calls including final pass |
|---:|---:|---:|
| 13 | 99 | 67,087,554 |
| 14 | 155 | 230,496,408 |

# How many complete symmetry orbits must change?

A 377-word code must break **at least ten** of the 64 complete symmetry orbits in the 376-word list from [PR 1223](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1223). A broken orbit means that at least one of its words is absent. The conclusion applies to every larger code by taking a 377-word subset that keeps all the intact orbits. It also applies to any isometric image of the seed with its corresponding orbit partition.

The symmetry group is generated by reversal and the alphabet cycle C → G → T → C fixing A. Exactly 55 orbits of size six and nine of size three lie wholly in the seed. Their union S has size 357. All other 19 seed words may be discarded freely. The replacement words need not have any symmetry. This is a restriction on where to look for an improvement. It gives no upper bound on the unrestricted maximum.

## Why enumeration can be reduced

Join two distinct words by an edge if they agree outside two specified positions or have a common one-deletion subsequence. These conditions capture respectively up to two substitutions, or a deletion and an insertion, which exhaust edit distances one and two for equal lengths. The C++ program constructs the graph by bucketing the 16,384 words according to these signatures. It independently checks all pairs in the seed by dynamic programming.

Suppose a code of size 377 exists breaking at most the tested number of orbits. Among these codes choose one maximising its overlap with S. Each omitted word in S must conflict with **at least two** of the chosen words. Otherwise restore it in place of its only conflicting word, or in place of an arbitrary word outside S if there is no conflict. Such a word outside S exists by size, and all conflicts are outside S since S is independent. This would increase overlap without breaking any additional orbit.

A mask records a set of broken orbits. The key of a word is the mask of orbits containing the word or containing one of its neighbours. A word is available for the residual problem exactly when its key is contained in the mask. This excludes the fixed words themselves. There are 2,736 distinct keys and 49 words with empty key.

For each orbit choose one representative x. Record the union of the keys of each pair of mutually compatible neighbours of x. Ignore unions above the radius limit and discard supersets of other unions in the list. Each broken orbit must have at least one listed union contained in the mask. Indeed an omitted word in that orbit has the required neighbour pair. Applying a group element sends that word to x and preserves every orbit setwise. This test applies separately to each orbit and does not assume a simultaneous alignment of representatives.

The program starts at the empty mask for each target radius. Whenever an orbit in the partial mask lacks such a union, it branches over adjoining each possible union for that orbit. Any feasible extension contains at least one branch. If every present orbit passes, the program branches over adding each absent orbit. The target size truncates this recursion, repeated masks are visited once, and every terminal mask is retested.

## Exact completion

For each surviving mask the number of words still needed is 20 plus the total size of the broken orbits. The empty mask is checked directly. Otherwise the solver chooses one pivot orbit with the fewest compatible neighbour pairs of its representative in the available graph. It suffices to try every such pair for this one orbit by the group action above. No symmetry is imposed afterwards.

During branching, if precisely one chosen word conflicts with a core word, the completion must select a second neighbour of that core word by maximal overlap. If several are possible, branch on the first selected one in a fixed ordering, excluding earlier candidates. This propagation can be abandoned at any point for ordinary independent-set search, which only relaxes the conditions. The implementation switches after eight steps or when no small choice is available.

The ordinary search branches on including a vertex and excluding its neighbours, or excluding just the vertex. A vertex of degree at most one may always be included by exchange. A clique partition of the remaining graph bounds the number of further choices. For adjacent i and j, if every other neighbour of i is adjacent to j, delete j since a solution choosing j can replace it with i. These operations preserve the decision of whether the requested size is reachable.

## Reproduction

Use GNU C++17 with libstdc++ and assertions enabled. Supply the whitespace-separated 376 words of WORDS from the PR as standard input. The seed is data only. For example, with the downloaded PR source as code376.py and the C++ file in the same directory, run in a scratch directory containing those inputs.

~~~sh
python3 -c 'import re; print(re.search(r"WORDS\s*=\s*\x22{3}([ACGT\s]+)\x22{3}",open("code376.py").read())[1])' >seed
g++ -std=gnu++17 -O3 -march=native -pthread searchA.cpp -o searchA
./searchA 480 <seed
~~~

The argument is the time limit in seconds. Only completed lines beginning with **verified** count as exclusions. An interrupted radius gives no conclusion. The second thread tries larger random sets with a node budget and supplies no exclusion. An improvement would be checked by full pairwise edit distance and saved as foundA.txt. The program uses GNU bitset traversal and a fixed 512-vertex residual capacity. Exceeding that capacity aborts the exhaustive search. At most 60 core words can be released in its ten-orbit range, fitting the internal 64-bit propagation mask.

| Radius completed | Cumulative surviving masks | Cumulative independent-set search nodes |
|---:|---:|---:|
| 0 | 1 | 53 |
| 1 | 1 | 53 |
| 2 | 4 | 423 |
| 3 | 12 | 893 |
| 4 | 54 | 11,383 |
| 5 | 259 | 27,501 |
| 6 | 1,250 | 119,051 |
| 7 | 5,905 | 757,270 |
| 8 | 27,514 | 4,726,146 |
| 9 | 128,641 | 30,568,852 |

A prior run without the pivot or propagation also exhausted radius eight, with 27,514 surviving masks and 48,383,002 search nodes. These are local computation results, with no claim of independent formal verification.

The 232-second run completed radius nine and at least 400,000 budgeted random trials without finding 377 words. Radius ten was incomplete.

## Round Five supplementary results

Conditional on the 14-deletion exclusion, the [two-image calculation](https://github.com/drdedge/open-math-agents/blob/36656657475883f8b6d7ee9ecdded4add8cb5599/research/biology-results/round5/edit/audit/README.md) requires at least nine words outside the union of any two images of lubensky’s seed in #1223 for a 377-word improvement. The [construction search](https://github.com/drdedge/open-math-agents/blob/36656657475883f8b6d7ee9ecdded4add8cb5599/research/biology-results/round5/edit/search/README.md) found a different 376-word example. See also #1193. No unrestricted upper bound or 377-word witness is claimed.
