# A lower bound of 9 for and-nets

The certificate excludes every dimension from 1 through 8 by exhaustive search. It also checks the known upper bound 12. The remaining possibilities are 9, 10, 11 and 12.

Run `python3 -I run.py` using Python 3.10 or later. Only the standard library is needed. Sets are encoded by integer masks starting with vertex 0. No external graph tables, solver output or precomputed pruning decisions are used.

## Why the enumeration covers a smallest counterexample

Suppose a smallest counterexample has dimension $n$. Identify states with their sets of ones. Fixing some variables and dropping their equations preserves the absence of local negative cycles. Every surviving arc is present with the same sign at the extended state. Restricted components are conjunctions or constant zero. We can eliminate constant components by substitution until the remaining network is an and-net, possibly on no vertices. Thus every restriction fixing at least one variable has a solution of all the remaining equations by minimality. Substituted constants can be restored in reverse order. In particular, there are no constant components in the counterexample.

The positive arcs form a DAG. Otherwise setting all vertices on a positive cycle to zero satisfies those equations regardless of the other bits, and solving the restriction gives a fixed point. This also excludes positive loops. A negative loop would be local whenever all other literals in its row hold.

Write $A_i$ for the strict positive ancestors of $i$, and $D_i=A_i\cup\{i\}$. For every $i$, set $i$ to zero and solve the other equations, obtaining $s$. We must have $f_i(s)=1$, so by induction along positive paths all of $A_i$ are in $s$. Every row in $D_i$ outputs one. No negative arc can join two members of $D_i$. Its tail could only be $i$, since every other member is on. But an arc from $i$ to an ancestor and a positive path back give a local negative cycle at $s$, since every literal of every row on the cycle holds.

## The incompatibility graph and positive order

Form a simple undirected graph $H$ by joining $i,j$ when a negative arc in either direction joins $D_i$ and $D_j$. The preceding argument excludes loops. Let $H_i$ be the neighborhood of $i$. Then $j\in A_i$ implies $H_j\subseteq H_i$. An isolated vertex would have only isolated ancestors, so a positive source among it and its ancestors would have no inputs at all. This is impossible.

The graph generator adds one maximum-degree vertex at a time. Deleting any maximum-degree vertex gives a smaller graph covered at the previous stage. Isolates are excluded only at the final size. Each isomorphism discard checks an explicit permutation on every neighborhood. For each graph the search orders vertices by increasing degree, breaking ties by index. Comparable vertices with equal degree have identical open neighborhoods and can be permuted within that class without changing $H$. Thus some labeling has the chosen order as a topological order. For each vertex the code branches on including every eligible earlier vertex as an ancestor, requiring that its own ancestors are included first. This enumerates all transitive possibilities.

For fixed $H,A$, positive arcs must contain all covers of the order and can only come from ancestors. Negative arcs can only join neighbors in $H$. Call a pair $i,j$ in $H$ minimal if $A_i\cap H_j=A_j\cap H_i=\varnothing$. The negative arc witnessing this conflict must have endpoints $i,j$ themselves, since either endpoint being a strict ancestor contradicts minimality. Hence at least one direction is required. Conversely each conflict descends to a minimal pair by replacing an endpoint by a conflicting strict ancestor while possible.

## Fixed points and the witness search

Every fixed point is independent in $H$, since all ancestors of active vertices are active and all their negative inputs are off. It is also maximal independent. If some outside vertex is compatible with the whole set, choose such a vertex minimal in the positive order. Its ancestors are compatible too, hence present, and no active vertex inhibits it. Its output would be one.

The program scans every subset to list all maximal independent sets. Each such set $s$ contains all ancestors of its members by neighborhood inclusion and maximality. Thus all its members output one. To avoid a fixed point at $s$, some outside vertex $i$ must have $A_i\subseteq s$ and no negative input from $s$. Call this a choice of $i$ for $s$. The mask `ban[i]` accumulates the union of the sets choosing $i$. No negative input to $i$ may come from this union. It cannot cover $H_i$. If $i$ has no ancestors, this would make its row constant. Otherwise every ancestor belongs to every set choosing $i$, so its nonempty neighborhood is contained in $H_i$ and disjoint from the union.

Each sink $i$ of the positive DAG must have a distinct maximal independent set choosing it alone. Indeed take the solution $s$ with $i$ clamped to zero above. The active set is independent because its vertices and all their ancestors satisfy their equations and are on. If $i$ were compatible with all of $s$, turning it on would give a fixed point. It has no positive outputs, cannot inhibit any active vertex, and its own row has no loop. Every other compatible outside vertex is impossible by the same minimal-vertex argument as for fixed points, since $i$ cannot be an ancestor. So $s$ is maximal independent and the sole outside one-output is $i$.

The search first assigns these distinct sink witnesses. For each other outside vertex $j$ with all its ancestors present, it records that some member of $H_j\cap s$ must remain available as a negative input. It then covers all remaining maximal sets, skipping a set if an existing ban already suffices. For each minimal pair a ban forces the reverse direction, and the code rejects a ban contradicting that direction. These tests are rerun from the masks during the enumeration.

## Completing the signed graph

The search starts with positive covers and forced negative arcs. It traces simple directed cycles backwards with their least vertex as starting point. For an arc into a row to be local, every literal except the one for the arc's tail must hold. The search accumulates the variables required to be one and those required to be zero. A negative cycle is local exactly when these two masks are disjoint.

To eliminate such a cycle while retaining its arcs, some variable must occur with opposite signs in two non-cycle inputs of its rows. The checker branches over every such pair allowed by the ancestor, neighborhood and ban masks, explicitly excluding the predecessor of each row. At least one new arc is necessary. If there is no local negative cycle yet, it branches on the two directions of an uncovered minimal pair. Both directions can still occur together in an extension. Each branch adds arcs, so this is finite. A surviving completion would abort the run before the interval is printed. No branch survives.

## Upper endpoint

The construction is due to Paul Ruet, [Negative local feedbacks in Boolean networks](https://arxiv.org/pdf/1512.01573), Lemma 1 and Section 3.4. Using subscripts modulo four, take the three blocks $x_i,u_i,v_i$ with updates

$$
f_{x_i}=\neg x_{i-2}\land\neg u_{i-2}\land\neg v_{i-1},\qquad
f_{u_i}=x_i,\qquad f_{v_i}=x_i\land u_i.
$$

The checker evaluates all 4096 states and compares each output with the state. For every single-bit flip it computes local signs directly from the input and output changes. It closes the signed reachability relation under path concatenation and rejects any odd-negative closed walk. Such a walk contains a negative cycle by decomposition into simple cycles.

As a positive control the program reconstructs the incompatibility graph of this example. The positive input sets here already give the full strict ancestor sets. With that graph and order supplied, the lower-bound search must recover the same twelve rows.

## Reproduction counts

The last two columns count visits, including repeats. The program recomputes these totals and checks them before printing the interval.

| Dimension | Graphs | Graph and order combinations | Calls to complete | Completion search nodes |
|---:|---:|---:|---:|---:|
| 1 | 0 | 0 | 0 | 0 |
| 2 | 1 | 1 | 0 | 0 |
| 3 | 2 | 3 | 2 | 2 |
| 4 | 7 | 23 | 8 | 20 |
| 5 | 23 | 198 | 54 | 74 |
| 6 | 122 | 3,124 | 642 | 1,196 |
| 7 | 888 | 68,045 | 14,054 | 20,277 |
| 8 | 11,302 | 2,323,146 | 609,818 | 1,025,585 |

For testing under a short per-call time limit, `exclude(8, 6, r)` runs the graphs with indices congruent to `r` modulo six. I verified all six residue classes and summed their three count vectors. The first return value is the full graph count in each case. The submitted entry point processes all graphs serially in one invocation.
