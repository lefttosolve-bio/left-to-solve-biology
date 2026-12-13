# Counterexample in finite Boolean dynamics

This refutes the universal implication in the catalog question: an AND-map
**can** have an attractive cycle with no local negative cycle. The certified
quantity is the truth indicator of that implication, so the exact interval is
`[0,0]` (false). No minimum dimension or empirical claim is made.

Coordinates are `x_i, a_i, b_i` for `i ∈ Z/4Z`. The AND-rules, with cyclic
subscripts, are:

    x_i' = ¬a_(i+2) ∧ ¬b_(i+2)
    a_i' = x_i ∧ ¬b_(i+1) ∧ ¬a_(i+2) ∧ ¬b_(i+2)
    b_i' = x_i ∧ a_i ∧ ¬x_(i+2) ∧ ¬a_(i+2) ∧ ¬b_(i+2)

The state coding is bit `i` for `x_i`, bit `4+2i` for `a_i`, and bit
`5+2i` for `b_i`. The source lists the 24-state cycle in this coding. Each
pair of consecutive states, including the last and first, differs in exactly
one bit, and the full Boolean map sends the former to the latter. Therefore
in the asynchronous convention of the question, exactly that one update is
available, so the cycle is a deterministic trap.

The checker builds the entire truth table from the literal rules. For every
one of the 4,096 states it computes the local signed graph by flipping each
input bit and comparing exact signed changes. It explores the graph on pairs
`(vertex, sign parity)`. A path from `(v,0)` back to `(v,1)` is a negative
directed closed walk in the original local graph. A negative closed walk
decomposes into directed simple cycles, at least one negative, and conversely a
negative cycle is a negative closed walk. Thus the parity-reachability test
is exact. Small positive and negative controls are tested in the script.
A second implementation used direct signed simple-cycle DFS on all local
graphs. A further independent structural check enumerated all 1,344 global
negative simple cycles and found contradictory required literals outside the
predecessor edges for each one; those cycles cannot simultaneously occur at
any local state.

[Ruet, Negative local feedbacks in Boolean networks, Section 3.4](https://arxiv.org/html/1512.01573#S3.SS4)
motivates the fourfold symmetry and poses the attractive-cycle question.
His original AND-map has branching on its cyclic attractor, whereas the
24-cycle here has one unstable coordinate at every state. These rules were
found by searching rotational trajectories and satisfying their exact
conjunction constraints. No search solver or external data is needed for
replay; the submitted verifier is Python standard library only.
