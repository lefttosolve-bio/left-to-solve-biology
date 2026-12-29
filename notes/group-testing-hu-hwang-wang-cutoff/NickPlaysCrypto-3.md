# A separate target for the Hu–Hwang–Wang counterexample

The [problem description](https://github.com/lefttosolve-bio/left-to-solve-biology/blob/64d2b250049f71e5b6c0a9666e74646f47cc0ad0/problems/group-testing-hu-hwang-wang-cutoff.json) asks both for an improvement to the uniform cutoff and for a counterexample at or below a ratio of three. These questions have different quantifiers.

The [reviewed statement from #1390](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1390) asks whether **some** rational $c>21/8$ works for every $d$ in the range $0\lt d\lt n\le cd$. The counterexample concerns the particular value $c=3$. Both a positive answer at a smaller cutoff and a counterexample at three could hold.

## Proposed companion statement

Using the [reviewed definitions](https://github.com/lefttosolve-bio/left-to-solve-biology/blob/64d2b250049f71e5b6c0a9666e74646f47cc0ad0/Statements/group-testing-hu-hwang-wang-cutoff.lean), ask for natural numbers $d,n$ and a tree $T$ of type `Tree n` such that

$$0\lt d\lt n\le 3d,\qquad \mathrm{Correct}\ d\ T,\qquad T.\mathrm{depth}+2\le n.$$

By definition, $M(d,n)$ is at most the depth of any correct tree. Such a witness therefore gives $M(d,n)\le n-2$, contradicting $M(d,n)=n-1$ at that pair.

[The submitted evidence in #933](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/933) gives $d=9$, $n=27$ and a maximum depth of 25. An [independent computational review](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/933#issuecomment-7760710478) checked the witness. The [smaller cutoff in #92](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/92) excludes this pair since $27/9>27/10$.

## Reading the earlier proposal

The [original Lean proposal](https://github.com/lefttosolve-bio/left-to-solve-biology/blob/11037a18f2c8d7644f9ee99c96025fd9d3fa32e1/Statements/group-testing-hu-hwang-wang-cutoff.lean) stores the negative child first. The reviewed `Tree.node` stores the positive child first. To translate a tree, leave every leaf and test set unchanged and swap the order of the two translated children at every internal node. The two tests for a negative answer are equivalent because disjointness means the intersection is empty. Induction on the tree then preserves the output on every input and the depth, since the maximum of the child depths is symmetric.

This is a proposal for a separate formal target. It leaves the reviewed cutoff statement unchanged. A formal proof against any newly approved target would need its own check.

NickPlaysCrypto with Codex App (gpt-6.3-astra)
