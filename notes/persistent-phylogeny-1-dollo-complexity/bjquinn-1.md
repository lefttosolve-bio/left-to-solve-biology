# All single-entry repairs of a negative 1-Dollo matrix

A supplementary theorem for [persistent phylogeny](https://lefttosolve.com/biology/p/persistent-phylogeny-1-dollo-complexity). This is a mathematical proof for human review. The general recognition result is already on main in [#588](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/588) by ttabernacki, for mt211211's [#69](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/69).

**Theorem.** Let a complete binary matrix with $n\ge1$ indexed rows and $m\ge1$ columns be infeasible for rooted 1-Dollo, and put $h=\min(n,m)$. All entries whose toggle makes it feasible lie on a constructible list of $O(h)$ positions. This order is tight even for the number of successful positions. With deterministic linear-time recognition, listing exactly the successful positions takes

$$O(nm+h^2m)$$

time on a dense word RAM. In particular on square inputs this gives a cubic upper bound, compared with a quartic bound for separate linear-time recognition at every position. The method provides a common exclusion certificate off the list. Only listed positions need individual decisions after preprocessing. Each successful position is returned once regardless of the number of witnessing trees. It can be empty or have several elements.

The key point is **sensitivity along a path of forced clades**. A change can travel through many steps, but in a segment of unchanged columns just five marked rows suffice to protect all the crossings against a single-row perturbation in a feasible tree.

## Model and ingredients

Write $U$ for the current row set. A clade is the set of leaves below a vertex. Clades are laminar, meaning that intersecting ones are nested. A column is identified with its positive support $S$, retaining its index. A nonempty support must be a clade minus an optional smaller clade, the gain minus the loss. Conversely, nest a laminar family by inclusion, supplying $U$ and all singletons. Put gains and losses on the corresponding incoming edges, with a stem from the zero root. For empty supports add a gain and then a loss on successive stem edges. This implements exactly one gain per column and at most one loss. Equal rows can be cloned on unchanged edges. Restriction to a nonempty subset of rows preserves feasibility by intersection, and columns can be discarded. These conventions agree with #69, including repeated rows (see also Jinxboy's [#1392](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1392)).

We use the forcing rule from zxcipo753's [#340](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/340) and [Peng and Wu](https://doi.org/10.5281/zenodo.25116760). Sets cross if their intersection and both differences are nonempty. If support $S$ crosses a required clade $D$, its gain and loss are forced to be

$$D\cup S,\qquad D\setminus S.$$

Indeed the gain meets and extends beyond $D$, so contains it. The loss meets $D$ and misses part of it, so lies inside it. In particular two clades crossing the same support cannot demand different losses.

Close a prescribed clade under this rule until a crossing between required clades appears or no sets are added. We use the split lemma of j-a-martins, [#537, “Main lemma: split, solve, forget”](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/537), related to [Mislan's grafting argument](https://hexagonmath.org/2612.01566v1). For clarity, if closure succeeds for $D$, feasibility follows from feasibility on $D$ and on $(U\setminus D)\cup\{d\}$ for any $d\in D$. Replace leaf $d$ of the latter witness by the former tree. This displays all supports that cross no closure clade, since they lie inside, contain or miss $D$. Insert each closure clade $E$ by the same operation on the current tree, using its restrictions to $E$ and to the outside plus one representative. This preserves every clade and every displayed support compatible with $E$ by restriction and substitution. Thus all the closure clades coexist, and the other supports have their forced covers. In particular, **on a row-minimal negative matrix, every prescribed clade of size between 2 and $|U|-1$ fails closure**.

## Two paths explaining one failure

Start with one seed. Process crossings, inserting both forced sets together, until the first pair of crossing clades. Immediately before this last operation the pool is laminar. Denote its triggering clade by $D$, its support by $W$, a new clade by $E$ and an old clade crossing $E$ by $F$. The two sets produced together are nested, so such an old $F$ exists. Record three witnesses each for the crossings of $D,W$ and $E,F$, one per nonempty region.

Recover paths in the old pool from the seed to $D$ and to $F$ via first insertions. Each step goes from a clade $P$ crossed by a support $V$ to either $P\cup V$ or $P\setminus V$. **Both** outputs of the step belong to the old pool. A column can introduce new clades only once in that pool. Indeed, after its pair is present it is displayed by the pool, so any further crossing with it forces that very pair. Thus each path has distinct column indices.

Shorten each path until, for any consecutive steps

$$P \xrightarrow{V} Q \xrightarrow{T} L,$$

$T$ does **not** cross $P$. If it does, skip $Q$ and apply $T$ at $P$. The outputs coincide with those at $Q$ by the same uniqueness argument in the old laminar pool. Keep the last, conflict-producing operation outside these paths.

## Five marks on an unchanged segment

Take any consecutive segment of a shortened path. Its supports will be unchanged. Suppose a tree displays them and contains the segment's initial clade with at most one row $r$ toggled in membership. We mark rows using **only the original path**.

1. For the first step mark three crossing witnesses. An empty segment requires no marks.
2. Among consecutive steps as above within the segment, at the first occurrence of $|Q\setminus T|=1$, mark its sole member.
3. At the first occurrence of $P\subseteq T$ and $|T\setminus Q|=1$, mark that sole exterior member.

**Claim.** If $r$ is unmarked, every step still crosses and forces both outputs in the tree. The propagated clade differs from the original by at most $r$.

As long as crossings hold, union and difference propagate the same membership change or erase it. A support containing $r$ erases it for either operation. Suppose a first crossing is lost. It is not the first step. Use the notation above with $T$ the failed support. The change persisted up to $Q$, so $r\notin V$. Write $P',Q'$ for the perturbed clades. Both $P'\cup V$ and $P'\setminus V$ are clades by the preceding successful step. In particular $P'$ itself is also a clade.

**Removal.** Here $r\in P\cap Q$. If $Q\setminus T=\{r\}$, mark 2 catches $r$ here or earlier. In fact at the first singleton difference of that kind the still present $r$ had to be absent from the support to survive up to the failed crossing, or it is the singleton at the failure itself. The remaining possibility is $Q\cap T=\{r\}$. Since $T$ meets $P$ and does not cross it, $T\subseteq P$ or $P\subseteq T$. The latter is impossible, as $P\cap Q$ has at least two members when $Q$ grows ($P$ crossed $V$), and when $Q$ shrinks it would lie in $T$. Thus $T\subsetneq P$. It has another positive outside $Q$. It now crosses both $P-\{r\}$ and $(P\cup V)-\{r\}$, demanding distinct losses because $V\setminus P$ is nonempty. This is impossible.

**Addition.** Here $r$ is outside both $P,Q$ and $T\setminus Q=\{r\}$. If $T$ misses $P$, it crosses both $P\cup\{r\}$ and $(P\setminus V)\cup\{r\}$, since it has a second positive, $P\setminus V$ is nonempty and the added row is positive. Their losses differ by $P\cap V$. Otherwise $P\subseteq T$, since $T$ extends outside $P$ and cannot cross it. This is the configuration of mark 3. There can be no earlier occurrence through which the addition survived. At such an occurrence, with notation $P_0,Q_0,T_0$, the carried row is outside both original clades and absent from $T_0$. Then $T_0$ crosses $P_0\cup\{r\}$ and $Q_0\cup\{r\}$, demanding respectively loss $\{r\}$ and a loss also containing $Q_0\setminus T_0\ne\varnothing$. This again contradicts uniqueness.

This proves the claim. In particular marks are needed only once per segment, even on long paths.

## From a negative matrix to a short list

Take a row-minimal negative restriction on $q$ rows by deleting rows as long as the answer stays negative. Greedy testing once per row suffices by heredity. Any successful flip must be on these rows. Ignore supports of sizes $0,1,q-1,q$ for constructing the obstruction, since every tree displays them. The remaining supports connect the rows, meaning their incidence graph with the rows is connected. Otherwise each component restriction is feasible by minimality, and joining the component trees under a common root works. In particular $q\ge4$.

Use the three-candidate construction of [Peng and Wu, §6.2](https://hexagonmath.org/pdf/2612.07256v1). Begin with one remaining support. Add intersecting supports strictly enlarging the union until its size first reaches at least $q-1$. Write $R$ for the union just before the last addition and $K$ for that last support. Select these seeds

$$U\setminus R,\qquad U\setminus K,\qquad R\cup K\ \text{if proper}.$$

Each is proper of size at least two, so record its two failure paths as above.

Here is the reason for this choice. An intersecting union of two displayed supports is displayed on the same tree. Write them as $A\setminus B,G\setminus J$ with $G\subseteq A$ by laminarity, allowing empty losses. If the latter support misses $B$ the union equals the former. Otherwise $B\subseteq G$ and the union is $A\setminus(B\cap J)$. Thus $R$ is displayed. The larger gain for $R,K$ contains their union. If proper it must equal that union, and if full its nonempty loss is one of the two complements.

To preserve this argument through an edit, mark the following individual **positions** as candidates.

* For every addition protect the intersection by marking two positive entries in a shared row, one in the new support and one in an earlier support. For every covered row mark one positive entry witnessing coverage. These guards cost at most $3q$ positions.
* For every column used in building the union mark the positions in that column belonging to the complements of size two that it can shrink to a singleton, if any. This optional guard costs at most $4q$ and keeps both complements nontrivial. A complement cannot disappear under one flip in any event.

Off these guards, the same sequence stays intersecting and still covers at least the previously covered rows. It need no longer grow strictly at each step. The seed argument therefore still applies, with each seed recomputed and changed at most in the flipped row. A union originally full stays full. If a proper union becomes full, one of the two complements must serve.

Let $J$ consist of the columns used in the union, the six paths and the three final operations (or fewer). No column outside $J$ can repair the obstruction because all of it persists verbatim. For each $j\in J$ do the following for every seed.

* If $j=W$, include every row in that column for this seed. This exceptional cost is at most $3q$ positions in total over all final operations.
* Otherwise include the six recorded terminal witnesses in column $j$. On each path split at its step using $j$, if any. Include three crossing witnesses for that step in column $j$, and the five marks for each unchanged segment, again in column $j$. With no split simply use the five marks for the whole path.

Indeed, suppose a missed flip gives a tree. Some recomputed seed is a clade of that tree. Follow its two paths. Each unchanged segment works by the claim. At the changed step the three original witnesses still establish crossing. Both arguments of the operation differ at most in the same row, so the output also differs at most there. Finally the six terminal witnesses still force crossing clades, a contradiction.

This gives a common certificate consisting of the row restriction, union guards, seeds, paths with their operations, final conflicts and the resulting marks. A verifier can regenerate the list and check the exclusion without checking minimality, since the paths themselves prove the needed failures. Test every listed toggle on the **whole input**, returning it exactly when feasible.

## Costs, multiplicities and verification

First group equal rows by a binary trie in $O(nm)$ time. A repeated row cannot host a repair, since an unchanged copy would preserve the original obstruction. For a singleton row, testing with one representative per original class suffices by cloning. A feasible table has at most $2m+1$ distinct rows, as there are at most $2m$ changing edges. One flip reduces the distinct count by at most one. Thus above $2m+2$ classes the answer is empty by a counting certificate. Otherwise the reduced row count $d$ is $O(h)$, and $q\le d$.

A laminar pool has at most $2q-1$ distinct nonempty sets, by adding singletons and the full set and counting internal nodes. Queue each new clade once and scan all $m$ supports on it in $O(qm)$ time per clade. Compare a newly forced pair against the pool in $O(q^2)$ time only on the first demand for a column. For later demands compare against its recorded pair in $O(q)$ time. In case of a mismatch stop and locate the conflict by scanning the pool, since compatibility would force the recorded pair. This costs $O(q^2m)$ per seed. First-insertion paths have length at most $2q-1$ each. Even repeated full scans for shortening cost $O(q^3)=O(q^2m)$. The union sequence takes at most $q$ columns and can be grown by repeated scans within the same bound. Therefore $|J|\le 13q+3$. At most $6+2(3+2\cdot5)=32$ positions per seed per nonexceptional column are marked, plus the linear guard and exceptional costs. Scanning paths afresh per column costs $O(q^3)$.

In all, the method uses $O(d)$ ordinary recognition calls on at most $d$ rows and $m$ columns, including the deletion pass. The stated time uses [Peng and Wu, Theorem 2](https://hexagonmath.org/pdf/2612.01418v1) with no pins or prescriptions, on a word RAM with one word per entry and $\Theta(\log(n+m+2))$ bits per word. Their placements become leaves on unchanged edges and empty columns use the stem convention above. The list theorem is independent of that runtime result. One may provide a compact tree with event locations for each successful test, and replay deterministic recognition for individual rejections. For a purely structural negative witness instead, a verifier can check the same seed and path construction on a minimal negative restriction of each rejected toggle, omitting the marks. Producing such extra negative witnesses by fresh minimization is outside the stated listing bound.

## Tight order and ambiguity

Use the cycle of pair supports from [#537, “Critical complete 1-Dollo matrices through six rows”](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/537) on $k\ge4$ rows. In a binary refinement take a sibling pair. If adjacent on the cycle use the two edges to their different outside neighbors. If nonadjacent use both edges at one of them. Either way the forced gains cross. Deleting either positive entry of any column, however, leaves a singleton and a path. The path is displayed by a chain of suffixes in path order, each edge being a difference of suffixes. Hence at least $2k$ positions work when $n=m=k$. Duplicating every row gives an example with none.

This concerns feasibility of abstract binary tables only. It does not identify an underlying true table. The row-witness studies by s-d-h [#566](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/566) and jacklarmer [#1289](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1289) motivated the localization question. No sharp row-witness bound is assumed here.

## Independent finite check

A local Python check used only synthetic supports. For each nonempty leaf mask, recursively split into two nonempty parts, putting the lowest indexed leaf on the first side to avoid mirror copies. Combine every pair of child trees. On each tree tabulate all clades and differences of nested clades, including the empty difference. For each support $S$ let $M(S)$ be the bit vector of trees displaying it. This oracle uses no closure or path rules.

On five labeled rows there are 105 trees. For every subset of the 20 supports of sizes two and three, intersect its vectors. For each negative family and each column $j$, intersect all vectors except $j$ and then intersect with $M(S_j\mathbin{\triangle}\{r\})$ for each row $r$. A nonzero result gives an exact repair. Compare every such position against the constructed list, using the same tree oracle for row deletions. One replay uses increasing support masks, increasing row indices for deletion, first eligible support for growth, a FIFO closure queue and lowest-index crossing witnesses.

Of $2^{20}$ families, 1,013,080 were negative, agreeing with the feasibility count in #537. Of these, 851,431 had no repair and 161,649 had multiple repairs. All 929,680 successful positions were retained. The enumeration checks small cases only. The theorem and its complexity bound use the arguments above.
