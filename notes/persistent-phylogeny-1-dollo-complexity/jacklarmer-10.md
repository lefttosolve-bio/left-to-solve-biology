# A proposed sharp k + 4 row bound for complete 1-Dollo data

**Computer-assisted proof draft for independent review.** Prepared with Codex for the [Left to Solve persistent phylogeny problem](https://lefttosolve.com/biology/p/persistent-phylogeny-1-dollo-complexity). This is a combinatorial result about the size of evidence for incompatibility. The proof depends on the earlier reductions linked below, including their finite checks. It has not been formally verified or independently peer reviewed. No priority claim is made.

## Statement

A complete binary matrix records samples in rows and mutations in columns. A 1-Dollo tree starts with all zeros, allows a stem and allows each mutation to be gained once and lost at most once globally. Thus each column's positive set, called its support, must be a clade minus an optional contained clade in one shared rooted tree. A clade consists of all the sampled leaves below a vertex. The hole of a column is the complement of its support in the row set U.

**Proposed theorem.** If no 1-Dollo tree displays a matrix with k columns, some subset of at most **k + 4 rows**, retaining all k columns, already has no such tree. For every k ≥ 8 there are instances requiring all k + 4 rows.

This concerns the existence of a subset of already observed rows. It gives no guarantee about a randomly selected subset, the number of cells to collect, identification of the actual history or the adequacy of a biological model. It leaves open the general computational complexity of deciding feasibility. Even enumerating every subset up to this bound has an exponent depending on k.

## Proof map

Suppose there is a counterexample of minimum width k. Reduce it to a minimum number n of rows. Then n > k + 4. Every row deletion is feasible, and so is every column deletion, because a smaller-width certificate would remain a certificate with the column restored. Call such a failure critical.

1. [The lower-bound construction](https://github.com/jacklarmer/left-to-solve-biology/blob/d64cf09ac41d20669201e719851ec418c2136779/notes/persistent-phylogeny-1-dollo-complexity/jacklarmer-2.md) gives critical examples with k + 4 rows for every k ≥ 8. This establishes sharpness separately from the upper bound.
2. [The prescribed-clade lemmas](https://github.com/jacklarmer/left-to-solve-biology/blob/f0e93f5c8abb6062f5914dc84e2d8dd58bb49f2b/notes/persistent-phylogeny-1-dollo-complexity/jacklarmer-3.md) and [the eight-column census and articulation argument](https://github.com/jacklarmer/left-to-solve-biology/blob/0afa3439690e878b14776ae88430ddc70c322343/notes/persistent-phylogeny-1-dollo-complexity/jacklarmer-4.md) give the basic tools. Use the width-by-width results for k ≤ 7 in note 3, including the cited earlier small cases, and the eight-column result of note 4. Together these give k ≥ 9 here. The earlier k + 3 examples and conjecture are credited to [s-d-h, PR 566](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/566).
3. [The cover reduction](https://github.com/jacklarmer/left-to-solve-biology/blob/863a0d85e9ec4e6597e64651354931cebf87eae0/notes/persistent-phylogeny-1-dollo-complexity/jacklarmer-5.md) excludes separated row splits, gives local nesting of holes and limits connected covers. [The covering-pair theorem](https://github.com/jacklarmer/left-to-solve-biology/blob/471c819e384abc78cf2425ac6273ee0375396bde/notes/persistent-phylogeny-1-dollo-complexity/jacklarmer-6.md) gives two intersecting columns covering U, the four-column selector and the signed marked estimates. These steps include computer-assisted arguments.
4. [The maximal-hole reduction](https://github.com/jacklarmer/left-to-solve-biology/blob/06dac0b6681f220ad439b2348b4f5fd8737a58d6/notes/persistent-phylogeny-1-dollo-complexity/jacklarmer-7.md) gives a choice A = U ∖ X and B = U ∖ Y with X,Y disjoint, Z = U ∖ (X ∪ Y) nonempty, and every further column of one of two kinds. A subhole column has a hole properly contained in X or Y. Every other support, called residual, misses a point of X and a point of Y.
5. [The partial-bridge argument](https://github.com/jacklarmer/left-to-solve-biology/blob/1fe1df726e4a1268fba4af06e41192bd4da09dd1/notes/persistent-phylogeny-1-dollo-complexity/jacklarmer-8.md) shows that any residual support meeting both X and Y contains Z. [The indirect-path reduction](https://github.com/jacklarmer/left-to-solve-biology/blob/60b85c0231180474f26566140c46f92f833ca8ce/notes/persistent-phylogeny-1-dollo-complexity/jacklarmer-9.md) shows that there is at least one such direct bridge and that, after all direct bridges are set aside, no intersection path of residual supports connects X to Y. The latter proof uses the minimum-width assumption on an auxiliary matrix.
6. We exclude this last configuration below. This completes the proposed upper bound, conditional on the linked proofs and their computations. Earlier notes record the open cases at the time each was written.

## Tools used below

We use the [prescribed-clade arguments in Sections 2 and 3](https://github.com/jacklarmer/left-to-solve-biology/blob/f0e93f5c8abb6062f5914dc84e2d8dd58bb49f2b/notes/persistent-phylogeny-1-dollo-complexity/jacklarmer-3.md) and [the articulation argument](https://github.com/jacklarmer/left-to-solve-biology/blob/0afa3439690e878b14776ae88430ddc70c322343/notes/persistent-phylogeny-1-dollo-complexity/jacklarmer-4.md). The forcing rule builds on [zxcipo753, PR 340](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/340).

* A connected union of displayed supports is displayed. If two displayed supports cover the leaves, at least one complement is a clade. If a clade H crosses a support S, meaning the intersection and both differences are nonempty, the gain must be H ∪ S and the loss H ∖ S.
* Free supports need only be displayed. A prescription requires a set to be a clade. Given b jointly feasible free supports, a failed list of prescriptions has a failed sublist of one or two. To split at H use the leaves of H inside and contract H to a marker outside. Each crossing S prescribes H ∖ S inside and its exterior trace plus the marker outside. Compatible free columns go to the appropriate side. Splitting and grafting are inverse feasibility arguments.
* One failed prescription costs at most b + 4 rows. The bound improves to b + 3 if the free supports are feasible together with the complement of that prescription as another free support. Two indispensable prescriptions cost at most b + 4, including one specified row of each. If they meet, b + 3 suffices including one specified row of the intersection.
* A marked problem uses a fresh zero marker h absent from all b free supports. Each cut G requires G ∪ {h} to be a clade. A failure costs at most b + 2 real rows besides h. Complementing every cut among the ordinary leaves preserves feasibility. The transformation Φ replaces each clade containing h by its complement together with h, leaving clades avoiding h fixed. It preserves the hierarchy and swaps the two event clades when both contain h. After deleting h, the complementary ordinary prescriptions are possible whenever the marked problem succeeds.
* The intersection graph of a critical example exceeding k + 4 stays connected upon deleting any one vertex, by the earlier k + 3 articulation bound.

 The signed bound of note 6 permits d additional free supports containing the marker if their ordinary complements can all be prescribed together with the ordinary free list. The cost is then b + d + 2 ordinary rows. We also use the point-retaining general single-clade estimate from note 9, allowing any specified point of the prescribed clade within b + 4 total rows.

In particular two covering supports force one of their holes to be a clade. If the gains meet, a larger gain spans, and otherwise the supports themselves are complementary clades. For the pair A,B the selector of note 6 says that with a direct bridge and any one further column, each choice of X and Y is separately possible on those four columns. Two holes disjoint from the same third hole are nested or disjoint by note 5.

## Direct bridges with no indirect path

There are c_X and c_Y subholes inside X and Y respectively. Suppose every residual support meeting both X and Y contains all Z. Write these direct bridges as

    D_i = P_i union Z union Q_i,   i=1,...,m,

with nonempty proper traces on X and Y. Assume there is no residual intersection path joining X to Y once these direct bridges are set aside. The claim of this section is reduction to one arm, including arbitrary subholes.

By the four-column selector, the P_i are nested and the Q_i are nested, independently. Indeed two direct bridges permit both choices of clade, and their gains in each choice must be nested. Write Z_X and Z_Y for the Z rows belonging to nonbridge residual components touching X and Y respectively. Let W_X=X union Z_X and W_Y=Y union Z_Y, and let Z_0 contain the other rows of Z. Every nonbridge residual support lies in one of W_X,W_Y,Z_0. Use F_X,F_Y for the two ordinary families on the arms, with f_X,f_Y members. Write f_0 for the number in Z_0.

If m=0, each column is constant on W_X or on its complement, so the separated-set theorem finishes. Henceforth m≥1. Write w_X=f_X+c_X+1 and analogously at Y. Thus k=w_X+w_Y+m+f_0.

## Exact local tests

On W_X define two tests, both displaying F_X.

* S_X requires X, every subhole J inside X, and every X minus P_i as ordinary clades.
* R_X uses a new marker h. Require the marked cuts Z_X union P_i. As free marker-bearing supports use the marker with Z_X, and the marker with W_X minus J for each subhole J.

Use symmetric definitions on W_Y. The full choice making X a clade is exactly S_X together with R_Y. Indeed X forces each subhole by crossing or equality. Crossing the direct bridges forces the negative clades X minus P_i and gains X union Z union Q_i. Restriction to W_Y and a representative of X gives R_Y. Conversely replace its marker by the successful S_X tree joined under a root with a feasible tree on Z_0, omitting empty pieces. The direct bridges are the indicated gains minus the prescribed clades. A and its subhole columns are displayed by complementation. B and its subhole columns use the marker-bearing displays after substitution. The other choice is symmetric.

## Both strict failures

If S_X fails, keep one or two indispensable prescriptions. A single one costs f_X+3 by the feasible comparator. Each complementary support is the restriction to W_X of its corresponding column, hence feasible with F_X by criticality. An intersecting pair costs f_X+3 and a disjoint pair costs f_X+4. A disjoint pair must use a subhole, since X and the X minus P_i form a chain. Thus w_X+2 points suffice in every case.

If S_Y fails too, combine the witnesses and keep one point of Z. This point activates every bridge. Indeed if P_i has no retained X point, the corresponding prescription is just X. Otherwise the bridge crosses X whenever its required negative trace is nonempty, so the prescription is forced. The same applies on Y. Thus w_X+w_Y+5 ≤ k+4 suffices.

## Both relaxed failures

We may assume both strict tests succeed, since otherwise the same-arm reduction below applies. S_X supplies all ordinary clades needed for the signed marked lemma in R_X, namely X and its subholes. Take a minimal ordinary witness for R_X of size at most f_X+c_X+3=w_X+2. On it choose an indispensable sublist of the bridge cuts. There is at least one, since the free family alone is feasible by grafting the marker above an S_X tree. Each indispensable cut is nontrivial and retains a point of X outside P_i. The symmetric assertions hold on Y.

For any selected index whose P_i has no retained X point, the corresponding cut equals Z_X on the witness. Then the free support consisting of the marker with Z_X is redundant there. Drop this free support and reapply the signed marked lemma to the same witness, saving one point by minimality. Thus we can add a common point of the smallest P_i if necessary, retaining the bound w_X+2 and both X signs for every index selected on X. Do the same on Y. On enlargement a contradiction still follows by restricting back to the original witness with the indicated cut list.

An index selected at both ends now has the opposite signs needed on each side for crossing the complementary hole. For an index selected at one end only, the other end contains at least one point of X or Y respectively, so add at most one point to give it both signs. This preserves both rejections on at most w_X+w_Y+4+m rows.

## Two failures on the same arm

The only case left, after interchanging the sides if necessary, is simultaneous failure of S_X and R_X. Keep all W_X and choose two points q,y in Y with q belonging to every Q_i and y to none, possible by nesting. On this projection S_X is still required under the X choice, while R_X is required under Y, since all bridges retain opposite signs at q,y and their traces on X are retained. Every S_X prescription is therefore forced under X, and contraction of Y under the other choice supplies the cuts and supports of R_X. Thus the projection already fails.

Criticality implies Y={q,y}, Z=Z_X and every Q_i={q}. In addition there are no residual supports on Y and no proper subholes inside Y. Indeed every column outside the two tests is dispensable, since deleting it preserves both contradictions by the same necessary conditions.

Choose the smallest P_i, call it H, and let L=X minus H. Write K=H union Z. The chosen bridge is H union Z union {q}. All other bridges are obtained by adding a nonempty proper part of L. Every subhole J inside X is compatible with L, by the selector applied to the chosen bridge. It cannot be contained in H, by local laminarity as in note 8. Indeed if J lies inside H, the chosen bridge contains J and its hole crosses Y while both holes are disjoint from J. Therefore it is contained in L or contains L.

## Splitting off L

On X the chosen bridge forces L as a clade. On Y it forces Y union K. Besides B and this bridge classify the remaining columns as follows, writing [T] for a clade consisting of the current marker and T.

* a ordinary supports inside L, and p ordinary supports inside K.
* c subholes J contained in L. This includes J=L when present.
* b extra bridges, each obtained by adding a nonempty proper subset B_i of L to the chosen bridge.
* s residual columns meeting L partially and meeting K, written S_i union E_i with S_i in L and E_i in K.
* t residual columns containing L and reaching K, written L union C_i. Each C_i misses at least one point of H by the prohibition on containing X.
* u columns Y union V_j, comprising A with V_1=Z and all subhole columns whose hole strictly contains L. Thus V_j contains Z and misses part of H. These sets are nested by local laminarity since the corresponding holes all contain L.

Hence k=2+a+p+c+b+s+t+u. Every E_i meets H. In fact if E_i meets Z, then the X choice with the chosen bridge and this column forces X minus (S_i union E_i). It must be compatible with L. Since S_i has both signs in L, this requires H contained in E_i. If E_i misses Z, its nonempty trace is already inside H.

The X choice is the conjunction of the two strict tests below. The Y choice is the conjunction of the two relaxed tests.

* Strict L uses its a ordinary supports and prescribes each J, L minus B_i, and L minus S_i.
* Relaxed L uses a marker for Y union K with the a ordinary supports. Prescribe [B_i] and [S_i], and display the c free marker supports consisting of the marker with L minus J.
* Strict K uses a marker for L and the p ordinary supports. Prescribe all [K minus V_j], including [H], and the shared cuts [E_i]. Display the t free marker supports consisting of the marker with C_i.
* Relaxed K uses a marker for Y and the p ordinary supports. Prescribe all [K minus C_i] and the shared cuts [K minus E_i]. Display the u free marker supports consisting of the marker with V_j.

For necessity on X restrict to L union K after forcing L. Each partial column crossing L forces L minus S_i and [E_i] on contraction. Every additional bridge forces L minus B_i, and subholes yield their stated prescriptions by crossing X or equality. On Y split at Y union K. Crossing columns now force the complementary shared cuts inside and their marked gains on L. The membership of q,y in every bridge ensures the two opposite signs. Conversely, on X substitute the strict L tree at the marker of strict K, attach q above, then y above that. The chosen and extra bridges use the prefix before y with losses L or L minus B_i. B uses the same prefix minus q. On Y, replace the relaxed K marker by Y and substitute the result at the relaxed L marker. The chosen bridge has gain Y union K and loss y, and each extra bridge uses its prescribed outer gain with the same loss. B has loss Y. The remaining columns are obtained from their local free displays and the indicated clade differences. This proves the equivalence.

When a witness uses selected prescriptions, first choose an inclusion-minimal failing list of prescriptions with the free supports fixed. On any failing restriction of this list, each selected prescription stays indispensable by heredity. In particular a nontrivial shared cut retains both ordinary signs. For projecting these tests retain q,y, some point of H and some point of L. A selected shared cut in K needs both signs of S_i in L for the strict gain. For the relaxed loss it suffices to retain a positive of S_i and the Y negative already present. When retaining both signs, start with any one L point and add at most one further point per selected shared column. A selected prescription in L from a partial column needs a positive of E_i. No bridge or subhole needs additional activation. The rules remain necessary on all such projections. A formerly nontrivial prescription becoming trivial is automatic.

Both L tests cannot fail. Otherwise delete Z. Keep L,H,q,y in full. Both L failures persist since each E_i meets H and the bridge still forces the required boundaries. This contradicts criticality because Z is nonempty.

## Two failures on K

The auxiliary two-marker family on K with extra points l and r is feasible, including K itself as a support. Indeed delete q, choose l in L and r=y, and restrict to K,l,r. The chosen bridge becomes K. The list comprises the p ordinary supports, the supports l union C_i, and r union V_j. This also supplies every complementary comparator for an unshared marked prescription, by deleting the opposite marker.

We need at most p+t+u+3 points of K including a point of H. With q,y and at most s+1 points in L for all activations this gives p+t+u+s+6, as required.

### Witness size for a single orientation

We will use this estimate both with and without shared cuts. With p ordinary free supports, w free marker supports and a failed list of marked prescriptions, there is either a witness on at most p+w+2 ordinary rows, or a simultaneous witness against both orientations on p+w+3. Use these hypotheses throughout. The free marker supports have dual prescribed cuts on the other side, shared cuts are complementary under marker reversal, and a single exclusive cut has its feasible complementary comparator from the two-marker display. All free lists separately are feasible.

Choose one or two indispensable prescriptions. A pair uses the intersection bound including the marker. With only shared prescriptions, a failure rejects both orientations. Drop the opposite marker supports and reverse its marked hierarchy. Each needed free marker support on the failing side is recovered as a prescribed clade by reversing its dual. Preserve ordinary supports, which avoid the marker. For a single shared prescription the general bound retaining the marker gives p+w+3 real rows.

For a single exclusive prescription follow the comparator proof of note 3, trying to keep h from the outset. An exterior step replaces h by the contraction marker and can restore h on lifting. After the first exterior step the marker argument of note 3 prevents losing this new marker. At a terminal exterior pair include the contracted marker and expand to at most three points including h when needed. At a terminal interior pair with incomparable exterior traces use two exterior positives, two opposite interior points and h. For comparable traces use the common exterior positive and the general two-prescription bound, specifying h when in at least one new prescription. These all fit p+w+3 total rows including h.

There is one more possibility. Before any exterior move, an inside move can discard h from its new prescription, or a final inside pair can exclude it from both. Continue the ordinary comparator proof without requiring h, still within p+w+3 total rows. If h was retained, the desired smaller count follows. Otherwise, on the rows of the failed inside subproblem the relevant prescribed clades are the complements of one or two free marker supports, since precisely those supports removed h. These clades are already required by the opposite test on restriction after deleting its marker. All surviving free supports are ordinary or traces of free marker supports, and those traces are displayed by complementation in that opposite test. So this same witness excludes both choices.

One can first minimize the free family with the selected prescription list fixed. Every indispensable member remains necessary on each failed restriction for that list, since a solution with the member deleted would restrict as well.

### Without shared cuts

Suppose both K failures persist when all shared cuts are dropped. For this argument only, relabel the counts as f = p, c = t, d = u. Call the strict test the first and the relaxed test the second. Thus they display the ordinary supports and, respectively, h ∪ C_i and h ∪ V_j as free supports. They prescribe [K ∖ V_j] and [K ∖ C_i] respectively. We will retain both failures on f+c+d+3 real rows. Any such witness necessarily meets H, since otherwise every first-test prescription is trivial and its free list is feasible.

### All traces are nested

Here all traces are nonempty and proper. Remove duplicates on either list. Each remaining list is nonempty, since otherwise one center test would have only its feasible free list.

In the two-marker tree, K and the listed marker-bearing supports form a connected cover. Some gain spans. If l ∪ C_i spans, its complementary clade r ∪ (K ∖ C_i) is crossed by K. This forces K ∪ r and r as clades. Every l ∪ C_j now crosses K ∪ r and hence forces [K ∖ C_j] there. Restricting to K ∪ r solves the second test, a contradiction. The reflected case solves the first. Thus K spans and its loss {l,r} is a clade. Crossing this loss forces all the gains {l,r} ∪ C_i and {l,r} ∪ V_j. In particular **all traces in the two lists together form one chain**. Contracting {l,r} and inverting with respect to that marker supplies a tree displaying F and simultaneously prescribing every [K ∖ C_i] and [K ∖ V_j]. Only F is kept as a free family in this inversion.

### Different losses

Put D_ij = K ∖ (C_i ∪ V_j). Each D_ij is nonempty and each C_i ∩ V_j is nonempty since the traces are proper, nonempty and nested. In the first test h ∪ C_i crosses [K ∖ V_j], so its loss is D_ij. In the second the loss of h ∪ V_j is D_ij.

Suppose for one C_i two losses differ, with V_j ⊂ V_k. Keep

    v in C_i ∩ V_j,   a in D_ij ∖ D_ik,   b in D_ik.

The same free support now needs two distinct losses, refuting the first test. Add a witness for the second test of at most f+d+2 real rows, treating the simultaneous alternative separately. This suffices when c ≥ 2.

If c=1, save one point as follows. If either of the indicated V supports is dispensable on the second side, discard it before counting. Otherwise the second witness already meets C_i ∩ V_j or D_ij ∖ D_ik. Indeed if it misses both regions then on that witness V_j is contained in K ∖ C_i and agrees with V_k there. If V_k also avoids C_i they coincide. Otherwise h ∪ V_k crosses [K ∖ C_i] and forces D_ik, unless D_ik has become empty. In either case [K ∖ C_i] minus D_ik displays h ∪ V_j. This contradicts its indispensability on that witness. Thus v or a can be taken from the second witness.

Interchange the lists for two losses differing at a fixed V_j. This settles all cases except a single common D, since the array of pairs is rectangular.

### One common loss

Every union C_i ∪ V_j equals M = K ∖ D. By comparability, one of the lists consists entirely of M. Indeed if some C_i is smaller, every V_j must equal M. After removing duplicates the list consisting of M has one entry. Write the other list as Z_i ⊆ M, and let Z_max be its largest member. The first test in this notation has free h ∪ Z_i and requires [D]. The second has free h ∪ M and requires [K ∖ Z_i].

If no ordinary support crosses D, restrict the inverted tree above to one d in D and the remaining rows outside D. Replacing d by a feasible tree of D preserves the prescribed cuts [K ∖ Z_i], all containing D, and all ordinary supports since none crosses D. Now D is a clade so the free support h ∪ M is displayed by subtracting D from the whole tree. This solves the second test, impossible.

Choose an ordinary support T crossing D. If T hits Z_max, retain a point there and two D points of opposite T signs. Both tests force D as the loss of their corresponding crossing support. Thus D ∪ T is a clade. It crosses [D] in one test and [K ∖ Z_max] in the other, already impossible.

Otherwise keep d in D ∩ T, u in T ∖ D and v in Z_max. In the first test h ∪ Z_max crosses [D], forcing [D ∪ Z_max]. The ordinary T also crosses [D], forcing its union with T. Those two extensions cross on the three real rows. Use the single-failure estimate for the second test, with just one marker-bearing free support, hence at most f+3 real rows unless the witness already excludes both choices. If T is needed, one retained positive supplies d or u, so at most two further rows are necessary. If T is not needed its saved column pays the third row. In total f+5 suffices, within the claimed bound.

### With shared cuts

Return to counts p,t,u. Suppose that deleting all shared cuts restores at least one of the K tests. The estimate for a single orientation continues to apply after dual splits at shared cuts. Marker supports that remain free are their original traces on the selected block with the new marker. Thus the needed two-marker comparator is inherited by restriction to the block with l,r. New prescriptions from ordinary crossing supports are shared cuts.

If either test fails using only shared prescriptions, the simultaneous estimate suffices. We can add H to a strict simultaneous witness since u≥1, and to a relaxed one if t≥1. When t=0 and a relaxed witness lacks H, all V_j are full on it. Drop these free supports on the witness and use the ordinary marked estimate p+2, then add H. We may now assume t,u≥1.

Take an indispensable pair in the test restored by removing shared cuts. The pair consists of one shared cut and one exclusive prescription. Track this pair in the shared-cut recursion. For completeness let w be the global number of marker supports free on the tracked side and w′ their number on the opposite side. Both are positive.

* Split at the tracked shared cut and its dual. If a marker-bearing free support crosses its split, the opposite side fails immediately on two rows from the crossing, by its dual prescriptions. A crossing between a prescription and its split gives a two-row failure on its own side. Combine it with the other side's one-orientation estimate. At the current level with p′ ordinary supports, this costs at most p′+max(w,w′)+4 or gives a simultaneous witness on fewer rows.
* If there is no such crossing, ordinary supports crossing a split give new shared cuts on both sides by the ordinary splitting rule. Explicitly, for the current ordinary set M and a split at [G] in the tracked test, split the opposite test at [M ∖ G]. An ordinary crossing S induces the marked cuts G ∖ S on G and S ∖ G on M ∖ G in the tracked test. The corresponding cuts in the other test are their local complements. Carry all surviving prescriptions for each test, keeping track of the failed pair separately. Every other nontrivial datum goes to its own block. A marked cut [D] strictly within [G] goes to G, and its opposite free support or marked cut goes to the same real block by exterior contraction. For G strictly inside D both go to M ∖ G. A trace equal to the split itself has no remaining demand. This preserves all required dualities. The tracked problem fails in the block receiving its exclusive prescription, considering just the tracked pair with the free supports. Without its exclusive member the shared cut and all prescriptions from ordinary crossings are possible. The exclusive prescription alone is possible there by restriction. Thus it must fail with one new shared prescription from an ordinary crossing, continuing the tracked pair.
* If both tests fail in that block repeat. Each continuation removes an ordinary crossing and strictly decreases the block. Otherwise apply the one-orientation estimate to both disjoint failed blocks. On the opposite block the number of free marker supports is at most w′−1, since the support dual to the tracked exclusive prescription went to the tracked block. Thus separate counts cost at most p′+w+w′+3 altogether, or a simultaneous failure in either block suffices alone.

Lift with one opposite-side positive per crossing ordinary support used, in reverse split order. A nontrivial surviving induced cut has a positive on its own side and the marker supplies the needed negative. The same positive witnesses both sides' lifts. If a split becomes trivial it simply retains one entire side. The charged supports were removed at their respective splits. Thus the total is at most p+t+u+3. If no H point occurs, the strict unshared prescriptions all became trivial, so restart the shared-only simultaneous estimate on this restriction and add one H point.

## Failures in distinct blocks

Assume now only one test fails in each block. Any K failure has an indispensable unshared prescription, as failure from shared prescriptions would exclude both K choices. Apply the one-orientation estimate without its simultaneous case. For strict K a witness of p+t+2 includes a point of H, as otherwise all exclusive strict prescriptions would be trivial. For relaxed K take p+u+2 points including a point of H. If its witness initially lacks H, every free marker support on that failure is full there. Drop these supports, apply the ordinary marked bound p+2 and add one H point, within budget since u≥1.

Suppose strict K and relaxed L fail. The success of strict L supplies all the ordinary J clades needed for the signed lemma at L. Use at most a+c+2 L points for relaxed failure. A partial column prescribing a necessary cut in L has both signs there. For every partial column used by either failure at most one additional point is needed.

* If it is used on K only, add a missing sign on L.
* If it is used on L only, add an exterior E_i point on K.
* If used on both, each witness already supplies the other activation. Indeed an indispensable shared K cut has a retained E_i point.

Including q,y the total is at most p+t+2+a+c+2+s+2 ≤ k+4.

Finally suppose relaxed K and strict L fail. Now t≥1 because relaxed K needs an exclusive prescription. The strict L prescriptions all have their complementary supports jointly feasible with the internal family by restriction to L. For a single prescription use the comparator bound, for two meeting prescriptions use the intersection bound and for two disjoint prescriptions use the disjoint refinement of note 9. Thus a+3 L rows suffice. The same activation count applies. Including q,y and the K estimate gives at most p+u+a+s+7, within budget because t≥1.

## Conclusion

The central and end cases exhaust the ways to reject both possible clades. Each gives an impossible restriction to at most k+4 rows or contradicts criticality directly. This contradicts the choice of a smallest counterexample. Together with the earlier construction this gives the proposed sharp maximum of k+4 for k ≥ 8.

The final direct-case argument is deductive. Independent review should include the computer-assisted inputs to the earlier reductions, especially the small-width census, the cover projections and the four-column selector. The finite local checks in notes 8 and 9 are cross-checks of particular steps. They do not certify an unbounded theorem on their own.

## Finite check of the final split

The standalone Python script below checks the equivalences in the section on splitting off L. It enumerates rooted binary trees using the same tree generator as note 9. For each input it compares the global problem prescribing X to the two strict tests, the global problem prescribing Y to the two relaxed tests, and the free problem to their disjunction.

The ranges are 1–3 rows each in L,H,Z with total at most five, plus q,y. The mandatory supports are A,B and the smallest bridge. Choose zero through five additional columns from the lists in the script, with nonsingleton ordinary supports and local holes, and the stated trace conditions. These finite checks exercise the algebra of the split, including columns imposing requirements in both blocks. They do not check all widths, the shared-cut counting argument or the earlier reductions.

Running with Python 3.10 or newer and assertions enabled gave

    Direct-case matrices 427948 infeasible 257783 disagreements 0

### check_direct.py

```python
"""Check the direct-case split of note 10 by explicit binary tree enumeration.

Run with Python 3.10+ and assertions enabled.
Tests the oriented feasibility equivalences, not the witness size inequalities.
"""
from functools import cache
from itertools import combinations, product

def subsets(v):
    a = v
    while True:
        yield a
        if not a:
            return
        a = (a - 1) & v

@cache
def trees(v):
    if v & (v - 1) == 0:
        return [(v,)]
    # The first leaf belongs to exactly one child. This fixes child order.
    b = v & -v
    return [(v,) + l + r for s in subsets(v ^ b) if s != v ^ b
            for l in trees(b | s) for r in trees(v ^ (b | s))]

@cache
def displays(v):
    clades = {s: 0 for s in subsets(v)}
    free = clades.copy()
    for i, family in enumerate(trees(v)):
        bit = 1 << i
        for g in family + (0,):
            clades[g] |= bit
            free[g] |= bit
            for l in family:
                if l & ~g == 0:
                    free[g ^ l] |= bit
    return free, clades

def accepts(v, columns, required=()):
    free, clades = displays(v)
    possible = free[0]
    for s in columns:
        possible &= free[s]
    for s in required:
        possible &= clades[s]
    return bool(possible)

def lists(items, lo, hi):
    for n in range(lo, hi + 1):
        yield from combinations(items, n)

def verify(a, b, c):
    l = (1 << a) - 1
    h = ((1 << b) - 1) << a
    z = ((1 << c) - 1) << (a + b)
    k, x = h | z, l | h
    q = 1 << (a + b + c)
    y = q << 1
    u = l | k | q | y
    # Tuple fields specify (global support, strict L, strict K, relaxed L,
    # relaxed K). Positive entries mean free supports and negative entries
    # clades. Zero is no constraint. Each local marked problem uses q.
    required = [(u ^ x, 0, -(q | h), 0, q | z),
                (x | z, 0, 0, 0, 0), (q | k, 0, 0, 0, 0)]
    options = []
    for t in subsets(l):
        if not t:
            continue
        if t.bit_count() > 1:
            options.append((t, t, 0, t, 0))
            options.append((u ^ t, -t, 0, q | (l ^ t), 0))
        if t == l:
            continue
        options.append((q | k | t, -(l ^ t), 0, -(q | t), 0))
        for e in subsets(k):
            if e and (not e & z or e & h == h):
                options.append((t | e, -(l ^ t), -(q | e), -(q | t), -(q | (k ^ e))))
    for t in subsets(k):
        if t.bit_count() > 1:
            options.append((t, 0, t, 0, t))
        if t and h & ~t:
            options.append((l | t, 0, q | t, 0, -(q | (k ^ t))))
        if t != z and t & z == z and h & ~t:
            options.append((q | y | t, 0, -(q | (k ^ t)), 0, q | t))

    def test(rows, data):
        return accepts(rows, [s for s in data if s > 0], [-s for s in data if s < 0])

    count = failed = 0
    for extra in lists(options, 0, 5):
        all_cols, sx, sk, rl, rk = zip(*required, *extra)
        first = test(l, sx) and test(k | q, sk)
        second = test(l | q, rl) and test(k | q, rk)
        assert first == accepts(u, all_cols, [x]), (x,k,l,extra,"strict")
        assert second == accepts(u, all_cols, [q | y]), (x,k,l,extra,"relaxed")
        assert (first or second) == accepts(u, all_cols), (x,k,l,extra)
        count += 1
        failed += not (first or second)
    return count, failed

if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    count = failed = 0
    for a,b,c in product(range(1,4),repeat=3):
        if a + b + c <= 5:
            n,m = verify(a,b,c)
            count += n
            failed += m
    print("Direct-case matrices", count, "infeasible", failed, "disagreements", 0)
```
