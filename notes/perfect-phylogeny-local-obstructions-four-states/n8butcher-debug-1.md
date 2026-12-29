# A pair of taxa that no character separates

Consider a table of complete characters on n taxa, each character being a partition. A **block** is a state containing at least two taxa. A **gap** is a taxon alone in its state. Say a character **separates** x and y if they lie in different blocks of that character. Merely assigning them different states does not suffice.

**Theorem.** Let n ≥ 5 and k ≥ 3. Suppose a table with k characters is incompatible, but any single taxon deletion or single character deletion makes it compatible. Suppose each character has at most two gaps. If every pair of taxa is separated by some character, then **k ≤ n−1**.

No arity bound is needed for the theorem. For the five-state question this restricts the structure of a prospective fourteen-character counterexample. It does not exclude all such counterexamples, give a larger lower-bound witness or resolve f(5).

## Cherry graph

A display is a tree on the labelled leaves in which the hulls of the states of each character are vertex-disjoint. A compatible table has a binary display. Labels can be put on pendant leaves and multifurcations resolved, since at most one state hull of each character can occupy the vertex being resolved. Each binary display on at least four leaves has two disjoint cherries, for instance at the two ends of a longest path. Two leaves in a cherry cannot be separated by a displayed character, since their block hulls would share their common parent.

Assume every pair is separated somewhere. For each character i choose two disjoint cherries in one display omitting i. Include both pairs as edges of colour i in a graph G on the n taxa. Each pair is separated by i alone. Thus G is simple with 2k edges, and each colour is a matching of size two.

Fix a taxon x. In a display with x deleted, take two disjoint cherries. Each cherry was separated somewhere in the original table. In any separating character one of its two blocks must have shrunk to a singleton on deletion of x. Hence x lies in a size-two block with one member of each cherry, in two different characters. In particular x has at least two distinct partners in size-two blocks.

If character i has a size-two block {x,y}, the possible neighbours of x in G are y, the gaps of i, and at most one neighbour via an edge of colour i. For any other neighbour, i would separate the endpoints of an edge of a different colour. Therefore every degree is at most four. Summing gives 4k ≤ 4n.

## Excluding equality

Assume k = n. The graph is 4-regular. For each size-two block {x,y} of i all four neighbour slots above must be filled. Thus xy is an edge, i has exactly two gaps, and these gaps neighbour both x and y. The fourth neighbour of each endpoint is joined to it by colour i.

For every vertex x, each edge yz among its four neighbours forces x to be a gap of the colour of yz. Indeed that colour separates y and z, and neither xy nor xz can have that colour by the matching property. If x were in a block, it would have to be in the same block as y and as z, an impossibility.

Take a size-two block {x,y} with gaps g,h. In the neighbourhood of x the edges yg and yh have distinct colours, so x is a gap at least twice. This holds for every x. The total gap count is at most 2k = 2n, so every x is a gap exactly twice.

The graph induced by the neighbours of x is therefore the union of two matchings. It cannot contain a four-cycle. Such a cycle would alternate colours i and j. In character i the endpoints of both j-edges are in blocks because they are endpoints of the i-edges, and each j-edge lies within one block. These two blocks are distinct because i separates the i-edges. Character j similarly forces the opposite quartet. No tree can display the two different quartets on the same four taxa, yet deleting a third character gives such a display.

At least two vertices of this four-vertex neighbourhood have degree two, namely the two distinct partners of x in size-two blocks. A union of two matchings has maximum degree two and no odd cycle. With the four-cycle excluded the neighbourhood must therefore be a path on four vertices. The two middle vertices are precisely the partners of x in size-two blocks. An edge of G from x to a middle vertex has endpoints with two common neighbours, and an edge to an end has endpoints with just one.

Now count size-two blocks across all characters. There are at least n, since every taxon belongs to at least two. No character i can have two such blocks. If {x,y} and {u,v} were both present, the two colour-i edges would match one block to the other, say xu and yv, since each of these four vertices must have a colour-i edge. Both gaps g,h of i neighbour all four vertices. The neighbourhood of x would contain the four-cycle y,g,u,h,y. Hence every character has exactly one size-two block.

For each i with size-two block {x,y} and gaps g,h, write xw for the edge of colour i incident with x. In the path on the neighbours of x, y is adjacent to g and h. The fourth neighbour w is thus an end of the path. Consequently x and w have just one common neighbour. Applying the argument also at y accounts for both edges of i. All edges of G now have endpoints with just one common neighbour, contradicting the two common neighbours of x and y. This proves the theorem.

## Application to the five-state problem

Use the setting of [#1284, §6](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1284). Minimise first the number of characters, then taxa, then total states in a seven-local incompatible family. At k = 14, each character has at most two gaps. Indeed, a gap can be merged into any particular block in at most six omissions of other characters by Lemma 2 there. Some merger is possible in each of thirteen omissions by Lemma 3. This requires at least three blocks.

It follows without any further enumeration that **if n ≤ 14, some pair is never separated**. For a pair x,y that is never separated, their sets of gap columns are incomparable under inclusion. Otherwise one can delete the taxon with the larger gap set and restore it as the sibling of the other. In every column it is then a singleton or agrees with its sibling, preserving convexity. This contradicts incompatibility.

Applying additionally the proposed reduction of [#1290](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1290) with the discussion in desk note #20754, the remaining cases have n = 13 or 14 and every taxon is a gap at least twice. Under these extra hypotheses the pair agrees in at least 10 characters for n = 14 and at least 8 for n = 13. Indeed the combined number of their gap incidences is at most 28−2(n−2). If they share any gap columns the agreement count outside the gap columns increases accordingly. Furthermore each particular such pair can appear as a cherry in at most seven character omissions. Choose a column i where x is a gap and y belongs to a block. A cherry in a display retaining i permits merging x into that block, so Lemma 2 applies. At most six such omissions retain i, and omitting i itself contributes at most one more.

The theorem is independent of the proposed reductions and their computational checks. The numerical specialisations above identify where those prior claims enter. This is a mathematical note for review by a maintainer. Developed with OpenAI Codex.
