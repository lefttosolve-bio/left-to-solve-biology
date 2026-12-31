# Exactly 22 ordinary constant-GC words at length seven and distance five

**Theorem.** $A_4^{\mathrm{GC}}(7,5,3)=22$.

This closes a cell in the first [Gaborit–King table](https://rambutan.umassmed.edu/king/dnacodes.html) under the upper-bound alternative of the [problem](https://lefttosolve.com/biology/p/dna-codes-constant-gc-content). The table already lists 22 with superscript l. The contribution is a finite exhaustive proof of the matching upper bound. The distance is Hamming distance and the only composition constraint is three letters in C,G per word. No symmetry or reverse-complement condition is imposed on the code.

Run python -I run.py with assertions enabled. The program uses the standard library only. It prints the construction, enumeration counts, progress and the exact interval [22,22]. The input consists only of the 22 literal words and small integer parameters in the program. The search regenerates every graph and starting block from scratch.

## Lower bound

The program checks the size, alphabet, lengths, GC weights and distinctness of the witness. Of the 231 unordered pairs, 159 have distance five, 45 have distance six and 27 have distance seven.

## Why seven rows suffice to start

It is enough to exclude a 23-word code, since any larger code contains one. It would have 92 entries in A,T. Some column would have at least 14 such entries since $7\cdot13=91$. Move that column to the front, call its more frequent A,T letter A and choose seven rows beginning with A. There may be more. We leave the other rows unrestricted except that at least seven of them must start with A or T.

Deleting the leading A from the chosen rows leaves a matrix with seven rows and six columns. Each row has GC weight three, and each pair agrees in at most one column. A column determines a set of unordered pairs of equal entries, called its mask. The six masks are disjoint subsets of the 21 row pairs. Each mask has size at least three since the most even distribution of seven entries into four bins is 2,2,2,1. Consequently each has size at most six, and at least three columns have size three.

## Exhaustive enumeration of starting blocks

All equivalences below preserve the existence of an extension. Permute the seven chosen rows freely. Permute the six suffix coordinates and independently swap A with T and C with G within each coordinate. The coordinate operations can be applied to every word of an extended code and leave the leading letter untouched.

1. **Column representatives.** Enumerate all $4^7$ labeled columns. Within each letter class, order the counts from larger to smaller and break positive ties by first occurrence. This selects one representative under the within-class swaps. For storage, norm renames each class by order of first appearance. The type records the two sorted pairs of counts. Each type has a fixed mask size.
2. **Profiles.** Order types by increasing mask size, breaking ties by their fixed generation order. Enumerate multisets of six types with total GC count 21 and total mask size at most 21. There are 16 column types and 49 profiles.
3. **Row symmetries.** Every column of the first type can be mapped to column ID zero by a row permutation followed by normalization, since its multiplicities are fixed. Take it as the anchor. It has multiplicities 2,2,2,1. Try all permutations of the seven rows and tabulate the 16 that preserve the normalized anchor. They act on the other columns by permuting rows and normalizing again.
4. **Joining columns.** Within each type, column IDs can be sorted strictly increasingly because a repeated column would repeat a nonempty mask. Maintain the candidate set for each later column by intersecting with the disjoint-mask condition and, for equal types, requiring a larger ID. Stop if some row already exceeds weight three or cannot reach it with the remaining positions.
5. **Pruning by the anchor symmetries.** Retain a lexicographically least ID list under these 16 permutations, sorting inside equal-type groups after each action. The anchor remains first. In particular, if any permutation sends the second ID to a smaller one, sorting can only make the new second ID smaller still or equal to that image. Thus this check is already safe at depth two. The complete-list test leaves 4,993 blocks.
6. **Further deduplication.** For each mask-size-three column, group the rows by its four letters. Try both orders within each class of letters and all orders of rows within each letter group. For each resulting row permutation, normalize and sort all columns. Use the smallest such matrix as a key. Equal keys explicitly exhibit equivalent matrices, which is all that is needed for safe merging. There is always at least one trial column. This gives 1,893 keys.

## Exhaustive extension test

In lexicographic order on A,T,C,G there are $\binom73 2^7=4480$ words of the required composition. The first $2\binom63 2^6=2560$ start with A or T. Two vertices are adjacent exactly when they differ in at least five positions. To compute this relation, encode letters by two bits and XOR the two encodings. OR with a right shift by one and mask with 0x1555 to get one low bit per unequal position. All operations are exact integers.

For each block, restore the seven leading A letters. Keep only common neighbors of all seven words. This also excludes the seven words themselves. We seek a 16-clique with at least seven A,T-prefix vertices. The program stores local adjacency rows as bit sets in the original order.

* select chooses seven A,T-prefix vertices in decreasing index order. To see coverage, take the seven largest such indices in any proposed completion. After each choice all smaller needed indices are still present, as are all adjacent C,G-prefix vertices. The checks on remaining counts discard only branches that cannot fit the required A,T choices or the total still needed.
* complete chooses the remaining nine vertices from either prefix class, again in decreasing order. This permits additional words starting with A and any split of the remaining letters. Each recursive step intersects the remaining set with the chosen vertex's neighbors. The only bound here is cardinality.

All 1,893 tests return false. This excludes every 23-word code.

## Cross-check

A separate local Java extension search also tested all 4,993 blocks before the last deduplication. It enumerated the full number of additional A,T-prefix words, then filled the remainder with C,G-prefix words. It found no extension either. This cross-check uses the same starting blocks. The submitted Python program is self-contained and does not rely on the Java run.
