# Twelve is optimal for the reverse-complement cell (8, 6, 4)

**Result.** The maximum number of representatives is
$A_4^{\mathrm{GC,RC}}(8,6,4)=12$. Every optimal code, after adjoining its reverse complements, has exactly six copies of each letter in every column.

This resolves the upper-bound alternative in the problem statement for the second [Gaborit–King table](https://rambutan.umassmed.edu/king/dnacodes.html), row 8, column 6. The table already gives the lower bound 12 with superscript s (stochastic local search). The contribution here is an exhaustive upper certificate. The ordinary GC table and the distance-five cell are separate problems.

## Lower bound

The program prints 12 representatives and checks the closure of size 24 directly. Every word has length eight and exactly four letters from C,G. Among the 276 unordered pairs, 240 are at distance six and 36 at distance eight.

For a compact description, use the field of eight elements modulo $z^3+z+1$, encoded by coefficient bits with the constant coefficient first. Write P for dropping the low bit. Index the positions by 0,2,4,6,7,5,3,1 in that order. Use the alphabet A,T,C,G numbered 0,1,2,3. For a from 2 through 7 and a two-bit offset b use

    word(a,b)[x] = P(a x) XOR b XOR (x mod 2).

Here multiplication is in the field. Reversal adds 1 in the field to each index and complementation toggles the low output bit. Thus reverse complementation replaces b by b XOR P(a), a fixed-point-free involution. Keep the smaller offset from each pair.

## Upper bound

Let R denote reverse complementation. A code of m representatives yields a set of 2m distinct words closed under R with pairwise distance at least six. Indeed the condition includes the distance from each word to its own image, and R preserves distance. Any two distinct rows agree in at most two positions.

We prove that if **seven rows share a letter in one column**, the closed set has at most 16 rows. This suffices because 26 rows force such a group by pigeonhole. It also forces the stated column balance for 24 rows.

### Normalization

Complement one end of every mirror pair once as a change of coordinates. This preserves GC content and conjugates R to a plain swap of the two positions in every pair. Put the distinguished column first and its partner second. We can name the shared letter 0 and the other letter of its class 1. The other class uses 2 and 3. Both classes have size four in every word, so interchanging the classes globally is harmless. Within any mirror pair we may apply the same class-preserving letter permutation at both ends. We may also reorder the pairs or exchange their ends. All these operations commute with the normalized R.

### The seven rows

Remove the common first column temporarily. An unordered pair of rows can agree at most once more. Seven entries in four bins create at least three equal pairs, attained only for multiplicities 2,2,2,1. Over the seven columns this accounts for all 21 pairs, so every column has these multiplicities and every row pair agrees exactly once there.

In each remaining column the class containing 0 occurs at least three times. The seven rows have exactly 21 remaining entries in that class. Hence each column has three such entries, a doubleton and the singleton. Every row is the singleton once since it meets six other rows once each. It is in a class-0 doubleton twice.

There cannot be an eighth row with the same first letter. In each of the seven remaining columns it would have to match at least one row. Matching any doubleton would exceed seven agreements in total. Matching only singletons would put all seven entries in the same class, which violates the weight condition.

In the mirror column the number of zeros is positive and even. Rows with zeros at both ends of this pair form whole two-element R-orbits, and we just proved the seven-row group is complete. Thus exactly two rows have mirror letter 0. Name them rows 0 and 1, interchanged by R. By numbering the other rows, the mirror column is now (0,0,1,2,2,3,3).

### Exhaustive check

The following are counts of branches, without any claim that distinct branches are nonisomorphic.

| Stage in run.py | Remaining branches |
|---|---:|
| factors | 416 |
| blocks | 640 |
| layouts | 1,856 |
| compatible closed starts | 16 |

1. Each of the seven columns gives a matching of three disjoint edges on the seven row indices, omitting its singleton. Together they partition the edges of the complete graph. The mirror column fixes three edges and omits row 2. For each other omitted row, enumerate all pairings of the other six indices and retain disjoint edge sets. The order by omitted row merely indexes the columns.
2. Choose the class-0 doubleton in each of the other six columns. Keep degree two at every row including the fixed edge (0,1). Use a provisional labeling with singleton 1, chosen edge 0 and the other edges 2 and 3.
3. Pair these six columns in every possible way. On each pair the first column can be put into its provisional form by the allowed simultaneous renaming at both ends. On the second column try both within-class swaps independently, giving four possibilities. Require the first two rows to be images of one another. This retains all relative labelings without assuming that the two columns can be relabeled independently.
4. Adjoin the images of rows 2 through 6. Check all pairs among the resulting 12 rows, including each row against its own image. Each surviving start consists of six R-orbits.
5. Enumerate all $4^8$ words. New orbits must avoid 0 in both distinguished positions since those two groups are already exhausted. Require weight four, distance at least six within the orbit and compatibility with the start. Keep the lexicographically smaller word of each orbit. The start is closed, so checking one orientation against it suffices.
6. Join candidates x,y if x is at distance at least six from both y and R(y). This checks all four comparisons by symmetry. Every start has eight candidates, eight edges and **no triangle**. At most two new orbits can coexist, establishing the bound of 16 rows in this case.

Run python -I run.py with assertions enabled. The first two JSON records contain the construction and search counts. The final record gives the maximum number of representatives as an exact point interval. Only the Python standard library and integer arithmetic are used.
