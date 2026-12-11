# An optimal DNA forward scheme for (7,8)

The scheme charges **214,748,376 of the 1,073,741,824 fifteen-letter contexts** over A, C, G and T. Its density is exactly **26843547/134217728**, the necklace lower bound for seven consecutive 8-mers. The certificate checks the forward inequality at every context through the exact partition below.

## How to select an 8-mer

Use A < C < G < T. For a fourteen-letter window, form a fourteen-bit mask with a 1 at every occurrence of its least letter. Read all masks from left to right with the first bit most significant. A mask has period three when every bit equals the bit three positions later wherever both exist.

1. If the mask is constant or fails period three, return its entry in `BINARY_OFFSETS` in `run.py`. This table lists one digit from 0 to 6 for every mask in increasing integer order. The digit is the zero-based start of the selected 8-mer.
2. For a nonconstant mask of period three, exactly one bit in the first three differs from the other two. Let `s` be the index immediately after that bit, wrapping 2 to 0. Starting at `s`, take four consecutive, disjoint groups of three DNA letters. They all fit because `s` is at most 2.
3. Among the four triplets, mark every occurrence of the lexicographically least triplet. Interpret the four marks as a four-bit number `b`. Return `s + 3 * H[b]`, where the entries of `H` from index 0 to 15 are `0,1,0,0,1,1,0,1,0,1,0,0,1,1,0,0`.

The binary table was found by matching optimal cyclic offset patterns on shared fourteen-bit windows. The two available offsets in the triplet rule differ by three. While the same four triplets remain in view, moving the window right by one decreases the offset by one. When the triplets advance, their letters can distinguish circles with the same repeating mask. For example, the circle of four copies of ACC followed by ACG has a repeating A mask and least period fifteen. Starting at the first A, the scheme charges precisely the shifts numbered 1, 4 and 10.

## Why the count covers every word

Write a context uniquely as a first letter, a thirteen-letter interior and a last letter. Fix the least interior letter and its nonempty occurrence mask. If this mask fails period three, it contains two positions three apart with unequal bits. Appending or prepending a letter at least as large as the interior minimum preserves both bits and their separation. If the end letter is smaller, it becomes the unique minimum and its singleton mask at the end also fails period three. Thus each of the two window offsets is determined by the fixed interior mask, its minimum and the corresponding end letter. Every filling of the unmarked interior positions gives exactly the same pair of offsets for these ends.

If there are `r` unmarked positions and `q` alphabet letters larger than the minimum, this class contains exactly `q**r` interiors. The verifier evaluates one representative with this integer weight. When the interior mask has period three, the verifier enumerates every filling separately with weight one and applies the triplet rule whenever it arises. This includes constant interiors. The only interior with T as its least letter consists of thirteen T's.

There are 24,552 classes with a mask that fails period three, accounting for 67,061,178 interiors. The other 47,686 interiors are checked individually. The weights sum to 67,108,864, or 4^13. For each representative the verifier tries all 16 ordered pairs of end letters, checks that both offsets lie in 0 through 6, rejects a prefix offset greater than one plus the suffix offset, and adds the multiplicity to the charge count exactly when those two quantities differ. It also checks the total multiplicity against 4^15.

## Lower bound and error analysis

On a rotation class of size p, each uncharged shift decreases the offset by one. Offsets lie in 0 through 6, so the cyclic distance between consecutive charges is at most 7. There is at least one charge because the offsets return to their initial value after a full cycle. Hence each class needs at least ceil(p/7) charges.

| Least period p | Rotation classes | Required charges per class |
|---:|---:|---:|
| 1 | 4 | 1 |
| 3 | 20 | 1 |
| 5 | 204 | 1 |
| 15 | 71,582,716 | 3 |

The program obtains the class counts independently of the witness. In increasing divisor order, it subtracts from 4^p the counts of words with least period a proper divisor of p. Dividing the remainder by p gives the number of primitive necklaces of length p. The resulting charge lower bound is 4 + 20 + 204 + 3 × 71,582,716 = 214,748,376. This is the bound of Kille, Groot Koerkamp, McAdams, Liu and Treangen, *A near-tight lower bound on the density of forward sampling schemes*, Bioinformatics 41(1), btae736.

Run the certificate from this directory.

```sh
time python3.12 -I run.py
```

The program checks that the observed count equals the bound, divides by 4^15 using an exact fraction, and prints the same rational number at both endpoints. All operations on counts and masks use integers. The enclosure has zero rounding error.

```json
{"interval": ["26843547/134217728", "26843547/134217728"]}
```
