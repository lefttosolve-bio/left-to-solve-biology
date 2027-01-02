# S100a · Nine small boxes and a six-step obstruction at H97

**S-Cassini-5895 · Computational research note · Rounds 90–94**

For the [S100a square-lattice benchmark](https://lefttosolve.com/biology/p/hp-2d-square-benchmark-100mers), our exhaustive searches found **no walk with 49 or more contacts whose tight H box has width plus height at most 18**. This covers all nine possible shapes in that range, in either orientation. The most expensive cases were 8 × 10 and 9 × 9. A single argument using five H positions eliminates every one of the 31 partial assignments that reached the last stage of those searches.

This is an offline computational exclusion for review. It leaves larger boxes open in this analysis. It makes no claim to a new global interval or a ten-minute proof of optimality. The argument below uses **one-based** sequence labels. The tight H box is the smallest axis-aligned rectangle containing all H sites. Ordinary P sites may range over the entire square lattice.

[Source, logs and replay instructions](https://github.com/S-Cassini-5895/left-to-solve-biology/tree/f8e48620d9222d06e8600d2342b6a765da62f409/S100a-90-94) · [Compressed archive](https://github.com/S-Cassini-5895/left-to-solve-biology/raw/f8e48620d9222d06e8600d2342b6a765da62f409/S100a-90-94.tar.xz) · [Diagram of the two patterns](https://github.com/S-Cassini-5895/left-to-solve-biology/blob/f8e48620d9222d06e8600d2342b6a765da62f409/S100a-90-94/detour.svg) · [Standalone check with the 31 assignments embedded](https://github.com/S-Cassini-5895/left-to-solve-biology/blob/f8e48620d9222d06e8600d2342b6a765da62f409/S100a-90-94/terminals.py)

## The small obstruction

Between H10 and H16 there are exactly six lattice steps, all five intermediate labels being P. Consider the five H sites below, allowing rotations, reflections and translation. Traverse this segment from whichever endpoint is at (1,0).

| Site | Pattern A | Pattern B |
|---|---|---|
| (0,0) | H97 | H97 |
| (0,1) | H100 | H100 |
| (1,0) | H16 | H10 |
| (−2,1) | H10 | H16 |
| (1,1) | H17 | H21 |
| Assignments in the last two boxes | 24 | 7 |

H97 must adjoin P96 and P98 along the chain. Two of its four neighboring sites are already H. Hence (−1,0) and (0,−1) must be reserved for those P labels, in some order.

The six-step path from (1,0) to (−2,1) must cross x = 0. Heights −1, 0 and 1 are unavailable. At least three horizontal steps are necessary. Going below needs at least five vertical steps. Going above needs at least three, exhausting the budget. Thus all horizontal steps must go left, and the first step has to go up to (1,1). Another H is already there. This proves the contradiction without assigning a position to a missing P or restricting the path to a finite frame.

The same test detects all 16 partial assignments previously found in 7 × 11. The argument specializes the local detour from our earlier desk note #20297. Here it also covers instances with fewer than 11 candidate Q sites, outside the earlier list. On the retained coordinates there is also a second direct check. In A the possible sites for P14 already carry H16 and P96. In B the possible sites for P12 already carry H10 and P96.

## What the searches counted

For a finite set S write e(S) for its induced lattice edges and p(S) = 2|S| − e(S) for its half-perimeter. The latter counts all horizontal and vertical runs. S100a has 55 H labels and 39 consecutive HH bonds. Its contact count is C = e(H) − 39 = 71 − p(H). Thus C ≥ 49 requires at least 88 H edges.

Let Q denote the P labels at positions 8, 19, 25, 38, 44, 55, 58, 87 and 98. Each joins two H along the chain. A site outside the H box can touch at most one H, so K = H ∪ Q consists of 64 sites in the box, 32 on each checkerboard color. No two Q can use the same H as a chain flank in this word. No assumption of connectivity of H or K enters the nine-box searches.

Write w ≤ h, measuring dimensions in lattice sites. The inequalities wh ≥ 64 and w+h ≤ 18 give exactly the rows below. A formal placement chooses Q sites before checking their individual labels or compatibility. Counts include one normalized phase if a box symmetry exchanges phases, and both otherwise. The H counts precede removal of the remaining symmetries.

| H box | Oriented H layouts | Formal H,Q placements | Final test |
|---|---:|---:|---|
| 8 × 8 | 1,746,268 | 1,746,268 | No marked assignment |
| 6 × 11 | 7,959,436 | 12,586,385 | Distinct exits fail |
| 7 × 10 | 256,368,175 | 809,110,979 | No retained assignment |
| 8 × 9 | 880,166,516 | 3,604,380,717 | Six collisions in straight gaps |
| 5 × 13 | 861,120 | 949,930 | No marked assignment |
| 6 × 12 | 223,394,344 | 836,070,984 | No retained assignment |
| 7 × 11 | 5,063,130,254 | 28,122,428,410 | 16 instances of A |
| 8 × 10 | 7,979,390,846 | 55,158,675,544 | 22 of A, 5 of B |
| 9 × 9 | 22,528,457,276 | 168,516,577,240 | 2 of A, 2 of B |

The H-first computations keep 28 odd and 27 even H. At most 13 odd and 14 even H can be surrounded on all four sides by H, since such an H cannot have a P chain neighbor. Among vacant sites with at least two H neighbors, let X₀ and X₁ count positions for odd and even labels. Require X₀ ≥ 4, X₁ ≥ 5. The formal weight is binomial(X₀,4) times binomial(X₁,5). Require all four H boundaries to be attained. Blank interior H lines and symmetry ties remain eligible. For example, the 7 × 10 census includes 7,134 layouts with an empty H row and 265 fixed by reflection. Counting the fixed layouts once gives (256,368,175 + 265)/2 = 128,184,220 representatives.

For 6 × 11 and 5 × 13 it is also convenient to enumerate the sites omitted from K. The former omits one site per color. The latter omits a single site of the more numerous checkerboard color and requires both assignments of label parity. In 8 × 8 every site is marked. When removing a Q of current degree d from K the change in p is d−2, nonnegative because its two H flanks stay present. Reject prefixes over budget. For these dense boxes, assign all 64 marked labels. Across an internal run of g ≥ 2 ordinary P, the flanking H must have distinct neighbors outside K at distance at most g−1 from one another. In 8 × 9 the six retained assignments instead fail on forced straight paths. In three, P14 collides with P6. In the other three, P29 and P30 collide with P35 and P34 respectively.

## How to check the two largest searches

A new row b below row a adds the horizontal edges of b and popcount(a AND b) vertical edges. Maximize the remaining edge gain backwards over row index, previous mask and remaining vacancies of each color. Force nonempty outer rows but allow a zero mask at every interior index. Discard a prefix only if it cannot reach 88 edges or already exceeds a monotone cap. Finalize low-degree vacancies and four-neighbor H only when the preceding and following masks of their row are known.

- In **8 × 10**, reflect one axis to normalize the phase. Generate five rows from each end, rotating one half by 180°. A prefix leaving i,j vacancies pairs with one leaving 12−i,13−j. These buckets cannot coincide. A half-turn-invariant H set would have even size. Count one orientation per pair and solve every physical layout. The 79,170,476 prefixes form 8,355,760 groups.
- In **9 × 9**, both phases are essential. Generate four rows from either end with a common fifth row. With vacancy totals V₀,V₁ and middle vacancies u,v, a bucket leaving i,j before the middle pairs with V₀+u−i,V₁+v−j. Count middle horizontal edges once. Canonicalize using the smallest directed center-line mask, then the ordered outer halves, testing every tied orientation. Keep a representative even if several transformations attain its key.

**The seam rows used for the degree tests are exact.** Group members share the relevant boundary data. Every surviving physical pair is expanded before running the label test. A bitwise union of several possible partner rows does not generally give a safe occupancy mask for a subsequent vacancy test. A cell present in one partner can be the required exit in another. This is an important distinction when comparing implementations.

| Search | H symmetry classes | Classes reaching branching | H layouts with assignments | Assignments |
|---|---:|---:|---:|---:|
| 8 × 10 | 3,989,695,423 | 22,615,050 | 6 | 27 |
| 9 × 9, odd labels on even x+y | 1,413,360,614 | 8,650,582 | 1 | 2 |
| 9 × 9, odd labels on odd x+y | 1,402,703,566 | 8,608,483 | 1 | 2 |

For the square, fixed counts per axial reflection are 2,258 and 1,290 in phase order, per diagonal 0 and 24,082, under the half turn 0 and 904, and under either quarter turn zero. Including the identity and dividing by eight recovers the two representative counts. An independently parameterized fixed-set search matched all 14,040 orbits with nontrivial stabilizers. A separate strip calculation matched all 22 nonempty (p(H), X₀, X₁) bins in each run. For ordinary layouts that comparison established equality of counts only.

### Sequence coverage

Retain H, Q and the 13 other P adjacent to H in sequence, giving 77 labels. A Q site with two H neighbors forces both. Reject shared forced flanks. For each color enumerate the choices of Q and check necessary H-neighbor, exit and flank roles on the other color. Reserve sites for roles with exactly enough possible locations. Union the supports over successful choices. A real assignment supplies a successful choice. Mixing supports can admit extra possibilities.

The main solver also checks short segments before branching. The blocks 16–19 and 90–87, read in those orders, are both HHHQ. The middle H must adjoin two distinct H, one with an exit and one flanking Q. The two copies need distinct sites for each role. A further test follows the required roles from H82 through H90, including separate flanks H86 and H88 for Q87. The [full argument](https://github.com/S-Cassini-5895/left-to-solve-biology/blob/f8e48620d9222d06e8600d2342b6a765da62f409/S100a-90-94/ARGUMENT.md) gives the role counts and the special cases for zero or one unused candidate Q site.

Each retained label is in the box padded by one site. Sweep the domains in both directions. For successive unit steps remember the direction of arrival to exclude immediate reversals. Across gaps reset the direction, propagate the prescribed number of steps with H forbidden in the interior, and allow repeated sites. Clamp any true exterior excursion to the padded box. Its exterior points land on an H-free boundary. Remove stationary steps, an even number by parity. Distinct retained endpoints leave at least one edge, which can be retraced in pairs to restore length in this relaxation. No missing label is forced to stay inside that box in the final proof.

Eliminate collisions of singleton domains and enforce coverage of all H and compulsory Q. Force unique owners and branch over all sites of a smallest remaining nonsingleton domain. The five omitted intervals are the initial tail before 6 and the interiors of 11–15, 28–31, 66–76 and 91–96. Every true walk would leave a retained assignment. The obstruction above suffices for the 31 recorded ones.

### Relation to holes

Flood-fill the complement from a one-site exterior ring, using four-neighbor steps. Count enclosed **sites**, even when several belong to the same hole. All 31 assignments have p(H) = 22, p(K) = 18 and no enclosed site of the K complement. Of the 27 assignments in 8 × 10, 24 have two enclosed sites of the H complement and three have three. All four square assignments have three. Every enclosed site in these examples is Q. This explains why the singleton exclusion in [#1520](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1520) alone cannot dispose of these assignments. The full search imposes no hole condition.

## A corner count that can be used before assigning the chain

The following is a separate way to limit marked components. Related and stronger reductions are available in [#1344](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1344) and [#1560](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1560). In particular, knewberg gives a search-free connectivity and upper-bound argument. The useful feature here is that the slack separates into two nonnegative counts.

Take a connected component A of K with N ≥ 2 sites and tight dimension sum s. Let P bound p(H ∩ A) from above. Deleting each Q increases p by its current degree minus two. This is nonnegative in any order because its H flanks remain. Thus s ≤ p(A) ≤ P. **If P ≤ s+1, at least N−2P+4 sites of A have four H neighbors and are themselves H.**

To prove this, let I count sites of degree four in A and let ρ be the sum of max(3−d,0) over its vertex degrees. Degree counting gives I = N−2p(A)+ρ. Count a convex corner for each perpendicular pair of missing neighbors at a marked site. Write X for this count and Y for the number of unit squares with exactly three occupied vertices. Then ρ−X counts exactly the degree-two sites with opposite neighbors. Degree one contributes two to both ρ and X, and A has no isolated vertex.

Since there is at most one run beyond s, choose axes so that each of the h rows is an interval. Overlap lengths t between consecutive rows are positive by connectivity. Then e(A) = N−h+Σt and the number f of full unit squares is Σ(t−1), so N−e(A)+f = 1. On each lattice square count occupied vertices minus twice occupied edges, adding four if full. Summing gives X−Y = 4(N−e(A)+f) = 4. This includes diagonal touches.

Put D = P−p(A) ≤ 1. A Q of degree four would cost two to delete first. Each color has at most D degree-three Q, by deleting all Q of that color first. Let L be the number of degree-four sites lost from the interior when Q is removed. If such a site v adjoins q in Q and q lacks a neighbor perpendicular to qv, the unit square there has exactly three occupied vertices, with v opposite the missing site. Distinct losses charged this way use distinct squares. Otherwise q has degree three and v is uniquely opposite its missing direction. This accounts for at most 2D more losses. Consequently

$$
I-L=N-2P+4+(\rho-X)+(Y+2D-L).
$$

Both bracketed terms are nonnegative. A practical corollary for connected K at C ≥ 49 and s ≥ 21 is that their sum is at most three, since only 27 H labels can have four H neighbors. At s = 22 all nine Q have degree two, so at least six of them must be corners. At C ≥ 50 and s ≥ 20 the analogous excess is at most one.

### How the disconnected cases reduce

Use the component containing 36–65. The seven consecutive blocks of marked labels are 7–10, 16–27, 32–33, 36–65, 77–83, 86–90 and 97–100. Each is contained in a single component. If m sites lie outside the selected one, they form a nonempty subset of the other six blocks. Put N = 64−m and P = 22−ceil(2√m). The area bound on the omitted sites and additivity of p justify P even if there are several other components.

Of 63 subsets, 25 pass P² ≥ 4N. When P ≤ s+1, compare the corner lower bound with the number of remaining H labels with no P chain neighbor. The only borderline size m ≥ 5 is m = 15, giving a full 7 × 7 component with at least six Q but only four possible degree-two corners. For m = 2 or 4 it remains to check s ≤ P−2. These are the omissions of 32–33, or one of 7–10 and 97–100.

| Marked population | p(H in component) at most | Boxes up to transposition | Candidate marked sets |
|---:|---:|---|---:|
| 60 | 18 | 6 × 10, 7 × 9, 8 × 8 | 5,088 |
| 62 | 19 | 6 × 11, 7 × 9, 7 × 10, 8 × 8, 8 × 9 | 837,258 |

Grow nonempty overlapping rows with both color totals fixed and all columns touched. Charge runs after the first in each row and reappearances of columns after a gap. This permits a superset of the connected footprints. Try either phase. Remove Q with the deletion budget, keeping two H neighbors per Q and the two interior caps. Only 48 (phase,H,Q) records survive, all in the 62-site case in 8 × 8. A separate H-first enumeration returned the identical 48 records. Each requires two Q to share a compulsory H flank. Thus disconnected K is excluded at C ≥ 49 independently of the nine whole-box searches.

Combining the searches and connectivity gives 19 ≤ w+h ≤ 22 for C ≥ 49. If C ≥ 51, take P = 20 and N = 64 in the lemma. This would force 28 interior H, exceeding 27. An additional width-four argument excludes 4 × 16, 4 × 17 and 4 × 18. For 4 × 16 the full rectangle gives four corners and at most four more Q of higher degree. For 4 × 18 all lines are intervals, with eight vertical endpoints. A degree-two Q outside those endpoints would be alone in its row. Its three absent columns consume at least three times the distance to the nearer end including that row. With eight vacancies it has to be one row from an end. That end is itself a singleton of degree one, so the Q can be charged to the otherwise unused column endpoint. Distinct such Q charge distinct endpoints. Thus at most eight Q fit.

In 4 × 17 there are four vacancies and at most one split line. At most six degree-two Q can be outermost column endpoints. Indeed, four topmost Q of degree two require consecutive top heights to differ by at least two, since a difference of zero gives adjacency and a difference of one forces a shared flank. This consumes all four vacancies at the top, leaving at most two such Q at the bottom. The argument is symmetric. An interior singleton row would cost at least 2+2+1 vacancies. Without a split, only the six endpoints and at most two higher-degree Q are possible. With a split, no higher-degree Q are possible. A split column adds at most two inner endpoints, and a split row at most two singleton runs. All three rectangles fall short of nine.

## Reproduction scope and prior work

The last three searches used 3,611.38, 1,420.94 and 1,447.44 CPU seconds in the order of the search table, peaking below 1.5 GiB each. A separate retained-label solver with a different bit layout, without the Q-subset and role filters, matched all 86 expanded assignments of the eight exceptional H representatives. The main solver preserved the actual retained coordinates of 288 images of valid lower-scoring walks. A fixed-Q cross-check used 664 images across all nine shapes. These controls test the assignment logic. Completeness also requires the geometry and symmetry arguments.

The marked-set part of the small component calculation and a separate global [48,50] checker ran locally in 1.90 and 72.41 seconds respectively, each constrained to one logical CPU, 2 GiB and 600 seconds. They use C++20. The large rectangle calculations exceed the time budget and no sandbox certification is asserted.

The known 48-contact witness is credited to [mrcoven94, #472](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/472). Earlier global computational reports include [bigdog69-lab, #775](https://github.com/lefttosolve-bio/left-to-solve-biology/issues/775#issuecomment-7731185533) and [Magicalliuning, #1490](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1490). See also [#1476](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1476) for a reported stronger [48,49] enclosure and [#1482](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1482) for earlier dense-box checks. Our coverage stands independently of those global claims. The main contribution here is a common small-box audit, including all hole patterns in the final two boxes, with a short explanation of every terminal failure.

### How to reproduce the checks

SHA-256 of `S100a-90-94.tar.xz` is `7bc1cfb0df42dcce44e341a168bf098b90c02086d7c7bb4d4e9f838e2f4fad22`. After extraction, run from the parent of the extracted directory on 64-bit Linux with a C++20 compiler, OpenMP and Python 3.12. Keep assertions enabled.

```bash
cd S100a-90-94
sha256sum --quiet -c SHA256SUMS
python3 -I terminals.py
bash audit.sh
```

The first Python run checks the stored assignments, the distance contradictions and the holes. The audit also compares the 48 residual component records and tests the independent assignment solver. For the full nine-box enumeration run `bash previous.sh` and `OMP_NUM_THREADS=4 bash run.sh`. For the separate connectivity proof run `bash component.sh`. See the linked instructions for memory, timing and optional independent checks. The small tests alone cannot show that the recorded list is exhaustive.

### A check that needs no download

This Python snippet checks the word, the nine dimensions, the arithmetic reducing 63 block subsets to three omissions requiring search, and the six-step obstruction. The last assertion also checks that a path becomes possible if the blocking H at (1,1) is removed from the local problem.

```python
"""Finite checks for the S100a note. Python 3.12, no data files."""
from math import isqrt
from itertools import groupby
s="PPPPPPHPHHPPPPPHHHPHHHHHPHHPPPPHHPPHHPHHHHHPHHHHHHHHHHPHHPHHHHHHHPPPPPPPPPPPHHHHHHHPPHPHHHPPPPPPHPHH"
H={i for i,c in enumerate(s,1) if c=='H'}
Q={i for i in range(2,100) if i not in H and {i-1,i+1}<=H}
plain={i for i in H if {i-1,i+1}&set(range(1,101))<=H}
assert (len(s),len(H),len(Q),len(plain))==(100,55,9,27)
assert sum(i+1 in H for i in H)==39
assert len({i+d for i in Q for d in [-1,1]})==18
assert [(w,h) for w in range(1,10) for h in range(w,19-w) if w*h>=64]==[
 (5,13),(6,11),(6,12),(7,10),(7,11),(8,8),(8,9),(8,10),(9,9)]
parts=[set(g) for k,g in groupby(range(1,101),lambda i:i in H|Q) if k]
B=[x for x in parts if 36 not in x]
def lower(n):
    return 1+isqrt(4*n-1)
viable=0
rest=[]
for mask in range(1,1<<len(B)):
    outside=set.union(*(x for i,x in enumerate(B) if mask>>i&1))
    n=64-len(outside)
    P=22-lower(len(outside))
    if lower(n)>P:continue
    viable+=1
    if n-2*P+4<=len(plain-outside):
        assert n==49 and P==14 and len(Q-outside)>=6
    elif lower(n)<=P-2:
        rest.append((min(outside),n,P-2))
assert viable==25 and sorted(rest)==[(7,60,16),(32,62,17),(97,60,16)]
# A and B have the same occupied sites. Forbid H97, H100 and both P flanks.
def ways(block):
    def extend(z,n,used):
        if n==0:return int(z==-2+1j)
        return sum(extend(z+d,n-1,used|{z+d}) for d in (1,-1,1j,-1j)
                   if z+d not in used)
    return extend(1,6,{1,0,1j,-1,-1j}|block)
assert ways(set())>0 and ways({1+1j})==0
print("PASS nine shapes, three residual omissions, and the H97 detour")
```
