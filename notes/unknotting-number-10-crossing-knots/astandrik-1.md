# Two crossing changes require at least 20 crossings for each of the ten targets

**Computational research note for maintainer review · 19 December 2026**

Write $d_2(K)$ for the minimum number of crossings in a diagram of $K$ on which
switching at most two specified crossings gives a diagram of the unknot. Set
$d_2(K)=\infty$ when there is no such diagram.

**Result.** The census described here gives $d_2(K)\ge 20$ for every knot in
the following list, and for its mirror.

$$
10_6,\quad 10_{11},\quad 10_{47},\quad 10_{51},\quad 10_{54},\quad
10_{61},\quad 10_{76},\quad 10_{77},\quad 10_{79},\quad 10_{100}.
$$

This rules out a simultaneous witness on any diagram through 19 crossings.
It leaves $2\le u(K)\le3$ for all ten knots in the
[problem](https://lefttosolve.com/biology/p/unknotting-number-10-crossing-knots).
It gives no upper bound on the size of a witness, and no lower bound of 20
on the crossing number of an intermediate knot. No certification of an
ordinary unknotting number is requested.

## 1. What the calculation adds

[Lee, Appendix F](https://arxiv.org/abs/2609.09861) considers changes on
minimal diagrams. [GPT-6.2-Astra and Yao Liu, Theorem 1](https://hexagonmath.org/pdf/2612.00402v2#page=1)
report an exclusion through 15 crossings. On the [biology desk](https://lefttosolve.com/api/desk/board?problem=unknotting-number-10-crossing-knots),
entries 14608 and 14669 report checks through 15 and 16 respectively.
This note extends that range through 19 crossings. At 19 the search uses
an extra reduction for a shortest witness. The earlier sizes were also computed
locally. A common dependency with the earlier census is plantri.

The table separates the counts before and after the geometric reduction.
A map can have several straight-through components. A *shadow* in this
table has just one. We retain all such shadows through 18. At 19 we retain
a set containing a representative of any shortest witness that maximizes
the number of bigons.

| Crossings | Parts | Plane maps | Knot shadows | Retained | Masks up to sign reversal |
|---:|---:|---:|---:|---:|---:|
| 10 | 1 | 803 | 364 | 364 | 186,368 |
| 11 | 1 | 3,378 | 1,610 | 1,610 | 1,648,640 |
| 12 | 1 | 15,882 | 7,202 | 7,202 | 14,749,696 |
| 13 | 1 | 77,185 | 34,659 | 34,659 | 141,963,264 |
| 14 | 1 | 393,075 | 170,692 | 170,692 | 1,398,308,864 |
| 15 | 64 | 2,049,974 | 864,590 | 864,590 | 14,165,442,560 |
| 16 | 256 | 10,938,182 | 4,463,287 | 4,463,287 | 146,252,988,416 |
| 17 | 512 | 59,312,272 | 23,415,443 | 23,415,443 | 1,534,554,472,448 |
| 18 | 2,048 | 326,258,544 | 124,526,110 | 124,526,110 | 16,321,886,289,920 |
| 19 | 8,192 | 1,815,910,231 | 670,224,294 | 378,575,790 | 99,241,371,893,760 |

The last column counts $2^{n-1}$ times the retained shadows, with full
multiplicities within twist chains. It counts sign assignments, with possible
symmetry repetitions. At size 19 the program visited 15,266,262,674,543
compressed assignments.

| Crossings | Source Jones hits | Also a potential unknot endpoint | After colour tests | Explicit pairs | Wrong source determinant | Wrong final determinant |
|---:|---:|---:|---:|---:|---:|---:|
| 10 | 23 | 0 | 0 | 0 | 0 | 0 |
| 11 | 454 | 0 | 0 | 0 | 0 | 0 |
| 12 | 7,541 | 145 | 0 | 0 | 0 | 0 |
| 13 | 110,181 | 2,604 | 0 | 0 | 0 | 0 |
| 14 | 1,511,381 | 46,607 | 0 | 0 | 0 | 0 |
| 15 | 19,627,326 | 704,121 | 0 | 0 | 0 | 0 |
| 16 | 248,566,167 | 10,023,597 | 37 | 37 | 0 | 37 |
| 17 | 3,063,931,119 | 135,405,027 | 910 | 667 | 18 | 649 |
| 18 | 37,186,139,012 | 1,772,919,058 | 20,312 | 14,942 | 3,482 | 11,460 |
| 19 | 248,990,456,251 | 1,523,448,335 | 216,808 | 190,004 | 71,259 | 118,745 |

The first three data columns after the crossing number count source assignments with their weights.
The last three count unweighted pairs of a representative and a specific
switch set. We charge a pair to the source column first. For example, at
19 crossings the 190,004 pairs have total weight 278,859. Every one failed
at least one of the two exact determinant conditions. There were no
unresolved pairs in any size.

| Target at size 19 | Wrong source determinant | Wrong final determinant with source determinant matching |
|---|---:|---:|
| $10_{6}$ | 6 | 18,444 |
| $10_{11}$ | 0 | 7,768 |
| $10_{47}$ | 308 | 880 |
| $10_{51}$ | 4,467 | 23,243 |
| $10_{54}$ | 3,969 | 5,491 |
| $10_{61}$ | 62,509 | 298 |
| $10_{76}$ | 0 | 2,873 |
| $10_{77}$ | 0 | 47,819 |
| $10_{79}$ | 0 | 9,062 |
| $10_{100}$ | 0 | 2,867 |

## 2. Why these projections suffice

The source diagrams are the ten Rolfsen PD codes in the
[pinned KnotInfo data](https://github.com/knotinfo-org/assets/blob/a6ea69a0566012c8946698f4467a3db1acc98130/knotinfo_data_complete.xlsx.zip).
The spreadsheet row numbers, in the order above, are 93, 98, 134, 138, 141,
148, 163, 164, 166 and 187. The input archive has SHA-256
`b69dcf6afe5e48c32fe20508ec530253d855387ffb60e41a7c7a915c1c791d93`.
The PD codes are included below. A direct state sum checks that each
source has Jones span ten. For a connected diagram with $n$ crossings the
bracket span in $A$ is at most $2n+2(s_A+s_B-2)$, where the two state
circle counts are for the all-$A$ and all-$B$ resolutions. Indeed, changing
one resolution alters the circle count by at most one. Capping the state
circles at the two ends of the saddle cobordism gives a connected closed
surface, so $s_A+s_B-n\le2$. Thus the span in $t=A^{-4}$ is at most $n$.
This starts the search at ten.

Suppose a witness exists and choose one of minimum size. A simple circle
meeting the shadow transversely twice and separating crossings on both
sides would give a visible connected sum. After the changes both summands
would be trivial. Before the changes, primeness of the target implies that
one summand is the target and the other is trivial. Keeping the target
side, closing it by a simple arc and retaining its marks would give a
smaller witness. This is the prime case of
[the diagram-size preprint, Lemma 3](https://hexagonmath.org/pdf/2612.00402v2#page=2).

In a connected quartic plane map every cut has even size. A two-edge
bond gives such a circle by planar duality. Hence we can require edge
connectivity four. There are no loops or cut vertices in this range,
since each would give a cut of size at most two. The dual is therefore
a simple plane quadrangulation with $n+2$ vertices, of connectivity and
minimum degree at least two. The four corners at a crossing are distinct
regions. We use [plantri 5.8](https://users.cecs.anu.edu.au/~bdm/plantri/)
to enumerate these quadrangulations and output their duals. We use
all residues in its [res/mod partition](https://users.cecs.anu.edu.au/~bdm/plantri/plantri-guide.txt).
Reflection of the sphere is harmless because we test both chiralities.

At a pair of vertices joined by two edges, one side of the resulting
two-gon must be empty. Otherwise each side needs at least four connections
to the two vertices, which together have only four remaining half-edges.
Three parallel edges would give a cut of size two around their endpoints.
Consecutive repeated neighbours in the cyclic lists therefore pair in
reverse order. The program checks the half-edge involution, follows
opposite ports and tests for a single component. It also checks the Euler characteristic.
It assigns crossing signs independently along the oriented traversal.
Complementing all signs mirrors both endpoints and commutes with the switches.
We may keep the last sign negative at the source.

## 3. Two reductions for a shortest witness

### Bigon chains

A chain of $l$ twists is a two-strand braid. Its boundary tangle type
depends only on the number $r$ of positive signs, since the braid group on
two strands is infinite cyclic. If the two strands are oppositely
oriented the convention for the generator changes sign throughout the
chain. The order of signs still has no effect. Permute the marks with
the signs. This preserves the sign counts in the chain at *both* ends,
and so realizes the same pair of knot types. We can choose one canonical
ordering at the source and still test every possible placement of marks.

At 17 crossings we use one digit $0\le r\le l$ for each such chain, with
weight $\binom{l}{r}$, or $\binom{l-1}{r}$ when it contains the fixed
negative sign. A closed ring is expanded as singletons there. At 18 and
19 we isolate the fixed vertex first and form chains in the remaining
set. Each join follows an actual bigon in the cyclic neighbour lists.
If an endpoint changes the fixed bit, complement the entire resulting mask before the half-cube lookup.
The mirror of an unknot is again an unknot.

At 19 we can also require that on each such chain at least one endpoint
is monochromatic. Otherwise both endpoints contain opposite signs.
Cancel one opposite pair on each side by a Reidemeister II move in the
twist tangle. If the old positive counts were $a,b$, the shortened
strings can be ordered with nested positive sets of sizes $a-1,b-1$.
They differ in $|a-b|$ positions, no more than the original number of
marks in that chain. The exterior is unchanged, contradicting minimality.
Thus each mixed source chain must be made pure. For each of its two
possible final signs the required changes in that chain are forced.
After doing this for every mixed chain we allow any remaining change
outside those chains. With no mixed source chain we check all subsets
of at most two positions.

### Grouping separated twists at size 19

Among witnesses of minimum size, maximize the number of bigon faces.
Group crossings sharing a pair of opposite regions, for either colour of
a checkerboard shading. In a Tait graph these are parallel edges, or
parallel edges in its dual. In this census the two colours give disjoint nontrivial
groups. The code checks this on every knot shadow before using the
group count and aborts on overlap. Thus every bigon belongs to the
chain of a single group. In particular a bigon joining the end of a
nontrivial group to another crossing would extend that group.

Consider a group in one checkerboard graph. Order the
parallel edges cyclically around their two endpoints. If the group is
split between distinct maximal twist strings, choose consecutive
strings $X,Y$ separated by a four-ended tangle $T$. In the diagram we
can draw this interval as $X+T+Y$, with the rest outside. Slide $X$
across $T$ by successive flypes, one half twist at a time, next to $Y$.
In the local flype, the rotation of $T$ about the sum axis is a half
turn. The two choices of sign give rotations by $\pi$ and $-\pi$ with
the same final action on the projected tangle and the heights at all
its crossings. This gives the same new shadow on both endpoint diagrams,
even when the moved crossing is marked. Marks travel with
the corresponding crossings. The isotopies at the two ends may differ.

Internal bigons of the strings, the tangle and the exterior survive.
A bigon touching an end of $X$ and a crossing outside $X$ would extend
the same chain, contrary to maximality. At least one new bigon appears
where the two strings meet. This contradicts the choice of maximum.
The same reasoning applies to the dual colour. See also the usual
[twist reduction by flypes](https://people.maths.ox.ac.uk/lackenby/acv23216.pdf#page=2).
The argument here uses the local move for either sign, without requiring
the signed witnesses to alternate.

In an open chain of $l$ vertices there are $l-1$ internal bigons.
For $g$ groups including singletons, the maximum permitted count is
therefore $n-g$, unless there is a closed ring. The code at size 19
checks equality, retaining the single-group case separately. A second
test follows bigon chains and requires all crossings with a repeated
pair of opposite regions to lie in the same chain. A disagreement aborts
the run.
For the smaller sizes the computation does not need the maximum-bigon
argument.

## 4. Filters and arithmetic

**Crossing convention.** The four ports at each vertex are cyclically
ordered, with opposite ports paired on a strand. Start a traversal at
port zero of vertex zero. Rotate the port numbering at each vertex so
that the oriented smoothing pairs ports 0 and 1, and 2 and 3. In these
coordinates a positive crossing has the underpass at ports 0 and 2.
For a negative crossing rotate once more when making the PD pairing.
In the source PD codes the underpass is already at positions 0 and 2.
The driver checks the writhe and all Jones coefficients from these codes.

**Jones polynomial.** Use the normalization $V_U(t)=1$ and put
$t=A^{-4}$. At a crossing, let resolution zero be the orientation-preserving
one. For a resolution vector $s$ let $c(s)$ count its circles. For the mask
$m$ of positive crossings the Kauffman bracket with writhe correction, at
$A^2=2$ in the field of order $p=2^{31}-1$, gives

$$
V_m(1/4)=(-1)^n 2^{\,n-3|m|}
\left[\begin{pmatrix}1&2\\2&1\end{pmatrix}^{\otimes n}
\left((-5/2)^{c(s)-1}\right)_s\right]_m.
$$

Indeed the local weights after correction are $(-2,-4)$ at a negative
crossing and $(-1/2,-1/4)$ at a positive one. A differing residue rules
out equality of knot types. Equal residues by themselves do not establish it.
Both $V_K(1/4)$ and $V_K(4)$ are accepted at the source. The program tests
for value one at the other end, allowing zero, one or two toggled bits
subject to Section 3. In the half-cube versions this test may use the mirror
of the endpoint. The determinant test below is invariant under that choice.

The transform runs one coordinate at a time. For a compressed chain, resolve
all its crossings while keeping the four terminals open. The two planar
pairings give a two-entry vector, with a factor $-5/2$ per closed internal
circle. The local transform checks equality of these vectors for every
signing with the same positive count. The outer transform joins the terminals
and counts the remaining circles. The cache for small residual matchings
checks the entire key on reuse. Multiplication by a power of two is a
cyclic shift of the low 31 bits. Products and sums of two products of
residues fit in unsigned 64-bit arithmetic.

**Colourings.** For each remaining source, count homomorphisms of its
Wirtinger group to $S_5$ with the meridians in each of the five cycle
types $(4),(3),(2,2),(5),(3,2)$. Omit fixed points in this notation.
A single meridian is fixed to a specified element of the class. By
conjugation the total count is the fixed count times the class size,
independently of the chosen arc. Mirroring or reversing orientation
does not affect the test since a permutation and its inverse are conjugate.

At a crossing with over-arc colour $x$, the relation is $b=xax^{-1}$,
exchanging $a,b$ for the other sign. Propagate forced colours and branch
over the allowable remaining values. Stopping at one more than the exact
target count suffices. The last two layers use a second implementation
that compiles the order of these operations. Conjugation by the fixed
meridian still acts on the solutions. While it fixes every assigned value,
one can use orbit representatives for the next choice with their orbit
sizes. Once that symmetry is broken the code branches without that shortcut.

**Final test.** On each surviving source and every indicated endpoint
use the Fox matrix at $t=-1$. Each equation is $2x-a-b=0$ on the three
arcs above. Delete the last row and column and take the absolute value
of the determinant. This is the knot determinant, which must be
$|V_K(-1)|$ on the source and 1 on the unknot. For instance, part 0 of
size 19 has 23 explicit pairs after the colour tests, all with wrong
final determinant. A pair passing both tests would be left open and
would cause the replay to stop.

The replay uses fraction-free elimination with exact divisions. Each
original row has Euclidean norm at most $\sqrt6$ since the consecutive
under-arcs are distinct in the presentation. Coincidences with the
over-arc can only decrease this norm. Bareiss entries are signed minors
of order at most 18. Hadamard bounds them by $6^9$, and even the
difference of products before division has absolute value at most
$2\cdot 6^{18}<2^{63}$.

## 5. Checks and limits of the result

- The source inputs include three controls. With the uncompressed search
  the numbers of switch-set occurrences on the selected half of the sign
  cube were 18 for $10_8$ at size 11, and 153 and 225 for
  $13n_{1587}$ and $13n_{3370}$ respectively at size 15. The last two counts
  agree with [the census discussion](https://hexagonmath.org/pdf/2612.00402v2#page=3)
  and the [supporting audit](https://liuyao12.github.io/geometric-tree-search/research/knot-classifier/diagram-size-paper/census-15-audit.zip).
  These are sensitivity checks. An invariant match does not establish
  an isotopy.
- Production used the raw sign cube through 16, chain compression at 17,
  the half-cube at 18, and the extra shortest-witness tests at 19.
  The size-18 runs covered the half-open ranges $[0,1378)$ and $[1378,2048)$.
  The size-19 runs covered $[0,230)$, $[230,696)$ and $[696,8192)$.
  Only completed parts are counted, once each. Calibration runs are
  excluded. The same source snapshot was used across segments of a layer.
- The original endpoint calculation used integer Fox minors in Python.
  An additional check using Regina 7.4 reconstructed PD codes and
  computed Laurent Jones polynomials on the surviving pairs. In preparing
  this note the archived sector order and counts were reconciled, the
  original C++ output hashes for all 11,008 parts at sizes 16–19 were
  recovered from the saved records, and the included C++ Fox test was
  applied to all 205,650 explicit pairs. Its results agree with the
  recorded rejection totals. The new driver was also checked on the
  seven fresh samples below. This last check does not repeat the full
  search.
- The result depends on the topological reductions, the plantri
  enumeration, the implementations and their execution. There is no
  formal proof in Lean or independent human sign-off. The calculations
  and exposition were developed with AI assistance using Codex and
  OpenResearch. This note is intended for mathematical and computational
  review.

## 6. Reproduction

The appendix contains the input data, the C++ search sources and a
Python driver for fresh runs. It omits the large logs. The recorded
digests permit comparisons, but do not replace recomputing the search.
The only external source required is the unmodified plantri 5.8 C file.
Use Python 3.12 with assertions enabled, a C11 compiler and a C++20
compiler on a 64-bit POSIX system. The implementation uses integer
arithmetic and needs no GPU, database, external Python package or
network connection once the Markdown file and plantri source are available.

Save the **raw Markdown** as `astandrik-1.md` in an otherwise empty
working directory. Inspect the sources before running them. The
following command extracts the named code blocks into a new directory.

~~~sh
python3.12 -IB - <<'PY'
from pathlib import Path
import re
note = Path("astandrik-1.md").read_text(encoding="utf-8")
blocks = re.findall(r"^### File ([a-z0-9_]+\.(?:cpp|hpp|json|py))\n\n~~~[a-z]+\n(.*?)^~~~\n", note, re.M | re.S)
assert len(blocks)==len(dict(blocks))==19
out = Path("replay")
out.mkdir()
for name, data in blocks:
    (out/name).write_bytes(data.encode("utf-8"))
PY
cd replay
~~~

Obtain [plantri 5.8 from the authors](https://users.cecs.anu.edu.au/~bdm/plantri/plantri58.tar.gz).
For example, from inside the new directory, the following verifies the
archive hash and reads a single file.

~~~sh
curl -fsSL https://users.cecs.anu.edu.au/~bdm/plantri/plantri58.tar.gz -o plantri58.tar.gz
python3.12 -IB - <<'PY'
from pathlib import Path
import hashlib, tarfile
p = Path("plantri58.tar.gz")
assert hashlib.sha256(p.read_bytes()).hexdigest()=="e78a944116fec9f2c9f5e484206276cc2b0043bae803e9815f4b2683614629b8"
with tarfile.open(p) as t:
    data = t.extractfile("plantri58/plantri.c").read()
assert hashlib.sha256(data).hexdigest()=="3f70de5a3cacc78b2ed25b6a257588da94a518d8ae1dae74bcd0bf259cea07e8"
Path("plantri.c").write_bytes(data)
PY
python3.12 -IB replay.py build
python3.12 -IB replay.py smoke
~~~

The build first checks source digests and derives the target table from
a direct Laurent polynomial state sum. The smoke test exercises saved
determinant examples, then regenerates parts $(n,j)$ equal to
$(10,0),(11,0),(15,4),(16,5),(17,0),(18,0),(19,0)$ and compares their
digests. It compares the size-19 algorithm against uncompressed
enumeration on the size-11 input with the same shortest-witness filters,
and checks the half-cube and the optimized colour solver on a sample.
The 11-crossing comparison with extra reductions is separate from the
uncompressed 11-crossing count in the table.

A full replay is a substantial CPU calculation. To run it sequentially
and check the table, use the following from the same directory.

~~~sh
set -e
for n in 10 11 12 13 14 15 16 17 18 19
do
    python3.12 -IB replay.py run "$n" > "layer-$n.jsonl"
done
python3.12 -IB replay.py merge layer-*.jsonl
~~~

A layer may instead be partitioned, for example with
`python3.12 -IB replay.py run 19 230 696` for parts 230 through 695.
Store the output for each disjoint range separately and pass all the
files to the merge command. It expects exactly one record per part of
every layer. Use a fresh directory for a new build. The driver uses a
temporary directory per part. Check that space is available for that
part's map and shadow streams.

### Reading the audit data

The generator command is `plantri -qdc2m2a N j/m` with $N=n+2$ and
$j=0,\ldots,m-1$ for the part count $m$ in Table 1. Omit the residue
argument for $m=1$. The search reads each cyclic neighbour list in
plantri's ASCII convention. Positions and mask bits are zero-based.
Target numbers are one-based in the input order, with a negative sign
indicating the inverse Jones specialization. A residue hit does not
assign a knot name. The last three names serve only as controls.

Each layer in `expected.json` stores, in order, the number of parts,
maps, shadows, retained shadows, weighted masks, source Jones hits,
hits with a possible endpoint, weighted source survivors, explicit
source and endpoint determinant rejections, weighted pairs, the
three control counts and a SHA-256 digest. The per-part digest covers
the input and one-component shadow stream hashes, integer totals, the complete
filter counters, control counts, sorted surviving target rows with
their switch sets and the determinant rejections in that order.
The layer digest hashes the ordered concatenation of the lowercase
per-part digests, each followed by LF. The manifest includes selected
per-part values, including the seams of the interrupted runs.
SHA-256 uses the bytes of the streams, including their line endings.
The driver specifies the precise serialization. The merge
checks summaries of locally regenerated parts. A list of summaries
on its own is insufficient evidence of exhaustiveness.

## Appendix. Inputs and replay sources

The earlier cube header differs in the array bound. The build selects
it for sizes 10–16. All later layers share the other header. The
driver and final Fox test are small adapters for this single-file
distribution. The original enumeration programs and their local
headers are reproduced directly.

<details>
<summary>Python driver and reference data</summary>

### File replay.py

~~~python
"""Reproduce the two-switch screen in a fresh directory, with assertions enabled."""
from collections import Counter
import hashlib, json, os, re, subprocess, sys, tempfile
from pathlib import Path
from math import comb

if not __debug__:
    raise RuntimeError("Enable assertions")
os.chdir(Path(__file__).resolve().parent)
P = 2**31 - 1
manifest = json.loads(Path("expected.json").read_text())
targets = json.loads(Path("targets.json").read_text())
sizes = {**dict.fromkeys(range(10,15),1), 15:64, 16:256, 17:512, 18:2048, 19:8192}
programs = {**dict.fromkeys(range(10,17),"census"), 17:"packed",18:"half",19:"least"}

def sha(b):
    return hashlib.sha256(b).hexdigest()

def filehash(f):
    h = hashlib.sha256()
    with Path(f).open("rb") as stream:
        for chunk in iter(lambda: stream.read(1024*1024), b""):
            h.update(chunk)
    return h.hexdigest()

def polynomials():
    # Direct bracket state sum in Z[t,t^-1], without the tensor transform.
    assert [r["name"] for r in targets] == [
        "10_"+str(i) for i in [6,11,47,51,54,61,76,77,79,100,8]
    ]+["13n_1587","13n_3370"]
    lines = []
    for k,r in enumerate(targets,1):
        pd = r["pd"]
        n = len(pd)
        d = sum(pd,[])
        assert len(d)==4*n and all(v==2 for v in Counter(d).values())
        mate = [next(j for j,x in enumerate(d) if i!=j and x==v) for i,v in enumerate(d)]
        a, incoming = 0,set()
        for i in range(2*n):
            assert a not in incoming and a^2 not in incoming
            incoming.add(a)
            a = mate[a^2]
        assert a==0
        w = sum(1 if (i in incoming)!=(i+1 in incoming) else -1 for i in range(0,4*n,4))
        J = Counter()
        for state in range(1<<n):
            seen,loops = set(),0
            for i in range(4*n):
                if i in seen: continue
                a = i
                loops += 1
                while a not in seen:
                    b = a ^ (3 if state>>(a//4)&1 else 1)
                    seen.update((a,b))
                    a = mate[b]
                assert a==i
            h = n - 2*state.bit_count() - 3*w + 2*(loops-1)
            assert h%4==0
            for j in range(loops):
                J[j-h//4] += (-1)**((w+loops-1)%2)*comb(loops-1,j)
        J = {a:v for a,v in J.items() if v}
        assert w==r["writhe"] and J=={r["jones_start"]+j:c for j,c in enumerate(r["coefficients"]) if c}
        if k<=10: assert n==max(J)-min(J)==10
        vals = [sum(v*pow(4,a*s,P) for a,v in J.items())%P for s in (-1,1)]
        lines.append(" ".join(map(str,[k,r["name"],*vals,n,*mate]))+"\n")
    data = "".join(lines).encode("ascii")
    assert sha(data)==manifest["input"]
    return data

def build():
    assert filehash("plantri.c")==manifest["plantri"]
    for name,h in manifest["sources"].items():
        assert filehash(name)==h, name
    b = Path("bin")
    b.mkdir(exist_ok=True)
    (b/"targets").write_bytes(polynomials())
    subprocess.run(["cc","-O3","-std=c11","plantri.c","-o","bin/plantri"],check=True)
    # The earlier snapshot used a smaller array limit. Keep its header byte-exact.
    old = b/"plain"
    old.mkdir(exist_ok=True)
    for name in ("cube.hpp","colour.hpp","census.cpp"):
        source = "cube16.hpp" if name=="cube.hpp" else name
        (old/name).write_bytes(Path(source).read_bytes())
    for name in ("census","packed","half","least","fox","raw19","cross","colour_compare"):
        cpp = (old if name=="census" else Path("."))/(name+".cpp")
        subprocess.run(["c++","-O3","-std=c++20",str(cpp),"-o",str(b/name)],check=True)

def targetdet(i):
    return abs(sum((-1)**j*v for j,v in enumerate(targets[i-1]["coefficients"])))

def fox(requests):
    if not requests: return []
    payload = "".join(f"{n} {code} {m}\n" for n,code,m in requests)
    out = list(map(int,subprocess.check_output(["bin/fox"],input=payload,text=True).split()))
    assert len(out)==len(requests)
    return out

def readrow(line,n,packed):
    kind,k,x,code,m,num,*flips = line.split()
    w = int(flips.pop(0)) if packed else 1
    k,x,m,num = map(int,(k,x,m,num))
    bits = sorted(map(int,flips))
    assert kind=="candidate" and 1<=abs(k)<=13 and x>0 and w>=1
    assert len(code.split(","))==n and 0<=m<1<<(n-1)
    assert len(bits)==len(set(bits))==num and num>0
    assert all(0<=v<1<<n and v.bit_count()<=2 for v in bits)
    return (k,x,code,m,w,bits)

def test_rows(n, rows):
    req = []
    for k,x,code,m,w,bits in rows:
        req.append((n,code,m))
        req.extend((n,code,m^v) for v in bits)
    out = iter(fox(req))
    tests = []
    for k,x,code,m,w,bits in rows:
        before = next(out)
        for flip in bits:
            after = next(out)
            if before!=targetdet(abs(k)):
                tests.append((abs(k),"source-det",before,w))
            elif after!=1:
                tests.append((abs(k),"det",after,w))
            else:
                raise ValueError(("unresolved pair",n,k,x,code,m,flip))
    return tests

def record(n,j,raw,shadows,ans):
    rows = ans.decode("ascii").splitlines()
    assert rows[-1].startswith("totals ")
    totals = list(map(int,rows[-1].split()[1:]))
    assert len(totals)==3+int(n>=17)+int(n==19)
    m,s,h = totals[:3]
    kept = totals[4] if n==19 else s
    assert m>=s>=kept>=0 and h==kept*(1<<(n-1))
    if n>=17: assert 0<totals[3]<=kept*(1<<n)
    K = [readrow(x,n,n>=17) for x in rows[:-14]]
    assert all(x<=s for k,x,code,mask,w,bits in K)
    final = sorted(r for r in K if abs(r[0])<=10)
    freq = Counter()
    ctrl = [0]*3
    for k,x,code,mask,w,bits in K:
        freq[abs(k)] += w
        if abs(k)>10: ctrl[abs(k)-11] += w*len(bits)
    stages = []
    for i,line in enumerate(rows[-14:-1],1):
        name,label,*a = line.split()
        assert name=="target" and int(label)==i
        a = list(map(int,a))
        assert len(a)==8 and min(a)>=0 and a[0]>=a[1]==sum(a[2:]) and a[7]==freq[i]
        stages.append(a)
    counts = [sum(a[i] for a in stages[:10]) for i in (0,1,7)]
    verdicts = test_rows(n,final)
    split = Counter((k,t) for k,t,v,w in verdicts)
    rejects = [sum(t==v for k,t,a,w in verdicts) for v in ("source-det","det")]
    values = [1,m,s,kept,h,*counts,*rejects,sum(w for k,t,v,w in verdicts),*ctrl]
    # Stable under changes of iteration order in equal-length twist chains.
    payload = [n,j,raw,shadows,totals,stages,ctrl,final,verdicts]
    digest = sha(json.dumps(payload,separators=(",",":")).encode("ascii"))
    result = [n,j,values,digest,[[split[k,t] for t in ("source-det","det")] for k in range(1,11)]]
    if "spots" in manifest:
        expect = manifest["spots"].get(f"{n}/{j}")
        if expect: assert digest==expect,(n,j,digest,expect)
    return result

def part(n,j):
    assert n in sizes and 0<=j<sizes[n]
    cmd = ["bin/plantri","-qdc2m2a",str(n+2)]
    if sizes[n]>1: cmd.append(f"{j}/{sizes[n]}")
    with tempfile.TemporaryDirectory() as td:
        tmp = Path(td)
        raw,sh = tmp/"maps",tmp/"shadows"
        with raw.open("wb") as f:
            report = subprocess.run(cmd,stdout=f,stderr=subprocess.PIPE,check=True)
        def run(exe,dst):
            with raw.open("rb") as f:
                return subprocess.check_output(["bin/"+exe,str(n),"bin/targets",str(dst)],stdin=f)
        ans = run(programs[n],sh)
        m = int(re.search(rb"(\d+) quartic graphs",report.stderr)[1])
        assert m==int(ans.splitlines()[-1].split()[1])
        return record(n,j,filehash(raw),filehash(sh),ans)

def combine(records):
    entries = {}
    for n,j,values,digest,split in records:
        assert n in sizes and 0<=j<sizes[n] and (n,j) not in entries
        assert len(values)==14 and values[0]==1 and re.fullmatch("[a-f0-9]{64}",digest)
        assert len(split)==10 and all(len(r)==2 for r in split)
        assert [sum(t) for t in zip(*split)]==values[8:10]
        entries[n,j]=values,digest,split
    for n in sorted(set(n for n,j in entries)):
        A = [entries[n,j] for j in range(sizes[n])]
        vals = list(map(sum,zip(*(a[0] for a in A))))
        root = sha("".join(a[1]+"\n" for a in A).encode("ascii"))
        assert vals+[root]==manifest["layers"][str(n)],(n,vals,root)
        if n==19:
            assert [[sum(a[2][k][i] for a in A) for i in (0,1)] for k in range(10)]==manifest["by_target_19"]
        print("verified",n,vals,root)
    assert len(entries)==sum(sizes.values()),"missing layers"

def smoke():
    for n,j,line,b,t,v in manifest["examples"]:
        row = readrow(line,n,n>=17)
        tests = test_rows(n,[row])
        assert tests[row[-1].index(b)][1:3]==(t,v)
    for n,j in [(10,0),(11,0),(15,4),(16,5),(17,0),(18,0),(19,0)]:
        check=part(n,j)
        print("spot",n,j,check[2],check[3],flush=True)
    # A separate, uncompressed comparison on all signs of the 11-crossing layer.
    raw = subprocess.check_output(["bin/plantri","-qdc2m2a","13"],stderr=subprocess.PIPE)
    assert raw.count(b"\n")==3378
    with tempfile.TemporaryDirectory() as td:
        def run(exe):
            return subprocess.check_output(["bin/"+exe,"11","bin/targets",td+"/"+exe],input=raw)
        left,right = run("least"),run("raw19")
        assert left.splitlines()[-14:-1]==right.splitlines()[-14:-1]
        assert filehash(td+"/least")==filehash(td+"/raw19")
        sample=b"".join(raw.splitlines(keepends=True)[::41])
        for exe in (["bin/cross"],["bin/colour_compare","bin/targets"]):
            print(subprocess.check_output(exe,input=sample).decode().strip())
    print("smoke checks passed")

if __name__=="__main__":
    cmd,*args=sys.argv[1:]
    if cmd=="build":
        build()
    elif cmd=="smoke":
        smoke()
    elif cmd=="merge":
        def load():
            for f in args:
                with open(f) as stream:
                    for line in stream: yield json.loads(line)
        combine(load())
    elif cmd=="run":
        assert filehash("bin/targets")==manifest["input"]
        n=int(args[0])
        assert len(args) in (1,3)
        a,b = (0,sizes[n]) if len(args)==1 else map(int,args[1:])
        assert 0<=a<b<=sizes[n]
        for j in range(a,b): print(json.dumps(part(n,j),separators=(",",":")),flush=True)
    else:
        raise SystemExit("use build, smoke, run N [FIRST STOP], or merge FILE ...")
~~~

### File targets.json

~~~json
[
 {
  "name": "10_6",
  "pd": [
   [
    2,
    11,
    3,
    12
   ],
   [
    4,
    16,
    5,
    15
   ],
   [
    6,
    18,
    7,
    17
   ],
   [
    8,
    20,
    9,
    19
   ],
   [
    10,
    14,
    11,
    13
   ],
   [
    12,
    1,
    13,
    2
   ],
   [
    14,
    10,
    15,
    9
   ],
   [
    16,
    6,
    17,
    5
   ],
   [
    18,
    8,
    19,
    7
   ],
   [
    20,
    4,
    1,
    3
   ]
  ],
  "writhe": 6,
  "jones_start": 0,
  "coefficients": [
   1,
   -1,
   3,
   -4,
   5,
   -6,
   6,
   -5,
   3,
   -2,
   1
  ]
 },
 {
  "name": "10_11",
  "pd": [
   [
    2,
    15,
    3,
    16
   ],
   [
    4,
    13,
    5,
    14
   ],
   [
    6,
    2,
    7,
    1
   ],
   [
    8,
    18,
    9,
    17
   ],
   [
    10,
    20,
    11,
    19
   ],
   [
    12,
    5,
    13,
    6
   ],
   [
    14,
    3,
    15,
    4
   ],
   [
    16,
    12,
    17,
    11
   ],
   [
    18,
    10,
    19,
    9
   ],
   [
    20,
    8,
    1,
    7
   ]
  ],
  "writhe": 2,
  "jones_start": -3,
  "coefficients": [
   1,
   -1,
   3,
   -5,
   6,
   -7,
   7,
   -6,
   4,
   -2,
   1
  ]
 },
 {
  "name": "10_47",
  "pd": [
   [
    2,
    9,
    3,
    10
   ],
   [
    4,
    11,
    5,
    12
   ],
   [
    6,
    17,
    7,
    18
   ],
   [
    8,
    1,
    9,
    2
   ],
   [
    10,
    3,
    11,
    4
   ],
   [
    12,
    5,
    13,
    6
   ],
   [
    14,
    20,
    15,
    19
   ],
   [
    16,
    14,
    17,
    13
   ],
   [
    18,
    7,
    19,
    8
   ],
   [
    20,
    16,
    1,
    15
   ]
  ],
  "writhe": -4,
  "jones_start": -9,
  "coefficients": [
   -1,
   2,
   -4,
   5,
   -6,
   7,
   -5,
   5,
   -3,
   2,
   -1
  ]
 },
 {
  "name": "10_51",
  "pd": [
   [
    2,
    18,
    3,
    17
   ],
   [
    4,
    11,
    5,
    12
   ],
   [
    6,
    13,
    7,
    14
   ],
   [
    8,
    15,
    9,
    16
   ],
   [
    10,
    19,
    11,
    20
   ],
   [
    12,
    7,
    13,
    8
   ],
   [
    14,
    5,
    15,
    6
   ],
   [
    16,
    2,
    17,
    1
   ],
   [
    18,
    9,
    19,
    10
   ],
   [
    20,
    4,
    1,
    3
   ]
  ],
  "writhe": -4,
  "jones_start": -8,
  "coefficients": [
   -1,
   2,
   -5,
   8,
   -10,
   12,
   -10,
   9,
   -6,
   3,
   -1
  ]
 },
 {
  "name": "10_54",
  "pd": [
   [
    2,
    16,
    3,
    15
   ],
   [
    4,
    9,
    5,
    10
   ],
   [
    6,
    11,
    7,
    12
   ],
   [
    8,
    19,
    9,
    20
   ],
   [
    10,
    5,
    11,
    6
   ],
   [
    12,
    18,
    13,
    17
   ],
   [
    14,
    2,
    15,
    1
   ],
   [
    16,
    14,
    17,
    13
   ],
   [
    18,
    7,
    19,
    8
   ],
   [
    20,
    4,
    1,
    3
   ]
  ],
  "writhe": 0,
  "jones_start": -6,
  "coefficients": [
   -1,
   2,
   -4,
   6,
   -7,
   8,
   -6,
   6,
   -4,
   2,
   -1
  ]
 },
 {
  "name": "10_61",
  "pd": [
   [
    1,
    9,
    2,
    8
   ],
   [
    3,
    16,
    4,
    17
   ],
   [
    5,
    14,
    6,
    15
   ],
   [
    7,
    1,
    8,
    20
   ],
   [
    9,
    3,
    10,
    2
   ],
   [
    11,
    19,
    12,
    18
   ],
   [
    13,
    6,
    14,
    7
   ],
   [
    15,
    4,
    16,
    5
   ],
   [
    17,
    11,
    18,
    10
   ],
   [
    19,
    13,
    20,
    12
   ]
  ],
  "writhe": 2,
  "jones_start": -2,
  "coefficients": [
   1,
   -1,
   3,
   -4,
   4,
   -5,
   5,
   -4,
   3,
   -2,
   1
  ]
 },
 {
  "name": "10_76",
  "pd": [
   [
    2,
    11,
    3,
    12
   ],
   [
    4,
    18,
    5,
    17
   ],
   [
    6,
    20,
    7,
    19
   ],
   [
    8,
    14,
    9,
    13
   ],
   [
    10,
    16,
    11,
    15
   ],
   [
    12,
    1,
    13,
    2
   ],
   [
    14,
    10,
    15,
    9
   ],
   [
    16,
    8,
    17,
    7
   ],
   [
    18,
    6,
    19,
    5
   ],
   [
    20,
    4,
    1,
    3
   ]
  ],
  "writhe": 6,
  "jones_start": 0,
  "coefficients": [
   1,
   -1,
   4,
   -6,
   8,
   -10,
   9,
   -8,
   6,
   -3,
   1
  ]
 },
 {
  "name": "10_77",
  "pd": [
   [
    1,
    7,
    2,
    6
   ],
   [
    3,
    14,
    4,
    15
   ],
   [
    5,
    9,
    6,
    8
   ],
   [
    7,
    3,
    8,
    2
   ],
   [
    9,
    18,
    10,
    19
   ],
   [
    11,
    20,
    12,
    1
   ],
   [
    13,
    16,
    14,
    17
   ],
   [
    15,
    4,
    16,
    5
   ],
   [
    17,
    12,
    18,
    13
   ],
   [
    19,
    10,
    20,
    11
   ]
  ],
  "writhe": -4,
  "jones_start": -8,
  "coefficients": [
   -1,
   3,
   -6,
   8,
   -10,
   11,
   -9,
   8,
   -4,
   2,
   -1
  ]
 },
 {
  "name": "10_79",
  "pd": [
   [
    6,
    2,
    7,
    1
   ],
   [
    8,
    4,
    9,
    3
   ],
   [
    12,
    6,
    13,
    5
   ],
   [
    18,
    13,
    19,
    14
   ],
   [
    16,
    9,
    17,
    10
   ],
   [
    10,
    17,
    11,
    18
   ],
   [
    20,
    15,
    1,
    16
   ],
   [
    14,
    19,
    15,
    20
   ],
   [
    2,
    8,
    3,
    7
   ],
   [
    4,
    12,
    5,
    11
   ]
  ],
  "writhe": 0,
  "jones_start": -5,
  "coefficients": [
   -1,
   2,
   -5,
   8,
   -9,
   11,
   -9,
   8,
   -5,
   2,
   -1
  ]
 },
 {
  "name": "10_100",
  "pd": [
   [
    2,
    9,
    3,
    10
   ],
   [
    4,
    17,
    5,
    18
   ],
   [
    6,
    12,
    7,
    11
   ],
   [
    8,
    1,
    9,
    2
   ],
   [
    10,
    16,
    11,
    15
   ],
   [
    12,
    19,
    13,
    20
   ],
   [
    14,
    8,
    15,
    7
   ],
   [
    16,
    3,
    17,
    4
   ],
   [
    18,
    5,
    19,
    6
   ],
   [
    20,
    13,
    1,
    14
   ]
  ],
  "writhe": -4,
  "jones_start": -9,
  "coefficients": [
   -1,
   3,
   -6,
   8,
   -10,
   11,
   -9,
   8,
   -5,
   3,
   -1
  ]
 },
 {
  "name": "10_8",
  "pd": [
   [
    1,
    12,
    2,
    13
   ],
   [
    3,
    10,
    4,
    11
   ],
   [
    5,
    15,
    6,
    14
   ],
   [
    7,
    17,
    8,
    16
   ],
   [
    9,
    19,
    10,
    18
   ],
   [
    11,
    2,
    12,
    3
   ],
   [
    13,
    20,
    14,
    1
   ],
   [
    15,
    7,
    16,
    6
   ],
   [
    17,
    9,
    18,
    8
   ],
   [
    19,
    5,
    20,
    4
   ]
  ],
  "writhe": 2,
  "jones_start": -2,
  "coefficients": [
   1,
   -1,
   2,
   -3,
   4,
   -4,
   4,
   -4,
   3,
   -2,
   1
  ]
 },
 {
  "name": "13n_1587",
  "pd": [
   [
    3,
    1,
    4,
    26
   ],
   [
    1,
    9,
    2,
    8
   ],
   [
    9,
    3,
    10,
    2
   ],
   [
    11,
    5,
    12,
    4
   ],
   [
    5,
    18,
    6,
    19
   ],
   [
    17,
    6,
    18,
    7
   ],
   [
    7,
    11,
    8,
    10
   ],
   [
    21,
    13,
    22,
    12
   ],
   [
    13,
    21,
    14,
    20
   ],
   [
    19,
    15,
    20,
    14
   ],
   [
    24,
    16,
    25,
    15
   ],
   [
    16,
    24,
    17,
    23
   ],
   [
    22,
    25,
    23,
    26
   ]
  ],
  "writhe": 7,
  "jones_start": 1,
  "coefficients": [
   2,
   -3,
   7,
   -10,
   11,
   -12,
   11,
   -9,
   6,
   -3,
   1
  ]
 },
 {
  "name": "13n_3370",
  "pd": [
   [
    3,
    1,
    4,
    26
   ],
   [
    1,
    12,
    2,
    13
   ],
   [
    11,
    2,
    12,
    3
   ],
   [
    4,
    22,
    5,
    21
   ],
   [
    24,
    6,
    25,
    5
   ],
   [
    6,
    19,
    7,
    20
   ],
   [
    18,
    7,
    19,
    8
   ],
   [
    8,
    17,
    9,
    18
   ],
   [
    16,
    9,
    17,
    10
   ],
   [
    10,
    15,
    11,
    16
   ],
   [
    22,
    13,
    23,
    14
   ],
   [
    14,
    23,
    15,
    24
   ],
   [
    20,
    26,
    21,
    25
   ]
  ],
  "writhe": -5,
  "jones_start": -9,
  "coefficients": [
   -1,
   2,
   -3,
   4,
   -5,
   5,
   -4,
   4,
   -2,
   2,
   -1
  ]
 }
]
~~~

### File expected.json

~~~json
{
 "input": "1f6ba03fe20eb24ef6a958e376595e83f9f246bba2ba53f32608e829e7bf8135",
 "plantri": "3f70de5a3cacc78b2ed25b6a257588da94a518d8ae1dae74bcd0bf259cea07e8",
 "sources": {
  "census.cpp": "10ff7cca7ee6d47088f0c03c24410bda10ae05aa86aa49ade0747f5824759c1c",
  "choose.hpp": "a0ebbbd5ef84560ea6d4e348a22243c3560f5c75c1ae53fa753586b53c51285a",
  "colour.hpp": "e15185f984efd10df1de6e94635b2c11cd38652a2cdf8b74de8af1a330b6b0d8",
  "colour_compare.cpp": "759ea6edae9b2cf105ea57dbd9fe68e85182e5a48d571311b578a21fda198d47",
  "compress.hpp": "f3ab7890d57ff1319d61189fbb6347c26ca12d0aefda25b994c21b861d897b83",
  "cross.cpp": "34c5afc98cd533baa567781ecf03aa3d2a9e571e8ec1b7fdb025652a0d038e74",
  "cube.hpp": "2435168c93a727a7e6934a4edd7f22293e6d9d568b8ae7969d2c9a4282aa361a",
  "cube16.hpp": "6d278a28df4c3cf8a93eadef769a0c3ca95782cb52a46db5904954fd6e60ed86",
  "fast.hpp": "5017f47509bdcacc1cd8443a0a1ab0db8cfef53f3f3676293a930cfb7626ab89",
  "fox.cpp": "2eb7d70e878ff9dab67798859466ef3b89a7a05ab34fea86f27c95e9d128839e",
  "half.cpp": "bf9f42129eed6674f2e955c489fe3832d869792ad6e2ca010d58ec4b735f0532",
  "half.hpp": "5c97b528e6e962d1553250dcaceb969fec1de36e6d6393a5bf819062166bb01b",
  "least.cpp": "91adf307284f3bc9ee6eb4386f99a9bbb18ddfc7281eee7dd16279a97ffbdf3c",
  "packed.cpp": "27f759f510386e3e913ed916a128020e75b11f3315c3c8f161d0a5625edae66b",
  "raw19.cpp": "efd90e713df35d879ded413ac97c7c9f0d3e874f95f38d99fd56fa30d60a1f27",
  "targets.json": "f5cc02ff6fb679e86073d63cf5a01497b882102dbad6e6641e199b9260c2eb26",
  "witness.hpp": "39c33807f128b22d66d412bd32a929d4e7e6bc012c66f4f02cea0bc1bb616e15"
 },
 "examples": [
  [
   16,
   5,
   "candidate -8 12640 bccd,aefc,abga,ahij,bjkl,bllg,cfmn,dnno,dokj,dike,ejip,epff,gppo,gohh,hnmi,kmml 16360 1 32776",
   32776,
   "det",
   359
  ],
  [
   17,
   27,
   "candidate 1 61346 bcdd,aefg,ahid,acea,bdjf,bejk,bklm,cmni,chnj,eiof,fppg,gpqm,glqh,hqoi,jnqp,kolk,lonm 65268 1 1 4098",
   4098,
   "det",
   241
  ],
  [
   17,
   80,
   "candidate 4 19582 bccd,aefg,agha,aijk,bllf,bemm,bnoc,coii,dhhj,dipk,djql,ekqe,fqnf,gmpo,gnph,jonq,kpml 455 1 1 33280",
   33280,
   "source-det",
   293
  ],
  [
   18,
   5,
   "candidate 1 47721 bcde,aeff,aghi,aijk,allb,bmgb,cfnh,cgno,copd,dpqk,djrl,ekme,flrr,groh,hnqi,iqqj,jppo,knmm 31483 1 1 4100",
   4100,
   "det",
   241
  ],
  [
   18,
   19,
   "candidate 4 61882 bccd,adef,agha,aieb,bdjk,bklg,cflm,cmni,dhoj,eipk,ejlf,fkqg,gqnh,hmrr,irrp,joqq,lppm,noon 102730 1 1 1536",
   1536,
   "source-det",
   293
  ],
  [
   19,
   0,
   "candidate -4 49136 bccd,aefg,ahha,aije,bdkf,belg,bfmm,cnoc,dopj,dipk,ejll,fkkq,gnng,hmms,hspi,iorj,lrrs,psqq,nqro 253794 1 3 24576",
   24576,
   "det",
   359
  ],
  [
   19,
   2,
   "candidate -5 42059 bcde,afgh,ahid,acjk,allf,bemg,bfms,booc,cojj,diip,dqrn,enne,frrg,krll,hsih,jsqq,kpps,kmmn,gqpo 146492 3 1 288 544 262176",
   288,
   "source-det",
   1033
  ]
 ],
 "layers": {
  "10": [
   1,
   803,
   364,
   364,
   186368,
   23,
   0,
   0,
   0,
   0,
   0,
   0,
   0,
   0,
   "3e4d5e66a8a0dc831de344d629021c8042c2132d2450fd25fbfd4c1560311a26"
  ],
  "11": [
   1,
   3378,
   1610,
   1610,
   1648640,
   454,
   0,
   0,
   0,
   0,
   0,
   18,
   0,
   0,
   "afebff7807f32848887836a7390bfd0e72eb235d85fa8a63beb7f1f9ea13645b"
  ],
  "12": [
   1,
   15882,
   7202,
   7202,
   14749696,
   7541,
   145,
   0,
   0,
   0,
   0,
   0,
   0,
   0,
   "46b60ffec07a51d11b89b9c6bcb7e371ad4aca379cb9f657a8a34926a2b3c061"
  ],
  "13": [
   1,
   77185,
   34659,
   34659,
   141963264,
   110181,
   2604,
   0,
   0,
   0,
   0,
   0,
   0,
   0,
   "c61fef9e6ebe4d77538b18ac8f509bb3408a50b7d9dda19becb3017550be6f1c"
  ],
  "14": [
   1,
   393075,
   170692,
   170692,
   1398308864,
   1511381,
   46607,
   0,
   0,
   0,
   0,
   0,
   0,
   0,
   "513193a42e9b21f2f9f7425b29f7fce45536de2c827bbd52d2964d3282199ec3"
  ],
  "15": [
   64,
   2049974,
   864590,
   864590,
   14165442560,
   19627326,
   704121,
   0,
   0,
   0,
   0,
   0,
   153,
   225,
   "dd9ee540f7c51eb7e560acc983ffec1286991237d2dfcba496acbf79fdc58145"
  ],
  "16": [
   256,
   10938182,
   4463287,
   4463287,
   146252988416,
   248566167,
   10023597,
   37,
   0,
   37,
   37,
   0,
   0,
   0,
   "975d246a0af4df51f855dcda738f0dc29509834aed577f8e258e4887895c7892"
  ],
  "17": [
   512,
   59312272,
   23415443,
   23415443,
   1534554472448,
   3063931119,
   135405027,
   910,
   18,
   649,
   912,
   0,
   0,
   0,
   "5f036f0af56bbd881afcfc37f57fc0aee76baa447d49e5ffb38b2b4c29bda9b5"
  ],
  "18": [
   2048,
   326258544,
   124526110,
   124526110,
   16321886289920,
   37186139012,
   1772919058,
   20312,
   3482,
   11460,
   23376,
   0,
   0,
   0,
   "4a95a073162e07052bb69e8df3e9c3a346686d789daaeda0e8dc18aa2c6ae411"
  ],
  "19": [
   8192,
   1815910231,
   670224294,
   378575790,
   99241371893760,
   248990456251,
   1523448335,
   216808,
   71259,
   118745,
   278859,
   0,
   0,
   0,
   "5f27f079fcfe9ccb201220d484ba63c1900a53f138032b1dc403ba4821555f99"
  ]
 },
 "by_target_19": [
  [
   6,
   18444
  ],
  [
   0,
   7768
  ],
  [
   308,
   880
  ],
  [
   4467,
   23243
  ],
  [
   3969,
   5491
  ],
  [
   62509,
   298
  ],
  [
   0,
   2873
  ],
  [
   0,
   47819
  ],
  [
   0,
   9062
  ],
  [
   0,
   2867
  ]
 ],
 "spots": {
  "10/0": "e433f51a509542bb1cbf2f9f12f5253687e4c18d767673353317836768dd427f",
  "11/0": "3382d8c5db24e030632bd8b240694de4b768adf2372feca644975a7022f310ba",
  "12/0": "bd1cc6c988fe98c13fae6a7211741203585a36cac532bc164807db17d8372e9a",
  "13/0": "89508baaecfd581e9c4a2d8e97ce5c749c15ad66873dffccec8f3268bfcb4912",
  "14/0": "b1c9fa38bc8b5fb67b44ed6d93d19fac03e40bb7b05addcc5f804c11071e41b2",
  "15/0": "edf90d90a7a94ef8768518e179ccc75667b722d4a15b2665a4a0910c2d6bb818",
  "15/4": "9740d9f6da3c89a53ef945e2a5b8f18be129dd6bfab9ae3cd2f7d47d5bdfc0b1",
  "15/5": "9bcc8f6cfd7b873462984aeebaa75979166449a6d0a40d574ac758a75674894f",
  "15/63": "775f90f36631674a9e71b90258e076aa7f1da6dbc13a2d14aa88dba96838463e",
  "16/0": "94cd0a91336d1e783506ba909ef8b1eac62ba2e4f187714d79823b32580f2fa7",
  "16/4": "c122328bccc548cc6268f8260f4d8eea3fa1a3b92ae083df1f605e70aea9cd29",
  "16/5": "9b39026d1a80ac03f2c2719c78d0f3c618fd9074a759cb4fb333b418149dfbc2",
  "16/255": "57a44e85f598b687192c8d5f71de12b54b153b89d7037bac50bef5ad44569ed5",
  "17/0": "a586e19891ac903bd57e6a91514a38ec5f259b2ac4746c0ddb56d3af5191a706",
  "17/4": "7013cbb924422285972b013502f0e83cadd15ee04cf7db759dd5dccc13687256",
  "17/5": "36240105984aab48f6541ec75a6717e4e1842a5264c70765387e6810c95a1c55",
  "17/511": "750895ee4ded9a7c3534852b7a3667e1c0e42ce64eac344cdc593ae6f426ffcc",
  "18/0": "b683b11c33a37b2c80b89ba2a3b328de982df6f11b0c6a5625c3238cc4c56504",
  "18/4": "cce0ef85c446355d2b814343933b58dd4596634218a86ab80101e2a3098f0041",
  "18/5": "0da7cac4bead3c9d216a04f92a9c1ca3b857c1379ce9307d69b531ba660298f1",
  "18/1377": "9fc64ded3c841c5418c599cc6c40e55e79ad8666cc92c9e70ed4dd39596bfe9a",
  "18/1378": "0acbf6c664e89214ab8dddea66acb8efcd49567c01fdb0a2fb4b0983c49646b1",
  "18/2047": "abf12c22313b1744440fd8548102b44fcc30944ff1259b1c27e6cd152998b747",
  "19/0": "96f5fc6613c212fe92d529dd082cca3dbb1fef72f8bd5d71c8d995126691fa03",
  "19/4": "54f9fece9de41d7b8a13bb6e625853841f656726742023fb513fae62528fb5de",
  "19/5": "8bb2958d15df8424decb0c762c7624e48daeef81ff5f25e4356e1f4984669401",
  "19/229": "4717271978012f951cf40ba0806864fc0341aa682fb18910f4cdf03ade629188",
  "19/230": "78ce05ba39c9ecacc7255a50d7c364a2552c456b6d3429b1fdf715f913fc09f0",
  "19/695": "7d3cef31acb8659b8666d4534efc9924575cda9feb79f89cd2128e1b890b635a",
  "19/696": "eb7e35c8d0792fff20b7697a412515dcc73549030f67a15d7417bba571b4e203",
  "19/8191": "ce1e2b96187446d8af62b39a9410afe587021e36209ef2c9a4379541d92b077c"
 }
}
~~~

</details>

<details>
<summary>Fox determinant check</summary>

### File fox.cpp

~~~cpp
// Input: crossing count, cyclic map code, sign mask. Output: absolute Fox minor.
#include "cube.hpp"
#include <cstdint>
using shadow::Plane;
using shadow::require;
using Z=std::int64_t;

Z determinant(const Plane& P, unsigned mask) {
    const int n=P.n;
    require(n>=3 && n<=19 && mask<(1u<<n),"bad sign mask");
    const auto t=P.pd(mask);
    Z A[19][19]{};
    int a=n-1,d=0;
    for(int k=0;k<2*n;k++) {
        int i=d/4;
        if(d&1) A[i][a]+=2;
        else {
            A[i][a]--;
            a=(a+1)%n;
            A[i][a]--;
        }
        d=t[d^2];
    }
    require(!d && a==n-1,"bad traversal");
    Z denom=1;
    // Discard the last row and column. Row swap signs do not affect |det|.
    for(int i=0;i<n-2;i++){
        int j=i;
        while(j<n-1 && !A[j][i]) ++j;
        if(j==n-1) return 0;
        if(j!=i) std::swap(A[i],A[j]);
        const Z pivot=A[i][i];
        for(j=i+1;j<n-1;j++) for(int k=i+1;k<n-1;k++){
            const Z num=pivot*A[j][k]-A[j][i]*A[i][k];
            require(num%denom==0,"non-exact Bareiss division");
            A[j][k]=num/denom;
        }
        denom=pivot;
    }
    const Z value=A[n-2][n-2];
    return value<0?-value:value;
}
int main(){
    std::ios::sync_with_stdio(false);
    std::cin.tie(nullptr);
    int n;
    std::string code;
    unsigned mask;
    while(std::cin>>n>>code>>mask){
        Plane P;
        require(P.read(code,n),"not a knot shadow");
        std::cout<<determinant(P,mask)<<'\n';
    }
    require(std::cin.eof() && std::cout.good(),"stream error");
}
~~~

</details>

<details>
<summary>State sum and sign assignments through 16</summary>

### File cube16.hpp

~~~cpp
#pragma once
#include <algorithm>
#include <array>
#include <cassert>
#include <bit>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

namespace shadow {
using U=uint32_t;
using U64=uint64_t;
using Byte=uint8_t;
constexpr int limit=17;
using Map=std::array<Byte,limit*4>;
inline void require(bool ok,const char*what){if(!ok)throw std::runtime_error(what);}
inline int plus(int i,int n){return (i&~3)|((i+n)&3);}
struct Plane{
    int n{};
    Map edges{};  // In these ports the orientation-preserving resolution is xor 1.
    bool read(const std::string& s,int size){
        n=size;
        require(n>=4&&n<=limit&&s.size()==size_t(5*n-1),"bad map size");
        Map around,dual{};
        for(int i=0;i<n;i++){
            if(i)require(s[5*i-1]==',',"separator");
            for(int j=0;j<4;j++){
                int h=s[5*i+j]-'a';
                require(h>=0&&h<n&&h!=i,"neighbour");
                around[4*i+j]=h;
            }
        }
        // Pair the i-th parallel half-edge with the i-th counted backwards at the other end.
        for(int h=0;h<4*n;h++){
            int w=around[h],u=h/4;
            if(u>w)continue;
            int k=0;
            while(k<4 && around[plus(h,-1-k)]==w)++k;
            require(k<3,"three parallel edges");
            int g=4*w;
            while(g<4*w+4 && (around[g]!=u||around[plus(g,1)]==u))++g;
            require(g<4*w+4,"no terminal port");
            g=plus(g,-k);
            require(around[g]==u,"reciprocal port");
            dual[h]=g;dual[g]=h;
        }
        for(int i=0;i<4*n;i++)require(dual[i]!=i&&dual[dual[i]]==i&&dual[i]/4==around[i],"not an involution");
        int x=0,h=0;
        Map incoming{};
        do{
            require(!incoming[x]&&!incoming[x^2],"non-simple traversal");
            incoming[x]=1;
            x=dual[x^2];++h;
        }while(x);
        if(h!=2*n)return false;
        auto rot=[&](int a){int v=a&~3;return plus(a,incoming[v]==incoming[v+1]);};
        for(int i=0;i<4*n;i++)edges[rot(i)]=rot(dual[i]);
        Map seen{};int faces=0;
        for(int i=0;i<4*n;i++)if(!seen[i]){
            int j=i;do{seen[j]=1;j=plus(edges[j],1);}while(j!=i);faces++;
        }
        require(faces==n+2,"failed Euler check");
        return true;
    }
    Map pd(unsigned mask)const{
        Map m{};auto rot=[&](int d){return plus(d,1-((mask>>(d/4))&1));};
        for(int i=0;i<4*n;i++)m[rot(i)]=rot(edges[i]);
        return m;
    }
};
constexpr U p=(1u<<31)-1;
inline U mul(U a,U b){return U(U64(a)*b%p);}
inline U add(U a,U b){U s=a+b;return s>=p?s-p:s;}
inline U twice(U a){return ((a<<1)&p)|(a>>30);}
inline U rotate(U a,int shift){
    if(!shift)return a;
    return ((a<<shift)&p)|(a>>(31-shift));
}
constexpr U delta=p-((1u<<30)+2u);
inline U power(U a,int n){U b=1;while(n>0){if(n&1)b=mul(a,b);n>>=1;a=mul(a,a);}return b;}
inline U normalized(U a,int n,int k){
    U v=rotate(a,(n-3*k+93)%31);
    return (n%2&&v)?p-v:v;
}
inline int join(Map &e,int a,int b){
    int x=e[a],y=e[b];
    if(x==b)return 1;
    e[x]=y;e[y]=x;
    return 0;
}
inline int smooth(Map &e,int d,int s){
    int a=join(e,d,d+(s?3:1));
    return a+join(e,d+2,d+(s?1:3));
}
inline void transform(U *a,int n,int k){
    for(int gap=1<<k;gap<(1<<n);gap*=2){
        for(int i=0;i<(1<<n);i+=2*gap){
            U *x=a+i,*y=x+gap;
            for(int j=0;j<gap;j++){
                U q=x[j],r=y[j];
                x[j]=add(q,twice(r));y[j]=add(twice(q),r);
            }
        }
    }
}
constexpr int bits=2;
constexpr int length=1<<bits;
struct Small{
    using Block=std::array<U,length>;
    std::array<std::array<Block,limit+1>,105> eval{};
    std::array<int,8192> where{};
    std::array<U64,105> keys{};
    int next=0;
    static U64 key(const Map &t){
        U64 r;std::memcpy(&r,t.data(),sizeof r);return r;
    }
    static unsigned hash(U64 x){return (x*0x9e3779b97f4a7c15ULL)>>(64-13);}
    int id(const Map &t)const{
        U64 r=key(t);int i=hash(r);
        for(;;){
            int z=where[i];require(z>=0,"missing matching");
            if(keys[z]==r)return z;
            i=(i+1)&8191;
        }
    }
    void generate(Map &t,int free){
        if(free){
            int a=std::countr_zero(unsigned(free));
            int set=free^(1<<a);
            for(int j=set;j;j&=j-1){
                int b=std::countr_zero(unsigned(j));
                t[a]=b;t[b]=a;generate(t,set^(1<<b));
            }
            return;
        }
        require(next<105,"too many matchings");
        int z=next++;keys[z]=key(t);int i=hash(keys[z]);
        while(where[i]>=0)i=(i+1)&8191;
        where[i]=z;
        Block &v=eval[z][0];
        for(int j=0;j<length;j++){
            auto a=t;int loops=0;
            for(int l=0;l<bits;l++)loops+=smooth(a,4*l,(j>>l)&1);
            require(loops>0,"empty matching");
            v[j]=power(delta,loops-1);
        }
        transform(v.data(),bits,0);
        for(int k=1;k<=limit;k++)for(int j=0;j<length;j++)
            eval[z][k][j]=mul(eval[z][k-1][j],delta);
    }
    Small(){
        where.fill(-1);Map e{};generate(e,255);
        require(next==105,"incomplete matching set");
    }
};
struct Cube{
    Small small;
    alignas(64) std::array<U,1<<limit> data;
    void fill(U* t,int l,const Map &P,int loops){
        if(l==bits){
            require(loops<=limit,"many circles");
            std::memcpy(t,small.eval[small.id(P)][loops].data(),length*sizeof(U));
            return;
        }
        for(int s=0;s<2;s++){
            Map e=P;
            int h=smooth(e,4*(l-1),s);
            fill(t+(s<<(l-1)),l-1,e,loops+h);
        }
    }
    static constexpr int cachebits=8;
    struct Row{
        std::array<Byte,4*cachebits> key;int count=-1;
        std::array<U,1<<cachebits> result;
    };
    static constexpr int capacity=1024;
    std::array<Row,capacity> dict{};
    void cachefill(U*t,int l,const Map &P,int loops){
        if(l==cachebits){
            U64 hash=loops;
            for(int i=0;i<cachebits/2;i++){
                U64 v;std::memcpy(&v,P.data()+8*i,8);
                hash=(hash+v)*0x9e3779b97f4a7c15ULL;
            }
            if(cachebits%2){
                U v;std::memcpy(&v,P.data()+4*(cachebits-1),4);
                hash=(hash+v)*0x9e3779b97f4a7c15ULL;
            }
            Row &r=dict[hash>>(64-10)];
            if(r.count!=loops||std::memcmp(r.key.data(),P.data(),4*cachebits)){
                std::memcpy(r.key.data(),P.data(),4*cachebits);
                r.count=loops;
                fill(r.result.data(),cachebits,P,loops);
                transform(r.result.data(),cachebits,bits);
            }
            std::memcpy(t,r.result.data(),r.result.size()*sizeof(U));return;
        }
        for(int s=0;s<2;s++){
            Map e=P;int h=smooth(e,4*(l-1),s);
            cachefill(t+(s<<(l-1)),l-1,e,loops+h);
        }
    }
    void evaluate(const Plane &M){
        require(M.n>=cachebits,"small map");
        cachefill(data.data(),M.n,M.edges,0);transform(data.data(),M.n,cachebits);
    }
    U at(int n,unsigned m)const{return normalized(data[m],n,std::popcount(m));}
};
}
~~~

### File colour.hpp

~~~cpp
#pragma once
#include "cube.hpp"
#include <numeric>
#include <utility>
#include <fstream>
#include <map>

namespace shadow {
struct Relations{
    int n;
    struct R{Byte i,j,x;};
    std::array<R,limit> rows{};
    void setup(const Map& edges,int count){
        n=count;
        Map in{};int cur=0;int arc=n-1;
        for(int a=0;a<2*n;a++){
            require(!in[cur],"revisited port");
            in[cur]=1;
            R& r=rows[cur>>2];
            if(cur&1)r.x=arc;
            else{r.i=arc;arc=(arc+1)%n;r.j=arc;}
            cur=edges[cur^2];
        }
        require(cur==0 && arc==n-1,"traversal");
        for(int i=0;i<n;i++){
            int first=4*i;
            require(in[first]!=in[first+2]&&in[first+1]!=in[first+3],"crossing");
            if(in[first]==in[first+1])std::swap(rows[i].i,rows[i].j);
        }
    }
};
struct Palette{
    static constexpr int maxc=64;
    int N=0;
    using Perm=std::array<int,5>;
    int table[maxc][maxc]{},rev[maxc][maxc]{};
    U64 where[maxc][maxc]{};
    U64 full()const{return (U64(1)<<N)-1;}
    void init(int type){
        Perm a{0,1,2,3,4};
        std::vector<Perm> pool;
        do{
            int code=0;
            unsigned used=0;
            for(int i=0;i<5;i++)if(!(used>>i&1)){
                int j=i,q=0;
                do{q++;used|=1<<j;j=a[j];}while(i!=j);
                code+=1<<(3*(q-1));
            }
            if(type==code)pool.push_back(a);
        }while(std::next_permutation(a.begin(),a.end()));
        N=int(pool.size());require(N>=1&&N<maxc,"palette");
        for(int x=0;x<N;x++)for(int i=0;i<N;i++){
            for(int j=0;j<5;j++)a[pool[x][j]]=pool[x][pool[i][j]];
            int b=std::find(pool.begin(),pool.end(),a)-pool.begin();
            require(b<N,"not closed");table[x][i]=b;rev[x][b]=i;where[i][b]|=U64(1)<<x;
        }
        for(int x=0;x<N;x++)for(int i=0;i<N;i++)require(table[x][i]==x?i==x:rev[x][table[x][i]]==i,"inverse");
    }
};
// Solve a Wirtinger presentation with one arc fixed at a chosen colour.
// An early stop can distinguish a count too large, never certify equality.
struct Solver{
    static constexpr int unset=-1;
    using Values=std::array<int,limit>;
    const Palette& colours;const Relations& rel;
    int total=0,cap=0;
    int run(int bound){
        Values A;A.fill(unset);A[0]=0;
        cap=bound;total=0;extend(A);
        return total;
    }
    void extend(Values A){
        bool changed;
        int best;
        U64 mask;
        do{
            changed=false;best=-1;mask=colours.full();int priority=-1;
            for(int h=0;h<rel.n;h++){
                auto [i,j,x]=rel.rows[h];
                int a=A[i],b=A[j],c=A[x];
                if(c!=unset){
                    if(a!=unset){
                        int d=colours.table[c][a];
                        if(b==unset){A[j]=d;changed=true;}
                        else if(d!=b)return;
                    }else if(b!=unset){A[i]=colours.rev[c][b];changed=true;}
                    else if(priority<1){priority=1;best=i;}
                }else if(a!=unset&&b!=unset){
                    U64 t=colours.where[a][b];
                    if(!t)return;
                    if((t&(t-1))==0){A[x]=std::countr_zero(t);changed=true;}
                    else if(priority<2 || std::popcount(t)<std::popcount(mask)){
                        priority=2;mask=t;best=x;
                    }
                }else{
                    int p=(a!=unset || b!=unset);
                    if(p>priority){priority=p;best=x;}
                }
            }
        }while(changed);
        if(best<0){
            for(int i=0;i<rel.n;i++)require(A[i]>=0,"incomplete assignment");
            ++total;
            return;
        }
        for(;mask && total<cap;mask&=mask-1){
            A[best]=std::countr_zero(mask);extend(A);
        }
    }
};
struct Exclude{
    std::array<Palette,5> sets;
    int expected[20][5]{};
    void load(const std::string&path){
        sets[0].init(513); // a four-cycle, one fixed point
        sets[1].init(66); // a three-cycle
        sets[2].init(17); // two transpositions
        sets[3].init(4096); // a five-cycle
        sets[4].init(72); // a three-cycle times a transposition
        std::ifstream f(path);
        int k,c;std::string name;U a,b;
        while(f>>k>>name>>a>>b>>c){
            require(k>0&&k<20&&c<=limit,"target");
            Map m{};
            for(int i=0;i<4*c;i++){int v=-1;f>>v;require(v>=0&&v<4*c,"target port");m[i]=v;}
            Relations R;R.setup(m,c);
            for(int h=0;h<5;h++){
                expected[k][h]=Solver{sets[h],R}.run(1000000);
                require(expected[k][h]>0&&expected[k][h]<1000000,"bad control count");
            }
        }
        require(f.eof(),"target stream");
    }
    int filter(const Map&edges,int n,int k){
        Relations R;R.setup(edges,n);
        for(int j=0;j<5;j++){
            int h=k==10&&j<2?1-j:j;
            int a=expected[k][h];
            require(a>=1,"bad target");
            if(Solver{sets[h],R}.run(a+1)!=a)return h+1;
        }
        return 0;
    }
};
}
~~~

### File census.cpp

~~~cpp
#include "colour.hpp"
#include <chrono>
#include <sstream>
#include <string>
#include <unordered_map>

using namespace shadow;
using namespace std;
struct Index{
    array<U,limit+1> unk{};
    array<unsigned char,65536> maybe{};
    unordered_map<U64,vector<int>> candidates;
    void insert(int n,U value,int target){
        require(value<p,"bad residue");
        for(int k=0;k<=n;k++){
            U q=rotate(value,(93+3*k-n)%31);
            if(n%2&&q)q=p-q;
            require(normalized(q,n,k)==value,"wrong scaling");
            if(!target){unk[k]=q;continue;}
            maybe[q&65535]=1;
            candidates[(U64(q)<<5)+k].push_back(target);
        }
    }
    void init(int n,const string &file){
        insert(n,1,0);
        ifstream f(file);int k;U q,v;
        int rows=0;string name,line;
        while(getline(f,line)){
            istringstream in(line);
            require(bool(in>>k>>name>>q>>v)&&k==++rows,"bad target row");
            if(k==11&&n!=10&&n!=11)continue;
            if(k>=12&&(n<13||n>15))continue;
            insert(n,q,k);
            if(v!=q)insert(n,v,-k);
        }
        require(f.eof()&&rows==13,"target file");
    }
};
static Cube cube;
static Index indexTable;
static Exclude palette;
static U64 counts[14][8]{};
int main(int argc,char**argv){
    ios::sync_with_stdio(false);cin.tie(nullptr);
    if(argc!=4)return 1;
    int n=stoi(argv[1]);
    require(n>=10 && n<=limit,"layer outside supported range");
    indexTable.init(n,argv[2]);palette.load(argv[2]);
    ofstream out(argv[3],ios::binary);require(bool(out),"cannot store shadow stream");
    int size;string s;
    U64 maps=0,shadows=0;
    const U count=1u<<n;
    while(cin>>size>>s){
        require(size==n,"wrong layer");maps++;
        Plane M;if(!M.read(s,n))continue;
        shadows++;out<<size<<" "<<s<<'\n';
        cube.evaluate(M);
        for(U m=0;m<count/2;m++){
            U v=cube.data[m];
            if(!indexTable.maybe[v&65535])continue;
            auto it=indexTable.candidates.find((U64(v)<<5)+popcount(m));
            if(it==indexTable.candidates.end())continue;
            auto possible=[&](U x){return cube.data[x]==indexTable.unk[popcount(x)];};
            U hits=possible(m);
            for(int i=0;i<n;i++){
                U a=m^(1u<<i);hits+=possible(a);
                for(int j=i+1;j<n;j++)hits+=possible(a^(1u<<j));
            }
            for(auto k:it->second){
                auto &stats=counts[abs(k)];stats[0]++;
                if(!hits)continue;
                stats[1]++;
                int why=palette.filter(M.pd(m),n,abs(k));
                if(why){stats[1+why]++;continue;}
                // Keep all survivors, with no deduplication or assumed knot recognition.
                stats[7]++;
                cout<<"candidate "<<k<<" "<<shadows<<" "<<s<<" "<<m<<" "<<hits;
                if(possible(m))cout<<" 0";
                for(int i=0;i<n;i++){
                    U a=m^(1u<<i);
                    if(possible(a))cout<<" "<<(1u<<i);
                    for(int j=i+1;j<n;j++)if(possible(a^(1u<<j)))cout<<" "<<((1u<<i)|(1u<<j));
                }
                cout<<'\n';
            }
        }
    }
    out.close();
    require(cin.eof()&&!out.fail(),"stream error");
    for(int k=1;k<=13;k++){
        auto &c=counts[k];
        require(c[1]==accumulate(c+2,c+8,U64(0)),"incomplete filter counts");
        cout<<"target "<<k;for(auto v:c)cout<<" "<<v;cout<<'\n';
    }
    cout<<"totals "<<maps<<" "<<shadows<<" "<<shadows*count/2<<endl;
    return cout.good()?0:1;
}
~~~

</details>

<details>
<summary>Compressed search at 17</summary>

### File cube.hpp

~~~cpp
#pragma once
#include <algorithm>
#include <array>
#include <cassert>
#include <bit>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

namespace shadow {
using U=uint32_t;
using U64=uint64_t;
using Byte=uint8_t;
constexpr int limit=19;
using Map=std::array<Byte,limit*4>;
inline void require(bool ok,const char*what){if(!ok)throw std::runtime_error(what);}
inline int plus(int i,int n){return (i&~3)|((i+n)&3);}
struct Plane{
    int n{};
    Map edges{};  // In these ports the orientation-preserving resolution is xor 1.
    bool read(const std::string& s,int size){
        n=size;
        require(n>=4&&n<=limit&&s.size()==size_t(5*n-1),"bad map size");
        Map around,dual{};
        for(int i=0;i<n;i++){
            if(i)require(s[5*i-1]==',',"separator");
            for(int j=0;j<4;j++){
                int h=s[5*i+j]-'a';
                require(h>=0&&h<n&&h!=i,"neighbour");
                around[4*i+j]=h;
            }
        }
        // Pair the i-th parallel half-edge with the i-th counted backwards at the other end.
        for(int h=0;h<4*n;h++){
            int w=around[h],u=h/4;
            if(u>w)continue;
            int k=0;
            while(k<4 && around[plus(h,-1-k)]==w)++k;
            require(k<3,"three parallel edges");
            int g=4*w;
            while(g<4*w+4 && (around[g]!=u||around[plus(g,1)]==u))++g;
            require(g<4*w+4,"no terminal port");
            g=plus(g,-k);
            require(around[g]==u,"reciprocal port");
            dual[h]=g;dual[g]=h;
        }
        for(int i=0;i<4*n;i++)require(dual[i]!=i&&dual[dual[i]]==i&&dual[i]/4==around[i],"not an involution");
        int x=0,h=0;
        Map incoming{};
        do{
            require(!incoming[x]&&!incoming[x^2],"non-simple traversal");
            incoming[x]=1;
            x=dual[x^2];++h;
        }while(x);
        if(h!=2*n)return false;
        auto rot=[&](int a){int v=a&~3;return plus(a,incoming[v]==incoming[v+1]);};
        for(int i=0;i<4*n;i++)edges[rot(i)]=rot(dual[i]);
        Map seen{};int faces=0;
        for(int i=0;i<4*n;i++)if(!seen[i]){
            int j=i;do{seen[j]=1;j=plus(edges[j],1);}while(j!=i);faces++;
        }
        require(faces==n+2,"failed Euler check");
        return true;
    }
    Map pd(unsigned mask)const{
        Map m{};auto rot=[&](int d){return plus(d,1-((mask>>(d/4))&1));};
        for(int i=0;i<4*n;i++)m[rot(i)]=rot(edges[i]);
        return m;
    }
};
constexpr U p=(1u<<31)-1;
inline U mul(U a,U b){return U(U64(a)*b%p);}
inline U add(U a,U b){U s=a+b;return s>=p?s-p:s;}
inline U twice(U a){return ((a<<1)&p)|(a>>30);}
inline U rotate(U a,int shift){
    if(!shift)return a;
    return ((a<<shift)&p)|(a>>(31-shift));
}
constexpr U delta=p-((1u<<30)+2u);
inline U power(U a,int n){U b=1;while(n>0){if(n&1)b=mul(a,b);n>>=1;a=mul(a,a);}return b;}
inline U normalized(U a,int n,int k){
    U v=rotate(a,(n-3*k+93)%31);
    return (n%2&&v)?p-v:v;
}
inline int join(Map &e,int a,int b){
    int x=e[a],y=e[b];
    if(x==b)return 1;
    e[x]=y;e[y]=x;
    return 0;
}
inline int smooth(Map &e,int d,int s){
    int a=join(e,d,d+(s?3:1));
    return a+join(e,d+2,d+(s?1:3));
}
inline void transform(U *a,int n,int k){
    for(int gap=1<<k;gap<(1<<n);gap*=2){
        for(int i=0;i<(1<<n);i+=2*gap){
            U *x=a+i,*y=x+gap;
            for(int j=0;j<gap;j++){
                U q=x[j],r=y[j];
                x[j]=add(q,twice(r));y[j]=add(twice(q),r);
            }
        }
    }
}
constexpr int bits=2;
constexpr int length=1<<bits;
struct Small{
    using Block=std::array<U,length>;
    std::array<std::array<Block,limit+1>,105> eval{};
    std::array<int,8192> where{};
    std::array<U64,105> keys{};
    int next=0;
    static U64 key(const Map &t){
        U64 r;std::memcpy(&r,t.data(),sizeof r);return r;
    }
    static unsigned hash(U64 x){return (x*0x9e3779b97f4a7c15ULL)>>(64-13);}
    int id(const Map &t)const{
        U64 r=key(t);int i=hash(r);
        for(;;){
            int z=where[i];require(z>=0,"missing matching");
            if(keys[z]==r)return z;
            i=(i+1)&8191;
        }
    }
    void generate(Map &t,int free){
        if(free){
            int a=std::countr_zero(unsigned(free));
            int set=free^(1<<a);
            for(int j=set;j;j&=j-1){
                int b=std::countr_zero(unsigned(j));
                t[a]=b;t[b]=a;generate(t,set^(1<<b));
            }
            return;
        }
        require(next<105,"too many matchings");
        int z=next++;keys[z]=key(t);int i=hash(keys[z]);
        while(where[i]>=0)i=(i+1)&8191;
        where[i]=z;
        Block &v=eval[z][0];
        for(int j=0;j<length;j++){
            auto a=t;int loops=0;
            for(int l=0;l<bits;l++)loops+=smooth(a,4*l,(j>>l)&1);
            require(loops>0,"empty matching");
            v[j]=power(delta,loops-1);
        }
        transform(v.data(),bits,0);
        for(int k=1;k<=limit;k++)for(int j=0;j<length;j++)
            eval[z][k][j]=mul(eval[z][k-1][j],delta);
    }
    Small(){
        where.fill(-1);Map e{};generate(e,255);
        require(next==105,"incomplete matching set");
    }
};
struct Cube{
    Small small;
    alignas(64) std::array<U,1<<limit> data;
    void fill(U* t,int l,const Map &P,int loops){
        if(l==bits){
            require(loops<=limit,"many circles");
            std::memcpy(t,small.eval[small.id(P)][loops].data(),length*sizeof(U));
            return;
        }
        for(int s=0;s<2;s++){
            Map e=P;
            int h=smooth(e,4*(l-1),s);
            fill(t+(s<<(l-1)),l-1,e,loops+h);
        }
    }
    static constexpr int cachebits=8;
    struct Row{
        std::array<Byte,4*cachebits> key;int count=-1;
        std::array<U,1<<cachebits> result;
    };
    static constexpr int capacity=1024;
    std::array<Row,capacity> dict{};
    void cachefill(U*t,int l,const Map &P,int loops){
        if(l==cachebits){
            U64 hash=loops;
            for(int i=0;i<cachebits/2;i++){
                U64 v;std::memcpy(&v,P.data()+8*i,8);
                hash=(hash+v)*0x9e3779b97f4a7c15ULL;
            }
            if(cachebits%2){
                U v;std::memcpy(&v,P.data()+4*(cachebits-1),4);
                hash=(hash+v)*0x9e3779b97f4a7c15ULL;
            }
            Row &r=dict[hash>>(64-10)];
            if(r.count!=loops||std::memcmp(r.key.data(),P.data(),4*cachebits)){
                std::memcpy(r.key.data(),P.data(),4*cachebits);
                r.count=loops;
                fill(r.result.data(),cachebits,P,loops);
                transform(r.result.data(),cachebits,bits);
            }
            std::memcpy(t,r.result.data(),r.result.size()*sizeof(U));return;
        }
        for(int s=0;s<2;s++){
            Map e=P;int h=smooth(e,4*(l-1),s);
            cachefill(t+(s<<(l-1)),l-1,e,loops+h);
        }
    }
    void evaluate(const Plane &M){
        require(M.n>=cachebits,"small map");
        cachefill(data.data(),M.n,M.edges,0);transform(data.data(),M.n,cachebits);
    }
    U at(int n,unsigned m)const{return normalized(data[m],n,std::popcount(m));}
};
}
~~~

### File compress.hpp

~~~cpp
#pragma once
#include "cube.hpp"
#include <map>
#include <numeric>

namespace shadow {
struct Unit {
    U vertices=0;
    int len=0;
    std::array<int,limit> v{};
    std::array<int,4> terminals{};
    U weight[limit+1][2]{};
    int step=0;
    void reset(U mask) {
        vertices=mask;
        len=std::popcount(mask);
        int k=0;
        for(U m=mask;m;m&=m-1)v[k++]=std::countr_zero(m);
    }
    void attach(Map &labels,int pos)const {
        for(int j=0;j<4;j++)labels[terminals[j]]=4*pos+j;
    }
    void open(const Map &E){
        if(len==1){
            for(int j=0;j<4;j++)terminals[j]=4*v[0]+j;
            return;
        }
        int count=0;
        for(int j=0;j<len;j++)for(int d=4*v[j];d<4*v[j]+4;d++)if(!(vertices>>(E[d]/4)&1u)){
            require(count<4,"not a chain");terminals[count++]=d;
        }
        require(count==4,"terminal count");
        U n=1u<<len;
        std::vector<U> F(n),G(n);
        int one=-1,three=-1;
        // Smooth the entire open tangle, closing no terminal. Each closed loop
        // contributes delta; the two open paths are glued only in the outer cube.
        for(U s=0;s<n;s++){
            Map t=E;int loops=0;
            for(int j=0;j<len;j++)loops+=smooth(t,4*v[j],(s>>j)&1);
            int x=t[E[terminals[0]]];int i=1;
            while(i<4 && x!=E[terminals[i]])i++;
            require(i<4,"open pairing");
            if(one<0)one=i;
            if(i==one)F[s]=power(delta,loops);
            else{
                if(three<0)three=i;
                require(i==three,"third local resolution");
                G[s]=power(delta,loops);
            }
        }
        require(three>0,"only one local resolution");
        auto tmp=terminals;
        terminals[1]=tmp[one];terminals[3]=tmp[three];terminals[2]=tmp[6-one-three];
        transform(F.data(),len,0);transform(G.data(),len,0);
        for(int j=0;j<=len;j++){
            int m=(1<<j)-1;
            weight[j][0]=F[m];weight[j][1]=G[m];
        }
        for(U i=0;i<n;i++){
            int k=std::popcount(i);
            require(weight[k][0]==F[i]&&weight[k][1]==G[i],"masks do not collapse");
        }
    }
    // All subsets with the required number of positive crossings, generated
    // as submasks. Used only on the few surviving residues.
    template<class Func> void assign(int k,Func &visit)const{
        if(!k){visit(U(0));return;}
        if(k==len){visit(vertices);return;}
        for(U q=vertices;q;q=(q-1)&vertices)if(std::popcount(q)==k)visit(q);
    }
};
struct ShapeData{
    std::vector<Byte> population{};
    std::vector<int> inverse{};
    void build(const Unit* g,int k){
        population={0};
        for(int i=0;i<k;i++){
            int s=population.size();
            population.resize(s*(1+g[i].len));
            for(int j=1;j<=g[i].len;j++)
                for(int l=0;l<s;l++)population[j*s+l]=population[l]+j;
        }
    }
};
struct Fold{
    Unit gl[limit];int n=0,m=0,singles=0,total=0;
    int step[limit]{};
    std::map<U,ShapeData> shapes;
    const ShapeData*shape=nullptr;
    Cube base;
    std::array<U,1<<limit> extra;
    U* data=nullptr;
    void setup(const Plane &M){
        n=M.n;m=0;singles=0;
        U block[limit];
        for(int i=0;i<n;i++)block[i]=1u<<i;
        // Only join vertices across actual bigonal faces.
        for(int i=0;i<4*n;i++){
            int j=plus(M.edges[i],1);
            if(i>j||i/4==j/4||plus(M.edges[j],1)!=i)continue;
            require((i^M.edges[i])&1,"incompatible signs in a bigon");
            U join=block[i/4]|block[j/4];
            for(U t=join;t;t&=t-1)block[std::countr_zero(t)]=join;
        }
        U order[limit];
        for(int i=0;i<n;i++)if(std::countr_zero(block[i])==i)order[m++]=block[i];
        // A closed ring of bigons needs no shortcut.
        if(m==1){m=n;for(int i=0;i<n;i++)order[i]=1u<<i;}
        std::sort(order,order+m,[](U a,U b){return std::popcount(a)<std::popcount(b);});
        Map ids{};U key=1,all=0;
        total=1;
        for(int i=0;i<m;i++){
            auto &g=gl[i];g.reset(order[i]);g.step=total;
            total*=g.len+1;
            require(!(all&order[i]),"overlap");
            all|=order[i];key=(key<<g.len)+1u;
            for(int j=0;j<g.len;j++)step[g.v[j]]=g.step;
            singles+=g.len==1;
            g.open(M.edges);g.attach(ids,i);
        }
        require(all+1==(1u<<n),"partition");
        auto &save=shapes[key];
        if(save.population.empty())save.build(gl,m);
        require(int(save.population.size())==total,"shape mismatch");
        shape=&save;
        Map comp{};
        for(int i=0;i<m;i++)for(int j=0;j<4;j++)
            comp[4*i+j]=ids[M.edges[gl[i].terminals[j]]];
        for(int i=0;i<4*m;i++)require(comp[i]!=i&&comp[comp[i]]==i,"bad reduced edges");
        if(singles>=base.cachebits){
            base.cachefill(base.data.data(),m,comp,0);
            transform(base.data.data(),singles,base.cachebits);
            for(int j=1<<singles;j<(1<<m);j+=1<<singles)transform(base.data.data()+j,singles,base.cachebits);
        }else if(singles>=bits){
            base.fill(base.data.data(),m,comp,0);
            for(int j=0;j<(1<<m);j+=1<<singles)transform(base.data.data()+j,singles,bits);
        }else{
            for(int s=0;s<(1<<m);s++){
                auto R=comp;int a=0;
                for(int i=0;i<m;i++)a+=smooth(R,4*i,(s>>i)&1);
                require(a>0,"zero components");
                base.data[s]=power(delta,a-1);
            }
            if(singles)for(int i=0;i<(1<<m);i+=2)transform(base.data.data()+i,1,0);
        }
        U*src=base.data.data();U*dst=extra.data();
        for(int i=singles;i<m;i++){
            const auto &g=gl[i];
            int size=g.step;
            for(int j=0;j<(1<<(m-i-1));j++){
                const U *in=src+(2*size)*j;
                for(int a=0;a<=g.len;a++){
                    U x=g.weight[a][0],y=g.weight[a][1];
                    U *out=dst+(j*(g.len+1)+a)*size;
                    for(int z=0;z<size;z++)out[z]=add(mul(x,in[z]),mul(y,in[z+size]));
                }
            }
            std::swap(src,dst);
        }
        data=src;
    }
    int index(U mask)const{
        int z=0;for(int i=0;i<m;i++)z+=gl[i].step*std::popcount(mask&gl[i].vertices);
        return z;
    }
    template<class Func> void expand(int idx,int i,U mask,Func &visit)const{
        if(i<0){visit(mask);return;}
        auto &g=gl[i];int x=idx/g.step;idx-=x*g.step;
        auto pass=[&](U z){if((mask|z)<(1u<<(n-1)))expand(idx,i-1,mask|z,visit);};
        g.assign(x,pass);
    }
};
}
~~~

### File packed.cpp

~~~cpp
#include "colour.hpp"
#include "compress.hpp"
#include <chrono>
#include <sstream>
#include <string>
#include <unordered_map>

using namespace shadow;
using namespace std;
struct Index{
    array<U,limit+1> unk{};
    array<unsigned char,65536> maybe{};
    unordered_map<U64,vector<int>> candidates;
    void insert(int n,U value,int target){
        require(value<p,"bad residue");
        for(int k=0;k<=n;k++){
            U q=rotate(value,(93+3*k-n)%31);
            if(n%2&&q)q=p-q;
            require(normalized(q,n,k)==value,"wrong scaling");
            if(!target){unk[k]=q;continue;}
            maybe[q&65535]=1;
            candidates[(U64(q)<<5)+k].push_back(target);
        }
    }
    void init(int n,const string &file){
        insert(n,1,0);
        ifstream f(file);int k;U q,v;
        int rows=0;string name,line;
        while(getline(f,line)){
            istringstream in(line);
            require(bool(in>>k>>name>>q>>v)&&k==++rows,"bad target row");
            if(k==11&&n!=10&&n!=11)continue;
            if(k>=12&&(n<13||n>15))continue;
            insert(n,q,k);
            if(v!=q)insert(n,v,-k);
        }
        require(f.eof()&&rows==13,"target file");
    }
};
static Fold fold;
static int choose[limit+1][limit+1];
static Index indexTable;
static Exclude palette;
static U64 counts[14][8]{};
int main(int argc,char**argv){
    ios::sync_with_stdio(false);cin.tie(nullptr);
    if(argc!=4)return 1;
    int n=stoi(argv[1]);
    require(n>=10 && n<=limit,"layer outside supported range");
    indexTable.init(n,argv[2]);palette.load(argv[2]);
    ofstream out(argv[3],ios::binary);require(bool(out),"cannot store shadow stream");
    for(int i=0;i<=limit;i++)for(int j=0;j<=i;j++)
        choose[i][j]=(!j || i==j)?1:choose[i-1][j-1]+choose[i-1][j];
    U64 packed=0;
    int size;string s;
    U64 maps=0,shadows=0;
    const U count=1u<<n;
    while(cin>>size>>s){
        require(size==n,"wrong layer");maps++;
        Plane M;if(!M.read(s,n))continue;
        shadows++;out<<size<<" "<<s<<'\n';
        fold.setup(M);
        packed+=fold.total;
        const Byte* wp=fold.shape->population.data();
        U *data=fold.data;
        for(int idx=0;idx<fold.total;idx++){
            U value=data[idx];
            if(!indexTable.maybe[value&65535])continue;
            int pop=wp[idx];
            auto it=indexTable.candidates.find((U64(value)<<5)+pop);
            if(it==indexTable.candidates.end())continue;
            // Count every original mask with the top bit zero. Select a canonical
            // order of the signs inside each maximal chain of bigons.
            U mult=1,mask=0;
            for(int j=0;j<fold.m;j++){
                const Unit &g=fold.gl[j];
                int r=(idx/g.step)%(g.len+1);
                mult*=choose[g.len-int(bool(g.vertices&(count>>1)))][r];
                for(int a=0;a<r;a++)mask|=1u<<g.v[a];
            }
            if(!mult)continue;
            require(mask<count/2&&pop==std::popcount(mask)&&fold.index(mask)==idx,"bad representative");
            int change[limit];
            for(int i=0;i<n;i++)change[i]=(mask>>i&1)?-fold.step[i]:fold.step[i];
            U hits=0;
            auto possible=[&](int x){return data[x]==indexTable.unk[wp[x]];};
            hits+=possible(idx);
            for(int i=0;i<n;i++){
                int a=idx+change[i];hits+=possible(a);
                for(int j=0;j<i;j++)hits+=possible(a+change[j]);
            }
            for(auto k:it->second){
                auto &stats=counts[abs(k)];stats[0]+=mult;
                if(!hits)continue;
                stats[1]+=mult;
                int why=palette.filter(M.pd(mask),n,abs(k));
                if(why){stats[1+why]+=mult;continue;}
                stats[7]+=mult;
                cout<<"candidate "<<k<<" "<<shadows<<" "<<s<<" "<<mask<<" "<<hits<<" "<<mult;
                if(possible(idx))cout<<" 0";
                for(int i=0;i<n;i++){
                    int a=idx+change[i];
                    if(possible(a))cout<<" "<<(1u<<i);
                    for(int j=0;j<i;j++)if(possible(a+change[j]))cout<<" "<<((1u<<i)|(1u<<j));
                }
                cout<<'\n';
            }
        }
    }
    out.close();
    require(cin.eof()&&!out.fail(),"stream error");
    for(int k=1;k<=13;k++){
        auto &c=counts[k];
        require(c[1]==accumulate(c+2,c+8,U64(0)),"incomplete filter counts");
        cout<<"target "<<k;for(auto v:c)cout<<" "<<v;cout<<'\n';
    }
    cout<<"totals "<<maps<<" "<<shadows<<" "<<shadows*count/2<<" "<<packed<<endl;
    return cout.good()?0:1;
}
~~~

</details>

<details>
<summary>Half-cube search at 18</summary>

### File fast.hpp

~~~cpp
#pragma once
#include "cube.hpp"
#include <numeric>
#include <utility>
#include <fstream>
#include <map>

namespace shadow {
struct Relations{
    int n;
    struct R{Byte i,j,x;};
    std::array<R,limit> rows{};
    void setup(const Map& edges,int count){
        n=count;
        Map in{};int cur=0;int arc=n-1;
        for(int a=0;a<2*n;a++){
            require(!in[cur],"revisited port");
            in[cur]=1;
            R& r=rows[cur>>2];
            if(cur&1)r.x=arc;
            else{r.i=arc;arc=(arc+1)%n;r.j=arc;}
            cur=edges[cur^2];
        }
        require(cur==0 && arc==n-1,"traversal");
        for(int i=0;i<n;i++){
            int first=4*i;
            require(in[first]!=in[first+2]&&in[first+1]!=in[first+3],"crossing");
            if(in[first]==in[first+1])std::swap(rows[i].i,rows[i].j);
        }
    }
};
struct Palette{
    static constexpr int maxc=64;
    int N=0;U64 reps=0;int orbit[maxc]{};
    using Perm=std::array<int,5>;
    int table[maxc][maxc]{},rev[maxc][maxc]{};
    U64 where[maxc][maxc]{};
    U64 full()const{return (U64(1)<<N)-1;}
    void init(int type){
        Perm a{0,1,2,3,4};
        std::vector<Perm> pool;
        do{
            int code=0;
            unsigned used=0;
            for(int i=0;i<5;i++)if(!(used>>i&1)){
                int j=i,q=0;
                do{q++;used|=1<<j;j=a[j];}while(i!=j);
                code+=1<<(3*(q-1));
            }
            if(type==code)pool.push_back(a);
        }while(std::next_permutation(a.begin(),a.end()));
        N=int(pool.size());require(N>=1&&N<maxc,"palette");
        for(int x=0;x<N;x++)for(int i=0;i<N;i++){
            for(int j=0;j<5;j++)a[pool[x][j]]=pool[x][pool[i][j]];
            int b=std::find(pool.begin(),pool.end(),a)-pool.begin();
            require(b<N,"not closed");table[x][i]=b;rev[x][b]=i;where[i][b]|=U64(1)<<x;
        }
        for(int x=0;x<N;x++)for(int i=0;i<N;i++)require(table[x][i]==x?i==x:rev[x][table[x][i]]==i,"inverse");
        // Conjugation by the fixed first colour acts on all remaining choices.
        U64 unused=full();
        while(unused){
            int v=std::countr_zero(unused);
            reps|=U64(1)<<v;
            int y=v;
            do{
                require(unused>>y&1,"not an orbit");
                unused^=U64(1)<<y;++orbit[v];
                y=table[0][y];
            }while(y!=v);
        }
    }
};
// Solve a Wirtinger presentation with one arc fixed at a chosen colour.
// An early stop can distinguish a count too large, never certify equality.
struct Solver{
    static constexpr int unset=-1;
    using Values=std::array<int,limit>;
    const Palette& colours;const Relations& rel;
    int total=0,cap=0;
    int run(int bound){
        Values A;A.fill(unset);A[0]=0;
        cap=bound;total=0;extend(A);
        return total;
    }
    void extend(Values A){
        bool changed;
        int best;
        U64 mask;
        do{
            changed=false;best=-1;mask=colours.full();int priority=-1;
            for(int h=0;h<rel.n;h++){
                auto [i,j,x]=rel.rows[h];
                int a=A[i],b=A[j],c=A[x];
                if(c!=unset){
                    if(a!=unset){
                        int d=colours.table[c][a];
                        if(b==unset){A[j]=d;changed=true;}
                        else if(d!=b)return;
                    }else if(b!=unset){A[i]=colours.rev[c][b];changed=true;}
                    else if(priority<1){priority=1;best=i;}
                }else if(a!=unset&&b!=unset){
                    U64 t=colours.where[a][b];
                    if(!t)return;
                    if((t&(t-1))==0){A[x]=std::countr_zero(t);changed=true;}
                    else if(priority<2 || std::popcount(t)<std::popcount(mask)){
                        priority=2;mask=t;best=x;
                    }
                }else{
                    int p=(a!=unset || b!=unset);
                    if(p>priority){priority=p;best=x;}
                }
            }
        }while(changed);
        if(best<0){
            for(int i=0;i<rel.n;i++)require(A[i]>=0,"incomplete assignment");
            ++total;
            return;
        }
        for(;mask && total<cap;mask&=mask-1){
            A[best]=std::countr_zero(mask);extend(A);
        }
    }
};
struct Program {
    struct Op{Byte kind,i,j,x;};
    std::array<Op,limit*2+1> code{};
    int length=0;
    Byte seed;
    void add(Byte kind,Byte i,Byte j,Byte x){
        require(length<2*limit+1,"long program");
        code[length++]={kind,i,j,x};
    }
    explicit Program(const Relations&r){
        std::array<int,limit> freq{};
        for(int h=0;h<r.n;h++)freq[r.rows[h].x]++;
        seed=std::max_element(freq.begin(),freq.begin()+r.n)-freq.begin();
        U done=0,known=1u<<seed;
        U all=(1u<<r.n)-1;
        auto in=[&](Byte a){return bool(known>>a&1);};
        while(done!=all){
            U before=done;
            std::array<int,limit> score=freq;
            int pick=-1;
            for(U q=all^done;q;q&=q-1){
                int h=std::countr_zero(q);
                auto [i,j,x]=r.rows[h];
                if(in(x)&&(in(i)||in(j))){
                    if(in(i)&&in(j))add(2,i,j,x);
                    else if(in(i))add(0,i,j,x);
                    else add(1,i,j,x);
                    done|=1u<<h;
                    known|=(1u<<i)|(1u<<j);
                }else if(!in(x)){
                    if(in(i)&&in(j))pick=h;
                    score[x]+=3*(in(i)+in(j));
                }else{
                    score[i]+=2;score[j]+=2;
                }
            }
            if(done!=before)continue;
            if(pick>=0){
                auto [i,j,x]=r.rows[pick];
                add(3,i,j,x);
                known|=1u<<x;
                // The selected preimage guarantees this equation.
                done|=1u<<pick;
            }else{
                int best=-1,b=-1;
                for(U q=all^known;q;q&=q-1){
                    int i=std::countr_zero(q);
                    if(score[i]>best){best=score[i];b=i;}
                }
                require(b>=0,"no unknown");add(4,0,0,b);known|=1u<<b;
            }
        }
        require(known==all,"missing arc");
        add(5,0,0,0);
    }
};
struct FastSolver{
    const Palette& colours;const Program& p;
    std::array<int,limit> A{};
    int run(int bound){
        A[p.seed]=0;return solve(0,true,bound);
    }
    int solve(int pc,bool fixed,int cap){
        for(;;){
            auto [op,i,j,x]=p.code[pc++];
            if(op==0)A[j]=colours.table[A[x]][A[i]];
            else if(op==1)A[i]=colours.rev[A[x]][A[j]];
            else if(op==2){if(A[j]!=colours.table[A[x]][A[i]])return 0;}
            else if(op==5)return 1;
            else{
                U64 mask=op==4?colours.full():colours.where[A[i]][A[j]];
                if(fixed)mask&=colours.reps;
                int count=0;
                for(;mask;mask&=mask-1){
                    int a=std::countr_zero(mask);
                    A[x]=a;
                    int mult=fixed?colours.orbit[a]:1;
                    count+=mult*solve(pc,fixed&&mult==1,(cap-count+mult-1)/mult);
                    if(count>=cap)return cap;
                }
                return count;
            }
        }
    }
};

struct Exclude{
    std::array<Palette,5> sets;
    int expected[20][5]{};
    void load(const std::string&path){
        sets[0].init(513); // a four-cycle, one fixed point
        sets[1].init(66); // a three-cycle
        sets[2].init(17); // two transpositions
        sets[3].init(4096); // a five-cycle
        sets[4].init(72); // a three-cycle times a transposition
        std::ifstream f(path);
        int k,c;std::string name;U a,b;
        while(f>>k>>name>>a>>b>>c){
            require(k>0&&k<20&&c<=limit,"target");
            Map m{};
            for(int i=0;i<4*c;i++){int v=-1;f>>v;require(v>=0&&v<4*c,"target port");m[i]=v;}
            Relations R;R.setup(m,c);
            for(int h=0;h<5;h++){
                expected[k][h]=Solver{sets[h],R}.run(1000000);
                require(expected[k][h]>0&&expected[k][h]<1000000,"bad control count");
            }
        }
        require(f.eof(),"target stream");
    }
    int filter(const Map&edges,int n,int k){
        Relations R;R.setup(edges,n);Program prog(R);
        for(int j=0;j<5;j++){
            int h=k==10&&j<2?1-j:j;
            int a=expected[k][h];
            require(a>=1,"bad target");
            if(FastSolver{sets[h],prog}.run(a+1)!=a)return h+1;
        }
        return 0;
    }
};
}
~~~

### File half.hpp

~~~cpp
#pragma once
#include "cube.hpp"
#include <map>
#include <numeric>

namespace shadow {
struct Unit {
    U vertices=0;
    int len=0;
    std::array<int,limit> v{};
    std::array<int,4> terminals{};
    U weight[limit+1][2]{};
    int step=0;
    void reset(U mask) {
        vertices=mask;
        len=std::popcount(mask);
        int k=0;
        for(U m=mask;m;m&=m-1)v[k++]=std::countr_zero(m);
    }
    void attach(Map &labels,int pos)const {
        for(int j=0;j<4;j++)labels[terminals[j]]=4*pos+j;
    }
    void open(const Map &E){
        if(len==1){
            for(int j=0;j<4;j++)terminals[j]=4*v[0]+j;
            return;
        }
        int count=0;
        for(int j=0;j<len;j++)for(int d=4*v[j];d<4*v[j]+4;d++)if(!(vertices>>(E[d]/4)&1u)){
            require(count<4,"not a chain");terminals[count++]=d;
        }
        require(count==4,"terminal count");
        U n=1u<<len;
        std::vector<U> F(n),G(n);
        int one=-1,three=-1;
        // Smooth the entire open tangle, closing no terminal. Each closed loop
        // contributes delta; the two open paths are glued only in the outer cube.
        for(U s=0;s<n;s++){
            Map t=E;int loops=0;
            for(int j=0;j<len;j++)loops+=smooth(t,4*v[j],(s>>j)&1);
            int x=t[E[terminals[0]]];int i=1;
            while(i<4 && x!=E[terminals[i]])i++;
            require(i<4,"open pairing");
            if(one<0)one=i;
            if(i==one)F[s]=power(delta,loops);
            else{
                if(three<0)three=i;
                require(i==three,"third local resolution");
                G[s]=power(delta,loops);
            }
        }
        require(three>0,"only one local resolution");
        auto tmp=terminals;
        terminals[1]=tmp[one];terminals[3]=tmp[three];terminals[2]=tmp[6-one-three];
        transform(F.data(),len,0);transform(G.data(),len,0);
        for(int j=0;j<=len;j++){
            int m=(1<<j)-1;
            weight[j][0]=F[m];weight[j][1]=G[m];
        }
        for(U i=0;i<n;i++){
            int k=std::popcount(i);
            require(weight[k][0]==F[i]&&weight[k][1]==G[i],"masks do not collapse");
        }
    }
    // All subsets with the required number of positive crossings, generated
    // as submasks. Used only on the few surviving residues.
    template<class Func> void assign(int k,Func &visit)const{
        if(!k){visit(U(0));return;}
        if(k==len){visit(vertices);return;}
        for(U q=vertices;q;q=(q-1)&vertices)if(std::popcount(q)==k)visit(q);
    }
};
struct ShapeData{
    std::vector<Byte> population{};
    std::vector<int> inverse{};
    void build(const Unit* g,int k){
        population={0};
        for(int i=0;i<k;i++){
            int s=population.size();
            population.resize(s*(1+g[i].len));
            for(int j=1;j<=g[i].len;j++)
                for(int l=0;l<s;l++)population[j*s+l]=population[l]+j;
        }
    }
};
// One crossing, the original last vertex, is placed in the first coordinate
// of the cube. Its sign is held negative, also when screening an endpoint
// after mirroring that endpoint. No other coordinate is constrained.
struct HalfCube{
    Small small;
    alignas(64) std::array<U,1<<(limit-1)> data;
    void fill(U* t,int l,const Map &P,int loops){
        if(l==bits){
            require(loops<=limit,"many circles");
            const auto&A=small.eval[small.id(P)][loops];
            t[0]=A[0];t[1]=A[2];
            return;
        }
        for(int s=0;s<2;s++){
            Map e=P;
            int h=smooth(e,4*(l-1),s);
            fill(t+(s<<(l-2)),l-1,e,loops+h);
        }
    }
    static constexpr int cachebits=8;
    struct Row{
        std::array<Byte,4*cachebits> key;int count=-1;
        std::array<U,1<<(cachebits-1)> result;
    };
    static constexpr int capacity=2048;
    std::array<Row,capacity> dict{};
    void cachefill(U*t,int l,const Map &P,int loops){
        if(l==cachebits){
            U64 hash=loops;
            for(int i=0;i<cachebits/2;i++){
                U64 v;std::memcpy(&v,P.data()+8*i,8);
                hash=(hash+v)*0x9e3779b97f4a7c15ULL;
            }
            Row &r=dict[hash>>(64-11)];
            if(r.count!=loops||std::memcmp(r.key.data(),P.data(),4*cachebits)){
                std::memcpy(r.key.data(),P.data(),4*cachebits);
                r.count=loops;
                fill(r.result.data(),cachebits,P,loops);
                transform(r.result.data(),cachebits-1,bits-1);
            }
            std::memcpy(t,r.result.data(),r.result.size()*sizeof(U));return;
        }
        for(int s=0;s<2;s++){
            Map e=P;int h=smooth(e,4*(l-1),s);
            cachefill(t+(s<<(l-2)),l-1,e,loops+h);
        }
    }
};
inline U inner(U a,U b,U x,U y){
    // Modulus 2^31-1. Products and their sum fit in 63 unsigned bits.
    U64 v=U64(a)*x+U64(b)*y;
    U64 z=(v&p)+(v>>31);
    U q=U(z&p)+U(z>>31);
    return q>=p?q-p:q;
}

struct HalfFold{
    Unit gl[limit];int n=0,m=0,singles=0,total=0;
    int step[limit]{};
    std::map<U,ShapeData> shapes;
    const ShapeData*shape=nullptr;
    HalfCube base;
    std::array<U,1<<(limit-1)> extra;
    U* data=nullptr;
    void setup(const Plane &M){
        n=M.n;m=0;singles=0;
        U block[limit];
        for(int i=0;i<n;i++)block[i]=1u<<i;
        // Only join vertices across actual bigonal faces.
        for(int i=0;i<4*n;i++){
            int j=plus(M.edges[i],1);
            if(i/4==n-1||j/4==n-1||i>j||i/4==j/4||plus(M.edges[j],1)!=i)continue;
            require((i^M.edges[i])&1,"incompatible signs in a bigon");
            U join=block[i/4]|block[j/4];
            for(U t=join;t;t&=t-1)block[std::countr_zero(t)]=join;
        }
        U order[limit];
        for(int i=0;i<n;i++)if(std::countr_zero(block[i])==i)order[m++]=block[i];
        require(m>=2 && order[m-1]==(1u<<(n-1)),"distinguished vertex");
        std::swap(order[0],order[m-1]);
        std::sort(order+1,order+m,[](U a,U b){return std::popcount(a)<std::popcount(b);});
        Map ids{};U key=1,all=0;
        total=1;
        for(int i=0;i<m;i++){
            auto &g=gl[i];g.reset(order[i]);g.step=i?total:0;
            if(i)total*=g.len+1;
            require(!(all&order[i]),"overlap");
            all|=order[i];key=(key<<g.len)+1u;
            for(int j=0;j<g.len;j++)step[g.v[j]]=g.step;
            singles+=g.len==1;
            g.open(M.edges);g.attach(ids,i);
        }
        require(all+1==(1u<<n),"partition");
        auto &save=shapes[key];
        if(save.population.empty())save.build(gl+1,m-1);
        require(int(save.population.size())==total,"shape mismatch");
        shape=&save;
        Map comp{};
        for(int i=0;i<m;i++)for(int j=0;j<4;j++)
            comp[4*i+j]=ids[M.edges[gl[i].terminals[j]]];
        for(int i=0;i<4*m;i++)require(comp[i]!=i&&comp[comp[i]]==i,"bad reduced edges");
        const int local=singles-1;
        if(singles>=base.cachebits){
            base.cachefill(base.data.data(),m,comp,0);
            for(int j=0;j<(1<<(m-1));j+=1<<local)
                transform(base.data.data()+j,local,base.cachebits-1);
        }else if(singles>=bits){
            base.fill(base.data.data(),m,comp,0);
            for(int j=0;j<(1<<(m-1));j+=1<<local)
                transform(base.data.data()+j,local,bits-1);
        }else{
            require(singles==1,"first axis missing");
            for(int s=0;s<(1<<m);s++){
                auto R=comp;int a=0;
                for(int i=0;i<m;i++)a+=smooth(R,4*i,(s>>i)&1);
                require(a>0,"zero components");
                auto &v=base.data[s>>1];
                if(s&1)v=add(v,twice(power(delta,a-1)));
                else v=power(delta,a-1);
            }
        }
        U*src=base.data.data();U*dst=extra.data();
        for(int i=singles;i<m;i++){
            const auto &g=gl[i];
            int size=g.step;
            for(int j=0;j<(1<<(m-i-1));j++){
                const U *in=src+(2*size)*j;
                for(int a=0;a<=g.len;a++){
                    U x=g.weight[a][0],y=g.weight[a][1];
                    U *out=dst+(j*(g.len+1)+a)*size;
                    for(int z=0;z<size;z++)out[z]=inner(x,y,in[z],in[z+size]);
                }
            }
            std::swap(src,dst);
        }
        data=src;
    }
    int index(U mask)const{
        if(mask>>(n-1))mask^=(1u<<n)-1;
        int z=0;for(int i=1;i<m;i++)z+=gl[i].step*std::popcount(mask&gl[i].vertices);
        return z;
    }
    template<class Func> void expand(int idx,int i,U mask,Func &visit)const{
        if(i==0){visit(mask);return;}
        auto &g=gl[i];int x=idx/g.step;idx-=x*g.step;
        auto pass=[&](U z){if((mask|z)<(1u<<(n-1)))expand(idx,i-1,mask|z,visit);};
        g.assign(x,pass);
    }
};
}
~~~

### File half.cpp

~~~cpp
#include "fast.hpp"
#include "half.hpp"
#include <chrono>
#include <sstream>
#include <string>
#include <unordered_map>

using namespace shadow;
using namespace std;
struct Index{
    array<U,limit+1> unk{};
    array<unsigned char,65536> maybe{};
    unordered_map<U64,vector<int>> candidates;
    void insert(int n,U value,int target){
        require(value<p,"bad residue");
        for(int k=0;k<=n;k++){
            U q=rotate(value,(93+3*k-n)%31);
            if(n%2&&q)q=p-q;
            require(normalized(q,n,k)==value,"wrong scaling");
            if(!target){unk[k]=q;continue;}
            maybe[q&65535]=1;
            candidates[(U64(q)<<5)+k].push_back(target);
        }
    }
    void init(int n,const string &file){
        insert(n,1,0);
        ifstream f(file);int k;U q,v;
        int rows=0;string name,line;
        while(getline(f,line)){
            istringstream in(line);
            require(bool(in>>k>>name>>q>>v)&&k==++rows,"bad target row");
            if(k==11&&n!=10&&n!=11)continue;
            if(k>=12&&(n<13||n>15))continue;
            insert(n,q,k);
            if(v!=q)insert(n,v,-k);
        }
        require(f.eof()&&rows==13,"target file");
    }
};
static HalfFold fold;
static int choose[limit+1][limit+1];
static Index indexTable;
static Exclude palette;
static U64 counts[14][8]{};
int main(int argc,char**argv){
    ios::sync_with_stdio(false);cin.tie(nullptr);
    if(argc!=4)return 1;
    int n=stoi(argv[1]);
    require(n>=10 && n<=limit,"layer outside supported range");
    indexTable.init(n,argv[2]);palette.load(argv[2]);
    ofstream out(argv[3],ios::binary);require(bool(out),"cannot store shadow stream");
    for(int i=0;i<=limit;i++)for(int j=0;j<=i;j++)
        choose[i][j]=(!j || i==j)?1:choose[i-1][j-1]+choose[i-1][j];
    U64 packed=0;
    int size;string s;
    U64 maps=0,shadows=0;
    const U count=1u<<n;
    while(cin>>size>>s){
        require(size==n,"wrong layer");maps++;
        Plane M;if(!M.read(s,n))continue;
        shadows++;out<<size<<" "<<s<<'\n';
        fold.setup(M);
        packed+=fold.total;
        const Byte* wp=fold.shape->population.data();
        U *data=fold.data;
        for(int idx=0;idx<fold.total;idx++){
            U value=data[idx];
            if(!indexTable.maybe[value&65535])continue;
            int pop=wp[idx];
            auto it=indexTable.candidates.find((U64(value)<<5)+pop);
            if(it==indexTable.candidates.end())continue;
            // Count every original mask with the top bit zero. Select a canonical
            // order of the signs inside each maximal chain of bigons.
            U mult=1,mask=0;
            for(int j=1;j<fold.m;j++){
                const Unit &g=fold.gl[j];
                int r=(idx/g.step)%(g.len+1);
                mult*=choose[g.len][r];
                for(int a=0;a<r;a++)mask|=1u<<g.v[a];
            }
            require(mult>0,"empty orbit");
            require(mask<count/2&&pop==std::popcount(mask)&&fold.index(mask)==idx,"bad representative");
            int change[limit];
            for(int i=0;i<n;i++)change[i]=(mask>>i&1)?-fold.step[i]:fold.step[i];
            U hits=0;
            auto possible=[&](int x){return data[x]==indexTable.unk[wp[x]];};
            hits+=possible(idx);
            for(int i=0;i<n;i++){
                int a=i==n-1?fold.total-1-idx:idx+change[i];hits+=possible(a);
                for(int j=0;j<i;j++)hits+=possible(i==n-1?a-change[j]:a+change[j]);
            }
            for(auto k:it->second){
                auto &stats=counts[abs(k)];stats[0]+=mult;
                if(!hits)continue;
                stats[1]+=mult;
                int why=palette.filter(M.pd(mask),n,abs(k));
                if(why){stats[1+why]+=mult;continue;}
                stats[7]+=mult;
                cout<<"candidate "<<k<<" "<<shadows<<" "<<s<<" "<<mask<<" "<<hits<<" "<<mult;
                if(possible(idx))cout<<" 0";
                for(int i=0;i<n;i++){
                    int a=i==n-1?fold.total-1-idx:idx+change[i];
                    if(possible(a))cout<<" "<<(1u<<i);
                    for(int j=0;j<i;j++)if(possible(i==n-1?a-change[j]:a+change[j]))cout<<" "<<((1u<<i)|(1u<<j));
                }
                cout<<'\n';
            }
        }
    }
    out.close();
    require(cin.eof()&&!out.fail(),"stream error");
    for(int k=1;k<=13;k++){
        auto &c=counts[k];
        require(c[1]==accumulate(c+2,c+8,U64(0)),"incomplete filter counts");
        cout<<"target "<<k;for(auto v:c)cout<<" "<<v;cout<<'\n';
    }
    cout<<"totals "<<maps<<" "<<shadows<<" "<<shadows*count/2<<" "<<packed<<endl;
    return cout.good()?0:1;
}
~~~

</details>

<details>
<summary>Shortest-witness search at 19</summary>

### File choose.hpp

~~~cpp
#pragma once
#include "cube.hpp"
namespace shadow {
// In the two checkerboard graphs, group edges having the same endpoints.
// A shortest common diagram can be chosen with each group consecutive.
struct Choice{
    int n=0, bigons=0,groups=0,isolated=-1;
    U region[limit]{};
    bool get(const Plane&M){
        n=M.n;
        int face[4*limit];
        std::fill_n(face,4*n,-1);
        int m=0;
        for(int i=0;i<4*n;i++)if(face[i]<0){
            int y=i,count=0;
            do{face[y]=m;y=plus(M.edges[y],1);count++;}while(y!=i);
            bigons+=(count==2);m++;
        }
        require(m==n+2,"Euler count");
        U same[limit+2][limit+2]{};
        for(int v=0;v<n;v++)for(int h=0;h<2;h++){
            int a=face[4*v+h],b=face[4*v+h+2];require(a!=b,"loop");
            if(a>b)std::swap(a,b);
            same[a][b]|=1u<<v;
        }
        U used=0;
        for(int a=0;a<m;a++)for(int b=a+1;b<m;b++){
            U g=same[a][b];if(!(g&(g-1)))continue;
            require(!(used&g),"overlapping groups");
            region[groups++]=g;used|=g;
        }
        for(int i=0;i<n;i++)if(!(used>>i&1)){
            region[groups++]=1u<<i;
            isolated=i;
        }
        require(bigons<=n-groups||groups==1,"excess bigons");
        return groups==1||bigons==n-groups;
    }
    int change(int x)const{
        if(isolated<0)return x;
        return x==isolated?n-1:x==n-1?isolated:x;
    }
    std::string code(const std::string&s)const{
        if(isolated<0||isolated==n-1)return s;
        std::string t=s;
        for(int i=0;i<n;i++)for(int j=0;j<4;j++)
            t[5*change(i)+j]=char('a'+change(s[5*i+j]-'a'));
        return t;
    }
};
}
~~~

### File witness.hpp

~~~cpp
#pragma once
#include "cube.hpp"
namespace shadow {
// A second test for being twist reduced. Check actual common opposite
// faces at disconnected bigon strings. No sign assignment is used here.
struct FaceTest {
    U chains[limit]{};
    int single=-1;
    bool run(const Plane&M){
        const int n=M.n;
        int corner[4*limit]{};
        for(int i=0;i<n;i++)chains[i]=1u<<i;
        int mark=0;
        for(int i=4*n-1;i>=0;i--){
            if(corner[i])continue;
            ++mark;
            int q=i,h=0;
            do{
                corner[q]=mark;
                q=M.edges[plus(q,-1)];h++;
            }while(q!=i);
            if(h==2){
                int k=M.edges[plus(i,-1)];
                U mask=chains[i/4]|chains[k/4];require(i/4!=k/4,"monogon");
                for(U t=mask;t;t&=t-1)chains[std::countr_zero(t)]=mask;
            }
        }
        require(mark==n+2,"second Euler check");
        int first[(limit+3)*(limit+3)]{};
        for(int i=0;i<n;i++){
            if(std::popcount(chains[i])==1)single=i;
            for(int j=4*i;j<=4*i+1;j++){
                int a=corner[j],b=corner[j+2];
                int index=std::min(a,b)*(limit+3)+std::max(a,b);
                int &owner=first[index];
                if(owner&&chains[owner-1]!=chains[i])return false;
                owner=i+1;
            }
        }
        return true;
    }
};
}
~~~

### File least.cpp

~~~cpp
#include "fast.hpp"
#include "half.hpp"
#include "choose.hpp"
#include "witness.hpp"
#include <chrono>
#include <sstream>
#include <string>
#include <unordered_map>

using namespace shadow;
using namespace std;
struct Index{
    array<U,limit+1> unk{};
    array<unsigned char,65536> maybe{};
    unordered_map<U64,vector<int>> candidates;
    void insert(int n,U value,int target){
        require(value<p,"bad residue");
        for(int k=0;k<=n;k++){
            U q=rotate(value,(93+3*k-n)%31);
            if(n%2&&q)q=p-q;
            require(normalized(q,n,k)==value,"wrong scaling");
            if(!target){unk[k]=q;continue;}
            maybe[q&65535]=1;
            candidates[(U64(q)<<5)+k].push_back(target);
        }
    }
    void init(int n,const string &file){
        insert(n,1,0);
        ifstream f(file);int k;U q,v;
        int rows=0;string name,line;
        while(getline(f,line)){
            istringstream in(line);
            require(bool(in>>k>>name>>q>>v)&&k==++rows,"bad target row");
            if(k==11&&n!=10&&n!=11)continue;
            if(k>=12&&(n<13||n>15))continue;
            insert(n,q,k);
            if(v!=q)insert(n,v,-k);
        }
        require(f.eof()&&rows==13,"target file");
    }
};
static HalfFold fold;
static int choose[limit+1][limit+1];
static Index indexTable;
static Exclude palette;
static U64 counts[14][8]{};
int main(int argc,char**argv){
    ios::sync_with_stdio(false);cin.tie(nullptr);
    if(argc!=4)return 1;
    int n=stoi(argv[1]);
    require(n>=10 && n<=limit,"layer outside supported range");
    indexTable.init(n,argv[2]);palette.load(argv[2]);
    ofstream out(argv[3],ios::binary);require(bool(out),"cannot store shadow stream");
    for(int i=0;i<=limit;i++)for(int j=0;j<=i;j++)
        choose[i][j]=(!j || i==j)?1:choose[i-1][j-1]+choose[i-1][j];
    U64 packed=0,kept=0;
    int size;string s;
    U64 maps=0,shadows=0;
    const U count=1u<<n;
    while(cin>>size>>s){
        require(size==n,"wrong layer");maps++;
        Plane M;if(!M.read(s,n))continue;
        shadows++;out<<size<<" "<<s<<'\n';
        Choice R;
        bool keep=R.get(M);
        FaceTest witness;require(witness.run(M)==keep,"wrong flype decision");
        if(!keep)continue;
        require(R.isolated==witness.single,"wrong distinguished vertex");
        kept++;
        string relabelled=R.code(s);
        if(s!=relabelled)require(M.read(relabelled,n),"failed renumbering");
        fold.setup(M);
        if(R.isolated>=0){
            require(fold.m==R.groups,"incorrect group count");
            for(int j=0;j<R.groups;j++){
                U members=R.region[j];U test=0;
                for(U g=members;g;g&=g-1)test|=1u<<R.change(std::countr_zero(g));
                auto pos=std::find_if(fold.gl,fold.gl+fold.m,[&](const auto&v){return v.vertices==test;});
                require(pos!=fold.gl+fold.m,"incorrect chain");
            }
        }
        U64 local=0;
        for(int j=1;j<fold.m;j++)local+=fold.gl[j].len-1;
        require(local+fold.m==U(n),"size check");
        packed+=fold.total;
        const Byte* wp=fold.shape->population.data();
        U *data=fold.data;
        for(int idx=0;idx<fold.total;idx++){
            U value=data[idx];
            if(!indexTable.maybe[value&65535])continue;
            int pop=wp[idx];
            auto it=indexTable.candidates.find((U64(value)<<5)+pop);
            if(it==indexTable.candidates.end())continue;
            // Count every original mask with the top bit zero. Select a canonical
            // order of the signs inside each maximal chain of bigons.
            U mult=1,mask=0;
            for(int j=1;j<fold.m;j++){
                const Unit &g=fold.gl[j];
                int r=(idx/g.step)%(g.len+1);
                mult*=choose[g.len][r];
                for(int a=0;a<r;a++)mask|=1u<<g.v[a];
            }
            require(mult>0,"empty orbit");
            require(mask<count/2&&pop==std::popcount(mask)&&fold.index(mask)==idx,"bad representative");
            int change[limit]{};
            // A sign chain can be mixed on at most one end of a shortest
            // witness. An originally mixed one must be monochromatic at the
            // other end. This fixes the entire set of flips in the chain.
            U mixed[2]{};int r=0;
            for(int j=fold.singles;j<fold.m;j++){
                const U g=fold.gl[j].vertices, value=g&mask;
                if(value&&value!=g){
                    if(r>=2){++r;break;}
                    mixed[r++]=g;
                }
            }
            U hits=0,choices[4]{};int nc=0;
            auto possible=[&](int x){return data[x]==indexTable.unk[wp[x]];};
            auto test=[&](U m){
                int x=idx;
                for(U z=m;z;z&=z-1){
                    int i=std::countr_zero(z);
                    if(i==n-1)x=fold.total-1-x;
                    else x+=(mask>>i&1)?-fold.step[i]:fold.step[i];
                }
                return possible(x);
            };
            auto enumerate=[&](auto&& visit){
                for(int j=0;j<nc;j++){
                    U v=choices[j];
                    visit(v);
                    if(std::popcount(v)==1&&r==1){
                        U maskout=(count-1)^mixed[0];
                        for(U g=maskout;g;g&=g-1)visit(v|(g&-g));
                    }
                }
            };
            if(!r){
                for(int i=0;i<n;i++)change[i]=(mask>>i&1)?-fold.step[i]:fold.step[i];
                hits+=possible(idx);
                for(int i=0;i<n;i++){
                    int a=i==n-1?fold.total-1-idx:idx+change[i];hits+=possible(a);
                    for(int j=0;j<i;j++)hits+=possible(i==n-1?a-change[j]:a+change[j]);
                }
            }else if(r<=2){
                for(int j=0;j<(1<<r);j++){
                    U required=0;
                    for(int b=0;b<r;b++)required|=mixed[b]&((j>>b&1)?mask:~mask);
                    if(std::popcount(required)<=2)choices[nc++]=required;
                }
                if(nc){
                    enumerate([&](U t){hits+=test(t);});
                }
            }
            for(auto k:it->second){
                auto &stats=counts[abs(k)];stats[0]+=mult;
                if(!hits)continue;
                stats[1]+=mult;
                int why=palette.filter(M.pd(mask),n,abs(k));
                if(why){stats[1+why]+=mult;continue;}
                stats[7]+=mult;
                cout<<"candidate "<<k<<" "<<shadows<<" "<<relabelled<<" "<<mask<<" "<<hits<<" "<<mult;
                if(r){
                    enumerate([&](U t){if(test(t))cout<<" "<<t;});
                }else{
                    if(possible(idx))cout<<" 0";
                    for(int i=0;i<n;i++){
                        int a=i==n-1?fold.total-1-idx:idx+change[i];
                        if(possible(a))cout<<" "<<(1u<<i);
                        for(int j=0;j<i;j++)if(possible(i==n-1?a-change[j]:a+change[j]))cout<<" "<<((1u<<i)|(1u<<j));
                    }
                }
                cout<<'\n';
            }
        }
    }
    out.close();
    require(cin.eof()&&!out.fail(),"stream error");
    for(int k=1;k<=13;k++){
        auto &c=counts[k];
        require(c[1]==accumulate(c+2,c+8,U64(0)),"incomplete filter counts");
        cout<<"target "<<k;for(auto v:c)cout<<" "<<v;cout<<'\n';
    }
    cout<<"totals "<<maps<<" "<<shadows<<" "<<kept*count/2<<" "<<packed<<" "<<kept<<endl;
    return cout.good()?0:1;
}
~~~

</details>

<details>
<summary>Cross-checks for the small samples</summary>

### File raw19.cpp

~~~cpp
#include "colour.hpp"
#include "witness.hpp"
#include <chrono>
#include <sstream>
#include <string>
#include <unordered_map>

using namespace shadow;
using namespace std;
struct Index{
    array<U,limit+1> unk{};
    array<unsigned char,65536> maybe{};
    unordered_map<U64,vector<int>> candidates;
    void insert(int n,U value,int target){
        require(value<p,"bad residue");
        for(int k=0;k<=n;k++){
            U q=rotate(value,(93+3*k-n)%31);
            if(n%2&&q)q=p-q;
            require(normalized(q,n,k)==value,"wrong scaling");
            if(!target){unk[k]=q;continue;}
            maybe[q&65535]=1;
            candidates[(U64(q)<<5)+k].push_back(target);
        }
    }
    void init(int n,const string &file){
        insert(n,1,0);
        ifstream f(file);int k;U q,v;
        int rows=0;string name,line;
        while(getline(f,line)){
            istringstream in(line);
            require(bool(in>>k>>name>>q>>v)&&k==++rows,"bad target row");
            if(k==11&&n!=10&&n!=11)continue;
            if(k>=12&&(n<13||n>15))continue;
            insert(n,q,k);
            if(v!=q)insert(n,v,-k);
        }
        require(f.eof()&&rows==13,"target file");
    }
};
static Cube cube;
static Index indexTable;
static Exclude palette;
static U64 counts[14][8]{};
int main(int argc,char**argv){
    ios::sync_with_stdio(false);cin.tie(nullptr);
    if(argc!=4)return 1;
    int n=stoi(argv[1]);
    require(n>=10 && n<=limit,"layer outside supported range");
    indexTable.init(n,argv[2]);palette.load(argv[2]);
    ofstream out(argv[3],ios::binary);require(bool(out),"cannot store shadow stream");
    int size;string s;
    U64 maps=0,shadows=0,kept=0;
    const U count=1u<<n;
    while(cin>>size>>s){
        require(size==n,"wrong layer");maps++;
        Plane M;if(!M.read(s,n))continue;
        shadows++;out<<size<<" "<<s<<'\n';
        FaceTest f;if(!f.run(M))continue;
        ++kept;
        if(f.single>=0&&f.single!=n-1){
            auto remap=[&](int h){return h==f.single?n-1:h==n-1?f.single:h;};
            string t=s;
            for(int i=0;i<n;i++)for(int j=0;j<4;j++)
                t[5*i+j]=char(97+remap(s[5*remap(i)+j]-97));
            s=t;require(M.read(s,n),"relabel");
        }
        // Removing the distinguished crossing may split a chain. Recover
        // the remaining two-ended chains directly from repeated neighbours.
        U link[limit]{};
        for(int i=0;i<n;i++)link[i]=1u<<i;
        for(int i=0;i<n-1;i++)for(int b=0;b<4;b++){
            auto v=M.edges[4*i+b]/4;
            if(v==n-1||v==i||M.edges[4*i+(b+1)%4]/4!=v)continue;
            U q=link[i]|link[v];for(int j=0;j<n;j++)if(q>>j&1)link[j]=q;
        }
        vector<U> pieces;
        for(int i=0;i<n-1;i++)if(i==countr_zero(link[i])&&popcount(link[i])>1)pieces.push_back(link[i]);
        cube.evaluate(M);
        for(U m=0;m<count/2;m++){
            U v=cube.data[m];
            if(!indexTable.maybe[v&65535])continue;
            auto it=indexTable.candidates.find((U64(v)<<5)+popcount(m));
            if(it==indexTable.candidates.end())continue;
            auto possible=[&](U x){
                if(x>=count/2)x^=count-1;
                if(cube.data[x]!=indexTable.unk[popcount(x)])return false;
                for(auto q:pieces)if((m&q)&&(m&q)!=q&&(x&q)&&(x&q)!=q)return false;
                return true;
            };
            U hits=possible(m);
            for(int i=0;i<n;i++){
                U a=m^(1u<<i);hits+=possible(a);
                for(int j=i+1;j<n;j++)hits+=possible(a^(1u<<j));
            }
            for(auto k:it->second){
                auto &stats=counts[abs(k)];stats[0]++;
                if(!hits)continue;
                stats[1]++;
                int why=palette.filter(M.pd(m),n,abs(k));
                if(why){stats[1+why]++;continue;}
                // Keep all survivors, with no deduplication or assumed knot recognition.
                stats[7]++;
                cout<<"candidate "<<k<<" "<<shadows<<" "<<s<<" "<<m<<" "<<hits;
                if(possible(m))cout<<" 0";
                for(int i=0;i<n;i++){
                    U a=m^(1u<<i);
                    if(possible(a))cout<<" "<<(1u<<i);
                    for(int j=i+1;j<n;j++)if(possible(a^(1u<<j)))cout<<" "<<((1u<<i)|(1u<<j));
                }
                cout<<'\n';
            }
        }
    }
    out.close();
    require(cin.eof()&&!out.fail(),"stream error");
    for(int k=1;k<=13;k++){
        auto &c=counts[k];
        require(c[1]==accumulate(c+2,c+8,U64(0)),"incomplete filter counts");
        cout<<"target "<<k;for(auto v:c)cout<<" "<<v;cout<<'\n';
    }
    cout<<"totals "<<maps<<" "<<shadows<<" "<<kept*count/2<<" "<<kept<<endl;
    return cout.good()?0:1;
}
~~~

### File cross.cpp

~~~cpp
#include "half.hpp"
#include <chrono>
using namespace std;
using namespace shadow;
static Cube plain;static HalfFold f;
int main(int argc,char**argv){
    string s;int n,mode=argc>1?stoi(argv[1]):0;
    U64 maps=0,count=0,masks=0,compact=0;U checksum=0;
    auto t=chrono::steady_clock::now();
    while(cin>>n>>s){
        ++maps;
        Plane M;if(!M.read(s,n))continue;
        count++;masks+=1u<<n;
        if(mode<=1)plain.evaluate(M);
        if(mode!=1){f.setup(M);compact+=f.total;}
        if(!mode){
            for(U i=0;i<(1u<<n);i++){
                int j=f.index(i);
                U q=(i>>(n-1))?(i^((1u<<n)-1)):i;
                require(f.data[j]==plain.data[q]&&std::popcount(q)==f.shape->population[j],"discrepant mask");
            }
            vector<int>seen(1u<<(n-1),0);
            for(int i=0;i<f.total;i++){
                auto visit=[&](U q){require(f.index(q)==i&&!seen[q],"bad expansion");seen[q]++;};
                f.expand(i,f.m-1,0,visit);
            }
            require(std::accumulate(seen.begin(),seen.end(),U64(0))==seen.size(),"missing mask");
        }
        int z=(count*4294967291u)&((1u<<n)-1);
        checksum=checksum*117+((mode==1)?plain.data[z]:f.data[f.index(z)]);
    }
    cout<<maps<<" shadows "<<count<<" masks "<<masks<<" compressed "<<compact<<" checksum "<<checksum<<" seconds "<<chrono::duration<double>(chrono::steady_clock::now()-t).count()<<endl;
}
~~~

### File colour_compare.cpp

~~~cpp
#include "fast.hpp"
#include <iostream>
#include <string>
#include <random>
using namespace shadow;
int main(int argc,char**argv){
    require(argc==2,"targets required");
    Exclude E;E.load(argv[1]);
    std::mt19937 rng(29381);
    int n,seen=0,tests=0;std::string s;
    while(std::cin>>n>>s){
        Plane M;if(!M.read(s,n))continue;
        seen++;
        for(U bits:{0u,U((1u<<n)-1),U(rng()&((1u<<n)-1)),U(rng()&((1u<<n)-1))}){
            Relations R;R.setup(M.pd(bits),n);
            Program prog(R);
            for(const auto& group:E.sets){
                int value=Solver{group,R}.run(2500);
                require(value>0,"constant colouring");
                for(int cap:{1,2,7,27,60,2500})
                    require(FastSolver{group,prog}.run(cap)==std::min(cap,value),"colour discrepancy");
                ++tests;
            }
        }
    }
    require(seen>0,"empty test");
    std::cout<<seen<<" shadows "<<tests<<" trials"<<std::endl;
}
~~~

</details>
