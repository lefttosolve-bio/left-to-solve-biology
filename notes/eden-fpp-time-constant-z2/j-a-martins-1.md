# A terminal-window refinement for exponential first-passage percolation on ℤ²

**Result.** For independent mean-one exponential passage times on the undirected nearest-neighbor bonds of the square lattice, the axial time constant satisfies **μ(e₁) ≥ 0.3843340577**. The increase over the rounded lower endpoint 0.3843339737 in [Standrik’s pinned supplement](https://github.com/astandrik/eden-fpp-lean/blob/fd00196a80c774dca98157cc0abf645d2a794d41/axial-proof.md) is 0.0000000840. This is a small numerical refinement of an existing certificate, not a new comparison theorem or a determination of the exact constant.

## What changes

At rate c = 13,728,493 / 10⁷, the [original ten integer tables](https://github.com/astandrik/eden-fpp-lean/blob/fd00196a80c774dca98157cc0abf645d2a794d41/runs/lower-scalar.log) failed two terminal tests. The largest equal- and unequal-maximum residuals were +4,156 and +738. This is a failure of that witness, not a proof that the rate is infeasible.

Keep q = 59/100, all eight tables for widths 6–9, and the original proposal schedule. Regenerate all four signed envelopes at the lower rate c. Starting from the quantized width-10 pair, perform **65 further search iterations** at c, with negative clip 2.4 × 10⁻⁷, floor −0.00018, gain 0.69, momentum 0.40 and final four steps at momentum 0.10. Quantize again at scale 10¹⁰. Floating point only proposes the pair; all acceptance tests use the original outward-rounded integer scan.

| Width | Equal cases | Unequal finite cases | Max. equal | Max. unequal |
|---:|---:|---:|---:|---:|
| 6 | 33,011,369 | 35,135,451 | 115,249,152 | 76,672,135 |
| 7 | 22,075,201 | 21,486,536 | 19,322,818 | 9,511,120 |
| 8 | 7,343,321 | 19,334,865 | 2,065,863 | 1,226,156 |
| 9 | 8,192,761 | 23,673,734 | 283,466 | 24,164 |
| 10 | 3,899,059 | 12,863,851 | **−653** | **−537** |

Positive intermediate residuals are passed to the next width. The final infinite-gap bound uses T = −5,368,921 and h = 221,413. Its cleared numerator T·100¹³ + 2h·59¹⁴ equals −534149507556889969844883415397414; the ceiling after division by 41·100¹³ is **−130,280**. The five lower coefficients are 3,174,609,244, −1,000,000,015, −99,999,998, −48,000,002 and −221,413. Their width-weighted sum is 10,813,441,227 > 0.

## Why this suffices

By the [five-window comparison and tail argument](https://github.com/astandrik/eden-fpp-lean/blob/fd00196a80c774dca98157cc0abf645d2a794d41/evidence/eden-fpp-time-constant-z2/astandrik-8/README.md), the positive sum ensures a positive potential V on the cyclic covering chain. The three nonpositive terminal bounds imply 2(L−c)V ≤ 0, where L is its generator. The stopped exponential supermartingale and the covering comparison then give E[exp(−cTₙ)] ≤ qⁿ for passage to the line x = n. Every path to ne₁ must cross that line. For b < −log(q)/c, the probability of reaching ne₁ by time bn is at most (q exp(cb))ⁿ, which is summable. Borel–Cantelli gives μ(e₁) ≥ −log(q)/c. Using 32 positive terms of 2 atanh(41/159) and rounding down yields the stated endpoint.

## Replay

The source is Anton Standrik’s Apache-2.0 [program](https://github.com/astandrik/eden-fpp-lean/blob/fd00196a80c774dca98157cc0abf645d2a794d41/evidence/eden-fpp-time-constant-z2/astandrik-8/run.py), originally [Left to Solve PR #451](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/451), including its upstream credits. Only the final proposal schedule changes; all audit formulae and upper-bound code are unmodified. Save the diff below as `refine.patch` or use the accompanying file. In a clean directory, with Python 3.12 and NumPy installed, run:

```sh
set -eu
curl -fsSL 'https://raw.githubusercontent.com/astandrik/eden-fpp-lean/fd00196a80c774dca98157cc0abf645d2a794d41/evidence/eden-fpp-time-constant-z2/astandrik-8/run.py' -o run.py
echo 'a72e1b4541c78cc3bde53c35f1aa073b62c8837ab5a7ebc995b28b321b9c499d  run.py' | sha256sum -c -
patch -p1 < refine.patch
echo 'a2222ba085f3ba2df27b62279e50dc0ecb886e73c8fa68c29bee422d102dd62f  run.py' | sha256sum -c -
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 -I run.py
```

The local replay used Python 3.12.16 and NumPy 2.3.5, with the original routines instrumented to record intermediate results. The challenge specifies NumPy 2.2.6. A different floating-point proposal is acceptable only if it passes every integer test. This is a local verification, not an independent implementation, a formal proof of the scanner, or an official review. The log excerpt records all ten hashes, with the last two given here for comparison:

```text
g10  e36d265ef19087891edef57c47e77c3c7dc0e69783dae7dda7d485bd00114199
f10  55ce4a337797c399dc766a89d496ccde71dab8caea99304dbc8b28ace1d6f093
```

```diff
--- a/run.py
+++ b/run.py
@@ -3571,7 +3571,7 @@
     return integers(a),integers(b)
 
 def lower_bound():
-    global RATE
+    global RATE, TEST_RATE
     RATE=SEARCH_RATE
     g,f=fine()
     print("six-row proposal",monotonic()-start_time,resource.getrusage(0).ru_maxrss,flush=True)
@@ -3619,10 +3619,16 @@
     RATE=TEST_RATE
     last=fifth()
     minima=[int(g[g>0].min())]+[min(0,int(v.min())) for v in (h,k,x)]
-    del g,f,h,j,k,t,x,y
     depth(3,10)
     ra,rb,_=find(a/SCALE_LO,b/SCALE_LO,[RATE*10000]*56,
                  9e-7,-.00018,forcing=last)
+    a,b=integers(ra),integers(rb)
+    RATE=TEST_RATE=13728493
+    last=fifth()
+    del g,f,h,j,k,t,x,y
+    depth(3,10)
+    ra,rb,_=find(a/SCALE_LO,b/SCALE_LO,[RATE*10000]*65,
+                 2.4e-7,-.00018,forcing=last)
     a,b=integers(ra),integers(rb)
     minima.append(min(0,int(a.min())))
     dyadic=sum((1<<j)*v for j,v in enumerate(minima))
```

## Exact replay excerpt

```text
Local scan excerpt | Python 3.12.16, NumPy 2.3.5 | instrumented replay
The elapsed time on the R10 line includes earlier exploratory trials.

Final-rate transfers (widths 6 to 9) and the successful width-10 refinement:
equal maxima 33011369 worst 115249152
unequal maxima 35135451 worst 76672135 scaled tail 1003209127
SHA256 g,f 0ed986c3db6110229bda120c446c3983c4615b619ce4eed20a32d919c437c33c d1215da72a4e9cdb0219954f5d3fd8b36554a42b440cdd0c5c0a69ff0b7b5d79
minimum 3174609244 valid 2685817 positive 974345 max 115249152
equal maxima 22075201 worst 19322818
unequal maxima 21486536 worst 9511120 scaled tail -1599957819
SHA256 g,f e5493d0d008f453c20eb8d0fdfd6146996aff195fc8167a65d022770893319ef ada54c04146620a7a04e1c4669e3ccdaee77f880ce92824f90eec685b0ebce1d
minimum -1000000015 valid 1288991 positive 495007 max 19322818
equal maxima 7343321 worst 2065863
unequal maxima 19334865 worst 1226156 scaled tail -841766882
SHA256 g,f d670897dd12029193ad5b025c17cb8e3ffd428bc480f33fbd7f9e44fea75ee1a 26e86628a532870d09bf42c26e6d000977d6bbc3d07a7d426ab3eaf68c61500a
minimum -99999998 valid 1690981 positive 416092 max 2065863
equal maxima 8192761 worst 283466
unequal maxima 23673734 worst 24164 scaled tail -686787590
SHA256 g,f 36204a47a4cafc401a2d50834e1a7d19e1c65df0c6d1db401e004925b5347395 574138095ba8145c28775306b4188b983cd058aa638d3e068c67c7eace991af3
minimum -48000002 valid 989527 positive 1186 max 283466
search 3 50 5.5 s 1.90084392670542e-10 -2.1923631720710546e-05 -2.1923631720710546e-05
search 3 64 7.0 s -7.1549948188476264e-09 -2.213072730228305e-05 -2.213072730228305e-05
equal maxima 3899059 worst -653
unequal maxima 12863851 worst -537 scaled tail -5368921
SHA256 g,f e36d265ef19087891edef57c47e77c3c7dc0e69783dae7dda7d485bd00114199 55ce4a337797c399dc766a89d496ccde71dab8caea99304dbc8b28ace1d6f093
signed tail test -534149507556889969844883415397414 negative allowance 221413
R10 13728493 (-653, -537, -130280) mins [3174609244, -1000000015, -99999998, -48000002, -221413] margins 387066598 10813441227 508.954646743 peak 1211896

Strict terminal audit with the same witness:
equal maxima 3899059 worst -653
unequal maxima 12863851 worst -537 scaled tail -5368921
SHA256 g,f e36d265ef19087891edef57c47e77c3c7dc0e69783dae7dda7d485bd00114199 55ce4a337797c399dc766a89d496ccde71dab8caea99304dbc8b28ace1d6f093
signed tail test -534149507556889969844883415397414 negative allowance 221413
Strict 93 3843340577/10000000000

```

---

## Four-advance regeneration in the 13-residue comparison

For i.i.d. Exp(1) bond times on the undirected square lattice, the **same 13-residue policy** gives, conditional on its published ninth-sweep integer certificate,

$$
\mu(e_1) \le \frac{983429442953}{2261000000000}
=0.4349533139995577178\ldots .
$$

This saves $1/2261000000000$ (about $4.42\cdot 10^{-13}$) over $0.434953314$. It does not change the nine-digit display and does not determine the exact constant. The point is the analytic conversion of local slack into a uniform gain, not the numerical size of that gain.

### Inputs and provenance

The comparison and prices are Anton Standrik’s, with [upstream credits](https://github.com/astandrik/eden-fpp-lean/blob/fd00196a80c774dca98157cc0abf645d2a794d41/SOURCES.md). See the [policy description](https://github.com/astandrik/eden-fpp-lean/blob/fd00196a80c774dca98157cc0abf645d2a794d41/evidence/eden-fpp-time-constant-z2/astandrik-9/README.md), [common-frame lemma](https://github.com/astandrik/eden-fpp-lean/blob/fd00196a80c774dca98157cc0abf645d2a794d41/PLANE.md), [scalar verifier](https://github.com/astandrik/eden-fpp-lean/blob/fd00196a80c774dca98157cc0abf645d2a794d41/extensions/wide/wide_scalar.cpp), and [scalar log](https://github.com/astandrik/eden-fpp-lean/blob/fd00196a80c774dca98157cc0abf645d2a794d41/runs/new-scalar.log). The solver agrees byte for byte with [candidate 6163](https://github.com/astandrik/left-to-solve-biology/blob/c2543bc19aeba5104256a92929b5cdf5a74b3951/evidence/eden-fpp-time-constant-z2/astandrik-9/run.py). [Desk 6884](https://lefttosolve.com/api/desk/board?problem=eden-fpp-time-constant-z2&since=6883) reports an independent replay of the original endpoint, not of this deduction. We did not rerun the large graph.

Let $Z_i$ be the retained state immediately after $i$ advances from the five-site seed $s_*$, and $Y_i$ the time from $Z_i$ to the next advance. The ninth unshifted sweep satisfies
$$
E[S Y_i+V(Z_{i+1})\mid Z_i=s]\le W(s),\qquad W(s)-V(s)\le B
$$
on the post-advance states and the seed, where $S=10^9$ and $B=434953314$. The seed is ordinary word 13448350 with mask 0. Its paired prices before centering are $V(s_*)=932917161$, $W(s_*)=1367870430$. Hence
$$
B-(W(s_*)-V(s_*))=45.
$$
This uses the two values at the **same state**, not an extremum of one price minus an unrelated extremum of the other.

### Uniform regeneration probability

At any post-advance time there is exactly one occupied lag-zero row: advancing creates one new leader and shifts all other labels back. Optional positions never add a lag-zero source. Count all active labels, including present optional positions. At stage $j=0,1,2,3$ require a unique leading row and every off-row label at lag at least $j+1$. Stage zero holds initially. Work up to a common row rotation or reflection.

The east arrow from the leader has rate one. Call an internal arrow dangerous if it adds any off-row site of lag at most $j$. For any state satisfying the stage invariant, its source must be:

* in the same off-row at lag $j+1$, pointing east: at most 12 arrows; or
* in the leader row at one of the lags $0,\ldots,j$, pointing vertically: at most $2(j+1)$ arrows.

Indeed, an off-row source at a smaller lag is absent, westward steps increase lag, and vertical steps preserve lag. Count arrows, not target labels. The count includes fills of absent optional positions. Each label supplies at most one arrow per direction. The policy may suppress some of them.

A harmless internal ring leaves the stage invariant: after a common change of frame, the successor is a subset of the old active labels together with the arrow target. No ordinary or optional record is recreated without support; phases O and G keep the unique leader. A leader advance shifts prior lags by one and creates the next unique leader on that same row, so success yields the next stage invariant.

For clarity, the rates of harmless and dangerous rings may both change after a harmless ring. Let $p_j=1/(15+2j)$. With $h$ harmless and $b\le 12+2(j+1)$ dangerous arrows, the probability of advancing before a dangerous ring is at least
$$
\frac{1+h p_j}{1+h+b}\ge p_j.
$$
This is induction in the finite order of internal moves, not an independence assumption: ordinary moves go to earlier batches and a fill increases the mask within the word. At states with no harmless successor the same inequality starts the induction. Each successful stage therefore has the stated conditional probability given the entire past.

After four successes every off-row label would have lag at least 5, while even optional labels have lag at most 4. In G, with all other rows empty, the leader is encoded by digit 5 and restored to lags 0 through 4. These exhaust its row; no present optional bit remains. Thus the resulting state is exactly $s_*$. Consequently, for every $i\ge0$,
$$
\Pr(Z_{i+4}=s_*\mid \mathcal F_i)\ge p_0p_1p_2p_3=\frac1{101745}.
$$

### Averaging the slack

For $n\ge4$, summing the paired-price inequality and taking expectations gives
$$
S\,E\!\sum_{i=0}^{n-1} Y_i
\le nB+\max V-\min V-45\sum_{i=0}^{n-1}\Pr(Z_i=s_*)
\le nB+\max V-\min V-\frac{45(n-4)}{101745}.
$$
Four-advance windows may overlap; only linearity of expectation is used. There is **no factor of four** to divide out. Apply the upstream reflected-block argument: four startup steps, $n$ further advances, repeat in independently reflected blocks and return vertically at sublinear expected cost for fixed $n$. Sending the number of blocks and then $n$ to infinity proves the displayed bound.

### Scope of verification

The companion checker enumerates every possible source-direction pair of the maximal allowed stage geometry, checks the finite hazard bound and exact arithmetic, and optionally checks the pinned scalar log. It does not independently certify the upstream finite graph or its prices. At the time of this check, the strongest public upper endpoint located was the 13-residue result above. No priority claim is made. The nearby figure $0.434953229$ in the policy log is a **lower** bound for that restricted policy, not a better upper bound for the lattice.


Save the following as `check_regeneration.py` and run `python3 -I check_regeneration.py`.

```python
"""Local verification of the regeneration deduction; no network or full graph."""
from decimal import Decimal
from fractions import Fraction
from hashlib import sha256
from pathlib import Path
import sys


def require(cond):
    if not cond:
        raise ValueError("regeneration audit failed")


def stage_arrows(j):
    # The source set dominates every admissible active-label set at this stage.
    active = {(i, r) for i in range(5) for r in range(13)
              if not r or i >= j + 1}
    bad = set()
    win = set()
    for i, r in active:
        for di, dr in ((-1, 0), (1, 0), (0, 1), (0, -1)):
            lag, row = i + di, (r + dr) % 13
            if lag == -1:
                win.add((i, r, di, dr))
            elif row and lag <= j:
                bad.add((i, r, di, dr))
            elif lag <= 4:
                require(row == 0 or lag >= j + 1)
    require(win == {(0, 0, -1, 0)})
    expected = {(j + 1, r, -1, 0) for r in range(1, 13)}
    expected |= {(i, 0, 0, dr) for i in range(j+1) for dr in (-1, 1)}
    require(bad == expected)
    after = {(0, 0)} | {(i+1, r) for i, r in active if i+1 <= 4}
    require(all(r == 0 or i >= j + 2 for i, r in after))
    if j == 3:
        require(after == {(i, 0) for i in range(5)})
    p = Fraction(1, len(bad) + 1)
    # At most 4 arrows per label, on at most 65 labels.
    for b in range(len(bad)+1):
        for h in range(4*65 + 1):
            require((1+h*p)/(1+h+b) >= p)
    return p


def check_log(path):
    raw = Path(path).read_bytes()
    require(sha256(raw).hexdigest() ==
            "0bac6bf9827cd38e81735cce44e09bb98452c177733d84362f3ea87269ff42a1")
    rows = raw.decode("ascii").splitlines()
    row, = [r for r in rows if r.startswith("sweep=9 ")]
    fields = dict(x.split("=", 1) for x in row.split())
    require(fields["relax"] == "0")
    require(any(" seed=13448350 " in r for r in rows))
    require(any("OK scale=1000000000 " in r for r in rows))
    return tuple(int(fields[k]) for k in ("B", "V_seed", "W_seed"))


def main():
    S = 10**9
    B, V, W = (434953314, 932917161, 1367870430)
    if len(sys.argv) > 1:
        require(check_log(sys.argv[1]) == (B, V, W))
        print("pinned log: PASS")
    p = Fraction(1)
    for j in range(4):
        q = stage_arrows(j)
        print("stage", j, "probability lower bound", q)
        p *= q
    require(p == Fraction(1, 101745))
    deficit = B - (W - V)
    require(deficit == 45)
    bound = (B - deficit * p) / S
    gain = Fraction(B, S) - bound
    require(gain == Fraction(1, 2261000000000))
    require(bound == Fraction(983429442953, 2261000000000))
    print("gain", gain, "bound", bound, Decimal(bound.numerator) / Decimal(bound.denominator))
    print("PASS (conditional on published prices)")


if __name__ == "__main__":
    main()

```
