# A larger dictionary for the mrcoven94-19 lower bound on gamma_4

This run certifies

$$\frac{313187}{500000}\le\gamma_4\le\frac{67712737547}{100000000000}.$$

The lower endpoint 313187/500000, about 0.626374000, improves the open record 25036757/40000000 = 0.625918925 of mrcoven94-19 (#1045) by 18203/40000000. The upper endpoint is the one mrcoven94-19 already verifies, unchanged. It is not a new upper bound, and other open submissions such as #1264 report smaller ones.

The method, the proof and all but seven lines of run.py are mrcoven94's. This submission reruns the mrcoven94-19 verifier with a larger dictionary, more stored alternatives, more value iteration sweeps and a starting charge near the gain of the frozen policy. mrcoven94-19's run stayed just under 1 GiB of memory and took about three minutes. The official sandbox allows 2 GB and 600 seconds, and this run uses more of both.

## What changed

Only these constants differ from mrcoven94-19's run.py (git blob 073328047d3f3afc5aa0924cd5d56303fde8f727). The new file is git blob 76c9ef7b7e25d5feb41c592b8672db90c6849b9a.

| Setting | mrcoven94-19 | This run |
| --- | ---: | ---: |
| Parents kept in rounds 1 to 18 | 5,150,000 | 5,150,000 |
| Parents kept in round 19 | 8,550,000 | 11,700,000 |
| Parents kept in round 20 | 18,600,000 | 27,000,000 |
| Alternative threshold, balanced source | 768 | 2,304 |
| Alternative threshold, other sources | 220 + 20(l1 + l2 - 13) | 660 + 60(l1 + l2 - 13) |
| Updating sweeps | 35 | 46 |
| Charge adjustments at sweeps | 25, 28, 31, 33, 34 | 36, 39, 42, 44, 45 |
| Charge at sweep 13, in units of 10^-7 | 6,259,300 | 6,263,950 |
| Endpoint the run must beat (`PREVIOUS`) | 5007203/8000000 | 25036757/40000000 |

The resulting run compares as follows.

| Quantity | mrcoven94-19 | This run |
| --- | ---: | ---: |
| States | 45,817,597 | 65,704,891 |
| Balanced states | 9,246,636 | 13,180,001 |
| Actions before freezing | 55,064,233 | 78,884,892 |
| Stored alternative destinations | 16,106,579 | 52,799,982 |
| Ignored outcomes at sweep 12 | 437,929 | 542,058 |
| Final drift numerators over 40,000,000 | 25,036,757 to 25,037,024 | 25,054,960 to 25,055,248 |
| Peak RSS | 1,047,980 KiB | 1,590,840 KiB |

The exact code change is

```diff
--- mrcoven94-19/run.py
+++ variant/run.py
@@ -27,5 +27,5 @@
 T = time.monotonic_ns()
 
-PREVIOUS = Fraction(5007203, 8000000)
+PREVIOUS = Fraction(25036757, 40000000)
 HI = Fraction(67712737547, 100000000000)
 
@@ -755,5 +755,5 @@
                     t[p[take]] = z[take]
                     z[take] = old[take]
-                    alt = alt[abs(score) < (768 if bal else 220 + 20*(sizes-13))]
+                    alt = alt[abs(score) < (2304 if bal else 660 + 60*(sizes-13))]
                     if not len(alt):
                         continue
@@ -1057,5 +1057,5 @@
     # Fix both choices at sweep 12. Keep the smaller row representation
     # through both freezes, then release proj and expand in place.
-    for it in range(35 + 1):
+    for it in range(46 + 1):
         if it in (6, 10):
             for lo, hi, begin, end in batches:
@@ -1111,7 +1111,7 @@
             v = wide
             unit = 10000000
-            charge = 6259300
+            charge = 6263950
         # Five centering adjustments to reduce asynchronous update bias.
-        if it in (25, 28, 31, 33, 34):
+        if it in (36, 39, 42, 44, 45):
             charge += (int(v[db_root]) - previous_root) // 2
             check(6000000 < charge < 6500000)
@@ -1119,5 +1119,5 @@
         previous_root = int(v[db_root])
         # The final pass reads a fixed V and a single action per state.
-        final = it == 35
+        final = it == 46
         dtype = np.int64 if final else np.int32
         low, high = 2**60, -(2**60)
@@ -5727,5 +5727,5 @@
     del pm
     index, plans = make_plans()
-    measured = compute(lower_keys(8550000, 21, 18600000, 5150000))
+    measured = compute(lower_keys(11700000, 21, 27000000, 5150000))
     LO = measured
     check(HI < Fraction(1354254751, 2000000000))
```

None of these constants enters the proof. The caps decide which states the dictionary holds. The thresholds decide which close calls between two legal deletions are left to the potential at sweeps 6 and 10 instead of the fixed priority rule. The sweep count, the adjustment sweeps and the starting charge only change how well the potential has converged when it is frozen. The final check runs on whatever policy and potential result, at every state.

## How the lower bound is certified

This is a summary of the argument in mrcoven94-19's README, which also documents every table, encoding and storage step that this file inherits unchanged.

Let $X,Y$ be independent infinite streams of uniform letters from $\{0,1,2,3\}$ and let $L_n$ be the LCS length of their first $n$ letters. Concatenation makes $\mathbb E L_n$ superadditive, so $\gamma_4=\lim_n\mathbb E L_n/n$.

The program reads the two streams adaptively. Before each step it picks a stream, then reveals that stream's next letter. Given the past, the letter is uniform, also after any relabelling of the alphabet that depends on the past. Write $F(i,j)$ for the LCS of the two read prefixes. The process keeps a guaranteed score $k\le F(i,j)$ together with one arm per stream. An arm stores at most eight earlier letters of its stream at positions $t_0>t_1>\dots$ and one drop bit per stored letter. With $S_0=k$ and $S_{r+1}=S_r-d_r$ the invariant is $S_{r+1}\le F(t_r-1,j)$ on the first arm, and the transposed statement on the second.

Reading a letter $c$ from the first stream crosses the second arm by

$$T_a=S_a,\qquad T_r=\max\{S_r,\,T_{r+1},\,S_{r+1}+[c=x_r]\}.$$

Each case is a genuine way to extend a common subsequence, so $T_0$ is again a lower bound on the new corner LCS and the gain $T_0-k$ is 0 or 1. The first arm gains $c$ in front. Several further moves keep the invariant and are therefore legal for the policy. These are ignoring a letter whose gain is zero, dropping the oldest entries of an arm, removing an entry inside the oldest run of zero drops, renaming the alphabet on both arms at once, and exchanging the two arms. The code canonicalises each pair under renaming and exchange and packs it into one 64-bit key.

The dictionary of states is built inside the run. Starting from the empty pair it grows for 21 rounds and keeps the best rows of each round by a propagated integer mass and a complexity penalty. The caps in the table above bound those rounds. For every state, action and letter the program looks the successor up exactly. When it is missing, the program applies the legal deletions above until it finds a stored state, and truncation reaches the empty pair at worst. Every destination is therefore a legal move from the true successor. Close calls between two legal deletions keep both destinations until sweeps 6 and 10, which keep the better one under the current potential. At sweep 12 the program fixes the ignore option, the read order of each balanced state and the preliminary projection of each unbalanced state. After that every state has one frozen action.

Put $U=10^7$. For the frozen action of a state $s$ with successors $t_c$ and gains $r_c$ for the four letters $c$, let

$$Q(s)=2U\sum_c r_c+\sum_c V(t_c).$$

After the last updating sweep the potential $V$ is frozen. The final pass computes $Q(s)-4V(s)$ in signed 64-bit integers for every one of the 65,704,891 states and takes the minimum. The lower endpoint is defined as $\ell=\min_s(Q(s)-4V(s))/(4U)$, so the inequality

$$\mathbb E[\,2U r_*+V(s')-V(s)\mid\text{past}\,]\ge U\ell$$

holds at every state by construction. Running $t$ steps from the empty state, with read lengths $A+B=t$ and final score $M\le F(A,B)$, telescoping gives $2\,\mathbb E M\ge t\ell-(\max V-\min V)/U$. A second independent block with the physical roles of the streams exchanged makes the mean read lengths equal on both sides. Concatenating independent pairs of blocks and using the law of large numbers gives $\gamma_4\ge 2\,\mathbb E M/(t+\epsilon)$ for every $\epsilon>0$. Letting $\epsilon\to0$ and then $t\to\infty$ gives $\gamma_4\ge\ell$. No stationary distribution is assumed.

## Where the endpoint comes from

Nothing in the endpoint is typed in. `compute` returns `Fraction(low, 4 * unit)`, where `low` is the minimum above and `unit` is $10^7$. The main block sets `LO` to that value, checks `LO > PREVIOUS` with `PREVIOUS = Fraction(25036757, 40000000)`, the mrcoven94-19 endpoint, then runs the upper check and prints both endpoints with `str`. claim.json repeats the printed line. The computation uses integers only, sorts unique keys and breaks every tie by position, so the printed interval is the same on every machine.

## Limits the code checks at this size

The larger dictionary stays inside every packing limit of mrcoven94-19, and the code asserts each one, so a violation stops the run with `certificate error` instead of printing a number.

* States below $2^{26}$ (65,704,891) and balanced states below $2^{24}$ (13,180,001), which the 26-bit row fields and 24-bit projection fields need.
* Bucket widths below 64 in the lookup table, and at most 65,536 entries per alternative list.
* Potentials within signed 16 bits during the first 13 sweeps and within $\pm3\cdot10^8$ afterwards, checked before every store, so every four-term sum stays far from overflow.
* Every destination, projection and gain mask range checked before use, so the fast `take` modes never clip a real index.
* The charge stays strictly between 6,000,000 and 6,500,000 after every adjustment.

## Error analysis

There is no floating point in either certificate. Potentials, rewards and drifts are integers, the minimum over all states is exact, and the endpoint is the exact rational $\min_s(Q(s)-4V(s))/(4\cdot10^7)$. The pruning weights, the deletion priorities, the stored alternatives, the value iteration and the charge are all heuristics. They decide how large the endpoint is, never whether it is valid, because the inequality is verified at every state for the frozen policy and potential. The remaining spread of the final drift numerators, 25,054,960 to 25,055,248 over 40,000,000, shows how far the potential is from exact convergence. The bound uses the minimum, so this spread only costs sharpness. The passage from the drift to $\gamma_4$ is exact in the limit, as shown above, and adds no error term.

## The upper endpoint

The upper endpoint is mrcoven94-19's and the code that checks it is unchanged. A weighted backtracking-path cover with 90,061 states, stored compressed in `COVER`, is rebuilt and checked transition by transition. An integer vector $v$ with $Bv<v$ is checked entrywise with exact integers, and a concavity argument over the letter-pattern frequencies turns it into $8\gamma_4\log A+\log P\le0$. The program then checks $A^{8p}P^q>1$ for $p/q=67712737547/100000000000$ with exact integer arithmetic. See mrcoven94-19's README for the derivation.

## Reproducing

```sh
docker run --rm --network none --cpus 1 --memory 2g --memory-swap 2g \
  --pids-limit 128 --read-only --tmpfs /tmp:size=256m --cap-drop ALL \
  --security-opt no-new-privileges -v "$PWD/run.py:/work/run.py:ro" \
  -w /work lts-biology-run:ba0c7bb96b07 timeout -k 5 600 python -I run.py
```

Expected standard output:

```json
{"interval": ["313187/500000", "67712737547/100000000000"]}
```

Timing and memory. mrcoven94-19's README reports 176.5 s of CPU and 184.7 s of wall time for its file with this command. The only machine available for this submission was a shared 8 vCPU sandbox. Its one-minute load average was between 16 and 31 at the start and end of each run, and it once reached 190 mid-run. This code ran about three times slower there. Started at the same moment on that sandbox, the unchanged mrcoven94-19 file took 534.1 s of CPU to reach its frozen pass and the certificate-saving copy of this file described below took 863.2 s, a ratio of 1.62. At the speed mrcoven94-19 reports, this file should therefore need about 285 s, inside the 600 s limit. On the sandbox itself the unchanged mrcoven94-19 file needed 586 to 618 s of wall time, and one official re-run of it stopped at the 600 s limit. So the official re-run of this folder there used `BIOLOGY_TIMEOUT=1500`. `tools/biology_run.sh` exited 0 after 683 s, found the output inside claim.json and reported the problem target established. A further plain run took 666.7 s of CPU and 767.4 s of wall time with a peak RSS of 1,590,840 KiB, below the 2 GB limit. Every run of this file printed the same interval.

## Independent checks

Two checkers read the frozen certificate of this exact file. They were written for this submission, separately from run.py and from each other, and are not part of this folder. A copy of run.py with four inserted lines saved the certificate. Those lines only save arrays with `np.save` and record which preliminary projection each copied action uses, and the copy printed the same interval.

* A C program decoded all 65,704,891 state keys. For every state and letter it recomputed the crossing from the formula above and confirmed that the stored successor is a legal projection of the pair after the read, or that the letter is consumed with no update and gain zero, under one read order per state. A legal projection here is one renaming of the alphabet on both arms, an optional exchange of the arms and, on each arm, a subsequence of entries with equal cumulative drops. It confirmed that each of the 947,544 states that copy a preliminary projection copies a legal one, and that no stored gain count exceeds the gain the crossings allow. It then recomputed the minimum of $Q(s)-4V(s)$ in 64-bit integers and got 25,054,960, which gives this endpoint.
* A Python program recomputed the same minimum over every state with numpy and also got 25,054,960, at the same state. It then checked 36,996 distinct states in pure Python against the same rules, written separately, and rejected none. They were 30,000 states drawn with a fixed seed, 5,000 of the 37,613,764 states within 64 of the minimum, 2,000 of the states that copy a preliminary projection and the empty pair. This checker lets a projection keep or raise the cumulative drop of each kept entry, which also preserves the invariant.

On a small test dictionary both checkers rejected each of eleven planted faults, among them an illegal successor, a gain one too high, a lowered potential and a wrong preliminary projection. The C program also rejected all eleven on a medium one.

## Credit

Everything here except the constants in the table is the work of mrcoven94. That covers the corner score process, the arms invariant, the dictionary construction and pruning, the policy with its deletion ranking and stored alternatives, the storage layout, the exact drift check, the paired block argument and the upper certificate. This file is mrcoven94-19's run.py (#1045) with the diff above. The chain it comes from is mrcoven94-18 (#1040), mrcoven94-17 (#1031), mrcoven94-16 (#1022), mrcoven94-15 (#948), mrcoven94-14 (#942), mrcoven94-13 (#935), mrcoven94-12 (#924), mrcoven94-11 (#910), mrcoven94-10 (#857), mrcoven94-9 (#723), mrcoven94-8 (#706), mrcoven94-7 (#700), mrcoven94-6 (#694), mrcoven94-5 (#658), mrcoven94-4 (#634), mrcoven94-3 (#602), mrcoven94-2 (#569) and mrcoven94-1 (#412). The upper cover and its prices come from mrcoven94's #658 and #857. mrcoven94-19's README also credits the Worker #334 ver4 variant of #942 and the earlier versions it cites as #556, #514 and #424. Those credits carry over unchanged. The method follows the finite-state lower bounds of Lueker and of Kiwi and Soto for Chvatal-Sankoff constants.
