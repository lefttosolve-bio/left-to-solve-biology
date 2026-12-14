# A larger cover with a self-calibrating certificate: $\gamma_4 < 722/1073$

## Claim

For independent uniform words of length $n$ on a four-letter alphabet, let $L_n$ be the length of their longest common
subsequence and $\gamma_4 = \lim_{n\to\infty} \mathbb{E}[L_n]/n$. This contribution certifies

$$0 \le \gamma_4 < \frac{722}{1073} \approx 0.672879776.$$

Exact comparisons: $722 \times 352 = 254144 < 254301 = 237 \times 1073$, so this is below the bound $237/352$ of pull
request #412; and $722 \times 2369 = 1710418 < 1711435 = 1595 \times 1073$, so it is below the bound $1595/2369$ that
this folder held before. The improvement over #412 is about $4.2 \times 10^{-4}$.

**This folder replaces its earlier content** (the bound $1595/2369$ with optimal weights on the cover of #412). That
script ran as long as #412's and went over the 600 s limit on a slow core; this one is both tighter and faster.

## Credit, and what is ours

**The method, the proof and the exact verifier are the work of `mrcoven94`, pull request #412**
(https://github.com/lefttosolve-bio/left-to-solve-biology/pull/412): the fractional backtracking distribution with
symmetric tie splitting, lower-profile states, the cover, `verify_cover()` and the exact integer `certify()`. That
work in turn credits `mv2sa-1` (#401), `woud420-2` and predecessors including `mkahugu-1` (#234); its docstring is
kept verbatim in `run.py`. Please read the README of #412 for the argument and its error analysis. Nothing in that
argument is changed here, and this contribution inherits its correctness from #412 entirely.

The thirteen functions that the checks depend on are identical to those of #412, compared as syntax trees:
`verify_cover`, `certify`, `local_checks`, `backtrack_tests`, `check`, `direct`, `split`, `key`, `occupied`,
`restrict`, `retained`, `shape` and `log`.

**What is new here is confined to the untrusted part of the script**, the part that proposes a cover and weights:

1. **A larger cover.** The state limit is 9,200,000 instead of 6,100,000. To fit in 2 GiB the growth step merges
   duplicate candidate states as it goes, the projection search stores its choices compactly, and intermediate
   power iterations are shorter (policy rounds of 8, 6, 5 and 4 steps; 8 primal steps before the search).
2. **Weights for that cover.** For a fixed cover the choice of $(\alpha, c)$ is a convex problem (Kingman's theorem on
   the spectral radius), and at its optimum the pattern frequencies of the automaton's typical path equal those of
   uniform words. We solved the optimality equations by Newton's method. On a cover of this size the optimum is about
   $0.672879$; the base weights in `main()` sit near it: $\alpha = 1699205/500000$ and
   $10^8 c = (18937073,\ 16731275,\ 16809111,\ 16731275,\ 15922344)$.
3. **A scaling step that sets the safety margin on the cover actually built.** Every nonzero edge weight is $c_s$,
   $c_s/2$ or $\alpha c_s c_{s'}$. Replacing $c$ by $tc$ and $\alpha$ by $\alpha/t$ multiplies each of them by $t$, so
   the whole matrix is multiplied by $t$ and its eigenvector does not change. After 32 power iterations the script
   measures the largest row ratio $r$ on its integer vector, sets $t = \lfloor 999998475 / r \rfloor / 10^9$, and
   checks in integers that every row keeps a margin of at least $1.5 \times 10^{-6}$. It then passes the scaled
   rational weights to the unchanged `certify()` with the fixed bound $722/1073$.

The cover differs slightly from one processor to another, because its construction uses 32-bit floating point as a
heuristic. Step 3 is there so that the same script reaches the same claim with a known margin on each of them. It is
a change to the proposal only: `certify()` receives rational weights and an integer vector and checks the matrix
inequality and the rational comparison exactly, whatever produced them. If the scaled weights do not support
$722/1073$ on some cover, the script exits with an error and prints no interval.

## How this was produced

The analysis of the weight problem and the Newton computation were done with Claude (Anthropic). The scaling
identity and its implementation were done with Codex (OpenAI). The human contributor directed the work and is
responsible for the submission. Neither company reviewed or endorses this result.

## Reproduction

`run.py` prints `{"interval": ["0", "722/1073"]}` on its last line. Measurements, each on one core with 2 GiB and no
network:

- `tools/biology_run.sh` in the repository's container on an Apple-silicon machine: see the pull request text for
  the measured time. The run kept 7,552,505 states and 69,472,634 edges, chose $t = 1.000001461$, proved a margin of at
  least 1521 parts per billion, and had minimum slack 38,872,638,410. Peak memory was 1879 MiB.
- Replays on x86-64 cloud cores, and controls in which only the claimed fraction is changed to one below the value
  the weights support (which `certify()` must reject), are reported in the pull request text.

**Memory is the tight resource.** The peak of about 1.88 GiB occurs while the state set grows, not in the checks.
On a machine where the container's accounting differs, the run could be killed for memory; it would then produce no
result, not a wrong one.

## Scope

This is a computer-assisted upper bound for a constant of pure mathematics. It is conditional on the argument of
#412, which has not been formalised. It concerns independent uniform letters and says nothing about real genomes.
