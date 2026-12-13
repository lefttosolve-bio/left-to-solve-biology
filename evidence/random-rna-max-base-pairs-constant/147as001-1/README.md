# random-rna-max-base-pairs-constant: certified enclosure `[349/1000, 20373/50000]`

Problem: https://lefttosolve.com/biology/p/random-rna-max-base-pairs-constant

`run.py` prints, on its last line,

    {"interval": ["349/1000", "20373/50000"]}

i.e. `beta >= 349/1000 = 0.349` for the expected maximum number of base pairs of a
uniform random RNA string (min hairpin 3, pairs AU/GC/GU). The best lower bound
previously claimed is 0.348307 (`#332`, and 0.3483 in `#243`); this improves it by
about `+0.0007`. The upper endpoint quotes the parent computation unchanged.

## What is computed

Two independent exact certificates, both from scratch:

1. **Upper bound** (`PART 1`, the code of `#243`/`dr-jun-1`, unchanged): a tilted
   first-moment / post-fixed-point argument giving `beta <= 20373/50000 = 0.40746`,
   checked in exact rational arithmetic (`fractions.Fraction`) over a 161-state
   transfer DAG.

2. **Lower bound** (`PART 2`, this contribution): a *frontier Bellman MDP* on
   13-letter windows, built by float32 value iteration and then **certified in exact
   int64 integer arithmetic over all 4^13 = 67,108,864 window states** (33,554,432
   distinct even-`L` states; the other half follows from the exact complement
   symmetry, see below). Every inequality `BT(H)(s) - H(s) >= 0` is checked with
   integer floor arithmetic in the *conservative* direction, so the check is a proof,
   not a numerical estimate. Measured here: `min_slack = +68305` at scale `D = 1e8`
   (i.e. the tightest state still has `+6.8e-4` of room).

## Method of `PART 2`

* Warm start: `#243`'s variable-split W=10 MDP is iterated 25 times, tiled 4x4 to
  the W=12 shapes `(6,6),(7,5),(8,4)` and iterated 10 times (float32).
* Then the W=13 window `(7,6)` is seeded by one more letter extension and iterated
  20 times. A *cache-blocked* Bellman operator (`shape_update` below) makes a full
  67M-state sweep cost ~13 s and keeps peak RSS at 0.84 GB.
* **Restricted split family.** The frontier MDP is our own construction, so we keep
  only the `(7,6)` window instead of all three W=13 splits `(7,6),(8,5),(9,4)`.
  Dropping two splits removes 2/3 of the states (and of the runtime, which is what
  makes this fit 10 min / 2 GB) at a cost of roughly `1e-4` in `beta`. Every move
  retained is a feasible move of the full process, so the potential is still a
  subsolution of a valid MDP and the bound remains rigorous; the `U` lattice is
  rebuilt from the retained table alone (`max` over the decompositions that exist).
* The potential `H` is a float32 table of `4^7 x 4^6` values; the certificate
  re-quantises it to integers (`rint(H * 1e8)` after a global re-centring shift of
  `+2.81`, which leaves every Bellman inequality unchanged) and re-checks every
  state. The float table is only a *proposal*; nothing about it is trusted.

## Exactness details a reader should check

* **Complement symmetry.** `expand_half` fills the odd-`L` rows with
  `H[L,R] = H[comp L, comp R]`, `comp = digitwise (A,U)(C,G)` complement
  (`L -> 4^a-1-L`, `R -> 4^b-1-R`). The pairing relation and the Nussinov tables are
  invariant under complement, so the Bellman operator commutes with it; hence
  verifying the even-`L` half verifies every state.
* **Letter accounting.** Terms of the operator consume a number of letters that
  differs by one from the amount the window shrinks (`1-5*mu + U[(a-4,b)]`,
  `nuss[k]-k*mu + U[(a-k+1,b)]`), so the `mu`-coefficient of a path is **not** the
  window length. Do not extrapolate `beta` by `slack/13`; measure it (we certify a
  fixed `beta` directly, and no extrapolation is used in `main`).
* **Integer overflow.** `H` is re-centred before quantisation so that
  `max|H| * D < 2^29`; all per-term products stay below `2^62` (guarded).
* All divisions in the certificate floor toward `-inf` (conservative), and the
  `max` over move families is taken in the same order as the float operator.

## Parameters and expected run time

`BETA = 349/1000`, `N12_ITERS = 10`, `N13_ITERS = 20`, `D = 1e8`, shapes `(7,6)`.
Measured end-to-end on one throttled core: **~415 s, peak RSS 0.84 GB**
(PART 2 float proposal ~345 s, exact certificate ~70 s). Deterministic: no
time-dependent branching is active (`N13_ITERS` fixed; the optional
`RNA_CKPT`/`RNA_NO_CAP` environment hooks are off by default and are only for
resuming interrupted local runs).

## Honest scope

This is a certified *bound*, not a determination of `beta` (Monte Carlo puts `beta`
near 0.39). The improvement over the previous best lower bound is `+0.0007`. The
constant is a combinatorial limit of the Nussinov model; it carries no clinical
claim.
