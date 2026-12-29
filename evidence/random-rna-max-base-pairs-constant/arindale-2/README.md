# Random RNA Maximum Base Pairs: Certified Lower Bound 1792/4999 (0.35847169...)

For independent uniform letters in $\{A, C, G, U\}$, this certifies the enclosure
$$[1792/4999,\ 1/2], \qquad 1792/4999 \approx 0.3584716943388678.$$
It improves the lower bound `224/625 = 0.3584` of PR **#1288 (tanaeem-moosa-2)** by
$$\frac{1792}{4999}-\frac{224}{625}=\frac{224}{3124375}\approx 7.1693\times10^{-5},$$
and the earlier `179/500 = 0.358` of PR **#1121 (mrcoven94-25)** by `261/1249750 ≈ 0.00020884`.
All arithmetic is exact signed integer arithmetic (`int8`/`int16`/`int32`; zero floating-point
literals, zero `/` divisions, zero `pickle`, zero forbidden imports).

## Credits

Builds directly on the lower-bound lineage in:
- **#1288 (tanaeem-moosa-2)** — same certified code and proof structure; only the rational `D, mu` pair is changed (`D=5000, mu=1792` to `D=4999, mu=1792`).
- **#1121 (mrcoven94-25)** (`179/500 = 0.358`, live full $J[1..14]$ Strided-GS + two-shape `{(7,7),(8,6)}` operator)
- **#1117 (mrcoven94-24)** (`447/1250 = 0.3576`, $K=14$ XOR-half multiloop local engine)
- **#1084 (mrcoven94-23)**, **#1004 (mrcoven94-22)**, **#798 (mrcoven94-13)**, **#752 (mrcoven94-12)**
- **#645 (AlfredMelson)**, **#638 (mrcoven94-7)**, **#604 (mrcoven94-5)**, **#565 (mrcoven94-3)**, **#333 (mrcoven94-1)**, **#512 (147as001)**, **#243 (dr-jun)**, **#139 (kernl)**

## Method (inherited from #1288)

The algorithm, grammar, `closed_gap_half_k14`, `extend_j14_vec8_gs`, `prep_ml_bonus`/`prep_j_skip`,
`build_gaps_outer_zm`, `build_G8_zm`, `sweep_2shape_zm`, `refill_1shape_zm`, `sweep_1shape_turbo`,
and `scalar_audit_2shape` are the exact #1288 implementation. The single numerical change is:

```python
D = np.int32(4999)   # was 5000 in #1288
mu = np.int32(1792)  # ratio mu/D = 1792/4999 > 224/625
```

All overflow guards and exact-integer audits pass with the new constants:
- `scalar_audit_2shape` passes bit-for-bit at `A=3,5,6`;
- `audit_closed_gap_engine` and `controls` pass;
- local phase passes 1–12 complete with finite-horizon guards and `J4_sum = -724846`, `max6 = 1033`;
- the read-only simultaneous two-shape Jacobi **sweep 10** certifies
  `vm0 = 0 >= 0`, `vs0 = 204,873,949`, `vm1 = 0 >= 0`, `vs1 = 390,080,165`,
  with `range0 = (-18762, 10813)` and `range1 = (-18757, 10718)`;
- sole stdout line: `{"interval": ["1792/4999", "1/2"]}`.

## Verification observed locally

On Python 3.12.16 + NumPy 2.2.6, an unoptimized full run (`python -I -B run.py`) exited 0 in
**1309.6 s wall / 1308.6 s CPU**, peak RSS `1,215,076 KiB` (~1.16 GiB), and printed:
```json
{"interval": ["1792/4999", "1/2"]}
```
`tools/biology_evidence_check.py` reports `OK: ready for its check`, and
`tools/biology_claim.py` reports `certified` and `target established`
(`1792/4999 > 3/10` and `1/2 < 49/100` are not both needed; the lower bound alone beats `0.30`).

Note for reviewers: the local full run exceeds 600 s on this CPU (like the open #1288 base at
`224/625`); the PR's own sandbox re-run will decide whether the official runner is fast enough.
