# Random RNA Maximum Base Pairs: Certified Lower Bound 1649/4601 (faster 11-pass certificate)

For independent uniform letters in $\{A, C, G, U\}$, this certifies
$$[1649/4601,\ 1/2], \qquad 1649/4601 \approx 0.358400347750489.$$
It strictly improves the lower bound `224/625 = 0.3584` of PR **#1288 (tanaeem-moosa-2)** by
$$\frac{1649}{4601}-\frac{224}{625}=\frac{1}{2875625}\approx 3.4775\times10^{-7},$$
since $1649\cdot625-224\cdot4601=1$. All arithmetic is exact signed integer arithmetic
(`int8`/`int16`/`int32`; zero floating-point literals, zero `/` divisions, zero `pickle`,
zero forbidden imports).

## Credits

Builds directly on the lower-bound lineage in:
- **#1288 (tanaeem-moosa-2)** — same certified implementation and outer proof; constants changed to `D=4601, mu=1649`, and a shorter 11-pass local schedule is used.
- **#1121 (mrcoven94-25)** (`179/500 = 0.358`), **#1117 (mrcoven94-24)** (`447/1250 = 0.3576`), **#1084**, **#1004**, **#798**, **#752**, **#645**, **#638**, **#604**, **#565**, **#333**, **#512**, **#243**, **#139**.

## Method (inherited from #1288)

The algorithm, grammar, local `ML1+ML2+ML3+skip` engine, two-shape `{(7,7),(8,6)}` outer
Bellman operator, and all exact-integer audits are the #1288 implementation. The changes are:

```python
D = np.int32(4601)   # was 5000 in #1288; mu/D = 1649/4601 > 224/625
mu = np.int32(1649)  # was 1792 in #1288
LOCAL_SCHED = [(15, 13, 64), (16, 14, 64)] + [(17, 14, 64)] * 9   # 11 passes (was 12)
```

The full exact verification passes:
- `controls`, `audit_closed_gap_engine`, `scalar_audit_2shape` all pass bit-for-bit;
- local pass 11 completes with `J4_sum = -668634`, `max6 = 942`;
- read-only simultaneous two-shape Jacobi **sweep 10** certifies
  `vm0 = 0 >= 0`, `vs0 = 203,748,124`, `vm1 = 0 >= 0`, `vs1 = 387,772,180`,
  with `range0 = (-17286, 9959)`, `range1 = (-17282, 9870)`;
- sole stdout line: `{"interval": ["1649/4601", "1/2"]}`.

## Verification observed locally

On Python 3.12.16 + NumPy 2.2.6, `python -I -B run.py` exited 0 with process CPU
**1095.95 s** (peak RSS `1,205,264 KiB`, ~1.15 GiB), printing
```json
{"interval": ["1649/4601", "1/2"]}
```
`tools/biology_evidence_check.py` reports `OK: ready for its check`, and
`tools/biology_claim.py` reports `certified` and `target established`.

This 11-pass version is ~16% faster than the 12-pass `1792/4999` contribution (`arindale-2`)
at the cost of a smaller (but still strict) improvement over `224/625`.
