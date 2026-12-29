# Contact Process on Z^2: Certified Lower Bound 199369/500000 (0.398738)

Certifies $\lambda_c(\mathbb{Z}^2) \ge 199369/500000 = 0.398738$ (`+4.10e-5` above
`mcmorrod-web-3` PR `#1260` at `398697/1000000 = 0.398697`, and `+4.60e-5` above
`tanaeem-moosa-1` PR `#1236` at `99673/250000 = 0.398692`), using the exact same
window `[-1, 12]^2` (`3,214,445` nonempty rows) and exact 2-limb integer verification
(`DEN = 2^18`, `H_SHIFT = 44`, `BASE_ADJ = 2^20`).

## Credits

Builds directly on:
- `mcmorrod-web-3` (`#1260`, full two-hit cut pool, `H_SHIFT = 44`, 2-limb integer `adj`, packed policy hints)
- `tanaeem-moosa-1` (`#1236`)
- `mcmorrod-web-2` (`#1230`)
- `mcmorrod-web-1` (`#1227`)
- `CaseyRDolan-1` (`#1176`)

## Upgrades (Zero Extra Hint Bytes)

1. **Exact 3-hit stationarity cuts on all `tri` columns (`build_tri_st`).**
   For every `tri` column $C$ with disjoint nonempty subsets $(a, b, c)$ and $W = C \setminus (a \cup b \cup c)$,
   let $H^{(3)} = \{W \cap \Xi = \emptyset,\; a, b, c \text{ all hit}\}$ so,
   writing $f(S) = \mathbb{P}(S \cap \Xi \neq \emptyset)$,
   $\mathbb{P}(H^{(3)}) = f(C) - \mathrm{seven}_f(C) \ge 0$.
   By stationarity of the $\mathbb{Z}^2$ contact process (recovery exit rate from the three hit sets is $\le 3$
   and birth exit rate into $W$ is $\le \lambda \deg(W)$),
   $$\sum_{w \in W_{\mathrm{avail}}} \bigl(f(C\setminus\{w\}) - \mathrm{seven}_f(C\setminus\{w\})\bigr) \le \bigl(|W_{\mathrm{avail}}| + 3 + \lambda \deg(W)\bigr)\,\mathbb{P}(H^{(3)}),$$
   verified with exact 2-limb `adj_hi`/`adj_lo` integer arithmetic whenever $z[C] < 0$.
   For $z[C] \ge 0$, `mismatch += z[C]` remains exact.

2. **Exact 1-hit stationarity cuts on `v == 2` `mono` columns (`build_mono_st`).**
   For $A_1 = C \setminus \{u\}, A_2 = C \setminus \{v\}, B = C \setminus \{u, v\}$,
   $f(C) - f(A_1) \ge \frac{1}{2 + \lambda \deg(A_1)}(f(A_2) - f(B))$,
   verified via exact 2-limb `adj_hi`/`adj_lo` arithmetic when $z[C] < 0$.

3. **Far-apart `widen()` selection for `policy[2]` (`negative`) columns.**
   Replaces row-major first-3-bit selection with `widen()`'s `L2^2`-separated triple.

4. **Multi-cell `mono -> tri` upgrades (`widen_multi`).**
   Upgrades `mono` columns with `v == 2` or `v == 1` single-cell cuts to full 3rd-order `tri`
   inclusion-exclusion (`seven`) using disjoint 2-cell (and batched 3-cell fallback) subsets
   verified to lie in the downward-closed family. Reduces `mono` columns from `19,770` to `48` (`99.76%` eliminated).

5. **Frozen dynamic `four` + exact 4-hit stationarity (`pick_four`, `build_four_st`).**
   Promotes up to `400` highest-$z_C$ positive columns per level at $k \in \{4,5,6,7\}$ with
   spread rule `min_l1 >= 2` ($k=4,5$) or `>= 3` ($k=6,7$) at `it == 24`, freezes them through
   a `tri`/`mono`-only sweep at `it == 36`, and applies the exact 4-hit stationarity cut
   (denominator $n_4 + 4 + \lambda \deg(W_4)$) when $z[C] > 0$.

6. **Hint repacking.**
   Drops `extra_neg` (re-discovered by `policy_update()`) and recompresses with raw LZMA1
   (`lc=1, lp=0, pb=0, dict_size=4 MiB`), keeping all `ids`, `tags`, `negative`, `four`, and `fix` hints intact.

## Verification

- Format & safety: `run.py` is `499,879 B` (`<= 500,000 B`), pure Python + NumPy, zero `pickle`, zero forbidden imports.
- Exact sandbox run (`unshare -rn python -I -B run.py`):
  - `total cuts = 25,544,508`
  - `groups`: `mono = 48`, `ext = 17,645,890`, `tri = 135,324`, `four = 693`
  - `hint 124`: `norm = 1.006e-08`
  - `sign charge = 171,125,937`
  - `upper = -210,841,287,560,625,390,401` (`U_norm = -9.143783e-05`, `est_max_lam = 0.39873933`)
  - `max bound = 12,416,336,454,717,084` (`743x` below `2^63`)
  - Peak RSS: `1,837.4 MiB` (`210 MiB` below `2 GiB`)
  - Wall time: `6m34.7s` (`394.7s`, `205s` below `600s` cap)
  - Stdout final line: `{"interval": ["199369/500000", "1"]}` (exact match to `claim.json`)
