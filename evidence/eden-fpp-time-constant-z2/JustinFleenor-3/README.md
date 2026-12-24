# eden-fpp-time-constant-z2 — JustinFleenor-3

Certified rigorous axial bounds on the time constant μ(ℤ²) of exponential
first-passage percolation on ℤ² (the Eden/Richardson growth model):

```
401660425677/1000000000000 <= mu <= 503/1000
```

- **Lower bound:** `401660425677/1000000000000` (`0.401660425677`)
- **Upper bound:** `503/1000` (Alm & Parviainen 2002)

## Summary

This submission certifies the lower bound using a stabilized exact LP/SLP
cutting-plane certificate with:
- 4 contact masks (`n_masks = 4`), `k_active = 14`
- Full 255-dim flux parameterization and skew basis
- Exact integer quantization (`lam = 1/6666`, `e_slack = 1024`, `m_loss = 31`)
- Full exact `int64` verification across all 257 rectangles
  (`total_groups = 208,794`, `max_groups_in_rect = 2,724`)

Comparison against prior verified lower bounds:
- PR #1220 baseline: `0.401430268786` (`+0.000230156891`)
- `#17999`: `0.401584062372` (`+0.000076363305`)
- `#18391`: `0.401652194572` (`+0.000008231105`)
- `#1277`: `0.401652194650` (`+0.000008231027`)

## Credits

The lower-bound proof framework builds on the cut-correction formulation
and exact-arithmetic verification pipeline established in prior submissions:
- Anton Standrik with Codex (PR #1220, `6cac3d5`)
- `mellon6767-1` (PR #1248) and `mellon6767-2` (PR #1252, `20c70d6`)
- `cornels-lab` (`6d62267`) and Tysxnj's rounding improvement (desk #17461)
