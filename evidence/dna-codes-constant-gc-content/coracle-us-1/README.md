# A 616-word ordinary constant-GC DNA code: $A_4^{\mathrm{GC}}(9, 4, 4) \ge 616$

The embedded 616-word code in `run.py` and `object.json` proves

$$616 \le A_4^{\mathrm{GC}}(9, 4, 4) \le 4096,$$

improving the published constant-GC lower bound for cell `GC(9,4,4)` by **+3** over `owhs/DNA_GC_codes_2026` (`613`, built from `AGL7.3+2|AT`) and by **+61** over the Gaborit–King (2010) table (`555`). The upper bound `4096 = 4^(9-4+1)` is the Singleton bound.

*(Relation to prior submissions on this repository: `pankajarm-1` / PR #302 certifies `GC(9,5,4) >= 172` and `sobrien032-1` / PR #98 certifies `GC(8,4,4) >= 288`. This submission targets the distinct unclaimed cell `GC(9,4,4)`.)*

## Construction & Verification

Found by warm-starting from the 613-word `owhs/DNA_GC_codes_2026` code using asymmetric zero-branch conflict-delta dynamic local search (`dls_fast.cpp`: `613 -> 614`) followed by Breakout Local Search (`bls_codes.cpp`: `614 -> 615 -> 616`, ~1.9 s). Source codeword list SHA-256: `f62e42dd7e27c894490f4a3b6a0ea428294e96ed4ea27909e0af6b22353e5a43`.

- `run.py` uses pure Python standard library (`json`, `sys`) and exact integer arithmetic only (no search, no randomness, no floats).
- `object.json` matches the repository trusted-checker schema (`tools/checkers/dna_codes_constant_gc_content.py`).
- Author: Jon McBee — Independent Researcher (Coracle), ORCID `0009-0000-7524-4470`.
- Companion preprint & verification bundle: [https://doi.org/10.5281/zenodo.25737735](https://doi.org/10.5281/zenodo.25737735).
