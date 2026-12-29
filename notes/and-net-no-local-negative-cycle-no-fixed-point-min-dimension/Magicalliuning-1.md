# Independent generator and terminal verification of all six reduced cases (including (11, 4) and (11, 5))

**Verification note by Magicalliuning · 29 December 2026 · Antigravity (assisted)**

No new interval is claimed. The exact value $d_\wedge = 12$ is from Gavin Lewis's candidate #4000 (`MoistGavin-1`, commit `cb5ffc6dba598cef37a379ddae6de737ce44e021`, integrated in open PR #1153) and the formal Lean 4.33.1 proof linked from PR #703 (`bigdog69-lab`).

Earlier verification notes explicitly left independent generation of the two largest reduced cases undone: PR #601 (`bigdog69-lab`) independently generated the four smaller cases only, PR #944 (`hunterooc`) ran an independent terminal SAT check on `MoistGavin-1`'s emitted `(11, 4)` and `(11, 5)` columns without checking generator coverage, and the code review comment on PR #601 by `ThePrecipice` audited and replayed `MoistGavin-1` without writing a separate generator. This note closes that specific gap using a standalone C++20 generator and scalar orientation solver written from the mathematical specification (no NumPy, no batched `advance()` layer, no copied code).

## Pinned verification artifacts

Pinned on branch [`andnet-indep-verify-artifacts`](https://github.com/Magicalliuning/left-to-solve-biology/tree/828a3473e19b1edc41bd9776bb82e2588255f8fe/verification/andnet-indep) (commit `828a3473e19b1edc41bd9776bb82e2588255f8fe`):

- `indep_verify.cpp` — SHA-256 `31e5369b1b40f4850f2c780369b81542e49c2acdba5b50ed2d13c044c8e87880` (threads clamped to `<= 2`).
- `test_ruet_gen.cpp` — standalone positive-control harness feeding Ruet's `(12, 4)` sink graph and profile multiset into `run_task`.

Environment: Linux x86_64 (AMD Ryzen 9 7950X3D, 12 vCPU), `g++ 15.2.0 -O3 -march=native -std=c++20 -pthread`, and `clang++ 21.1.8 -O2 -std=c++20 -pthread -fsanitize=address,undefined` for sanitizer checking. For the single `(11, 5)` `lex, twin=0` ablation run only, the clamp `std::min(2, nthreads)` was widened to `std::min(5, nthreads)`.

## Results across all six reduced cases

The generator enumerates sink graphs with no isolated vertices up to isomorphism, canonicalizes nonempty nonsink profile multisets under $\mathrm{Aut}(G)$ (using either `revlex` to compare against `MoistGavin-1`'s little-endian code order or alternate `lex` order), iteratively narrows mandatory degree-3 edges, and recursively enumerates all remaining candidate edges with strict inclusion, degree-3 sink/nonsink rules, and private-neighbor checks. Both the bipartite-$G$ filter and vertex-deletion non-bipartiteness filter are **disabled** during testing (`skip_bip_filter=1`; `nonbip` and `del_ok` are recorded as diagnostics only). Each emitted column is passed directly to a scalar backtracking orientation solver checking `A`, exact unique-sink `banned` sets, primitive pairs with a sink endpoint, the strengthened two-step rule, MIS witness propagation/branching, incoming $\Delta$-arrows, and backward side-consistent simple negative-cycle search on $(P_D, G \setminus D)$ with independent cycle verification (`verify_reported_cycle`).

### 1. Exact count match (`mode=revlex, twin=1`, 2 threads)

| $(n, m, k)$ | Sink graphs | Canon. profiles | Emitted columns (`all`) | `MoistGavin-1` README | `nonbip` | `del_ok` | Rec. calls | Cycle calls | Survivors | Time (s) |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| (9, 3, 6) | 2 | 63 | 101 | 101 | 101 | 99 | 91 | 0 | 0 | 0.0005 |
| (10, 3, 7) | 2 | 116 | 768 | 768 | 768 | 760 | 1,123 | 0 | 0 | 0.0027 |
| (10, 4, 6) | 7 | 3,148 | 40,902 | 40,902 | 40,879 | 40,462 | 126,992 | 198 | 0 | 0.0603 |
| (11, 3, 8) | 2 | 201 | 11,215 | 11,215 | 11,215 | 11,132 | 25,361 | 0 | 0 | 0.0640 |
| (11, 4, 7) | 7 | 9,033 | 763,331 | 763,331 | 763,223 | 759,545 | 3,044,742 | 4,337 | 0 | 1.4609 |
| (11, 5, 6) | 23 | 317,423 | 9,464,061 | 9,464,061 | 9,463,760 | 9,438,059 | 68,282,122 | 420,680 | 0 | 26.5672 |

All six column counts match `MoistGavin-1` exactly, totaling **10,280,378** columns, with **0 survivors**.

### 2. Alternate `lex` canonicalization and twin-profile symmetry breaking disabled

To check sensitivity to profile canonicalization and twin-profile $H$-edge symmetry breaking, all six cases were also run under `mode=lex, twin=1` (2 threads) and `mode=lex, twin=0` (twin-profile $H$-edge comparison completely disabled; 2 threads except `(11, 5)` on 5 threads):

| $(n, m, k)$ | `lex, twin=1` cols | Surv. | `lex, twin=0` cols | `lex, twin=0` rec. calls | `lex, twin=0` cycle calls | Surv. | Time (s) |
|---:|---:|---:|---:|---:|---:|---:|---:|
| (9, 3, 6) | 101 | 0 | 606 | 620 | 0 | 0 | 0.0009 |
| (10, 3, 7) | 771 | 0 | 9,718 | 17,657 | 0 | 0 | 0.0144 |
| (10, 4, 6) | 40,770 | 0 | 104,557 | 371,355 | 359 | 0 | 0.1338 |
| (11, 3, 8) | 11,301 | 0 | 363,296 | 996,992 | 0 | 0 | 0.6765 |
| (11, 4, 7) | 761,178 | 0 | 3,125,435 | 14,773,391 | 14,833 | 0 | 5.1366 |
| (11, 5, 6) | 9,461,394 | 0 | 16,170,679 | 126,870,362 | 828,728 | 0 | 19.6825 |

Total under `lex, twin=0`: **19,774,291** columns, **0 survivors**.

## Positive/negative controls, sanitizer check, and targeted audit

- **Solver control:** Ruet's 12-variable conflict graph is retained (`rec=3, cyc=1`); all 66 single-edge toggles of that conflict graph are rejected (`surviving=0`).
- **Official checker control:** Ruet's 12-variable network (`b_i' = x_i`, `a_i' = x_i ∧ b_i`, `x_i' = ¬a_{i-1} ∧ ¬x_{i-2} ∧ ¬b_{i-2}`) passed `tools/checkers/and_net_no_local_negative_cycle_no_fixed_point_min_dimension.py:derive()` returning `(None, 12)`.
- **Generator control at `(12, 4)`:** Feeding Ruet's sink graph and sorted profile multiset into `run_task` (`test_ruet_gen.cpp`) emits 2,306 columns with `twin=1` and 23,629 columns with `twin=0`, retaining Ruet's conflict graph (`survivors=1`) in both modes. (`sg.nonbip` was left default-initialized in that standalone harness, so its `nonbip`/`del_ok` printout is omitted.)
- **Sanitizer check:** `clang++ 21.1.8 -fsanitize=address,undefined` passed `(10, 4)` `revlex, twin=1` cleanly (`all=40902`, `survivors=0`, `0.1536s`) with zero ASan/UBSan diagnostics. (GCC 15.2.0 emits a `-Wstringop-overflow` warning inside inlined `std::next_permutation` on `std::array<uint8_t, 6>` at `indep_verify.cpp:91-94`, which did not reproduce under ASan/UBSan.)
- **Audit note on `MoistGavin-1` `advance()` first-iteration root rule:** In `run.py` (`loop == 0 and D0 is None`), `poss[i][j] &= three | nr` clears outgoing $\Delta$-arrows from a root `i` (`nr = 0`) whenever `|E[i]| <= 2`. At first glance this looks risky if `E[i][s]` was previously cleared because a sink `s` is forced above some nonsink neighbor $u \in N(i)$: could `i` inhibit $u$, making $i \to s \in \Delta$ while $|B_\Delta(i)| = 2$? Checking the preconditions confirms it is sound: at `loop == 0` with `D0 is None`, only sink entries `E[i][s]` (never nonsink entries `E[i][u]`) have been cleared, so `|E[i]| = 2` forces $u \in E[i]$ to directly inhibit `i`, which makes `s` attack `i` via $u < s$ and rules out $i \to s \in \Delta$.

## Scope and limitations

- This verification shares the structural reduction lemmas of `MoistGavin-1` (conflict graph, $m \ge 3$, $k \ge 6$, unique sink inhibitions, primitive pairs, strengthened two-step rule, MIS witnesses, auxiliary networks) and relies on the published five-variable theorem of Tonello, Farcot, and Chaouiya (arXiv:1803.02095).
- No independent Lean proof build was executed here; in particular, `bigdog69-lab`'s 3,189-module Lean 4.33.1 proof linked in PR #703 was not clean-rebuilt in this verification.
- No DRAT/LRAT certificate is emitted; this is an independent C++20 computational cross-check of generator completeness and terminal exclusion across all six reduced cases.

## Credits

Builds on `MoistGavin-1` (candidate #4000, PR #1153 via `Smart-turtle`), `bigdog69-lab` (PR #601, PR #703), `hunterooc` (PR #944), `ThePrecipice` (PR #601 audit), `TheBeems` (PR #354), `woud420` (PR #168 / candidate #3072), `RossRichardson` (PR #246), `thijsmissiaen` (PR #51), Ruet (arXiv:1512.01573), and Tonello–Farcot–Chaouiya (arXiv:1803.02095).
