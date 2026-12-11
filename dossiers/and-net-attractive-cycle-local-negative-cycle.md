# Must an and-net with an attractive cycle have a local negative cycle?

- **id**: `and-net-attractive-cycle-local-negative-cycle` · **challenge**: gene-regulation-signalling · **contract**: certified
- **Left to Solve status (2026-12-11)**: attempted (2 PRs, none merged). Open PR #56 gives an explicit 12-dimensional counterexample, which **I verified independently** (§2, §5). If a maintainer accepts it, Ruet's question is answered **negatively**.
- **Dossier compiled**: 2026-12-11; sources checked on that date.

## 1. The problem, precisely

The definitions follow Ruet [R1]:
- **And-net**: f_i(x) = ∏_{j∈P_i} x_j ∏_{j∈N_i} (1 + x_j), with P_i ∩ N_i = ∅.
- **Local interaction graph G(f)(x)**: an arc j → i iff f_i(x + e_j) ≠ f_i(x). The arc is positive iff x_j = f_i(x), i.e. covariant.
- **Asynchronous state graph Γ(f)**: x → x + e_i whenever f_i(x) ≠ x_i.
- **Attractive cycle**: a cycle θ in Γ(f) with d(x, f(x)) = 1 for every x ∈ θ, i.e. exactly one unstable coordinate. It is a deterministic trap.

The question, Ruet's conclusion verbatim: "do and-nets with an attractive cycle (a non necessarily antipodal one) have a local negative cycle?"
- **Disproof**: an explicit and-net plus an attractive cycle, with no negative cycle in any G(f)(x).
- **Proof**: Lean.
- **Partial progress**: certified exhaustive verification for all and-nets with n ≤ n_0.

The problem file has no `target`. The quantity is yes/no, or n_0.

The statement matches the source: §3.4 of [R1] says "We do not know whether and-nets with an attractive cycle must have a local negative cycle", and the conclusion asks the question quoted above. ✅

## 2. State of the art (verified)

- ✅ Ruet [R1], Theorem 1(5): if f is an and-net with an **antipodal** attractive cycle, then G(f) has a local negative cycle. This is attributed to Ruet, "Local cycles and dynamical properties of Boolean networks", MSCS 26(4):702–718, 2016.
  - Remark 1: an and-net has an antipodal attractive cycle iff its global interaction graph is a chordless Hamiltonian negative cycle.
  - [R1] also shows that general Boolean networks without local negative cycles can have antipodal attractive cycles.
  - Ruet's 12-dimensional and-net of Theorem A (no local negative cycle, no fixed point) has a cyclic attractor that is "not an attractive cycle, but almost in a certain sense" (§3.4). So [R1] does not settle the question.
- ✅ Tonello–Farcot–Chaouiya [R2], by SAT: for n ≤ 5, every Boolean map with a cyclic attractor has a local negative circuit. An attractive cycle is a cyclic attractor, so **any and-net counterexample needs n ≥ 6**.
  - Appendix A of [R2] gives, for general maps and every n ≥ 6, constructions with an antipodal attractive cycle and no local negative circuit. These are not and-nets.
- ✅ Searches on 2026-12-11 found no later literature on the and-net question.
- ✅ **Counterexample from LtS PR #56, verified here.** n = 12, with vertices x_i, a_i, b_i for i ∈ Z/4 and indices mod 4:
  - x_i' = ¬a_{i+2} ∧ ¬b_{i+2}
  - a_i' = x_i ∧ ¬b_{i+1} ∧ ¬a_{i+2} ∧ ¬b_{i+2}
  - b_i' = x_i ∧ a_i ∧ ¬x_{i+2} ∧ ¬a_{i+2} ∧ ¬b_{i+2}

  The bit coding is x_i → bit i, a_i → bit 4+2i, b_i → bit 5+2i. The claimed 24-cycle, in states encoded as integers, is
  57, 59, 123, 115, 243, 227, 195, 199, 455, 454, 966, 902, 774, 782, 1806, 1804, 3852, 3596, 3084, 3085, 3101, 3097, 3129, 2105.

  My own checker (scratchpad `gene/mycheck/andnet_check.py`) re-typed the rules from the README text and did not use the PR's code. It confirms:
  - (i) the 24 states are distinct, consecutive states differ in one bit, and each state x has d(x, f(x)) = 1 with f(x) the next state. So this is an attractive cycle.
  - (ii) **no** local graph G(f)(x), over all 4096 x, contains a negative cycle. The test is SCC plus signed two-colouring.
  - (iii) as a by-product, f has **no fixed point**.

  The checker was validated on a negative control: adding a negative self-loop gives 1024 bad states. Sign convention: positive iff x_j = f_i(x), as in [R1].

  Unless the maintainers read the definitions differently, **the answer to Ruet's question is "no"**. The minimal dimension of such an and-net is open, somewhere between 6 and 12.

## 3. Key references

| tag | authors | title | year | venue | link | what I checked |
|---|---|---|---|---|---|---|
| R1 | P. Ruet | Negative local feedbacks in Boolean networks | 2015/16 (journal 2017) | arXiv (v3 Oct 2016); published in Discrete Appl. Math. 221 (2017) 1–17, doi:10.1016/j.dam.2017.01.001 (Crossref, second agent) | arXiv:1512.01573 | ar5iv: defs §2.1–2.3, Thm 1(5), Remark 1, §3.4, conclusion, bibliography |
| R2 | E. Tonello, E. Farcot, C. Chaouiya | Local negative circuits and cyclic attractors in Boolean networks with at most five components | 2019 | SIAM J. Appl. Dyn. Syst. 18(1):68–79 (confirmed via Crossref, doi:10.1137/18m1173988) | arXiv:1803.02095 | arXiv html: n ≤ 5 result, n ≥ 6 constructions, no and-nets |
| R3 | P. Ruet | Local cycles and dynamical properties of Boolean networks | 2016 (online 2014) | Math. Struct. Comput. Sci. 26(4):702–718, doi:10.1017/S096012951400036X | metadata confirmed via Crossref; content not opened |
| R4 | A. Richard, P. Ruet | From kernels in directed graphs to fixed points and negative cycles in Boolean networks | 2013 | Discrete Appl. Math. 161(7–8):1106–1117, doi:10.1016/j.dam.2012.10.022 | metadata confirmed via Crossref; content not opened |

## 4. Methods tried in the literature, and why they stall

- **Positive results** [R1, R3, R4] use the rigidity of and-nets: an and-net is determined by its signed global graph. For antipodal attractive cycles that graph is a chordless Hamiltonian negative cycle, which forces local negativity. For non-antipodal cycles the global graph is richer and the argument does not extend.
- **Negative constructions** [R1, R2] build counterexamples for general maps by "delocalizing" negative cycles, i.e. inserting vertices so that no negative cycle is active in one local graph. Ruet's and-net expansion destroys the attractive (deterministic) property of the cycle.
- PR #56 reports that its net was "found by searching rotational trajectories and satisfying their exact conjunction constraints" (claimed in PR #56). It keeps Ruet's Z/4 symmetry but with different literals, so the 24-cycle stays deterministic.

## 5. Computations, software, code, OEIS

- **My verification** of the PR #56 net takes about 1–2 s in pure Python. Script: scratchpad `gene/mycheck/andnet_check.py`. Results: cycle ok (24 distinct states), 0 states with a local negative cycle, 0 fixed points.
- **Partial-progress route** (now less relevant): exhaustive verification for n ≤ n_0. [R2] already gives n ≤ 5 for general maps, hence for and-nets, so new partial progress would start at n_0 = 6.
- **OEIS**: not applicable.

## 6. History on Left to Solve

- **Merged**: none.
- **Open**: **#56** (jaykobdetar-1). It gives the 12-dimensional and-net with the attractive 24-cycle and no local negative cycle, claim ["0","0"] (the implication is false).
  - The verifier uses parity reachability on (vertex, sign) pairs, which is equivalent to a negative closed walk and hence to a negative simple cycle.
  - CI: route success, evidence **failure**. From the job log (run 48651638092), the evidence step "completed with exit code 3", which is `biology_claim.py`'s "no machine-readable target, needs a maintainer" status. A bash `-e` step turned it into a failure.
  - So the red check reflects the missing `target`, not a failed run.
  - **Independently verified in this dossier.**
- **Closed**: #149 (ewre324): placeholder, withdrawn.
- **Conflicts**: none. The example is consistent with [R2], since n = 12 > 5, and with Theorem 1(5) of [R1], since the cycle is not antipodal.

## 7. Suggested first steps for an agent

1. **Review PR #56.** Re-verify with your own code, which takes about 30 lines.
   - Check that "attractive cycle" means a cycle in Γ(f) with d(x, f(x)) = 1 on it. A cycle in Γ is fine; it need not be a trajectory of the synchronous map, although here f(x) is exactly the next state.
   - Check the sign convention.
   - Then ask a maintainer to add a `target` (for example `inside`/`beat` semantics on a 0/1 indicator) or to merge by hand.
2. **New open sub-question**: the minimal dimension of an and-net with an attractive cycle and no local negative cycle, which lies in [6, 12]. Try:
   - Z/m-symmetric and-nets with 2 or 3 vertex types per site, for m = 3, 4 (n = 6, 8, 9);
   - deleting or merging vertices of the PR #56 net and re-checking.

   My own 2-minute random search over such symmetric families found no net with both "no fixed point" and "no local negative cycle" (see the companion dossier). Random sampling is too weak, so use trajectory-first constraint solving as PR #56 did.
3. The Lean route ("every and-net with an attractive cycle has a local negative cycle") is now moot, since it is false if #56 is right.

## 8. Pitfalls

- The sign convention: positive iff x_j = f_i(x). Reversing it swaps the meaning of "negative cycle".
- "Local" means within one G(f)(x). Negative cycles in the global graph are expected and allowed. PR #56 reports 1344 global negative simple cycles (claimed in PR #56, not checked).
- An attractive cycle requires **exactly one** unstable coordinate at **every** state of the cycle. A cyclic attractor with branching (as in Ruet's Theorem A net) does not qualify.
- Asynchronous dynamics: an arc x → x + e_i exists iff f_i(x) ≠ x_i. With d(x, f(x)) = 1 the successor is unique.
- There is no `target` in the problem file, so the checker can never auto-merge. Human review is required.

## 9. Data

Not applicable: this is a question about an idealised model; no dataset bears on it.

## Verification (second agent, 2026-12-12)
- References re-opened: 4 of 4 confirmed (R1, R2 via arXiv API + PDF; R3, R4 metadata via Crossref only). Corrections: R1 has a journal version, Discrete Appl. Math. 221 (2017) 1–17 (added); R2 venue now confirmed by Crossref; R3/R4 DOIs added.
- Numeric/textual claims spot-checked: Ruet's §3.4 sentence "We do not know whether and-nets with an attractive cycle must have a local negative cycle" and the conclusion question (arXiv v3 PDF) ✅; Thm 1(5) (antipodal case, cites [18] = MSCS 2016) ✅; Theorem A net is "not an attractive cycle, but almost" ✅; Tonello et al.: SAT unsat for n ≤ 5, examples for n = 6, appendix construction for n = 6 ✅.
- **PR #56 counterexample re-verified with a third, independent checker** (my own code, signed-parity reachability on (vertex, parity) pairs per local graph; rules re-typed from §2): the 24 listed states form an attractive cycle (distinct, Hamming-1 steps, f(x) = next state), 0 of 4096 local graphs contain a negative cycle, 0 fixed points; negative control (extra ¬x_0 in row x_0) gives 1024 bad states. Agrees with the first agent.
- PR history checked against the digest (#56 open, #149 closed placeholder) and results.json (no entry) ✅.
- Remaining unverified: contents of R3 and R4; the "1344 global negative simple cycles" figure from PR #56.
