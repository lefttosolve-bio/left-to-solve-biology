# beta <= 20341/50000 = 0.40682: first moment over min-endpoint-sum canonical structures, dinucleotide tilt

**Result.** `run.py` certifies **beta <= 20341/50000 = 0.40682** (printed interval `["0", "20341/50000"]`; no lower
bound is claimed, the lower end is the trivial 0). Previous upper bounds: merged 4231/10000 = 0.4231 (kernl-1,
PR #64, recomputed in kernl-3); open PRs claim 51/125 = 0.408 (#197), 1466/3593 = 0.40802 (#215), 261/625 = 0.4176
(#236) and 20373/50000 = 0.40746 (#243). This bound is below all of them.

Model: x in {A,C,G,U}^n uniform, N(x) = maximum number of non-crossing pairs, pairs AU/UA/GC/CG/GU/UG, j - i >= 4.

## 1. Canonical structure and the rules it obeys

For each x fix one maximum structure M*(x), the largest in the order: (1) most pairs, (2) smallest endpoint sum
sum (i + j), (3) largest span sum sum (j - i), (4) any fixed tie-break. A *loop* is the exterior or the region
closed by a pair (p, q); its *items* are its unpaired positions and its child pairs, in order. M* obeys the
following rules. Each proof exhibits a valid structure (non-crossing, every pair spans >= 4, compatible letters)
that is strictly larger in the order, a contradiction.

* **S** two unpaired k < l of one loop with l - k >= 4 do not pair. (Add (k, l): one more pair.)
* **OP** in the loop of (p, q), an unpaired k with k - p >= 4 does not pair with x_p. (Replace (p, q) by (p, k):
  the items between p and k get enclosed, the later items move to the parent loop, q becomes unpaired; the endpoint
  sum drops by q - k.)
* **WL** for a child (c, d) of a loop and an unpaired u < c of the same loop, x_u does not pair with x_d.
  (Replace by (u, d); sum drops by c - u.)
* **XC** same setting with c - u >= 4: x_u does not pair with x_c. (Replace (c, d) by (u, c); the former interior
  of (c, d) and d join the loop; sum drops by d - u.)
* **XL** same setting, and k an unpaired position of the loop of (c, d) with k - u >= 4: x_u does not pair with x_k.
  (Replace (c, d) by (u, k). After removing (c, d) the positions between u and k are whole items of one merged loop,
  so (u, k) crosses nothing; u + k < c + d.)
* **EX** two children (a1, b1) left of (a2, b2) of one loop with a2 - b1 >= 4 do not have both x_a1 ~ x_b2 and
  x_b1 ~ x_a2. (Replace them by (a1, b2) and (b1, a2): same count, same endpoint sum, span sum larger by
  2 (a2 - b1).)
* **SL** (stem slide) for a child (c, d) whose left neighbour c - 1 is unpaired in the same loop, there is no h >= 1
  such that (c + t, d - t) are pairs for t < h, position d - h is unpaired, and x_{c-1+t} ~ x_{d-1-t} for t < h.
  (Replace the h pairs by (c - 1 + t, d - 1 - t): d becomes unpaired in the outer loop, c + h - 1 becomes the first
  position of the innermost loop and d - h stops being its last, so the innermost loop keeps its size >= 3; the sum
  drops by 2h. h = 1 is a case of XL.)

So u^N(x) <= sum over structures M with M compatible with x and all rules true of u^|M|.

## 2. Tilted first moment

Let rho(p, y) = RN[p][y] / 1000 > 0 (a 4 x 4 table, plus a row for the first letter), R(x) = rho(*, x_1)
prod_{i >= 2} rho(x_{i-1}, x_i). `run.py` checks exactly that prod_{p,y} RN[p][y] >= 1000^16, i.e. the mean of
log rho(X_1, X_2) under uniform letters is >= 0. Then by the law of large numbers (for the 1-dependent sequence
log rho(X_{i-1}, X_i)) P(R(X_n) < e^{-eta n}) -> 0 for every eta > 0. With
W_n = 4^-n sum_x R(x) sum_{M rule-abiding for x} u^|M| we get E[R(X_n) u^N(X_n)] <= W_n and, by Markov,
P(N >= q n) <= P(R < e^{-eta n}) + e^{eta n} u^{-q n} W_n.
If W_n <= Y z^-n and u^q z > 1, choose eta with e^eta < u^q z; both terms tend to 0, and since N/n <= 1/2,
lim E[N]/n <= q. The tilt suppresses strings rich in the promiscuous letters G and U (the idea of reweighting the
symbol types is that of open PRs #197/#215/#243; here it is extended from single letters to dinucleotides).

## 3. Automaton, positive system, certificate

Each loop is read left to right by a deterministic automaton; state (tau, X1, X2, X3, win, cnt, PF, prev, EXA, EXP,
sig, phi): tau = type of the closing pair (or exterior), win = last <= 3 unpaired letters of the current run,
cnt = min(3, positions read), PF = partners of unpaired letters at distance >= 4 (S, XC), X1/X2/X3 = partners of
the parent loop's unpaired letters left of this pair, split by distance so that k - u >= 4 is respected (XL),
prev = previous letter (tilt), EXA/EXP = forbidden sibling types for EX (EXP becomes active after 3 unpaired
positions or another child), sig/phi = the slide chain for SL (a child loop reports a class 1 if the slide
condition reaches it; the parent rejects class 1 at slide level 0 and passes it up through a stacked pair).
A child pair spans >= 5 positions, which the automaton uses for every distance bound. 147,593 states are reachable.

The weights (z rho(prev, y)/4 per letter, u z^2 rho(prev, a)/16 per pair (a, b) times its inner loop, which ends
with rho(prev, b)) make sum_n W_n z^n the least fixed point of a positive polynomial system L = F(L) in the unknowns
L[state, class]: every rule-abiding (x, M) is exactly one derivation, and Kleene iterates F^m(0) increase to it. F is
monotone, so any Y with F(Y) <= Y bounds it: W_n z^n <= Y_ext.

`run.py` computes the fixed point in floating point at z' = 0.1536, rounds every component up to an integer
multiple of 2^-48 (zero stays zero), and checks **F(Y) <= Y in exact integer arithmetic** at z = 15359/100000 < z'
(all 147,593 x 2 entries). Then it checks exactly 100^20341 * z^50000 > 1, i.e. u^q z > 1 for u = 100,
q = 20341/50000. Floats only choose Y.

## 4. Self-tests (in run.py, every run)

1. The canonical structure (exact interval DP for the order above) obeys every rule, 400 random strings, n <= 40
   (the lemma of section 1).
2. Running the built automaton on a concrete (x, M) accepts iff an independent direct implementation of the seven
   rules says yes: 3000 random pairs with n <= 45 (canonical structures and random structures with compatible pair
   letters; about 1100 accepted).
3. The exact series coefficients of the automaton, with the certified tilt and u = 3, equal the brute-force sum over
   all 4^n strings and all structures of R(x) u^|M| 4^-n over rule-abiding pairs, for n <= 7.

Outside run.py the same checks were run at larger scale: 40,000 random (x, M) pairs with n <= 49 (2,539 accepted)
and 3,000 canonical structures with n <= 59, with no mismatch.

## What is certified, what is not

Certified: beta <= 20341/50000, given the lemma of section 1 (proved above, and tested) and the standard
least-fixed-point / Markov / LLN argument of section 2. Not certified: any lower bound. The parameters (u = 100,
the tilt table, z) were tuned in floating point (scipy Newton solves and Nelder-Mead, not part of run.py).
Floating-point estimate of this model's threshold: about 0.40680.

Run time: about 27 s on one core (taskset -c 0), about 0.3 GB peak memory. Python 3.12, standard library and NumPy.

Builds on: andreasfp96-stack-1 (#18, first-moment generating function), kernl-1 (#64, canonical-structure loop
automaton and exact supersolution certificate), the letter-tilt idea of open PRs #197/#215/#243 and the
endpoint-sum canonical choice of #243. Model: Clote, Kranakis, Krizanc, Stacho, Discrete Appl. Math. 155 (2007).
No code was copied from other submissions.
