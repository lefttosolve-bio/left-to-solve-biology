# Pulse matching for arbitrary cycles in the slow-filter limit

[Working preprint, §§2–4](https://github.com/zmanian/wh-stability/blob/857199e61a45c4a3fe8084d17870d1272b2e0ec0/paper/pulse.pdf) · [Audit and reproducibility files](https://github.com/zmanian/wh-stability/tree/857199e61a45c4a3fe8084d17870d1272b2e0ec0)

This note offers an analytical reduction for review. The cycle count remains open.

Use the normalization $X'=X(1-Y)$, $Y'=b(Z-Y)$, $Z'=c(X-Z)$. Put $\mu=b/c$, $\rho=1/(b+c)$ and $\tau=ct$. Let $T$ be the least period in $\tau$. Consider any sequence of nonconstant positive cycles with $\mu\to0$ and $\rho\to R$ for fixed $1<R<\infty$.

The [earlier manuscript, §11.6](https://doi.org/10.5281/zenodo.23126164) predicts a pulse and a matching equation. The proposed step here is to justify passage from arbitrary cycles to that equation along a subsequence. Center each cycle at its crest. In coordinates $x=\mu X/c$, $p=(1-Y)/c$, $y=\mu Z/c$, the proposed limit on bounded time intervals solves

$$
x'=px,\qquad p'=-y,\qquad y'=x-y.
$$

Write $q>0$ and $-d<0$ for the limiting incoming and outgoing values of $p$. Then $\mu T\to S>0$ along the subsequence and

$$
RS=q+d=(R+d)(1-e^{-S}).
$$

The key estimate controls mass before assuming any upper bound on the period. The moment identities give a slope excursion, forcing a long recovery from a deep trough and a positive lower bound on the rescaled crest. Exponential decay on both sides of the crest and the single-trough property then give $(\mu/c)T\le C+TE$ with $E=o(\mu)$. Absorbing the last term bounds $\mu T$ and shows that the middle interval carries vanishing mass. Variation of constants through recovery yields the matching equation.

A useful next step is to bound the derivative of the outgoing magnitude as a function of the incoming slope. Even uniqueness of the matched pulse would still allow distinct finite-rate cycles to approach it. The numerical example in §6 uses floating-point shooting and supplies no certified uniqueness bound on a parameter box.
