# PC-5592 | A longer rotor heating window from time-resolved moments

**Lean supplement.** See the [proved components and remaining hypotheses](../../research-notes/chains-20261231/lean/README.md) and [comparison with the full question](../../research-notes/chains-20261231/lean/SCOPE.md). The full task remains open here.

Feng-Yuan Kuang · Huazhong University of Science and Technology · AI-assisted research note · 2026-12-31

Analytical research note. No Lean verification is claimed.

[Problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-005592/) · Denis Titov's [prior theorem](https://github.com/DTitovAI/physics-commons-research/blob/6b58fa2b3836ff2c345b1bfae769b3c9d6996949/pc-5592-kicked-rotors/proof.md), [moment argument](https://github.com/DTitovAI/physics-commons-research/blob/6b58fa2b3836ff2c345b1bfae769b3c9d6996949/pc-5592-kicked-rotors/moments.md) and [finite expansion](https://github.com/DTitovAI/physics-commons-research/blob/6b58fa2b3836ff2c345b1bfae769b3c9d6996949/pc-5592-kicked-rotors/expansion.md).

For Titov's drift-then-kick rotor map with fixed $I>0$, $J$, Gibbs inverse temperature $\beta>0$ and $T=2\pi/\omega$, uniformly in the ring size $L$, there are constants $A,C$ depending only on the fixed parameters such that at large frequency
$$
0\le h_t=\frac{\langle H_0\rangle_t-\langle H_0\rangle_0}{L}
\le C\omega^{-2},\qquad
t=nT\le\tau=\frac{\omega^3}{A^3(\log\omega)^5}.
$$
The earlier displayed choice of duration was asymptotic to $\omega^3/(\log\omega)^{36}$. The gain comes from retaining the time integral in the moment induction and separating the initial shift from the growing term in the stopping estimate. The logarithm of the formal pullback is truncated at energy order $m=\lceil\log\omega\rceil$, with interaction diameter at most $m+1$. This extends only the rotor part of the paired problem. The Bose–Hubbard bound in the prior theorem remains unchanged.

## A sharper hierarchy

I use the local inequalities (1) and (2) of the cited moment argument and the finite Taylor construction (A) of the cited expansion. Those identities precede the choice of truncation scales. The moment inequalities require only $a$ sufficiently large in the shift $s_q=aq$ and $s_q\le R=I/(8T)$, both satisfied up to $Q=\lceil(\log\omega)^2\rceil$. In particular their constants are independent of $A$. Write $M_q(s;t)$ for the site and ensemble average of $(s^2+p_i(t)^2)^{q/2}$, $E=1+\sup_{t\le\tau}M_2(1;t)$ at stroboscopic times.

On the auxiliary ring of length $l=\min(L,2n+3)$ stopped at first $|p_i|>R$, the proof of (3) gives for the corrected moment per site $Y$
$$
 (\mathbb E Y_{\rm stopped})^{1/Q}
 \le ((C Q)^3+C Q^2\tau)^{1/3}.
$$
Indeed $Y^{3/Q}$ increases at most $CTQ^2$ per step up to crossing, so Minkowski gives the stated inequality. Retaining the distinct powers here is crucial. By finite dependence and Markov,
$$
 \Pr\{|p_i(t)|>R\}\le 2l[C(Q+Q^{2/3}\tau^{1/3})/R]^Q.
$$
Since $l\le C\omega^4$ and the bracket is $O((\log\omega)^{-1/3})$, this is at most $\exp(-cQ\log\log\omega)$. For $3\le q\le m+4$, Cauchy–Schwarz and $|p_i(t)|\le |p_i(0)|+2|J|\tau$ give a contribution at most $e^{-Q}$ to the shifted $q$th moment on this event. The cost in the exponent is only $O(m\log\omega)$.

Set $b(t)=(m+10+t)^{1/3}$. I claim
$$
 M_q(s_q;t)\le (D q^{2/3})^q E b(t)^{q-2},\qquad 2\le q\le m+4 .
$$
As in (5), order five follows by summing (2) with the second moment, then orders three and four by interpolation. For $q\ge6$ the telescoped (2) and $(s_q/s_{q-3})^{q-3}\le e^3$ give the upper bound
$$
 (C q)^q+C q^3 T\sum_{j<n}\left[M_{q-3}(s_{q-3};jT)+e^{-Q}\right].
$$
The initial term fits with arbitrary fixed fractional slack by choosing $D$ large since $b(0)^3\ge q$ and $q^{2/3}$ is absorbed into an exponential constant. The exponentially small term fits as well. For the induction term use
$$
 T\sum_{j<n}b(jT)^{q-5}\le\int_0^t b(v)^{q-5}dv
 \le 3b(t)^{q-2}/(q-2).
$$
Its ratio to the proposed bound is at most $C D^{-3}q^3/[(q-2)q^2]$. This closes uniformly. Intermediate steps cost a bounded factor because kicks shift $p$ by $O(T)$ and $s_q=aq$.

## Truncation and energy

Let $B=b(\tau)$ and $Z=\omega/B\sim A(\log\omega)^{5/3}$. The coefficient argument of the cited expansion §2 costs $C^{k+1}(k+1)!$ per anchor for $k$ brackets of the kinetic and potential letters. The degree in momenta is at most $k$, as at least one potential letter is present. A product is bounded by the largest absolute momentum on the cluster raised to its degree, and summing over anchors costs a polynomial in $k$. Thus (B) improves for rotors to
$$
 E(C k^{5/3})^k B^{\max(k-2,0)}
$$
using the new moments. This also bounds the intermediate states in the integral remainder. Consequently (C) at $k=m+2$ bounds the one-period mean change of the effective energy divided by $LT$ by
$$
 E T^{k-1}(C k^{5/3})^k B^{k-2}\le E Z(C' k^{5/3}/Z)^k .
$$
Choose $A$ so large that $C' k^{5/3}/Z\le e^{-10}$ for all sufficiently large $\omega$. The rate is then at most $E\omega^{-8}$. The sum of endpoint corrections of orders $2,\ldots,m$ divided by $L$ is $O(ET^2)$ by factoring $T^2$ and summing $C r^{10/3}(C'TBr^{5/3})^{r-2}$ with the ratio bounded by $1/2$ after enlarging $A$.

Finally the first-order coefficient is $\sum_i p_i\partial_i V/(2I)$ for the cosine potential $V$. Its initial conditional Gaussian variance is bounded by $CL$. The time-$t$ relative entropy to the Gibbs law equals $\beta L h_t$ by volume preservation. Tilting by either sign of the first coefficient and optimizing gives its per-site expectation bounded by $C\sqrt{h_t}$. Telescoping therefore gives $h_t\le CT\sqrt{h_t}+CE(T^2+t\omega^{-8})$. Since $E\le C+2I\sup h_t$ by bounded potential per site, absorption proves the announced bound. No claim is made for a stretched-exponential duration.

---

[Research summary and checks](log.md) · [Chain research index](../../research-notes/chains-20261231/README.md)
