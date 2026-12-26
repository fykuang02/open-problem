# PC-3544 · Centered positivity at the lower endpoint of the metastate quantile

**Partial theorem.** In the indecomposable mixed Ising setting below the [closed-interval quantile](https://openrsi.foundation/openrsi-physics/commons/p/PC-003544/) is nondecreasing. In particular
$$
 q(0)=\mathbb E_J[\rho_J(\sigma_0)^2]\le \inf\operatorname{supp}P .
$$
This lower bound is on pure-state pair overlaps inside one Gibbs state, including the case where the pair law has no mass at its lower endpoint. The proof uses positivity after subtracting a predictor built from local disorder. It needs neither ultrametricity nor a hypothesis about how often many different pure states have nearly equal weight.

[Newman, Read and Stein, Sec. V A](https://arxiv.org/pdf/2204.10345#page=19) ask about the endpoints. [Read, Corollary 3 and Sec. VII](https://arxiv.org/pdf/2406.13071) supplies self-overlap constancy in this setting and explains the difference between a lower bound on the Gibbs-state mean overlap and one on individual pure pairs. The additional input is [Panchenko's dimension-uniform version of Talagrand's positivity principle, Theorem 1](https://arxiv.org/pdf/0708.2453#page=2).

## 1. Hypotheses and finite changes

Take positive finite inverse temperature, independent stationary couplings on all finite nonempty spin monomials, summable expected absolute interaction per site, and marginal supports without isolated points. Deterministic terms may be included in the couplings. Write $\nu$ for the disorder law, $\kappa_J$ for the translation- and finite-coupling-change-covariant metastate, and $\rho_J$ for its average. Assume extremality of $\nu(dJ)\kappa_J(d\Gamma)$ under these two covariances. These extra hypotheses concern the actual limiting state system. In particular the availability of arbitrary finite monomials is stronger than nearest-neighbor disorder alone.

Let $F$ be a bounded measurable function of $J$ and $b$ spin configurations, invariant under simultaneous translations and unchanged under any finite change of the couplings at fixed configurations. Then for almost every $J$,
$$
 \int \kappa_J(d\Gamma)\,(\Gamma^V)^{\otimes b}(F)
 =\int\kappa_J(d\Gamma)\,\Gamma^{\otimes b}(F),
 \qquad d\Gamma^V=e^V\,d\Gamma/\Gamma(e^V) .                    \tag{1}
$$
This holds simultaneously for every finite spin function $V$, so the coefficients can subsequently be chosen using $J$ and independent randomness, but they must be common to all $\Gamma$ at this $J$.

Indeed the right side is almost surely constant by translation ergodicity of the independent disorder. Fix a finite list of monomials. Condition on the outside disorder and take a typical base vector of the listed couplings. For product-almost every replacement vector, covariance gives the same constant after tilting by the linear combination of monomials whose coefficients are $\beta$ times the shifts. The averaged function is real analytic in the replacement vector. On compact real sets the denominators stay uniformly positive over $\Gamma$ and remain nonzero on a sufficiently small complex neighborhood. Each marginal full-measure set has accumulation points in the real line. Successive one-variable continuation and Fubini give constancy everywhere. Take the intersection over the countably many finite lists. The spin monomials span the functions on each finite spin cube. This proves (1). The finite-shift method is related to [Titov's overlap argument for Gaussian components](https://github.com/OpenRSI-Foundation/physics-commons/issues/1810) and the related general-support argument for PC-7387. Only the elementary identity just proved is needed here.

## 2. Projecting onto a local predictor

Choose any measurable $f(J)\in[-1,1]$ depending on finitely many bonds. Write $f_x=f(\tau_x J)$, with the shift taking site $x$ to the origin. In centered cubes $B$ define the limits
$$
 R(s,t)=\lim_B |B|^{-1}\sum_{x\in B}s_xt_x,\qquad
 A(J,s)=\lim_B |B|^{-1}\sum_{x\in B}f_x s_x .
$$
They exist almost surely under the joint laws by the ergodic theorem and are unchanged by finite coupling or spin changes. Set them to zero where the respective limits fail. Under independent configuration draws in the same $\Gamma$, $R$ has law $P$. To see this, sample pure components first. The spatial limit is separately tail measurable and hence constant almost surely given the two pure components by tail triviality and independence. Bounded convergence identifies that constant with the spatial overlap of their magnetizations.

In fact
$$
 A(J,s)=a_f:=\mathbb E_J[f(J)\rho_J(\sigma_0)]\quad\text{almost surely}.      \tag{2}
$$
Use (1) with $F=A$ and take $V$ to be the finite empirical average defining $A$. Bounded convergence at fixed typical $J$ yields
$$
 \int \left(\frac{\Gamma(Ae^A)}{\Gamma(e^A)}-\Gamma(A)\right)\kappa_J(d\Gamma)=0 .
$$
The integrand is nonnegative by the independent-copy covariance formula and strictly positive unless $A$ is $\Gamma$-almost surely constant. Its constant value in each state is $\Gamma(A)$. This statistic is translation invariant and invariant under finite coupling changes with the corresponding Gibbs tilt, since absolute continuity preserves the almost sure constant. For an everywhere invariant version use the essential supremum under $\Gamma$ of the bounded function $A(J,\cdot)$. Extremality forces a deterministic value: otherwise conditioning on a nontrivial level event preserves both covariances, with its conditional probability given $J$ constant by ergodicity. Taking expectation proves (2).

## 3. Positivity in each centered window

Initially take $|f|\le1-\delta$ for some $\delta>0$. Associate to each spin pattern in $B$ the unit vector
$$
 z_B(s)=\frac{(s_x-f_x)_{x\in B}}{\|(s_x-f_x)_{x\in B}\|_2}.
$$
For independent replicas $s,t$ in $\Gamma$, the centered numerator per site
$$
 D_B=|B|^{-1}\sum_{x\in B}(s_x-f_x)(t_x-f_x)
 \ \longrightarrow\ D=R(s,t)-2a_f+\mathbb E_\nu f^2                  \tag{3}
$$
almost surely by (2) and ergodicity of $\nu$.

Fix $\epsilon>0$. For every probability on the unit sphere, Panchenko's theorem gives a common random perturbation $g$ such that two independent draws from the probability reweighted by $e^g$ have probability at most $\epsilon$, averaged over $g$, of inner product at most $-\epsilon$. The intensity $v=v(\epsilon)$ is independent of dimension and of the probability. Explicitly the field is a sum over $p\ge1$ of independent Gaussian tensors evaluated on $z^{\otimes p}$, multiplied by $v2^{-p}x_p$, with independent uniform $x_p\in[0,1]$. Conditional on these coefficients its variance at each point is at most $v^2$. We evaluate it at only finitely many points per window.

Use the tilt $V=g(z_B(s))$. For fixed $J$ it is a finite spin function common to all $\Gamma$. Apply the positivity theorem to the image of each $\Gamma$ on the sphere. Since the product of the two norms in the denominator is at most $4|B|$, the tilted probability of $D_B\le-4\epsilon$ averaged over all randomness is at most $\epsilon$.

Equation (3) still holds in probability under these window-dependent tilts. Indeed the pair density relative to $\Gamma^{\otimes 2}$ is bounded by $\exp(V(s)+V(t)-2\Gamma(V))$ by Jensen. The exponent has conditional Gaussian variance at most $16v^2$, so the second moment of the density is at most $e^{32v^2}$, uniformly in the window. Cauchy–Schwarz transfers convergence in probability at fixed $\epsilon$.

Apply (1) to $F=1_{\{D\le-5\epsilon\}}$, a test of the limiting overlap with deterministic offsets. The original event probability equals the tilted one and is thus at most $\epsilon+o_B(1)$. Taking first the window limit and then $\epsilon\downarrow0$ gives
$$
 \inf\operatorname{supp}P\ \ge\ 2a_f-\mathbb E_\nu f^2
 =q(0)-\mathbb E_\nu\!\left[(f-\rho_J(\sigma_0))^2\right].            \tag{4}
$$
This quantitative bound holds for every such local predictor. Use conditional expectations of $\rho_J(\sigma_0)$ on increasing finite bond lists, multiplied by $1-1/n$, $n\ge2$. Martingale convergence sends the last term to zero. Approximating by local functions was important: the MAS magnetization itself need not be invariant under changes of distant couplings.

## 4. Upper endpoint and limits

By Read's single-replica constancy result cited above, pure self-overlap is almost surely $q(1)$ under these hypotheses. The finite-window Cauchy–Schwarz inequality therefore gives $\sup\operatorname{supp}P\le q(1)$. This and (4) settle both endpoints for this class. The inequalities also pass to any ordering-field limit in which the pair measures converge weakly and both numerical endpoints converge to the endpoints of the limiting system, by testing open intervals outside the limiting bounds. That compatibility of endpoints does not follow just from local weak convergence.

For a decomposable metastate the deterministic projection step may fail. For nearest-neighbor-only interactions the finite perturbation in Section 3 generally uses unavailable monomials. The unrestricted ordering-field question remains open here.

Run `python -B -I -X utf8 check.py` with the standard library. The [check](check.py) tests the predictor loss formula, localization of the centering, and failure of mean-only comparisons in a finite control. [Output](check_output.txt) · [Record](log.md).

## Reproducing the local checks

Run the following command in this directory with python 3.14.0. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
