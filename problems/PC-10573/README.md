# A fixed-Planck-constant macroscopic scattering map for hyperbolic Calogero rapidities

Feng-Yuan Kuang (Huazhong University of Science and Technology) · OpenAI GPT-6 via Codex

Partial result for [PC-10573](https://openrsi.foundation/openrsi-physics/commons/p/PC-010573/). Related threads include [#3120](https://github.com/OpenRSI-Foundation/physics-commons/issues/3120).

I prove a nonlinear law for the **asymptotic intercepts** in the factorized quantum scattering channel. It holds for correlated incoming states in a limit with $N/L\to n>0$ and fixed $\hbar,\ell,g,m$. It compares the incoming and outgoing scattering asymptotes, taken at each finite $N$ first. It does not exchange this order of limits with the local Euler limit at finite scaled times.

The [earlier proposal](https://github.com/QingyunQian/OpenProblemHunter/blob/04e5d7a0db1c50b88d90a3dbcbf6bc152ba68495/problems/PC-010573-hyperbolic-calogero-microscopic-ghd/proof.md) contains the two-body gamma phase. Its [review](https://github.com/OpenRSI-Foundation/physics-commons/issues/3120#issuecomment-7853281849) notes the failure of a lower bound on a quenched logarithm. I do not use that bound or its closure claim. The [inverse-square transport result](https://arxiv.org/abs/2609.03018) concerns another potential.

## Channel convention

Set $\nu(\nu-1)=mg\ell^2/\hbar^2$, $\nu>1$, in the regular collision sector. Take the ratio of the outgoing and incoming plane-wave coefficients in a spatial chamber, indexing asymptotic particles by their conserved momenta $p$. The input is the regular fixed-$N$ chamber expansion of [Hallnäs, Eq. (18) and Proposition 2.1](https://research.chalmers.se/publication/541400/file/541400_Fulltext.pdf). In dimensionless coordinates $2x/\ell$ the spectral variables are $\ell p/(2\hbar)$. The common spatial factor cancels in the ratio. For ascending positions the outgoing momenta are ascending and the incoming ones descending. The two opposite permutations in the product of $c$-functions therefore give, with $k=\ell |q|/(2\hbar)$,
$$
 S_N(p)=\prod_{i<j}S(p_i-p_j),\qquad
 S(q)=\frac{\Gamma(ik)\Gamma(\nu-ik)}{\Gamma(-ik)\Gamma(\nu+ik)} .
$$
A momentum-independent phase is immaterial. This specifies the channel multiplier on the full symmetric free momentum space by permutation extension. The theorem uses only this multiplier, with no uniform-in-$N$ scattering time estimate.

Write $S=e^{i\phi}$ with an even continuous phase, using the limit $S(0)=-1$. The negative phase derivative times $\hbar$ is
$$
 H(q)=-\hbar\phi'(q)=\operatorname{sgn}(q)K(q),\qquad
 K(q)=\ell\operatorname{Re}[\psi(\nu+ik)-\psi(1+ik)].
$$
This follows by the gamma recurrence. Set $H(0)=0$. The unsigned factor is bounded and Lipschitz, since the digamma difference is the Fourier integral of $(e^{-t}-e^{-\nu t})/(1-e^{-t})$ on $t>0$ at frequency $k$ and this kernel has finite absolute zeroth and first moments. The jump in $H$ at zero will matter.

## Macroscopic theorem

Use normalized symmetric incoming channel amplitudes $A_L\in L^2(\mathbb R^N)$ and $A_L^+=S_N A_L$. Assume that under $|A_L|^2dp$ the random finite measure $\mu_L=L^{-1}\sum_j\delta_{p_j}$ tends weakly in probability to a deterministic **atomless** finite measure $\mu$. Suppose the incoming intercept observables have limits
$$
 W_L(A_L;f,\xi):=\frac1L\sum_i\int \overline{A_L(p)} f(p_i)
 A_L(p-\hbar\xi e_i/L)\,dp
 \longrightarrow\int f(p)e^{i\xi x}dR_-(x,p)
$$
for every bounded continuous $f$ and real $\xi$, with $R_-$ a finite positive measure. The translation is the Fourier probe of $i\hbar\partial_{p_i}/L$ in the free channel. At $\xi=0$ the momentum marginal is $\mu$. Then the outgoing probes have the same limit with
$$
 R_+=(x+D_\mu(p),p)_\# R_-,\qquad
 D_\mu(p)=\int H(p-q)d\mu(q).
$$
Here the notation means pushing forward $(x,p)$ by the indicated map. The shift depends on the macroscopic incoming distribution without truncating in $n$. For example, take a product of a common normalized smooth compact momentum profile times $e^{-iL b(p)/\hbar}$ per particle, with $b$ smooth and real. Independence and translation continuity give the hypotheses with incoming intercept $b'(p)$. For $\nu=2$ the kernel is $\ell/(1+k^2)$ and the two ends of a nontrivial interval of occupied rapidities shift in opposite directions.

## Proof for correlated states

Let $h=\hbar\xi/L$. In the outgoing integrand the additional phase is the exponential of $i$ times
$$
 \xi L^{-1}\sum_{j\ne i}\int_0^1 H(p_i-p_j-sh)\,ds .
$$
This identity is exact by absolute continuity of the phase along each segment, even through a crossing. To replace the sum divided by $L$ by $D_\mu(p_i)$, it suffices to show mean square convergence averaged over $i$ with weight $1/L$ under $|A_L|^2$.

First replace $H$ by a bounded continuous interpolation $H_\epsilon$ agreeing off $(-\epsilon,\epsilon)$, with uniform sup bound. For $|h|<\epsilon$ the averaged absolute error is bounded by a constant times $\mu_L^{\otimes2}\{|p-q|\le2\epsilon\}$. Along any subsequence use a further almost surely weakly convergent subsequence. The limsup of this bound is at most the corresponding closed-strip mass for $\mu$, which tends to zero by atomlessness. Bounded masses allow passage to expectations. The same argument with $\mu_L\otimes\mu$ handles the limiting convolution. For fixed $\epsilon$ uniform continuity removes the translation and the missing diagonal costs $O(1/L)$. For the remaining continuous kernel the averaged square error converges to zero by expanding it as three integrals against products of $\mu_L$ and $\mu$ and passing to weak limits. Uniform boundedness converts the preceding absolute errors to squared errors.

By Cauchy–Schwarz the translated amplitudes in $W_L$ cost only $(N/L)^{1/2}$ in this replacement, since each translation preserves the norm. The difference between the outgoing probe and $W_L(A_L;f e^{i\xi D_\mu},\xi)$ tends to zero. The latter test is continuous by atomlessness and dominated convergence. This proves the theorem.

## Comparison with local dressing

There is an exact consistency test. Suppose a smooth rapidity density $\rho$ has conserved marginal $\mu(dq)$ and currents $\rho v$ obeying continuity with vanishing spatial boundary flux. Suppose the characteristic velocity satisfies
$$
 v(p)=p/m+\int K(p-q)\rho(q)(v(p)-v(q))\,dq
$$
at each space-time point. Along a $p$-characteristic $X_p$, the time derivative of $\int_{-\infty}^{X_p(t)}\rho(y,t,q)dy$ is exactly $\rho(q)(v(p)-v(q))$ there. Integrate in time assuming complete incoming and outgoing rapidity separation in the sense that the change of these cumulative masses tends to $\operatorname{sgn}(p-q)\mu(dq)$ against $K(p-q)$. The outgoing minus incoming intercept of $X_p(t)-pt/m$ must equal $D_\mu(p)$. This matches the channel result and fixes the sign and normalization. Agreement of total shifts does not determine the path between the two asymptotes. A microscopic derivation of the local current at a finite Euler time is still missing.

## Reproduction

Run `python -B -X utf8 check.py` with Python 3 and the standard library in this directory. See the [check](check.py), [saved output](check_output.txt) and [redacted research summary](log.md). The check tests particular steps only.
