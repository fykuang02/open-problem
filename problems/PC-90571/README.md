# A local spectral-weight test for the robust Floquet lifetime

**PC-90571 · partial result.** A candidate must preserve at least half of its mass **weighted by a local spectral bound** on the arbitrarily long components of [Qian and Yu, #5429](https://github.com/OpenRSI-Foundation/physics-commons/issues/5429). The weights depend on the kick angles and the two neighboring bonds. There is a hierarchy of finite light-cone tests, and even the first forces a strict margin above one half in the unweighted percolation test.

## Test

Use the question's half-period convention. Write $x_j=h_j^x$, $z_j=h_j^z$ and $J_j$ for the bond between $j$ and $j+1$, with missing bonds zero. Suppose the claimed bound holds at radius one with strength $\epsilon$, decreased if necessary to at most 1. Take $0<\eta<\epsilon/8$. Round bonds within $\eta$ of $\pi\mathbb Z$ to that set and freeze sites with $x_j$ within $\eta$ of $2\pi\mathbb Z$ by rounding. Remove those sites and cut the rounded bonds to define intervals. For any fixed $B$ let $D_B$ be the sites in intervals of length greater than $B$.

At every site of $D_B$ independently choose a replacement $x'_j$ within $\epsilon/4$ of $x_j$. Use the rounded bond values $J'_j$. Put
$$
 a_j=-\cos x'_j,\qquad
 b_j=\cos^2 x'_j-\sin^2 x'_j\cos z_j\cos J'_{j-1}\cos J'_j.
$$
For any fixed $K\ge1$ define
$$
 w_K(a,b)=\min_{|\lambda|\le K}
 \left[1-2\lambda(1-a)+\lambda^2(3-4a+b)/2\right].
$$
Then for **every** such choice, including $N$-dependent choices,
$$
 \liminf_{N\to\infty}\frac1N\sum_{j\in D_B} w_K(a_j,b_j)\ \ge\ \frac12. \tag{1}
$$
The optimizer is the projection of $2(1-a)/(3-4a+b)$ onto the allowed interval if the denominator is positive. At zero denominator the weight is one. One can minimize over the allowed kick angle independently before taking the sum. Keeping $K$ finite avoids an unjustified uniform approximation at a perfect pulse.

In particular the first-moment version requires
$$
 \liminf_{N\to\infty}|D_B|/N\ge \frac{1}{2\cos^2(\epsilon/8)}>\frac12 .       \tag{2}
$$
A violation entails failure along a subsequence at cycle counts bounded independently of $N$, even for candidate lifetimes diverging arbitrarily slowly.

## One common drive

Rounding uses a static coefficient change in the appropriate half period. A bond rounded to an odd multiple of $\pi$ gives a product of two local $Z$ operators up to a phase. At an even multiple it is scalar. Frozen sites conserve $Z$ stroboscopically. Conditional on their signs, all active intervals evolve independently, with any surviving bonds to frozen sites becoming longitudinal shifts. These facts also hold for signs on two sides that coincide. Use the [short-interval detuning argument](https://github.com/QingyunQian/OpenProblemHunter/blob/32f4a5214626b5b7139c0bdbf3277c71114fc707/problems/PC-090571-advance/proof.md) on intervals of length at most $B$. The needed uniformity can be seen as follows.

Change the internal bonds, longitudinal fields and kicks there by amounts in $[-\epsilon/4,\epsilon/4]$. In each boundary sector the determinant of $I+\overline U\otimes U$ for this interval is real analytic in the coefficients. It is not identically zero, since in the unrestricted real continuation all kicks and internal bonds can be set to zero and longitudinal fields chosen to cancel the boundary factors. The cycle is then scalar. For finitely many sectors the nonvanishing sets have a dense open intersection. On the closed increment box the maximum over increments of the minimum singular value over sectors is positive. It depends continuously on the input coefficients by uniform continuity on compact sets. Compact bounded inputs, finitely many boundary types and lengths $\le B$ give a common lower bound $\delta>0$. Thus there is one choice working in every sector. Frozen-site observables already have signed frequency $\pi$.

No bond to a frozen site needs further change. Assign each changed bond to its left endpoint, each field to its own site. The changes at any center have total norm at most $\epsilon$ in either half and use radius one. This gives a single period-one perturbation, independent of the eventual offending cycle. In particular it does not alter the specified kicks or longitudinal fields of $D_B$.

## The spectral estimate

For a site use the probability measure $\mu_j$ on the circle giving the signed trace at $n$ as $\int\cos(n\theta)d\mu_j$. In a cycle eigenbasis, the weights are $2^{-N}|(Z_j)_{ab}|^2$ at eigenphase differences shifted by $\pi$. For frozen sites and short intervals the support has $|1-e^{i\theta}|\ge\min(2,\delta)$ by sector factorization. For the other sites the first two moments are $a_j,b_j$ above, calculated in the full normalized trace.

Indeed write $U=XD$ for the kick and diagonal half. The one-step Heisenberg image of $Z_j$ is $\cos x'_j Z_j+\sin x'_j D^*Y_jD$. The backward image is $\cos x'_j Z_j-\sin x'_j Y_j$. Their inner product gives the unsigned second moment. In the diagonal rotation the normalized overlap of $D^*Y_jD$ with $Y_j$ is the average cosine of $z_j+J'_{j-1}Z_{j-1}+J'_j Z_{j+1}$, equal to the product of cosines. Other sites' kick choices do not enter.

Use the same kernel at all sites,
$$
 F_M(\theta)=\left|M^{-1}\sum_{n=0}^{M-1}e^{in\theta}\right|^2.
$$
If every tested cycle through $M-1$ passes, the average of its integrals is at least $1/M+(1-1/M)/2$. This follows by expanding into cosines with nonnegative coefficients. Short and frozen components cost $O_\delta(M^{-2})$. For the others put $y=1-\cos\theta$. On $y\le M^{-1}$ we have $F_M\le1\le(1-\lambda y)^2+2K/M$ for $|\lambda|\le K$. On the rest $F_M\le2/(M^2y)\le2/M$. Hence the integral is at most $w_K+2K/M$. First take the lower limit in $N$ with fixed $M$, then send $M$ to infinity. This proves (1) without exchanging a thermodynamic limit with spectral projection.

The same proof works for any degree-$d$ real polynomial $P$ with $P(1)=1$ and coefficients uniformly bounded at fixed $d$. Use $P(\cos\theta)^2$ and a uniform derivative bound near one, and minimize separately per site. Only the first $2d$ signed moments are needed. Evaluate them for the constructed drive: iterating the two commuting layers enlarges each side of the support by at most one per cycle. This gives finite light-cone versions with no eigenvector calculation in the full system.

For (2) use $F_M\le(1+\cos\theta)/2+2/M$, by the same split. At each surviving site choose the angle to have distance at least $\epsilon/4$ from odd multiples of $\pi$. Thus $(1+a_j)/2\le\cos^2(\epsilon/8)$. The argument proving (1) gives (2).

## A separation from component counting

Use a long interval of fraction $11/20$ with all internal bonds $\pi/2$ and $\cos x=-4/5$, and isolate the remaining sites with zero bonds and perfect flip kicks. Take $z=0$ throughout. For small tolerances the long fraction exceeds one half and the array is not concentrated at ideal kicks. The first two unperturbed spatial averages exceed one half. Inside the interval $(a,b)=(4/5,16/25)$ and $K=2$ allows $\lambda=10/11$. Its weight is $9/11$. Thus (1) has left side $(11/20)(9/11)=9/20$, excluding the sequence. The first-moment bound at the original angles alone gives $(11/20)(9/10)=99/200$, also below half. To isolate the gain from the second moment, change the long fraction to $3/5$. Then these two bounds are respectively $27/55<1/2$ and $27/50>1/2$. Both constructions pass the unweighted component count.

The argument does not rule out arrays passing the full hierarchy. See [#4847](https://github.com/OpenRSI-Foundation/physics-commons/issues/4847) for instability near ideal pulses, [Huang](https://arxiv.org/abs/2309.05641) for the lifetime question, and [the spectral pairing study](https://arxiv.org/abs/2501.18760) for physical context. Run `python -I -B check.py` for full-matrix moment and kernel tests.
