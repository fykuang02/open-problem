# The volume-speed net-charge rate of Riesz jellium is a signed capacity cost

Feng-Yuan Kuang (Huazhong University of Science and Technology)

[PC-4058](https://openrsi.foundation/openrsi-physics/commons/p/PC-004058/) · Research extension · Pending independent assessment

[PC-4058 in Lewin's survey context](https://arxiv.org/abs/2202.09240) asks about equality of bulk limits. [Denis Titov, #7348](https://github.com/OpenRSI-Foundation/physics-commons/issues/7348) gives a proposed proof and an exponential upper bound on rare charge probabilities. Here I derive the **matching local large-deviation cost including the shape-dependent coefficient**, conditional on the neutral variational recovery in that work. I specify the input because the prior result is an AI-checked research claim, not assumed independently refereed.

Write $D=L\omega$, where $\omega$ is a bounded smooth domain of volume one, $V=L^d$, $N=\rho V$ an integer, $d\ge3$, $0<s<d$, $T=\sqrt{VL^s}$. Keep the background $\rho1_D\,dx$ fixed. Use the question's energy and $1/n!$ convention, and let $F_L(n)$ denote either canonical free energy at fixed $\beta>0$ or minimum energy. Define
$$
 C_\omega=\inf_{\substack{g\in C_c^\infty(\omega;\mathbb R)\\\int g=1}}
 \frac12\iint |x-y|^{-s}g(x)g(y)\,dx\,dy .
$$
Allow both signs in this definition. This is not an identification with a minimization over positive probability measures.

### Claim under the stated input

For **every** $n=n_L$ with $(n-N)/T\to t\in\mathbb R$,
$$
 V^{-1}[F_L(n)-F_L(N)]\longrightarrow C_\omega t^2,\qquad 0<C_\omega<\infty .
$$
Consequently the net charge divided by $T$ under the fixed-$\mu$ grand Gibbs law has a large deviation principle with speed $V$ and rate $\beta C_\omega t^2$. In particular the logarithmic rate of $\{|n-N|\ge bT\}$ is $-\beta C_\omega b^2$ for every $b>0$. There is no central-limit assertion.

## 1. What is used from the earlier work

Denote a particle measure by $\nu$ and the discrepancy by $q=\nu-\rho1_Ddx$. Use Fourier phase $e^{-ik\cdot x}$, $d\bar k=dk/(2\pi)^d$, $\alpha=d-s$. In [#7348, §§2–3](https://github.com/OpenRSI-Foundation/physics-commons/issues/7348) the squared long-energy norm $\mathcal L_U(q)$ has multiplier
$$
 m_U(k)=\frac{2\pi^{d/2}}{\Gamma(s/2)}
 \int_U^\infty r^{\alpha-1} e^{-r^2|k|^2/4}\,dr,\qquad U\ge1.
$$
The full multiplier is $m_0=c_{d,s}|k|^{-\alpha}$, with the same integral starting at zero. Omitting the first $U$ scales reserves $\mathcal L_U/2$ in the energy. If $J_L$ denotes expected energy plus $\beta^{-1}[\mathrm{KL}(\mathcal Q\Vert\Pi_D)-V]$ for a trial law $\mathcal Q$, where $\Pi_D$ is unit Poisson, the following are the inputs. At zero temperature omit the entropy completely.

* The neutral value divided by $V$ tends to the stationary infimum $f$. The recovery direction in §4 of #7348 is the main external hypothesis.
* For $n/V\to\rho$ and $J_L=O(V)$ one has $\mathbb E\mathcal L_1=O(V)$ by the positive splitting, and
$$
 \lim_{U\to\infty}\limsup_L \frac{\mathbb E\mathcal L_U(q)}{2V}
 \le\limsup_L J_L/V-f.
$$
Indeed select a sequence approaching a proposed larger left side, with $U$ tending to infinity. Use the uniformly translated local limit and §3, (5), for every **fixed** integer cutoff on that sequence. Dropping the extra positive scales and sending the fixed cutoff to infinity gives at least $f$ in the complement, a contradiction. The positive splitting bounds energy below by $-O(n)$.
* For the final exponential tightness use §5, (9), namely $H-\mu(n-N)\ge cL^{-s}(n-N)^2-CV$ uniformly for large $L$.

## 2. Macroscopic lower bound

Write $\|\cdot\|_{\mathcal H}^2=\int m_0|\widehat{\cdot}|^2d\bar k$ on real distributions of finite homogeneous norm. This Hilbert space embeds continuously into tempered distributions by Fourier Cauchy–Schwarz. On distributions supported in $\overline\omega$, mass is pairing with a compact smooth plateau, hence is bounded by a constant times the norm. This gives strict positivity of $C_\omega$, and a smooth bump gives finiteness.

The infimum is unchanged if we permit all finite-norm distributions supported on $\overline\omega$ with mass one. To see this, localize by a finite smooth partition in interior and boundary charts. Multiplication by each compact smooth cutoff is bounded on $\mathcal H$. Indeed for Fourier output $|k|\le1$ the convolution is bounded by Cauchy–Schwarz against $|\xi|^\alpha$ and rapid decay, and $|k|^{-\alpha}$ is integrable there. For $|k|>1$ use $(|\xi|/|k|)^{\alpha/2}\le(1+|k-\xi|)^{\alpha/2}$ and Young's inequality. In a boundary graph chart translate that piece by a small distance in the inward vertical direction so its support lies strictly inside. The localized supports have positive margins to chart edges. Translation is strongly continuous by dominated convergence. Add the pieces and mollify inside, preserving mass. This proves the assertion also for distributions including boundary layers.

Consider the mean scaled discrepancy
$$
 \sigma_L=T^{-1}(x\mapsto x/L)_\#\mathbb E q .
$$
At fixed $U$, Jensen and scaling give
$$
 V^{-1}\mathbb E\mathcal L_U(q)\ \ge\
 \int m_{U/L}(k)|\widehat\sigma_L(k)|^2d\bar k .
$$
Smooth $\sigma_L$ by the Gaussian multiplier $\exp[-(U/L)^2|k|^2]$. The smoothed distributions are bounded in $\mathcal H$ if the displayed right side stays bounded, by the elementary lower estimate (2) in #7348. Take a weak limit $\sigma$. Its support lies in $\overline\omega$, and its mass is $t$, since the unsmoothed total variation is $O(V/T)$ and Gaussian tails at fixed macroscopic distance beat any power. On any fixed frequency ball, $m_{U/L}/m_0\to1$ uniformly apart from the irrelevant origin, by scaling the integral. Weak lower semicontinuity there followed by exhaustion yields
$$
 \liminf_L V^{-1}\mathbb E\mathcal L_U(q)\ge\|\sigma\|_{\mathcal H}^2\ge 2C_\omega t^2
$$
along a subsequence realizing the lower limit. Combine with §1 along a subsequence of optimal laws realizing the lower limit of $F_L(n)/V$. This proves the required lower bound whenever that limit is finite. A divergent negative limit is excluded by the splitting.

## 3. Recovery with exactly the requested count

Start with the optimal neutral law, or near minimizers to $o(V)$. Fix a smooth real $g$ of integral one as above, write $\Delta=n-N$, $t_L=\Delta/T$. Delete $M=\lceil AT\rceil$ particles chosen uniformly without replacement, where $A$ is fixed so large that $M/T+t_Lg$ stays strictly positive on $\omega$, and $M+\Delta>0$. This is feasible since $T=o(V)$. Add exactly $M+\Delta$ independent points with combined mean density
$$
 w_L(x)=V^{-1}\left(M+\Delta\,g(x/L)\right)1_D(x).
$$
If $u=1-M/N$ and $h_L=(\Delta/V)g(x/L)$ extended by zero, the new conditional mean discrepancy is $u q+h_L\,dx$. Distinct old points survive jointly with probability at most $u^2$. The new factorial pair density is at most $w_L\otimes w_L$. The microscopic pair kernel is positive, so expanding all particle and background terms gives
$$
 \mathbb E[H_{\rm new}\mid \nu]\le
 u^2 H_{\rm old}+u\langle q,v*h_L\rangle+
 \tfrac12\Delta^2 L^{-s}\|g\|_{\mathcal H}^2.
$$
Here $v(x)=|x|^{-s}$. In particular no diagonal approximation is needed.

The expected cross term is $o(V)$. On scales $0<r<U$ the kernel has finite integral for fixed $U$, so this part is bounded by $O_U(T)$ using the supremum of $h_L$ and total variation of $q$. On the remaining scales use Cauchy–Schwarz with $\mathbb E\mathcal L_U(q)$ and $\mathcal L_U(h_L)\le t_L^2 V\|g\|_{\mathcal H}^2$. By §1 the normalized first factor vanishes in the successive limits for a neutral minimizing sequence. Also $u^2\mathbb E H_{\rm old}=\mathbb E H_{\rm old}+o(V)$ by the splitting and entropy lower bound.

For the entropy compare with a reference kernel that independently retains each point with probability $u$ and adds a Poisson process of intensity $M/V$ on $D$. It maps $\Pi_D$ to Poisson intensity $a=u+M/V=1+O(T/V)$. On the actual fixed-count input, the extra conditional relative entropy for deleting exactly $M$ is at most $\log(N+1)$ since $M$ is a binomial mode. The addition count costs $O(T+\log V)$ by the Poisson formula, and the addition positions cost $O(T)$ because their density relative to uniform is bounded. Data processing and the chain rule control the new entropy relative to intensity $a$. Returning to unit intensity costs at most $|n\log a-(a-1)V|=O(T)$. This completes recovery after infimizing over $g$.

## 4. From sectors to probabilities

The sequential result implies uniform approximation on bounded $t_L$ sets by compactness. The fixed chemical term divided by $V$ is uniformly negligible there. On any such interval there are $O(1+T)$ counts, and the count lattice spacing tends to zero. Outside a growing compact interval, §1's coercivity and the Poisson mass bound $V^n/n!\le e^V$ give a summable Gaussian majorant with exponent $O(V)-c\beta Vt_L^2$. Maximizing sector weights on compact sets gives the closed-set upper bound and one approximating sector per point gives the open-set lower bound. The unconstrained normalization has its minimum at zero. These steps apply to positive finite $\beta$.

## Reproduction

Run `python -B check.py`. The rational test sums all deletion subsets and every placement of the new particles on a discrete positive-kernel example with a signed perturbation. It tests the recovery algebra, not the thermodynamic input. See [output](check_output.txt) and the [research record](log.md). Proof development, verification and drafting used OpenAI Codex.
