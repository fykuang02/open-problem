# An independent linear-time canonical sampler for a stealthy strip

Feng-Yuan Kuang · Huazhong University of Science and Technology

[Physics Commons PC-4158](https://openrsi.foundation/openrsi-physics/commons/p/PC-004158/) · Partial result

## Scope and cost

For a two-dimensional family with fixed density and $\chi\to 0.30$, I give independent samples of the exact $T\downarrow0$ canonical law in expected $\Theta(N)$ operations and $O(N)$ storage. This counts independent uniform real draws and elementary real functions as constant-cost operations. The [reference program](check.py) uses floating point and a seeded pseudorandom generator. There is no bit-complexity or finite-precision total-variation claim.

The limitation is geometric. One period stays fixed. Axial coordinates crystallize and transverse coordinates are a disordered closed chain of unit phasors. The construction does not give the disordered bulk ensemble for growing squares. Its probabilistic part is an unweighted sampler for independent planar unit steps conditioned on exact return, with a cost bound even for even $N$.

## 1. Reducing the canonical limit

Choose $N\ge7$ and periods

$$
 L_y=2\pi/K,\quad L_x=(3N/5)L_y,\quad
 m=\lfloor 3N/5\rfloor .
$$

The only constrained pairs are axial harmonics 1 through $m$ and transverse harmonic 1. The inclusion of the cutoff sphere is essential. Thus $\rho=5K^2/(12\pi^2)$ and $0<\chi=(m+1)/(2(N-1))<1/2$. This also works with $3/5$ replaced by any fixed number in $[1/2,1)$ for all sufficiently large $N$. The weight on every constrained mode may be any strictly positive number.

Write $z_j=e^{2\pi i x_j/L_x}$ and $\theta_j=2\pi y_j/L_y$. At all temperatures the two coordinate lists are independent since the configurational energy splits into a sum of positive multiples of squared mode amplitudes plus a constant. For the axial list, the vanishing power sums imply that elementary symmetric functions $e_1,\ldots,e_m$ vanish by Newton's identities. Since $e_{N-j}=e_N\overline{e_j}$ and $2m\ge N-1$, all intermediate coefficients vanish. The roots form a rotated regular $N$-gon, which indeed kills all required modes. Every limiting measure is supported there by concentration on minima on a compact space. Shift and label symmetries act transitively, so its unique law is a uniform shift within one spacing and a uniform permutation. Sample these independently of the transverse list.

For the latter let $e(t)=(\cos t,\sin t)$, $S=\sum_j e(\theta_j)$ and $\mu$ denote product uniform angles. Write $f_n$ for the planar density of a sum of $n$ independent steps. For $n\ge5$ it is bounded and continuous, by Fourier inversion of $J_0(|\xi|)^n$ and the $O(t^{-1/2})$ Bessel bound. Also $f_N(0)>0$ by a regular polygon and the submersion theorem. The normalized Gaussian weight on $S$ at low temperature therefore yields the conditional measure

$$
 \nu/f_N(0),\qquad \nu(d\theta)=\delta^{(2)}(S)\,\mu(d\theta).
$$

For clarity about singular zeros, in the Gaussian approximation any specified pair has limiting density relative to its product angles given by
$f_{N-2}(-e(\theta_i)-e(\theta_j))/f_N(0)$, uniformly by continuity and approximate identity convolution. Hence no subsequential limit charges a parallel or antiparallel specified pair. Away from that null set, changing the two angles to the sum is locally regular and gives the displayed delta formula. This proves uniqueness including the case of even $N$.

## 2. A tilted prefix with an exact correction

Generate $N-6$ steps before the closure. Unbiased steps would usually leave a residual of order $\sqrt N$, giving at best order $1/N$ success. Instead precompute

$$
 a_6=1/36,\qquad a_r=a_{r-1}(1-a_{r-1}),\quad 7\le r\le N .
$$

Let $r$ count remaining steps, initially $N$, and let $s_r$ be the current sum, initially zero. For $r>6$ put $a=a_{r-1}$ and $x=2a|s_r|$. The following subprobability step, restarting the **whole attempt** on failure, has density relative to the uniform angle

$$
 \exp(-2a s_r\cdot e(t)-a^2|s_r|^2).
$$

1. Draw a Poisson count of mean $x^2/4$ and survive count $j$ with probability $1/j!$. Implement this by exponential arrivals up to $x^2/4$, surviving arrival $i$ with probability $1/i$ and stopping at the first failure. The survival probability is $e^{-x^2/4} I_0(x)$ by the power series.
2. Given survival, propose uniform angles until one passes a coin of probability $\exp[-x-2a s_r\cdot e(t)]$. This conditional density is $\exp[-2a s_r\cdot e(t)]/I_0(x)$. Set $s_{r-1}=s_r+e(t)$.

The expected number of exponential draws is at most $\sum_{j\ge0}1/j!=e$. Counting the second step only when reached, the expected number of proposals is $\exp(x-x^2/4)\le e$. No Bessel evaluation enters the sampler.

The log step density is exactly $a-a|s_{r-1}|^2+a_r|s_r|^2$. Therefore the whole prefix density is $\exp(\sum_{j=6}^{N-1}a_j-a_6|s_6|^2)$. Restart for $|s_6|\ge6$, a null boundary for a closed sample, and otherwise retain with probability $\exp[a_6(|s_6|^2-36)]$. On all feasible prefixes this leaves a constant multiplier

$$
 C_N=\exp\left(\sum_{j=6}^{N-1}a_j-1\right).
$$

Since $1/a_{j+1}-1/a_j=1/(1-a_j)$ is between 1 and $36/35$, $a_N=\Theta(1/N)$ and $\sum a_j^2<\infty$. Telescoping $\log(a_{j+1}/a_j)=-a_j+O(a_j^2)$ proves $C_N=\Theta(N)$.

## 3. Three pairs handle the terminal singularity

Partition the last six labels into three fixed pairs. At closure denote their absolute sine differences by $D_i=|\sin(\theta_{i,1}-\theta_{i,2})|$. Choose a pivot pair $i$ uniformly. For each other pair sample a uniform first direction and an angular difference with density $D^{-1/2}/Z$ relative to uniform, where

$$
 Z=\int_0^{2\pi}|\sin t|^{-1/2}\frac{dt}{2\pi}
   =\frac{\Gamma(1/4)}{\sqrt{\pi}\Gamma(3/4)}.
$$

An elementary rejection draw uses $d=(\pi/2)U^2$ for uniform $U$, acceptance $\sqrt{2d/(\pi\sin d)}$, and a uniform choice of the four angles at distance $d$ from the nearest multiple of $\pi$. The coin lies between $\sqrt{2/\pi}$ and one.

The pivot must sum to the negative residual $w$ after those four angles. Restart if $|w|\notin(0,2)$. Otherwise use $\arg w\pm\arccos(|w|/2)$ in uniformly random order. The absolute Jacobian of the ordered two-angle sum is $D_i$. Each solution has mass factor $1/[(2\pi)^2D_i]$ in the disintegration of $\nu$, while the proposal assigns probability $1/2$. Averaging the three proposals gives density with respect to $\nu$

$$
 C_N\frac{2\pi^2}{Z^2} B,\qquad
 B=\frac13\sum_{i=1}^3 \frac{D_i}{\sqrt{D_jD_k}},
 \qquad \{i,j,k\}=\{1,2,3\}.
$$

The three summands before averaging have product one. Thus $B\ge1$ even arbitrarily close to collinearity, with the zero sets already excluded in section 1. Accept with probability $1/B$ and otherwise restart from scratch. The tilted nonpivot laws supply the integrable singularities needed for this inequality. Choosing a pivot and ignoring its coarea weight would change the law.

The success probability per attempt is exactly

$$
 p_N=C_N\frac{2\pi^2}{Z^2}f_N(0),\qquad
 f_N(0)=\frac1{2\pi}\int_0^\infty t J_0(t)^N\,dt
       \sim\frac1{\pi N}.
$$

For the asymptotic, use $J_0(t)=1-t^2/4+O(t^4)$ near zero, rescale by $\sqrt N$, and dominate by a Gaussian there. Away from zero the absolute value has supremum strictly below one and the fifth power is integrable with radial weight. Thus $p_N$ is bounded below for large $N$ and is positive for each allowed $N$. Each attempt costs $O(N)$ in expectation. Renewal gives the claimed linear expected work per independent draw, including rejected attempts. Outputting the list costs at least linear work.

## 4. Canonical weight tests

[check.py](check.py) runs with Python's standard library. The [output](check_output.txt) tests every constrained mode at $N=24,101$ and a subset of axial modes plus the transverse constraint at $N=100000$. The observed maximum tested structure factor was below $10^{-16}$. The large draw took 72 attempts and serves only as an implementation test.

For an independent weight benchmark, let $M_2=\mathbb E\cos(2(\theta_i-\theta_j))$ for any distinct indices. Fourier inversion with two inserted angular harmonics gives

$$
 M_2=\frac{\int_0^\infty tJ_2(t)^2J_0(t)^{N-2}\,dt}
            {\int_0^\infty tJ_0(t)^N\,dt},\qquad
 \mathbb E\,\frac{|\sum e^{2i\theta_j}|^2}{N}=1+(N-1)M_2 .
$$

The program tests this statistic, $M_2$ restricted to the three designated pairs, and the attempt count against $1/p_N$. The second harmonic distinguishes the canonical law from, for example, independent antipodal pairs at even $N$, which would give mean 2. Simpson quadrature on $[0,8]$ with 2048 and 4096 panels agreed to $2\cdot10^{-9}$ in $f_N(0)$ and $M_2$ for the two benchmark sizes. This is numerical validation without a certified quadrature error. All six empirical means differed from the respective references by less than two estimated standard errors. Rounding effects in the sampler and numerical integration are separate from the exact-real proof.

## Context

[Ground states, part I](https://arxiv.org/pdf/1508.04749) and [the cross-dimensional study](https://arxiv.org/pdf/2404.16819) motivate the distinction between entropic sampling and quenching. The [large-system quench study](https://arxiv.org/pdf/2304.09139) and [nearest-state question](https://arxiv.org/abs/2609.22365) target different measures. [Cantarella and Schumacher, CoBarS](https://arxiv.org/abs/2310.19134) already give a general reweighted polygon sampler via conformal closure. The argument here specializes to planar unit edges and the delta-conditioned probability arising from this canonical limit. It uses a killed tilted walk, three random-pivot proposals and exact rejection to produce independent samples with no output weights.
