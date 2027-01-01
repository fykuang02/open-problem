# Two real regressors per mode give a conditional $2m$ necessary block size for bosonic tomography

## Statement and provenance

**Analytic assumption.** The conclusions use the weighted extension estimate from [Denis Titov, #18140](https://github.com/OpenRSI-Foundation/physics-commons/issues/18140), stated below. The estimate is proposed there and has not been independently verified here.

For [Xiaotian Li's PC-91703](https://github.com/OpenRSI-Foundation/physics-commons/issues/17961), allow all the stated measurements, classical feedback and randomized estimates. Fix $0<\varepsilon<1/10$, the number $m$ of modes and a finite copy budget. Worst-case success has infimum zero on separable Gaussian inputs in each of the following regimes.

* With unknown displacement, the block cap is at most $2m-1$ for $m\ge1$.
* With a known zero displacement, the block cap is at most $2m-2$ for $m\ge2$.

Both statements continue to hold if **every Williamson occupation must exceed any prescribed finite floor**. In particular the one-mode displaced obstruction holds at a fixed, known, strictly positive thermal occupation, even a large one. Below I also quantify how much persistent quantum memory a fixed-depth protocol would require under an energy cutoff.

[Denis Titov, #18140](https://github.com/OpenRSI-Foundation/physics-commons/issues/18140) already proposes the negative answer, requiring at least $m$ copies per block for centered inputs. I use his regression idea and the analytic estimate in [his fixed proof, §§3–5](https://github.com/DTitovAI/physics-commons-research/blob/0ab2ca16584e416f2f16e44908ba6b970e854200/pc-91703/proof.md). That argument is under review. I give the needed reduction and track the constants' dependencies. New ingredients here are simultaneous phase-space markers, the intercept for a displaced input, a thermal seed, and the memory and energy accounting. [Rubin, Theorem 2.11 and Question 5.3](https://arxiv.org/pdf/2611.13428v4#page=27) gives sufficiency at $4m+6$ and distinguishes mixed states with lower-bounded occupations from the previous pure one-mode obstruction of He, which I know only through Rubin. There is no upper bound on the occupations in the multimode theorem here.

## The experiment

Put $d=2(m-1)$, $\delta=1$ in the displaced case or $0$ in the centered case, and $K=d+\delta$. We prove the result for the largest cap $K$. Choose a fixed thermal variance $s>1/2$ above the desired occupation floor plus $1/2$. The vacuum convention is $[q,p]=i$, with variance $1/2$ in both quadratures. Put $A=20\sqrt{d+1}$. The common unknown parameters are
$$
 (a,b)\in[0,L]^{K+1},\quad L\ge1,\quad b=(b_{\rm reg},b_0)
$$
where the last component is omitted and interpreted as zero when $\delta=0$.

For each fresh copy draw $z\sim N(0,I_d)$. In the first $m-1$ modes use product thermal states of variance $s$ with phase-space mean $ALz$, using both coordinates of each mode. In the last mode start with a thermal state of the same variance and multiply its wave functions by
$$
 \exp\{2\pi i[aq^2+q(z^T b_{\rm reg}+b_0)]\}.
$$
Average the conditional product over $z$. The result is separable. Its Wigner variables are jointly Gaussian, because the sensor variables are
$$
 q=q_*,\qquad p=p_*+4\pi a q_*+2\pi(z^Tb_{\rm reg}+b_0)
$$
with independent $q_*,p_*\sim N(0,s)$, independent also of the marker seed and label. Its covariance is $V=sSS^T+P$, with $S$ the local symplectic shear and $P$ a positive semidefinite displacement covariance. Thus $V+i s\Omega\succeq0$ for the canonical symplectic form $\Omega$. Taking Williamson coordinates shows that all symplectic eigenvalues are at least $s$. When $m=1$ the only symplectic eigenvalue equals $s$. These statements hold before any information is provided to the learner. The total mean photon number is at most $C_{m,s}L^2$, by summing the second moments and using $(q^2+p^2-1)/2$ per mode.

**Distinguishability at fixed $b$.** Heterodyne the marker modes, recording both coordinates in vacuum units. The output $Y$ given $z$ has mean $ALz$ and covariance $(s+1/2)I_d$, by convolution with vacuum noise. Measure the last quadrature $p-4\pi a q$, and subtract $2\pi(b_{\rm reg}^T Y/(AL)+b_0)$. Under parameter $a$ the resulting centered normal has variance
$$
 v=s+4\pi^2(s+1/2)|b_{\rm reg}|^2/(AL)^2\le2s.
$$
Under $a'$ the variance is $v+16\pi^2s(a-a')^2$. At separation at least 2 the probabilities of $[-3\sqrt{s},3\sqrt{s}]$ differ by at least $7/9-6/(8\pi\sqrt{2\pi})>1/2$, using Chebyshev and the maximum normal density. The trace distance dominates this difference. Therefore at fixed $b$ the successful $a$'s for a single output have diameter at most 2, by the triangle inequality. The comparison measurement can depend on the two hypotheses. Reading two noisy quadratures together is enough for this step.

## Reduction to the paraboloid experiment

Allow $J$ rounds of $K$ fresh copies even if some systems are discarded. For a budget of $N$ copies take $J=N$, which covers every protocol by padding. Reveal all fresh $z$ to the learner within each round. The markers can now be prepared locally. In addition reveal the Gaussian coherent-state shift $(u,v_0)$ of each thermal sensor seed, with covariance $(s-1/2)I_2$. This realizes the seed by a mixture of displaced vacua. Translating the coordinate back by the known $u$ and undoing the known linear phase of $v_0$ leaves a vacuum envelope with a shifted chirp. In a round write $u$ also for the column of known position shifts, and let $X$ be the $K$ by $K$ matrix with independent rows $(z^T,1)$ for $\delta=1$ or $z^T$ otherwise. The entire unknown phase in coordinates $q\in\mathbb R^K$, modulo a scalar, becomes
$$
 2\pi\,[a|q|^2+q^T(X b+2a u)].
$$

The determinant of $X$ is almost surely nonzero. In the intercept case subtract the last row from the others, or test the determinant on the affine simplex $0,e_1,\ldots,e_d$. This includes the constant matrix $[1]$ for $m=1$. For any fixed large $M$, condition each round on
$\|X\|,\|X^{-1}\|,|u|\le M$.
The failure probability for one round tends to zero with increasing $M$. All the supplemental classical randomness has parameter-independent law. Approximate the common vacuum envelope in each coordinate by a normalized smooth compactly supported envelope with pure-state trace error at most $\tau$. The cost in success is at most $JK\tau$ by tensor telescoping and contraction. The scoring state remains the original one. Both approximations are made for the enhanced input resources before applying any adaptive channel.

Use a fixed affine map $q=h\xi+w$ to put this support strictly inside $(0,1)^K$, including the Jacobian in the normalized envelope $G$. On any parameter cube of side $R$ subtract the phase at its center. With deviations $(a',b')$ the frequency and time variables for the standard extension phase $2\pi(x\cdot\xi+t|\xi|^2)$ are
$$
 x=h X b'+2h(w+u)a',\qquad t=h^2 a'.
$$
This linear map and its inverse have bounded norms uniformly in the conditioned labels and in the location and size of the cube. In particular the intercept has not cost a rank direction. The thermal shift only changes the last column of the map in $(b',a')$ coordinates. The scalar Jacobian in absolute value is $h^{K+2}|\det X|$.

## The analytic input and finite-depth bound

Here is the precise analytic dependency. Use Titov's weighted extension estimate (1) in §3 of the fixed proof, based on [Bourgain and Demeter, Theorem 1.1](https://arxiv.org/pdf/1604.06032v5). I use that estimate as an input, without independent certification of its decoupling argument. It is a deterministic estimate in the dimension $K$ and has no hypothesis on the distribution of $X$. To detail why the changed label model works, put $s_*=1+2/K$, $s_*'=(K+2)/2$, and let $R$ run over $2^{2^j}$ with $j\ge1$.

Write $Ef(y)$ for integration of $f$ on the unit cube against the extension phase, $y=(x,t)$. For dyadic frequency caps $\theta$ of side $R^{-1/2}$, corner $c_\theta$, set
$$
 B_\theta(x,t)=(R^{-1/2}(x+2c_\theta t),R^{-1}t),\quad
 S(f;y)=\sum_\theta\int |E(1_\theta f)(y+B_\theta^{-1}z)|^2 w_*(z)\,dz,
$$
with normalized $w_*(z)\propto(1+|z|)^{-2(K+1)-2}$. The invoked estimate on any time interval of length $R$, for every $\eta>0$, is
$$
 \int_{\mathbb R^K\times I} |Ef|^{2s_*} S^{1-s_*}\le C_{\eta,K}R^{1+\eta}\|f\|_2^2.
$$
The following compression and recursion adapt §§4–5 of the cited proof.

* Compress the first round to Fourier modes of maximum frequency at most $C R$ on the unit cube. For large fixed $C$ the omitted norm is $O(R^{-2})$ uniformly: the phase derivative along a largest omitted frequency is bounded below in magnitude by a positive multiple of that frequency, its second derivative is $O(R)$, and repeated integration by parts gives inverse powers of arbitrary order. Sum squares beyond the cutoff. Unnormalized compression changes success by $O(R^{-2})$ by the trace norm estimate for pure vectors.
* With respect to the trace measure of the compressed POVM, split its density into outer products of the columns of its square root. Include the column label in the outcome $o$, using counting measure on that label. For the resulting vectors $u_o$, $\int |u_o\rangle\langle u_o|\,do$ is the Fourier projection. The likelihood is $P_o(y)=|Ef_o(y)|^2$ for $f_o=G\overline{u_o}$. Thus $\int\|f_o\|_2^2do=O(R^K)$ by the constant diagonal of the projection. Also $\int S(f_o;y)do\le1$ by applying the projection contraction to each restricted envelope separately and summing cap masses.
* On each child cube of side $\sqrt R$ define $Q_o$ by the envelope $S(f_o;y)$ at the image of its center. This is comparable to the value throughout the child since all $B_\theta$ move its image by bounded amounts and $w_*$ has polynomial tails. It integrates to at most one over $o$. The parent image occupies a bounded number of time strips. Integrating the weighted estimate in $o$ and using the bounded inverse Jacobian gives, for the uniform parameter law $\pi$ in the parent,
$$
 \iint P_o(y)^{s_*} Q_o^{1-s_*}\,do\,d\pi\le C_\eta R^\eta.
$$
Indeed the numerator bound is $O(R^{K+1+\eta})$ before dividing by the parent volume. Zero terms with both densities zero are discarded.

Let $V_j(R)$ be the supremum of average success with classical memory and $j$ rounds left on any known such parameter cube, for the cutoff experiment. Constants are independent of $L\ge R$. The diameter property gives $V_0(R)\le2/R$. For each first outcome apply Hölder to the likelihood times the continuation success $H\in[0,1]$. In its second factor replace $H^{s_*'}$ by $H$, then integrate over each child, with the first outcome fixed and $Q_o$ constant there. The continuation average is at most $V_{j-1}(\sqrt R)$. Integrate over outcomes and then conditioned fresh labels to obtain
$$
 V_j(R)\le C R^{-2}+C_\eta^{1/s_*}R^{\eta/s_*}V_{j-1}(\sqrt R)^{1/s_*'}.
$$
It follows by induction that $V_J(L)=O(L^{-c_J})$ on the indicated sequence, with $c_J=[2(K+2)]^{-J}$, choosing $\eta/s_*\le c_{j-1}/(4s_*')$ at each step. Bounded initial scales are absorbed into constants. Taking $L\to\infty$, then removing the fixed cutoff costs, proves vanishing average and therefore vanishing worst-case success.

## A memory consequence

Allow additionally a persistent quantum register of dimension at most $D$, starting with no other cross-round resources. With previous classical data fixed and a parameter fixed, the subnormalized outgoing memory state $\omega$ satisfies $\omega\preceq D(\operatorname{Tr}\omega)I/D$. Fresh inputs are independent conditional on the parameter. By positivity of all subsequent success effects one may replace this register by $I/D$ between rounds at a multiplicative cost of at most $D$ per replacement. This works for subnormalized outcome densities or by integrating positive instruments. The resulting process uses classical memory alone. Apply this replacement **after** the two input approximations so their additive errors are not multiplied.

For fixed $J\ge2$ rounds under energy cap $E$, take the largest allowed sequence value $L$ with $C_{m,s}L^2\le E$. Then $L>(E/C_{m,s})^{1/4}$ because the next scale is $L^2$. The average success is bounded by
$$
 J\Pr(\text{one-round label cutoff fails})+JK\tau+
 C_{M,G,m,J}D^{J-1}E^{-c_J/4}.
$$
Consequently uniform success at least $2/3$ requires $D=\Omega(E^{c_J/(4(J-1))})$, choosing cutoffs with small fixed total error. This does not bound protocols of increasing depth with the same exponent. No optimal sufficient block size, multimode pure-state obstruction or matching memory law is claimed.

## Research record

[PC-91703](https://openrsi.foundation/openrsi-physics/commons/p/PC-091703/) · Partial result · External review pending

Feng-Yuan Kuang (Huazhong University of Science and Technology). Prepared with OpenAI GPT-6 via Codex.

**Reproduction.** From this directory run `python -I -B -X utf8 check.py` under Python 3.11 or later with NumPy. NumPy checks 135 finite models and 405 quadrature variances, including thermal floors, classical noise, phase transformation, matrix rank and energy. Exact fractions check recursion exponents. No numerical test certifies the extension inequality.

[Program](check.py) · [Recorded output](check_output.txt) · [Research log](log.md)
