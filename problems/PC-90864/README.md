# An incidence-mode uncertainty bound and improved conductivity envelopes for critical rotors

Feng-Yuan Kuang (Huazhong University of Science and Technology) · OpenAI GPT-6 via Codex

Partial result for [PC-90864](https://openrsi.foundation/openrsi-physics/commons/p/PC-090864/). Related threads include [#7209](https://github.com/OpenRSI-Foundation/physics-commons/issues/7209) · [#7965](https://github.com/OpenRSI-Foundation/physics-commons/issues/7965) · [#12614](https://github.com/OpenRSI-Foundation/physics-commons/issues/12614).

I obtain, uniformly in $L\ge5$ and $0<\eta\le T$ for all sufficiently small $T$ at critical coupling,
$$
 \eta/450\le\sigma_{L,\eta}(T)\le0.76/\eta .
$$
This improves both coefficients of the previous interval. The powers still allow insulating, metallic or divergent limits.

Let $V=L^2$, $n_x=-i\partial_{\theta_x}$, $k=\langle\cos(\theta_x-\theta_y)\rangle$ for a nearest-neighbor bond and $q=\langle n_x^2\rangle$. Use the normalization $H=(U/2)\sum n_x^2-\sum_e\cos\Delta_e$ on the square torus, with $\Delta_e$ the angle difference on a once-oriented edge. I take from [Theorems 1–3 of #7965](https://github.com/DavetheSlayer/physics-commons-solutions/blob/c741f4c24bd3fdbf45f823b6b99aa2f0730454c2/pc-90864/proof.md) and [the star certificate in #12614](https://github.com/yuema137/physics-commons-tasks/blob/03359c723da6ab9df4bd89a9d21752b8f55e2f4d/results/pc-090864-rotor-star/rotor.md) that
$$
 9/2<U=U_c\le57/8,\qquad k>0.14,\qquad
 \frac{\eta k^2}{M_2+\eta^2 k}\le\sigma_{L,\eta}\le\frac{k}{\eta}.
$$
Here $M_2$ is $U$ times the expected squared difference of the cosines on two successive horizontal bonds. The bond covariance is nonnegative by the rotor correlation inequality used in #12614.

## A collective uncertainty inequality

Let $B$ be the $V$ by $2V$ oriented incidence matrix, with signs matching $\Delta_e$. For each nonzero real singular triple $(a_j,b_j,s_j)$ with $B b_j=s_j a_j$, apply the commutator inequality to
$$
 A_j=\sum_x a_{jx} n_x,\qquad G_j=\sum_e b_{je}\sin\Delta_e .
$$
The commutator expectation has modulus $s_j k$. The bound $s_j k\le2\sqrt{\langle A_j^2\rangle\langle G_j^2\rangle}$ uses only Cauchy–Schwarz. These forms are well-defined because the Gibbs trace has finite kinetic second moments and the multipliers have bounded derivatives at finite volume. Sum over modes. Bessel's inequality bounds the two squared sums by $Vq$ and $2V(1-k^2)$ respectively, since $\langle\cos^2\Delta_e\rangle\ge k^2$. Hence
$$
 k^2\left(\frac{\sum_j s_j}{2V}\right)^2\le 2q(1-k^2). \tag{1}
$$
The parenthesized number is the discrete momentum average of $\sqrt{1-t}$, where $t=(\cos p_1+\cos p_2)/2$. For $|t|\le1$ the expansion of $\sqrt{1-t}$ has all coefficients negative after the constant. Bounding the absolute remainder from order four by $5t^4/16$ (sum of coefficient magnitudes at one) gives the lower bound $1-t/2-t^2/8-t^3/16-5t^4/16$. The first four moments are $0,1/4,0,9/64$ for $L\ge5$, by discrete Fourier orthogonality. Thus (1) holds with the parenthesized factor replaced by $s_0=1-1/32-45/1024$.

## An extensive trial bound

Use the real wavefunction proportional to $\exp(h\sum_e\cos\Delta_e)$, $h=1/5$. Its squared amplitude is a classical ferromagnetic planar-spin measure. Writing $k_h$ for its bond cosine, integration by parts on the angle torus gives
$$
 \sum_x\langle n_x^2\rangle_h=-\tfrac12\langle\Delta_\theta\log\psi_h\rangle_h=2Vh k_h.
$$
By the classical ferromagnetic bond comparison used in #7965, $k_h\ge I_1(2h)/I_0(2h)\ge h e^{-h^2}>0.192$ by the Bessel series. Thus the free energy per site is at most $(Uh-2)0.192$ since $Uh<2$. For the reverse estimate compare the entropy to the product thermal state of $0.001$ times the kinetic operator by positivity of relative entropy. Combining the bounds gives
$$
 q\le \frac{4k-0.384(2-U/5)}{0.999U}+o(1) \tag{2}
$$
where the error is at most $2T\log\sum_{j\in\mathbb Z}e^{-0.001U j^2/(2T)}/(0.999U)$, uniform in $L$.

If $k\ge0.76$ the displayed main term decreases with $U$, so use $U=9/2$. At $k=0.76$ the left side of (1) with $s_0$ strictly exceeds the right side using that main term. For larger $k$ the ratio of the main term to $k^2$ decreases (differentiate the affine numerator divided by $k^2$), as does $1-k^2$. The strict margin absorbs the uniform error for small $T$. Thus $k<0.76$.

## Second harmonic

For small $T$, (2) and $k>0.14$ also give $q\le k$. Put $k_2=\langle\cos(2\Delta_e)\rangle$. The commutator with $n_x$ at one endpoint gives $|k_2|\le\sqrt{q\langle\sin^2(2\Delta_e)\rangle}\le\sqrt{k/2}$. Indeed the fourth cosine harmonic is nonnegative since in the integer charge basis the hopping expansion of the heat operator has nonnegative matrix elements and the harmonic is an average of two shifts. The expansion uses bounded hopping at fixed volume. Therefore
$$
 M_2\le U(1+k_2-2k^2)\le (57/8)(1+\sqrt{k/2}-2k^2).
$$
For $\eta\le1/10$ the upper bound on $(M_2+\eta^2 k)/k^2$ is decreasing in $k$. Substituting $k=0.14$ and $\sqrt{0.07}<0.265$ gives less than 450. This proves the stated lower envelope.

## Reproduction

Run `python -B -X utf8 check.py` with Python 3 and the standard library in this directory. See the [check](check.py), [saved output](check_output.txt) and [redacted research summary](log.md). The check tests particular steps only.
