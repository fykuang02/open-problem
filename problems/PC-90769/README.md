# How much information survives critical spin exchange?

Partial result for [PC-90769](https://github.com/OpenRSI-Foundation/physics-commons/issues/5746). Let $\mu_m$ be the critical square-torus Ising law conditioned on total spin $m$, with $L$ even, $m$ even and $|m|\le A L^{15/8}$ for fixed $A$. This includes zero magnetization. Use the continuous-time heat-bath exchanges in the question, with generator $-\mathcal H$, stationary process $\sigma(t)$, and eigenvalues $0=\lambda_0<\lambda_1\le\cdots$ of $\mathcal H$, with multiplicities. Use natural logarithms. Put $a=15/8$, $z_0=2a=15/4$.

## Results

There are positive constants $c,C$ depending at most on $A$ such that for all sufficiently large $L$:
$$
\boxed{\ \lambda_j\le C L^{-15/4}\big(\log(1+j)\big)^{23/8},
 \qquad 1\le j\le \exp(cL^2).\ }                                      \tag{1}
$$
For $0\le t\le cL^{15/4}$,
$$
\begin{split}
 I(\sigma(0);\sigma(t)) &\ge c L^2(1+t)^{-8/15},\\
 \log\operatorname{Tr}\exp(-t\mathcal H)&\ge c L^2(1+t)^{-8/15},\\
 \operatorname{Cov}(\sigma_x(0),\sigma_x(t))&\ge c(1+t)^{-1/15}
 \qquad\text{at each site }x .
\end{split}                                                          \tag{2}
$$
The information lower bound already holds for two vectors of smooth block magnetizations with blocks chosen for that time. In (1), the eigenvalue at a fixed index is at most of order $L^{-15/4}$ even on including any fixed number of states, and one gets an exponential count at mesoscopic scales. No matching gap lower bound or exact dynamical exponent is claimed.

[Damböck, #6455](https://github.com/OpenRSI-Foundation/physics-commons/issues/6455) proved the relaxation lower bound and detailed estimates on **linear** Fourier tests, including a [many-mode bound](https://github.com/JD-AI-Research-Labs/physics-commons-pc90769/blob/b6d0dae39a90a36c5e7674aef5fd8d2438b67c62/modes.md). We use three of his static estimates. Our argument controls the joint concentration of a growing number of block coordinates, then uses nonlinear functions of all those coordinates together. In particular (1) extends far past the dimension of the linear spin space. For background see [Bauerschmidt, Bodineau and Dagallier](https://arxiv.org/abs/2310.04609).

## 1. Simultaneous concentration bound

Under the zero-field **unconditioned** law $\mu$, condition on the FK edges $\omega$ and assign an independent fair sign to each cluster. The total is $M$. We use the following bounds from [the proof accompanying #6455, (1), (4) and Section 2](https://github.com/JD-AI-Research-Labs/physics-commons-pc90769/blob/b6d0dae39a90a36c5e7674aef5fd8d2438b67c62/proof.md). The underlying planar inputs include [FK crossing and arm estimates](https://arxiv.org/abs/0912.4253) and [the interior cluster method](https://arxiv.org/abs/1307.3926).

* $\mu(M=m)\ge c_A L^{-a}$.
* For a fixed embedded macroscopic square $U$, the maximum conditional point probability $Q_U(\omega)$ of the signed sum of sizes of clusters contained in $U$ has $\|Q_U\|_2\le C L^{-a}$, with $L^2$ norm over edges.
* In a square of lattice radius $8r$ in the sup metric, given all exterior edges, the probability of a strictly interior cluster with size between $u r^a$ and $v r^a$ is at least $p_0>0$ for fixed $0<u<v$, $r\ge r_0$, $16r+1\le L/2$. This event can be tested on the edges of the square.

Use a separate square of side comparable to $L$ for $K\asymp (L/r)^2$ boxes of radius $16r$, with centers spaced by $40r$, for integers $r_0\le r\le c_0 L$. Take $c_0$ small. Use weights $w_i(x)$ equal to one in the inner box of radius $8r$, decreasing linearly in sup distance to zero at $16r$, and zero elsewhere. Set
$$
 X_i=r^{-a}\sum_x w_i(x)\sigma_x,\qquad X=(X_1,\ldots,X_K).
$$
For every $y\in\mathbb R^K$,
$$
 \mathbb E_{\mu_m}\exp(-|X-y|^2/2)\le C_A e^{-bK}                      \tag{3}
$$
with $b>0$ independent of $r,L$.

Indeed, let $Z$ count the successful inner boxes and select one qualifying cluster per success measurably from the edges. Condition on all other signs except those in the reserve square $U$. The selected signs affect distinct coordinates by $\pm d_i$ with $d_i\ge u$. At least one of the two shifted values is at distance at least $u$ from its target coordinate. Their average kernel factor is at most $\eta=(1+e^{-u^2/2})/2<1$. For every assignment of the selected signs the remaining chance of the prescribed total is at most $Q_U$ and the reserve signs do not affect any $X_i$. Therefore the unconditioned expectation with the extra indicator of $M=m$ is bounded by
$$
 \mathbb E[Q_U\eta^Z]\le C L^{-a}(1-p_0(1-\eta^2))^{K/2}.
$$
Here we used Cauchy–Schwarz and conditioned successively on all edges outside one tested box. Division by the first input proves (3). This order of conditioning avoids assuming independent signs in the canonical sector. We choose $c_0$ small enough, depending on $A$, to absorb $C_A$ in (3) and write the bound as $e^{-b'K}$.

## 2. Slow nonlinear observables

Write $\mathcal E(f)=\langle f,\mathcal H f\rangle_{\mu_m}$. An exchange changes $X_i$ by at most $2r^{-a}/(8r)$, on at most $C r^2$ edges. Rates are bounded by one. Thus
$$
 \sum_i\mathcal E(X_i)\le C K r^{-2a}=:D .
$$
For independent standard real Gaussian coordinates $\xi_i$, put $f_\xi=\exp(i\xi\cdot X)$ and take the average of the rank-one operators $|f_\xi\rangle\langle f_\xi|$, denoted by $B$. Its trace is one. Its integral kernel against $\mu_m$ is $\exp(-|X(\sigma)-X(\sigma')|^2/2)$, so (3) and the symmetric Schur bound imply $\|B\|\le e^{-b'K}$. Moreover $\operatorname{Tr}(\mathcal H B)\le D$, since the mean squared change of $f_\xi$ at a swap is $2(1-e^{-|\Delta X|^2/2})\le|\Delta X|^2$. At least half the trace of $B$ lies on the spectral subspace of $\mathcal H$ up to $2D$. Its dimension is at least $e^{b'K}/2$.

For clarity, $K\ge k_0 (L/r)^2$ and $K\le k_1 (L/r)^2$ for constants independent of scale. For $j\ge1$ take $r=\lfloor d L/\sqrt{\log(1+j)}\rfloor$ with $d$ sufficiently small so $r\le c_0 L$ and $b'K\ge2\log(1+j)$. Reducing $c$ in (1) keeps $r\ge r_0$ and controls rounding. The dimension is at least $j+1$, and $2D\le C L^{-2a}(\log(1+j))^{1+a}$. This proves (1).

## 3. Time-domain bounds

For the stationary pair of vectors $X(0),X(t)$ the expectation of $|X(0)-X(t)|^2/2$ is at most $tD$, by the spectral inequality $1-e^{-t\lambda}\le t\lambda$. For the product of their marginals, (3) bounds the mean of the exponential of the negative half squared distance by $e^{-b'K}$. Using that negative half squared distance in the entropy variational bound gives
$$
 I(X(0);X(t))\ge b'K-tD .
$$
The full configuration mutual information dominates this by data processing. The trace is at least $\tfrac12\exp(b'K-2tD)$ by the dimension bound of Section 2.

Jensen in (3) with $y=\mathbb E X$ gives $\sum_i\operatorname{Var} X_i\ge2b'K$. Thus $\sum_i\operatorname{Cov}(X_i(0),X_i(t))\ge2b'K-tD$. The site-by-site covariance matrix between times is positive semidefinite since $e^{-t\mathcal H}$ is. Its trace is $L^2$ times the on-site covariance by translation invariance. The weights $r^{-a}w_i$ are orthogonal, with squared norms at most $C r^{2-2a}$. The trace thus dominates $(2b'K-tD)/(C r^{2-2a})$. Dividing by $L^2$ gives a lower bound of order $r^{-1/4}$ when $tD\le b'K/4$.

For all three bounds take $r$ the ceiling of a sufficiently large constant times $(1+t)^{1/(2a)}$. Restricting $t\le cL^{2a}$ keeps $r\le c_0 L$, and $K$ can be kept large enough to absorb the factor $1/2$ in the trace bound. This gives (2).

## Checks

Run `python -B -I -X utf8 check.py` with the standard library. The [script](check.py) checks the sign-reserve estimate on finite lists, the exact discrete weight gradient and the energy and trace inequalities on a small reversible sector. It does not estimate the unspecified critical constants. [Output](check_output.txt) · [Work log](log.md).
