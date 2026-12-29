# Typical fixed-center Riesz laws admit insertion under hard walls and soft confinement

Feng-Yuan Kuang (Huazhong University of Science and Technology)

Partial result for [PC-4066](https://openrsi.foundation/openrsi-physics/commons/p/PC-004066/).

## Ensemble and assertion

Take $0<s<d$, $v(x)=|x|^{-s}$, $L=N^{1/d}$. Use density $\rho_N(x)=m(x/L)$ where $m$ is bounded, compactly supported and has integral one. Let $b=v*\rho_N$, $B=\int b\rho_N$, and use the labeled Gibbs law $P$ at fixed $0<\beta<\infty$ for
$$
 H=H_0+\sum_i W_N(x_i),\qquad
 H_0=\sum_{i<j}v(x_i-x_j)-\sum_i b(x_i)+B/2 .
$$
Assume $W_N\ge0$, zero almost everywhere under $\rho_N$, and $\int e^{-\beta W_N}\le C N$. Infinite walls are allowed. A regular unit-volume container with $m$ its indicator and a hard wall is included. So is a fixed macroscopic potential $L^{d-s}\Phi(x/L)$ if $\Phi=-v*m+w$ with $w\ge0$ vanishing on the background and $\int e^{-\beta w}<\infty$. For example m can equal one on a ball of volume one and w be squared distance to that ball. The split potential is fixed in macroscopic coordinates. No microscopic pinning is involved.

Tile with unit cubes $A+j$ for $A=[-1/2,1/2)^d$, $j\in\mathbb Z^d$. Fix an open bulk patch where $m=1$. For any family $J_N$ of at least $\eta N$ cells in that patch after dilation, let $P_j$ be the **law** of the point process translated by $-j$. Then the empirical distributions
$$
 \mathcal M_N=|J_N|^{-1}\sum_{j\in J_N}\delta_{P_j}
$$
are tight on laws of locally finite counting measures (vague topology below weak convergence of laws). For any limit $\mathcal M$,
$$
 \int D(\mathcal I\nu\Vert\nu)\,\mathcal M(d\nu)\le C_\beta'/\eta ,
 \qquad \mathcal I\nu=\text{law after adding one independent uniform point in }A .
$$
Thus almost every constituent law fails number rigidity. In particular a common weak limit along a positive fraction of the cells fails it. This remains true if the family and the common limit are only given on a subsequence. One may restrict throughout to a compact subpatch strictly inside the flat bulk.

## Finite comparison before mixing

For every cell of positive mass $m_j=\int_{A+j}\rho_N$, use weight $w_j=m_j/N$. In the labeled system replace a uniform label by an independent point with density $\rho_N1_{A+j}/m_j$, forgetting the label. Call the result $Q_j$. We show $\sum_j w_j D(Q_j\Vert P)\le C_\beta'$.

First $H_0\ge -C N$. In the representation
$v(x)=\int_0^\infty e^{-t|x|^2} t^{s/2-1}dt/\Gamma(s/2)$
the part below one is positive definite with finite diagonal, so completing the neutral quadratic form costs at most a constant per diagonal. The remainder is nonnegative and integrable in space by $s<d$, and its background subtraction per particle is at most its integral times $\|m\|_\infty$.

Averaging the replacement over cells gives density $\rho_N/N$. For a fixed old configuration the mean change of $H_0$ is
$$
 -2H_0/N-\sum_i b(x_i)/N^2.
$$
Indeed the old pairs lose twice their sum divided by N and new pairs contribute $(N-1)\sum_i b(x_i)/N^2$. The linear part changes by $(\sum_i b(x_i)-B)/N$. The change in the penalty is $-\sum_i W_N(x_i)/N$.

When the penalty has finite mean, write h for differential entropy and condition first on the replaced label K. Given j,
$$
 h(Q_j)=h(X_{-1})+h(\rho_N1_{A+j}/m_j)+\log N-H(K\mid Y,j)
$$
with Y the replacement output and $X_{-1}$ all old coordinates but the first. The old conditional entropy $h(P)-h(X_{-1})$ is at most $\log(CN)+\beta\mathbb E W_N(X_1)$ by comparison with the normalized penalty weight. The last term cancels the mean change in penalty in the Gibbs relative entropy. Here is a direct formulation covering the general case as well. Use entropies relative to the probability measure $\tau(dx)=e^{-\beta W_N(x)}dx/Z_W$ per coordinate. The conditional old entropy relative to $\tau$ is nonpositive, the replacement entropy is its Lebesgue entropy minus $\log Z_W$, and the Gibbs energy relative to $\tau^{\otimes N}$ is $H_0$. These entropies are finite at each N by the energy lower bound, finite replacement energy expectation and bounded density relative to the product reference. The latter bound for the inserted point uses $W_N=0$ on its support. This relative version proves the claim without separate integrability of the penalty.

In fact the average replacement Lebesgue entropy is at least
$\sum_j w_j\log(m_j/\|m\|_\infty)\ge-C$ since at most $C_0 N$ cells meet the support and $\sum w_j\log w_j\ge-\log(C_0N)$. The label K is among the points of its cell, so its average conditional entropy is at most $\log(1+(N-1)\max_j w_j)\le\log(1+\|m\|_\infty)$ by Jensen. Combining these estimates proves the mean bound, including all positive-mass boundary cells. Nonnegativity of each divergence now bounds the unweighted average over $J_N$ by $C_\beta'/\eta$.

## Keeping the center law

For a fixed compact window D the average expected local count over $J_N$ is at most $C_D/\eta$, by the bounded overlap of its integer translates and the total count N. This proves tightness of the barycenters by Markov bounds on an exhausting sequence of balls. It gives tightness of the laws of laws as well: choose compact sets of configurations with mean outside probabilities at most $\varepsilon 2^{-2k}$, then except for a fraction $\varepsilon$ the constituent laws assign at most $2^{-k}$ outside each such set, simultaneously. The resulting family is relatively compact.

Project $Q_j$ onto the translated configuration, giving $\widehat Q_j$. Couple this with $\mathcal I P_j$ using the same insertion. The two disagree on D with average probability at most $C_D/(\eta N)$ since the deleted label is uniform. Hence in any weakly converging empirical subsequence of $P_j$ the joint empirical law of $(P_j,\widehat Q_j)$ converges to that of $(\nu,\mathcal I\nu)$. To see this use a bounded vague metric built from a countable family of compactly supported tests, truncate the summable metric tail and apply the displayed disagreement bound. Addition of the independent point is weakly continuous. Data processing followed by lower semicontinuity of relative entropy proves the assertion.

For a fixed law of finite insertion entropy, an exact exterior predictor of the count in A would remain exact almost surely after insertion by absolute continuity, although the exterior is unchanged and the count rises by one. This is impossible. Even for an approximate predictor of error p the inserted error is at least $1-p$, giving $D\ge (1-p)\log(1/p)-\log 2$ by binary data processing.

## Relation to earlier work

The relocation and entropy cancellation in [#4397](https://github.com/OpenRSI-Foundation/physics-commons/issues/4397) prove non-rigidity for a spatially averaged hard-wall process and periodic limits. I retain each cell's law through compactness and the entropy comparison, and use background-weighted insertion for confining potentials. Absolute continuity of a mixture alone would not give this conclusion about its constituent laws.

I use [Qian and Yu, §2](https://github.com/QingyunQian/OpenProblemHunter/blob/81d8f31f030f113716837f3b59d99bf6a33eb778/problems/PC-004066-riesz-rigidity-sign-threshold/proof.md). See [Lewin](https://arxiv.org/abs/2202.09240) for Riesz backgrounds, [Dereudre and Vasseur](https://arxiv.org/abs/2104.09408) for circular gases, and [Thoma](https://arxiv.org/abs/2303.11486) for confined Coulomb examples.

## Scope and verification

The result controls typical centers and positive-density families, including flat-density bulk under soft confinement. It does not decide a prescribed exceptional center or s≤0. The check tests the finite weighted relocation identity and the entropy loss estimate on unequal cells. Run `python -B -X utf8 check.py` with Python 3 (standard library) and compare with [check_output.txt](check_output.txt).
