# PC-90870 · A one-observable criterion for thermalization of harmonically trapped rods

**Reduction for the exact dynamics.** For each initial law $g$ of the [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-090870/), it suffices to test a single spatial scalar in expectation, with a one-sided inequality. If that inequality holds, a uniformly sampled time sees the entire two-dimensional empirical phase distribution approach thermal equilibrium, even over any fixed time interval around the sampled time. Thus persistent oscillating nonthermal populations cannot merely cancel in all the one-body time averages. This applies to the original order of limits and independently to the diffusive milestone. I do not prove the scalar inequality or rule out exceptional invariant components.

[Prior work #8003](https://github.com/OpenRSI-Foundation/physics-commons/issues/8003) treats the shifted coordinates, virial relations, a few-body stability analysis and a logarithmic time Vlasov window. Here a squared CDF discrepancy and observability for **limit paths centered at late random times** yield a different conclusion. No propagation estimate from time zero to the sampling horizon is needed. For context see [Bagchi et al.](https://arxiv.org/pdf/2306.11713), [Singh et al. on analytic first integrals](https://arxiv.org/pdf/2607.18872) and [Tep et al. on a related gravitational model](https://arxiv.org/pdf/2603.11238). The absence of analytic integrals would not imply this criterion holds.

## 1. Statement

Write $s_i=x_i/N$, $w_i=v_i/N$ and $\mu_N(t)=N^{-1}\sum_i\delta_{(s_i,w_i)}$ with spatial marginal $\lambda_N(t)$. Let $e=e(g)$, $\rho$ the spatial density of the stated thermal law $m_e$, and
$$
 U(s)=\int |s-r|\rho(r)\,dr,\qquad
 \Psi_e(s)=4s^2-U(s).
$$
Use $\langle\cdot\rangle_N$ for expectation over the initial data **and** a uniform sampling time $\sigma$ on $[0,T]$. At any sequence $N\to\infty$, $T=T_N\to\infty$, the following are equivalent.

1. For every bounded continuous $\varphi$, its empirical time average on $[0,T]$ converges in probability to $m_e(\varphi)$.
2. The following single lower bound holds.
$$
 \liminf_N \left\langle \int\Psi_e\,d\lambda_N(\sigma)\right\rangle_N
 \ge\int \Psi_e(s)\rho(s)\,ds.                                   \tag{1}
$$
3. For every fixed $L<\infty$,
$$
 \left\langle\sup_{|a|\le L} W_2^2\big(\mu_N(\sigma+a),m_e\big)
 \right\rangle_N\longrightarrow 0.                               \tag{2}
$$
Here one can use the reversible continuation outside $[0,T]$, or truncate the local window. The endpoint correction vanishes. The equivalence also holds with condition 1 weakened to convergence of the **expected** time averages. Only the boundedness of the scaled energies $e_N=E/N^3$ and their convergence in probability to $e$ are needed, both supplied by the compactly supported initial prescription. In particular constants can depend on $g$.

## 2. Exact variance identity

Put $a_i=(i-(N+1)/2)/N$, $y_i=s_i-a_i$ and $B_N=N^{-1}\sum y_i w_i$. The $y_i$ are ordered, with colliding neighbours having equal $y$. Hence $B_N$ has no jump. Write $Q_N=\int s^2\,d\lambda_N$, $K_N=N^{-1}\sum w_i^2$ and $G(\lambda)=\iint|s-r|\,d\lambda(s)d\lambda(r)$. Summing the ordered differences gives $N^{-1}\sum a_i s_i=G(\lambda_N)/4$. Thus
$$
 \dot B_N=K_N-Q_N+\tfrac14G(\lambda_N),\qquad
 K_N+Q_N=2e_N.                                                   \tag{3}
$$
These identities hold in the integrated sense across collisions.

Let $F$ be the CDF of $\rho$ and $F_N$ that of $\lambda_N$. The distance identity obtained by writing $|s-r|$ as the integral of a squared difference of half-line indicators is
$$
 \int (F_N-F)^2\,ds
  =\int U\,d\lambda_N-\tfrac12G(\lambda_N)-\tfrac12G(\rho).
$$
To fix the thermal constant, the map $y=s-F(s)+1/2$ has derivative $1-\rho(s)>0$. Its inverse is denoted by $S(y)$, and the density in $y$ is $r(y)=\rho(S(y))/(1-\rho(S(y)))$. The thermal equation gives $(\log r)'=-S(y)/\theta$, so
$\int yS(y)r(y)\,dy=\theta$ by parts. The boundary term vanishes by Gaussian tails. Hence $\theta=\int s^2\rho(s)\,ds-G(\rho)/4$. Combining these formulas gives **without a finite-size remainder**
$$
 \boxed{\ \int (F_N-F)^2\,ds
 =\int\Psi_e\rho\,ds-\int\Psi_e\,d\lambda_N+4(e_N-e)-2\dot B_N .\ } \tag{4}
$$
The scalar threshold in (1) is therefore simply $\int \Psi_e\rho\,ds=4\theta$. The expectation of the last term over the sampled time is $O(1/T)$ since $|B_N|$ is bounded by the energy bound and $|a_i|\le1/2$.

Condition 1 implies (1) by applying expected convergence to $\min(\Psi_e,M)$, which is bounded continuous since $\Psi_e$ is bounded below, then sending $M$ to infinity. Conversely (4) and (1) give vanishing mean squared CDF discrepancy, so the inequality in (1) is automatically an equality in the limit. At any fixed offset $a$ the same conclusion holds since translation of the sampling window costs $O(|a|/T)$ on bounded observables, and the discrepancy is bounded by the first moments. Thus $\lambda_N(\sigma+a)$ tends weakly in probability to $\rho$. For example, integrate a smooth compact test against the derivative of $F_N-F$ and use Cauchy–Schwarz. Tightness follows from the energy bound.

## 3. What the late-time path limit must obey

Use the shifted empirical measures
$$
 \nu_N(a)=N^{-1}\sum_i\delta_{(y_i(\sigma+a),w_i(\sigma+a))}.
$$
Their second moments are bounded. As paths in $W_1$ they are uniformly Lipschitz, because between collisions the mean absolute speed in phase space is at most $\sqrt{2e_N}$ and the measures agree on the two sides of each velocity swap. Equivalently for a nonexplosive regular trajectory one pairs the labels by following velocities through contacts. Thus the random paths are tight on compact time intervals in $W_1$ by uniform integrability of first moments and Arzelà–Ascoli. Work along a weakly converging subsequence in this path space on all compact intervals, using an almost surely convergent representation if desired.

For each rational $a$, spatial convergence in Section 2 and continuity of $F$ imply uniform convergence of the corresponding CDFs in probability. Since $a_i=F_N(s_i)-1/2-1/(2N)$, each subsequential path limit $\nu(a)$ has $y$ marginal $r$ at all rational times, hence at every time by continuity. In detail one may first pass to a further subsequence with almost sure convergence of the countable spatial observables, jointly with the path. The spatial marginal in shifted variables is then the push-forward by $s\mapsto s-F(s)+1/2$.

Let $H_r$ be the CDF of $r$. For the shifted empirical CDF $H_N(a,\cdot)$ the path convergence implies
$$
 \sup_{|a|\le L}\sup_y |H_N(a,y)-H_r(y)|\longrightarrow 0
$$
on that representation. Indeed a uniform CDF estimate follows by bounding indicator functions above and below by ramps of width $\epsilon$, using the uniform $W_1$ error divided by $\epsilon$ and the modulus of $H_r$. At almost all times the force on each shifted pair equals $-s_i=-y_i-H_N(a,y_i)+1/2+1/(2N)$. The exact weak evolution tested against smooth compact functions of $(y,w)$ has no collision contribution because the pairs are exchanged at equal $y$. Passing to the limit in the integrated equation yields
$$
 \partial_a\nu+w\partial_y\nu-S(y)\partial_w\nu=0,\qquad
 S(y)=y+H_r(y)-1/2 .                                            \tag{5}
$$
All of this concerns random shifted paths, without assuming an initially chaotic state at the sampling time or a kinetic closure.

## 4. Observability from the spatial marginal

Equation (5) is now linear, with globally Lipschitz force since $r$ is bounded. Transport along its characteristics follows by testing with the backward characteristic pullback of compact smooth tests. Sample a trajectory at any time $a$ from $\nu(a)$. Along each characteristic,
$$
 y(a+\pi/2)=w(a)-\int_0^{\pi/2}\cos b\,\big(H_r(y(a+b))-1/2\big)\,db .
$$
Consequently $|w(a)|\le |y(a+\pi/2)|+1/2$. The fixed spatial marginal has Gaussian tails, so every velocity moment is finite uniformly in time, **without a high-moment bound on the original rods**.

Set $m_j(a,dy)=\int w^j\,\nu(a,dy\,dw)$. By cutoffs in velocity and the moment bounds,
$$
 \partial_a m_j+\partial_y m_{j+1}+j S(y)m_{j-1}=0.
$$
The zeroth moment agrees with that of the stationary shifted thermal law $r(y)\,dy\,\mathcal N(0,\theta)(dw)$, which solves (5) by the derivative relation of Section 2. If all moments through $j$ agree, the derivative in $y$ of the next difference vanishes. After any compact time test this difference is a finite signed measure on the line, so a constant multiple of Lebesgue measure is possible only with coefficient zero. This proves equality at every order in space-time. Disintegrate at almost every $(a,y)$, taking all integer orders simultaneously. The Gaussian is determined by its moments, so the conditional velocity law is exactly Gaussian. Continuity in time gives the stationary thermal measure at all times.

The original empirical measure is recovered by the rank shift. Even at ties the maximal atom of $H_N$ tends to zero uniformly by convergence to a continuous CDF. Hence the original path converges uniformly in $W_1$ on compact windows to $m_e$, by approximating the shift uniformly with the Lipschitz map $S$. Its total second moment is exactly $2e_N\to 2e$, giving the same convergence in $W_2$ (otherwise select a violating sequence of offset times). Bounded energy permits taking expectations. This proves (2). Its implication to condition 1 follows by testing at $a=0$, bounding the absolute time-average error by the time average of absolute errors and applying Markov.

## 5. Orders of limits and a falsification test

For the task with $T\to\infty$ first, replace the left side of (1) by the lower limit in $N$ of the expected infinite-time scalar average. At fixed $N$ the scalar is bounded on the energy range under consideration. Birkhoff and dominated convergence give its expected limit. If the scalar condition holds, choose for each $N$ a horizon tending to infinity approximating that expectation and also the expected absolute time-average error for any specified bounded test to within $1/N$ of their infinite-time versions. The theorem implies the required convergence. The reverse implication follows by truncation as before. The same diagonal argument gives (2) in the iterated sense.

At diffusive times $T=KN$ the equivalent condition is the lower bound with $\liminf_{K\to\infty}\liminf_{N\to\infty}$ on the left of (1). A failure in either direction selects a diagonal sequence with $K,N\to\infty$ and the corresponding two contradictory inequalities. This argument gives no exchange of the original two orders of limits.

In particular, any disproof of the main thermal statement must show up as a positive deficit in the single spatial scalar along a subsequence. Conversely if such a deficit is established, for sufficiently large **fixed** $M$ the bounded spatial test $\min(\Psi_e,M)$ still has a positive deficit on that subsequence by monotone convergence on the thermal side. Its boundedness converts an expected deficit to a positive-probability discrepancy. The argument does not show that the deficit vanishes for all $g$.

## Check

Run `python -B -I -X utf8 check.py` for [independent tests](check.py) of the thermal parameterization, the exact distance identity on a sampled orbit and the flux across a contact. [Output](check_output.txt) · [Research log](log.md).

## Reproducing the local checks

Run the following command in this directory with python 3.14.0, numpy 2.4.3, scipy 1.17.1. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
