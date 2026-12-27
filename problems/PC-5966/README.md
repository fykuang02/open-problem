# PC-5966 · One calibrated threshold for two lossy superradiant pulses

[Problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-005966/) · A readout construction with explicit scaling specifications. The feasibility of meeting the total loss budget in hardware remains open.

## Operating assumptions

Let $N=2n$ and send independent fixed-$n$ pulses into a balanced Mach–Zehnder with common mode basis, flat transfer over the occupied bandwidth, and a tunable phase bias. In the basis giving identity at zero phase the rotation is $e^{-i\theta J_y}$ with

$$
J_+=\sum_j a_j^\dagger b_j,\quad J_-=J_+^\dagger,\qquad
J_y=(J_+-J_-)/(2i).
$$

Normalize each one-body density matrix to trace one, writing them as $\rho_a,\rho_b$. Require overlap $\operatorname{Tr}(\rho_a\rho_b)\ge s>0$ uniformly. This is a one-photon condition even for internally correlated pulses. For matched ideal pure pulses the given quadratic phase information ensures such a bound for sufficiently large $N$ by the identity below. For example, if $\operatorname{Tr}\rho_a^2\ge 2s$, a relative trace-norm error at most $s$ suffices. For a pure timing shift on a band of angular offsets bounded by $W_N$, a sufficient tolerance is $|\Delta t|\le s/(2W_N)$ by the operator norm of the phase shift relative to identity. Any discarded tails must be accounted for in the loss and mode model.

Measure just port $a$. Let $K$ be its true output count. Equal independent loss on both optical paths commutes through passive mixing with vacuum environments. Include detector inefficiency and fan-out loss in the net transmission $\eta\ge1-c/N$, with fixed $c$ and $\eta\ge 1/2$. The registered integer before threshold is modeled by

$$
Y_k=\operatorname{Bin}(k,\eta)+D,\qquad K=k ,
$$

where the integer background $D$ is independent with calibrated law and variance at most $\sigma^2$ uniformly. It may include bounded-variance dark counts and additive read noise. A further bounded probability of response failure is allowed below.

## Threshold selection and likelihood

Set $R=\max(1,\lceil2\sqrt{c+\sigma^2}\rceil)$, $M=2R+1$. Write $p_j=\Pr(Y_{n-1}=j)$ and choose $j$ maximizing $p_j-p_{j+1}$ in the interval from $\mathbb E Y_{n-1}-R$ to $\mathbb E Y_{n-1}+R+4M$, rounding outward. Set the threshold $h=j+2$.

Indeed the variance of $Y_{n-1}$ is at most $c+\sigma^2$. At least $3/4$ of its mass is within $R$ of its mean, so some index there has mass at least $3/(4M)$. Among the next $4M$ indices one has mass at most $1/(4M)$. Telescoping gives $p_j-p_{j+1}\ge 1/(8M^2)$.

The ideal threshold response $g_0(k)=\Pr(Y_k\ge h)$ includes **every** missed-count pattern. Explicitly,

$$
g_0(k)=\sum_{\ell=0}^k\binom k\ell\eta^\ell(1-\eta)^{k-\ell}
\Pr(D\ge h-\ell).
$$

Adding one Bernoulli trial twice gives the curvature identity

$$
g_0(n+1)+g_0(n-1)-2g_0(n)=\eta^2(p_{h-2}-p_{h-1}).
$$

Allow an actual calibrated, mode-independent response $0\le g(k)\le1$ with $|g-g_0|\le 1/(256M^2)$ at $k=n-1,n,n+1$. Its curvature at $n$ is then at least $\kappa=1/(64M^2)$. More generally this curvature condition alone is sufficient. A direct calibration can certify it by probing the three adjacent input counts. The output likelihood is the Bernoulli pair

$$
P(\theta)=\sum_{k=0}^N \Pr_\theta(K=k)g(k),\qquad 1-P(\theta).
$$

No run is removed. For a more detailed measurement the Fisher information is at least that of this binary coarsening by Cauchy–Schwarz.

## Uniform lower bound

With the given product input let $L=\langle J_-J_+\rangle=\langle J_+J_-\rangle=n+n^2\operatorname{Tr}(\rho_a\rho_b)$. This follows by normal ordering and independence. In the ideal pure case $F_Q=4\operatorname{Var}(J_y)=2L$ by fixed input counts. To second order in $\theta$ the two adjacent counts acquire probability $\theta^2L/4$ each, since $J_y$ transfers one photon. Conjugating by $(-1)^K$ reverses $J_y$ and preserves the input density and readout, hence $P$ is even. Consequently

$$
P''(0)=\tfrac L2 [g(n+1)+g(n-1)-2g(n)]\ge s\kappa N^2/8 .
$$

On the $N$-photon subspace $\|J_y\|\le N/2$ by single-particle second quantization. Four nested commutators with the readout effect give $|P^{(4)}|\le N^4$. Put $a=\sqrt{s\kappa}/4$. For actual phases $a/N\le\theta\le 2a/N$, Taylor's inequality gives

$$
P'(\theta)\ge \frac{s\kappa N^2\theta}{8}
-\frac{N^4\theta^3}{6}
\ge \frac{s\kappa N^2\theta}{12}.
$$

Thus the complete binary Fisher information obeys

$$
F_{\rm bin}=\frac{(P')^2}{P(1-P)}
\ge \frac{(s\kappa)^3}{576}N^2 .
$$

Since any ideal phase information is bounded by $N^2$, this retains a nonzero, conservative fraction. The derivative bound survives independent phase jitter supported on $[-a/(4N),a/(4N)]$ when the nominal biased phase lies between $5a/(4N)$ and $7a/(4N)$. This is local operation requiring prior phase control.

## Detector resources

One realization of the response uses a balanced passive fan-out to $N$ identical integrating pixels with vacuum in the other inputs. Require resolution up to $d_N$ detected photons per pixel per pulse, reporting a clipped count above that. Sum once and compare to $h$. Choose the least nonnegative $d_N$ with

$$
(d_N+1)!\ge256M^2 N .
$$

All photons originate at one spatial input of the fan-out, so conditional on their number the output occupations are multinomial, independently of internal entanglement: the same spatial superposition factors from every photon's internal coordinate in first quantization. By the factorial moment bound and union bound the chance of clipping anywhere is at most $N/(d_N+1)!$. This proves the stated response tolerance with $d_N=O(\log N/\log\log N)$. Background in this realization is added after clipping. For other clipping or dark-count mechanisms calibrate the three-point curvature itself. Alternatively use at least $128 M^2 N^2$ binary pixels, for which the union bound on collisions gives the same tolerance.

The bandwidth and integration gate must cover the pulses without mode discrimination. Independent Poisson dark counts with mean $O(1/N)$ per pixel per gate suffice for the linear array. For an equal-depth binary splitter tree of depth $O(\log N)$, insertion loss $O(1/(N\log N))$ per stage and $O(1/N)$ loss for the remaining optical path and detection suffice, with uniform channels. These are demanding scaling specifications, not a demonstration that existing devices achieve them.

## Relation to prior work

[Superradiant metrology](https://arxiv.org/abs/1805.00712) and [multimode counting under loss](https://arxiv.org/abs/1910.03323) motivate the input and detector models. See also the [solid-state emitter review](https://arxiv.org/abs/2511.20797) and [multipixel detection experiment](https://www.nature.com/articles/s41566-022-01119-3). The result here is the local one-threshold certificate with the binomial loss and background kept in the likelihood, including a uniform operating interval and clipping budget. Run `python -I -B -X utf8 check.py` to reproduce the [checks](check_output.txt).

## Reproducing the local checks

Run the following command in this directory with python 3.14.0, numpy 2.4.3, scipy 1.17.1. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
