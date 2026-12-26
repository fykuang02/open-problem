# PC-10665 · Certifying the time fraction outside a thermal tolerance

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-010665/)

At fixed effective Planck constant I give a two-sided test of an observable–state pair in any finite spectral window. It decides the limiting bad-time fraction to arbitrary precision in exact spectral arithmetic. It also gives finite observation-time bounds when gaps nearly coincide. It needs the matrix elements in that window and a way to decide exact zero sums of frequencies. Finite-precision near coincidences alone cannot identify an exact resonance. In particular it does not turn classical mixing into a bound in terms of symbol width alone.

## Exactly what is tested

Let $a$ be the classical microcanonical target and $R>0$ the chosen characteristic range. Compress the Hermitian observable to the window and write $B=(A-aI)/R$. Suppose the state $\rho$ is supported there. With full energy projections $P_j$ and $U_t=\exp(-itH/\hbar)$, group terms **before** taking absolute values:
$$
 Y(t)=\operatorname{Tr}(\rho U_t^* B U_t)=\sum_\omega c_\omega e^{i\omega t},
 \quad c_\omega=\sum_{(E_j-E_k)/\hbar=\omega}\operatorname{Tr}(\rho P_j B P_k).
$$
This retains all coherence within degenerate energies. For a tolerance $\epsilon>0$ count $|Y|>\epsilon$ as bad. If $Y$ is constant or $\|B\|\le\epsilon$, the answer is immediate. Otherwise set $X=Y^2/\|B\|^2\in[0,1]$, $b=\epsilon^2/\|B\|^2$. Work on the closure of the real time orbit in the phase torus. Every character averages to zero unless its frequency is zero. By uniform approximation by trigonometric polynomials this is Haar averaging on that closure. The closure is a connected subtorus, and the level $X=b$ has zero Haar measure since the trigonometric polynomial is nonconstant. For instance, in torus coordinates use the finite number of roots in one variable and induct on the exceptional set where every coefficient vanishes. Thus the bad-time density exists, independently of the discarded initial transient.

## A convergent pair of certificates

For $0<d<\min(b,1-b)$ define
$$
 P_{n,u}(x)=\sum_{k=\lceil nu\rceil}^{n}{n\choose k}x^k(1-x)^{n-k},\qquad
 \eta=e^{-2nd^2}.
$$
Let $\mathcal M$ be the constant Fourier coefficient, including **all** resonant sums of frequencies. Then the bad fraction $p$ satisfies
$$
 \mathcal M P_{n,b+d}(X)-\eta\le p\le
 \mathcal M P_{n,b-d}(X)+\eta. \tag{1}
$$
For $x\le b$, the upper binomial tail at $b+d$ is at most $\eta$. For $x>b$ the complementary probability at $b-d$ is at most $\eta$. These estimates follow by exponential Markov optimization, since the binary relative entropy is at least twice squared distance by its second derivative. Thus the sandwich holds pointwise before averaging. As $d\to0$ and $nd^2\to\infty$, both bounds converge to $p$ by bounded convergence. One may stop when a prescribed time-fraction threshold is separated. Exact equality to a decision threshold need not be resolved in finite order.

The coefficients require only convolutions up to order $2n$ in $c$. For the actual observation interval $[T,T+L]$, replace the constant-coefficient operation by weighting **every** frequency $\nu$ in the polynomial with
$$
 e^{i\nu(T+L/2)}\operatorname{sinc}(\nu L/2),\qquad \operatorname{sinc}(x)=\sin(x)/x
$$
with value one at zero. The same pointwise proof applies. If dropping nonzero terms, include an error at most $\sum_{\nu\ne0}|p_\nu|\min(1,2/(L|\nu|))$ for the corresponding polynomial coefficients $p_\nu$. This explicitly displays the price of nearly resonant *sums*, even if the original gaps were all distinct.

## An inexpensive test and systematic bias

Put $q=\sum_{|a_j|>u}w_j$ with $w_j=\operatorname{Tr}\rho P_j$ and $a_j=\operatorname{Tr}(\rho P_j B P_j)/w_j$ on occupied energies. Then $|c_0|\le u(1-q)+\|B\|q=:D$. A cheap sufficient test for $p\le\delta$ is
$$
 D<\epsilon,\qquad \sum_{\omega\ne0}|c_\omega|^2\le\delta(\epsilon-D)^2,
$$
by applying the second moment to $Y-c_0$. Conversely $p\ge (|c_0|-\epsilon)_+/(\|B\|-\epsilon)$ from the first moment. Thus the initial weight on exceptional states is operationally measurable separately from coherent fluctuations. The hierarchy (1) remains applicable when neither low-order test decides. If only an approximation to $a$ with error at most $R\sigma$ is available, use the approximate target at thresholds $\epsilon+\sigma$ for a lower bound and $\epsilon-\sigma$ for an upper bound when $\sigma<\epsilon$.

## A check with identical energy populations

Use energies $0,1,2$ in units $\hbar=1$, real path adjacency with both entries $3/4$ as $B$, and vectors $(1,1,\pm1)/\sqrt3$. At the repeated positive gap the coefficients are $1/2$ and zero respectively. Thus $Y$ is $\cos t$ or identically zero. At $\epsilon=1/2$ the bad fractions are $2/3$ and zero. The check uses $X=Y^2$ directly here, valid since $|Y|\le1$ for these states, and integrates the two polynomials with exact beta-binomial masses $\binom{2j}{j}\binom{2n-2j}{n-j}/4^n$ from the arcsine density. It is an algebra test, not a counterexample satisfying classical mixing.

[Short and Farrelly](https://arxiv.org/abs/1110.5759) address finite-time equilibration under weakened gap assumptions. [Eigenstate thermalization scaling in approaching the classical limit](https://arxiv.org/abs/2012.06361) motivates studying diagonal fluctuations. The test here targets a specified classical value and resolves both tails for the actual pair. It does not supply the missing system-dependent semiclassical matrix estimates.

[Work log](log.md)

## Reproducing the local checks

Run the following command in this directory with python 3.14.0. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
