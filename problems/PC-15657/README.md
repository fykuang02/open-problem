# PC-15657 · Spectral-window delocalization beyond the uniform local-law regime

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-015657/). **Partial result.** Consider the exact two-dimensional complex Gaussian block model. For any fixed $0<a<1$, take $W\to\infty$, $\eta=e^{-W^a}$ and $L\ge 2\lceil e^{2W^a}\rceil$. This includes the difficult range $\sqrt{\log N}\ll W\lesssim\log N$. Fix a compact bulk interval $K\subset(-2,2)$.

For every $D>0$ and any deterministic interval $I\subset K$ of length at most $\eta$, the spectral projection satisfies
$$
 \Pr\left(\max_x (1_I(H))_{xx}>C_K\eta\right)
 \le N|I|e^{-DW^a}. \tag{1}
$$
The estimate holds for sufficiently large $W$ depending on the fixed parameters. Thus every unit vector in a prescribed spectral subspace of width at most $e^{A W^a}/N$ has squared maximum component at most $C_K e^{-W^a}$ with probability tending to one, for any fixed $A>0$. This includes arbitrary superpositions. Equivalently, the result applies simultaneously to deterministic windows of length at most $\eta$ with total length at most $e^{A W^a}/N$, separately within each window.

For any deterministic interval $J\subset K$, the expected number of eigenvectors in $J$ violating the same bound is at most $N|J|e^{-DW^a}$. The bound is weaker than $N^{-1+\epsilon}$ in the range of interest. Neither the count in a microscopic interval nor the sine-kernel limit is established.

I use [Lai and Yang, Theorem 1.4, equation (1.13), version 5](https://arxiv.org/pdf/2609.24426v5#page=5), and their auxiliary-torus idea from §8. See also [polynomially growing bands](https://arxiv.org/abs/2503.07606) and the [higher-dimensional analogue](https://arxiv.org/abs/2507.20274). A direct union bound over sites fails when $\log N$ is much larger than $W^a$. My extra step uses a bad event independent of one diagonal variable and weights the failure by its **actual spectral mass** in the requested window. This is compatible with failure of the uniform entrywise resolvent law in Theorem 1.5 of the same paper.

## 1. A single-site estimate independent of the volume

Fix $x$ and $E\in K$. Write $z=E+i\eta$, $G=(H-z)^{-1}$ and $m$ for the semicircle transform with positive imaginary part. For every fixed $B>0$,
$$
 \Pr(|G_{xx}-m(z)|>o(1))\le e^{-BW^a} \tag{2}
$$
with deterministic error threshold tending to zero uniformly in the stated parameters.

Take a square of $n=\lceil e^{2W^a}\rceil$ blocks per side centered up to rounding at the block of $x$. Preserve all internal entries and add independent periodic wrap couplings to make an auxiliary torus $h$ of size $M=(Wn)^2$, with $g=(h-z)^{-1}$. Since $\log M\sim4W^a$, choose $1<A_0<1/a$ and $C_{\rm bw}>\max(A_0+100,1/a)$. Then $(10+\log M)^{A_0}\le W\le(10+\log M)^{C_{\rm bw}}$ for large $W$ and $\eta\ge(\log W)^4/n^2$. The cited (1.13) gives
$$
 |g_{xx}-m(z)|\le(\log W)^3(10+\log M)/W=o(1)
$$
with failure probability $M^{-B'}$ for arbitrarily large fixed $B'$.

Here are details of the transfer that avoid any norm bound on the large external torus. With failure probability at most $C M W^2 e^{-cW^2}$ all entries of $h$ and the original couplings from the square to its exterior have absolute value at most one by Gaussian tails. Let $d(y)$ be the auxiliary block distance to the central block. Conjugating $h$ by the diagonal $e^{\theta d}$ changes it in operator norm by at most $5W^2(e^\theta-1)$ by the row and column sum bounds. Take $\theta=c_0\eta/W^2$ for sufficiently small $c_0$. Then the inverse of the conjugated $h-z$ has norm at most $2/\eta$ by Neumann expansion. Thus $g\delta_x$ has norm at most $(2/\eta)e^{-\theta n/4}$ on the boundary blocks.

Extend this column by zero to the original torus. Its residual under $H-z$ relative to $\delta_x$ has norm at most $C W^2(2/\eta)e^{-\theta n/4}$, because the difference acts only on boundary inputs of this column and again has bounded row and column sums. The inverse on the large torus costs at most $1/\eta$. This error tends to zero and all failure probabilities have the form in (2), increasing $B'$ as required. The auxiliary variables can be integrated out.

## 2. The bad event survives changing the diagonal

Let $h_x$ be the off-diagonal column and $H^{(x)}$ the deleted-site minor. Set
$$
 d_x(E)=\operatorname{Im}(-1/G_{xx})
 =\eta+\operatorname{Im}\langle h_x,(H^{(x)}-z)^{-1}h_x\rangle .
$$
The right side is independent of $H_{xx}$. Since $\operatorname{Im}m$ stays positive and $|m|$ bounded on this bulk set, (2) implies, for a fixed $c_K>0$,
$$
 \Pr(d_x(E)<c_K)\le e^{-BW^a}
$$
for every fixed $B$ and large $W$. If $d_x(E)\ge c_K$ then $\operatorname{Im}G_{xx}\le1/c_K$ for **every** value of the real diagonal. For $I\subset[E-\eta,E+\eta]$ the spectral theorem gives
$$
 (1_I(H))_{xx}\le 2\eta\,\operatorname{Im}G_{xx}\le 2\eta/c_K .
$$

On the bad event use one-site averaging. Conditional on everything except $H_{xx}$, the mean of $(1_I(H))_{xx}$ is at most $C W |I|$. Indeed the diagonal variable has density bounded by $C W$ and, at any positive imaginary part, the integral of the diagonal imaginary resolvent over the real diagonal variable is $\pi$ by the scalar Schur formula. Integrating in spectral energy and applying Stieltjes inversion gives the bound, with a small interval enlargement for endpoints.

Take $E$ to be the midpoint of $I$. A violation at $x$ forces both a bad event and spectral mass above $2\eta/c_K$. The expected mass on the bad event is at most $C W|I|e^{-BW^a}$ by its independence of the diagonal. Markov and a sum over sites give (1), absorbing $CW/\eta$ into the exponent by choosing $B>D+2$. The diagonal of a projection equals the largest squared value at that coordinate among its unit vectors, proving the subspace statement.

## 3. Counting exceptions in a wider interval

For a normalized eigenpair $(\lambda,u)$ with $|u(x)|^2>2\eta/c_K$, the site is bad at $E=\lambda$. Hence the exception count is bounded by
$$
 \frac{c_K}{2\eta}\sum_x\int_J 1_{\{d_x(E)<c_K\}}\,d\langle\delta_x,1_{(-\infty,E]}(H)\delta_x\rangle .
$$
Conditional on the minor and column, the indicator is a fixed measurable function of energy. The averaged spectral measure has density bounded by $CW$ by the preceding argument. Integrating and using (2) pointwise in deterministic energy yields the asserted expected count bound. No independence between the eigenvalue and the minor was assumed.

[Finite test](check.py) · [Output](check_output.txt) · [Record](log.md). This tests the diagonal perturbation identity and the local column transfer. The large-band probability input is the cited local law.

## Reproducing the local checks

Run the following command in this directory with python 3.14.0, numpy 2.4.3. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
