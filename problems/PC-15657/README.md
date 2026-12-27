# PC-15657 · Delocalization in short spectral windows and a count of exceptional eigenvectors

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-015657/). **Partial result.** Consider the exact two-dimensional complex Gaussian block model. For any fixed $0<a<1$, take $W\to\infty$, $\eta=e^{-W^a}$ and $L\ge 2\lceil e^{2W^a}\rceil$. This includes the difficult range $\sqrt{\log N}\ll W\lesssim\log N$. Fix a compact bulk interval $K\subset(-2,2)$.

For every $D>0$ and any deterministic interval $I\subset K$ of length at most $\eta$, the spectral projection satisfies
$$
 \Pr\left(\max_x (1_I(H))_{xx}>C_K\eta\right)
 \le N|I|e^{-DW^a}. \tag{1}
$$
Here $N=(WL)^2$ and $W$ is sufficiently large depending on the fixed parameters. Write $s=W^a$ and fix $A>0$. Taking $D>A$ gives three distinct consequences.

* **Superpositions in one window.** For a deterministic bulk interval $I$ with $|I|\le\min(e^{-s},e^{As}/N)$, every unit vector in $\operatorname{ran}1_I(H)$ satisfies $\|u\|_\infty^2\le C_K e^{-s}$ simultaneously with probability at least $1-e^{-(D-A)s}$. The added cap $e^{-s}$ is automatic for $A\le3$ since $N\ge4W^2 e^{4s}$.
* **Separate short windows.** For a finite or countable deterministic family $I_j\subset K$ with $|I_j|\le e^{-s}$ and $\sum_j |I_j|\le e^{As}/N$, the same conclusion holds with the same probability separately within each window, by a union bound. No bound on superpositions across their union is asserted.
* **Individual eigenvectors for every fixed $A$.** For any deterministic interval $J\subset K$, §3 bounds the expected number of exceptional eigenvectors by $N|J|e^{-Ds}$. Hence for $|J|\le e^{As}/N$ the probability of **any** exception is at most $e^{-(D-A)s}$ by Markov, with no additional cap on $|J|$.

The component bound is weaker than $N^{-1+\epsilon}$ in the range of interest. Neither the count in a microscopic interval nor the sine-kernel limit is established.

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

## 4. Why the superposition cap matters

At $L=2\lceil e^{2s}\rceil$ the ratio $(e^{As}/N)/\eta$ is asymptotic to $e^{(A-3)s}/(4W^2)$, which diverges for $A>3$. Even staying inside a compact bulk interval, we can then choose deterministic windows of length $b\gg\eta$ within the budget. For a fixed site $x$ the vector $1_I(H)\delta_x/\|1_I(H)\delta_x\|$ has squared component $(1_I(H))_{xx}$ at $x$ whenever the denominator is positive. In fact this mass is at least $c b$ with high probability.

To see this, take a fixed bulk enlargement $K'$ containing $K$ in its interior. Apply (2) at the points of an $\eta$-spaced grid in $K'$ for this one site. The union costs $O(e^s)$, so with high probability the imaginary parts are bounded above and below by positive constants at all grid points. Every grid cell of width $\eta$ centered at such a point has site spectral mass at most $C\eta$ by the upper bound and the resolvent kernel. Cells cover $K$ and a fixed neighborhood of it for large $W$.

At a grid point $E$ in the middle half of $I$, the contribution from outside $I$ to $\operatorname{Im}G_{xx}(E+i\eta)$ is at most
$$
 C\sum_{j\ge b/(4\eta)-1}(1+j^2)^{-1}+O(\eta)=O(\eta/b)+O(\eta)=o(1).
$$
Indeed at distance about $j\eta$ the kernel is bounded by $C/[\eta(1+j^2)]$, with at most two cells per index. Uncovered energies are a fixed distance away. Thus the contribution from $I$ is bounded below at each such point. Sum over these points and multiply by $\eta$. The lower bound is $c b$, whereas for any spectral energy $\lambda$ the sum of $\eta^2/((E-\lambda)^2+\eta^2)$ over an $\eta$-grid is bounded by an absolute constant. Integrating this last estimate against the site measure restricted to $I$ proves the mass lower bound. The projected vector therefore violates a uniform $C_K\eta$ superposition bound in these wider windows.

[Finite test](check.py) · [Output](check_output.txt) · [Record](log.md). This tests the diagonal perturbation identity and the local column transfer. The large-band probability input is the cited local law.

## Reproducing the local checks

Run the following command in this directory with python 3.14.0, numpy 2.4.3. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
