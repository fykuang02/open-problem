# PC-6549 · An explicit extended interval just below tail index one

[Problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-006549/). **Partial result.** For the specified uniform-diagonal model at marginal scaling I get a sufficient region
$$
0.999999\le\mu<1,\qquad |E|<0.01 .
$$
For every fixed nonempty open window compactly contained in this energy range, the fraction of states in it with $P_2\le K$ converges to zero in probability for every finite $K$. The limiting density of states is bounded below there almost everywhere. Thus the disorder-and-state median diverges with the requested order of limits. I do not prove localization elsewhere, a sharp threshold, a mobility edge or an ergodicity exponent.

The motivation is the marginal case of [Resonance Proliferation Across Localization Transitions](https://arxiv.org/abs/2605.05445). I use local operator convergence and self-adjointness from [Bordenave, Caputo and Chafaï, Theorems 2.2 and 2.3(i) and Appendix A](https://arxiv.org/abs/0903.3528). The additional diagonal-disorder and participation arguments follow.

## Fixed spectral resolution

Write $\alpha=\mu/2$, $z=E+i\eta$ and $G_N=(H-z)^{-1}_{11}$. At fixed $\eta>0$ the limit in law is the diagonal Green function on a Poisson weighted infinite tree,
$$
G=(D-E-i\eta-\Sigma)^{-1},\qquad
\Sigma=\sum_j t_j G_j,\qquad
{\rm intensity}(dt)=\alpha t^{-1-\alpha}\,dt .
$$
Here $D$ is uniform on $[-1/2,1/2]$, the $G_j$ are independent copies on descendant trees, and these and the Poisson points are mutually independent. Before rescaling, the absolute off-diagonal values have tail $x^{-\mu}$ for $x\ge1$, giving exactly the normalization $N^{1/\mu}$. Squaring limiting weights gives the indicated points. The tail parameter called $\alpha$ in the hopping convergence theorem is $\mu$ here. The index $\alpha=\mu/2$ used in this note enters only after squaring the weights. Apply the cited convergence to the hopping operator. The off-diagonal exploration is independent of any iid diagonal. The original rescaled Lévy diagonal vanishes in probability on any fixed finite set of relabeled vertices, so can be removed. The new independent iid unscaled diagonal can be coupled by assigning the same marks after relabeling. It is bounded, preserves the core and essential self-adjointness, and converges on every finite support. The strong resolvent argument therefore still applies. The tree recursion follows by Schur complement at the root, since the incident edge vector is square summable and the descendant operators are self-adjoint.

The mean empirical laws converge weakly to the expected root spectral measure by exchangeability and Stieltjes convergence. Normalized counts concentrate for every fixed interval. Expose independent upper rows including diagonals. Changing one such row changes the symmetric matrix by rank at most two and an interval count by at most four. Bounded differences suffice. Averaging over $D$ gives $\mathbb E\,{\rm Im}\,G\le\pi$, so the limiting law has density at most one by Poisson smoothing. In particular there is no endpoint ambiguity.

## Control of the real self-energy

Put $M=\mathbb E|{\rm Re}\,G|^\alpha$. The marked Poisson exponential formula gives
$$
|\mathbb E e^{iu{\rm Re}\Sigma}|
=\exp(-c_\alpha M |u|^\alpha),\qquad
c_\alpha=\Gamma(1-\alpha)\cos(\pi\alpha/2).
$$
This uses the real part of the scalar stable exponent, without assuming symmetry at nonzero $E$. For $M>0$, Fourier inversion bounds the density of $\operatorname{Re}\Sigma$ by
$$
L=\Gamma(1+1/\alpha)\big/\big[\pi(c_\alpha M)^{1/\alpha}\big].
$$
Convolving with the independent diagonal cannot increase this bound. Since $|G|\le |D-E-{\rm Re}\Sigma|^{-1}$, filling the centered interval first under this density cap yields
$$
M\le (2L)^\alpha/(1-\alpha),\qquad
M^2\le\frac{[2\Gamma(1+1/\alpha)/\pi]^\alpha}{(1-\alpha)c_\alpha}.
$$
In this range $c_\alpha>1.23$, $\Gamma(1-\alpha)<1.8$ and $\Gamma(1+1/\alpha)<2.1$. Use log convexity between $1/2,1$ and between $3,4$ for the upper bounds and the tangent to log Gamma at $1/2$ with slope $-\gamma_{\rm Euler}-2\log2>-2$ for the lower bound. Thus $M\le1.5$.

Let $T=\sum t_j |{\rm Re}\,G_j|$. Its Laplace transform is $\exp(-k s^\alpha)$ with $k=\Gamma(1-\alpha)M\le2.7$. Cauchy-Schwarz applied to $e^{-36T}$ on $T\le0.48$, after bounding the complement contribution by $e^{-17.28}$, gives
$$
\Pr(|{\rm Re}\Sigma|\le0.48)
\ge(1-e^{k36^\alpha-17.28})^2\exp[-k(2-2^\alpha)36^\alpha]>3\cdot10^{-5}.
$$
For the last bound use $36^\alpha\le6$ and $2-2^\alpha<0.59$.

## Instability of vanishing imaginary scale

Let $a=(\mathbb E({\rm Im}\,G)^\alpha)^{1/\alpha}>0$ and $Y={\rm Im}\Sigma/a$. Its Laplace transform is $\exp[-\Gamma(1-\alpha)s^\alpha]$ exactly. The normalized positive jumps have intensity $\alpha t^{-1-\alpha}dt$ by independent marking. Consequently
$$
\Pr(Y^\alpha<0.08)\le e^{-1/0.08}<4\cdot10^{-6},
$$
by looking just at the largest jump. Choose a finite $B$ with $\Pr(Y>B)<10^{-6}$ for the fixed index. Thus with probability at least $2\cdot10^{-5}$,
$$
|{\rm Re}\Sigma|\le0.48,\qquad Y^\alpha\ge0.08,\qquad Y\le B .
$$
Only a union bound is used since the real and imaginary parts are coupled. On this event the integration interval in $u=D-E-{\rm Re}\Sigma$ contains $[-0.01,0.01]$ when $|E|\le0.01$. With $b=\eta+aY$, the conditional integrand for $({\rm Im}\,G)^\alpha$ is $b^\alpha/(u^2+b^2)^\alpha$. Dividing its expectation by $a^\alpha$ gives
$$
1\ge 2\cdot10^{-5}\cdot0.08
\int_{-0.01}^{0.01} [u^2+(\eta+a B)^2]^{-\alpha}\,du .
$$
If $\eta\downarrow0$ and $a\to0$ along any sequence including varying energies in the interval, the right side tends to
$$
1.6\cdot10^{-6}\ \frac{2(0.01)^{1-\mu}}{1-\mu}>3.
$$
This contradiction gives a strictly positive uniform lower bound on $a$ for sufficiently small $\eta$ at each fixed index. Jensen gives $\mathbb E\,{\rm Im}\,G\ge a$. Poisson inversion gives the asserted density lower bound.

## From the tree back to participation

Let $I$ be the sampling window and choose a slightly larger interval $J$ with closure inside the proven range. Write $G_{N,i}$ for each diagonal resolvent entry and $p_{i\ell}=|\psi_\ell(i)|^2$. For $\eta$ smaller than the margin,
$$
\frac1N\sum_{\lambda_\ell\in I}\sum_i p_{i\ell}^2
\le \frac{\eta}{cN}\int_J \sum_i({\rm Im}\,G_{N,i})^2\,dE,\qquad
c=\int_{-1}^1(1+u^2)^{-2}\,du .
$$
All cross terms are nonnegative. Keep just each squared Lorentzian within one width of its center. Take expectations and first let $N$ grow at **fixed** $\eta$, using bounded continuous resolvent tests and exchangeability. In the limit the diagonal integral over $D$ gives
$$
\eta\,\mathbb E[({\rm Im}\,G)^2]\le
\frac{\pi}{2}\,\mathbb E\frac{\eta}{\eta+aY}\longrightarrow0 .
$$
The last step uses the fixed positive law of $Y$, the lower bound on $a$ and bounded convergence. The expression is bounded by $\pi/2$ for energy integration. Letting $\eta$ decrease proves vanishing expected left side. The interval count divided by $N$ converges in probability to a strictly positive mass. By Markov's inequality the fraction with $P_2\le K$ therefore tends to zero, also in expectation since bounded. The empty-window event has vanishing probability. This proves the sampling statement without assuming convergence at the level-spacing scale.

See the [checks](check.py), [output](check_output.txt) and [work log](log.md).

## Reproducing the local checks

Run the following command in this directory with python 3.14.0, numpy 2.4.3, scipy 1.17.1. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
