# PC-10088 · A canonical specification at the free Ginibre edge

[Problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-010088/) · [Bulk DLR framework of Leblé](https://arxiv.org/abs/2410.04958)

I prove number rigidity and give the conditional **density** including the renormalized first and second exterior fields for the $\beta=2$ Ginibre soft edge. The result applies to the same process obtained by edge universality and to deterministic translates and coordinate rescalings. I do not address other temperatures or different limiting processes.

Use planar Lebesgue area $dA$, complex coordinates with outward normal pointing right, and bulk density $1/\pi$. Thus the finite process in edge coordinates has density proportional to
$$
 \prod_{i<j}|z_i-z_j|^2\exp\left(-\sum_i |z_i+a|^2\right),
 \qquad a=\sqrt N .
$$
Use the known local limit $X$ with intensity $\rho(z)=\pi^{-1}\mathbb P(Z>2\operatorname{Re}z)$ for standard real normal $Z$ (see [Hedenmalm and Wennman](https://arxiv.org/abs/1710.06493) for boundary universality). Its intensity follows also by a Poisson limit from (3) below. Multiply the coordinates in the unit-bulk-density convention by $\sqrt\pi$ to obtain these coordinates. The conditioners below use the **actual edge intensity**, so its transition layer is part of the deterministic subtraction.

## 1. Conditional law

Let $D$ be bounded open with null-area boundary, enclosed in $|z|<L/2$ for fixed $L\ge2$. Write $Y=X\cap D^c$. Let $\chi$ be a smooth radial cutoff, one on the unit disk and zero outside radius two, and $\chi_R(y)=\chi(y/R)$. For $p=1,2$ put
$$
 C_p=c_p-\operatorname{pv}\!\int_{|y|\le L}\frac{\rho(y)}{y^p}\,dA(y)
 +\lim_{R=2^j\to\infty}
 \left(\sum_{y\in Y,\ |y|>L}\frac{\chi_R(y)}{y^p}
 -\int_{|y|>L}\frac{\chi_R(y)\rho(y)}{y^p}\,dA(y)\right),
 \quad
 (c_1,c_2)=\left(\frac1{\sqrt{2\pi}},\frac12\right).
 \tag{1}
$$
Principal values delete concentric disks. The random limits exist almost surely and in mean square. Define
$$
 \begin{aligned}
 V_Y(z)={}&-|z|^2+2\!\sum_{y\in Y,\ |y|\le L}\log|z-y|
 -2\operatorname{Re}\left(zC_1+\frac{z^2}2 C_2\right)\\
 &+2\!\sum_{y\in Y,\ |y|>L}
 \left(\log|1-z/y|+\operatorname{Re}\left(z/y+z^2/(2y^2)\right)\right).
 \end{aligned}
$$
The last sum is absolutely and uniformly convergent on $D$ since the terms are $O_D(|y|^{-3})$ and the intensity is bounded. The number $m=|X\cap D|$ is determined by $Y$. Given $Y$, the law inside, with a uniform random ordering, has density on $D^m$ proportional to
$$
 \prod_{i<j}|z_i-z_j|^2\exp\left(\sum_{i=1}^m V_Y(z_i)\right).
 \tag{2}
$$
For $m=0$ take the empty configuration. The normalizer is positive and finite almost surely, since there are only finitely many near points and no boundary points. A constant shift in $V_Y$ is immaterial. For arbitrary bounded Borel windows one can first condition on the exterior of a larger disk and then on the intervening configuration in (2). The large-$L$ fields are unchanged, and the extra finite factors enter the near product.

## 2. Uniform estimates from the finite kernel

Write $X_N$ for the finite configuration and $\rho_N$ for its intensity. With $\zeta=z+a$, $\omega=w+a$, $r=|\zeta|$, $s=|\omega|$, the projection kernel from the orthonormal Gaussian monomials is
$$
 K_N(z,w)=\pi^{-1} e^{-(r^2+s^2)/2}\sum_{k=0}^{N-1}\frac{(\zeta\bar\omega)^k}{k!},
 \qquad \rho_N(z)=K_N(z,z)\le1/\pi .
 \tag{3}
$$
The determinant of this kernel reproduces the joint density by Vandermonde. Projection and the first two correlation functions give, for compactly supported bounded $f$, the complex variance
$$
 \operatorname{Var}\sum_{X_N} f
 =\tfrac12\iint |f(z)-f(w)|^2 |K_N(z,w)|^2\,dA(z)dA(w).
 \tag{4}
$$
For a compact window the factorial moments of counts are bounded by powers of its area divided by $\pi$, by Hadamard's inequality. Therefore variance bounds pass to the limit for fixed compact tests continuous except on area-null sets.

We need the uniform estimate, with $D_z=||z+a|-a|$,
$$
 |K_N(z,w)|\le C e^{-c|z-w|^2}
 +C\,\frac{e^{-c(D_z^2+D_w^2)}}{1+|z-w|}.
 \tag{5}
$$
Factor out $\pi^{-1}e^{-(r-s)^2/2}$ in (3). The remaining sum has coefficients of a Poisson variable of mean $\lambda=rs$ with phases $e^{ik\theta}$ from the angle difference. For $\lambda\le N$ use the full sum minus the upper tail starting at $N$, and for $\lambda>N$ use the given lower sum. The full sum after restoring the prefactor has Gaussian modulus. The selected tail has absolute mass at most $e^{-(\sqrt\lambda-a)^2}$ by the exponential Markov bound with threshold $N$ (use $N\log(N/\lambda)-N+\lambda\ge(\sqrt N-\sqrt\lambda)^2$). Its coefficients are monotone on the chosen range. Summation by parts thus also bounds its modulus by
$$
 \frac{2\mathbb P(\operatorname{Pois}(\lambda)=N)}{|1-e^{i\theta}|}
 \le\frac{C e^{-(\sqrt\lambda-a)^2}}{a|1-e^{i\theta}|}
$$
when the denominator is nonzero, by Stirling. For the lower sum its last coefficient is at most the displayed probability. Combine the bounds using
$|z-w|\le |r-s|+\sqrt\lambda |1-e^{i\theta}|$,
$a\ge1$ and $|r-\sqrt\lambda|,|s-\sqrt\lambda|\le|r-s|$. Polynomial factors in the radial differences are absorbed by decreasing $c$. The zero-radius case follows by continuity. This proves (5).

Let $d\nu_N(z)=e^{-cD_z^2}dA(z)$. Every disk of radius $R\ge1$ has $\nu_N$ mass at most $C R$, uniformly in its centre. Indeed each circle about $-a$ intersects the disk in arc length at most $C R$, and one integrates the Gaussian in the radial variable. Consequently for a function supported in the disk of radius $4R$ with size $O(R^{-p})$ and Lipschitz constant $O(R^{-p-1})$, (4)–(5) imply
$$
 \operatorname{Var}\sum_{X_N} f\le C R^{-2p}.
 \tag{6}
$$
The Gaussian part follows by translating the function and bounding the squared difference integral by the squared displacement times $\|\nabla f\|_2^2$. For the other part take one point in the support, at cost $O(R)$ in $\nu_N$. Within distance $R$ the Lipschitz bound cancels the squared denominator and the other point costs $O(R)$. Outside this distance the integral of the inverse squared denominator is $O(1/R)$ by dyadic rings.

Apply (6) to $(\chi_{2R}-\chi_R)y^{-p}$ for $R>L$. The centered series has summable $L^2$ norms, proving (1) and giving uniform $O(R^{-p})$ truncation errors in $L^2$ also for the finite centered fields. For each fixed $N$ the untruncated fields at infinity use ordinary sums. The initial compact piece away from zero has finite variance.

## 3. Rigidity

Use the small-variance principle of [Ghosh and Peres](https://arxiv.org/abs/1211.2381). Set $f_M=1$ for $|z|\le L$ and $f_M=(1-M^{-1}\log_2(|z|/L))_+$ outside for positive integer $M$. The Gaussian part of (4) costs $O(1/M)$ by $\|\nabla f_M\|_2^2$. For the other part partition into the central disk indexed by zero and shells $2^{i-1}L<|z|\le 2^iL$ for $i\ge1$, of $\nu_N$ mass $O(2^i L)$. For indices $i\le j\le i+1$ the difference is bounded by $C|z-w|/(M2^i L)$, so each such pair costs $O(M^{-2})$. For $j\ge i+2$ use the difference bound $(j-i+1)/M$ and separation at least $2^{j-2}L$, giving $C2^{i-j}(j-i+1)^2/M^2$. Only $i\le M$ contributes. Thus the total variance is $O(1/M)$, also in the limit. Along $M=2^k$ the centered statistics tend to zero almost surely. The limit of $\mathbb E\sum_X f_M-\sum_Y f_M$ gives $m$ as an exterior function.

## 4. Deterministic fields and passage to the conditional law

In finite volume the coefficients replacing $C_1,C_2$ in the conditional density are
$$
 a+\sum_{|y|>L}y^{-1},\qquad \sum_{|y|>L} y^{-2}
$$
by expanding the far logarithms and the shifted quadratic potential. Both sums involve only exterior particles. To compute their means let $m_N(t)$ denote the expected number in radius $t$ about $-a$. Angular integration gives
$$
 \int\frac{\rho_N(y)}{y}\,dA=-m_N(a)/a,\qquad
 \operatorname{pv}\int\frac{\rho_N(y)}{y^2}\,dA=m_N(a)/a^2-\pi\rho_N(0).
$$
For the second identity, move the pole to $b$ in the original, unshifted coordinates. Differentiate $-m_N(|b|)/b$ by $\partial_b=(\partial_{\operatorname{Re}b}-i\partial_{\operatorname{Im}b})/2$ at $b=a$. The derivative of $(\zeta-b)^{-1}$ is the circular principal value of $(\zeta-b)^{-2}$, by integration by parts outside a small disk whose angular boundary factor has mean zero. In particular omitting the intensity term would change the quadratic coefficient.

By (3), $m_N(a)=\int_0^N\mathbb P(\operatorname{Pois}(t)<N)dt$. This is $\mathbb E\min(G,N)$ for $G$ of gamma law with shape $N$ and rate one. Integrating its density gives $N-m_N(a)=e^{-N}N^N/(N-1)!$. Stirling and the Poisson central limit theorem give precisely $c_1,c_2$ of (1) after adding $a$ to the first integral. Subtracting the near-disk integrals passes to the limit as well. The intensities have uniformly bounded gradients on this fixed disk for large $N$, by differentiating (3) on the diagonal and using the maximum Poisson mass at index $N-1$. Thus one may subtract $\rho_N(0)$ in the principal values and use dominated convergence.

Finally test the finite conditional identity with a bounded continuous inside observable and a bounded continuous local exterior observable. First restrict to $m\le M_0$ for a fixed count cutoff. Replace the far fields by their exact deterministic means plus the compact centered terms of (1), and stop the absolutely convergent remainder at radius $R>L$. The expected uniform error in the one-body logarithm is $O_D(1/R)$ by (6) and the intensity bound. For $m\le M_0$ an error $\epsilon$ changes the normalized conditional probabilities in total variation by at most $\min(1,e^{2M_0\epsilon}-1)$, which tends to zero in expectation uniformly in $N$ as $R\to\infty$.

At fixed $R$ the truncated right side passes to the local limit. Almost surely there are no points on the relevant boundaries. The counts are locally constant under such convergence, and the integrals defining numerator and normalizer converge by bounded convergence on $D^m$ for each convergent local configuration, using the finite near products and positive normalizer. Now remove $R$ and then $M_0$ using the same estimates and the count bound. The resulting conditional identity extends to bounded measurable observables by generation and a monotone class argument. Rigidity makes the count argument of the kernel exterior measurable. This proves (2).

[Checks](check.py) · [Output](check_output.txt) · [Research record](log.md). Run `python -B -I -X utf8 check.py` with SciPy for finite checks on the two field constants, logarithmic expansion and dyadic sum.

## Reproducing the local checks

Run the following command in this directory with python 3.14.0, scipy 1.17.1. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
