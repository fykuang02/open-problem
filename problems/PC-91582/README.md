# A second-moment test using the inverse finite-connectivity kernel

Feng-Yuan Kuang (Huazhong University of Science and Technology)

[PC-91582](https://openrsi.foundation/openrsi-physics/commons/p/PC-091582/) · [Check](check.py) · [Output](check_output.txt) · [Research summary](log.md)

OpenAI Codex assisted with derivations, comparisons, writing and checks. Conditional research note, for the archive only.

## A conditional estimate

Use $\tau=\tau_p$ and $W=W_p$ of the question. Assume the fixed-$p$ exponential decay listed in the proposal. Put
$$
 \chi=\sum_x\tau(x),\quad m^2=\frac{2\chi}{\sum_x x_1^2\tau(x)},\quad
 \widehat D(k)=1-\frac{\chi}{\widehat\tau(k)},\qquad
 \widehat\tau(k)=\sum_x\tau(x)e^{ik\cdot x}.
$$
Then $D$ has some exponential decay at fixed $p$. For $0<\epsilon<1/2$ set $R=(1+\epsilon)m$. If
$$
 H(R):=\sum_x|D(x)|\{\cosh(R|x|)-1-R^2|x|^2/2\}\le\epsilon,
$$
then for the Euclidean unit ball $B$,
$$
 (1-\epsilon)m B\subset W\subset (1+\epsilon)m B,\qquad
 d_H(W/\xi_p(e_1),B)\le 2\epsilon/(1-\epsilon).
$$
This supplies a sufficient condition in terms of an inverse kernel on the real Fourier torus. The required estimate on $H$ as $p\downarrow p_c$ is **unproved**. In particular exponential decay of $\tau$ for each $p$ does not by itself imply the test.

## Proof

For finitely supported coefficients $c_x$ the quadratic form with entries $\tau(x-y)$ is the expected sum over finite open clusters of the squared absolute cluster sums of $c_x$. Isolated vertices alone contribute $(1-p)^6\sum|c_x|^2$. Testing truncated plane waves on growing cubes and using summability gives $\widehat\tau(k)\ge(1-p)^6$. The analytic extension from exponential decay has no zeros in a sufficiently small complex strip by compactness. Shifting the Fourier coefficient contours there proves the asserted decay of $D$.

For unit $u$ use the functions
$$
 F(z)=\chi^{-1}\sum_x\tau(x)\cosh(z\,u\cdot x),\qquad
 G(z)=1-\sum_x D(x)\cosh(z\,u\cdot x).
$$
Their product equals one near zero by symmetry and analytic continuation. The hypothesis gives analyticity of $G$ for $|\Re z|<R$ and continuity on its closure. Cubic symmetry and the definition of $m$ yield $G(z)=1-z^2/m^2+O(z^4)$. On $0\le z\le R$ the absolute remainder is bounded by $H(R)$, termwise by the nonnegative cosh remainder. Thus $G$ is positive up to $(1-\epsilon)m$ and negative at $R$.

The Taylor radius of $F$ is the radial convergence threshold by nonnegative coefficients and monotone summation. It equals the first positive zero of $G$: a smaller finite radius would permit continuation at that positive endpoint by $1/G$. To see why this fails, derivatives there from below equal the sums of the differentiated nonnegative Taylor series by monotone convergence. Taylor expansion at the endpoint for a small positive increment then gives convergence of the original series beyond the radius by summation in either order. Conversely convergence beyond a zero would contradict $FG=1$. Convexity and the interior neighbourhood of zero ensure radial thresholds are unchanged by closure. This proves both inclusions. The same inclusions bound the axial support, giving the stated normalized estimate.

## Limitation

A large $H$ can come from isotropic higher terms as well. This test cannot certify nonconvergence or anisotropy when it fails. It uses only fixed-parameter decay as recorded by the proposal and makes no independent check of its cited asymptotic theorem.

## Commons records consulted

- [Proposal #15753](https://github.com/OpenRSI-Foundation/physics-commons/issues/15753)
