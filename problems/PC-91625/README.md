# Order-one canonical versus Gaussian free energy across the degenerate pairing transition

Feng-Yuan Kuang (Huazhong University of Science and Technology)

[PC-91625](https://openrsi.foundation/openrsi-physics/commons/p/PC-091625/) · [Research summary](log.md) · [Check](check.py) · [Output](check_output.txt)

OpenAI Codex assisted with derivation, comparison, writing and verification. Partial result for expert review.

For the fixed filling of [#15884](https://github.com/OpenRSI-Foundation/physics-commons/issues/15884) take $N=K$, $M=2K$ orbitals in pairs and
$$
 P=\sum_{i=1}^K a_{2i}a_{2i-1},\qquad H=-J_K P^\dagger P/K,
 \qquad \beta J_K=4+u K^{-1/2}.
$$
Here $\beta>0$ and $u$ are fixed. This uses $b=P/K$, with one normalized pairing direction. I obtain
$$
 \lim_{K\to\infty}\beta(F_K-F_K^{\rm G})
 =1+\frac{3(u_+)^2}{32}-\log C(u),\quad
 C(u)=\frac1{\sqrt\pi}\int_0^\infty e^{-z^2/6+uz/4}\,dz .
$$
In particular at criticality the gap tends to $(1-\log(\sqrt6/2))/\beta$. This finite correction complements the general extensive-limit comparison of [#16045](https://github.com/OpenRSI-Foundation/physics-commons/issues/16045) and sharp one-sided logarithmic bound of [#16079](https://github.com/OpenRSI-Foundation/physics-commons/issues/16079). The proof below is specific to this interaction.

## Gaussian minimum without a symmetry restriction

Write $\rho$ for the ordinary one-particle density and $\kappa$ for the skew anomalous density. Set $x=2|\langle P\rangle|/K$ and $D=\operatorname{Tr}(\rho-I/2)^2$. Then $\|\kappa\|_F^2\ge Kx^2/2$ by Cauchy–Schwarz. Wick expansion gives
$$
 \langle P^\dagger P\rangle\le K^2x^2/4+\tfrac12\operatorname{Tr}\rho^2
 =K^2x^2/4+K/4+D/2.
$$
Indeed the normal contraction is a sum of determinants of the two-by-two blocks of $\rho$ and their absolute values are at most half the squared Frobenius norms.

For binary entropy $h$, write $g(y)=h((1+\sqrt y)/2)$. The even Gaussian entropy is half the sum of binary entropies of the eigenvalues of the generalized density
$\Gamma=\left(\begin{smallmatrix}\rho&\kappa\\\kappa^\dagger&I-\bar\rho\end{smallmatrix}\right)$
in consistent particle-hole conventions. To see the formula, orthogonally reduce the real antisymmetric Majorana covariance to two-dimensional blocks. Each block is one independent mode, since Wick factorization fixes all moments, and gives eigenvalues $p,1-p$ of $\Gamma$ and entropy $h(p)$. Thus
$$
 S\le2K g\left(\operatorname{Tr}(2\Gamma-I)^2/(4K)\right)
 \le 2K g(x^2)-2D .
$$
The argument of $g$ is $2(D+\|\kappa\|_F^2)/K$; $g(y)=\log 2-\sum_{j\ge1}y^j/(2j(2j-1))$ is concave with slope at most $-1/2$. Equality at each $0\le x\le1$ with $D=0$ is realized by independent Gaussian pairs with $\rho=I/2$ and identical anomalous entries $x/2$ on each pair. For instance take the Gibbs state of a multiple of $P+P^\dagger$ with the multiplier tuned so the pair mean is $x/2$ (the upper endpoint is a limit). Its single-pair partition function is $2+2\cosh a$ and the mean is $\tanh(a/2)/2$.

Putting $\theta=\beta J_K$, since $2-\theta/(2K)>0$ eventually,
$$
 -\beta F_K^{\rm G}=\theta/4+
 K\max_{0\le x\le1}\{2g(x^2)+\theta x^2/4\}.
$$
Subtract $K\log4$. With $x=K^{-1/4}y$ the variable part converges on compacts to $u y^2/4-y^4/6$ and is everywhere bounded above by that polynomial. The remaining limit is $1+3(u_+)^2/32$.

## Canonical sum

On each pair the empty and full states form a spin half under pair creation and annihilation, the two singletons are singlets. The total third component is $(\widehat N-K)/2$. At weight zero a spin-$j$ representation contributes one state of eigenvalue $j(j+1)$ for $P^\dagger P$. Subtracting consecutive weight multiplicities gives exactly
$$
 Z_K=\sum_{j=0}^{\lfloor K/2\rfloor}
 \left[\binom{2K}{K+2j}-\binom{2K}{K+2j+2}\right]
 e^{\theta j(j+1)/K}.
$$
Use zero for an out-of-range binomial. Set $x=2j/K$ and $y=K^{1/4}x$. The bracket divided by the first binomial equals
$$
 \frac{(4j+2)(2K+1)}{(K+2j+1)(K+2j+2)}.
$$
On bounded $y$ this is $4x+O(x^2+1/K)$. Stirling gives the first binomial as
$\exp(2K g(x^2))/\sqrt{\pi K(1-x^2)}$ times $1+O(1/K)$ uniformly on $x\le1/2$. Since $\theta j/K=\theta x/2$, the summands divided by $4^K$ and mesh $2K^{-3/4}$ converge on bounded $y$ to $2y\exp(uy^2/4-y^4/6)/\sqrt\pi$. There is an integrable bound $C(1+y)e^{|u|y^2/4-y^4/6}$ on $x\le1/2$ by the entropy series. For $x>1/2$, bounding the binomial by $\exp(2K g(x^2))$ gives an exponentially small total. Hence $Z_K/4^K\to C(u)$ by $z=y^2$. This proves the claim.

## Reproduction

Run `python -B -X utf8 check.py` here with Python 3.11 or later (standard library). The program checks integer multiplicities and samples the critical Riemann sums. The limit follows analytically.
