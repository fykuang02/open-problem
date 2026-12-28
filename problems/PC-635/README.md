# A common first correction in total variation for all ergodic Heisenberg phases

Partial result for [PC-635](https://openrsi.foundation/openrsi-physics/#commons/p/PC-635). Use unit coupling, inverse temperature $\beta$ and $d\ge3$. Count each bond once. Let $L=-\Delta$ have diagonal $2d$, $G=L^{-1}$ on the infinite lattice, $u=G(0)$ and $v=G(e_1)=u-1/(2d)$. Use **any** translation-ergodic Gibbs state and orient its mean as $m e_3$. Put $\pi_x=\sqrt\beta(S_x^1,S_x^2)$ and $s_x=S_x^3$.

[Qian, #5637](https://github.com/OpenRSI-Foundation/physics-commons/issues/5637) proves orientation, leading magnetization and transverse Gaussian estimates uniformly over phases, including a Wasserstein bound for nonnegative averages with unrestricted support. I take the [domination and rotation estimates there](https://github.com/QingyunQian/OpenProblemHunter/blob/a9879602bee744935db48f1b4d3e0cda0d4773c2/problems/PC-000635-result/proof.md) as inputs. [Giuliani and Ott](https://arxiv.org/abs/2302.07299) prove all-order polynomial expansions for selected states. Here I address the possibility of distinct phases with the same magnetization direction, without reflection or residual rotation symmetry of a phase.

## 1. Result

Fix a number $k$ of distinct sites, with **arbitrary, possibly temperature-dependent positions**. Their joint transverse law differs from the following common signed approximation in weighted total variation by $O_{k,d,p,\eta}(\beta^{-4/3+\eta})$ for every $\eta>0$ and polynomial weight $1+|\pi|^p$, $p\ge0$. The approximation has characteristic function, for two-component tests $f$ supported on those sites, $g=Gf$, $Q=\sum_x f_x\cdot g_x$,
$$
 e^{-Q/2}\left[1+\frac{vQ}{2\beta}
 -\frac1{8\beta}\sum_{xy\ {\rm bond}}(|g_x|^2-|g_y|^2)^2\right].
 \tag{1}
$$
In particular two translation-ergodic Gibbs states having the same mean direction have $k$-site **full spin** marginals within $O_{k,d,\eta}(\beta^{-4/3+\eta})$ in total variation. Moreover
$$
 m=1-\frac u\beta-\frac{u}{2d\beta^2}+O_{d,\eta}(\beta^{-7/3+\eta}).
 \tag{2}
$$
The estimates give no uniqueness at fixed temperature and do not control the total variation on growing numbers of sites. [#4120](https://github.com/OpenRSI-Foundation/physics-commons/issues/4120) concerns dimension two, outside our hypotheses.

## 2. Localizing a rotation score

For clarity take $f$ of Euclidean norm one on the $2k$ coordinates, write $X=\sum f_x\cdot\pi_x$, and use frequency $t\ge0$. Constants below can depend on $d,k$. By Qian's estimate (1), all fixed moments of $\pi_x$ are bounded uniformly, and $\Pr(s_x<1/2)\le C e^{-c\beta}$ since $m=1-O(\beta^{-1})$. Thus for every fixed finite $q\ge1$,
$$
 s_x=1-|\pi_x|^2/(2\beta)+O_{L^q}(\beta^{-2}).
$$
Here $L^q$ refers to the Gibbs law. For a finite vector field $a$ let $D_a$ be the infinitesimal rotation
$D_a\pi_x=a_xs_x$, $D_as_x=-a_x\cdot\pi_x/\beta$.
Write $\nabla a=a_x-a_y$ on each arbitrarily oriented bond. Invariance of sphere area and the Gibbs specification give
$$
 \mathbb E D_a H=\mathbb E H Z(a),\qquad
 Z(a)=\sum_{xy}\nabla a\cdot(\pi_x s_y-\pi_y s_x).
$$
For the residual $Y(a)=\sum (La)_x\cdot\pi_x-Z(a)$ the estimate from #5637 gives
$$
 \|Y(a)\|_2\le C\beta^{-1/2}\|\nabla a\|_{\ell^2}.
 \tag{3}
$$
Use the scalar estimate on each component and add. Direct use of the local formula and the moment bounds also gives $\|Y(a)\|_2\le C\beta^{-1}\|\nabla a\|_{\ell^1}$.

Use the field $a=g_R$ obtained by multiplying each translated Green kernel in $g$ by a smooth spatial cutoff at distance $R$, one within $R$ and zero beyond $2R$. We use
$$
 \begin{split}
 &\|\nabla(g_R-g)\|_{\ell^2}\le C R^{1-d/2},\quad
 \|\nabla g_R\|_{\ell^1}\le CR,\quad
 \|g_R-g\|_\infty\le C R^{2-d},\\
 &\|Lg_R-f\|_\infty\le CR^{-d},\quad
 \|Lg_R-f\|_{\ell^1}\le C,\quad
 \sum_{xy}|\nabla g_R|(|g_R(x)|+|g_R(y)|)\le C\log(2R).
 \end{split}
$$
Indeed $G$ and its first differences are bounded by $C(1+|x|)^{2-d}$ and $C(1+|x|)^{1-d}$. For instance split the inverse Fourier multiplier on dyadic annuli of radii $h\le1$ and a smooth remainder. Rescaling and integrating by parts gives $C_M h^{d-2+j}(1+h|x|)^{-M}$ on each annulus for difference order $j=0,1$, using the quadratic zero of the symbol. Sum the bounds. The cutoff estimates follow by the product rule and harmonicity. In the last sum apply Hölder on each pair of translates with exponents $d/(d-1)$ and $d$, each norm costing at most the corresponding root of the logarithm.

From now on set $R=\beta^4$, $a=g_R$, $Y=Y(a)$, $D=D_a$, and $B=X-\sum (La)_x\cdot\pi_x$. Then
$$
 \|Y\|_2\le C\beta^{-2/3},\qquad \|B\|_2\le C\beta^{-2}.
 \tag{4}
$$
For the first, split off $g_s$ at $s=\beta^{1/3}$, applying the direct bound to $g_s$ and (3) to $a-g_s$. For the second use Gaussian domination and the Dirichlet energy of $g-a$. These estimates also apply to single-coordinate tests centered at any site.

## 3. Two applications of the rotation identity

Write $c(t)=\mathbb E e^{itX}$, $b(t)=\mathbb E Y e^{itX}$ and $A=DX$. Since $X=Z+Y+B$, the exact differentiated equations, with small terms bounded using (4), give
$$
 \begin{split}
 c'+tQc&=-t\mathbb E (A-Q)e^{itX}+i b+O(\beta^{-2}),\\
 b'+tQb&=i\mathbb E (DY)e^{itX}
              +O((1+t)\beta^{-4/3}).
 \end{split}
 \tag{5}
$$
Indeed the second error contains $i\mathbb E Y(Y+B)e^{itX}$ and $-t\mathbb E Y(A-Q)e^{itX}$, using $\|A-Q\|_2=O(\beta^{-1})$. Both initial values are known, $c(0)=1$, $b(0)=0$ by the transverse mean and integration by parts.

For a vector field $z$ define quadratic forms
$$
 \begin{split}
 P(z)&=-\tfrac12\sum_x(f_x\cdot a_x)|z_x|^2,\\
 H(z)&=\sum_{xy}\left[-\tfrac12|\nabla a|^2(|z_x|^2+|z_y|^2)
 +\nabla a\cdot(z_y(a_x\cdot z_x)-z_x(a_y\cdot z_y))\right].
 \end{split}
$$
The coefficient absolute sums are $O(\log(2R))$. In $L^1$,
$$
 A-Q=\beta^{-1}P(\pi)+O(\beta^{-2}),\qquad
 DY=\beta^{-1}(P-H)(\pi)+O(\beta^{-2}).
 \tag{6}
$$
For the second formula, differentiating $Z$ yields the $s_x s_y$ term times $|\nabla a|^2$ and exactly the second term of $H$ divided by $\beta$. The constant term cancels $\sum (La)_x\cdot a_x$ exactly. Replacing $La$ by $f$ in the first quadratic costs at most $C R^{2-d}$ in mean by the cutoff estimates and summing $|a|$ on its support.

Inside either quadratic expectation in (5) we may use a two-component centered Gaussian field $W$ of covariance $G$ times identity. For a quadratic $U$ as above,
$$
 \mathbb E U(\pi)e^{itX}=
 e^{-t^2Q/2}(\mathbb E U(W)-t^2 U(g))
 +O((1+t)^4\beta^{-2/3}\log(2R)).
 \tag{7}
$$
To verify the error, (5) or a single rotation and (4) give $|c(t)-e^{-t^2Q/2}|\le C(t+t^2)\beta^{-2/3}$ by integration with kernel $e^{-(t^2-s^2)Q/2}$ for $0\le s\le t$. For one extra coordinate $\pi_i$ rotate with the corresponding cutoff Green field, moving it onto the exponential at cost $O((1+t)\beta^{-2/3})$ by (4). This gives $it g_i c(t)$ up to that error, with $i$ in $it$ denoting the imaginary unit. With a second coordinate $\pi_j$ the derivative additionally gives $G_{ij}c(t)$ up to the same error, writing $G_{ij}$ for the component covariance. The remaining term is $it g_i$ times the one-coordinate expectation. All errors are uniform in positions by bounded moments and Cauchy–Schwarz. Summing absolute coefficients proves (7).

## 4. Coefficients and norms

By Gaussian contraction,
$$
 \mathbb E P(W)=-uQ+O(R^{1-d/2}),\quad
 \mathbb E H(W)=(-2u+v)Q+O(R^{1-d/2}).
$$
For the deterministic shifts,
$$
 4P(g)-H(g)=-\tfrac32\sum_{xy}(|g_x|^2-|g_y|^2)^2+
 O(R^{1-d/2}+R^{2-d}\log(2R)).
$$
Indeed replace $g$ by $a$ first in the quadratic arguments, and $f$ by $La$. Summation by parts turns $P(a)$ into a bond sum. On one bond put $l=|a_x|^2$, $r=|a_y|^2$, $w=a_x\cdot a_y$. Then the contributions to $P,H$ are $-(l^2+r^2-(l+r)w)/2$ and $-(l+r)^2/2+2(l+r)w-2lr$. Replacing the square-difference energy by that of $g$ uses the gradient and sup norm estimates.

Integrate (5) first for $b$ and then for $c$. Since the forcing terms from (7) have the Gaussian factor, their polynomial multipliers are simply integrated. With $P_0,H_0$ the Gaussian means, the correction to $c(t)$ is
$$
 \beta^{-1}e^{-t^2Q/2}
 \left[-\tfrac{t^2}2(2P_0-H_0)
       +\tfrac{t^4}{12}(4P(g)-H(g))\right].
$$
All discarded errors are bounded by $C(1+t)^8\beta^{-4/3}$ using the kernel bound one. This yields (1) at test $tf$ with that absolute error.

To pass to weighted total variation, first multiply the Gibbs law by a smooth cutoff at the $k$ sites, one when all $s_x\ge 1/2$, vanishing if any $s_x\le1/4$. The cost with every fixed polynomial weight is exponentially small. The Fourier transform of this cut measure is bounded by $C_M(1+t)^{-M}$ for every fixed $M$, uniformly in the unit test and the positions. Here are details. Pick a coordinate with $|f_i|\ge1/\sqrt{2k}$. Use the rotation with $a$ the corresponding unit coordinate, for which $D e^{itX}=it f_i s_x e^{itX}$. Move $D$ off the exponential by parts, dividing the test by $s_x$ on the cutoff. Each iteration costs $C/t$ times a finite sum of smooth bounded cutoff factors times polynomials in the local $\pi,s$ and $\beta^{-1}$. Indeed the score is a nearest-neighbor sum of $\pi_x s_y-\pi_y s_x$ components and rotation preserves this polynomial class. The needed moments are uniform. This proves the asserted decay.

For (1) the Fourier tail is uniformly Gaussian times a bounded-coefficient polynomial, since $Q\ge1/(4d)$ for unit tests, $Q\le C_k$, and the displayed quartic is bounded using $\|g\|_\infty$ and its energy. Its inverse transform has the same type of bound. Fourier inversion on the ball $t\le\beta^\delta$ therefore costs $O(\beta^{-4/3+(2k+8)\delta})$ in density sup norm, while the exterior costs $O(\beta^{-(M-2k)\delta})$. Integrate the density difference on the spin-coordinate ball of radius $\beta^\delta$ with weight $1+|\pi|^p$, using uniform moments of all orders to bound the tails. First choose $\delta$ small depending on $k,p,\eta$ and then $M$ and the moment order large. This gives the stated rate.

The full-spin assertion follows by mapping to the positive hemisphere and adding the exponentially small exceptional mass. Finally (1) gives $\mathbb E|\pi_0|^2=2u(1-v/\beta)+O(\beta^{-4/3+\eta})$ and $\mathbb E|\pi_0|^4=8u^2+O(\beta^{-1})$. Expand $s_0$ through the quartic term using the same tail bound to obtain (2).

## Checks

Run `python -B -I -X utf8 check.py` with the standard library. The [exact checks](check.py) test arbitrary two-component bond data, Gaussian contractions and coefficients from the coupled differential equations. No finite-size extrapolation enters the result. [Output](check_output.txt) · [Research record](log.md).
