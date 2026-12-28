# An infrared bound through odd volumes and a spin-half XY correlation window

Partial result for [PC-90533, proposal #3837](https://github.com/OpenRSI-Foundation/physics-commons/issues/3837). Write $b=\beta J$, $V=L^2$ and $H/J=-\sum_{\langle ij\rangle}(X_iX_j+Y_iY_j)$ on the periodic square with spin one-half. Set $C(x)=\langle X_0X_x\rangle$, so $G_{L,\beta}(x)=2C(x)$ by symmetry.

**Theorem.** There is an absolute $c>0$ such that at all sufficiently large finite $b$,
$$
 \liminf_{L\to\infty}G_{L,\beta}(x)\ge c
 \qquad (|x|\le e^{0.16 b}) .
 \tag{1}
$$
Here $|\cdot|$ is Euclidean, and the volume runs through **all** integers. In particular the sum of correlations in any periodic limit is bounded below by a constant times $e^{0.32 b}$.

[Qian and Yu, #4849](https://github.com/OpenRSI-Foundation/physics-commons/issues/4849) proved this type of bound through $e^{0.0001 b}$ on even tori. I use their [infrared and neighboring-site argument](https://github.com/QingyunQian/OpenProblemHunter/blob/75fae2c4c459b2e9b993457a343dbd42c3f66aa8/problems/PC-090533-xy-window/README.md). The additional steps are a Gaussian-source comparison across parities, a mixed-component inequality, a dimer trial state and a weighted moment estimate. [Misaki's dichotomy](https://hexagonmath.org/pdf/2612.06586v1) does not certify the low-temperature algebraic regime at spin one-half. Equation (1) leaves the infinite-distance tail at each fixed temperature open.

## 1. Moving the Duhamel bound across parities

Let $k$ be a torus momentum in radians, $X_k=V^{-1/2}\sum_x e^{ik\cdot x}X_x$, $\gamma=(\cos k_1+\cos k_2)/2$ and $\ell=4(1-\gamma)$. Use $S(k)=\langle X_k^* X_k\rangle$ and $D(k)$ for the corresponding normalized Duhamel product, with the two Gibbs factors at times $u b,(1-u)b$ integrated over $0\le u\le1$. First take a subsequence on which
$$
 V^{-1}\sum_k D(k)\,\delta_k\to\nu,\qquad V^{-1}\sum_k S(k)\,\delta_k\to\sigma
$$
weakly at fixed $b$. This is always possible since $0\le D\le S$ by the logarithmic versus arithmetic mean and $\int d\sigma=1/4$. Write $dk$ for probability Haar measure on the momentum torus. I claim
$$
 d\nu\le \frac{dk}{b\ell}\qquad(k\ne0).
 \tag{2}
$$

Let $F$ be a fixed real finite convolution of sum zero, $h$ a vector of independent real standard Gaussians and $X(v)=\sum_x v_xX_x$. Introduce
$$
 p_L(t)=V^{-1}\log \mathbb E_h\operatorname{Tr}\exp(-bH/J+\sqrt t\,X(Fh)),\qquad t\ge0 .
$$
In the $X$ eigenbasis take $Y$ to have both off-diagonals $1/2$. Split the exponential by the Trotter formula into diagonal terms and the exponential of the $YY$ sum. The latter has nonnegative entries. Each resulting path contributes a nonnegative coefficient times $\exp(\sqrt t\,v\cdot h)$ for a real vector $v$. Averaging gives $\exp(t|v|^2/2)$, so the log is convex in $t$. The limit preserves convexity by dominated convergence, since the trace of the products is bounded in absolute value by $2^V\exp(b V+\sqrt t\,\|Fh\|_1/2)$. Taylor expansion under the integral gives
$$
 p_L'(0+)=\frac1{2V}\sum_k |\widehat F(k)|^2 D(k).
 \tag{3}
$$

On even tori use Gaussian domination as proved in §1 of Qian and Yu. Completing the gradient square with the zero-mean shift solving $b(-\Delta)w=\sqrt t Fh$ bounds the ratio of the perturbed trace to the unperturbed one by $\exp[t(Fh,(-\Delta)^{-1}Fh)/(2b)]$. Thus
$$
 p_L(t)-p_L(0)\le -\frac1{2V}\sum_{k\ne0}\log\left(1-\frac{t|\widehat F(k)|^2}{b\ell(k)}\right).
 \tag{4}
$$
The ratio inside is uniformly bounded before multiplication by $t$, since $\widehat F(0)=0$. Take $t>0$ sufficiently small.

For either parity $p_L(t)-p_{2L}(t)=O_{F,b,t}(1/L)$. Indeed, compare the doubled square with four independent periodic copies of the original. Couple by using the same Gaussian at each site. Cut both bond sets along the tile boundaries and set to zero all Gaussians within the filter range of the boundaries. The resulting Hamiltonians with source coincide. For either original trace the change in log trace is bounded by $C bL+C_F\sqrt t\sum_{\rm strip}|h_i|$ by the operator norm bound for log trace. The cut trace is independent of those strip Gaussians, so upper and lower comparisons after averaging cost $O_{F,b,t}(L)$ in log trace, by Gaussian exponential moments. This also works at $t=0$.

Use convexity to bound (3) by a secant, apply the comparison at **fixed** $t$, and pass to the limit in (4) on doubled volumes. The bounded integrand has at most an isolated discontinuity. Sending $t$ to zero now yields
$\int|\widehat F|^2d\nu\le\int|\widehat F|^2dk/(b\ell)$.
For a nonnegative even continuous test supported off zero, approximate its square root divided by $\ell$ uniformly by real even trigonometric polynomials and multiply back by $\ell$. The resulting squared filters pass to the limit on both sides since $\ell^2/\ell$ is integrable. Evenness of both measures suffices for arbitrary tests, proving (2).

## 2. The local inputs

Along the same subsequence assume convergence of the nearest-neighbor $X$ and $Z$ correlations to $a,d$, respectively. Subscript $L$ denotes finite-volume values. The double commutator of $X_k$ with $H/J$ and $X_k^*$ has mean $4(a_L-d_L\gamma)$ by spin commutation. Its nonnegativity at momenta approaching $(\pi,\pi)$ gives $d\ge -a$, and at zero gives $d\le a$. The **mixed** inequality of [Benassi, Lees and Ueltschi, Theorem 1](https://arxiv.org/pdf/1510.03215) at equal time applied to $X_0X_e$ and $Y_0Y_e$ on a bond gives $-d/4\le a^2$, since $XY=iZ/2$.

For an energy test pair horizontal neighbors in disjoint dimers and use on each the state
$(|++\rangle+u|--\rangle)/\sqrt{1+u^2}$ in the above basis with $u=1/12$. An unmatched column costs $O(L)$ in total energy. A dimer contributes $1/4+u/(2(1+u^2))$ to the sum of $XX+YY$, a bond between dimers contributes $1/4-u^2/(1+u^2)^2$, and their counts per site tend to $1/2$ and $3/2$. The entropy is at most $V\log2$ and the Gibbs energy per site in units of $J$ equals $-4a_L$. Therefore
$$
 a\ge\frac18+\frac{u}{16(1+u^2)}-\frac{3u^2}{8(1+u^2)^2}
             -\frac{\log2}{4b}\ge A:=0.1275
$$
for sufficiently large $b$.

The spectral Falk–Bruch estimate in §1 of Qian and Yu gives
$S(k)\le D(k)+\sqrt{bD(k)(a_L-d_L\gamma)}$.
For any nonnegative continuous test off zero, bound the root by $(rD+b(a_L-d_L\gamma)/r)/2$ with $r$ a positive continuous function. Take weak limits and apply (2). Optimizing pointwise, or using $r=b\sqrt{\ell(a-d\gamma+\delta)}$ on the support and sending $\delta$ to zero, yields
$$
 d\sigma\le \left(\frac1{b\ell}+\frac{\sqrt a}2 W_a\right)dk,\quad
 W_a=\begin{cases}
 \sqrt{(1+4a\gamma)/(1-\gamma)},&\gamma\ge0,\\
 1,&\gamma<0 .
 \end{cases}
 \tag{5}
$$
Here the two cases use $d\ge-4a^2$ and $d\le a$. This estimate only holds off zero.

## 3. Keeping a fraction of the on-site mass

Write $C$ now for the limiting correlation. Let $P=1/4+3\gamma/4$, $C_*(x)=\sum_{|e|=1}C(x+e)/4$ and $C_P=(C+3C_*)/4$. Then
$$
 C_P(0)-C_P(x)=\int (1-\cos(k\cdot x))P\,d\sigma,\qquad C_P(0)=1/16+3a/4.
$$
The integrand kills a possible atom at zero. Keep $P_+=\max(P,0)$ in the upper bound from (5). The first term costs at most
$$
 \frac1b\left[\frac{\log(1+|x|)}{2\pi}+O(1)\right].
$$
Indeed $P_+\le1$ and $1/\ell=1/|k|^2+O(1)$ near zero. Along each radial direction $\omega$ the unit-disk radial integral is $\int_0^{|\omega\cdot x|}(1-\cos v)\,dv/v\le\log(1+|x|)+O(1)$ by integration by parts above one.

Put $H(a)=\int P_+ W_a\,dk$. The second term costs at most $\sqrt a H(a)/2+o(1)$ as $|x|\to\infty$, uniformly in $a\in[A,1/4]$ by Riemann–Lebesgue and compactness of this continuous family in $L^1$. The function $\sqrt a H(a)/2$ is concave since each relevant square root is of the form $\sqrt{a+c a^2}$ with $c\ge0$. Its derivative at $A$ is at most
$$
 \frac{H(A)}{4\sqrt A}\left(1+\frac{4A}{1+4A}\right)<3/4 .
$$
The bound $H(A)<0.735$ certified below gives
$$
 1/16+3a/4-\sqrt a H(a)/2-\frac{0.16}{2\pi}>0.001 .
$$
It suffices to test $a=A$ by the derivative estimate. This leaves a uniform positive floor for $C_P$ for $R\le |x|\le e^{0.16b}$ once $R$ and then $b$ are large. The same-component inequality of Benassi et al. gives $C(x)\ge4 C(y) C(x-y)$ using $X_y^2=1/4$. Thus $C(x)\ge 4a C_*(x)$, which transfers the floor to $C$. Iterating along a shortest path handles $|x|<R$ with $C(x)\ge(4a)^{|x|_1}/4$. All estimates hold for every subsequential limit, proving (1).

## 4. Integral certificate

Let $g=|\gamma|$. Its $j$th moment is $m_j^2$, where $m_j=\mathbb E|\cos U|^j$ for a uniform angle $U$, since $(U+V,U-V)$ is Haar for independent uniform angles. Use $m_0=1$, $m_1=2/\pi$, $m_{j+2}=(j+1)m_j/(j+2)$. The sign of $\gamma$ is symmetric. For $0\le g\le1$ one has
$(1-0.13g)^2(1+g)\ge1+0.51g$ by expansion and $(1-3g)_+\le(1-g)^3$. Hence
$$
 H(A)\le\frac12\mathbb E\left[
 \frac{(1/4+3g/4)(1-0.13g)(1+g)}{\sqrt{1-g^2}}+
 \frac{(1-g)^3}{4}\right].
$$
Expand the inverse square root with coefficients $m_{2j}\le(3j+1)^{-1/2}$ (induction). The numerator is at most two. From index $M=600$ the contribution is thus at most $\sum_{j\ge M}(3j+1)^{-3/2}\le2/(3\sqrt{3M-2})$. For the preceding terms use rational arithmetic with $3.14159<\pi<3.14160$ and signs of the polynomial coefficients.

Run `python -B -I -X utf8 check.py` for the [exact checks](check_output.txt). See the [research record](log.md).
