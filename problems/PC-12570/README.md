# The transverse eigenbranch of a planar active interface through fourth order

Feng-Yuan Kuang (Huazhong University of Science and Technology)

[PC-12570](https://openrsi.foundation/openrsi-physics/commons/p/PC-012570/) · Research extension · Pending independent review

[Abylkairov, #7182](https://github.com/OpenRSI-Foundation/physics-commons/issues/7182) resolves the normal linear problem. The transverse height mode and its capillary tension are studied by [Fausti et al.](https://arxiv.org/abs/2103.15563). Here we construct an eigenfunction of the **full transverse linearization** for small nonzero transverse wavenumber $q$ and compute the next coefficient, including a term from distances of order $1/q$. This also gives a sign test at vanishing cubic coefficient. We do not prove stability of all other modes or nonlinear stability.

Use the deterministic constant-mobility equation
$$
 \partial_t\phi=\Delta(f'(\phi)-K\Delta\phi+\lambda|\nabla\phi|^2)
 -\zeta\nabla\cdot[(\Delta\phi)\nabla\phi].
$$
Take the increasing planar coexistence profile $P$ for $f=a\phi^2/2+b\phi^4/4$, $a<0<b$, $K>0$, $\nu=\lambda-\zeta/2$. Use [#7182, §1](https://github.com/sultan11th/physics-commons-research/blob/71ed66da9dae8ab41925646f0cef909b226b1a4b/pc-12570/proof.md) for its smoothness, exponential approach to its limits and positive $D_\pm=f''(P(\pm\infty))$. Let
$$
 U=P',\quad w=e^{-2\nu P/K},\quad l=wU,\quad
 J=\int U,\quad L=\int l,\quad C=\int lU,\quad H=\int U^2.
$$
All integrals are over the real line, and $\langle l,v\rangle=\int lv$. Take $q>0$ to be the magnitude of the Fourier vector along the interface.

## Statement and coefficients

Put $A=-K\partial_x^2+2\nu U\partial_x+f''(P)$, and set
$$
 r_0(x)=-\tfrac12\int |x-y|U'(y)U(y)\,dy,\qquad
 r_1(x)=\tfrac14\int (x-y)^2U'(y)U(y)\,dy .
$$
Define
$$
 s_0=\frac{2}{LJ}(2\zeta\langle l,r_0\rangle-KC).
$$
Let $h_0$ be the bounded solution orthogonal to $l$ of
$$
 Ah_0=-KU-s_0J/2+2\zeta r_0.
$$
This right side is orthogonal to $l$. Write $c_\pm=-(s_0J/2\pm\zeta H/2)/D_\pm$. Then the transverse operator has a real eigenvalue
$$
 \sigma(q)=q^3s_0+q^4s_1+o(q^4),
$$
where
$$
 s_1=-\frac{2}{LJ}\left[
 -\frac{s_0}{2}\int l(x)|x-y|U(y)\,dx\,dy
 -2\zeta\langle l,r_1\rangle
 +\frac{s_0L}{4}(c_++c_-)-\zeta L\int U'h_0
 \right].
$$
For each fixed $M>|s_0|$, this is the only eigenvalue in $|\sigma|\le Mq^3$ for all sufficiently small $q$. Positive first nonzero coefficient gives growth for arbitrarily small transverse wavenumbers, which is compatible with stability at exactly zero transverse momentum.

## Reduction

With $R_q=(q^2-\partial_x^2)^{-1}$ of kernel $e^{-q|x|}/(2q)$, the ansatz of normal shape $u$ and growth $q^3s$ gives
$$
 Au+q^2Ku+s q^3R_qu-2\zeta q^2R_q(U'u)=0. \tag{1}
$$
Indeed in the un-inverted linearization the residual activity is
$\zeta[(\partial_x^2-q^2)(Uu')-\partial_x(U(u''-q^2u)+U'u')+q^2U'u]=2\zeta q^2U'u$.

Let $Qv=v-U\langle l,v\rangle/C$ and $A^\#v$ denote the bounded solution of $Ah=Qv$, $\langle l,h\rangle=0$. This inverse is bounded on bounded continuous inputs in sup norm. To see it, $AU=0$ and $A=-K w^{-1}\partial_x w\partial_x+f''(P)$. Write $h=Uy$, then
$$
 y'(x)=-\frac{\int_{-\infty}^x l(z)Qv(z)\,dz}{K w(x)U(x)^2}.
$$
Use the opposite tail in the numerator at positive infinity. The scalar profile equation at each hyperbolic end gives $U$ asymptotic to a positive constant times $e^{-\sqrt{D_\pm/K}|x|}$, by the first-order expansion of the monotone orbit there. Thus $|y'|\le{\rm const}\,\|v\|_\infty/U$ and integration from zero proves boundedness after adjusting the additive constant. A nonzero integration constant in the numerator would produce an unbounded solution. On $L^2$ the inverse is also bounded into $H^2$. Indeed conjugation by $\sqrt w$ gives a Schrödinger operator with limiting potentials $D_\pm>0$ and simple eigenfunction $\sqrt w U$ at zero. The positive limiting constants separate zero from the essential spectrum by the compactness of a decaying potential relative to the piecewise constant operator. The two inverses agree on the intersection by uniqueness.

Write $u=U+q^2h$, $\langle l,h\rangle=0$. The projected equation becomes
$$
 h=-A^\#[ KU+s qR_qU-2\zeta R_q(U'U)+
   (q^2K+s q^3 R_q-2\zeta q^2R_q U') h].
$$
Here $R_qU'$ in the operator acting on $h$ means multiplication by $U'$ followed by $R_q$. The first three terms are uniformly bounded for bounded complex $s$, since $\int U'U=0$ and integration by parts moves the derivative of $U^2/2$ to the kernel. The operator multiplying $h$ has sup norm $O(q)$ using $\|U'\|_1$ and the kernel bound. In $L^2$ its norm is $O(\sqrt q)$ by the $L^2$ kernel norm $O(q^{-3/2})$ and $\|U'h\|_1\le\|U'\|_2\|h\|_2$. The forcing belongs to $L^2$ for every $q>0$. Neumann iteration yields the same $h$ in both spaces, uniformly sup bounded and holomorphic in $s$ on any fixed disk for sufficiently small $q$. A nonzero eigenfunction cannot have zero projection on $l$ by the homogeneous contraction. The reconstructed solution is in $H^4$ by (1) and elliptic regularity.

The remaining scalar equation, obtained by pairing (1) with $l$ and dividing by $q^2$, is
$$
 0=KC+s\langle l,qR_qU\rangle-2\zeta\langle l,R_q(U'U)\rangle
 +s q^3\langle l,R_qh\rangle-2\zeta q^2\langle l,R_q(U'h)\rangle . \tag{2}
$$
Its right side tends uniformly to $(LJ/2)(s-s_0)$ with $O(q)$ error. For the first three terms use exponential moments and Taylor expansion in the pairing. For the rest use the uniform bound on $h$. Rouché's theorem and conjugation symmetry give a unique real root $s=s_0+O(q)$ in the stated disk.

## Matching the long spatial scale

At that root the bounded solutions $h$ converge locally uniformly to $h_0$. The forcing in their elliptic equation converges locally and is uniformly bounded, so local compactness, orthogonality by dominated convergence and uniqueness give the assertion. At fixed $Y\ne0$, translate by $Y/q$. Now $qR_qU\to (J/2)e^{-|Y|}$ and
$$
 R_q(U'U)\to-\tfrac14\operatorname{sgn}(Y)H e^{-|Y|}.
$$
This follows from the differentiated kernel. Convergence holds locally in the translated coordinates. The projected-out multiple of $U$ vanishes there, and the remaining terms multiplying $h$ tend to zero by the sup-norm estimate. Each limiting translated solution therefore solves the constant-coefficient equation with constant right side on the line. The only bounded solution is constant, giving $h(Y/q)\to c_{\operatorname{sgn}Y}e^{-|Y|}$. In particular
$$
 q^2\langle l,R_q h\rangle\to L(c_++c_-)/4,\qquad
 q\langle l,R_q(U'h)\rangle\to (L/2)\int U'h_0.
$$
The first limit uses $Y=qy$ in the convolution and the second uses locality. Uniform boundedness and the exponential kernels give domination. Taylor expanding the remaining paired kernels in (2) gives $s_1$ as claimed.

## Check at passive coexistence

For $a=-1$, $K=b=1$ and $\lambda=\zeta=0$, $P=\tanh(x/\sqrt2)$. Here $J=L=2$, $C=2\sqrt2/3$ and $\int l(x)|x-y|U(y)\,dx\,dy=4\sqrt2$ by integrating the cumulative distribution. Thus $s_0=-\sqrt2/3$ and $s_1=-11/18$. Omitting the long spatial scale would instead give $-2/3$.

The NumPy diagnostic computes the passive branch independently in large periodic boxes. It iterates the largest eigenmode of $\sqrt{3(1-P^2)}\,(-\partial_x^2+q^2+2+\sigma R_q)^{-1}\sqrt{3(1-P^2)}$ and locates eigenvalue one by bisection. This finite-box comparison is not used as a proof.

## Reproduction and disclosure

Run `python -B check.py` in this directory. See [diagnostics](check_output.txt) and [research record](log.md). Developed with OpenAI Codex assistance in research, derivation, tests and writing. The earlier contributions' ratings do not apply to this note.
