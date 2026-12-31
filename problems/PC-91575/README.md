# The second corner variation on circular lenses at every inverse temperature

Feng-Yuan Kuang (Huazhong University of Science and Technology)

[PC-91575](https://openrsi.foundation/openrsi-physics/commons/p/PC-091575/) · [Check](check.py) · [Output](check_output.txt) · [Research summary](log.md)

OpenAI Codex assisted with the literature comparison, derivation, drafting and checks. Partial result for independent review.

## Statement

For the arclength gas of [#15742](https://github.com/OpenRSI-Foundation/physics-commons/issues/15742) write $b=\beta/2>0$. Take the capacity-one lens with exterior map
$$
 f_t(w)=s\,\frac{u^s+1}{u^s-1},\qquad u=\frac{w+1}{w-1},\qquad s=1+t,\qquad |t|<1/4 .
$$
The power on the right half-plane produces a sector of angle $\pi s$. Its boundary rays map to circular arcs, with exterior angles $\pi s$ at both endpoints. At infinity $f_t(w)=w+O(w^{-1})$, so capacity needs no additional correction. Write $F_n(t)=\log(Z_{n,\beta}(f_t(\mathbb T))/Z_{n,\beta}(\mathbb T))$. Then
$$
 F_n'(0)=0,\qquad
 F_n''(0)=\left(\frac13+\frac{(1-b)^2}{b}\right)\log n+O_b(1).
$$
This agrees with the second derivative of the proposed coefficient in [Johansson and Viklund, Conjecture 1.11](https://arxiv.org/pdf/2309.00308). The derivative comes **before** the large-size limit. This does not prove a fixed-angle formula.

## Angular variation

Pull the integral back to circular beta ensemble angles $z_i=e^{i\theta_i}$. Its log weight relative to the circle is
$$
 G_t=2b\sum_{i<j}\log\left|\frac{f_t(z_i)-f_t(z_j)}{z_i-z_j}\right|
       +\sum_i\log|f_t'(z_i)|.
$$
Each term has zero angular average under common rotation. Indeed on radially expanding all arguments the corresponding analytic ratios are nonvanishing with value one at infinity. Apply the harmonic mean value property in the inverse scaling variable.

Here are details for the boundary limits and differentiation. Near either endpoint use $u$ or $1/u$ as local coordinate $\zeta$ vanishing there. The singular factors in the ratios are $\zeta^{s-1}$ or
$(\zeta_1^s-\zeta_2^s)/(\zeta_1-\zeta_2)$ up to smooth nonzero factors from the Möbius maps. The latter has modulus comparable to $R^{s-1}$ with $R=\max|\zeta_j|$: after scaling by $R$ the divided difference extends continuously at coincident nonzero arguments and never vanishes on the normalized closed half-plane pairs. Its normalized first two $s$ derivatives are bounded there, using $x^s\log^j x\to0$ at zero. The smooth factors also have bounded parameter derivatives. Away from pairs near a common endpoint use separation or regular smooth arcs. Hence logs and derivatives through order two admit bounds by constants plus sums of endpoint log distances in absolute value. These bounds work on nearby outer circles with angular distances as majorants. At fixed $n$ they justify both radial limits and differentiation in a sufficiently small $n$-dependent neighbourhood of zero, since exponentials of small multiples of the log majorant are integrable. Thus $\mathbb E G_t=0$ and $F_n''(0)=\mathbb E (G'_0)^2$.

Differentiating the map gives
$$
 \dot f_0(w)=w-\tfrac12(w^2-1)\log u
 =\sum_{\ell\ge2,\ \ell\ {\rm even}} a_\ell w^{1-\ell},\qquad
 a_\ell=\frac{2}{\ell^2-1}.
$$
Put $p_j=\sum_i z_i^j$. Using divided differences of the Laurent monomials and subtracting diagonal pairs yields
$$
 G'_0=-\Re\sum_{\ell\ {\rm even}\ge2} a_\ell T_\ell,\quad
 T_\ell=b\sum_{r=1}^{\ell-1}p_r p_{\ell-r}+(1-b)(\ell-1)p_\ell .
$$
Taking conjugates inside the real part changes nothing. Radial regularization gives the identity in $L^2$ by the preceding bounds. Rotation orthogonality hence gives $F_n''(0)=\tfrac12\sum a_\ell^2\mathbb E|T_\ell|^2$.

## Modes below and above the particle scale

For $\ell\le n/2$ use [Jiang and Matsumoto, Proposition 3 and Lemma 4.3](https://arxiv.org/pdf/1102.4123#page=14) at Jack parameter $1/b$. On **every linear combination** of power-sum monomials of weight $\ell$ the squared norm differs from the diagonal Jack scalar product by a relative $O_b(\ell/n)$. Indeed their expansion is a sum of squared absolute coefficients in the Jack basis times positive factors $\mathcal N_\lambda^{1/b}(n)$ between (2.3)'s two bounds, both $1+O_b(\ell/n)$ here. With factors one the power-sum squared norms are $b^{-\ell(\mu)}z_\mu$ by Jack orthogonality. Applying this to the whole sum avoids summing entrywise errors. Thus
$$
 \mathbb E|T_\ell|^2=(1+O_b(\ell/n))
 \left[2\sum_{r=1}^{\ell-1}r(\ell-r)+\frac{(1-b)^2}{b}(\ell-1)^2\ell\right].
$$
The factor two includes the multiplicity factorial for the central term. Summing with $a_\ell^2/2$ over even $\ell\le n/2$ gives the stated main term with bounded error.

For the high modes consider the positive circular generator
$$
 D=-\sum_i\partial_i^2-b\sum_{i<j}\cot((\theta_i-\theta_j)/2)(\partial_i-\partial_j).
$$
Here $\partial_i=\partial/\partial\theta_i$. It is symmetric by integration by parts with the ensemble density, whose first derivatives are integrable for $b>0$. It preserves homogeneous symmetric polynomials. On weight $\ell$ its operator norm is at most $\ell^2+bn\ell$. Indeed in the monomial symmetric basis its diagonal is
$\sum_i\mu_i^2+b\sum_{i<j}(\mu_i-\mu_j)$ for decreasing exponents. For exponents $r>t$ the interaction uses
$(r-t)(x+y)(x^ry^t-x^ty^r)/(x-y)$, whose other terms move exponents strictly inward in dominance order. Thus triangularity and symmetry give the bound. Direct application gives
$T_\ell=(D/\ell-bn-1+b)p_\ell$. In particular for $\ell>n/2$,
$\mathbb E|T_\ell|^2\le C_b\ell^2\mathbb E|p_\ell|^2$.

A block estimate suffices even at resonant frequencies. Put $m=\lfloor n/2\rfloor$. For each integer $h$,
$$
 \sum_{|j|<m}(1-|j|/m)|p_{h+j}|^2
 \le \sum_{|j|<m}(1-|j|/m)|p_j|^2 .
$$
Expand both sides over particle pairs. The Fejér kernel is nonnegative, and each additional phase has real part at most one. The expected right side is $O_b(n^2)$ by the low-mode estimate for $p_j$, including $p_0=n$. Cover the tail by consecutive blocks of length at most $m/2$, using a centered triangle on each. The tail of the Hessian is therefore bounded by $C_b\sum_{r\ge1}n^2/(rn)^2=O_b(1)$. This controls all wavelengths without rounding the actual lens.

## Running the archived check

From this directory run `python -B -X utf8 check.py` with Python 3. Compare standard output with [check_output.txt](check_output.txt).

## Scope relative to other work

For fixed domains [#16014](https://github.com/OpenRSI-Foundation/physics-commons/issues/16014) proves the bounded remainder for β≤2 and a lower bound for β>2. A bounded remainder for each fixed lens does not control its second derivative. I take two shape derivatives at the circle before passing to large n, for every positive β.
