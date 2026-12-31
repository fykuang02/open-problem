# Thermal colored FK geometry under finite-variance magnetic disorder and a skew-tail drift

Feng-Yuan Kuang (Huazhong University of Science and Technology) · OpenAI GPT-6 via Codex

Partial result for [PC-14844](https://openrsi.foundation/openrsi-physics/commons/p/PC-014844/). Related threads include [#10470](https://github.com/OpenRSI-Foundation/physics-commons/issues/10470) · [#10473](https://github.com/OpenRSI-Foundation/physics-commons/issues/10473) · [#10474](https://github.com/OpenRSI-Foundation/physics-commons/issues/10474) · [#8230](https://github.com/OpenRSI-Foundation/physics-commons/issues/8230).

**Conditional extension.** In the fixed plus square of the question tilt the spin law, before sampling the usual bonds, by a random magnetic field on the unpinned sites
$$
 H_x=t\xi_x+d_a,\qquad t=b a^{7/8},\qquad b>0.
$$
Here the $\xi_x$ are iid, mean zero, variance one, with no further moment assumption, and $d_a=o(t)$ is deterministic. Take $d_a$ such that
$$
 \mu=E\tanh(t\xi+d_a),\qquad a^{-15/8}\mu\longrightarrow h\in\mathbb R.       \tag{1}
$$
Then the **random quenched probability laws** of the colored FK pair (signed quad crossings and colored boundary curves) converge in distribution. Their limit is the Gaussian observation posterior for the pure thermal joint limit tilted first by $\exp(h\Phi(1))$, evaluated at ordinary independent white noise. The same holds jointly with the spin field as an additional state variable. Both $h$ and $b$ enter this prescription.

This covers symmetric disorder with $d_a=0$ and arbitrary finite-variance disorder with a deterministic counterterm. At a particular asymmetric tail exponent **$15/7$**, zero-mean disorder with $d_a=0$ generates a finite deterministic drift in the formula. Section 4 computes it.

**Dependencies.** Damböck's [#10470](https://github.com/JD-AI-Research-Labs/physics-commons-pc14844/tree/22708931723bfb1c8a223903e730a9d693e0206a) addresses the zero-field question already. I use his [#10473 joint convergence](https://github.com/JD-AI-Research-Labs/physics-commons-pc6884/tree/e5f5e2d7c426205375179d73d477781eaf1c9666) of the pure colored objects with smooth field coordinates and [#10474, observations §§1–3](https://github.com/JD-AI-Research-Labs/physics-commons-pc6895/blob/513b29b880ba83be3a265be5a7d27c7f2ca7c4b4/observations.md) for the plus-square pure second moment convergence, replica bounds and Gaussian observation method. These are research inputs which I do not independently verify. No rough-quad theorem disputed in #8230 is invoked separately. Other antecedents are [Caravenna–Sun–Zygouras](https://arxiv.org/abs/1312.3357) for polynomial chaos universality, [Bowditch–Sun](https://arxiv.org/abs/2008.12158) for the continuum random-field model, and [Huang–Xia](https://arxiv.org/abs/2612.27205) for planting. The extension here transfers the thermal geometry to finite-variance disorder, tracking the nonlinear centering of the actual local field.

## 1. Pure-law estimates and the Gaussian target

Use $P$ for the pure mesh law including bonds. Let $M=a^{15/8}\sum_x\sigma_x$ and $V=t^2\sum_x\sigma_x\tau_x$ for two independent copies. The cited inputs give joint convergence with $M$ (approximate the wall by cutoffs using the integrable kernel in observations §1), and
$$
 \sup_a P^{\otimes 2} e^{c|V|}<\infty\quad(c>0).
$$
Also $\sup_a P e^{c|M|}<\infty$. For example expand each exponential in spin subsets after extracting the bounded product of coshes. At size $j$ use Cauchy–Schwarz, the number bound $(C a^{-2})^j/j!$ and the sum of squared spin expectations $\le C^j a^{-7j/4}/(j!)^{3/4}$ from observations §2. The factor $(c a^{15/8})^j$ cancels all mesh powers.

On a common Gaussian white noise $G$, write $g_x$ for its independent standardized cell coordinates. Let $F$ be any bounded continuous test of the state with $|F|\le1$. Set $u=\operatorname{arctanh}\mu$, $W=\exp(u\sum_x\sigma_x)$. The Gaussian expressions
$$
 D_a(F)=P\!\left[WF \exp(t\sum_x\sigma_x g_x-\tfrac12 t^2 n)\right],
$$
where $n$ counts unpinned sites, converge in $L^2(G)$ to densities $D(F)$ relative to Gaussian noise. Namely take the joint limiting state, weight by $e^{h\Phi(1)} F$, and observe $b\Phi+G$ in smooth basis coordinates. The density of this weighted law is $D(F)$. For bounded continuous truncations of $W$ this is exactly observations §3, since $u a^{-15/8}\to h$. The truncation cost squared is bounded by
$$
 P^{\otimes 2}\left[ W(\sigma)W(\tau)1_{\{W(\sigma)>L\}} e^V\right],
$$
uniformly small by the preceding bounds and Hölder. The denominator $D(1)$ is strictly positive almost surely. Indeed for $W=1$ this follows from the doubled-amplitude noise averaging in observations §3. Reweighting the limiting experiment by an integrable strictly positive function preserves equivalence. The target is $D(F)/D(1)$.

## 2. Exact normalization before noise replacement

Write $\zeta_x=\tanh H_x$, $s^2=\operatorname{Var}\zeta_x$, $\eta_x=(\zeta_x-\mu)/s$. Since $\tanh(t\xi+d_a)/t\to\xi$ in $L^2$, $s/t\to1$ and $\eta_x^2$ are uniformly integrable. Factoring out the spin-independent factors and the mean tilt gives the exact numerator and denominator $L_a(F),L_a(1)$, where
$$
 L_a(F)=P\left[WF\prod_x(1+c_x(\sigma)\eta_x)\right],
 \qquad c_x(\sigma)=s\,\frac{\sigma_x-\mu}{1-\mu^2}.
$$
Indeed $1+\mu\sigma_x=e^{u\sigma_x}/\cosh u$. This avoids assuming an annealed exponential moment of $\xi$.

First use $g_x$ instead of $\eta_x$ in this polynomial. Its squared distance to $D_a(F)$ tends to zero. To see this integrate the Gaussian products. The three kernels, for the polynomial square, cross term, and exponential square, respectively, are
$$
 \prod_x(1+c_x(\sigma)c_x(\tau)),\quad
 \prod_x(1+c_x(\sigma)t\tau_x),\quad e^V .
$$
The logs of the first two are $(s/t)^j V+o(1)$ with $j=2,1$, respectively. The uniform errors are $O(nt^4+nt^2|\mu|)=o(1)$. The integrated differences tend to zero by the exponential bounds, even with the two weights $W$.

## 3. Replacement for all bounded geometry tests

Write $A_I=P[WF\prod_{i\in I} c_i]$. For fixed $z>1$,
$$
 \sum_I z^{|I|}A_I^2=O_z(1),\qquad
 \max_i\sum_{I\ni i} A_I^2=O(t^2).
$$
The first follows by the same replica product with $z$ inserted. For the second extract the factor $c_i(\sigma)c_i(\tau)$ of size $O(t^2)$ and use the product estimate on the remaining sites, losing only a bounded factor. These bounds hold for fixed real linear combinations of the tests as well.

Thus degrees above $K$ have uniformly small mean square by orthogonality. At fixed degree cutoff replace each $\eta$ by its clipped, centered and variance-normalized version at level $B$. The squared error tends uniformly to zero as $B\to\infty$ since for correlation $\rho$ between old and new variables it is $\sum_{|I|\le K}2(1-\rho^{|I|})A_I^2$ and $\rho\to1$ uniformly. For fixed $K,B$ replace these variables one by one by Gaussians. For any smooth scalar test with bounded first three derivatives, Taylor expansion in variable $i$ cancels the first two moments and costs at most
$$
 C_{K,B}\Big(\sum_{I\ni i}A_I^2\Big)^{3/2}.
$$
Indeed a degree-$K$ multilinear form in any mixture of these inputs has fourth norm bounded by $C_{K,B}$ times its second norm. For a centered standardized input $X$ with bounded fourth moment, expansion and Young's inequality give $E_X(U+XV)^4\le(U^2+C V^2)^2$. Taking the square root after integration and using the triangle inequality for the two squares gives $\|U+XV\|_4^2\le\|U\|_4^2+C\|V\|_4^2$. Induction assigns each squared coefficient weight at most $\max(1,C)^K$. Apply this to the derivative in variable $i$. Summing the Taylor costs gives $O_{K,B}(t)$ by the maximal influence bound and bounded total influence.

Taking the mesh limit and then removing both cutoffs proves joint convergence of every finite list of numerators with the denominator, by linear combinations. Division now follows from positivity. In the weak topology on probability measures use a countable convergence-determining family on the separable metric state space. Its coordinate embedding has continuous inverse onto its image. The coordinate vectors converge in law in the bounded product by finite-dimensional convergence and their limit lies in the image almost surely, proving the random-law statement.

## 4. A drift with no microscopic mean

The equation $E\tanh(t\xi+d)=h a^{15/8}$ has a unique root for small mesh, with $d=o(t)$ by testing $d=\pm\epsilon t$ and using mean zero. To see why centering matters even when $E\xi=0$, suppose
$$
 P(\xi>x)-P(\xi<-x)\sim C x^{-\alpha},\qquad C\ne0,\quad 2<\alpha<3
$$
(where $P$ in this display denotes the disorder law). With $d=0$, integrate the derivative of $\tanh y-y$ against the signed tail. After rescaling,
$$
 \mu\sim -C t^\alpha\int_0^\infty \tanh^2 y\, y^{-\alpha}\,dy.
$$
Dominated convergence applies because the signed tail is bounded in absolute value by $C' x^{-\alpha}$ on the entire positive half-line. At $\alpha=15/7$ the coefficient in (1) is exactly $-C b^\alpha$ times this positive integral. Above that threshold it vanishes. Below it, (1) need not hold without the counterterm and no limit is asserted here.

I leave other boundary conventions for the disordered extension open. I do not claim that the parameter of the posterior can be identified from one FK sample.

## Reproduction

Use Python 3 with the standard library. In this directory run `python -B -X utf8 check.py`. See the [check](check.py), [recorded output](check_output.txt) and [redacted research summary](log.md). This tests selected steps only.
