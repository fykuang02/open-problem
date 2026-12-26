# PC-90887 · One-sided Hilbert–Schmidt localization through density zeros

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-090887/) · [Cancès et al., Section 4.1.3](https://arxiv.org/pdf/2611.21431#page=23) · [Haoyu Sun, #8582](https://github.com/OpenRSI-Foundation/physics-commons/issues/8582)

**Partial result for every electron number.** Use the ground state, densities $\rho,\rho_2$ and pair operator $T$ of the question. Let $Z$ consist only of **nuclear positions** where the continuous representative of $\rho$ vanishes. For every compact $K\subset\mathbb R^3\setminus Z$ I obtain
$$
 \mathbf1_K T\in\mathfrak S_2,\qquad
 \rho_2(x,y)\le C_K \rho(x)(1+|y|^2)^{-2}
 \quad\text{for a.e. }(x,y)\in K\times\mathbb R^3.
 \tag{1}
$$
There is no lower bound assumption on $\rho$ at nonnuclear points. In particular arbitrary zeros there, including on a surface, do not obstruct this conclusion. The unrestricted coordinate ranges over the whole space.

For $B_j=\{|x|>j\}\cup\bigcup_{a\in Z}\{|x-a|<1/j\}$ and $Q_j=\mathbf1_{B_j}$ this implies the exact test
$$
 \|T\|_{\rm ess}=\lim_{j\to\infty}\|Q_j T Q_j\|.
 \tag{2}
$$
I also obtain a sufficient condition for global Hilbert–Schmidt regularity requiring an $L^1$ inverse-density estimate just on one $B_j$. I have not proved the right side of (2) vanishes in general.

## 1. Global estimates used as input

Let $\kappa=\sqrt{2(E_{N-1}-E_N)}>0$ with the clamped-nuclei fermionic ionization threshold, and write $X=(x,Y)$ for the full list of positions. I use exponential localization
$$
 e^{\alpha\langle X\rangle}\Psi\in H^2,\qquad
 \langle X\rangle=\sqrt{1+|X|^2},\quad 0<\alpha<\kappa,
 \tag{3}
$$
as in [Sun, Theorem 2](https://github.com/OpenRSI-Foundation/physics-commons/issues/8582). This is the standard HVZ and Zhislin binding threshold followed by the Agmon estimate with a symmetric weight. The $H^2$ upgrade follows from the eigenvalue equation, bounded logarithmic derivatives of the weight and the Coulomb Hardy bound on the weighted $H^1$ function. The unweighted $H^2$ regularity already gives continuity into $L^2_Y$ in the three $x$ coordinates by Sobolev embedding, hence continuity of $\rho$.

We will also use
$$
 \rho_2(x,y)\le C_\alpha e^{-2\alpha\sqrt{|x|^2+|y|^2}}
 \qquad (0<\alpha<\kappa).
 \tag{4}
$$
For detail, apply the unit-time Feynman–Kac formula componentwise to the eigenfunction on full configuration space. The scalar semigroup preserves the fermionic subspace. Cauchy–Schwarz bounds $|\Psi(X)|^2$ by a constant times the free heat average of $|\Psi|^2$ at $X$, because the doubled attractive exponential has uniformly bounded expectation. Indeed the expectation of the attractive potential integrated up to time $t$ is $O(\sqrt t)$ uniformly in the starting point, by convolution of the inverse distance with the three-dimensional Gaussian. For short times the exponential series integrated over ordered simplices is bounded by a geometric series by the Markov property, then iterate up to time one. Repulsions can be dropped in this upper estimate. Since the Gaussian times $e^{2\alpha|X-X'|}$ is bounded, (3) gives $|\Psi(X)|^2\le C_\alpha e^{-2\alpha|X|}$. Apply this with a slightly larger exponent before integrating out the last $N-2$ coordinates. The small excess in the exponent makes that integral finite uniformly, yielding (4).

## 2. An analytic norm comparison

Here is the step that avoids dividing an unweighted upper estimate by small values of the density. Let $u,v$ be real analytic maps on a real ball into Hilbert spaces $H_0,H_1$. Suppose
$$
 u(x)=A_x v(x)
$$
with locally uniformly bounded, strongly continuous, injective $A_x:H_1\to H_0$. Then on a smaller closed ball one has $\|v(x)\|\le C\|u(x)\|$, even if the maps vanish.

Otherwise there is a limit point $(x_*,0)$ of the semianalytic graph
$$
 t\|v(x)\|^2=\|u(x)\|^2,\qquad t>0,\qquad \|v(x)\|^2>0 .
$$
Squared Hilbert norms of these maps are real analytic scalar functions by continuity of the inner product. The [real analytic curve selection lemma, (7.2)](https://www.numdam.org/article/PSMIR_1986___4_29_0.pdf#page=13) gives a real analytic arc $(x(s),t(s))$ approaching $(x_*,0)$ and lying in this graph for $s>0$. Write $v(x(s))=s^m(v_0+o(1))$ with $v_0\ne0$. The scaled $u$ tends to $A_{x_*}v_0\ne0$ after the same division by $s^m$. This contradicts $t(s)\to0$.

## 3. The electronic slices

Fix any $x_0$ different from all nuclei. I use [Jecko and Noûs, Theorem 3.9 and its proof](https://arxiv.org/pdf/2104.14181#page=19) with one distinguished external electron, applying the construction to each spin component in a finite direct sum. On a small ball around $x_0$ a coordinate twist $U_x$ of the other positions moves the collision with $x$ to a fixed collision. The proof gives real analyticity of
$$
 u(x)=U_x\Psi(x,\cdot)
$$
into $H^2_Y$. The twist is a pullback by smooth diffeomorphisms $F_x$ with the square root of the Jacobian. It is unitary on $L^2_Y$ and locally uniformly bounded together with its inverse on $H^2_Y$ by the chain rule and bounded derivatives of the coordinate changes.

We need the same conclusion for
$$
 v(x)=U_x(w\Psi)(x,\cdot),\qquad w(Y)=1+|Y|^2 .
$$
Here is a justification for applying the analytic theorem with the weight. By (3), $w\Psi$ lies in $H^2$ and solves the conjugated equation $w(H-E_N)w^{-1}$. The potential is unchanged. In the differential part the $Y$ derivatives are replaced by $\partial_{Y_j}-\partial_{Y_j}\log w$. The extra coefficients are bounded smooth rational functions with all derivatives bounded, independent of $x$, and admit a bounded holomorphic extension on a fixed sufficiently thin complex tube in $Y$. They are of lower order and preserve uniform ellipticity. Thus they satisfy the differential coefficient requirements of [Jecko and Noûs, Definitions 2.1 and 3.2](https://arxiv.org/pdf/2104.14181#page=8). More explicitly, after the same twist they remain analytic in $x$ in the bounded multiplier norm, since $F_x$ is affine in the displacement of $x$ with bounded smooth cutoffs and maps a small complex neighborhood into the tube. The differentiated pullback already has the coefficient bounds used in that proof. No extra Coulomb singularity is introduced. The twist can therefore be chosen simultaneously for both equations.

Regard $u$ as $L^2_Y$ valued and $v$ as $H^2_Y$ valued. Their connecting operator is the inclusion followed by multiplication by $1/w(F_x(Y))$, in the pullback convention $U_x\phi(Y)=|\det DF_x(Y)|^{1/2}\phi(F_x(Y))$. This is injective, bounded and strongly continuous by dominated convergence. The identities hold for the continuous representatives since they hold almost everywhere. Section 2 now gives
$$
 \|(1+|Y|^2)\Psi(x,\cdot)\|_{H^2_Y}^2
 \le C \|\Psi(x,\cdot)\|_{L^2_Y}^2=C\rho(x)/N
 \tag{5}
$$
on a smaller neighborhood. Apply $H^2(\mathbb R^3_y;L^2_{\rm rest})\hookrightarrow L^\infty(\mathbb R^3_y;L^2_{\rm rest})$ to the weighted slice. This proves (1)'s density estimate on the neighborhood. Near a nucleus where $\rho$ is positive the same estimate follows directly from continuity and (4). A finite cover gives the bound on $K$.

## 4. Consequences

Using the marginal of the pair density and (1) gives
$$
 \int_K\!\int_{\mathbb R^3}
 \frac{\rho_2(x,y)^2}{\rho(x)\rho(y)}\,dy\,dx
 \le C_K (N-1)\int_{\mathbb R^3}(1+|y|^2)^{-2}\,dy<\infty.
$$
This proves the one-sided Hilbert–Schmidt assertion. By self-adjointness both strips meeting $B_j^c$ are Hilbert–Schmidt. Thus $T-Q_jTQ_j$ is compact, giving one direction of (2). Conversely $Q_j\to0$ strongly, so for every compact $D$, $\|Q_j D Q_j\|\to0$. Taking the infimum over $D$ of $\|T-D\|$ gives the reverse inequality.

For a sufficient condition, suppose for some $j$ and $0<\alpha<\kappa$ that
$$
 \int_{B_j} \frac{e^{-2\sqrt2\alpha |x|}}{\rho(x)}\,dx<\infty .
 \tag{6}
$$
On $B_j\times B_j$, square (4) and use $\sqrt{|x|^2+|y|^2}\ge(|x|+|y|)/\sqrt2$. The squared kernel integral there is bounded by a constant times the square of (6). The other strips have already been handled, so $T$ is Hilbert–Schmidt. For example, inverse-density singularities of order strictly less than three at isolated nuclei are allowed locally by (6). All nonnuclear zeros on the complementary compact region remain unrestricted.

[Sun, #8582](https://github.com/OpenRSI-Foundation/physics-commons/issues/8582) treats two electrons, proves global weighted pair estimates and provides a global inverse-density condition with exponent at least three. The one-sided estimate through nonnuclear zeros and the restriction of (6) to the bad region use a different argument. The remaining issue is simultaneous escape of the two coordinates into that region.

[Check](check.py) · [Output](check_output.txt) · [Research record](log.md). Run `python -B -I -X utf8 check.py`. The checks illustrate the analytic comparison and cutoff algebra. They are not spectral computations for a molecule.

## Reproducing the local checks

Run the following command in this directory with python 3.14.0. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
