# Lower bounds for fixed-cut corridor fluctuations from independent plane double dimers

Feng-Yuan Kuang (Huazhong University of Science and Technology) · OpenAI GPT-6 via Codex

Partial result for [PC-12298](https://openrsi.foundation/openrsi-physics/commons/p/PC-012298/). Related threads include [#16003](https://github.com/OpenRSI-Foundation/physics-commons/issues/16003).

**Partial result.** I give an increasing hierarchy of lower bounds on the mean fixed-cut variance. The first is half the expected sum of squared signed area pairings over **internal** alternating cycles in two independent plane samples. Three independent samples give a potentially strictly stronger ratio. Higher tests recover the entire conditional variance, with a deterministic truncation error. No planar embedding of a cycle and no sampling conditional on a prescribed cut are required.

For the weak nonplanar model, saturation of these plane lower bounds at a single compactly supported divergence source on **dyadic squares only** is sufficient and necessary for the conditional Dirichlet conclusion of 曹皓玮 in [#16003, Theorem 2](https://github.com/gitchw/physics-commons-contributions/blob/33f13036bd29a793548335e207b196e6eb99e198/pc12298/proof.md). I use the plane convergence and upper bound in that manuscript as inputs, including its method of removing diagonals. Its single-test condition uses the unknown fixed-cut variance of the constant source at all side lengths. The lower bounds below are proved directly. I do **not** prove asymptotic saturation.

## 1. Internal cycle erasure

Take the plane law of [Giuliani–Renzi–Toninelli](https://arxiv.org/abs/2207.10428) in the regime of #16003, a simply connected finite assembly of complete cells, and the marginal $P$ of interior and cut edges. Denote the cut pattern by $b$, its probability by $\pi_b$ and conditional expectation given the cut by $B$. At fixed cut the measure inside is proportional to the product of interior weights by the matching Gibbs specification. In fact the finite argument only needs this property, with any law of the cut. For a real observable $H$ write
$$
 C(H)=\sum_b \pi_b\operatorname{Var}_b H=\|(I-B)H\|^2_{L^2(P)} .
$$
For height pairings choose the anchor on the boundary, use the white-on-right rule in the question and area weights, and leave the random mean unsubtracted.

Draw independent copies $X,Y$ with their own cuts. In their symmetric difference restricted to internal edges the components are alternating paths and even cycles. Retain both labeled cuts, all doubled edges and all path colors (which sample owns which edges). For internal alternating cycles retain the unoriented edge sets and erase their sample labels. Write $T$ for expectation given this information. Each erased cycle has two equiprobable colorings, independently. Indeed the flips preserve both cuts and the product weight of the pair, and these choices exhaust the possibilities. This familiar double-dimer observation (compare [Kenyon](https://arxiv.org/abs/1105.4158) for the planar model) uses cycles on the abstract graph. Geometric crossings do not connect them.

Set
$$
 JH=\frac{H(X)-H(Y)}{\sqrt 2},\qquad M=J^*(I-T)J .
$$
This defines a self-adjoint positive operator on the finite marginal space. It kills all cut functions. Since $\|JH\|^2=\operatorname{Var}_P H$, we have
$$
 \pi_b(I-B)\ \preceq\ M\ \preceq\ I-B,                   \tag{1}
$$
where the first expression means multiplication by the probability of the **realized** cut after centering in that cut. To prove the lower bound keep only the event of equal cuts when evaluating $\|(I-T)JH\|^2$. Then all nontrivial differences are cycles and exchange of the two samples gives $TJH=0$. This part contributes $\sum_b\pi_b^2\operatorname{Var}_b H$. In particular $\ker M$ consists exactly of cut functions on the support.

For an affine combination of occupations, in particular a corridor height pairing, put $a_C$ equal to the difference in $H$ caused by changing the coloring of an internal cycle $C$ in the first matching. Its sign convention below is original minus flipped. The constant and common terms cancel. Then
$$
 U_H(X,Y)=\sum_C a_C,\qquad
 m_1:=\langle H,MH\rangle=\tfrac12 E\sum_C a_C^2\le C(H).       \tag{2}
$$
Indeed $(I-T)JH=U_H/\sqrt2$ and distinct cycle signs have zero cross expectation. For the constant source $a_C$ is the signed area with multiplicity, computed by summing the integer change of height over all pixels with their area weights. This definition still works for a geometrically self-intersecting cycle, without filling any arbitrarily selected Jordan interior.

By antisymmetry $MH(X)=E[U_H(X,Y)\mid X]$. Thus for a third independent sample $Z$,
$$
 m_2:=\langle H,M^2H\rangle=E[U_H(X,Y)U_H(X,Z)],\qquad
 C(H)\ge m_1^2/m_2\ge m_1 .                              \tag{3}
$$
Use Cauchy–Schwarz against $(I-B)H$ and $M^2\preceq M$, with zero score if $m_2=0$. In particular knowledge of cycle geometry and its single-copy projection can improve a direct area lower bound.

## 2. Exact hierarchy and a uniform error estimate

Define $m_j=\langle H,M^jH\rangle$. Every fixed $j$ uses at most $j+1$ independent plane configurations per expectation. For a general observable $F$, $MF(X)$ is the average over a fresh $Y$ of $(I-T)(F(X)-F(Y))$. Compute $T$ by uniform flips, recursively evaluating the next function on the resulting configurations. The fresh inputs in each successive level are independent, and linearity allows the same future inputs in the different summands at a level. No unknown transfer probabilities enter.

With $v_i=m_i$, $G_{ij}=m_{i+j}$ for $1\le i,j\le k$, form
$$
 L_k=v^\top G^\dagger v
   =\max_{p(0)=0,\ \deg p\le k}
      \big(2\langle H,p(M)H\rangle-\|p(M)H\|^2\big).
$$
The dagger denotes the Moore–Penrose inverse. This is squared projection onto the span of $MH,\ldots,M^kH$, hence $L_1$ is (3), and $L_k$ increases to $C(H)$ by (1) and finite-dimensional interpolation on the nonzero eigenvalues. More precisely,
$$
 0\le C(H)-L_k\le\frac{\sum_{b:\pi_b>0}\operatorname{Var}_b H}{(2k+1)^2}
                 \le\frac{\#\{b\}\,(\operatorname{osc}H)^2}{4(2k+1)^2}. \tag{4}
$$
To see this, on the complement of the cut functions let $w=(I-B)H$. The gap is the minimum of $\|q(M)w\|^2$ over polynomials of degree at most $k$ with $q(0)=1$. Use the Chebyshev polynomial of the first kind
$$
 q(x)=\frac{(-1)^k T_{2k+1}(\sqrt{x})}{(2k+1)\sqrt{x}} .
$$
It has the required value at zero by the derivative there, and $xq(x)^2\le(2k+1)^{-2}$ on $[0,1]$. The spectral theorem bounds the squared error by $\langle w,M^{-1}w\rangle/(2k+1)^2$. Invert the lower bound in (1) on the complement and cancel the cut probability. This proves (4). No uniform lower bound on individual cut probabilities was used.

On the unit square of $N^2$ cells of microscopic side $m$, the number of cut patterns is at most $2^{4mN}$ and a bounded test gives $\operatorname{osc}H=O_m(N\|f\|_\infty)$ by summing increments to the boundary. Thus $k_N=N^2 2^{2mN}$ suffices for an $O(N^{-2})$ gap for a fixed test. This exponential guaranteed budget is a theoretical bound. For small $k$ the certificates remain valid without a small guaranteed gap. These statements concern exact expectations, with no statistical guarantee for inverses of empirical moment matrices.

## 3. One interior probe on sparse sizes

Here are explicit hypotheses for the asymptotic application. Use whole-cell convex approximations, the translation-invariant plane limit and conditional sampling in #16003 §§1–6, including its plane joint Gaussian limit with second moments for the linearly boundary-corrected variables. Use its positive matrix
$$
 A=(\pi/\nu)|\det T_0|\,T_0^{-1}T_0^{-\mathsf T},\qquad
 T_0 x=\beta_+ x_1-\alpha_+ x_2
$$
in real coordinates with the constants of the plane theorem. Write $L=-\nabla\cdot A\nabla$. For $S=(0,1)^2$ choose one nonnegative nonzero $\phi\in C_c^\infty(S)$ and take $H_N$ to be the area pairing with $f=L\phi$, integrating $f$ exactly on each lower-left sampled pixel at mesh $1/N$. The total source vanishes and its potential and normal derivative vanish near the sides, so no anchor term or harmonic correction remains. Put $Q=\int_S\nabla\phi\cdot A\nabla\phi$.

Under these inputs the conditional Dirichlet conclusion of #16003 Theorem 2, including the bounded-test covariance conclusion, is equivalent to
$$
 \liminf_{j\to\infty} L_{k_N}(H_N)\ge Q,
                      \qquad N=2^j.                              \tag{5}
$$
In the sufficient direction one may even use *any* chosen degrees. Necessity with the guaranteed budget follows from (4). The same proof works along increasing integer sizes with bounded successive ratios.

For sufficiency, the centered plane pairing has variance tending to $Q$ by the assumed convergence. By total variance and $C(H_N)\ge L_{k_N}$ the prediction of this centered variable from the cut tends to zero in $L^2$ along the displayed sequence. The same holds for prediction from the entire exterior by the Gibbs property.

I detail why this sparse information suffices, using the Wick argument of #16003 §6. Along any mesh sequence $\epsilon\downarrow0$ of the target domain $D$, pass to a subsequence such that $\epsilon 2^{\lfloor\log_2(1/\epsilon)\rfloor}\to s\in[1/2,1]$. The available mesh squares now include translated approximations to every square $U\Subset D$ at side $r=s2^{-l}$ for fixed positive integers $l$. Use the test $f((x-z)/r)$ on $U=z+rS$, with exact mesh-scaled analogues. Its extended potential is $v_U(x)=r^2\phi((x-z)/r)$, zero elsewhere. By stationarity and area scaling, local residuals are the centered $H_N$ times the squared mesh side length of the whole square in physical units. Their predictions from their respective exteriors vanish for each fixed $l$. In the bounded-ratio variant, choose for each $l$ the largest available $N$ with $\epsilon N\le2^{-l}$ and pass to a diagonal subsequence. The resulting positive radii still tend to zero.

Let $Y_\epsilon$ be any exterior-measurable variable for the big domain, bounded by one. Take a joint subsequential limit with the plane residuals for countably many tests and local translates. Write $W$ for the Gaussian family on $\mathcal H=H_0^1(D)$ with inner product $\int\nabla v\cdot A\nabla w$, and $u_g=L_D^{-1}g$. The assumed joint convergence gives $W(v_U)$ and $W(u_g)$ for local and global tests. For global sources $g_i$ supported away from $\overline U$, the corresponding global residuals can be read outside $U$ by taking paths around it. Testing the vanishing prediction against $Y_\epsilon$ times bounded continuous functions of those residuals and passing to the limit gives
$$
 E[Y W(v_U) F(W(u_{g_2}),\ldots,W(u_{g_n}))]=0 .
$$
The local second moment gives uniform integrability. Start with rational centers and countable dense test families on separated rectangles, then extend by continuity. Polynomial $F$ follows by truncation in the Gaussian limit.

For completeness, the degree-$n$ Wick coefficients of the bounded $Y$ define a tensor $T_n\in\mathcal H^{\otimes n}$ by the Wick isometry. Since $v_U$ is orthogonal to the separated $u_{g_i}$, the preceding identity annihilates its pairing against $v_U\otimes u_{g_2}\otimes\cdots\otimes u_{g_n}$. Normalized translates of $v_U$ have unit integral after division by $r^4\int\phi$, and form an approximate identity even at just the selected radii. Integrating those translates against a smooth test separated from the other sources approximates it in $\mathcal H$. Thus $L_1 T_n=0$ off the partial diagonals $x_1=x_j$, using the pairing against $u_{g_j}$ as integration against $g_j$. The tensor embeds in $H_0^1(D^n)$ by the bounded gradient map on one coordinate and Poincaré on the rest. The partial diagonals are removable by logarithmic cutoffs between distances $\delta^2$ and $\delta$ with squared gradient cost $O(1/|\log\delta|)$. Testing the extended equation against $T_n$ gives zero energy in the first coordinate, so $T_n=0$ for all $n\ge1$. Hence $E[Y\mid W]=EY$.

Choosing $Y_\epsilon$ as the sign of the deviation of a bounded continuous conditional test expectation from its Gaussian target yields conditional convergence in probability. The second-moment truncation and field tightness steps of #16003 §§5, 6.3 apply unchanged to remove the linear predictor and center by the actual conditional mean. This proves the reduction.

The missing step is a large-scale lower estimate for the independent-plane scores, already nontrivial for (2). This work does not identify $A$ with the surface tension Hessian, handle general nonaffine profiles or assert a uniform result for every fixed boundary.

## Reproduction

Use Python 3 with the standard library. In this directory run `python -B -X utf8 check.py`. See the [check](check.py), [recorded output](check_output.txt) and [redacted research summary](log.md). This tests selected steps only.
