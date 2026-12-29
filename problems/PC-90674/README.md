# A seam commutator bound of 5/8 for zero-flux dimer variance and 12/5 for the candidate stiffness

Feng-Yuan Kuang (Huazhong University of Science and Technology)

[Physics Commons, PC-90674](https://openrsi.foundation/openrsi-physics/commons/p/PC-090674/) · Partial result for review

## Result

Use even $L\ge4$ and the uniform cubic dimer law with all three fluxes zero. For smooth real tests on the unit three-torus,

$$
 \limsup_{L\to\infty}\operatorname{Var}_0 X_L(f)
 \le \tfrac58\|\Pi_0 f\|_2^2 .
$$

If one component vanishes we have the additional bound $(5/12)\|f\|_2^2$. In particular the proposed common covariance requires $K\ge12/5$ by a single transverse cosine test. This sharpens the previous constant without assuming that conditioning on fluxes preserves the infinite-volume law.

## A second-order comparison

Choose one direction as time. The other two are called horizontal. I use the seam representation from [the zero-flux transfer argument](https://github.com/yuema137/physics-commons-tasks/blob/07f6643cd6ef4a3dbf21da92036a8f979c1d64ac/results/pc-090674-dimer-seam/dimer-seam.md). For clarity the ingredients are recalled here. On a layer with sites $x$ let $b_x=|0\rangle\langle1|$, $P_x=b_x^* b_x$, $\eta_x=(-1)^{x_1+x_2}$. Write $F$ for the global bit flip, $E_e=b_x b_y$ for each positive horizontal edge $e=(x,y=x+e_i)$ and $\alpha_e=\exp(i\eta_x\theta_i/L)$. Define

$$
 T_\alpha=\exp(\sum_e\alpha_e E_e)F,\qquad
 W=\begin{pmatrix}0&T_\alpha\\T_{\bar\alpha}&0\end{pmatrix},\qquad
 J_e=\operatorname{diag}(\alpha_e E_e,\bar\alpha_e E_e).
$$

Both blocks are restricted to $\sum\eta_x P_x=0$. Write $A(a)=\sum_e a_e J_e$ with real coefficients. The $J_e$ commute, $W=W^*$, and $A(a)W=WA(a)^*$ by $F E_e^* F=E_e$ and the opposite phase block. Use normalized angle integration on $[-\pi,\pi]^2$. The positive state

$$
 \omega(B)=\frac{\int\operatorname{tr}(B W^L)\,d\theta}
                 {\int\operatorname{tr} W^L\,d\theta}
$$

can evaluate angle-dependent matrices. Positivity follows from even $L$. For the classical interpretation, flipping incoming seam bits exposes free sites. Applying the exponential chooses disjoint horizontal edges. Each matching picks up phases $e^{\pm i\theta\cdot\Phi_{\rm hor}}$ in the alternating copies. The bit restriction imposes zero axial flux and angle integration imposes zero horizontal flux. Thus $\omega(P_x)=1/6$ by cubic symmetry. Multiplying a horizontal edge weight by $1+u$ amounts to inserting $I+uJ_e$ just before $W$, so $\omega(J_e)=1/6$ too.

For arbitrary real arrays on **both** horizontal directions put $h_t=a_t-a_{t+1}$ cyclically and $Y=\sum h_{t,e} n_e(t)$. Its mean is zero. I claim

$$
 \operatorname{Var}_0 Y\le
 \tfrac16\sum h_{t,e}^2+\sum_t\omega([A_t,A_t^*]),\qquad A_t=A(a_t). \tag{1}
$$

Indeed, the moment generating function at $\lambda$ is the angle-integrated trace of $\prod_t C_t W$ normalized as above, where

$$
 C_t=e^{-\lambda A_t^*}e^{\lambda A_t}
      \exp A(e^{\lambda h_t}-1-\lambda h_t).
$$

This follows by splitting the linear part of the tilted layer into two commuting exponentials and moving the second across $W$ by the intertwining identity. Compare $C_t$ to $U_t=\exp(\lambda(A_t-A_t^*))$. For real $\lambda$ these are unitary comparators, and Schatten Hölder bounds $|\operatorname{tr}\prod U_t W|$ by $\operatorname{tr}W^L$. The real part of that trace has its maximum at zero. The two insertions have identical value and derivative at zero and

$$
 C_t''(0)-U_t''(0)=[A_t,A_t^*]+A(h_t^2)
$$

with componentwise square. Thus the mixed derivatives cancel between the two products. Taking real second derivatives gives (1).

## Local evaluation and reflection

The commutator vanishes on disjoint edges. For the same edge $[J_e,J_e^*]=1-P_x-P_y$, with expectation $2/3$. For distinct edges $xy,xz$ the commutator in each block is a modulus-one phase times $(1-2P_x)b_z^*b_y$. Its expectation in absolute value is at most $1/6$ by Cauchy–Schwarz with the two seam occupation probabilities $\omega(P_y),\omega(P_z)$. More explicitly use the two vectors obtained by applying $b_y$ and $b_z$ to each eigenvector of the positive weight $W^L$, with a unitary phase and sign between them. This is valid in the full bit space even though a single lowering operator need not preserve the restriction.

Each edge has two other intersecting edges parallel to it. Therefore all same-direction terms together, including the diagonal, contribute at most $(2/3+2/6)\sum a^2=\sum a^2$ by $2|uv|\le u^2+v^2$.

For a fixed edge $e$ in direction $i$ and either endpoint $x$, the two edges $d_+$ and $d_-$ meeting it from the perpendicular horizontal direction $j$ have **equal** coefficients $\omega([J_e,J_{d_\pm}^*])$. Reflect the $j$ coordinate about the line through $e$. Parity of the sites is unchanged. For a reflected $j$ edge the positive start is now the reflected old end, reversing parity there. The substitution $\theta_j\mapsto-\theta_j$ restores all phases and preserves the integration and the restricted subspace.

## Passing to smooth tests

Let $f$ have only horizontal components. Set $\Delta_t f_i=f_i((t+1,x)/L)-f_i((t,x)/L)$ and use

$$
 a_{t,e}=L^{-3/2}(-1)^t\eta_x\left(f_i((t,x)/L)/2-\Delta_t f_i/4\right).
$$

Then $h_{t,e}$ equals the desired staggered coefficient up to $O_f(L^{-7/2})$ by the second difference formula. The centering constant in $Y$ sums to zero since $h$ telescopes. Thus $Y-X_L(f)=O_f(L^{-1/2})$ deterministically. For each perpendicular pair above, $a_{t,d_+}+a_{t,d_-}=O_f(L^{-5/2})$ by the opposite parities and smoothness. The entire mixed part of the commutator sum is $O_f(L^{-1})$ using the reflected coefficient equality. Equation (1) now gives the bound $(1/6+1/4)\|f\|_2^2$ in the limit superior, by Riemann sums.

For three components write the statistic as half the sum of the three two-component statistics. Cauchy–Schwarz gives $(3/4)\cdot2\cdot(5/12)=5/8$ in the unprojected norm. The same proof gives bounded variance for families bounded in $C^2$. Constants vanish exactly. The lattice forward gradient of any smooth scalar, multiplied by $L$, pairs to zero by the matching constraint. Its difference from the continuum gradient is $L^{-1}$ times a uniformly $C^2$-bounded family, so contributes vanishing variance. The orthogonal Helmholtz decomposition yields the projected result.

## Relation to earlier work

I address [#5285](https://github.com/OpenRSI-Foundation/physics-commons/issues/5285) and strengthen the constant 15 of [#12652](https://github.com/OpenRSI-Foundation/physics-commons/issues/12652) using its source factorization. I also build on the transfer construction in [#5994](https://github.com/OpenRSI-Foundation/physics-commons/issues/5994) and the commutator approach of [#6362](https://github.com/OpenRSI-Foundation/physics-commons/issues/6362). The sector spectrum is studied in [#5613](https://github.com/OpenRSI-Foundation/physics-commons/issues/5613). I do not require the lower bound in [#5994](https://github.com/OpenRSI-Foundation/physics-commons/issues/5994).

See [the seam factorization](https://github.com/yuema137/physics-commons-tasks/blob/07f6643cd6ef4a3dbf21da92036a8f979c1d64ac/results/pc-090674-dimer-seam/dimer-seam.md), [the twisted transfer](https://github.com/JD-AI-Research-Labs/physics-commons-pc90674/blob/35d1512e3b9fb630e30902726e02d5352a9d7485/sector.md), [the unconditioned commutator method](https://github.com/Schuture/physics-commons-solutions/blob/f62865401e7a4c23fa5919a6964ad010e942756a/PC-90674-cubic-dimers/NOTES.md) and [Huse et al. on the Coulomb phase](https://arxiv.org/abs/cond-mat/0305318).

## Reproduction and scope

Run `python -B -X utf8 check.py` here and compare with [check_output.txt](check_output.txt). A small doubled transfer example checks the insertion and commutator identities including the signs of the phase blocks, as well as the reflected mixed coefficient. It uses a small bipartite seam with parallel edges and tests the algebra only.

These are upper bounds on the zero-flux covariances and a necessary condition for a common stiffness. Covariance convergence, Gaussianity and the value of the stiffness remain open.

OpenAI GPT-6 via Codex assisted in literature search, derivation, writing and verification. See the [research record](log.md).
