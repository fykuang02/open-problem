# Strictly sub-square-root configurational bias for arbitrary damping subspaces

Feng-Yuan Kuang (Huazhong University of Science and Technology)

[PC-090824](https://openrsi.foundation/openrsi-physics/commons/p/PC-090824/) · [Research record](log.md) · [Check](check.py) · [Output](check_output.txt)

Codex assisted with derivation, source comparison, drafting and verification. Priority is not claimed.

## Claim and relation to the existing solution

Under the assumptions of PC-090824, for **each fixed** $U,P,\beta,\gamma_0$ one has
$$
 \sup_{\varphi\in C_b^\infty,\ \|\varphi\|_{L^2(\mu)}\le1}
 |c_2(\varphi;\gamma_0,\alpha)|=o(\sqrt\alpha),\qquad \alpha\longrightarrow\infty.
$$
This is a statement about the coefficient after taking small stepsize first. It imposes no foliation or integrability hypothesis on the residual space, and applies also to the normalized coefficient of the stated $x^2$ benchmark by the polynomial expansion cited below.

[Leimkuhler and Whalley](https://arxiv.org/abs/2606.26881) introduce PAL. [#7183](https://github.com/OpenRSI-Foundation/physics-commons/issues/7183) and [#7211](https://github.com/wwwbxy123/physics-commons-solutions/blob/59f6fb8c38801a4eb9ce386b02c28aeac7b4a643/pc-90824/PROOF.md) identify the centered cubic forcing. We import the fixed-friction expansion from Theorem 1 of #7211. There Theorem 2 gives a general big-O bound at this exponent, and Theorem 4(c) gives little-o for an escaping one-dimensional residual flow. The proof below removes that geometric restriction for little-o. The counterexamples of Theorem 3 still exclude a universal smaller **power** and exclude a general finite limit. No classification of convergence is proposed here.

## Uniform moment bounds and the exact constraint

Write $\kappa=N(0,\beta^{-1}I)$, $\mu\propto e^{-\beta U}$, $Q=I-P$, $\Gamma=\gamma_0 I+\alpha P$. Use $T=p\cdot\nabla_q-\nabla U\cdot\nabla_p$ and $N_M=\beta^{-1}\nabla_p^*M\nabla_p$ with weighted adjoints. After subtraction of the zero-momentum-average quadratic $(\Delta U-\beta p^\top\nabla^2 U p)/8$, the cited result gives a mean-zero solution
$$
 (T+N_\Gamma)u=F,\qquad
 F=\frac{\beta}{24}\sum U_{ijk}
 \big(p_i p_j p_k-\beta^{-1}(p_i\delta_{jk}+p_j\delta_{ik}+p_k\delta_{ij})\big).
$$
Here $c_2=\langle\varphi,\rho\rangle_\mu$ where $\rho=\mathbb E_\kappa u$. Put $j=\mathbb E_\kappa(pu)$ and $\Sigma=\mathbb E_\kappa[(\beta pp^\top-I)u]$. All three depend on $\alpha$. Skewness of $T$, Gaussian Poincaré and $\mathbb E_\kappa F=0$ give
$$
 \gamma_0\|u-\rho\|^2+\alpha\beta\|Pj\|^2
 \le\langle u,N_\Gamma u\rangle
 =\langle u-\rho,F\rangle .
$$
Indeed $\mathbb E_\kappa\nabla_p u=\beta j$. Hence $j,\Sigma$ and $z_\alpha=\sqrt\alpha Pj$ are bounded in their respective $L^2(\mu)$ spaces.

Testing against $\chi(q)$ and $p\cdot w(q)$ gives, with $D=\nabla_q$,
$$
 \langle j,D\chi\rangle=0,\quad
 \langle\rho,D^*w\rangle
 =\langle\Sigma,Dw\rangle-\beta\langle\Gamma j,w\rangle . \tag{1}
$$
Both test moments of $F$ vanish. In the second equation $-T(p\cdot w)=-pp^\top:Dw+\nabla U\cdot w$ combines the trace and force into $-D^*w/\beta$ in the equation's left side before rearrangement. The first identity extends to all $H^1(\mu)$ tests by density. In particular
$$
 \langle z_\alpha,D\chi\rangle=0\quad\text{whenever }QD\chi=0. \tag{2}
$$

## Compactness at the endpoint

On mean-zero $L^2(\mu)$ let $B=D^*D$. Then $B^{-1}$ is bounded and compact, $DB^{-1}$ is compact, and $D^2 B^{-1}$ is bounded. For clarity, conjugating by the square root of the Gibbs density turns $B$ into
$$
 -\Delta+\tfrac{\beta^2}4|\nabla U|^2-\tfrac\beta2\Delta U .
$$
The radial coercivity and bounded Hessian bound the potential below by $c|q|^2-C$. Bounded form balls thus have uniformly small tails and are locally compact by Rellich. Constants exhaust the original kernel, giving the gap. Compactness of $DB^{-1}$ follows from $(DB^{-1})^*DB^{-1}=B^{-1}$. Finally integration by parts yields
$$
 \|Bv\|^2=\|D^2v\|^2+\beta\langle Dv,\nabla^2 U Dv\rangle .
$$
These arguments apply first on compactly supported smooth functions and extend by graph approximation. Indeed a smooth radial cutoff at radius $R$ costs $O(R^{-1})$ on the gradient cross term and a bounded coefficient on the annulus multiplying $v$, since $|\nabla U|=O(1+|q|)$. Local elliptic regularity and smoothing then suffice. This also justifies $w=DB^{-1}h$ in (1) by graph approximation of $B^{-1}h$.

For $a_\alpha=\rho/\sqrt\alpha$, (1) now implies in mean-zero $L^2$
$$
 a_\alpha=-\beta(DB^{-1})^*z_\alpha+O_{L^2}(\alpha^{-1/2}).
$$
The remainder is bounded as claimed by testing against every unit $h$ using the bounds on $j,\Sigma$. Take any sequence tending to infinity and extract $z_\alpha\rightharpoonup z$. Compactness gives $a_\alpha\to a$ strongly. Returning to (1) with arbitrary compactly supported $w$ gives $Da=-\beta z$ distributionally. Consequently $a\in H^1(\mu)$, $QDa=0$ since $Pz=z$, and we may insert **this same limit** $\chi=a$ in (2) before taking the weak limit. This gives $0=\langle z,Da\rangle=-\beta\|z\|^2$. Hence $a$ is constant and centered, so zero. Every sequence admits such a subsequence. This proves the claim by duality, and also $\sqrt\alpha Pj\rightharpoonup0$.

The proof needs no strong convergence of the full momentum corrector. Compactness depends on keeping the model fixed. The check below illustrates the annihilation of an invariant direction by a constrained linear system and the loss of uniformity if the projector varies.

## Running the archived check

From this directory run `python -B -X utf8 check.py` with Python 3 and NumPy. Compare standard output with [check_output.txt](check_output.txt).
