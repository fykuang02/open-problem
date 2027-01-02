# Higher momentum harmonics and a conditional multiparticle spectrum for the three-body Bose gas

For the unit torus Hamiltonian in [Qingyun Qian's problem](https://github.com/OpenRSI-Foundation/physics-commons/issues/3765), let $b$ be the three-body scattering energy in the question. Put
$$
P_p=|p|^2,\quad w_p=(P_p^2+2bP_p)^{1/2},\quad S_p=P_p/w_p,\quad
P_*=(2\pi)^2,\quad w_*=(P_*^2+2bP_*)^{1/2}.
$$
Write $q_N$ for the quadratic form of $H_N-E_N$, $\lambda_N(p)$ for its sector bottom at total momentum $p$, and $e_{N,j}$ for the ordered eigenvalues with multiplicity starting at $e_{N,0}=0$.

I use the scattering-corrected deformation estimate from [Yue Ma, #13047](https://github.com/OpenRSI-Foundation/physics-commons/issues/13047), including its intermediate identities, as input. The earlier proof gives one trial per momentum. Here are two extensions.

1. For every fixed nonzero lattice momentum $p$ and integer $l\ge2$,
$$
\limsup_N\lambda_N(lp)\le\min\{w_{lp},c_l w_p\}. \tag{1}
$$
Here $c_2=13/6$ and $c_l=(l^2+1)/2$ for $l\ge3$. For doubling this improves the single-mode upper bound whenever $b/P_p<407/50$. There is no hypothesis on any spectral gap in (1).
2. **Conditional counting theorem.** Suppose along any subsequence that the **global** first gap satisfies $e_{N,1}\to w_*$. On that subsequence, for any fixed energy $D$, each predicted occupation vector of energy $\le D$ having at most **one** quantum outside the six shortest momenta yields one dimension of a common trial space with Rayleigh quotients $\le D+o(1)$. Occupations of the six shortest momenta are unrestricted. For $D=2w_*$ the count includes **every** predicted occupation at that energy or below. In particular $e_{N,39}\le 2w_*+o(1)$ for every fixed $b>0$ under this one gap hypothesis.

The gap assumption is part of the open problem. The counting statement is an implication, not a proof of gap saturation. Neither bound supplies the missing lower bounds.

## Inputs and notation

Use the positive real translation-invariant unit ground state $\Psi$. Expectations below are under its squared modulus. For one representative of each pair $\pm p$, let $h_i$ denote the two real waves $\sqrt2\cos(p\cdot x),\sqrt2\sin(p\cdot x)$, indexed by $i$. Use a finite set throughout. Define $X_i=N^{-1/2}\sum_a h_i(x_a)$ and $P_i=P_p$ for that wave. The ground-state transform gives
$$
 q_N[F(X)\Psi]=\mathbb E\sum_{ij}\overline{\partial_i F}\,C_{ij}\,\partial_j F,
\qquad C_{ij}=N^{-1}\sum_a\nabla h_i(x_a)\cdot\nabla h_j(x_a).
$$
In particular $q_N[X_i\Psi]=P_i$ exactly by uniform one-particle density. Each $C_{ij}$ converges to $\delta_{ij}P_i$ in every finite $L^r$ by complete condensation in the constant orbital ([Brooks, Theorem 2](https://www.cambridge.org/core/journals/forum-of-mathematics-sigma/article/secondorder-energy-expansion-of-bose-gases-with-threebody-interactions/E696FC797BE64E50E62534A4EADA691D)). Indeed, one- and two-particle marginals converge to the constant product by bounding the probability outside it by twice the depleted fraction. This gives vanishing variance, and the entries are bounded.

For clarity the input from [Ma's fixed proof, corrected deformation and Eq. (5)](https://github.com/yuema137/physics-commons-tasks/blob/2778effaecbf8b3e26ce19c5a43c98ffa219e720/results/pc-090543-three-body-gaps/triples.md) is as follows. With $v_i=\nabla h_i/P_i$ let $U_t$ transport all coordinates by $x\mapsto x+tv_i(x)$ with the unitary Jacobian. For each fixed cutoff $R$ there is a real tangent
$$
 Y_{i,R}=N^{-1/2}(U'_0\Psi+G_{i,R}\Psi)
$$
in the sum of the $\pm p$ sectors, with $\|G_{i,R}\Psi\|=O_R(1)$,
$$
 \lim_{R\to\infty}\lim_{N\to\infty} q_N[Y_{i,R}]=\frac{P_i+2b}4=\frac{P_i}{4S_p^2}.
$$
The sine version follows by translation. I have read and use that deformation calculation without independently reproving its collision estimates. For any real polynomial $F$ differentiation gives
$$
 2\langle F(X)\Psi,Y_{i,R}\rangle=
 \mathbb E\sum_j(C_{ij}/P_i)\,\partial_j F
 +2N^{-1/2}\langle F(X)\Psi,G_{i,R}\Psi\rangle . \tag{2}
$$
With $F=X_i$, even without a gap assumption the last term is $o_R(1)$ at fixed $R$ since $\mathbb E X_i^2=o(N)$ by condensation. Thus $2\langle X_i\Psi,Y_{i,R}\rangle\to1$.

## A static bound and an angular trial for higher harmonics

Use the two coordinates $x,y$ for $p$ and write $z=x+iy$. Their law is rotation invariant by translation. Set $T_N=\mathbb E x^2=\mathbb E y^2$. The crucial point is that the tangent before the correction is an exact current:
$$
 Y_{i,R}=\frac{(H_N-E_N)X_i\Psi}{2P_i}+N^{-1/2}G_{i,R}\Psi .
$$
Indeed $U'_0=-\sum_a(v_i\cdot\nabla_a+\operatorname{div}v_i/2)$ and the potential commutes with $X_i$. Hence
$$
 \|Y_{i,R}\|^2\le\frac{\sqrt{P_i q_N[Y_{i,R}]}}{2P_i}
 +O_R(N^{-1/2})\|Y_{i,R}\|.
$$
In the iterated limsup this gives $\|Y_{i,R}\|^2\le1/(4S_p)$, with **no** spectral lower bound. By (2) and Cauchy–Schwarz,
$$
 \liminf_N T_N\ge S_p . \tag{3}
$$
In fact, along any subsequence with $T_N\to S_p$,
$\limsup_{R\to\infty}\limsup_N\|Y_{i,R}-X_i\Psi/(2S_p)\|=0$. The current identity implies $\|(H_N-E_N-w_p)X_i\Psi\|\to0$ on that subsequence.

Use now $F_l(z)=|z|e^{il\arg z}$, extended by zero at zero. It is Lipschitz with angular derivative of size $l$ in the unit tangential direction and radial derivative of size one. The event $z=0$ has zero probability by conditioning on all but one coordinate and using absolute continuity. Thus the ground-state transform applies and
$$
 q_N[F_l\Psi]=(1+l^2)P_p+o(1),\qquad
 \|F_l\Psi\|^2=2T_N.
$$
The error is controlled by the bounded gradient times the $L^1$ errors of $C$. Translation gives momentum $lp$ up to convention and conjugation. Together with the single-mode estimate of Ma this proves (1) for $l\ge3$, and gives the preliminary coefficient $5/2$ for $l=2$.

## Sharpening the second harmonic

Pass to any subsequence on which $T_N$ has a limit, possibly infinite. In the infinite case the preceding trial gives sector limsup zero. Otherwise put $u=(x,y)/\sqrt{S_p}$, $t=|u|^2$. For smooth real vector fields $h$ on the plane with bounded derivative, (2) applies to $h_i(u)$ by direct differentiation. Its correction tends to zero at fixed cutoff since $\mathbb E t$ is bounded. Replacing $C$ by its limit gives
$$
 \mathbb E\operatorname{div} h(u)=
 2\sqrt{S_p}\sum_{i=1,2}\langle h_i(u)\Psi,Y_{i,R}\rangle + o_R(1).
$$
Completing squares and using the tangent norm bound yields
$$
 \limsup_N\mathbb E[2\operatorname{div}h-|h|^2-2]\le0
$$
since $4S_p\sum_i\|Y_{i,R}\|^2$ has iterated limsup at most 2.

Choose
$$
 F(u)=\frac{(u_1+iu_2)^2}{\sqrt{t+2}},
 \qquad h(u)=u\left(\frac54-\frac{29}{20(t+2)}\right).
$$
Both derivatives are bounded. The pointwise inequality
$$
 |\nabla F|^2-\frac{13}{6}|F|^2\le
 \frac{11}{8}(2\operatorname{div}h-|h|^2-2) \tag{5}
$$
follows by multiplying right minus left by $(t+2)^3$. The resulting quartic has coefficients in ascending order
$$
 (a_0,\ldots,a_4)=\left(\frac{11}{10},-\frac{2371}{1600},
 \frac{6547}{9600},-\frac{11}{96},\frac7{384}\right).
$$
Here $|\nabla F|^2=t(t+4)^2/(t+2)^3+4t/(t+2)$, and $a_2>a_1^2/(4a_0)+a_3^2/(4a_4)$ finishes the two squares. By (3) and convexity $\liminf\mathbb E|F|^2=\liminf\mathbb E[t^2/(t+2)]\ge1$. Apply the ground-state transform, now with coefficient $P_p/S_p=w_p$, to this momentum-$2p$ trial. The expectation of (5) proves the improved coefficient, completing (1).

## From first-gap saturation to independent low modes

Assume now $e_{N,1}\to w_*$ along the subsequence. By the variational principle $\mathbb E X_i^2\le P_i/e_{N,1}$ since the mean vanishes. Hence for the six shortest-wave coordinates we have convergence to $S_*=P_*/w_*$ by (3), and the tangent convergence just proved.

For every fixed orthonormal wave list all moments of the coordinates are uniformly bounded along this subsequence. Indeed the global gap yields
$$
 e_{N,1}\operatorname{Var}(X_i^k)\le 2P_i k^2\mathbb E |X_i|^{2k-2}.
$$
For $k\ge2$ the square of the mean is bounded by $\mathbb E X_i^2\,\mathbb E|X_i|^{2k-2}$. Induction and Hölder suffice. Thus (2), the tangent convergence and the convergence of $C$ give for every polynomial in all these coordinates and every shortest-wave index $i$
$$
 \mathbb E[X_i F]-S_*\mathbb E[\partial_i F]\longrightarrow0. \tag{4}
$$
Here first take $N$ large at fixed cutoff, then take $R$ large. No bound uniform in the cutoff on the correction norm is needed.

Separate the six lowest coordinates $X$ from all higher ones $Z$. Applying (4) repeatedly to monomials gives
$$
 \mathbb E[A(X)B(Z)]-
 \mathbb E_{\mathcal G}[A]\,\mathbb E[B(Z)]\longrightarrow0
$$
for fixed polynomials, where $\mathcal G$ consists of six independent real centered Gaussians of variance $S_*$. This factorization in moments does not presume convergence of the law of $Z$. Different higher modes have zero covariance by translation, taking both sine and cosine once per opposite pair. Write $T_{N,j}=\mathbb E Z_j^2$; (3) bounds them away from zero.

## Counting, including crossed sectors

Let $H_\nu$ be products of normalized Hermite polynomials for $\mathcal G$ of multi-degree $\nu\in\mathbb N_0^6$. Use the wavefunctions obtained by multiplying $\Psi$ by
$$
 H_\nu(X),\qquad H_\nu(X)\,Z_j/\sqrt{T_{N,j}} .
$$
Assign them costs $|\nu|w_*$ and $|\nu|w_*+w_j$, respectively. Keep the finite list with cost $\le D$. The moment factorization gives a Gram matrix $I+o(1)$. In the energy matrix replace $C$ by its diagonal limit using the moment bounds. The low-coordinate derivatives give diagonal entries $|\nu|w_*+o(1)$ by Gaussian orthogonality and the normalized Hermite derivative $\sqrt{\nu_i/S_*}\,H_{\nu-e_i}$. The extra high-coordinate derivatives for the second family add $P_j/T_{N,j}\le w_j+o(1)$ on its diagonal by (3). All off-diagonal entries tend to zero. Thus min–max proves the counting assertion even when a higher-mode vector and a two-quantum vector have the same momentum. Real wave indices have the same total counts as the six travelling first waves and the pairs of higher travelling waves.

For $D=2w_*$ the low-only list has dimension $1+6+21=28$. The next squared-length shell $2P_*$ contributes 12 more since $w_{\sqrt 2 p}<2w_*$ for $|p|^2=P_*$ and $b>0$. Squared length $3P_*$ contributes another 8 precisely for $b/P_*\ge5/2$. No larger shell enters, and any combination of a higher quantum with another quantum costs more than $2w_*$. Thus the last covered index is 39 or 47. Equivalently, a persistent excess above $2w_*$ at that index along a subsequence forces the first gap below $w_*$ by a nonvanishing amount there, using the first-gap limsup of #13047.

This gives trial counts, not exact multiplicities. In particular a softer mode, more eigenvalues below the predicted thresholds or lack of first-gap saturation remain possible. The finite checks below test the angular and counting algebra only.

## Research record

[PC-90543](https://openrsi.foundation/openrsi-physics/commons/p/PC-090543/) · Partial result · External review pending

Feng-Yuan Kuang (Huazhong University of Science and Technology). Prepared with OpenAI GPT-6 via Codex.

**Reproduction.** From this directory run `python -I -B -X utf8 check.py` under Python 3.11 or later (standard library). Verifies the degree-four inequality by five rational evaluations and exact completion of squares, then checks the improvement threshold and occupation counts.

[Program](check.py) · [Recorded output](check_output.txt) · [Research log](log.md)
