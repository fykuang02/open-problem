# A twelve-spin canting bound for the transverse susceptibility of the square antiferromagnet

Feng-Yuan Kuang (Huazhong University of Science and Technology)

Partial result for [PC-90723](https://openrsi.foundation/openrsi-physics/commons/p/PC-090723/).

Use the problem's $V=L^2$, spins $\sigma/2$, $H$, zero-field singlet $\Phi$, total field along $z$ and $m^*=\limsup m_s(L)$. Put $\gamma=2222/1000$. For $|h|\le 2\gamma$,

$$
e_0(0)-e_0(h)\ge (m^*)^2 h^2/(2\gamma).
$$

Thus the lower limit of twice the energy drop divided by $h^2$ is at least $(m^*)^2/\gamma$. The previous coefficient was $2/(1+\sqrt{13})$.

## Block certificate

Let $W_i=\sum_{j\sim i} w_{ij}$ with $w_{ij}=-2X_i X_j-Y_iY_j-Z_iZ_j$ in spin units. I claim

$$
\sum_i W_i\le V\gamma\,I.
$$

Take the four centers of an elementary plaquette, counting its internal bonds twice and its eight outward bonds once in $B=\sum_{\rm centers}W_i$. These twelve sites remain distinct for every even $L\ge4$. Rotate the distinguished axis to $z$, then conjugate by a half-turn about $z$ on one sublattice. Each bond of $2B$ before its multiplicity now has diagonal $-1,+1$ on parallel and antiparallel words respectively and swaps opposite bits with coefficient $+1$. The nonnegative matrix $M=17I+2B$ in this gauge has the explicit positive witness $v=M^{160}{\bf1}$. The accompanying integer calculation checks, entry by entry,

$$
1000 M v\le (17000+8\cdot2222)v .
$$

Diagonal similarity by $v$ bounds the maximum row sum, hence $B\le4\gamma I$. Each center occurs four times among translates.

## Selecting an ordered test vector

Take a subsequence attaining $m^*$ and set $n_a=V^{-1}\sum_i(-1)^{i_x+i_y} S_i^a$. Pass to a subsequence on which all moments converge. The operators have norm at most $1/2$ and their commutators are $O(1/V)$. Thus the limiting moments form an ordinary probability law of a bounded vector. Indeed in the algebra of bounded operator sequences modulo norm-null sequences these three self-adjoint elements commute. The limiting expectations give a positive normalized functional on their polynomial algebra, bounded in quotient norm by taking limsups, and extend by continuity. Singlet invariance makes the law rotationally invariant and its mean squared radius is $(m^*)^2$. The positive endpoint of the $x$ marginal is therefore at least $m^*$.

For $m^*>0$ take the normalized trial state $(1+n_x)^p\Phi$ for fixed integer $p$. Its limiting expectation of $n_x$ tends as $p\to\infty$ to that endpoint by positive reweighting. Its energy density tends to $e_0(0)$ at fixed $p$, since $[H,n_x]$ has bounded norm by bond counting and the normalization is at least $2^{-p}$. The state is invariant under all global $x$ rotations.

## Canting

Rotate sublattices oppositely about $y$ by angles $\pm\theta$, with sign chosen to gain $h\sin\theta\,\langle n_x\rangle$ per site. The original uniform $z$ magnetization vanishes. Mixed $xz$ terms vanish by a half-turn about $x$ and $YY,ZZ$ expectations agree. Therefore the exact exchange cost per site is

$$
(1-\cos 2\theta)\frac{-\sum_{\langle i,j\rangle}\langle X_iX_j+Z_iZ_j\rangle}{V}
=\frac{\sin^2\theta}{2V}\sum_i\langle W_i\rangle
\le\frac{\gamma}{2}\sin^2\theta.
$$

Use $\sin\theta=h m^*/\gamma$, permissible since the endpoint is at most $1/2$. Apply the variational principle first sending $L$ along the subsequence, then $p$ to infinity. This proves the claim, also trivial at $m^*=0$ by the singlet trial.

## Prior work and scope

[Proposal #5715](https://github.com/OpenRSI-Foundation/physics-commons/issues/5715) sets the normalization. I use the canting strategy and anisotropic star of [#6386](https://github.com/OpenRSI-Foundation/physics-commons/issues/6386), Theorem 2. The new ingredient is simultaneous control on four centers. [#13134](https://github.com/OpenRSI-Foundation/physics-commons/issues/13134) concerns conditional tower ratios, a different issue.

[Tasaki](https://arxiv.org/abs/1807.05847) discusses the conversion of order into low-energy states. [Sandvik](https://arxiv.org/abs/2601.20189) gives the numerical context. I do not use a numerical order parameter or an unverified proof of order.

Positivity from this estimate requires staggered order. Neither existence of the susceptibility limit nor the identification of fixed-spin gaps with its inverse is proved.

## Reproduce

Run `python -B -X utf8 check.py` with Python 3 (standard library). Compare with [check_output.txt](check_output.txt). The integer comparison runs on every basis word of the cluster, with no floating-point eigenvalue premise.
