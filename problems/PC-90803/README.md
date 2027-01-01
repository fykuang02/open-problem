# A momentum-resolved tower from weak-coupling staggered Kondo blocks

Feng-Yuan Kuang (Huazhong University of Science and Technology) · OpenAI GPT-6 via Codex

Partial result for [PC-90803](https://openrsi.foundation/openrsi-physics/commons/p/PC-090803/). I use the exact half-filled even square torus of [#5824](https://github.com/OpenRSI-Foundation/physics-commons/issues/5824) with hopping one. Write $\ell=\log(1/J)$, $Q=(\pi,\pi)$ and $N=L^2$. Let $\Delta_k$ denote the lowest excitation energy at **total spin exactly $k$** and translation momentum **relative to the ground state** equal to $kQ$ modulo reciprocal periods. There is a constant $C$ such that, for sufficiently small $J>0$,

$$
\limsup_{L\to\infty}\ \max_{1\le k\le\lfloor\sqrt\ell\rfloor}
\Delta_k(L;J)\le C J^4\ell^2 \exp(C\sqrt\ell).                 \tag{1}
$$

In addition, for any operator $B$ on the localized spins, with no support restriction,

$$
|\langle B s_x^i\rangle|\le C J\ell^2 \|B\|                         \tag{2}
$$

for all sufficiently large $L$ at fixed small $J$. The order of limits in (1) matters. I do not obtain vanishing gaps or Néel order at any fixed $J$.

## Inputs and approach

I use (W1), (W2) and the positive matrix representation in §4 of [#6858](https://github.com/OpenRSI-Foundation/physics-commons/issues/6858) ([weak-coupling proof](https://github.com/JD-AI-Research-Labs/physics-commons-pc90803/blob/278690d7e749bd89ca6d21aaae82949e46e8ef42/weak.md), [nesting estimates](https://github.com/JD-AI-Research-Labs/physics-commons-pc90803/blob/278690d7e749bd89ca6d21aaae82949e46e8ef42/nesting.md)) as inputs, not independently re-proved. These provide the weak-coupling energy, block order and a spin-one result at $Q$. I also use [Tsunetsugu's singlet uniqueness theorem](https://doi.org/10.1103/PhysRevB.55.3042). For the broader tower strategy see [Tasaki](https://arxiv.org/abs/1807.05847). Here the controlled order is on growing blocks only. I take translation sums **after** forming powers on a block, and keep the exchange gain for higher commutators by (2).

## A uniform one-site electron-spin estimate

Let $\Omega$ be the normalized ground vector, $H=H_0+JV$, $V=\sum_x\mathbf S_x\cdot\mathbf s_x$, $E=E_L(J)$. Concavity and (W1) at $J,2J$ yield $\langle V\rangle/N\ge-CJ\ell^2$ by the forward secant. Consequently
$\langle H_0-E_L(0)\rangle/N\le C J^2\ell^2$.
Split the dispersion $\epsilon=-2(\cos k_1+\cos k_2)$ into positive (including zero) and negative bands. This kinetic excess counts particles on the positive side and holes on the negative side with weights $|\epsilon|$, including zero cost for the zero modes. On $|\epsilon|>J$ the unweighted density of these defects is bounded by $C J\ell^2$. On $|\epsilon|\le J$ the mode fraction itself is $O(J\ell)$. Indeed under Haar measure $|\epsilon|$ has the law of $4|\cos u\cos v|$ with $u,v$ independent uniform angles by the sum and difference torus map. The probability of being below $z\in(0,1)$ is $O(z\log(e/z))$ by conditioning on one cosine. At fixed $J$ pass to sufficiently large grids by Riemann convergence.

At a given site decompose $c_{x\sigma}=c_{+,\sigma}+c_{-,\sigma}$ by those bands. Translation invariance and Parseval now give
$\|c_{+,\sigma}\Omega\|^2+\|c_{-,\sigma}^\dagger\Omega\|^2\le CJ\ell^2$.
For $\|B\|\le1$ the same-band terms of (2) obey the claimed bound by Cauchy–Schwarz, moving $B$ past electron operators and normal ordering the negative band as holes. Its scalar contraction cancels by the Pauli trace.

For the cross terms it suffices by adjunction to treat $d=c_-^\dagger c_+$ with any two spin labels, suppressing $x$. Split each side into $|\epsilon|\le J$ and $|\epsilon|>J$. The low-low product has operator norm $O(J\ell)$ by the CAR norm of a smeared field. In each other product define $d_t$ by damping each Fourier coefficient on both sides by $e^{-t|\epsilon|}$. Then $\dot d_t=[H_0,d_t]$ and

$$
\frac{d}{dt}\big(e^{-t(H-E)}d_t\Omega\big)
       =-J e^{-t(H-E)}[V,d_t]\Omega .
$$

The vector stays at half filling, so the semigroup is contractive there and the left primitive vanishes at infinity. For any smeared annihilator $c(f)$, $\|[V,c(f)]\|\le C\|f\|_2$. Indeed the site summands are odd local operators with bounded coefficients, so the anticommutator with the adjoint has only diagonal terms of total norm $O(\|f\|_2^2)$. The creator bound follows as well. Thus

$$
\|d_0\Omega\|\le C J\int_0^\infty e^{-tJ/2}
           N^{-1}\sum_k e^{-t|\epsilon(k)|}\,dt\le C' J\ell^2 .
$$

For the first inequality take out $e^{-tJ/2}$ from one high factor and bound both remaining coefficient norms by the square root of the band average shown. The integral is the grid average of $(J/2+|\epsilon|)^{-1}$, bounded at large $L$ by a dyadic sum of the preceding mode-count estimate. Multiplying by an arbitrary localized-spin contraction on the bra costs nothing, proving (2).

## Positivity of block powers and momentum

Write $\gamma_i=(-1)^{i_1+i_2}$. For any lists of $k$ sites each, the expectation of a product of $k$ staggered lowerings $\gamma_i S_i^-$ followed by $k$ staggered raisings $\gamma_j S_j^+$ is nonnegative. To check this extension of §4 of [#6858](https://github.com/OpenRSI-Foundation/physics-commons/issues/6858), use its auxiliary fermions and down-spin particle-hole transformation. Each staggered raising is then minus an up creator times a down creator at the corresponding auxiliary site. Their product therefore has the form $\pm F\otimes F$ between the fixed input particle sectors and the sectors with $k$ extra on each side. The parity signs from reordering depend only on $k$ and the input particle count, and $F$ is the real ordered product of creators on one side. The lowering product is the adjoint for the reversed list. The signs cancel. Repeated creators give zero. Thus the expectation has form $\operatorname{tr}(W M W M^\dagger)\ge0$ with the positive ground matrix $W$ of that proof and real $M=F_{\rm left}^\dagger F_{\rm right}$.

Choose $D$ a square of side $r=\lfloor J^{-1}\exp(-A\sqrt\ell)\rfloor$ and size $n=r^2$, with a sufficiently large fixed $A$. For every subset $D'$ of $D$ of size at least $n/4$, and its translates, (W2) gives squared block moment at least $1/8$ for large $L$. Define
$A_{D'}=|D'|^{-1}\sum_{i\in D'}\gamma_i S_i^+$.
By spin invariance $\langle A_{D'}^\dagger A_{D'}\rangle\ge1/12$. Since $\|A_{D'}\|\le1$ and $\|[A_{D'}^\dagger,A_{D'}]\|\le1/|D'|$, reordering and Jensen give

$$
\|(A_{D'})^k\Omega\|^2\ge 12^{-k}-2k^2/n\ge 12^{-k}/2
$$

through the whole indicated range of $k$.

Put $T_k=\sum_z A_{D+z}^k$, keeping the global signs $\gamma_i$. For every translate there are at least $c n$ others with intersection of size at least $n/4$. In their cross inner product retain only monomials from the intersection, using the positivity just proved. The normalization costs at most $4^{2k}$. Hence

$$
\|T_k\Omega\|^2\ge c N n\,192^{-k}.
$$

Translation gives relative momentum $kQ$. Total spin raising annihilates $T_k\Omega$ and the total z-component is $k$, so it is a highest-weight vector of spin exactly $k$.

## Energy numerator

For each localized $S_x^i$,

$$
\|[T_k^\dagger,[S_x^i,T_k]]\|\le C k^3.
$$

Indeed the inner sum involves $n$ blocks, with $k$ possible insertions of a commutator of norm $C/n$. The outer commutator hitting the inserted local operator of norm $C/n$ costs at most $Ck/n$ after summing the $n$ outer blocks. Hitting any other factor $A_{D+z}$ costs $Ck$ before multiplication by the insertion, since at most $4n$ outer blocks overlap and each basic block commutator costs at most $1/n$. The Leibniz rule gives the displayed bound. Now (2) applies to each localized-spin operator in the double commutator, and hopping commutes with $T_k$. Therefore

$$
\langle T_k^\dagger(H-E)T_k\rangle
\le\langle[T_k^\dagger,[H,T_k]]\rangle
\le C N J^2\ell^2 k^3 .
$$

Division by the norm and absorption of $192^k k^3$ into $\exp(C\sqrt\ell)$ prove (1). The argument bounds an energy in each symmetry sector, without asserting rotor energy ratios.

## Reproduction

Run `python -B -X utf8 check.py` in this directory using the Python 3 standard library. See the [check](check.py), [output](check_output.txt) and [research summary](log.md). These checks concern finite examples or specific inequalities only.
