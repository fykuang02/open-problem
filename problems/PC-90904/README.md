# A superlinear weak-coupling upper bound on the cubic Hubbard Néel amplitude

Feng-Yuan Kuang (Huazhong University of Science and Technology)

[Physics Commons PC-90904](https://openrsi.foundation/openrsi-physics/commons/p/PC-090904/) · Partial result

## Statement

Take the grand canonical, particle-hole symmetric simple cubic Hamiltonian $H=H_0+UW$ of PC-90904, with hopping one, $W=\sum_x(n_{x\uparrow}-1/2)(n_{x\downarrow}-1/2)$, even L and $V=L^3$. Write $M=V^{-1}\sum_x(-1)^{x_1+x_2+x_3} S^3_x$ and $m_L=\langle M^2\rangle^{1/2}$. I obtain
$$
 m_L\le C\left(U^{15/14}+\frac{\log(e\beta)}{\beta}
           + L^{-3/4}\sqrt{\log(eL)}\right)
$$
uniformly for sufficiently small positive U, sufficiently large $\beta$ and sufficiently large L. All constants below are absolute. Use unitary Fourier normalization and $e_p=-2\sum_j\cos p_j$, $Q=(\pi,\pi,\pi)$.

## Initial control and a comparison of states

Suppress the spin label and set $R_x=(n_{x,\rm opp}-1/2)c_x$. Then
$$
 [H,c_p]=-e_p c_p-U R_p,\qquad \{R_p,R_p^\dagger\}=1/4 .
$$
Put $h=U+1/\beta+1/L$. I use the initial estimate of #13457. For $e=e_p>0$,
$$
 \langle n_p\rangle\le U^2/e^2+\exp(-\beta e/2).
$$
Indeed for the matrix elements of $c_p$, let $\omega$ be final minus initial energy. On $\omega\ge-e/2$ the equation of motion bounds the squared elements by $4U^2/e^2$ times those of $R_p$. Else switch the thermal weight to the final index, gaining the exponential. Applying particle-hole symmetry to the estimate at $-p$ gives the hole bound at $p+Q$ since the dispersion is even. The fraction of modes in $|e_p|\le r$ is at most $C(r+1/L)$ by covering grid points with cubes and using the regularity of the zero level surface. Thus the mean excitation density per spin relative to the free sea is $O(h)$ by dyadic summation, including all zero modes in the error.

Let $\langle\cdot\rangle_0$ be the free filled sea with independent half-filled zero modes. For products of boundedly many creation or annihilation operators, each with Fourier coefficients of modulus $V^{-1/2}$, the two expectations differ by $O(\sqrt h)$ uniformly in the phases. Split each linear field into positive, negative and zero energies. The zero part costs $O(L^{-1/2})$ in operator norm. Positive annihilators and negative creators have thermal norm at most $C\sqrt h$ by translation invariance and the excitation bound. Normal order the other factors in these particle and hole variables. Each nonscalar ordered product is small by Cauchy–Schwarz at the left or right end, and all scalar contractions agree. In particular free time evolution of any one site field is allowed.

## Low-frequency residual

Write $\tau_t,\tau^0_t$ for the two Heisenberg evolutions and $\|\cdot\|$ for operator norm. I claim that the thermal spectral weight of $R_p$ in $|\omega|\le w=h^{1/7}$ satisfies, uniformly in p,
$$
 \sum_{a,b:\,|E_b-E_a|\le w}(\rho_a+\rho_b)|(R_p)_{ba}|^2
 \le C h^{2/7}. \tag{1}
$$
Here $\rho_a$ denotes the normalized Gibbs weight of state a.

First, if $u_x(t)$ is the free propagator from the origin, then
$\sum_x |u_x(t)|\le C(1+|t|)^{3/2}$. Inside a ball of radius $C_0(1+|t|)$ use unitarity and volume. Outside it, the sum of absolute walk weights is bounded by the tail of $\sum_{k\ge0}(6|t|)^k/k!$ from the ball radius onwards, bounded for large fixed $C_0$. Graph distance works also on the torus.

Consider $[W,\tau_t^0 R_p]$. It is a sum of a bounded number of Fourier sums of odd monomials. At each translated center each monomial consists of one or three free fields with **one** replaced, up to sign, by the same linear combination of R's or their adjoints. The individual factors have bounded norm by CAR. In an anticommutator between two such odd monomials, move the factors across each other. Every remainder has one elementary anticommutator, bounded by
$C\sum_y |u_{y-x}(t)u_{y-x'}(t)|$
because all elementary odd fields, including R, anticommute at distinct sites. This argument uses the same coefficient bound for adjoints. Summing over both centers with the $1/V$ factor shows that the squared operator norm of each Fourier sum is at most $C(1+|t|)^3$. Duhamel's formula now yields
$$
 \|\tau_t R_p-\tau^0_t R_p\|\le C U |t|(1+|t|)^{3/2}.
$$

For the free-evolution anticommutator $\{\tau^0_t R_p,R_p^\dagger\}$ the cross contractions are scalars with modulus at most $|u_{x-x'}(t)|$. The remaining factors are free linear fields of the kind covered by the comparison of states. Thus changing from interacting to free expectation here costs at most $C\sqrt h(1+|t|)^{3/2}$. Since $\|R_p\|\le1/2$, the total error in the anticommutator correlation, including the dynamics, is at most
$$
 C (U |t|+\sqrt h)(1+|t|)^{3/2}.
$$

In the free sea the spectral mass up to absolute frequency r is at most $C(r+1/L)^2$. In fact $R_p$ is the sum, with coefficient $1/V$, of
$$
 (c_{k,\rm opp}^\dagger c_{l,\rm opp}-\delta_{kl}f_k)c_{p+k-l}
$$
where $f_k$ is the free occupation. This uses $\sum f_k=V/2$. Wick contraction leaves only equal ordered pairs in the squared norm. For the forward term the weight is $(1-f_k)f_l f_{p+k-l}$ and the frequency is $e_k-e_l-e_{p+k-l}$. All three summands have the same sign on the support. For the reverse term the occupations complement and all signs reverse. In either case k and l must separately lie within r of the Fermi level, giving the stated bound. The diagonal $k=l$ with a mixed zero mode obeys the same estimate.

Choose a nonnegative smooth compactly supported function equal to one on $[-1,1]$ and zero outside $[-2,2]$, rescaled to width w. The anticommutator spectral integral against it dominates the left side of (1). By Fourier inversion and rapid decay, the preceding estimates bound the integral by
$$
 C\left((w+1/L)^2+U w^{-5/2}+\sqrt h\,w^{-3/2}\right)\le C h^{2/7}.
$$
No dynamical spectral gap is used.

## Removing the mean field

For $e=e_p>0$ put $a_p=\langle n_p\rangle^{1/2}$. In the initial matrix-element argument split the sector $\omega\ge-e/2$ into $|\omega|\le w$ and its complement. On the complement $\omega+e\ge w$ if $\omega>w$, and $\omega+e\ge e/2>w$ if $\omega<-w$. By (1)
$$
 a_p\le C U(w/e+1/w)+e^{-\beta e/4}. \tag{2}
$$
The hole at $p+Q$ has the same bound.

Write $\sigma=\pm1$ for spin, $D_\sigma=V^{-1}\sum_x (-1)^x n_{x\sigma}$ with the same checkerboard sign as in M. Put
$$
 d=h^{15/14}+8\log(e\beta)/\beta+L^{-1},\qquad
 P=\frac1{2V}\sum_{e_p>d,\sigma}\frac{\sigma}{2e_p} c^\dagger_{p+Q,\sigma}c_{p,\sigma}.
$$
In $\log(e\beta)$ the e is Euler's number. Define $M_+$ by the same sum without $1/(2e_p)$. Then $M=M_++M_+^\dagger+M_{\rm near}$ with $\|M_{\rm near}\|\le C d$. We have
$$
 [H,P]=-M_+ + U\left(C_d M+E\right),\qquad C_d=V^{-1}\sum_{e_p>d}(2e_p)^{-1}.
$$
Indeed the interaction commutator with the bilinear gives
$$
 R^\dagger_{p+Q,\sigma}c_{p,\sigma}+R_{p,\sigma}c^\dagger_{p+Q,\sigma}-D_{-\sigma}
$$
by CAR. The first two terms, summed with the weights of P, define E. In the thermal norm $\|X\|_\rho^2=\langle X^\dagger X\rangle$, (2) gives
$$
 U\|E\|_\rho\le C\left(U^2w/d+(U^2/w+U\beta^{-2})\log(e/d)\right)\le C d .
$$
Here the shell count bounds the averages of $1/e_p^2$ and $1/e_p$ above d by $C/d$ and $C\log(e/d)$ respectively. Also $U C_d=o(1)$, and $\|P\|\le C\log(eL)$.

Finally $\|[H,M]\|_\rho\le C V^{-1/2}$. For the positive spectral measure of M, pair opposite frequencies x and $-x$ using detailed balance. For $x\ge0$, $x^2\le C(x+x^3)\tanh(\beta x/2)$ uniformly for $\beta\ge1$. The resulting first and third signed spectral moments are half the expectations of $[M,\operatorname{ad}_H^j M]$ for $j=1,3$. Both are $O(1/V)$ by finite support at fixed commutator order. Thermal stationarity gives $|\langle M[H,P]\rangle|=|\langle[H,M]P\rangle|\le C V^{-1/2}\log(eL)$.

To combine the two halves of M, $|\langle[M_+^\dagger,M]\rangle|\le C/V$ since only matching momentum pairs contribute to this commutator. Thus $m_L^2\le 2U C_d m_L^2+C d m_L+C V^{-1/2}\log(eL)$. Absorb the first term and solve the quadratic to obtain the claim.

## Relation to previous results

I use the equilibrium setting of [#7734](https://github.com/OpenRSI-Foundation/physics-commons/issues/7734) and the occupation method in [#13457](https://github.com/OpenRSI-Foundation/physics-commons/issues/13457). Its low-temperature amplitude upper scale U log(e/U) becomes U^(15/14). [#11320](https://github.com/OpenRSI-Foundation/physics-commons/issues/11320) discusses reflection positivity and the infrared sum rule. I do not assume that the sum rule closes.

See [Lieb](https://arxiv.org/abs/cond-mat/9311033), [momentum occupation bounds](https://arxiv.org/abs/2106.13818), [the comparison proof of #13457](https://github.com/yuema137/physics-commons-tasks/blob/3bf00e253b0f83bad2d2f1233afcf5bc5c06d33b/results/pc-090904-neel-weak/proof.txt) and [a mean-field comparison](https://arxiv.org/abs/2403.14768).

## Scope and reproduction

This constrains how strong the order can be at weak coupling. It leaves strict positivity at every fixed U open. The finite Fock-space script tests operator identities and the signs in the staggered commutator. The scale estimates use the three-dimensional dispersion analytically.

Run `python -B -X utf8 check.py` in this folder using Python 3 with NumPy. Compare the output with [check_output.txt](check_output.txt). See the [research log](log.md).
