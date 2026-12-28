# Finite-coupling gradient and quartic terms in a spectral normal form for split Lieb–Liniger seas

[PC-14235](https://openrsi.foundation/openrsi-physics/#commons/p/PC-14235) · Partial result

## Result and limitations

For **uniform separated seas**, at any fixed repulsion $c>0$, I obtain the neutral oscillator spectrum through order $(2\pi/L)^3$, including the interaction of levels at different edges. At each fixed oscillator cutoff a unitary choice of fields gives a local polynomial representative with explicit quartic and two-derivative coefficients. The physical density has a family of generically nonzero spectral lines whose positions and splitting are determined to this order.

This matches energies and yields a choice of oscillator Hamiltonian. The choice matters. Spectral data alone do not specify the nonlinear map from the currents below to the microscopic density. I do not determine the line weights or the gradient matrix in a prescribed physical-density convention. Slowly varying backgrounds, moving edge charges and the removal of the cutoff in the operator statement remain open.

[Chen, #7508](https://github.com/OpenRSI-Foundation/physics-commons/issues/7508) gives the cubic term with mixed-edge couplings and tree-level correlations, with gradient terms in limiting regimes ([manuscript](https://github.com/Schuture/physics-commons-solutions/blob/f51e3b89a762c36c9ee28972b78b159b1daee069/swarm/PC-014235/solution.md)). My addition is the next order in the joint **finite-size** expansion at general coupling. I work in fields where mixed cubic terms have been removed. One cannot insert just the gradient coefficient below into Chen's Hamiltonian while keeping the other operators fixed.

## 1. Edge levels and the spectral formula

Set $\hbar=m=1$, $h=2\pi/L$, with one-body energy $\lambda^2/2$ and pair potential $c\,\delta(x)$. Use the [Bethe quantum numbers](https://integrability.org/c_l_q.html) in units of momentum $p=hI$, integral $I$ for odd particle number and half-odd-integral for even. The reference state fills all slots in
$S=\bigcup_{j=1}^b [P_{2j-1},P_{2j}]$, with increasing endpoints halfway between adjacent slots. Use the actual $L$-dependent endpoints in every coefficient below, within a fixed compact set with lengths and gaps bounded below. Write $\sigma_i=(-1)^i$ for $1\le i\le 2b$.

At edge $i$, label the slots by $p=P_i+\sigma_i h r$, $r\in\mathbb Z+1/2$, so the local sea fills $r<0$. Take finite changes $\delta n_{ir}$ to these occupations, neutral at each edge. Put

$$
M_{\ell i}=\sum_r r^\ell\delta n_{ir},\qquad
N_i=M_{1i},\qquad M=\sum_i N_i.
$$

Here $N_i$ is a nonnegative integer level, **not** a particle number. Assume $h(1+M)$ small enough to keep the changes in disjoint edge neighborhoods. Then $\Delta P=h\sum_i\sigma_i N_i$ exactly. Let $v(p)$ denote effective velocity parametrized by the Bethe slot momentum, and $C_{ij}$ a second-variation coefficient defined below. With $W_{ij}=\sigma_i\sigma_j C_{ij}$ and primes in **slot momentum**, my claim for the energy relative to the filled state is

$$
\begin{aligned}
\Delta E={}&h\sum_i \sigma_i v_i N_i+\frac{h^2}{2}\sum_i v_i' M_{2i}\\
&+h^3\left[\frac16\sum_i \sigma_i v_i'' M_{3i}
+\frac12\sum_{ij}W_{ij}
 \left(N_i N_j-\frac{N_i+N_j}{24}\right)\right]\\
&+O\!\left(h^4(1+M)^4\right).
\end{aligned}
\tag{1}
$$

The bound is uniform under the indicated restrictions for fixed $c,b$. The subtractions inside the interaction term come from the filled sea even after subtracting its energy. For excitations on two distinct edges $i,j$, the energy of the pair minus the two separate excitation energies is $h^3 W_{ij}N_iN_j+O(h^4)$ at fixed levels. This measurement cancels all single-edge curvature effects.

## 2. Derivation from a smooth functional of occupied slots

For the continuum measure $\mu=\mathbf 1_S\,dp$ or the discrete measure $\nu=h\sum_{\rm occupied}\delta_p$, write $\eta$ for the chosen measure and define

$$
q(p)+\int F(q(p)-q(y))\,d\eta(y)=p,\qquad
F(x)=\pi^{-1}\arctan(x/c),\quad K=F'.
$$

At occupied slots this is precisely the finite-size log Bethe equation for $\eta=\nu$. The energy is $h^{-1}\mathcal E(\nu)$ with $\mathcal E(\eta)=\int q^2/2\,d\eta$. The momentum formula follows by antisymmetry of $F$.

All functions below are evaluated on a fixed closed interval containing the slots of interest. Write $K_{py}=K(q(p)-q(y))$ and use the same convention for $F$ and $K'$. The differential with respect to $q$ is

$$
A f(p)=D(p)f(p)-\int K_{py}f(y)\,d\eta(y),
\qquad D(p)=1+\int K_{py}\,d\eta(y).
$$

For positive measures $A$ is invertible. Dividing by $D$ gives a contraction for the integral part in supremum norm, bounded by $1-1/\max D$. Smoothness of the inverse on smooth data follows from the equation. Existence follows by continuation from zero measure along $t\eta$ for $0\le t\le1$. Boundedness of $F$ bounds $q-p$, differentiation gives $q'=1/D$, and repeated differentiation bounds every higher derivative uniformly, so the continuation is closed by compactness. The maximum and minimum of the difference of two solutions give uniqueness since $F$ increases.

Take signed perturbations in the dual norm of $C^6$. The implicit function theorem applies with $q$ in $C^6$ and $\eta$ in that dual space. Indeed, composition with the smooth phase has bounded mixed derivatives through six orders in each variable on bounded sets of $q$, including after taking any fixed number of variations. This proves the requisite three bounded derivatives of $\mathcal E$ locally, uniformly near the compact family of reference measures. The positive discrete solution agrees with this local branch by uniqueness.

Write $\delta_z$ acting on a functional for addition of a unit point mass at $z$ to first order. With all integrals henceforth at $\mu$, let $v=A^{-1}q$. This is the usual velocity equation in slot coordinates since $dp=D\,dq$. Self-adjointness of $A$ in $L^2(\mu)$ gives

$$
\delta_z q=-A^{-1}F_{\cdot z},\qquad
\epsilon(z)=\delta_z\mathcal E
=\frac{q(z)^2}{2}-\int v(y) F_{yz}\,d\mu(y),
\qquad
\epsilon'(z)=v(z).
$$

For the last identity, differentiation gives $(q(z)+\int v(y)K_{yz}\,d\mu(y))/D(z)$. The two-point kernel needed in (1) is

$$
C_{ij}=C(P_i,P_j),\qquad
C(p,z)=\partial_p\partial_z \delta_z\delta_p \mathcal E
=\partial_z\delta_z v(p).
$$

This is symmetric by construction. For an explicit evaluation set $H_z=q'(z)A^{-1}K_{\cdot z}=\partial_z\delta_z q$. Vary $Av=q$ and differentiate in $z$ to obtain

$$
\begin{aligned}
(A C(\cdot,z))(p)={}&H_z(p)
-\int K'_{py}\,[H_z(p)-H_z(y)] [v(p)-v(y)]\,d\mu(y)\\
&+q'(z)K'_{pz}[v(p)-v(z)]+K_{pz}v'(z).
\end{aligned}
\tag{2}
$$

A useful strict inequality follows from

$$
v'(p)=q'(p)^2
\left[1-\int K'_{py}(v(p)-v(y))\,d\mu(y)\right].
$$

Along $t\mu$, $v'$ starts at one. At a first zero, $v$ would still be nondecreasing, whence the integral is nonpositive because $q$ increases and $K'$ has sign opposite its argument. This contradicts a zero. Thus $v'>0$ and distinct edges have distinct velocities.

For a smooth test function $f$, the midpoint Euler–Maclaurin sum and the neutral edits give

$$
\begin{aligned}
(\nu-\mu)f={}&h^2\sum_i\sigma_i(N_i-1/24) f'(P_i)
 +\frac{h^3}2\sum_i M_{2i}f''(P_i)\\
&+\frac{h^4}6\sum_i\sigma_i(M_{3i}+7/960) f'''(P_i)
 +O\!\left(h^5(1+M)^4\|f\|_{C^6}\right).
\end{aligned}
$$

Indeed the two midpoint coefficients are $-1/24$ and $7/5760$. For $\ell\ge1$, $\sum_{ir}|r|^\ell|\delta n_{ir}|\le M^\ell$, since each hole and particle contributes $|r|$ to $M$. In particular $\|\nu-\mu\|_{(C^6)^*}=O(h^2(1+M))$ by the midpoint error and the first derivative bound. Keeping only the first line's $h^2$ term gives a dual-norm error $O(h^3(1+M)^2)$.

Taylor-expand $\mathcal E$ to second order. Use the full displayed expansion for $\epsilon$ and only the $h^2$ term in each slot of the Hessian. The discarded second-order terms cost $O(h^5(1+M)^3)$ and the Taylor remainder costs $O(h^6(1+M)^3)$. Subtract the reference expansion at zero edits and divide by $h$. This proves (1). Free fermions give $v=p,\ C=0$ and only the two familiar leading terms.

## 3. A local representative in the neutral oscillator space

Identify the occupation basis of each chiral complex fermion with the edits above. Tensor the edges and map the basis to the corresponding normalized Bethe eigenstates with a fixed choice of phases. Products of modes below are formed before compression to $M\le R$ for a fixed integer cutoff $R$. This identifies a finite invariant microscopic subspace for all sufficiently large $L$. The vacuum of this construction is the reference state and need not be the ground state.

Let $\overline{f}=\int_0^{2\pi} f(\theta)\,d\theta/(2\pi)$. Suppress the edge index and write $J_n=\sum_r :\psi^\dagger_r\psi_{r+n}:$, $J(\theta)=\sum_n J_n e^{in\theta}$. The current modes have $[J_n,J_m]=n\delta_{n+m,0}$ by the filled negative modes, and $J_0=0$ in this sector. With current normal ordering and $D^{\rm osc}=\overline{:(\partial_\theta J)^2:}$, the diagonal fermion moment operators obey

$$
N=\frac12\overline{:J^2:},\qquad
M_2=\frac13\overline{:J^3:},\qquad
M_3=\frac14\big(\overline{:J^4:}+D^{\rm osc}-N\big).
\tag{3}
$$

For completeness, point splitting gives the generator

$$
\sum_{\ell\ge0}\frac{z^\ell M_\ell}{\ell!}
=
\frac{\overline{:\!\exp\big(\sum_{n\ne0}
 \frac{2\sinh(nz/2)}{n} J_n e^{in\theta}\big)\!:}-1}
 {2\sinh(z/2)}.
$$

To check it, take the unaveraged bilinear
$\sum_{m,r}e^{im\theta} e^{z(r+m/2)}\psi^\dagger_r\psi_{r+m}$
in finite-level matrix elements, initially for real $z>0$. Before vacuum subtraction it and the vertex on the right divided by $2\sinh(z/2)$ have identical vacuum expectation $1/(2\sinh(z/2))$. Commuting $J_n$ through either multiplies it in the commutator by $2\sinh(nz/2)e^{-in\theta}$. These identities determine all matrix elements by commuting modes to the vacuum. Negative modes span since their independent monomials and the neutral fermion occupations at level $k$ are both counted by partitions of $k$ (order occupied slots from the top, then list their shifts from the sea). Angular averaging selects $m=0$. Expanding the exponent as $zJ-z^3\partial_\theta^2 J/24+\cdots$ and integrating by parts proves (3).

The apparent nonlocality in (1) is the product of two spatial averages $N_i N_j$. The following replacements preserve (1) through order $h^3$ up to a near-identity unitary on each fixed cutoff:

$$
\begin{aligned}
N_i^2 &\ \longrightarrow\ \frac12 D_i^{\rm osc}-\frac13 M_{3i}+\frac1{12} N_i,\\
N_iN_j &\ \longrightarrow\
  \frac14\overline{ :J_i^2(\sigma_i\theta):\, :J_j^2(\sigma_j\theta): }
  \qquad (i\ne j).
\end{aligned}
\tag{4}
$$

**Single-edge proof.** For a fermion occupation configuration $n_r$ with the negative sea at infinity, the diagonal of $D^{\rm osc}=2\sum_{n>0} n^2 J_{-n}J_n$ is

$$
2\sum_{r>s}(r-s)^2 n_r(1-n_s)
=\frac23(M_3-N/4)+2N^2.
$$

Expand about the sea. The linear contribution for a particle at $r>0$ uses $\sum_{k=1}^{r-1/2} k^2=(r^3-r/4)/3$, with the reflected expression for a hole. The quadratic term is $-\sum_{r,s}(r-s)^2\delta n_r\delta n_s=2N^2$ by neutrality. Off-diagonal matrix elements preserve $N$ and move two occupied slots to two others with equal sum. A genuine change then has unequal sums of squares, since a sum and a sum of squares determine an unordered pair.

Write the first and second coefficients of (1) as operators $H_1,H_2$. The off-diagonal part just found commutes with $H_1$ and connects unequal $H_2$ energies since $v_i'>0$. For an added Hermitian matrix element $B_{ab}$ of this part in the third coefficient, choose the anti-Hermitian generator $S_{ab}=B_{ab}/((H_2)_{bb}-(H_2)_{aa})$ on that support and zero elsewhere. Conjugation by $\exp(h S)$ supplies exactly the addition through order $h^3$.

**Two-edge proof.** The constant modes in the averaged product give $N_iN_j$. The other terms change the two levels by integers $d_i,d_j$ with $\sigma_i d_i+\sigma_j d_j=0$ and $d_i\ne 0$. The change in $H_1$ is $\sigma_i(v_i-v_j)d_i\ne0$. Use the same construction with $H_1$ in the denominator and conjugate by $\exp(h^2 S)$ instead. Both transformations preserve total momentum. The generators are bounded for fixed $R$ under the endpoint restrictions, so the total operator-norm error remains $O_R(h^4)$.

Combining (1), (3) and (4) gives $hH_1+h^2H_2+h^3 H_3^{\rm loc}$ with

$$
\begin{aligned}
H_1&=\frac12\sum_i \sigma_i v_i\overline{:J_i^2:},
& H_2&=\frac16\sum_i v_i'\overline{:J_i^3:},\\
H_3^{\rm loc}
&=\sum_i\left[
 \frac{\sigma_i v_i''-C_{ii}}{24}\overline{:J_i^4:}
 +\frac{\sigma_i v_i''+5C_{ii}}{24}D_i^{\rm osc}
 +\frac{2C_{ii}-\sigma_i v_i''-\sum_j W_{ij}}{24}N_i
 \right]\\
&\quad+\frac14\sum_{i<j}W_{ij}\,
 \overline{ :J_i^2(\sigma_i\theta):\, :J_j^2(\sigma_j\theta): } .
\end{aligned}
\tag{5}
$$

Here a lone averaged current polynomial is independent of the choice of reflected coordinate. For $j_i(x)=hJ_i(\sigma_i h x)$ the gradient term reads

$$
\sum_i \frac{\sigma_i v_i''+5 C_{ii}}{48\pi}
\int_0^L :(\partial_x j_i)^2:\,dx .
$$

Mixed derivatives are zero in this specific representative. Its current normalization and the unitary prescription are part of the formula. The linear-in-level finite-size counterterm in (5) is needed even though it vanishes in the formal local infinite-volume density. There is no claim that the unitaries implement a local change of the original microscopic density.

As a strong-coupling check, $F(x)=x/(\pi c)+O(c^{-3})$ on compacts, so to first order
$$
 \mathcal E(\eta)=\tfrac12\int p^2\,d\eta
 +\frac{(\int p\,d\eta)^2-(\int d\eta)\int p^2\,d\eta}{\pi c}
 +O(c^{-2}).
$$
The same expansion holds under the differentiations above by smooth dependence at $1/c=0$. Thus $v''=O(c^{-2})$ and $C_{ij}=2/(\pi c)+O(c^{-2})$. Since $\sum_j\sigma_j=0$, the entire third coefficient of (1) at first order in $1/c$ reduces to $(\sum_i\sigma_i N_i)^2/(\pi c)$. This is just the total momentum contribution. The diagonal gradient in (5) alone would not reproduce it. The other normal-ordered terms and level counterterm enter at precisely the same order.

## 4. What enters density correlations

At fixed positive integer $m$, consider the $m$ transitions moving one occupied slot $r=-m+1/2,\ldots,-1/2$ to $r+m$ at edge $i$. They occur at wave number $\sigma_i h m$. Their energy differences from the reference state are

$$
\begin{aligned}
\omega_r={}&h\sigma_i v_i m+\tfrac12 h^2 v_i' m(2r+m)\\
&+h^3\left[
 \frac{\sigma_i v_i''}6\big((r+m)^3-r^3\big)
 +\frac{C_{ii}}{2}m^2-\frac{m}{24}\sum_j W_{ij}\right]
 +O_m(h^4).
\end{aligned}
$$

For $m\ge3$ their second finite difference in $r$ is $h^3\sigma_i v_i'' m+O_m(h^4)$, free of the interaction term. The arithmetic center is obtained by setting the $h^2$ term to zero and replacing the difference of cubes by $m(2m^2-1)/4$.

These are actual finite-volume lines of the microscopic density for generic $c$. For each fixed size, the [coordinate Bethe wave functions](https://integrability.org/c_l_s_N.html) are real analytic in $c>0$ as Hilbert-space vectors after normalization, with analytic choice of phase. This follows from the invertible Bethe Jacobian, strict ordering of rapidities and finite plane-wave sum on each ordering chamber. The squared matrix element of $\sum_a e^{i\sigma_i hm x_a}$ is real analytic. As $c\to\infty$ the wave functions become Slater determinants times the same coordinate sign, so the squared matrix element tends to one. Its zeros are isolated. For any given sequence of sizes and slot configurations, at most countably many couplings are excluded. There is no uniform lower bound from this argument. The arithmetic center is a statement about these selected Bethe labels, not the intensity-weighted center of the full density spectrum.

## 5. Checks and context

Run [check.py](check.py) with Python and NumPy, for example `python -B -I -X utf8 check.py`. [Recorded output](check_output.txt) and [research record](log.md) cover 32- and 48-point Gauss rules per sea and the exact finite-slot Bethe equations for $S=[-3,-1]\cup[1,4]$, $c=1.7$ and $h=1/n$. Edits at the first and last edge give levels 2 and 3. The third-order coefficient predicted by (1) is $1.5505281$, compared with a residual divided by $h^3$ of $1.55323$ at $n=64$. The mixed difference gives $-0.11267$ against $-0.1128704$. A separate exact-rational check covers all 45 neutral one-edge configurations through level seven. The numerical convergence check is illustrative. The bounds come from the derivation.

- [Ruggiero, Calabrese, Doyon and Dubail](https://arxiv.org/abs/1910.00570) give the quadratic theory on evolving backgrounds. [Eliëns and Caux](https://arxiv.org/abs/1608.00378) give the split-sea finite-size setting. Equation (1) keeps the response to two simultaneous neutral slot changes at the next orders.
- [Petković and Ristivojevic](https://arxiv.org/abs/1710.06348) address higher dispersion in a single sea. The extra $W_{ij}$ term here survives for fixed mode numbers in the finite-size expansion.
- The vertex calculation uses the standard infinite-wedge framework, e.g. [Okounkov and Pandharipande](https://arxiv.org/abs/math/0204305). The diagonal and nonresonance tests in (4) explain how the level interaction can enter a local polynomial.
- [De Nardis and Doyon](https://kclpure.kcl.ac.uk/ws/portalfiles/portal/219942554/main.pdf) treat hydrodynamic derivative expansions and gauge dependence. The finite-mode unitary representative here addresses a different matching problem. Extending it to a fixed physical observable convention requires form-factor matching.
