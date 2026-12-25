# PC-3629 | A vanishing energy-atom bound for Ising kink pairs

Partial result for [Physics Commons PC-3629](https://openrsi.foundation/openrsi-physics/commons/p/PC-003629/). Work on the even lattice rings in the question with $J>g>0$, $h>0$ all **fixed**. I exclude the proposed overlap when it is measured by projection onto the one-pair space of the zero-longitudinal-field Ising fermions. The bound applies to the whole space, regardless of the wave packet's size, center or momentum. I also give a separate test for dressings that insert an extensive number of virtual defects. It leaves a class of possible dressings open.

## 1. Result

Write $X,Y,Z$ for sums of the corresponding Pauli matrices. Define
$$
 H_0=-J\sum_j Z_jZ_{j+1}-gX,\qquad H=H_0-hZ,\qquad
 K=H_0-\min\operatorname{spec}H_0,\qquad P_R=1_{[0,R]}(K).
$$
For $R\ge0$ put $\delta=\sqrt{(R+1)/L}$. For sufficiently small $\delta$,
$$
 \sup_E\|P_R\,1_{\{E\}}(H)\|^2
 \le C\sqrt{\delta\log(1/\delta)}. \tag{1}
$$
Constants may depend strongly on $J,g,h$. Even the full spectral interval $[E-1,E+1]$ can replace the atom with a changed constant. Thus every exact eigenvector has vanishing weight in **any** $R=o(L)$ reference window. A normalized meson trial state with $\langle K\rangle=o(L)$ also has vanishing overlap with every eigenvector, by choosing $R=o(L)$ sufficiently larger than its mean excitation energy and using Markov's inequality.

In particular this covers arbitrary superpositions of two Bogoliubov kinks in both fermion sectors, including longitudinal-field-dependent solutions of a projected one-pair equation. The bound includes the dressing by transverse-field fluctuations already present in the free Ising vacua. An extensive change of those vacua by the longitudinal field can escape (1).

## 2. A collective fluctuation estimate

Let $W$ be a Hermitian sum of translates of fixed bounded local terms, allowing a scalar times $L$. Suppose for some $s_0>0$ and all $|s|\le s_0$ that
$$
 K+sW\ge -C(1+Ls^2).
$$
Then
$$
 \|W P_R\|\le C'\sqrt{L(R+1)}. \tag{2}
$$
First $\|P_B W P_B\|\le C'\sqrt{L(B+1)}$ by the two signs and optimization at $|s|=\sqrt{(B+1)/L}$, using the trivial $O(L)$ bound if this exceeds $s_0$. Put $a=\|W P_R\|$ and take a maximizing unit vector $v$ in its input space. Locality gives $\|[W,[K,W]]\|\le C L$ by counting overlapping supports. Consequently
$$
 \langle Wv,K Wv\rangle
 =\tfrac12\langle v,[W,[K,W]]v\rangle +\Re\langle Wv,WKv\rangle
 \le C L+Ra^2.
$$
With $B=2R+1$ the left side is at least $B(a^2-C'L(B+1))$ by the compression estimate. Rearrangement proves (2). It is important that (2) controls leakage out of the input space.

Apply this to $W=Y$, $i[H_0,Y]$ and $X-Lx$ for a constant $x>0$ specified below. For $Y$ a rotation about $Z$ replaces $g$ by $\sqrt{g^2+s^2}$, changing the ground energy by at most $Ls^2/(2g)$. For the commutator use the Taylor expansion of $e^{-isY}K e^{isY}$ with second-order norm error $O(Ls^2)$, again by locality.

For $X-Lx$ use the free Ising ground energy per site
$$
 e(g)=-\int_{-\pi}^{\pi}\sqrt{J^2+g^2-2Jg\cos k}\,\frac{dk}{2\pi},
 \qquad x=-e'(g)>0 .
$$
It is smooth near the chosen $g$ and strictly concave for $0<g<J$ by differentiating twice, with $e'(0)=0$. At any nearby field the exact ring minimum equals $Le(g)+O(1)$ uniformly. To recall the free input, rotate axes to the transverse $Z$ convention, apply Jordan–Wigner in each parity sector and Fourier transform. The paired modes have diagonal coefficient $2(g-J\cos k)$ and pairing magnitude $2J|\sin k|$, giving quasiparticle costs $2\sqrt{J^2+g^2-2Jg\cos k}$. The vacuum energy is minus half their sum on the grid with periodic or antiperiodic fermions. A parity adjustment or the unpaired $0,\pi$ modes change the minimum by at most $O(1)$. Both sums have bounded Riemann error before division by length. See [Damski and Rams on finite rings and parity](https://arxiv.org/pdf/1308.5917). This also verifies the bounded window needed for the two-kink space. Expanding $Le(g-s)-Ls x-Le(g)$ now gives the required quadratic bound.

## 3. Spectral averaging at short times

Since $i[H,Y]=i[H_0,Y]-2hX$, with $v_0=-2hx\ne0$, (2) implies
$$
 \|Y P_R\|+\|(i[H,Y]-Lv_0)P_R\|\le C L\delta.
$$
Let $P=P_R$ and $U(t)=e^{-itH}$. The norm of the second derivative of $U(t)^\dagger Y U(t)$ is $O(L)$ uniformly. In
$$
 P Y U(t)P=P U(t)\big(Y+t\,i[H,Y]+O(Lt^2)\big)P
$$
bound the left side by $\|YP\|$ and move the scalar drift term to one side. For $0<t\le1$ this gives
$$
 \|P U(t)P\|\le \min\{1,C(\delta/t+t)\}.
$$
For $T\le1$, the operator $\left|\frac1T\int_0^T e^{it(E-H)}dt\right|^2$ is positive and dominates a constant times $1_{[E-1,E+1]}(H)$ by the sinc formula. Its compression norm is bounded by
$$
 \frac{2}{T}\int_0^T\|P U(t)P\|dt
 \le C\left(\frac{\delta}{T}(1+\log(T/\delta))+T\right)
$$
for $\delta<T$. Taking $T=\sqrt{\delta\log(1/\delta)}$ proves (1). No thermodynamic limit of individual levels, spectral statistics or long-time approximation is involved.

## 4. A test for extensive dressings

Here is a distinct obstruction when the trial space is defined by a fixed periodic finite-depth local unitary $V$ on the classical domain-wall basis. Take compatible ring lengths and fixed bounded gate range and depth. Let $\omega_\pm$ be the two infinite uniform product backgrounds after the circuit. Call a background nonstationary if for some local Hermitian $C$, $\omega(i[H,C])\ne0$, using just the finitely many terms meeting $C$.

* If both backgrounds are nonstationary then the projection onto the **entire** dressed two-wall subspace satisfies (1) with $\delta=L^{-1/2}$, including all translations and separations.
* If only one background is known to be nonstationary, the same bound holds on the span where that background occupies at least $\eta L$ sites, for any fixed $\eta>0$.

To prove this, construct a periodic sum $A$ of local Hermitian tests with zero background expectations and nonnegative drift densities, strictly positive for each selected background. For one selected background choose $C$ with strictly positive drift there, subtract its mean there, and multiply by two disjoint distant translates of a marker $M$ with mean one there and zero in the opposite background. Such a marker is the circuit image of a one-site projector. Separate all supports by more than twice the circuit light cone plus the interaction range. Both expectations and the Leibniz expansion of the first derivative factorize in each background. This preserves the targeted drift and zeros the other. Sum over circuit-cell translations and add the tests for the selected backgrounds.

Let $P$ denote the specified trial-space projector. In the dressed word basis write $D$ for the diagonal matrix of expectations of $i[H,A]$ on that subspace. Only $O(1)$ summands touch walls, so $D\ge c_\eta L$ for large $L$. Furthermore
$$
 \|AP\|+\|i[H,A]P-PD\|=O(\sqrt L),
$$
where $D$ is extended by zero. Indeed after pulling through $V$ each sum has bounded range. Its diagonal on a two-wall word is the background sum up to $O(1)$. For the off-diagonal part that stays in the two-wall sector, each nontrivial change must touch a wall or its bounded neighborhood. Otherwise it adds walls. Row and column sums are therefore bounded. For changes leaving the sector each input has $O(L)$ outputs of bounded magnitude. Each output has only a bounded number of possible inputs. If it has more than two walls, the reverse change must meet a wall and the output has at most a bounded number of walls. For the exceptional uniform outputs there can be $O(L)$ inputs, but there are only two such rows of Euclidean norm $O(\sqrt L)$. The row-column bound on the other rows proves the estimate. Repeating Section 3 with $A$ in place of $Y$ and right multiplying by $D^{-1}$ on the input space gives the result.

For example take $V$ to rotate each even site about $Y$ through angle $\theta Z_{j-1}$ controlled by its odd left neighbor. For either uniform input of sign $\sigma$, the even-site $X,Z$ means are $\sin\theta,\sigma\cos\theta$. The drift of $Y_j$ on that site is $2\sigma(g\cos\theta-2J\sin\theta)-2h\sin\theta$. Choosing $\tan\theta=g/(2J)$ gives the same nonzero drift on both backgrounds. This is an example with a positive density of transverse tilts.

## Scope and checks

The [quasiparticle review](https://arxiv.org/pdf/2206.11528#page=13) and [rare-state confinement study](https://arxiv.org/abs/1808.10782) motivate the single-pair diagnostic. Section 3 rules out that diagnostic in the free-kink basis at fixed nonzero field even when finite chains have large overlaps. Section 4 is a sufficient test on alternative dressings. It does not exclude general quasi-local dressings with stationary bulk backgrounds, and a mere lower bound on **mean** separation need not place an entire state in the restricted span of the second bullet. Neither the remaining lattice question under unrestricted dressing nor the continuum question is settled here. The [truncated Schwinger work](https://arxiv.org/abs/2204.01745) and [confinement study](https://arxiv.org/abs/2301.07717) concern other regimes.

Run `python -I -B check.py` with NumPy and SciPy. The finite checks compare the parity dispersion, the commutator identity and the positive spectral filter with diagonalization. [Output](output.txt) illustrates how little the small-system overlap by itself can say about (1).
