# A heavy-mass envelope for the slope jump and the bare-state weight

## Statement

Take $k_F=1$ and energy unit $\hbar^2 k_F^2/(2m)$. Write $r=m/M$, $s=r/(1+r)$, and $x=1/(k_Fa)$. For the thermodynamic ground energy shift $E_r(x)$ I get, uniformly for $x$ in each fixed compact interval and $r\downarrow0$,
$$
 \left|E_r(x)-F(x)\right|=O(r\log(1/r)),\qquad
 |E_{r,\pm}'(x)-F'(x)|=O(\sqrt{r\log(1/r)}),                    \tag{1}
$$
where
$$
 F(x)=-\frac{1+x^2}{2}-\frac{x+(1+x^2)\arctan x}{\pi}.
$$
In particular any crossing in that interval has slope jump at most $O(\sqrt{r\log(1/r)})$. For $|x|\le X<\infty$, the squared overlap with the bare state of matching total momentum obeys
$$
 Z\le C_{X,b}\,[r\log(1/r)]^b,\qquad
 0<b<\left(\frac{\arcsin(1/\sqrt{1+X^2})}{\pi}\right)^2.           \tag{2}
$$
This holds for thermodynamic limits or upper limits of overlaps of normalized states approaching the ground energy at each fixed $r,x$. It therefore also applies by limits from the ground-state polaron side inside the interval. For crossings tending to unitarity, any fixed power less than $1/4$ works by first choosing a sufficiently small fixed neighborhood.

**Hypotheses.** I use the contact variational model specified below, closed-shell cubic tori, and assume finite thermodynamic ground shifts at fixed positive mass ratios under consideration as in the question. For the lower bound one needs only a size-uniform lower bound on the shift at **one** fixed positive reference ratio at the largest $x$ in a slightly enlarged interval. I do not prove thermodynamic existence, regulator independence, or the choice of contact extension for every possible microscopic limit. The estimates do not decide if there is a crossing, where it is, or a leading asymptotic equivalent. They need no isolation of a mobile eigenvalue.

[Lan and Lobo](https://arxiv.org/abs/1404.3220) pose the question. See [Peng et al.](https://arxiv.org/abs/2102.13344) on momentum sectors and [Massignan et al.](https://arxiv.org/abs/2501.09618) for background. The upper trial is the mass-gap construction of [Chen, Dizer, Ramos Rodríguez and Schmidt, Eqs. (2)–(6)](https://arxiv.org/pdf/2507.15957). I combine it with a lower comparison on arbitrary states and use **static excitation energy**, rather than box size, to cut off an orthogonality determinant. The trace-power method and arcsine exponent are inspired by [Gebert, Küttler, Müller and Otte](https://arxiv.org/abs/1407.2512). Their result on ground-state overlaps for bounded potentials is not invoked as a theorem for contact interactions.

## 1. Common contact core and the lower comparison

Use momenta $p\in(2\pi/L)\mathbb Z^3$, volume $\mathcal V=L^3$, filling the full free sea $P$ with $p^2<1$ and taking box sizes avoiding equality. Let $N=\operatorname{rank}P$, $T_F=\operatorname{Tr} P p^2$. The $O(1)$ quantity of interest subtracts this exact finite sea energy. In the frame relative to the impurity at total momentum $Q$, divide energies by $1+r$. The free kinetic energy becomes
$$
 (1-s)\sum_i p_i^2+s|Q-\sum_i p_i|^2
 =\sum_i p_i^2+s\left(|Q|^2-2Q\cdot\sum_i p_i+2\sum_{i<j}p_i\cdot p_j\right).
$$
The coefficient of the ultraviolet one-body kinetic term is now one. With $h_x$ the one-body point interaction at the origin with kinetic energy $p^2$ and inverse scattering length $x$, use the form
$$
 A_{s,x,Q}=d\Gamma(h_x)-T_F+s\left(T_F+|Q|^2-2Q\cdot\sum_i p_i+2\sum_{i<j}p_i\cdot p_j\right).   \tag{3}
$$
Here $d\Gamma$ sums one-body operators over the fermions. The physical shift is $1+r$ times the infimum over $Q$ and normalized states.

Specifically take the variational infimum on finite linear combinations of wedges of finite Fourier vectors and the pole $G_{-1}(p)=\mathcal V^{-1/2}(p^2+1)^{-1}$, or the semibounded form closure with this core. Products involving momentum in the last parentheses use symmetric cutoffs. By antisymmetry only one pole occurs in a wedge. With finite spectators, at large momentum a nonzero diagonal matrix element can have only one large index, and the odd term in that index cancels exactly. Thus the core values are affine in $s$.

For clarity the one-body form on $\phi+cG_{-1}$ is
$$
 h_x[\phi+cG_{-1}]+\|\phi+cG_{-1}\|^2
 =\|(p^2+1)^{1/2}\phi\|^2 + d_{0,L}(-1)|c|^2,\qquad \phi\in H^1,
$$
where, for $\Re\sqrt{-z}>0$,
$$
 d_{0,L}(z)=\frac{\sqrt{-z}-x}{4\pi}-
 \sum_{\ell\in\mathbb Z^3\setminus\{0\}}\frac{e^{-|\ell|L\sqrt{-z}}}{4\pi L|\ell|}.
$$
This is the periodic Yukawa Green function prescription: subtract the regular part at zero and $x/(4\pi)$, giving the contact condition $c(1/|y|-x)/(4\pi)$ at relative position $y$ for the static operator. In particular the form is decreasing affine in $x$. The kinetic normalization in (3) fixes that subtraction independently of $s$. Equivalently on this core use a separable attraction $-|\chi_\Lambda\rangle\langle\chi_\Lambda|/(\langle\chi_\Lambda,G_{-1}\rangle+d_{0,L}(-1))$ on each coordinate with $\chi_\Lambda=\mathcal V^{-1/2}{\bf1}_{|p|\le\Lambda}$ and truncate the pole at $\Lambda$. Expanding the square of the contact functional gives the displayed one-body form in the limit. The finite spectator momenta and the cancellation of odd terms give (3). This is a form convention, not an interchange of cutoff removal with minimization. Compare the regular plus singular decomposition of [Moser and Seiringer, §1.1](https://arxiv.org/pdf/1807.00739). Their Dirichlet energy estimate is **not** assumed to imply the periodic bound here.

Write $F_L=\inf A_{0,x,Q}$ and $e_{s,L}=\inf_{Q,\psi} A_{s,x,Q}[\psi]$ on normalized states. The static infimum is the sum of the lowest $N$ one-particle energies minus $T_F$ by one-body form density and the fermion variational principle. At a fixed $s_*>s$ use $e_{s_*,L}\ge-C$ by the stated hypothesis and monotonicity in $x$. Thus
$$
 A_{s,x,Q}[\psi]\ge(1-s/s_*)\big[F_L+B_L[\psi]\big]-Cs/s_*,
 \qquad B_L=d\Gamma(h_x)-T_F-F_L\ge0 .                             \tag{4}
$$
This estimate on the entire state, including its static excitation energy, will be useful below.

## 2. Upper trial and the energy error

Use the one-body operator $h_{s,x}=h_x-2sPp^2$, its free counterpart $h_s^0=p^2-2sPp^2$, and $c_s=1-2s>0$. The point interaction acts in the subspace of vectors constant on each momentum shell. Fill all unaffected modes below $1$ in free kinetic energy and in the affected subspace fill as many lowest $h_{s,x}$ levels as there are occupied free shells. The one-body density matrix $\gamma$ of this trial differs from $P$ only inside the shell-constant subspace. Inversion symmetry gives zero mean momentum. Since momentum maps that subspace into its orthogonal complement, the exchange contraction at $Q=0$ gives
$$
 \sum_{\alpha=1}^3\operatorname{Tr}\gamma p_\alpha\gamma p_\alpha
 =T_F+2\operatorname{Tr}(\gamma-P)Pp^2 .
$$
Indeed the term quadratic in $\gamma-P$ vanishes. This computation first holds with normalized shell-symmetric cutoff orbitals. For a form-core approximation keep each pole and truncate only its regular part, orthonormalizing within the affected subspace. The right side uses only finitely many free modes and passes to the limit. Consequently the trial value of (3) is exactly $\operatorname{Tr}\gamma h_{s,x}-\operatorname{Tr}P h_s^0$.

The one-particle denominator for this bounded change of dispersion is
$$
 d_{s,L}(z)=d_{0,L}(z)+\mathcal V^{-1}
 \sum_{p^2<1}\left(\frac1{p^2-z}-\frac1{c_s p^2-z}\right).
$$
Indeed the resolvent is the free one plus $|G_z^s\rangle\langle G_{\bar z}^s|/d_{s,L}(z)$, $G_z^s=\mathcal V^{-1/2}(h_s^0-z)^{-1}$ in momentum components. This follows by eliminating the pole coefficient in the form equation, or by the rank-one resolvent formula with the indicated subtraction. In the affected subspace there is one eigenvalue below the first free level and one in each successive gap by strict decrease of $d$ between poles. Unaffected degeneracies cancel. Write $\Xi_{s,L}$ for the interacting count minus free count below energy $E$, between zero and one. The difference in occupied sums just computed is
$$
 -\int_{-\infty}^{c_s}\Xi_{s,L}(E)\,dE+o_L(1).                       \tag{5}
$$
In fact a possible extra level up to $c_s$ lies above the highest filled free shell energy, whose distance to $c_s$ vanishes. At $s=0$ (5) gives $F_L$.

For fixed nonreal $z$ in the upper half plane the denominator tends to
$$
 d_s(z)=\frac{\sqrt{-z}-x}{4\pi}
 +\frac1{2\pi^2}\int_0^1 p^2\left(\frac1{p^2-z}-\frac1{c_sp^2-z}\right)dp .
$$
The integral in (5) converges with $\Xi_s(E)=-\arg d_s(E+i0)/\pi$, taking the argument in $[-\pi,0]$. To justify this, the imaginary part of $d_{s,L}$ is negative above the real axis by the free resolvent formula (or summing the imaginary parts after subtraction). Its negative argument divided by $\pi$ is a bounded harmonic function with boundary values $\Xi_{s,L}$ by the interlacing signs. The Poisson extension identifies any weak-star subsequential limit uniquely, giving convergence against integrable tests. The negative spectrum has uniform lower bound for bounded $x$ and $s<1/4$ by testing the denominator at a sufficiently large fixed negative energy. Thus the lower integration endpoint is harmless.

At $s=0$ this gives
$$
 F=\lim F_L=-x_+^2-\frac1\pi\int_0^1 2k\left(\pi/2+\arctan(x/k)\right)dk
$$
which evaluates to the expression in (1). The negative-energy contribution for $s>0$ can only decrease the trial energy since $h_{s,x}\le h_x$ and the free comparison stays nonnegative. For $0<E<c_s$ the denominator has imaginary part $-\sqrt E/(4\pi c_s^{3/2})$. Its real correction relative to $s=0$ is
$$
 (2\pi^2)^{-1}\big[J(E)-c_s^{-1}J(E/c_s)\big],
 \quad J(t)=1+\tfrac{\sqrt t}{2}\log\frac{1-\sqrt t}{1+\sqrt t}.
$$
This is the elementary principal value integral. On $0<t<1$ one has $|J(t)|+|J'(t)|\le C/(1-t)$, by the expansion at zero and the displayed formula at one. Hence the correction is $O(s/(c_s-E))$. The straight segment joining the two denominators has imaginary magnitude at least $\sqrt E/(4\pi)$, so
$$
 |\Xi_s(E)-\Xi_0(E)|\le\min\left(1,\frac{Cs}{\sqrt E(c_s-E)}\right).
$$
Integrate separately through $c_s/2$, up to $c_s-s$ and over the last $s$, taking $s$ sufficiently small. The missing interval from $c_s$ to 1 costs at most $2s$. This proves the upper estimate $F+O(s\log(1/s))$. With (4), restoring the energy multiplier gives the first estimate of (1), and
$$
 \limsup_{L\to\infty} B_L[\psi_L]\le C s\log(1/s)                      \tag{6}
$$
for normalized near minimizers. It suffices to use core approximants, as both energy and bare overlap can be approximated arbitrarily closely in each finite box. Finally $E_r$ is concave in $x$ by (3). Its two one-sided slopes lie between its secant slopes at separation $h=\sqrt{s\log(1/s)}$ on either side. Approximate the secants by those of the smooth $F$ on the enlarged interval with error $O(h)$, proving (1).

## 3. Excitation cutoff and residue

Let $\Phi$ be the free sea in the impurity frame. For $0<t<1/4$ the spectral weight
$$
 D_L(t)=\langle\Phi,{\bf1}_{[0,t]}(B_L)\Phi\rangle
$$
is bounded by the probability in this Slater state of occupying **no** static one-particle levels in $I_t=[1+2t,4]$. Indeed the $N$-th static one-particle level is at most 1, so any such occupation costs more than $t$. This probability is
$$
 \det(1-C_{L,t}),\qquad C_{L,t}=P{\bf1}_{I_t}(h_x)P\big|_{P},
$$
by the determinant of the Gram matrix of the free orbitals projected away from that interval.

Here are the finite-to-continuum details, at fixed $t>0$. Let $\nu_L$ be the positive spectral measure of $1/d_{0,L}$, with weights $-1/d_{0,L}'(E)$ at its poles. The resolvent above gives the matrix entries of $C_{L,t}$ between occupied momenta $p,p'$:
$$
 \frac1{\mathcal V}\int_{I_t}\frac{d\nu_L(E)}{(E-p^2)(E-p'^2)} .
$$
Only the rank-one term has spectral support there between these momenta. On $I_t$ the measures converge weakly to $4\sqrt E\,dE/(x^2+E)$. Indeed $1/d_{0,L}$ maps the upper half-plane to itself and converges there to $4\pi/(\sqrt{-z}-x)$. The positive harmonic representation of its imaginary part bounds $\int (1+E^2)^{-1}d\nu_L$ by the value at $i$. In any weak subsequential limit of these weighted measures on the compactified line, escaped mass contributes only a term proportional to $\Im z$ to the harmonic function, as does any original linear part. Boundary inversion on finite intervals therefore fixes the limiting measure by $\pi^{-1}\Im(1/d_0(E+i0))$. The endpoints of $I_t$ have no atoms. For example the inversion follows by testing the Poisson kernels against continuous compactly supported functions then letting the height decrease to zero.

The denominator kernels are uniformly continuous on the corresponding compact product. Thus for every positive integer $j$, expanding the trace and using the free momentum Riemann sums gives
$$
 \lim_L\operatorname{Tr} C_{L,t}^j=\operatorname{Tr}(A_t^\dagger A_t)^j,\qquad
 A_t(k,p)=\frac{2}{\pi}\frac{k}{\sqrt{k^2+x^2}}\frac{p}{k^2-p^2},
$$
on $0<p<1,\ \sqrt{1+2t}<k<2$ with ordinary radial measures $dp,dk$. The factors come from $p^2dp/(2\pi^2)$ and the change $E=k^2$.

Set $p=1-u$, $k=1+v$. Restrict both $u,v$ to $[2t,\epsilon]$ with small fixed $\epsilon$. There the positive kernel dominates
$$
 \frac{a_\epsilon}{\pi(u+v)},\qquad
 a_\epsilon=\frac{1-\epsilon}{(1+\epsilon)\sqrt{1+X^2}},
$$
uniformly in $|x|\le X$. The trace integrands are products of positive kernels, so this comparison is valid termwise, without an operator-monotonicity assumption. Under the unitary logarithmic change of variable (including the square root Jacobian) the minorant is a convolution on an interval of length $l=\log(\epsilon/(2t))$, with kernel $a_\epsilon/[2\pi\cosh(y/2)]$. Its Fourier transform at angular frequency $\xi$ is $a_\epsilon/\cosh(\pi\xi)$ by the beta integral. For a fixed power $2j$ its trace divided by $l$ tends to
$$
 \frac1{2\pi}\int_{\mathbb R}\frac{a_\epsilon^{2j}}{\cosh^{2j}(\pi\xi)}\,d\xi .
$$
To see this, keep all differences from the first integration coordinate fixed. The allowed fraction of first coordinates tends to one. The product of kernels is integrable in the differences by exponential decay. The remaining integral is the unrestricted convolution power at zero.

Use $\det(1-C)\le\exp[-\sum_{j=1}^J\operatorname{Tr}(C^j)/j]$. The sum of the limiting coefficients as $J\to\infty$ is
$$
 -\frac1{2\pi}\int_{\mathbb R}\log(1-a_\epsilon^2/\cosh^2(\pi\xi))\,d\xi
 =\frac{\arcsin^2 a_\epsilon}{\pi^2},
$$
by differentiation and substitution $y=\tanh(\pi\xi)$. Choose $\epsilon$ and then a **finite** $J$ so the coefficient exceeds $b$. Thus $\limsup_L D_L(t)\le C_b t^b$, with constants uniform on the stated compact after the volume limit. Extend the bound to all $t>0$ by enlarging the constant.

For any $0<h<1$,
$$
 |\langle\Phi,\psi_L\rangle|^2
 \le (B_L[\psi_L]+h)\langle\Phi,(B_L+h)^{-1}\Phi\rangle
 =(B_L[\psi_L]+h)\int_0^\infty\frac{D_L(t)}{(t+h)^2}\,dt .
$$
At fixed $h$ reverse Fatou applies since $D_L\le1$. The integral has upper limit $O(h^{b-1})$. Take $h=s\log(1/s)$ and use (6), obtaining (2). This step estimates mobile-state overlaps even if the mobile state is far from a determinant. The method does not establish a matching lower bound.

## Scope of the numerical checks

The program computes a finite symmetric momentum model, compares the determinant trial with its mass-gap reduction, compares the full contact matrices at three recoil parameters, and tests the logarithmic-kernel coefficient. These do not require identifying a pseudocritical point. No thermodynamic asymptotic or choice of extension is inferred from the finite checks.

## Research record

[PC-1076](https://openrsi.foundation/openrsi-physics/commons/p/PC-001076/) · Partial result · External review pending

Feng-Yuan Kuang (Huazhong University of Science and Technology). Prepared with OpenAI GPT-6 via Codex.

**Reproduction.** From this directory run `python -I -B -X utf8 check.py` under Python 3.11 or later with NumPy. NumPy checks the three-dimensional Slater reduction, the lower comparison and overlap estimate in a small collinear basis, and convergence of the logarithmic trace coefficients.

[Program](check.py) · [Recorded output](check_output.txt) · [Research log](log.md)
