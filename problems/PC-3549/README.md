# PC-3549 · Exponential selection of one interacting unstable orbit at fixed spin

[Problem statement](https://openrsi.foundation/openrsi-physics/commons/p/PC-003549/) · Partial result

For a translation-invariant ring with three spin-$s$ sites per cell, we construct a **simple eigenstate** with two properties as the cell count $L$ grows at fixed integer $s\ge1$.

* In a product-resolution tube around a period-$2\pi$ orbit, the ratio of its coherent probability to the full fixed-width microcanonical probability is at least $c_s L^{-2}(d^2 e^{-3/16})^L$, $d=2s+1$.
* Relative to the Husimi density on the orbit itself, every coherent configuration at a fixed positive mean squared distance from this **single orbit** is exponentially suppressed. The estimate applies even on the antiparallel invariant manifold. It compares densities and does not imply concentration of the integrated probability.

The orbit has at least $L$ expanding directions. Its classical subsystem has a genuine nearest-neighbor interaction, dispersing linear modes and entropy at least $L\log 2/m$ per period with $m$ independent of $L$. Chaos here means positive topological entropy. No hypothesis of typicality of that subsystem in Liouville measure is warranted.

## 1. Spin chain

Use $L\ge3$ cells with cyclic indices, clock spin $U_j$ and pair $S_{a,j},S_{b,j}$. On each pair write

$$
T=S_a+S_b,\quad N=(S_a-S_b)/(2s),\quad R=1+\kappa/s,\quad E=R^{(S_a^z-S_b^z)/2}.
$$

Choose sufficiently small positive rational $\epsilon$, then sufficiently small positive rationals $\kappa,g$ as specified in Section 2. Write

$$
C_j=1-U_j\cdot U_{j+1}/s^2,\qquad
P_j=E_j^{-1}T_j^2 E_j^{-1}/s^2,\qquad
D=\sum_j(C_j+P_j).
$$

Define the Hermitian Hamiltonian

$$
\begin{aligned}
H={}&\sum_j (U_j^z+s C_j N_j^x)+\frac{\pi}{L}D\\
 &+\sum_j E_j^{-1}\left[
 T_j^z+\frac{(S_{a,j}^x)^2-(S_{b,j}^x)^2}{s}
 +\epsilon\frac{U_j^x}{s}T_j^z
 +g T_j^x N_{j+1}^x\right]E_j^{-1}.
\end{aligned}
$$

The sole size-dependent coefficient $\pi/L$ lifts degeneracies with bounded total norm at fixed spin. The intercell couplings in the first and second sums have fixed local strengths.

Let $|0_{\rm sing}\rangle$ be the normalized pair singlet, $\phi=E|0_{\rm sing}\rangle/\|E|0_{\rm sing}\rangle\|$, and let $|J,0\rangle$ be the maximal-total-spin clock state with $J=sL$ and magnetic number zero. Then

$$
\Psi=|J,0\rangle\otimes\phi^{\otimes L},\qquad H\Psi=0.
$$

Indeed every $T^\alpha$ vanishes on the singlet, and the commuting $x$ components sum to zero there so their squares agree. $N_{j+1}^x$ acts on another pair. The positive operator $P_j$ has kernel $\phi$ on its pair. $C_j$ is positive with kernel the spin-$2s$ subspace of the two clocks. Viewing each clock as $2s$ symmetric spin halves, membership in every such kernel enforces symmetry of all clock halves by adjacent exchanges. Thus $\ker D$ consists of the maximal spin multiplet tensored with the pair product. On that whole space $H$ acts as $J^z$, so zero is simple there. The orthogonal complement is invariant. Replacing $\pi$ by $t$, the determinant on the complement is a nonzero polynomial in $t$ with algebraic coefficients, since its leading coefficient is the determinant of $D/L$ there. Transcendence of $\pi$ proves simplicity on the full space.

## 2. A spatially coupled unstable orbit and extensive classical chaos

Take the principal symbol of $H/s$ at each finite $L$, with unit spin directions and $\dot n=\nabla_n h\times n$. Functions $E^{\pm1}$ tend to $\exp(\pm\kappa N^z)$ in the symbol, by the convergent exponential series in normalized spin components. The bounded penalty drops out. Set the two pair directions to $n_j=(x_j,y_j,z_j)$ and $-n_j$ and all clocks to the same equatorial vector $u(t)=(\cos t,\sin t,0)$.

This is invariant. Terms containing the sum of pair directions vanish there and give equal angular velocities to both spins of that pair. This includes the difference of $x$ squares, a sum times a difference. Differentiating the filter or the neighbor factor gives zero because the multiplied term vanishes. $1-u_j\cdot u_{j+1}$ and its tangential differential vanish on aligned clocks. Only the clock field acts on the clocks. The remaining equations are

$$
\dot n_j=e^{-2\kappa z_j}
\left[(2x_j+g x_{j+1})e_x+(1+\epsilon\cos t)e_z\right]\times n_j.
\tag{1}
$$

All north poles give the stated zero-energy periodic orbit. In $(x_j,-y_j)$ the Fourier mode with multiplier $e^{ik}$ between neighbors has matrix

$$
e^{-2\kappa}
\begin{pmatrix}0&1+\epsilon\cos t\\
1-\epsilon\cos t+g e^{ik}&0\end{pmatrix}.
$$

At $g=0$ comparison on the positive cone starting at $(1,1)$ bounds the expanding multiplier below by $\exp(2\pi e^{-2\kappa}(1-\epsilon))$. The determinant of the period matrix is one. Continuity on the unit circle preserves one expanding multiplier per mode for all sufficiently small $g$, uniformly in $L$. Complex conjugate modes give the corresponding real dimension. The period trace is strictly increasing with the real lower-left perturbation near zero by the positive fundamental matrix and variation of constants. In particular the dispersion is nonconstant.

**Horseshoe and its uniform continuation.** At $\kappa=g=0$ each equation is the driven sphere used in [Qian and Yu, #4394](https://github.com/OpenRSI-Foundation/physics-commons/issues/4394). For $\epsilon=0$ the Hamiltonian $z+x^2$ has the homoclinic solution

$$
x=\operatorname{sech}t,\quad y=\operatorname{sech}t\tanh t,\quad z=1-\operatorname{sech}^2t.
$$

The first variation of separatrix splitting for perturbation $\epsilon z\cos(t+\theta)$ is, up to sign,

$$
\int_{\mathbb R}\dot z(t)\cos(t+\theta)\,dt
=-\frac{\pi\sin\theta}{\sinh(\pi/2)}.
$$

Integration by parts and the Fourier transform of $\operatorname{sech}^2$ give this value. The orbit approaches a hyperbolic saddle exponentially and the perturbation is smooth and periodic. The simple zeros give transverse homoclinics for every sufficiently small nonzero $\epsilon$ by the Hamiltonian Melnikov theorem. By Smale–Birkhoff a fixed iterate $m$ of the stroboscopic map has a compact hyperbolic two-symbol horseshoe. See [Perko, §4.9](https://www.fer.unizg.hr/_download/repository/Perko_L_-_Differential_Equations_and_Dynamical_Systems_%5B3ed%5D_%28570c%29_%5B34%5D.pdf#page=431) for these criteria. Fix such a rational $\epsilon$. Transversality at the north pole persists for small $\kappa,g$ on the synchronized-pair subspace as well, since there (1) remains a smooth perturbation of one driven sphere.

For the entropy bound, uniformity of the continuation in $L$ matters. Use the maximum over cells of local norms, and the same norm on sequences over integer stroboscopic times. Denote by $F$ the uncoupled $m$-period map on the product and by $G$ its perturbation. On the compact cell manifold the vector fields have uniformly bounded first and second derivatives in this norm, since each output uses at most two inputs. The difference in $C^1$ is $O(\kappa+|g|)$. The integral equation for the flow and its variational equation on the fixed interval $2\pi m$ therefore give the same bounds for the maps. Product normal charts have uniform radii and derivative bounds.

For a bi-infinite product horseshoe orbit $p_n$, the operator
$(Bv)_n=v_{n+1}-DF(p_n)v_n$
on bounded tangent sequences has a uniformly bounded inverse. Project each forcing at $p_{n+1}$ onto stable and unstable spaces in each cell. Sum the stable components forward from the infinite past and subtract the unstable components propagated backward from the infinite future. Each sum is bounded by a constant times $\sum_{r\ge0}\rho^r$, $\rho<1$, by compact hyperbolicity on the single horseshoe. Uniqueness follows from expansion in one of the two time directions. In charts the corrected orbit solves $Bv=b+R(v)$ with $\|b\|=O(\kappa+|g|)$ and Lipschitz constant of $R$ on a radius-$r$ ball bounded by $O(r+\kappa+|g|)$. Choose $r$ less than one third of the separation of the two compact symbol pieces, then reduce it and the two parameters so that $B^{-1}(b+R)$ contracts into that ball. All choices are independent of $L$. Each length-$n$ word over $2^L$ symbols extends to a bi-infinite word and yields an orbit. Different words are separated at a sampled time by at least the symbol gap minus $2r$. This proves the entropy bound on the invariant zero-energy subsystem, with genuine coupling in (1).

## 3. Pointwise selection on the full coherent space

Use normalized spin coherent vectors. Denote by $v_j$ the clock directions and by $a_j,b_j$ the two pair directions in a test configuration $w$. Put

$$
D_{\rm orb}(w)=\min_\theta\sum_j |v_j-u(\theta)|^2+
\sum_j(|a_j-e_z|^2+|b_j+e_z|^2).
$$

Write $p_0=4^{-sL}\binom{2sL}{sL}$, the squared Dicke overlap of aligned equatorial clocks. Averaging the common equatorial product over $z$ rotations projects it onto $\sqrt{p_0}|J,0\rangle$. Since a single squared coherent overlap is $(1-|v-u|^2/4)^{2s}$, the squared clock overlap is bounded by
$p_0^{-1}\exp[-(s/2)\min_\theta\sum_j|v_j-u(\theta)|^2]$.

The pair Schmidt weights are proportional to $R^{2m}$, $m=-s,\ldots,s$. The polar pair attains

$$
M=\frac{R^{2s}}{\sum_m R^{2m}}\ge\frac1d .
$$

To bound any pair overlap, divide its amplitude by $\sqrt M$ and split the weight $R^{m-s}$ equally between the two coherent components in the Schmidt sum. Cauchy–Schwarz and the binomial coherent probabilities give the squared bound

$$
\frac{|\langle a,b|\phi\rangle|^2}{M}
\le \left[1-(1-R^{-1})\frac{|a-e_z|^2}{4}\right]^{2s}
    \left[1-(1-R^{-1})\frac{|b+e_z|^2}{4}\right]^{2s}.
$$

Consequently for any orbit point $w_*$,

$$
\frac{|\langle w|\Psi\rangle|^2}{|\langle w_*|\Psi\rangle|^2}
\le p_0^{-2}\exp[-(s/2)(1-R^{-1})D_{\rm orb}(w)] .
$$

The prefactor is $O_s(L)$ by Stirling's formula. This proves exponential selection for $D_{\rm orb}\ge\delta L$ at every fixed $\delta>0$. The pair exponent remains positive as $s\to\infty$. This is a comparison of peaks over an extensive number of cells. It allows subextensive deviations and neutral directions.

## 4. Fixed-width shell and integrated tube

Use normalized trace $\tau$. The mean is $O_s(1)$ because the penalty has bounded norm, and all remaining terms have zero trace. For the filtered single-pair terms use simultaneous exchange of $a,b$ and rotation by $\pi$ around $x$, which fixes $E$ and negates the bracket's $T^z$ and difference of squares. The neighbor term has a traceless neighbor. The variance $V$ is $O_s(L)$ by locality and $\Omega_s(L)$ by orthogonal projection on the one-clock $U_j^z$ terms.

For clarity the fixed-window argument of [#4394](https://github.com/OpenRSI-Foundation/physics-commons/issues/4394) can be used on the ring by removing the one interaction block crossing the cut. Its norm is bounded uniformly in $L$. Call the opened operator $H_o$. Its mean and variance obey the same estimates (write $V_o$ for the variance). For edge blocks $h_j$ of norm at most $K_s$, combine overlapping occupied indices in the exponential series into runs. Disjoint runs separated by a missing index have factorized traces, with multinomial interleavings cancelling the factorials. The normalized partition functions for prefixes satisfy

$$
Z_n(t)=Z_{n-1}(t)+\sum_{r=1}^n w_{n-r+1,n}(t) Z_{n-r-1}(t),
\qquad Z_0=Z_{-1}=1,\qquad |w_{n-r+1,n}|\le (e^{K_s|t|}-1)^r .
$$

Here each run uses every index in it at least once. Choose a disk where $\sum_{r\ge1}[2(e^{K_s|t|}-1)]^r<1/2$. Inductively every ratio $Z_n/Z_{n-1}$ lies within $1/2$ of one, so the analytic logarithm is $O_s(L)$. Cauchy bounds imply $\log\tau e^{itH_o}=it\tau H_o-V_ot^2/2+O_s(L|t|^3)$ on a smaller interval, with modulus of the characteristic function at most $e^{-c_sLt^2}$ there.

Take $f(E)=(1-E^2/W^2)\operatorname{sinc}^4(\alpha E)$ where $\operatorname{sinc}(x)=\sin(x)/x$. Choose $\alpha$ small so its Fourier support $[-4\alpha,4\alpha]$ lies in that interval, then fixed $W$ large so $\int f>0$. Since $f\le{\bf1}_{[-W,W]}$, Fourier inversion with $u=t\sqrt{V_o}$ and Gaussian domination gives $\sqrt{V_o}\tau f(H_o)\to(\int f)/\sqrt{2\pi}$. Ordered eigenvalues shift by at most the removed norm. Enlarging $W$ by its uniform bound therefore gives a full-ring shell projector $P$ with rank at least $c_s d^{3L}/\sqrt L$.

Use product resolution measure $d\,d\Omega/(4\pi)$ per spin and the union over orbit phases of products of caps of radius $r=b/\sqrt s$, $b=1/4$. Let $A(r)$ be a cap's resolution measure. The cap integral of coherent projectors is diagonal along the center axis. Its highest-weight eigenvalue is at least $A(r)\cos^{4s}(r/2)\ge A(r)e^{-b^2}$, by $\log\cos x\ge-x^2$ here. Keeping just the product of these components at one phase lower bounds the eigenstate tube probability by

$$
A(r)^{3L}e^{-3Lb^2} p_0 M^L.
$$


For the microcanonical state the density is at most $1/\operatorname{rank}P$. A phase mesh of spacing at most $r/L$ covers the tube by $O_s(L)$ enlarged cap products of radius $r(1+1/L)$. Since $A(r(1+1/L))/A(r)\le(1+1/L)^2$, this gives an upper bound $O_s(L) A(r)^{3L}/\operatorname{rank}P$. Combining the bounds proves the claimed ratio. The thermodynamic limit of the comparison is first, before any subsequent spin limit.

## 5. What this example settles

[Qian and Yu, #4394](https://github.com/OpenRSI-Foundation/physics-commons/issues/4394) already give the fixed-width comparison and a product of independently driven horseshoes. Their singlet density is constant on a larger antiparallel manifold. Filtering the dimers, synchronizing the clocks quantum mechanically, and continuing the interacting horseshoes give the single-orbit density estimate and coupled instability above. This construction still embeds a special multiplet. It does not prove that instability causes the enhancement, establish thermal scarring in a typical chaotic shell, or address generic Bose–Hubbard chains.

Related work includes [Hummel et al.](https://arxiv.org/abs/2212.12046) on Bose–Hubbard orbits, [Pizzi et al.](https://arxiv.org/abs/2408.10301) and [Ermakov et al.](https://arxiv.org/abs/2409.00258) on spin trajectories, [hyperscarring](https://arxiv.org/abs/2508.04763) on extended orbit manifolds and [Schmid et al.](https://arxiv.org/abs/2604.13164) on chaotic Floquet systems. The exact state mechanism is related to [Wildeboer et al.](https://arxiv.org/abs/2209.05527) and [Polvara and Witczak-Krempa](https://arxiv.org/abs/2611.29754) on entangled pairs and singlet covers. The density estimate is a distinction from uniform enhancement on such covers.

Run `python -B -I -X utf8 check.py` to reproduce [finite algebra tests and numerical diagnostics](check_output.txt). The existence intervals for sufficiently small parameters are analytical. The sampled values in [the code](check.py) do not certify a horseshoe. [Research record](log.md).
