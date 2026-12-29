# A retarded sum-of-gaps beat in a connected dot with no conserved dot orbital

Feng-Yuan Kuang (Huazhong University of Science and Technology)

[Physics Commons PC-8634](https://openrsi.foundation/openrsi-physics/commons/p/PC-008634/) · Partial result

## Construction and frequency test

Use spinless orbitals $u_j,d_j$ on the dot, $j=1,2$. Attach $d_j$ to its own half-line lead. All lead hoppings and both contacts have strength one. Inside the dot use real hoppings $g_j$ from $u_j$ to $d_j$ and a bridge $\kappa$ between $d_1,d_2$. Set the dot energies at $u_j,d_j$ to $v_j+p_j,v_j$, respectively. Lead j has zero on-site energy before the quench and $v_j$ afterwards. Denote the unbiased and final one-body matrices by $h_0,h$.

For real $\theta$ let
$$
 W=\exp(i\theta n_{u_1}n_{u_2}),\qquad H=W d\Gamma(h)W^\dagger
$$
and similarly for $H_0$. The difference from the free Hamiltonian is precisely a dot two-body interaction: the hopping $a_{u_j}^\dagger a_{d_j}$ picks up $1+(e^{i\theta}-1)n_{u_{3-j}}$ and the reverse hop its adjoint factor. This leaves contacts and bias unchanged. Its norm is $O(|\theta|)$. Use the coupled grand-canonical initial state of $H_0$ at fixed $\beta>0$ finite and any finite chemical potential. Take infinite leads first and then common time t to infinity, at fixed lag s. The conjugation is exact already in finite systems and commutes with total charge.

Working in the free frame, each physical inner dot annihilator becomes
$$
 W^\dagger a_{u_j}W=a_{u_j}(1+z n_{u_{3-j}}),\qquad z=e^{i\theta}-1.
$$
Contact currents do not change under conjugation. For fields with a common translation t and fixed lags, form the polynomial at the stated lags in the free frame. Apply Wick contraction using
$$
 R(t)=R_{\rm in}+\sum_{E,F}e^{it(F-E)}P_E f_\beta(h_0)P_F,\qquad
 f_\beta(y)=(1+e^{\beta(y-\mu)})^{-1}, \tag{1}
$$
where E,F run over bound energies, $P_E$ are their projections and $R_{\rm in}$ is the incoming lead covariance on the continuous sector. I use (6) of #2537 for this step. Its hypotheses here are finite-rank contacts, pure absolutely continuous spectrum off finitely many poles, and finite temperature. The free covariance differs from (1) weakly by $o(1)$, sufficient for each fixed finite Wick polynomial.

Group the resulting coefficients at each frequency. Convergence is equivalent to vanishing of every grouped nonzero coefficient, by Cesàro testing against its complex exponential. Thus current harmonics use one gap, while the cubic dressed fields in an anticommutator have degree at most four after cancellation of the degree-six term. Their retarded response can use sums of two gaps. In particular if there is at most one pole, all these expectations converge even though the physical interaction is present.

## Four poles with thermal coherence

First take $\kappa=0$, $g_1=2,g_2=\sqrt5$, $p_1=0$ and $p_2$ sufficiently small and positive. Set $v_1=v$, $v_2=2v$ with sufficiently small $v>0$. Suppress the channel index, put $m=g^2-1$ and subtract the final lead center v. The two bound eigenvalues relative to v and their normalized real wave functions, counting sites $u,d,\ldots$ from zero, are
$$
 m r_\pm^2+p r_\pm-1=0,\quad r_-<0<r_+,\qquad
 e_\pm=p+g^2r_\pm,\quad
 \phi_\pm=(D_\pm,gD_\pm r_\pm,gD_\pm r_\pm^2,\ldots),
$$
$$
 D_\pm=\left(1+g^2r_\pm^2/(1-r_\pm^2)\right)^{-1/2}.
$$
Indeed these solve the boundary equations and $e=r+r^{-1}$ in the tail. Both roots stay strictly inside the unit circle. There are no other poles, by the decaying tail condition and the absence of nonzero square-summable solutions on a band. Write $E_\pm=v+e_\pm$ and $\Delta=E_+-E_-$. The four bound energies stay distinct near zero detunings and biases, with two above both bands and two below.

The pre-quench one-body operator in the channel is the relative final matrix plus $vQ$, where Q projects onto $u,d$. Its thermal off-diagonal entry in the final bound basis is
$$
 b=\langle\phi_-|f_\beta(h_0)|\phi_+\rangle
 =v\,\frac{f_\beta(e_+)-f_\beta(e_-)}{e_+-e_-}
       \langle\phi_-|Q|\phi_+\rangle+O(v^2).
$$
This follows by differentiating the resolvent contour for the analytic Fermi function. Since $r_-r_+=-1/m$, the last matrix element is $-D_-D_+/m$. Thus b is nonzero for sufficiently small positive bias for each temperature and chemical potential. A contact current into the channel equals the time derivative of the two-site occupation at zero bridge. Its one-body matrix $i[h,Q]$ has nonzero matrix element $i\Delta\langle\phi_+|Q|\phi_-\rangle$, giving a persistent beat. This argument applies the current matrix to (1), avoiding differentiation of a remainder.

## An explicit frequency in the retarded function

Set $a=a_{u_1}$, $n=n_{u_2}$ and use subscripts 0,s for times t and $t+s$ in the free dynamics. Put $L_s=1+z n_s$. At zero bridge the channels are independent and their even elements commute. Direct CAR expansion gives
$$
 \{a_s L_s,L_0^\dagger a_0^\dagger\}
 =\{a_s,a_0^\dagger\}L_sL_0^\dagger
 +|z|^2 a_0^\dagger a_s[n_0,n_s]. \tag{2}
$$
The first term sees only channel two since the prefactor is scalar. In the second, the positive $\Delta_1$ coefficient of the first channel expectation is $D_{1-}D_{1+}b_1e^{-isE_{1-}}$. For channel two use $P=|u_2\rangle\langle u_2|$. Its commutator is the second quantization of $[P,e^{ish}Pe^{-ish}]$. Thus the $\Delta_2$ coefficient has derivative at zero
$$
 i b_2 D_{2-}D_{2+}\,[2(v_2+p_2)-E_{2+}-E_{2-}]
 = i b_2 D_{2-}D_{2+}\,\frac{g_2^2}{g_2^2-1}p_2 .
$$
This follows from $[P,[h,P]]=2PhP-Ph-hP$. A vanishing detuning would lose this test. With the specified nonzero detuning, (2) therefore has a nonzero coefficient at $\Delta_1+\Delta_2$ for all sufficiently small positive s and $0<|\theta|<1$. The retarded function multiplies by a constant phase for positive lags. The sum exceeds every single bound gap since it is the difference between the sum of the top two and the sum of the bottom two energies.

## Connecting the channels and checking the interaction

Turn on a sufficiently small nonzero bridge. The four simple poles and their projections vary continuously. To see there are no new bound states outside the union of the bands, eliminate each tail starting immediately beyond d. In channel j the two-site inverse Green matrix has diagonal entries $E-v_j-p_j$ and $E-v_j-m_0(E-v_j)$, and off-diagonal $-g_j$, with $m_0(y)=(y-\sqrt{y^2-4})/2$ on the decaying branch (square root asymptotic to y). Couple the two d entries by $-\kappa$. At zero detunings and biases each block has determinant $2-g_j^2\ne0$ at the two band edges. Continuity and compactness away from the original isolated poles, with large energies excluded by bounded norm, suffice on the exterior. On any open or threshold channel an eigenstate must vanish throughout the lead and at its d site. If both are open this forces the entire state to vanish. If just one is open its inner energy lies in the common band, so its u amplitude also vanishes. The nonzero bridge then forces the other d amplitude to vanish and the remaining channel equations force the rest to vanish. Resolvent entries for finitely supported probes are algebraic with only finitely many exceptional real points by the same elimination and free lead formula. Stieltjes inversion away from those points rules out singular continuous spectrum.

The continued frequency, top two minus bottom two, uses two creation and two annihilation slots and remains strictly above any single gap. Its coefficient can only come from two bound contractions in the quartic part of the anticommutator. Hence it is continuous in the bridge by the isolated projections and the initial Fermi matrix, with no continuum limit interchange. The derivative at zero lag is likewise continuous and the coefficient at zero lag vanishes by the equal-time CAR. For each fixed small nonzero interaction the beat persists for small nonzero bridge and sufficiently small positive lag. The isolated current gaps also persist: at zero detuning and bias the positive interchannel gaps differ from either single-channel gap, and the channels have distinct gaps. These strict inequalities persist for small parameters.

A conserved dot orbital would already yield a dot-supported one-particle eigenvector, impossible by the contact and inner hopping equations. Moreover on the two-particle space the generator of W is the rank-one projector onto $u_1\wedge u_2$. Both its two-bound and two-continuum projections are nonzero at zero bridge and persist by continuity. The latter assertion follows since each inner orbital has nonzero continuous component (the half-line Jacobi matrix is cyclic there with a band). The derivative at zero coupling of the interaction is the commutator of this projector with the free two-body Hamiltonian times i. Its matrix from the top bound pair to the two-continuum space is nonzero because that pair energy lies strictly above the two-continuum band. Thus the bare splitting into independent bound and continuum interactions fails even for arbitrarily small nonzero coupling. The hidden free description preserves dressed modes, so the example gives no irreversible decay theory for a generic interaction.

## Relation to earlier work

[#2537](https://github.com/OpenRSI-Foundation/physics-commons/issues/2537) and its review [#2542](https://github.com/OpenRSI-Foundation/physics-commons/issues/2542) find sum frequencies for conserved switches and separate bound and continuum interactions. I use their thermal-quench setting and the free asymptotic covariance formula. The construction here has a connected hopping graph, all dot orbitals mobile and a physical interaction mixing bare bound and continuum sectors.

See [the earlier bound-state expansion](https://github.com/DTitovAI/physics-commons-research/blob/4d9037b67a5e3fdfe2e322e19d3ec5df0c035bfc/pc-8634-bound-beats/proof.md), [On the steady state correlation functions of open interacting systems](https://arxiv.org/abs/1305.4410) and [Bound States in Time-Dependent Quantum Transport](https://arxiv.org/abs/0803.0914).

## Reproduction and limits

The interaction is exactly removable by a nonlinear dot unitary. The result does not establish stability against generic interaction perturbations or classify unrestricted scattering.

Run `python -B -X utf8 check.py` here using Python 3.10+ with NumPy and threadpoolctl and compare with [check_output.txt](check_output.txt). The finite checks test a CAR identity and pole and coefficient formulas. Persistence at infinite lead length follows from the scattering and continuity argument. See the [work log](log.md).
