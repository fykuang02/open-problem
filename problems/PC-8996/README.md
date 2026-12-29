# Recovering mechanical wall pressure from vorticity maps with unknown slip and holes

Feng-Yuan Kuang (Huazhong University of Science and Technology)

Partial result for [PC-8996](https://openrsi.foundation/openrsi-physics/commons/p/PC-008996/).

## Measurement protocol

Let $\Omega$ be a smooth bounded connected planar region with $g$ holes. Assume steady creeping flow with known smooth particle density $\rho>0$ bounded away from zero, measured spin and vorticities $\omega=\operatorname{curl}u$ and $\chi=\operatorname{curl}w$ for particles and solvent. Both phases are impermeable, tangential velocities unknown. Use $\operatorname{div}(\rho u)=0$ and $\operatorname{div}w=0$. Inertia, throughflow and unresolved wall layers are excluded. Known exchange drag $k(x)$ is strictly positive. Use the balances

$$
 0=\operatorname{div}\sigma_p(u)+f_p-k(u-w),\qquad
 0=-\nabla p_s+\eta_s\Delta w+f_s+k(u-w)
$$

with known body forces, constant solvent viscosity $\eta_s>0$ and one fixed solvent pressure reference. Use row divergence. In the notation of #9709 let

$$
 \sigma_p=-p_m I+E_p(u)+\eta_o M(u)+aJ+R,\qquad
 \sigma_s=-p_s I+E_s(w),
$$

where $J(x,y)=(y,-x)$, $M_{ij}=\partial_i(Ju)_j+J_{ik}\partial_k u_j$, and $E_s=\eta_s(\nabla w+\nabla w^T)$. The density/spin calibration $p_m$ and odd coefficient are known at fixed maps. Other particle stress contributions are known or affine functions of velocity and derivatives. This includes a skew spin torque with known coefficients and Newtonian dilation. We use the physical cut stress, with no additional unresolved contact correction. Assume the observations are consistent with at least one solution. No tangential boundary measurements or constitutive slip laws are assumed in the first protocol.

## Recovery and an exact identification test

Write $\nabla^\perp=(-\partial_y,\partial_x)$. Construct particle velocity by solving

$$
 u=\rho^{-1}\nabla^\perp\psi,\qquad
 \operatorname{div}(\rho^{-1}\nabla\psi)=\omega,
$$

with $\psi$ constant on each boundary component, zero on the outer one. The stream function is single valued because the mass flux through each boundary is zero, hence so is the period of its rotated differential on every hole generator. Solve first with zero inner constants and then add the $g$ homogeneous solutions equal to one on a particular hole and zero elsewhere. This gives $u=u_0+\sum A_j U_j$. The $g$ ordinary velocity circulations around independent loops determine $A$ uniquely. Indeed a homogeneous combination of zero periods is a gradient $\nabla h$. Integration by parts against $h$ gives $\int\rho|\nabla h|^2=0$.

Similarly write $w=w_0+\sum B_j W_j$ using density one and vorticity $\chi$. These $W_j$ are divergence-free, curl-free, tangent, and therefore harmonic vector fields. The solvent pressure gradient is orthogonal in volume to all $W_i$. Thus

$$
 \sum_j \left(\int_\Omega k W_i\cdot W_j\right) B_j
 =
 \int_\Omega W_i\cdot[\eta_s\Delta w_0+f_s+k(u-w_0)] .
$$

The Gram matrix is strictly positive definite. This eliminates **all** solvent circulation variables, even with spatially varying drag. The resulting $w(A)$ is affine. Define
$F(A)=\eta_s\Delta w(A)+f_s+k(u(A)-w(A))$.
Project $F(A)$ onto gradients by the Neumann problem
$\int \nabla p_s(A)\cdot\nabla v=\int F(A)\cdot\nabla v$
for every test $v$, fixing the pressure mean. Impose the remaining two residuals

$$
 F(A)-\nabla p_s(A)=0,\qquad
 \operatorname{div}\sigma_p(u(A))+f_p-k(u(A)-w(A))=0.
$$

The gradient projection alone does not certify the first equation. Stack these residuals as $b+LA$ in a pair of vector $L^2$ spaces. Find one consistent $A_*$ by solving the finite normal equations. The kernel of the $g$-by-$g$ Gram matrix $L^*L$ equals $\ker L$. Every consistent flow arises exactly once as $A_*+\ker L$, by the two stream constructions and the solvent elimination. Further known linear boundary conditions can be stacked into the residual in boundary norm.

For a specified wall point or integrated probe, write its compressive load as $P(A)=p_0+v^TA$ by applying $-n^T(\sigma_p+\sigma_s)n$. The load is identifiable exactly when $v$ is orthogonal to $\ker L$. If it is, the map estimate $P_{\rm map}=p_m-\eta_o\omega+p_s^{\rm ref}$ is correct exactly when $P(A_*)=P_{\rm map}$, using a specified reference map. Otherwise equality cannot be decided from these data alone when the null coordinate is unrestricted. On a simply connected vessel the parameter space is empty and the protocol is unique.

For a smooth impermeable wall, take $t=-Jn$, $dn/ds=\kappa t$. The actual correction from #9709 is

$$
 P-P_{\rm map}=p_s-p_s^{\rm ref}
 -n^T(E_p+E_s+R)n+2\eta_o\kappa u_t .
$$

The skew spin stress drops out directly, but its divergence contributes to the constraint on $A$. Unlike an uncompensated propulsive force, interphase drag cancels from total momentum, while still helping to determine the solvent circulation.

## Sharp number of missing measurements in a homogeneous medium

Assume constant particle density, constant even viscosities with $\eta=\eta_p+\eta_s>0$, constant $\eta_o\ne0$, and fixed spin, body forces, skew stress, density pressure and residual $R$. Use the first protocol (no tangential law). In every multiply connected smooth bounded vessel, both interior vorticity maps then leave **exactly $g$ independent wall-pressure profiles unresolved**, even on just one chosen complete boundary component. Conversely there exist $g$ normal-pressure sampling points on that single component that remove every ambiguity. Fewer than $g$ scalar linear measurements cannot suffice in general.

To prove this, add any tangent divergence-free curl-free field $H$ to both velocities. These fields have dimension $g$ by the stream construction. The even viscous divergence is zero because $\Delta H=0$. The constant odd stress divergence vanishes because the divergence and curl of $H$ vanish. Drag stays fixed, even for nonconstant $k$. Thus every such perturbation is allowed without changing either pressure scalar. The inverse test leaves at most $g$ degrees of freedom, so these are precisely the invisible velocity changes.

For any selected smooth boundary component the pressure-profile change under this addition is

$$
 \delta P=2\eta\,\partial_s H_t+2\eta_o\kappa H_t .
$$

Indeed $\partial_n H_n=-\partial_s H_t$ at an impermeable boundary by incompressibility in a local orthonormal frame. If the whole profile vanishes, $H_t$ obeys a scalar homogeneous first-order equation. Its one-turn multiplier is $\exp[-(\eta_o/\eta)\oint\kappa\,ds]$, different from one because the signed turning angle is $\pm 2\pi$. Periodicity gives $H_t=0$. Since $H_n$ also vanishes, extend $H$ by zero locally through this component. The extension has zero distributional divergence and curl (no jump terms), so it is harmonic across the boundary. Unique continuation from the exterior zero patch forces $H=0$ throughout the connected fluid. This proves injectivity on the selected component.

The values of a basis of the $g$ pressure profiles form row vectors spanning $\mathbb R^g$ as the observation point varies, since any vector orthogonal to all of them would violate injectivity. Select $g$ independent rows. The lower bound follows from dimension. This is a noiseless identification count, not a condition-number estimate. The mechanism can fail at $\eta_o=0$, for instance for pure circulation in a circular annulus.

## An annulus and a second protocol

In a circular annulus let $\rho$ be constant, $R=0$, all viscosities and skew stress constant, and body forces zero. Take $u=w=C e_\theta/r$ with arbitrary $C$. The pressures can be the same constants for every $C$. The velocities are harmonic, both vorticities vanish, and all viscous stress divergences vanish. Penetration and drag vanish. Without specified tangential tractions these are consistent states with the same maps. The ordinary normal viscous stresses are zero, but the load correction for $p_s^{\rm ref}=p_s$ is $2\eta_o C/r^2$ on **both** circles, since the curvature and tangent reverse together on the inner one. Thus one particle circulation can be necessary even with complete solvent vorticity data. Different tangential wall work may sustain these flows.

If instead the solvent has calibrated tangential traction $t\cdot E_s n=-\alpha w_t$ with $\alpha\ge0$, its vorticity map is unnecessary. For each $u(A)$ solve the solvent Stokes problem directly. The difference form on divergence-free tangent velocities has energy

$$
 2\eta_s\int |\operatorname{sym}\nabla w|^2+\int k|w|^2+
 \int_{\partial\Omega}\alpha|w_t|^2 .
$$

Drag and Korn's inequality make this coercive, so the variational solve and fixed-mean pressure are unique and affine in $A$. The same finite rank test now uses the particle residual. This changes which measurements are sufficient, not the definition of wall pressure.

## Relation to earlier work

The local stress identity already appears in [Eq. (120) of Abanov et al.](https://arxiv.org/pdf/1801.10150#page=26). I use Qingyun Qian's [#9709](https://github.com/OpenRSI-Foundation/physics-commons/issues/9709) stress convention and residual. That submission was not accepted. The new result here is a sharp pressure-identification count. Its indistinguishable flows can have different outer boundary velocities. I impose the same sealed geometry and solve the remaining topology-dependent inverse problem. [#10185](https://github.com/OpenRSI-Foundation/physics-commons/issues/10185) questions part of the source attribution. I make no use of that attribution.

[Incompressible odd viscosity](https://arxiv.org/abs/1703.04522), [momentum conventions in chiral active fluids](https://arxiv.org/abs/2411.15812) and [edge flow of chiral colloids](https://arxiv.org/abs/2604.18708) provide context.

## Scope and verification

The result assumes calibrated stresses, a pressure reference and the specified creeping-flow balance. It does not infer odd viscosity or a wall contact law from images and is not a closure for general spinner suspensions. The annulus check compares the curvature correction with direct radial stress and tests the disappearance of a circulation difference through the solvent balance. Run `python -B -X utf8 check.py` with Python 3 (standard library) and compare with [check_output.txt](check_output.txt).
