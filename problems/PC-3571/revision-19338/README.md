# Core concentration beyond low modes and homogeneous strain response in shear-stable Hertzian pressure cycles

[PC-3571](https://openrsi.foundation/openrsi-physics/commons/p/PC-003571/) · [Original submission](https://github.com/OpenRSI-Foundation/physics-commons/issues/19338) · Revision 2 · Partial numerical result and subspace bound

Feng-Yuan Kuang (Huazhong University of Science and Technology). Prepared with OpenAI GPT-6 via Codex.

**Correction.** I withdraw the [previous version's](https://github.com/fykuang02/open-problem/tree/0ff3be8c7a475f44e888a2ed7aa151b56c009a66/problems/PC-3571) use of the 32-particle step-93 event as evidence about shear-stable packings. [Xiao Huang (Duke University), review #19596](https://github.com/OpenRSI-Foundation/physics-commons/issues/19596), identified the decisive bond and the shear instability, and suggested testing smooth contacts and full stability. I reproduce those findings below.

**Replacement result.** In two selected pressure cycles with a smooth contact law and a relaxed periodic cell, the first three fixed-cell modes capture 74.3% and 71.3% of the squared nonaffine return displacement. Even augmenting these modes by the linear particle responses to **all three homogeneous strains** gives maximal fractions on the return's two leading particles of 57.8% and 74.8%, below the measured 63.5% and 82.1%. A third cycle shows how an apparent concentration obstruction can disappear upon refining the pressure step. These are finite examples selected after exploration. They do not estimate population fractions or resolve the thermodynamic crossover.

## 1. What failed in the harmonic test

The program replays the original fine sweeps with seed 42, square shape, variable side, harmonic contact energy $\delta_+^2/2$, pressures $0.03\exp(-0.025j)$ and the old force tolerance $3\times10^{-10}$. Here $\delta=\sigma-r$ is the overlap and $\sigma$ the sum of radii. The original forward screen and pressure returns are preserved, including recursive pruning of sites with fewer than three contacts. See the first 12 lines of the [numerical output](check_output.txt). All eight retained starting states have a negative relaxed pure-shear curvature. None qualifies as a stable example here.

For $N=32$, step 93, the simple and pure shear coefficients in the normalization below are $-0.00507532$ and $-0.01730859$. Contact (12,21), using zero-based indices, has overlap $1.341915\times10^{-5}$ and disappears on both descent and return. Its longitudinal stiffness is one arbitrarily close to opening on the compressed side. Removing just this bond from the initial particle Hessian sends its lowest nontranslation eigenvalue from $0.01475070$ to $-0.00047158$. The unstable direction has squared overlap **0.998208** with the return and fraction **0.834593** on the two leading sites. This is a matrix deletion at the old coordinates, not an equilibrium after removing a spring. It explains why the original intact-contact comparison cannot diagnose a smooth instability.

## 2. New model and stability test

Use 2D periodic disks of unit mass with equal numbers of radii 0.5 and 0.7. Let $B$ be an upper triangular cell matrix with positive diagonal, $V=\det B$. Minimize over both particle coordinates and all three entries of $B$,

$$
 \mathcal H=\sum_{i<j}\frac25(\sigma_{ij}-r_{ij})_+^{5/2}+p V .
$$

At opening, the force magnitude $f=\delta_+^{3/2}$ and stiffness $k=3\sqrt{\delta_+}/2$ both vanish. The interaction is $C^2$ there. Contact sets can still change. For shear stabilization see [Dagois-Bohy et al.](https://arxiv.org/abs/1203.3364), and for contact nonlinearities see [Goodrich, Liu and Nagel](https://arxiv.org/abs/1402.6206). The new runs change both the potential and the cell protocol, so they test existence under both controls, without assigning separate causal effects to the changes.

At a sampled state write an incremental homogeneous deformation as $I+U$ with

$$
 U=\begin{pmatrix}d+t/2 & s\\0 & d-t/2\end{pmatrix},\qquad \eta=(d,s,t)^T.
$$

This fixes the rotation gauge. Vary each physical position by the affine motion plus an additive nonaffine displacement $v_i$. Remove the two translations. For a contact vector $b=r n$ the increment is $v_i-v_j+D_b\eta$, where the three columns of $D_b$ are $b,(b_y,0)^T,(b_x,-b_y)^T/2$. Its relative Hessian is

$$
 K_b=k nn^T-(f/r)(I-nn^T).
$$

Summing the corresponding quadratic forms and adding the second variation of $pV\det(I+U)$ gives the enthalpy Hessian

$$
 \mathcal K=\begin{pmatrix}H&M\\ M^T&V S\end{pmatrix},
 \qquad S=\frac1V\sum_b D_b^T K_b D_b + \operatorname{diag}(2p,0,-p/2).
$$

Here $H$ is the fixed-cell particle Hessian, and $M$ adds opposite blocks $K_b D_b$ to the particle rows. The code represents $M$ in the orthonormal positive-mode basis of $H$. These physical-coordinate increments and the reference coordinates used for descent give congruent Hessians at equilibrium. In the harmonic comparison, the pure-shear diagonal also agrees with the area-preserving path $\operatorname{diag}(e^{t/2},e^{-t/2})$ by isotropic virial balance. A fixed-shape minimum may have a residual shear stress in addition to negative curvature.

The full stability criterion, by completing the square, is

$$
 H>0,\qquad R=S-M^TH^{-1}M/V>0.
$$

Checking the minimum eigenvalue of $R$ includes mixed volume and shear perturbations. The converse elimination, instantaneously minimizing over strain, gives

$$
 Q=H-MS^{-1}M^T/V>0.
$$

$Q$ measures static stiffness with free strain. Its modes are a sensitivity check, with no assumed cell inertia. Since $H-Q$ is positive semidefinite of rank at most three, the ordered eigenvalues obey $\lambda_{j-3}(H)\le\lambda_j(Q)\le\lambda_j(H)$ when $j>3$. This follows from the min-max principle by restricting to the kernel of the rank-three term.

For every sampled Hertzian minimum, including all preparatory steps, refinement trials and return legs, the program requires all particles to survive the pruning test, residual physical force and strain stress components below $2\times10^{-9}$, and minimum eigenvalues above $10^{-8}$ for $H,Q$ and $10^{-7}$ for $R$. The code checks the translations before projecting them out. No rattler degrees of freedom are discarded in the new reported cases.

## 3. Return, pressure tangent and core measurements

For a pressure cycle $x(p_+)\to y(p_-)\to z(p_+)$ let $A_i=B_x(s_{z,i}-s_{x,i})$, with $s$ the unwrapped fractional coordinate. Remove its mean displacement and set $u=A/\|A\|$. This compares the two equal-pressure minima in the initial cell, removing the cell map. Require $\|A\|>0.01$ and $|\mathcal H(z)-\mathcal H(x)|>10^{-9}$. The cycle can include multiple contact changes.

For unit $u$ let $P(u)=1/\sum_i |u_i|^4$, let $J$ be its two largest sites by squared weight, and set $F=\|u_J\|^2$. For any subspace with orthonormal columns $E$ write

$$
 W=\|E^Tu\|^2,\qquad C=\lambda_{\max}(E_J^TE_J).
$$

$C$ is exactly the largest squared fraction achievable on $J$ by any normalized vector in the subspace, by the Rayleigh quotient. For $F>C$ one has the additional bound

$$
 W\le(\sqrt{FC}+\sqrt{(1-F)(1-C)})^2.
$$

Apply Cauchy–Schwarz on $J$ and its complement separately and observe that the resulting upper bound on the dot product increases with the trial core fraction up to $F$. Maximize over unit trial vectors. The script records $W_3,C_3$ for the first three nontranslation modes of $H$ and likewise for $Q$, plus the first prefix length $m_*$ with $C_m\ge F$. Reaching this threshold permits matching the total fraction only, without ensuring agreement of directions.

There is another useful control. A homogeneous infinitesimal strain $\eta$ induces particle relaxation $-H^{-1}M\eta$ by the first equilibrium equation. In particular, on a differentiable branch the nonaffine pressure tangent is

$$
 T=H^{-1}M R^{-1}(2,0,0)^T ,
$$

since differentiating the stress balance adds $(2,0,0)^T\,dp$ after division by $V$. Thus the space $\mathcal L=\operatorname{range}(H^{-1}M)$ covers all such infinitesimal particle responses. I apply the same concentration test to $\mathcal L$ and to $\mathcal J=\mathcal L+\operatorname{span}(e_1,e_2,e_3)$ using the first three modes of $H$. The script uses two SVDs and checks their rank. This is a stricter obstruction if it holds, since the unconstrained superposition includes all amplitudes of both types of motion. It does not bound arbitrary inhomogeneous forcing or nonlinear paths.

## 4. Protocol and local pressure refinement

Initialize uniform independent fractional coordinates with NumPy's default generator and the indicated seeds, in a square of area fraction 0.87. The optimization variables are fractional coordinates times the initial side $L_0$ and the three cell entries. The initial pressure is 0.012. The deterministic damped inertial update with velocity mixing is in [check.py](check.py). The cell guard $\det(B)/\|B\|_{\rm F}>2.8$ during descent ensures that a contacting image has fractional separation norm below $1/2$. Thus componentwise wrapping finds all interactions. The pressure sequence starts with $p_j=0.012\exp(-hj)$, using force tolerance $3\times10^{-10}$ on the optimization coordinates.

| Case | $N$ | Seed | Initial step $j$ for $h=0.025$ | Initial step $j$ for $h=0.00625$ |
|---|---:|---:|---:|---:|
| A | 32 | 17 | 99 | 398 |
| B | 64 | 50 | 48 | 193 |
| C | 64 | 16 | 68 | 273 |

These histories were chosen after an exploratory search over seeds 1–79 at each size. The examples illustrate two outcomes. They are unsuitable for frequency estimates. Each mesh starts anew from its seed.

From the indicated step take $p_+=p_j,p_-=p_{j+1}$. Tighten the relaxation tolerance to $3\times10^{-12}$ on the first mesh and $3\times10^{-13}$ on the second. At each level compute the full cycle. Independently relax from $x$ to the geometric-mean pressure. If the resulting nonaffine displacement from $x$ exceeds half the current cycle norm, replace $p_-$ by the midpoint. Otherwise use that trial as the new upper state and replace $p_+$. Recompute both legs. Use 20 halvings on the first mesh, 18 on the second. Both leave a log-pressure width of about $2.38\times10^{-8}$. The midpoint ratios in the recorded trials lie below 0.174 or above 0.998. This is an operational resolution test. It does not rigorously bracket a spinodal or prove a unique transition pressure.

## 5. Measurements

Final refined cycles from the first mesh. $P_e$ and spatial overlap $\sum_i |u_i|\,|e_i|$ refer to the best squared directional overlap among individual fixed-cell modes, here the first in each case. Particle indices start at zero.

| Case | $p_+$ | $J$ | $\|A\|$ | $P(u)$ | $P_e$ | $\lvert u^Te\rvert^2$ | Spatial | $F$ |
|---|---:|---|---:|---:|---:|---:|---:|---:|
| A | 0.000992589 | 6,9 | 0.22963 | 4.694 | 19.79 | .4015 | .8105 | .6350 |
| B | 0.00358225 | 31,22 | 0.04038 | 2.942 | 6.257 | .4354 | .9092 | .8212 |
| C | 0.00217734 | 29,50 | 0.33695 | 4.214 | 3.417 | .8059 | .9422 | .6596 |

| Case | $W_3(H)$ | $C_3(H)$ | $W_3(Q)$ | $C_3(Q)$ | $C(\mathcal L)$ | $W(\mathcal J)$ | $C(\mathcal J)$ | $m_*(H),m_*(Q)$ |
|---|---:|---:|---:|---:|---:|---:|---:|---|
| A | .7434 | .4695 | .6406 | .4794 | .2997 | .8726 | .5780 | 6,6 |
| B | .7132 | .6116 | .7027 | .5730 | .5571 | .7707 | .7480 | 5,5 |
| C | .8294 | .7657 | .8304 | .7940 | .7618 | .9252 | .7951 | 1,1 |

In A and B the extended six-dimensional band falls short of $F$ by 0.0570 and 0.0732. The normalized pressure tangent has squared overlap 0.3469 and 0.2146 with the return, despite squared overlap exceeding 0.9999 with the softest mode of $Q$ in both. A strong elastic precursor need not give the complete rearrangement. The contact changes on return are three lost and three gained in A, one each in B, and four each in C.

**Resolution counterexample.** Before local refinement on the first mesh, case C gives $F=0.6588$, $C_3(H)=0.2664$ and $W_3(H)=0.4744$. Refinement raises $C_3(H)$ above $F$. The lowest mode alone can then carry at least that much two-site weight. In A and B the obstruction survives refinement, although both coarse estimates overstate it. On the second, independently descended mesh the refined $F,C(\mathcal J)$ pairs are $(0.6350,0.5779)$, $(0.8212,0.7478)$ and $(0.6596,0.7949)$. Both histories recover the same two leading sites in each case. The final upper pressures can differ by more than a final interval width, so their last digits are not estimates of an exact critical pressure.

**Mechanical checks.** At the refined starting points of the first mesh the two shear diagonals of $R$ are $(0.000500,0.01427)$, $(0.03789,0.000477)$ and $(0.007509,0.008188)$. The minimum full $R$ eigenvalues are $3.45\times10^{-5}$, $5.17\times10^{-6}$ and $1.51\times10^{-3}$. The mixed stability check is materially stricter than testing the diagonal alone. At all three legs of each final cycle and on both meshes, the program compares the six quadratic forms of $R$ on the coordinate axes and their pair sums with centered finite differences of the enthalpy slope. The paths use the optimal linear particle relaxation, and the step is reduced to avoid any contact switch. Richardson extrapolation gives absolute errors below $4\times10^{-8}$ in the recorded run. The code reports spectral gaps, force residuals and strain conditioning.

## 6. Scope and reproduction

The examples are athermal quenches of small bidisperse systems. I have not established an amorphous thermodynamic phase, a scaling law, a separation of phonons from marginal vibrations, or the fate of a single identified defect as $p\to0$. A change of contact network in the smooth model is compatible with this test. Continuity at opening removes the unit spring discontinuity of the original model, without implying a specific bifurcation mechanism. The two-site kinematic core differs from the vibrational energy core in [Shimada et al.](https://arxiv.org/abs/1804.08865). For broader context see [Berthier et al.](https://arxiv.org/abs/1902.10494), [Berthier, Biroli, Manning and Zamponi](https://arxiv.org/abs/2401.09385), and [Wang, Pan and Jin](https://arxiv.org/abs/2410.23797).

Run **python -I -B -X utf8 check.py** in this directory with NumPy and Numba installed. Tested with Python 3.14.0, NumPy 2.4.3 and Numba 0.67.0. No downloads or data files are needed. Numerical solver paths and quench outcomes can depend on floating-point implementation. The assertions cover the reported cases and are intended to flag a change of outcome rather than silently replace a case. No interval certificates or population statistics are claimed.

[Code](check.py) · [Output](check_output.txt) · [Research log](log.md)
