# Real quadrature response classes and a transition driven by two-site Lindblad noise

Feng-Yuan Kuang (Huazhong University of Science and Technology)

[PC-7216](https://openrsi.foundation/openrsi-physics/commons/p/PC-007216/) · [Work log](log.md) · [Check](check.py) · [Output](check_output.txt)

Research note for expert review. OpenAI Codex assisted with the comparison, derivation, writing and checks.

Qian #9491 studies the complex-linear part of a field impulse. Its review points out that dropping the conjugate channel can miss a winding. Here the impulse includes **both** quadratures, at a real reference. The result classifies response symbols. A family with parametric drive and quadratic Hermitian jumps realizes every label and crosses between labels by changing only a two-site noise rate. This is a solvable non-Gaussian class with a closed first moment.

## Observable and labels

Apply weak physical displacements of each real quadrature, differentiate all outgoing quadrature expectations after time $\tau>0$, and denote the resulting real-space matrix by $R$. Fix the preparation, input and output frames, and real $z$. With a shift by $v$ represented by $e^{ik\cdot v}$ put
$$
 F(k)=\tau^{-1}(R(k)-I)-zI,\qquad F(-k)=\overline{F(k)}.
$$
Assume translation invariance, summable bulk kernels continuous in that norm under deformation and a positive response gap $\min_k s_{\min}F(k)$. The real reference is important. The quadrature basis is a constant unitary change from the doubled annihilation and creation vector with opposite momentum in the conjugate channel. For Gaussian drift $M$, $R=\exp(\tau M)$ even for parametric drives. The labels coincide with those of $M-zI$ whenever
$$
 \tau\|M\|_\infty^2 e^{\tau\|M\|_\infty}/2<\min_k s_{\min}(M(k)-zI)
$$
by straight interpolation using the exponential remainder.

For $d=1,2$ the complete labels of continuous invertible symbols with that reality condition at fixed matrix size are
$$
 \epsilon=\operatorname{sgn}\det F(0),\qquad
 \nu_j=\operatorname{wind}_{k_j}\det F(k),\qquad
 (\epsilon,\nu)\in\{\pm1\}\times\mathbb Z^d.
$$
The sign measures orientation of the calibrated uniform quadrature map. This is the real point-gap setting of the [non-Hermitian symmetry classification](https://arxiv.org/abs/1812.09133). Here is a fixed-size proof. Polar deformation respects reality. Divide the determinant by $\epsilon e^{ik\cdot\nu}$. The quotient lifts to a continuous real phase vanishing at zero since all its periods vanish. This phase is odd by uniqueness, hence contracts. Split off the determinant on the first coordinate. For the remaining special unitary map, subdivide each circle at $0,\pi$. Vertices are fixed and real, so contract their values to identity in $SO(n)$. All positive-dimensional open cells come in free pairs. Extend the contraction over one edge of each pair, then one square of each pair, using $\pi_1 SU(n)=\pi_2 SU(n)=0$ to fill the boundaries of the corresponding homotopy prisms, with constant top. Use conjugation on partner cells. The vanishing also follows inductively from the last-column sphere fibration starting at $SU(2)=S^3$. Scalar special unitary maps are trivial. Uniform Fourier approximation with symmetrization and short endpoint interpolations gives paths of summable kernels between summable endpoints.

For sites $x_j\ge0$ suppose the edge map at each parallel momentum differs compactly from the compressed symbol. Then
$$
 \dim\ker F_E-\dim\ker F_E^*=-\nu_j .
$$
Compression preserves multiplication modulo compacts by Laurent approximation. Compressing the inverse gives a parametrix. The homotopy above reduces the index to the unilateral shift count. This is the incident null-profile versus blind-detector imbalance for the calibrated quadrature experiment, as in #9491. At non-real Fourier fibers measure sine and cosine combinations together with the opposite momentum. No many-body relaxation gap enters this argument.

## An exactly calculable noise transition

Write $[q_x,p_y]=i\delta_{xy}$, $D_x=(p_xq_x+q_xp_x)/2$, $a_x=(q_x+ip_x)/\sqrt2$. Take
$$
 H=h\sum_x D_x,\qquad
 J_x=\sqrt{40}\,a_x,\qquad
 L_x=\sqrt{2r}\,(D_x+\sigma p_{x+v}q_x),
$$
where $v\ne0$, $\sigma=\pm1$, $0<r\le1$, $h=3$ or $5$. Use standard Lindblad dissipators. Start with finite boxes, omit cut bonds, and take the local impulse limit. The Hermitian jumps produce double commutators of quadratic operators, hence an interaction in the density evolution. For example the quadrature $q_x^2$ acquires a noise contribution from the square of a linear fluctuation as well as the first-moment drift. These are quadratic jumps of the type studied by [Barthel and Zhang](https://arxiv.org/abs/2112.08344).

Indeed $i[D_x+\sigma p_{x+v}q_x,q]=T_x q$ with $T_x=(e_x+\sigma e_{x+v})e_x^t$, and the momentum matrix is $-T_x^t$. The noise acts by $r$ times the square of these commutator maps. Since $T_x^2=T_x$, the bulk drifts are
$$
 M_q=(-20+h+r)I+\sigma r S_v,\qquad
 M_p=(-20-h+r)I+\sigma r S_{-v}.
$$
Here first moments suffice exactly, for any preparation of finite second moments. One finite-mode construction averages conditional Gaussian evolutions with independent real Brownian Hamiltonians $L_x\circ dW_x$ in Stratonovich form and ordinary vacuum damping. The linear stochastic flow exists globally by linear coefficients in Itô form. Its Hamiltonian part is symplectic by the Stratonovich product rule. In the frame of this flow the damping has time-dependent linear jumps, giving a Gaussian channel pathwise (equivalently compose infinitesimal symplectic and attenuator channels). Itô averaging gives precisely $-[L_x,[L_x,\cdot]]/2$ on observables. The finite-time second moments are finite by the linear stochastic moment equations. The impulse limit uses only bounded finite-range drift matrices. Their exponential series has summable tails and at fixed parallel momentum the edge discrepancy is compact, since each polynomial discrepancy is confined to finitely many normal layers.

There is a direct non-Gaussian signature. Start with vacuum in a finite periodic box. Each conditional state stays centered Gaussian. For the conditional variance $V_x$ of $q_x$, the Brownian coefficients at time zero are the $xx$ entries of $\sqrt{2r}(T_j+T_j^t)/2$, hence $\sqrt{2r}\,\delta_{jx}$. The conditional covariance has a finite-dimensional linear affine stochastic equation, so Itô isometry and mean-square continuity give $\operatorname{Var} V_x=2rt+o(t)$. The averaged fourth cumulant of $q_x$ is $3\operatorname{Var} V_x$, positive at short times.

Fix $z=-16,\ \tau=10^{-4}$. At $h=3$ the two drift factors after subtraction are
$$
 r-1+\sigma r e^{ik\cdot v},\qquad r-7+\sigma r e^{-ik\cdot v}.
$$
At $r=1/4$ the labels are $(+,0)$ and at $r=1$ they are $(-\sigma,v)$. The finite-time estimate applies since $\|M\|_\infty\le27$ and the endpoint margins are at least $1/2$. At $h=5,r=1/4$ the labels are $(-,0)$. Thus every label occurs. Along the rate sweep for $h=3$ there is a gap closing exactly at
$$
 r_c=\tfrac12[17+\tau^{-1}\log(1-16\tau)]
$$
where $\sigma e^{ik\cdot v}=1$. Indeed the bounded imaginary part excludes exponential aliases, the opposite phase has constant drift $-17$, and the $p$ sector stays too far to the left. All first moments remain damped.

### Symmetry check

These examples have no uniform onsite Gaussian change of variables restoring photon rotations. At zero momentum the real drift has distinct real eigenvalues and cannot commute with a complex structure. A stronger statement holds on a large periodic lattice for onsite product symmetries preserving the common oscillator Schwartz core with their inverses. Take periods so the unordered bonds are distinct. To see this, write all jumps in a list. For any orthogonal core pair $u,w$, the entries $\langle u,J_\ell w\rangle$ (including the Hermitian jumps) form a vector. Inner products between any two such vectors are generator matrix elements on rank-one dyads because both anticommutator and Hamiltonian terms vanish between the corresponding orthogonal pairs. A symmetry thus preserves their Gram matrix, so one fixed unitary on the finite jump list intertwines all these vectors. Operators with zero such entries are scalar on the core by linearity. Hence the jump span modulo constants is preserved.

A conjugated $a_x$ is onsite. No $L_y$ can enter its expansion, since the two-site off-diagonal matrix element changing both ends of bond $y$ isolates just that coefficient. Thus it is $\alpha_x a_x+\beta_x$ with $|\alpha_x|=1$ by CCR. The displacement vanishes by invertibility of the first-moment drift and covariance of its evolution. The onsite drift block has distinct diagonal entries, so the phase is only a sign. This excludes continuous dressed photon rotations in this core-preserving product class. It makes no claim about arbitrary nonlocal dressings.

Completeness is for the specified response space only. General interacting generators may lack closed moments or a continuous choice of preparation. The check verifies the jump reduction, both labels and the finite-time closing.

## Sources and reproduction

[#9491](https://github.com/OpenRSI-Foundation/physics-commons/issues/9491) ([QingyunQian, fixed text](https://github.com/QingyunQian/OpenProblemHunter/blob/6dd4721417999b9ab86af602b846cf836f4f9eda/problems/PC-007216/proof.md))

Run `python -B -X utf8 check.py` here with assertions enabled. Only the Python standard library is needed.
