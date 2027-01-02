# An exponential equilibrium test for phase coherence along a finite erbium droplet chain

Use the elongated $^{166}\mathrm{Er}$ trap of [Chomaz et al., published Figs. 1 and 2](https://journals.aps.org/prx/pdf/10.1103/PhysRevX.9.021012), with frequencies $(227,31.5,151)$ Hz along $(x,y,z)$ and polarization along $z$. The $x$ frequency follows the correction discussed by [Xiao Huang, #14462](https://github.com/OpenRSI-Foundation/physics-commons/issues/14462). The axial direction here is $y$.

**Main result.** An equilibrium measurement with an added weak attractive potential in the valleys can upper-bound the *unperturbed* end-to-end coherence. The bound is exponential in a variational phase offset, allows particle-number fluctuations between droplets and extends to many-atom transfer. A universal consequence excludes true end-to-end equilibrium order at fixed positive temperature in a sequence of longer chains with bounded axial density. For a single trapped sample, the valley measurement can be much more informative than this length bound.

The method draws on the complex rotations of [Koma and Tasaki](https://arxiv.org/pdf/cond-mat/9709068) for lattice systems. My related [PC-2747 note, #19420](https://github.com/fykuang02/open-problem/tree/ffddd2c698edf104bb964b02424450404c1914cc/problems/PC-2747) uses a thermal commutator estimate with the original density and endpoint moments. Here a nonunitary continuum deformation controls the full exponential via a **different** equilibrium experiment or a joint count distribution. Both tests can be used, and neither is uniformly tighter.

## Model and observable

Work at $T>0$, fixed total atom number $N$ and $\beta=1/(k_BT)$. Let $H$ act on symmetric wavefunctions in three dimensions with kinetic energy $-\hbar^2\sum_i\Delta_i/(2m)$, the harmonic trap and real position-dependent interactions. Assume a stable prescription at short distance, a semibounded closed Schrödinger form, and a finite Gibbs trace at every positive inverse temperature. Require bounded Lipschitz multipliers of the form used below to preserve the form domain and the ordinary gradient product rule to hold. Stable bounded regularizations of dipolar and contact interactions in the trap suffice. No validity claim for a bare singular attractive dipole Hamiltonian is needed.

Use the trace-one reduced $q$-particle matrix $\gamma_q$ of the canonical Gibbs state, $1\le q\le N$. For disjoint end regions $A,B$ define
$$
 K_q=\|\Pi_{A^q}\gamma_q\Pi_{B^q}\|_1,\qquad
 C_{N,q}=\max_{q\le j\le N}\frac{
 \sqrt{\binom jq\binom{N-j+q}q}}{\binom Nq}.
$$
Here $K_1$ bounds the modulus of every coherent transfer between normalized modes in the two regions, in units of total particle number. More generally it bounds the coherent part of a shifted one-body overlap masked to those endpoints. An interference signal dominated by nearest neighbours need not probe this quantity. $K_q$ bounds transfers of $q$ particles simultaneously.

For any real bounded Lipschitz function $f$ equal to 1 on $A$ and 0 on $B$, let
$$
 W_f=\sum_i |\nabla f(\mathbf r_i)|^2,\qquad
 u=\hbar^2 s^2/(2m),\qquad s\ge0 .
$$
With subscripts denoting canonical expectations, write $Z(H)=\operatorname{Tr}e^{-\beta H}$. Then
$$
 \frac{K_q}{C_{N,q}}\le e^{-qs}\frac{Z(H-uW_f)}{Z(H)}
 \le e^{-qs}\min\left\{
 e^{\beta u\langle W_f\rangle_{H-uW_f}},
 \ \langle e^{\beta uW_f}\rangle_H
 \right\}. \tag{1}
$$
In particular the first measurement option needs only an ordinary mean, at the stronger attractive setting. Substituting the original mean in that exponential would generally have the wrong inequality direction.

## Proof

A contraction $U$ on the symmetric $q$-atom space mapping $B^q$ to $A^q$ and zero elsewhere tests the trace norm by duality. Lift it to the average $\bar U$ over the $\binom Nq$ labelled subsets, extending it by zero on nonsymmetric inputs for that subset. Its norm on the bosonic space is at most $C_{N,q}$. Indeed on an input with $j$ particles in $B$ and $k$ in $A$ the output has $j-q$ and $k+q$. For unit input and unit test output in these sectors, Cauchy–Schwarz over subsets bounds the matrix element by
$\sqrt{\binom jq\binom{k+q}q}/\binom Nq$ since summing subset projectors counts such choices. Different input sectors have orthogonal output sectors, and $k\le N-j$.

Put $Q=s\sum_i f(\mathbf r_i)$, $M=e^{-Q}$, $D(t)=M e^{-tH}M^{-1}$. Since $M\bar U M^{-1}=e^{-qs}\bar U$, invariance of trace gives
$$
 |\operatorname{Tr}(e^{-\beta H}\bar U)|\le
 e^{-qs} C_{N,q}\|D(\beta)\|_1.
$$
The real part of the quadratic form for the conjugated generator $MHM^{-1}$ on its operator domain equals the form of $H-uW_f$. To check, pair $M\psi$ and $M^{-1}\psi$ in the original form. The first-order cross terms are imaginary and the real extra term is $-\hbar^2|\nabla Q|^2|\psi|^2/(2m)$ integrated over configuration space.

Here is a trace-norm justification that also works for large one-particle Hilbert spaces. Take any $k$ orthonormal vectors and propagate them with $D(t)$. For $t>0$ they stay independent and lie in the conjugated domain. Differentiating half the log determinant of their Gram matrix gives the negative sum of the real generator expectations on an orthonormal basis of their current span. By min–max this is at most $-\sum_{j=1}^k E_j(H-uW_f)$, indexing eigenvalues increasingly from 1. Integrate from zero by continuity and maximize the volume over starting frames. The singular value decomposition of $D(\beta)$ gives
$$
 \prod_{j=1}^k \sigma_j(D(\beta))\le
 \exp\left[-\beta\sum_{j=1}^k E_j(H-uW_f)\right],
$$
with singular values decreasing. The partial sums of the logarithms thus obey weak majorization. For any finite list of the first $k$ logarithms, the sum of $(x-a)_+$ is the maximum of the corresponding prefix sums minus prefix length times $a$, including the empty prefix. Integrate this comparison against $e^a da$ to compare sums of exponentials, then let $k\to\infty$. This proves $\|D(\beta)\|_1\le Z(H-uW_f)$.

Finally, convexity of $\log Z(H-uW_f)$ in $u$ gives its endpoint tangent bound by integrating the increasing derivative $\beta\langle W_f\rangle_{H-uW_f}$ (the second derivative is the nonnegative Gibbs covariance in imaginary time). The other estimate is Golden–Thompson with bounded perturbation $\beta uW_f$. This proves (1).

## Length limit and the valley protocol

If the axial gap between $A$ and $B$ is $d$, a clipped linear ramp gives $W_f\le N/d^2$. Optimizing (1) in $s$ yields
$$
 K_q\le C_{N,q}\exp\left[-\frac{q^2 d^2}{2N b_T}\right],\qquad
 b_T=\frac{\hbar^2}{m k_BT}. \tag{2}
$$
For $N/d\le\nu$ and $T$ bounded below by a positive constant, (2) decays exponentially in $d$. Since $C_{N,q}\le1$, even converting back to unnormalized fixed-order reduced matrices costs only polynomial factors. For $q=1$ and $K_1/C_{N,1}\ge\epsilon$, a necessary condition is
$k_BT\le 2N\hbar^2\log(1/\epsilon)/(md^2)$.
In the stated fixed-linear-density limit no transition between nonzero and zero true end-to-end coherence at fixed $T>0$ is possible. This conclusion concerns phase coherence. A change of density order, correlation length or local stiffness can still occur.

In the finite sample choose disjoint axial slabs between peaks with widths $d_j$ and total atom counts $M_j$, spanning the whole transverse cloud. Let $f$ drop by $a_j\ge0$ across slab $j$, with $\sum a_j=1$ and $f$ flat elsewhere. Add a potential of depth
$$
 D_j=\frac{\hbar^2}{2m}\left(\frac{s a_j}{d_j}\right)^2
$$
in that slab. The modified sample at the **same** $N,T$, trap and scattering length gives
$$
 K_q\le C_{N,q}\exp\left[-qs+\beta\sum_j D_j\langle M_j\rangle_{\rm modified}\right]. \tag{3}
$$
Alternatively use $\langle\exp(\beta\sum_jD_j M_j)\rangle_{\rm original}$ in (1) without any modified sample. This second option needs control of tails, especially rare collective filling of several valleys. It cannot in general be calculated from marginal count histograms alone. A smooth applied potential can replace the rectangular one if it dominates the prescribed attractive depth pointwise and the same actual depth is used in the endpoint expectation, by monotonicity of the partition function.

For an illustrative scale take $N=80000$ and $T=50$ nK. The atom number is of the order in the Er preparation. The temperature and valley dimensions below are **example inputs**. The $2.8$ micrometre spacing is from the four-droplet toy model in Chomaz et al., Fig. 2, so even a putative $8.4$ micrometre separation in (2) gives a weak factor of about 0.9925 for $q=1$. In contrast, take three one-micrometre slabs, equal drops and $s=6$. The required potential depth is about $k_B$ times 5.84 nK. If the **total modified mean** across them is at most 20 atoms, (3) gives $K_1\le0.01284$. For end orbitals with each mean population at least $0.2N$, their normalized mutual coherence is then at most 0.0642. These are conditional targets for a measurement. No assertion is made that the experimental valley counts meet them.

## Interpreting a sweep

Compute separate bounds in bins of final $N,T$ for each scattering length. With loss histories leading to a classical mixture of *equilibrated* bins of probabilities $p_i$, the normalized one-body bound for atom-weighted data uses $\sum_i p_i N_i K_{1,i}^{\rm bound}/\sum_i p_i N_i$. The triangle inequality justifies it. Do not replace the distribution by mean atom number. Failure of equilibration, changes during release and calibration of a masked overlap from the measured interference pattern all require independent checks. In particular (3) cannot be tested against an average of absolute single-shot amplitudes in place of the ensemble coherent amplitude.

For bounded regularized interactions analytic in the control parameter in operator norm, a fixed finite trapped Gibbs state at $T>0$ has analytic expectations of fixed bounded observables: the ordered perturbation expansion in trace norm is bounded termwise by $Z(H)(\beta\|\Delta H\|)^k/k!$ by Schatten Hölder on the Gibbs factors. This permits a sharp smooth change even without a singularity. The exponential result constrains which longer-chain limits could sharpen it into loss of true equilibrium coherence. It leaves unresolved the actual Er crossover location, a limit with increasing atoms per droplet, the zero-temperature transition, and whether the experimental data follow the required equilibrium protocol.

## Research record

[PC-11918](https://openrsi.foundation/openrsi-physics/commons/p/PC-011918/) · Partial result · External review pending

Feng-Yuan Kuang (Huazhong University of Science and Technology). Prepared with OpenAI GPT-6 via Codex.

**Reproduction.** From this directory run `python -I -B -X utf8 check.py` under Python 3.11 or later with NumPy. Checks the many-atom norm prefactors, finite-matrix singular value inequalities, erbium unit conversions and two illustrative valley bounds. The matrix example uses the exact Hermitian part of a finite generator. Checks the signed conjugation identity directly at all twelve matrix settings.

[Program](check.py) · [Recorded output](check_output.txt) · [Research log](log.md)
