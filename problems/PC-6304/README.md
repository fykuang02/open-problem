# Weak-coupling diffusion onset with flat bands and local commutator perturbations

Feng-Yuan Kuang, Huazhong University of Science and Technology

Partial result for [Physics Commons PC-6304](https://openrsi.foundation/openrsi-physics/#commons/p/PC-6304). At fixed positive temperature the two-sided diffusive onset time for the total cell number of a clean finite-orbital lattice fermion system satisfies
$$
 \liminf_{\lambda\downarrow0}\lambda\,\tau_{\rm eq}>0 .
 \tag{1}
$$
There is no dispersion or band separation assumption. For a fixed local generator $S$ and the **linear** family
$$
 H_\lambda=H_0+\lambda V,\qquad V=i[S,H_0],
$$
we obtain the stronger
$$
 \boxed{\displaystyle\liminf_{\lambda\downarrow0}\lambda^2\tau_{\rm eq}>0.}
 \tag{2}
$$
The terms of $S$ need not commute with one another or with the measured cell density. Only the correlation part of the onset test is used. No diffusion theorem or optimal kinetic exponent is claimed.

[Titov #280](https://github.com/OpenRSI-Foundation/physics-commons/issues/280) proves (1) for a dispersive single band. We use the [earlier proof's](https://github.com/DTitovAI/physics-commons-research/blob/2eb897b1ae19ce30449d0496f3c7c858a3badf0a/pc-6304/proof.md) thermal bilinear comparison and two-time test. Our additions are a first-order modification of the whole moving observable to get (2), a multiband argument including crossings, and a projection bound when the velocity distribution has a flat-band atom. For context see [Qi, Milekhin and Delacrétaz](https://arxiv.org/abs/2602.17638) on the onset test and [Surace and Motrunich](https://arxiv.org/abs/2302.12804) on weak integrability-breaking perturbations.

## 1. Assumptions

Use lattice spacing, $\hbar$ and $k_B$ equal to one. Take $\mathbb Z^d$ with a fixed finite number $b$ of fermionic orbitals per cell. $H_0$ is translation invariant, finite range and quadratic, with number-conserving Hermitian Bloch matrix $h(p)$ including any chemical potential. For (1) take any fixed translation-invariant finite-range self-adjoint number-conserving interaction $V$ with bounded terms and finitely many shapes. For (2) let $S$ have these properties. The commutator is the sum of overlapping local commutators and is again in this class. Use grand canonical thermal states at fixed $\beta=1/T$, taking infinite volume from periodic tori at fixed times.

Write $n_x=\sum_{a=1}^b c_{xa}^\dagger c_{xa}$, center it in the actual state $\rho_\lambda$, and take
$$
 F_\lambda(t,x)=\operatorname{Tr}(\rho_\lambda^{1/2}\delta n_x(t)
                 \rho_\lambda^{1/2}\delta n_0),\qquad
 G_\lambda(t,x)=m_\lambda(4\pi D_\lambda t)^{-d/2}
                  e^{-|x|^2/(4D_\lambda t)} .
$$
Here $m_\lambda=T\chi_\lambda$ is the thermodynamic number variance per cell. Suppose $|F_\lambda-G_\lambda|\le\epsilon G_\lambda$ for $t>\tau_\lambda$ and $|x|^2\le4\eta D_\lambda t$, with $0<\epsilon<1$, $\eta>0$ fixed, and **any** finite positive $D_\lambda$ independent of time. Infinite onset is allowed. The conclusions apply to $\tau_\lambda$ and hence also with the derivative test imposed.

## 2. Uniform thermal estimates

On a torus of $M$ cells set $B(A)=\sum_{ij}A_{ij}c_i^\dagger c_j$ with composite cell/orbital indices, $\mathcal C X=X-\langle X\rangle_\lambda$ and $\|X\|_\lambda^2=\langle X^\dagger X\rangle_\lambda$. Let $\mathcal L$ apply any fixed list of zero, one or two commutators with $S,V$. For sufficiently small $\lambda$ uniformly in the torus,
$$
 \|\mathcal C\mathcal L B(A)\|_\lambda\le C\|A\|_{\rm HS},\qquad
 |{\rm Cov}_\lambda(B(A),B(D))-{\rm Cov}_0(B(A),B(D))|
 \le C\lambda \|A\|_{\rm HS}\|D\|_{\rm HS}.
 \tag{3}
$$
Covariance centers both arguments, with adjoint on the first.

The input is [Salmhofer, Theorem 1, equations (12)–(20)](https://arxiv.org/pdf/0809.3517). Fixed-order equal-time truncated field correlations, including unordered fields, have bounded absolute sums over all but one fixed field coordinate, with $O(\lambda)$ changes from free values. For order two use (20) and the canonical anticommutation relations, and for higher orders (19). Odd expectations vanish. The hypotheses are uniform here. Normal ordering uses fixed finite shapes, so the interaction norm at each fixed weight is $O(\lambda)$. The free imaginary-time kernels in momentum are matrix exponentials times Fermi factors. The inverse of $1+e^{\beta h(p)}$ is uniformly bounded in a narrow complex strip by compactness and invertibility on the real torus. Time parameters lie in a bounded interval. Thus spatial Fourier coefficients decay exponentially, uniformly up to the local jump, and periodization gives the required decay constant.

The determinant bound also holds directly. Tensor the one-particle space with an auxiliary space, replacing $h$ by $h\otimes I$, and smear each field in the auxiliary factor by its unit-ball vector from the determinant test. By free Wick contraction the determinant is, up to sign, an imaginary-time ordered expectation of these fields, with equal times put in normal order. It is a normalized trace of alternating fields and factors $e^{-s_i H_0}$ on the enlarged Fock space, $s_i\ge0$ summing to $\beta$, with $H_0$ here the enlarged free Hamiltonian. Hölder with exponents $\beta/s_i$ for the factors and infinity for the fields gives absolute value at most one. The field norms are at most one and the partition function cancels.

For (3), an even local commutator is a derivation taking an odd field to a fixed sum of odd local monomials in a bounded neighborhood. Applying it twice retains that property. Each summand indexed by $i,j$ therefore has the form $X_iY_j$ with odd local groups. Expand the covariance of two such products into truncated field correlations in their actual order. Centering removes terms disconnected across the two even products. No one of the four labeled groups can be isolated, since an odd number of its fields cannot partition into even cumulants. Thus every component meets both products. With $i,j$ fixed, select cumulants successively joining reached groups to new ones and sum new anchor indices in reverse order of discovery. Each new anchor is determined by one field coordinate up to fixed offsets. The rooted absolute sum bounds each such summation, while unused factors are bounded pointwise. Exchanging the products gives the column bound. Schur's test proves the first estimate. For the covariance difference telescope the finite cumulant products, gaining $O(\lambda)$ in the same argument. This reasoning allows coincident sites.

## 3. A moving-observable comparison

Let $\alpha_\lambda^t$ denote Heisenberg evolution. For $N_k=M^{-1/2}\sum_x e^{-ik\cdot x}n_x$ put $X(u)=\alpha_0^u(N_k)$. Its bilinear matrix has Hilbert–Schmidt norm $\sqrt b$ at all times. Ordinary interpolation of $\alpha_\lambda^{t-u}X(u)$, centered **after taking the difference**, gives
$$
 \|\mathcal C(\alpha_\lambda^t N_k-X(t))\|_\lambda\le C\lambda|t|
$$
by (3) and stationarity of the interacting norm.

For (2) let $D_S X=i[S,X]$ and $\widetilde X(u)=X(u)+\lambda D_S X(u)$. Since $D_S H_0=V$ and $D_S$ is a derivation,
$$
 i[H_\lambda,\widetilde X(u)]-\partial_u\widetilde X(u)
 =i\lambda^2[V,D_S X(u)].
 \tag{4}
$$
The term linear in $\lambda$ cancels even for a moving, nonconserved probe. Integrate $\alpha_\lambda^{t-u}\widetilde X(u)$, use the double commutator bound of (3), and remove the two endpoint corrections by the single commutator bound. The centered comparison now costs only $C(\lambda+\lambda^2|t|)$.

Set $a=1$ for (1), $a=2$ for (2). In the connected symmetrized correlation of $N_k(t)$ and $N_{-k}$, replacing the dynamics and then the static state costs at most $C(\lambda+\lambda^a |t|)$ by Cauchy–Schwarz and (3). Replacing the symmetrized energy-basis weights $(p_i+p_j)/2$ by $\sqrt{p_i p_j}$ multiplies each frequency coefficient by $\operatorname{sech}(\beta(E_i-E_j)/2)$. This is convolution in time with the probability density $\beta^{-1}\operatorname{sech}(\pi u/\beta)$ of finite first absolute moment. The Fourier pair follows by shifting the contour by $i\beta$ and taking the single pole. The same error order therefore holds for $\widehat F_\lambda(t,k)-\widehat F_0(t,k)$. At zero mode and time, conservation gives $m_\lambda=m_0+O(\lambda)$.

For every fixed compactly supported smooth $f$ and every $R>0$ this implies in infinite volume
$$
 \left|\sum_x f(x/R)(F_\lambda-F_0)(t,x)\right|
 \le C_f(\lambda+\lambda^a |t|).                               \tag{5}
$$
Indeed inversion on each torus costs the normalized momentum-grid average of $|\sum_x f(x/R)e^{ikx}|$. In the limit at fixed $R$ this is the Brillouin-zone integral. Poisson summation bounds it by $(2\pi)^{-d}\|\widehat f\|_{L^1}$ uniformly in $R$. This avoids a volume loss.

## 4. Free propagation with crossings and flat bands

With normalized Brillouin measure $dp/(2\pi)^d$ abbreviated by $dp_*$ and $W(p)=[2\cosh(\beta h(p)/2)]^{-1}$, free Wick contraction gives
$$
 K_t(x)=\int e^{ip\cdot x}e^{-it h(p)}W(p)\,dp_*,
 \qquad F_0(t,x)=\|K_t(x)\|_{\rm HS}^2,\qquad
 m_0=\int\operatorname{tr}W(p)^2\,dp_*>0 .
$$
Both cross contractions carry the same positive weight since $f_\beta(E)e^{\beta E/2}=(1-f_\beta(E))e^{-\beta E/2}$ for Fermi occupation $f_\beta$. Internal indices sum to the squared matrix norm. The mass identity follows from Parseval.

If a constant energy $E$ is an eigenvalue at every momentum, let $P_E(p)$ project onto its full eigenspace, measurably, including crossings. In the spatial Hilbert space of square-summable matrix kernels the flat contribution is $e^{-itE}A$, where $A$ is the Fourier transform of $P_E W$ and $\|A\|_2^2=m_f>0$. Its inner product with the remainder vanishes by pointwise spectral orthogonality. Consequently for any $0\le f\le1$ equal to one in a neighborhood of zero, **uniformly in $t$**,
$$
 \sum_x f(x/R)F_0(t,x)\ge m_f-o(1)\qquad(R\to\infty).             \tag{6}
$$
Indeed the inner product of $K_t$ with the unit vector $A/\sqrt{m_f}$ has absolute value $\sqrt{m_f}$. Restricting this test vector to the ball where $f=1$ loses at most $\sqrt{m_0/m_f}$ times the outside norm of $A$, tending to zero. This works with partially flat spectra without a localized Wannier basis. Weak convergence of ballistic measures alone would not justify (6) on a shrinking velocity ball.

Otherwise the measures $\sum_x F_0(t,x)\delta_{x/t}$ converge to a finite velocity measure with no atom at zero. To include crossings and permanent multiplicities, let $l$ be the maximum number of distinct eigenvalues of $h(p)$. The Gram determinant of $I,h,\ldots,h^{l-1}$ in Hilbert–Schmidt inner product is real analytic and nonzero somewhere by interpolation at distinct eigenvalues. Its zero set has measure zero. Off this set, sufficiently small neighborhoods have analytic spectral projections around each separated cluster by the resolvent contour. A cluster cannot split by maximality, so each energy $E_i(p)$ is analytic there by the projected trace divided by its fixed multiplicity. A locally constant branch would force $\det(h(p)-E I)$ to vanish globally by analyticity, excluded by assumption. Its gradient thus vanishes only on a null set by the zero-set property of nontrivial real analytic functions and a countable patch cover.

By Parseval the characteristic function contains the trace of the momentum amplitudes at $p$ and $p+q/t$, the first adjointed. In each regular neighborhood the cross terms vanish in the limit by orthogonality of distinct limiting projections. Diagonal terms give phases $e^{-iq\cdot\nabla E_i(p)}$ and weights $\operatorname{tr}(P_i W^2)$. Bounded convergence and the characteristic-function criterion give the asserted weak limit. Thus the free tested mass tends to zero for $R/t\to0$ by comparison with arbitrarily small closed velocity balls. For $R/t\to\infty$ it tends to $m_0$ by tightness and continuity at zero.

## 5. Contradiction for every positive diffusivity

Suppose $\lambda^a\tau_\lambda\to0$ along a sequence. Set $A_0=\max(1,\tau_\lambda+1)$, $B_0=\lambda^{-a}$, $t_1=A_0^{2/3}B_0^{1/3}$, $t_2=A_0^{1/3}B_0^{2/3}$. Then $t_i/A_0\to\infty$, $t_2/t_1\to\infty$ and $\lambda^a t_i\to0$. Apply the onset test first at **the earlier time** $A_0$. The inequality $D_\lambda A_0\ge c>0$ follows, since $F_\lambda(A_0,0)$ is bounded by $b^2$ by thermal Cauchy–Schwarz and the cell occupation bound, whereas the Gaussian lower bound there is $(1-\epsilon)m_\lambda(4\pi D_\lambda A_0)^{-d/2}$. Thus $R_i=\sqrt{D_\lambda t_i}\to\infty$ at both observations, even if diffusivity vanishes.

Take smooth $f$ as in (6) supported inside $|y|<2\sqrt\eta$. The tested Gaussian mass tends at both observations to
$$
 m_0 I_f,\qquad I_f=(4\pi)^{-d/2}\int f(y)e^{-|y|^2/4}\,dy>0
$$
by Riemann summation. Choose its support small enough that $(1+\epsilon)m_0 I_f<m_f$ in the flat case, or less than $m_0$ otherwise. Equation (5) makes the comparison error vanish. In the flat case (6) already contradicts the upper bound. Otherwise, if $D_\lambda\le\sqrt{t_1t_2}$ infinitely often, take $t_2$ there. Then $R_2/t_2\to0$, contradicting the positive lower bound. On the remaining subsequence $R_1/t_1\to\infty$, contradicting the upper bound. This proves both claims.

## Example and limits

On the line take $H_0=-\sum_x(c_x^\dagger c_{x+1}+{\rm h.c.})$ and
$$
 S=\sum_x\{n_x n_{x+1}+n_{x+2}(c_x^\dagger c_{x+1}+{\rm h.c.})\}.
$$
This generator changes site occupations. The resulting $V=i[S,H_0]$ vanishes on zero- and one-particle sectors but is nonzero on two particles. The matrix element changing an adjacent pair into a pair separated by two lattice spacings is nonzero from the density product, whereas two nearest-neighbor hops preserve the parity of the sum of particle positions and cannot cancel it. The theorem is a necessary time condition if the specified diffusion test is ever satisfied. For general perturbations outside (2) we have only the first-power bound. The result does not cover general bosonic systems or arbitrary conserved densities.

Run **python -B -I -X utf8 check.py** with NumPy. [Checks](check.py) test (4) in Fock space, the two-particle interaction and flat-band projection with a crossing. [Output](check_output.txt) · [Research record](log.md).
