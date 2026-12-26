# PC-8633 · Equilibrium subtraction for the interacting lead-voltage response

**Proposed solution of the [weak-interaction problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-008633/).** Write $I_j(v,w)$ for the current with lead potentials $v$ and incoming chemical potentials $\mu+w_k$, at the same finite inverse temperature $\beta$. We prove
$$
 I_j(v,0)=D_w I_j(0,0)\,v+o(|v|).
 \tag{1}
$$
Consequently the requested Green–Kubo identity holds, with no time-reversal assumption. The weak-coupling regime used here is the convergent scattering construction in the question. We specify the threshold below. Existence of a stationary state alone would not justify the argument.

[Cornean, Moldoveanu and Pillet (CMP), Theorem 3.1, Remarks 2 and 4–6](https://arxiv.org/pdf/1305.4410#page=13) supply the incoming-state formula, the **partitioned** response formula and the precise question. We use the estimates of [Jakšić, Ogata and Pillet (JOP), Theorem 1.1 and (1.5)](https://web.ma.utexas.edu/mp_arc/c/07/07-1.pdf#page=3) underlying that construction. The new step is to subtract a zero current at the **same** mechanical bias. This needs only continuity in $v$ of the incoming density response. In particular a derivative of a scattering map through coincident spectral thresholds is unnecessary.

## 1. A family with zero current

Let $h_v$ be the coupled one-body Hamiltonian and $h_{R,v}=\bigoplus_k(h_k+v_k)$ the decoupled leads. Put
$$
 P(w)=\bigoplus_k (1+\exp(\beta(h_k-\mu-w_k)))^{-1}.
$$
Write $\omega_P$ for the gauge-invariant quasi-free state on the reservoir CAR algebra with covariance $P$. The incoming one-body map in the convention for observables is
$$
 U_v=\lim_{t\to\infty}e^{-it h_{R,v}}\Pi_R e^{it h_v}
$$
strongly, with $\Pi_R$ the projection onto the leads. Write $\gamma_{U_v}$ for its action on creation and annihilation operators. By CMP, the interacting incoming isomorphism is $\mathcal S_v=\gamma_{U_v}\circ\varsigma_v$, with $\varsigma_v$ the interaction morphism of their (4.6). In particular
$$
 I_j(v,w)=\omega_{P(w)}(\mathcal S_v(J_j)).
 \tag{2}
$$
The current operator is fixed because the electrostatic potentials commute with the lead numbers. The coupled equilibrium preparation of the question gives exactly (2) at $w=0$ by the switching and initial-state result of CMP.

At $w=-v$ the covariance is the common-$\mu$ Fermi function of $h_{R,v}$. The isomorphism intertwines the biased interacting dynamics with the biased free reservoir dynamics and respects gauge. Thus (2) is the unique equilibrium state at these parameters, evaluated on the current. Uniqueness follows by transport of the unique finite-temperature free CAR KMS state. In this state
$$
 I_j(v,-v)=0 .                                                   \tag{3}
$$
Indeed truncate each lead with a free end. In finite volume the current off a whole lead is a commutator with its number operator, so its Gibbs expectation vanishes by cyclicity. Any local limit of these Gibbs states is KMS for the biased dynamics including the chemical-potential term. To see this, the one-body truncations converge strongly, uniformly bounded, hence so do their real-time exponentials on compact times. The CAR dynamics converge in norm on local observables by the CAR norm bound and the finite-time Dyson series for the bounded sample interaction. The KMS identity passes first on Gaussian real-time smears of local observables, whose analytic continuations are obtained by shifting the Gaussian and are dominated on the KMS strip. These smears form a dense analytic test family. Uniqueness identifies the limit. This proof permits magnetic phases inside the sample.

## 2. Local propagators at moving thresholds

For finitely supported $f,g$ we have on a sufficiently small closed bias neighborhood
$$
 |\langle f,e^{it h_v}g\rangle|\le C_{f,g}(1+|t|)^{-3/2},
 \qquad
 \langle f,e^{it h_v}g\rangle\to\langle f,e^{it h_0}g\rangle
 \quad(v\to0).
 \tag{4}
$$
The point of uniformity is to allow band edges to meet. Here are details for the tight-binding leads of the question. With lead hopping magnitude $c$, the endpoint resolvent for $(z-h_k)^{-1}$ is
$$
 g_0(z)=(z-\sqrt{z^2-4c^2})/(2c^2)
$$
with square root asymptotic to $z$, by removing the end site. A common lead onsite energy may be absorbed into the energy origin. Each fixed lead site is a polynomial in $h_k$ applied to the end site by the Jacobi recurrence. Thus all fixed-site free resolvent entries are polynomials in energy and $g_0$, evaluated at $z-v_k$. Schur complementation expresses the sample resolvent as the inverse of
$$
 z-h_S-\sum_k g_0(z-v_k)\,|d_k\rangle\langle d_k|,
$$
where $d_k$ includes the contact hopping. All other fixed-site entries follow by the block inverse formula. By the no-resonance assumption and continuity, the inverse is uniformly bounded for real boundary values over the compact energy and bias ranges of interest. The local spectral density, given by the jump across the axis, is continuous, compactly supported and piecewise smooth. Indeed continuous resolvent boundary values here also give local uniform bounds from the upper half-plane, so Stone inversion has no singular part.

Writing $d_e=|E-e|$ for distances to the finitely many shifted band edges, the first two energy derivatives of the spectral density off these edges have bounds
$$
 C(1+\sum_e d_e^{-1/2}),\qquad C(1+\sum_e d_e^{-3/2})
$$
by differentiation, bounding cross products by sums of squares. Integrate the Fourier transform once by parts. In the union of the $|t|^{-1}$-neighborhoods of all edges the integral of the absolute first derivative is $O(|t|^{-1/2})$. In the complement integrate once more by parts. Boundary terms and the integral of the absolute second derivative before the second division by $|t|$ are $O(|t|^{1/2})$. This proves the decay uniformly, without a lower bound on separations. Pointwise convergence follows from the bounded one-body perturbation.

In particular $U_v$ is strongly continuous. On every local vector the derivative in $t$ of its approximant above has norm bounded by a constant times the sum of sample amplitudes of $e^{ith_v}$ on that vector. Equation (4) gives uniform convergence at infinity. Use density and contractivity to conclude. The same argument gives continuity about any nearby bias.

## 3. Continuity of the incoming response

For clarity we detail the weak-interaction bound and its use. Absorb a constant into $\xi$ to write the sample interaction as a sum of $K$ products of at most $b$ creation-annihilation pairs, with all one-body factors of norm at most one, as in JOP (1.2)–(1.3). Apply the argument separately to the two monomials of each contact current, also taking out fixed scalars. Let $\ell_0(v)$ be the integral over $t\ge0$ of the largest absolute propagator matrix element between interaction factors. Let $\ell(v)$ also allow a current factor in the second slot. These integrals are continuous by (4). The JOP scattering threshold in this normalization is
$$
 \Lambda(v)=\frac{1}{2bK\ell_0(v)}
 \begin{cases}
 1 & b=1,\\
 (2b-2)^{2b-2}/(2b-1)^{2b-1} & b>1.
 \end{cases}
$$
We work strictly inside the small-coupling interval, so some $r>|\xi|$ lies below $\Lambda(v)$ throughout a possibly reduced neighborhood. The sufficient bound in [CMP, Section 4.2](https://arxiv.org/pdf/1305.4410#page=21) uses a dispersive majorant for these integrals in the same JOP construction. Equivalently the proof works whenever the absolute expansion estimate below holds at a common larger radius. The zero interaction needs no threshold.

The expansion (4.10) of CMP consists of time-ordered nested commutators of backward free evolutes of the interaction with the contact monomial. At order $n\ge1$ put $0<t_1<\cdots<t_n$. Translating all times by $t_n$ gives the ordering of JOP Theorem 1.1 with $n$ interactions, the last at zero. The CAR commutator expansion gives words $F_{n,p}$ multiplied by scalar coefficients $G_{n,p}$ satisfying
$$
 \deg F_{n,p}\le 2+2n(b-1),\qquad
 \sup_v \sum_{n\ge1} r^n\sum_p\int |G_{n,p}(v,\mathbf t)|\,d\mathbf t <\infty .
 \tag{5}
$$
Here degree counts individual fields. The second assertion follows from JOP (1.5), since $\ell$ is bounded and $r/\Lambda$ stays below one. Translating the words back and applying $\gamma_{U_v}$ leaves the coefficients unchanged. All field vectors still have norm at most one. Equation (5) is used with a supremum *outside* the series.

For each fixed word, differentiating its expectation in $w_k$ by the quasi-free pairing rule marks one contracted pair. After that pair is fixed the remaining sum is, up to sign, the expectation of the word with those fields removed, of modulus at most one by the CAR norm bound. The derivative of the chosen pair is bounded by $\|\partial_{w_k}P(w)\|\le\beta/4$, also for a contraction using $1-P$. The derivative bound for degree $d$ is therefore $\binom d2\beta/4$. It is continuous in $(v,w)$ at fixed times by strong continuity of $U_v$ and norm continuity of $P$ and its derivative.

At each fixed order, an integrable majorant uniform in $v$ follows directly from the same CAR expansion. Commuting an even interaction word past the existing word leaves the sum of single cross contractions times shortened words, by anticommuting the individual fields. At step $i$ the contraction joins the new interaction at $t_i$ to an earlier one at $t_j$, $j<i$, or to the current at $t_0=0$. Each history is bounded by a fixed-order constant times a product of factors $(1+t_i-t_j)^{-3/2}$ by (4). These products are integrable by successively integrating the latest variable. Thus each integrated derivative is jointly continuous. Finally (5) bounds the tail of the differentiated series at $|\xi|$ by a constant times
$$
 \sup_{n\ge n_0}(1+n)^2(|\xi|/r)^n \longrightarrow 0.
$$
Differentiation is justified and $D_w I_j$ is jointly continuous. The use of the remaining word after a marked contraction avoids a factorial from taking absolute values of individual Wick pairings.

## 4. Identification of the response

Use (3) and integrate along the chemical-potential segment at fixed bias,
$$
 I_j(v,0)=\int_0^1 D_w I_j(v,-sv)\,v\,ds .
$$
Joint continuity proves (1). At $v=0$, $D_w$ is exactly the partitioned chemical-potential derivative. Multiplying CMP (3.7) by $\beta$ gives
$$
 \left.\partial_{v_k}I_j(v,0)\right|_{v=0}
 =\lim_{T\to\infty}\int_0^T ds\int_0^\beta d\theta\,
 \langle J_j(s)J_k(i\theta)\rangle_{K_0}^{\beta,\mu}.
$$
The imaginary-time factor has the equilibrium KMS meaning. The sign follows from using $+v_kN_k$ in the Hamiltonian and current out of the lead. No interchange of a bias derivative with an improper time integral was assumed.

Run `python -B -I -X utf8 check.py` with NumPy and SciPy. The [check](check.py) tests equilibrium cancellation with a magnetic loop, the contraction derivative and the sign of the bias on a soluble scattering example. [Output](check_output.txt) · [Record](log.md).

## Reproducing the local checks

Run the following command in this directory with python 3.14.0, numpy 2.4.3, scipy 1.17.1, threadpoolctl 3.6.0. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
