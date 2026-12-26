# PC-6270 · A six-wave Toda action channel and an obstruction to predicting harmonic entropy

## Findings

* I obtain a nonzero action-space matrix element of the quartic perturbation on actual **nonlinear** Toda resonances near zero energy. For a four-to-two family with $3\mid N$ the normalized six-leg coefficient is exactly **13**. This family changes pair totals and phonon number, but it is disconnected by itself.
* I derive the finite-window collision operator in exact Toda actions and give quantitative conditions for the corresponding action diffusion to predict an inverse-square passage time. The kinetic limit under deterministic evolution of a typical random-phase ensemble is **not proved**.
* For homogeneous low-band ensembles as broadly stated, harmonic entropy cannot in general be recovered from even the whole time history of the **weak thermodynamic Lax distribution**. I construct two families with the same limiting local process and weak spectra. One never passes the requested threshold. The other passes in bounded time uniformly as $g\to0$. The example has exactly band-limited initial harmonic energies and fixed specific *full* energy. It uses coherent rare compressions, outside the usual weak, random-phase preparation.

The distinction between the integrable coordinates and the measured ones arises in [Fu et al., the discussion after Fig. 2](https://arxiv.org/pdf/2603.23347). See also [the perturbed Toda simulations](https://arxiv.org/abs/1901.04245), [Lax dynamics](https://arxiv.org/abs/2504.15919) and [the kinetic review](https://arxiv.org/abs/2606.01358). An empirical eigenvalue measure discards mode-by-mode information. My obstruction does not apply to all possible finer action data, such as the exact pattern of closed gaps at finite size.

Section 5 adds a separate random-phase construction with all initial energy kinetic. It requires a low-frequency band very close to half the modes. The near-threshold band and the dilution of the harmonic fraction in §4 are distinct limitations.

## 1. A collision operator on the actual action coordinates

Remove total momentum and center of mass. Take canonical Toda coordinates $I,\theta$ as in [Henrici and Kappeler, Theorem 1.1](https://arxiv.org/pdf/0802.4252), with $I_j$ equal to half the squared modulus in a canonical real coordinate pair. Write
$$
 H=h(I)+gW(I,\theta),\qquad
 W=\frac1{4\varepsilon}\sum_l r_l(I,\theta)^4,\qquad
 \Omega=\nabla h,\qquad g=\eta\varepsilon .
$$
The scale $\varepsilon$ here is a fixed parameter. All Fourier coefficients $W_m$ below are normalized torus averages with phase $e^{-im\cdot\theta}$. By [Henrici, Theorem 1.6](https://arxiv.org/pdf/1312.5612), a one-site shift leaves $I$ fixed and shifts the angles by $2\pi j/N$ up to orientation convention. Thus $\sum j m_j=0\bmod N$ is necessary.

Let $K_L^g$ propagate an action density by lifting with uniform angles, evolving by the full Hamiltonian over time $L$, then marginalizing. On smooth densities with compact support in the interior, for fixed $N,L$,
$$
 K_L^g F= F+g^2 L\,\mathcal A_L F+O_{L^1}(C_{N,L,F}|g|^3),\quad
 \mathcal A_L F=\nabla_I\cdot(D_L\nabla_I F),
$$
$$
 D_L=\sum_{m\ne0}|W_m|^2\,m m^T\,
            \frac{1-\cos(L m\cdot\Omega)}{L(m\cdot\Omega)^2}.               \tag{1}
$$
Use $L/2$ at exact resonance. The associated closed finite-window kinetic approximation is $\partial_\tau F=\mathcal A_L F$, $\tau=g^2t$. Boundary conditions and the large-$N,L$ limit require control beyond this local expansion.

Indeed the density Liouville generator is $-\Omega\cdot\partial_\theta+g B$, with $B=\partial_\theta W\cdot\partial_I-\partial_I W\cdot\partial_\theta$. The first projected insertion vanishes. For a test $\varphi(I)$ integrate the outer $B$ by parts in the second insertion. This gives the negative pairing of $\nabla\varphi,\nabla F$ through the angular covariance of $\partial_\theta W$ with its free translate at lag $s$, integrated with weight $L-s$ on $[0,L]$. Its Fourier series gives (1), including the drift inside the divergence. The remainder follows from differentiating the finite-time density flow three times on a compact enlargement of its support. Smoothness for sufficiently small $g$ at fixed $L$ suffices. This estimate supplies no uniform error bound when $L$ or $N$ grows.

Each regular resonance contributes in the distributional $L\to\infty$ limit with weight $\pi|W_m|^2/|\nabla(m\cdot\Omega)|$ on its surface, by the coarea formula and the integral of $(1-\cos u)/u^2$. This is a weak limit of coefficients tested against smooth compact functions. I do not replace a diffusion at a fixed point in action space by diffusion on a delta measure. In particular a regular surface has zero volume even if its coarea weight is positive.

## 2. A channel that does more than exchange right and left waves

Put $N=3d$, $0<k<d/2$ integral. The incoming labels are $k,-k,d-k,-(d-k)$ and the outgoing labels $d+k,-(d+k)$, taken modulo $N$. Choose $m$ equal to plus one on the incoming and minus one on the outgoing labels. Conjugating the Fourier coefficient gives the same rate. These are six distinct labels. The frequencies $\omega_j=2|\sin(\pi j/N)|$ obey $\omega_k+\omega_{d-k}=\omega_{d+k}$. The harmonic resonance is the familiar type of cyclotomic relation studied in [Bustamante et al.](https://arxiv.org/abs/1810.06902). The question here is whether the **perturbation written in Toda coordinates** couples it.

At fixed $N$ for small positive actions $I=O(\lambda)$,
$$
 |W_m|=\frac{6\cdot 13}{N^2\varepsilon}
             \prod_{j:\,m_j\ne0}\sqrt{\omega_j I_j/2}
             +O_N(\lambda^4/\varepsilon).                               \tag{2}
$$
The error is an absolute error. Moreover $m\cdot\Omega=0$ contains an interior regular patch arbitrarily close to the origin on which $W_m\ne0$. In fact [the periodic Toda normal form](https://arxiv.org/abs/nlin/0609045) gives at unit coupling
$h=\mathrm{const}+\omega\cdot I+\sum I_j^2/(4N)+O_N(|I|^3)$.
Hence $\nabla(m\cdot\Omega)(0)=m/(2N)$. Choose a strictly positive tangent vector $a$ orthogonal to $m$, for instance one on the incoming and two on the outgoing labels, and one elsewhere. Solve for $I=\lambda a+O_N(\lambda^2)m$ by the implicit function theorem. Then (2) is strictly positive for small $\lambda$. This proves a positive contribution to the quadratic form in (1) against test gradients not orthogonal to $m$ on that patch.

### Calculation of (2)

A linear traveling component of the stretch has modulus $\sqrt{\omega_j I_j/(2N)}$. This follows by unitary Fourier transformation of $q,p$ and multiplication of the position mode by $e^{2\pi i j/N}-1$. The shift characters distinguish the two traveling modes of equal frequency. Thus the linear part of the Birkhoff coordinates has this normalization up to phase and reversal of all signs of momentum.

Use the six external traveling factors with spatial labels $q_i=\pm k,\pm(d-k),\pm(d+k)$ respectively and signed frequencies $f_i=\omega_k,\omega_k,\omega_{d-k},\omega_{d-k},-\omega_{d+k},-\omega_{d+k}$. Reversing the momenta within a pair has no effect. Define
$$
 R_S=\frac{\omega_{\sum_{i\in S}q_i}^2}
              {\omega_{\sum_{i\in S}q_i}^2-(\sum_{i\in S} f_i)^2},
 \qquad R_S=0\quad\text{if } \sum_{i\in S} q_i=0\bmod N .
$$
For pair and triple subsets these prescriptions are unambiguous. Distinct non-opposite pair momenta give strict three-wave triangle inequalities by chord geometry. For a triple with one of each frequency, the signed frequency sum is zero. A triple with a full momentum pair has total momentum equal to that of its remaining leg, and $|2 f_i+f_j|\ne |f_j|$ since the three magnitudes are distinct. The zero stretch Fourier coefficient is fixed exactly.

To extract a square-free monomial, ignore all terms containing a factor $z_j\bar z_j=I_j$ in the complex canonical coordinates. Such factors cannot occur in this six-leg monomial and in particular the nonlinear frequency corrections do not enter its recursion. The exact Toda stretch equation in Fourier space is
$$
 \ddot r_q=-\omega_q^2(r-r^2/2+r^3/6-\cdots)_q .
$$
Expanding the analytic inverse Birkhoff map, the mixed coefficient for a pair divided by its two linear factors is $R_S$. For a triple the corresponding ratio is $R_S(\sum_{P\subset S,\,|P|=2}R_P-1)$. This follows by collecting the products of a quadratic term with the remaining leg, and the six permutations in the cubic term. There is no choice of a free homogeneous term because the indicated denominators do not vanish for nonzero momentum.

The quartic vertex can use either a triple and three singles, or two disjoint pairs and two singles. Each unordered partition occurs $4!$ times. With $x=\pi k/N$, I get
$$
 \begin{aligned}
 A&=\sum_{|S|=3} R_S\left(\sum_{P\subset S,\,|P|=2}R_P-1\right)
      =4+9/\sin^2(3x),\\
 B&=\sum_{\{P,Q\}:\,|P|=|Q|=2,\ P\cap Q=\varnothing}R_P R_Q
      =-9\cot^2(3x).
 \end{aligned}                                                         \tag{3}
$$
Thus $A+B=13$. Retaining either partition alone even gives the wrong low-momentum behavior. Summing over sites gives $6N/\varepsilon$ times the product of the six linear stretch amplitudes times 13. Additional contributions to this angle coefficient require at least one additional conjugate pair, proving (2).

Here is a finite polynomial verification of (3), implemented in [check.py](check.py). Substitute $\cos x=(1-3t^2)/(1+3t^2)$ and $\sin x=2\sqrt3 t/(1+3t^2)$. The functions $\cos u$ and $\sin u/\sqrt3$ are rational functions with rational coefficients for angles $u=\pm x,\pm(\pi/3-x),\pm(\pi/3+x)$. Clearing the square of the common denominator for each factor gives numerator and denominator degrees at most $4|S|$ for $R_S$. Use the product of all 15 pair and 20 triple denominators, omitting identically zero-momentum terms, and the extra denominator for $\sin^2(3x)$. No term repeats a subset. The cleared differences have degree at most $15\cdot8+20\cdot12+12=372$. Exact agreement at 373 distinct points $t=i/4000$ in $0<x<\pi/6$ proves both identities.

This channel changes the **total** action in each of the three affected frequency bins, unlike a pairing exchange, and changes $\sum I_j$. But each $k$ connects only its own three frequency magnitudes. Seeding only the lowest modes cannot populate the whole band by this family. The rate calculation is local in actions at fixed size and does not establish a nonzero thermodynamic relaxation gap.

## 3. Sufficient conditions for an inverse-square passage

For clarity here are sufficient estimates linking (1) to the specified observable. They expose two separate possible failures of a rate-only prediction. Take a sequence with $N,L$ possibly increasing, $s=g^2 L\to0$, and let $F(\tau)$ solve the finite-window diffusion. Let $f_j$ be the actual action marginals at the block ends $jL$. The following are conditional criteria, not assertions about random phases.

1. Up to fixed kinetic time $b$, suppose the initial action error plus $\sum_{js<b}\|f_{j+1}-K_L^g f_j\|_1$ tends to zero. This sum tests memory discarded by lifting with uniform angles. Suppose the accumulated one-step consistency errors $\sum_{js<b}\|K_L^g F(js)-F((j+1)s)\|_1$ vanish as well. For smooth interior approximations the latter follows if $|g|\,\sup C_{N,L,F}/L+s\sup\|\partial_\tau^2 F\|_1\to0$ with the expansion valid on these blocks. Then $\sup_j\|f_j-F(js)\|_1=o(1)$ by the $L^1$ contraction of the transition kernel. Total variation can be used for action measures. Singular exact-energy ensembles may need a weaker topology and new estimates.
2. Form the harmonic readout $A_n(I)=\int (|\widehat p_n|^2+|\widehat r_n|^2)\,d\theta/2$ with normalized angle measure and unitary DFT. Average the vector $\int A_n F(\tau)\,dI$ from zero to the observation time on the kinetic clock, then normalize by its sum. Require the corresponding lift from the actual action marginals to control the measured running averages, including angle errors, block interpolation and concentration if studying individual realizations. A concrete sufficient accuracy is $o(1/\log N)$ in $\ell^1$ of normalized weights uniformly on the times tested. For the marginal comparison alone it suffices that the error in item 1, times a bound on $\sum A_n$ divided by the minimal average total harmonic energy, be $o(1/\log N)$. The entropy error is then $o(1)$ by the finite-alphabet continuity inequality.
3. Suppose the predicted effective fraction is uniformly below $1/2$ with a margin through some fixed kinetic time $a>0$ and above with a margin at $b>a$. If the comparison holds only away from time zero one also needs exclusion of earlier microscopic passages. Then the measured first time lies between $a/g^2$ and $b/g^2$. With convergence to a continuous strictly crossing profile the rescaled first time converges to its first crossing provided the pre-crossing separation is uniform on compact earlier intervals.

A sufficient mixing test for the late margin in item 3 is convergence of the lifted **running** harmonic density to the flat vector, with mean square relative deviation strictly below one. Indeed for $M=N-1$ weights $p_n$ the effective fraction is at least $(M\sum p_n^2)^{-1}$. A uniform Poincaré gap of the collision form on the accessible sector and a bounded readout into the mean square norm give an $O(1/b)$ running error for bounded initial density deviations in the invariant $L^2$ norm, by integrating exponential decay. This requires a flat stationary readout and bounded normalization away from zero. The unperturbed microcanonical ensemble does give a flat harmonic readout since stretch and momentum covariances are separately permutation invariant subject to their zero sums. A gap on a sector with a different stationary readout need not suffice. In particular, an additive invariant with gradient orthogonal to every active $m$ obstructs mixing across its level sets. Spanning the tangent space after all true invariants are removed is a local connectivity test, weaker than the required coercivity.

## 4. Equal weak spectra, different passage times

Use traveling Fourier energies $E_n=(|\widehat p_n|^2+|\widehat r_n|^2)/2$, $n\ne0$. This is the usual harmonic energy by $\widehat r_n=(e^{2\pi in/N}-1)\widehat q_n$. Define $w_n(t)$ by averaging $E_n$ on $[0,t]$ **before** normalizing, and let $\mathcal F_N(t)=\exp[-\sum w_n\log w_n]/(N-1)$. A uniform random translation makes each of the following preparations spatially homogeneous without changing this statistic.

Fix any bandwidth $0<b<1/4$, for instance $b=1/20$. I construct two sequences on the same sizes such that initially $E_n=0$ unless $0<|n|/N<b$ in centered labeling. Each has zero total momentum and stretch and exactly the same fixed positive specific full energy $\varepsilon$. For every sufficiently small $g>0$ their thermodynamic limits agree for

* the initial law of every finite block of $p,r$ and its subsequent finite-time histories,
* the weak empirical spectral measure of the instantaneous Toda Lax matrix and every fixed trace moment,
* the weak harmonic energy measure $N^{-1}\sum E_n(t)\delta_{n/N}$, also after time averaging.

Yet in the first sequence the half threshold is reached in a bounded time independent of $g$ for all large sizes. In the second it is never reached. In the first the fraction at the selected short time can be made arbitrarily close to $2/e$. In this claim parameters of the preparation are fixed before taking size to infinity and then sending $g$ to zero. The statement about histories consequently includes any fixed multiple of $g^{-2}$ in that order of limits.

### 4.1 A flat nonconstant Fourier mask

Here is an elementary form of the projective Singer difference-set construction. Take a large prime $Q$, integer $D\to\infty$, $N=(Q^D-1)/(Q-1)$, and a generator $z$ of $\mathbb F_{Q^D}^*$. Use
$$
 s_j={\bf1}_{\{\operatorname{Tr}(z^j)=0\}},\qquad 0\le j<N .
$$
The trace is to $\mathbb F_Q$ and the mask is periodic since $z^N\in\mathbb F_Q^*$. The law of any fixed consecutive window under translation converges to independent Bernoulli variables of mean $1/Q$. Indeed a uniform nonzero vector of the extension field gives the same zero tests as a uniform projective point. The relevant trace forms are independent for windows of length at most $D$, by nondegeneracy of trace and the degree of $z$. For *any* two distinct positions modulo $N$ the two forms are independent on a uniform field vector by nonproportionality. Deleting the zero vector gives the corresponding correction. Thus the mask has $(Q^{D-1}-1)/(Q-1)$ ones and each nonzero shift overlaps it in $(Q^{D-2}-1)/(Q-1)$ ones. With unitary DFT this yields
$$
                  |\widehat s_n|^2=Q^{D-2}/N\quad(n\ne0).              \tag{4}
$$

We will need a uniform bound on the spectra of **local functions** of this mask. If $a_j$ is a fixed function of $h$ nearby binary values with absolute value at most $C$, then for $n\ne0$
$$
                      \sqrt Q|\widehat a_n|\le 2\cdot3^h C .                  \tag{5}
$$
In fact expand the function into multilinear monomials by finite differences. The sum of absolute coefficients is at most $3^h C$. Each monomial on the full field is an indicator of a linear subspace, an average of additive characters. For a nontrivial multiplicative character the sum against a nonconstant additive character has modulus $Q^{D/2}$. Squaring the sum and substituting $x=u y$ gives this identity by ordinary orthogonality, since the inner sum over $y\ne0$ is $Q^D-1$ at $u=1$ and $-1$ otherwise. The constant character in the additive expansion contributes zero. The Fourier character of index $n$ lifts to such a nontrivial multiplicative character constant on base-field scalar orbits. Divide by $(Q-1)\sqrt N$. The resulting bound after multiplication by $\sqrt Q$ is $\sqrt{Q^{D+1}/((Q-1)(Q^D-1))}$, bounded by two.

### 4.2 Low-band data with isolated compressions

Take a large integer $A$, set $l=A^2$, choose $Q>\exp(2A)$ and then let $D$ increase. Put
$$
 u_j=s_j\prod_{h=1}^{l}(1-s_{j-h}),\qquad
 K_j=\left(\frac{\sin(\pi b j)}{\pi b j}\right)^2,\quad K_0=1 .
$$
Thin the ones so their cyclic separation exceeds $l$. Their lost fraction among all sites is at most $C l/Q^2$ by the pair count. Periodize $K$ by summation over all images. Its convolution multiplier is $b^{-1}(1-|\xi|/b)_+$ on the centered unit torus by the Fourier series of the triangle. In particular $\sum K_j=1/b$. Set
$$
 p_j=0,\qquad r_j=-a\sum_{h\in\mathbb Z}K_h(u_{j-h}-\bar u),
 \qquad A-1\le a\le A+1 ,
$$
where $\bar u$ is the exact site mean. These data have the announced Fourier support. At a retained one $r_j=-a+O_b(A/l^2+A/Q)$ since all other ones are separated. Elsewhere $|r_j|\le a(\rho+O_b(l^{-2}+Q^{-1}))$ with $\rho=\sup_{j\ne0} K_j<1$. To see this, keep the nearest one and bound the rest by the convergent sum of inverse squares at distances at least $(n-1/2)l$ on either side. Also $\|r\|_{\rm rms}\le C_b A/\sqrt Q$ by convolution, where rms denotes the root mean square over sites.

The specific full energy at $\eta=0$ tends to a limit as $D\to\infty$ by local convergence and the absolutely summable filter. Take $\varepsilon$ equal to that limit at $a=A$. It is positive and $(1+o_A(1))e^A/Q$. Indeed the retained sites give the leading term, and the other sites contribute at most $C_b A^2e^{(\rho+o(1))A}/Q$ by the quadratic Taylor remainder. The quartic perturbation for $0\le\eta\le1$ costs $O_b(A^4/Q)$ by the same rms estimate. Energy is strictly increasing in $a>0$ by strict convexity of the bond potential. Its values at $A-1,A+1$ straddle $\varepsilon$ for all large $D$, uniformly in $0\le\eta\le1$. Adjust $a$ to enforce this energy exactly. For fixed $\eta$ it converges by the same local argument. This covers $0<g\le\varepsilon$.

### 4.3 The early release and its spectrum

Write $F_j=e^{-r_j}-1-\eta r_j^3$, so $\dot p_j=F_{j-1}-F_j$ and $\dot r_j=p_{j+1}-p_j$. From the preceding estimates,
$$
 \sqrt Q\|e^{-a}F(0)-s\|_{\rm rms}
 \le C_b(A/l^2+A/Q+\sqrt{l/Q}+A^3 e^{-\kappa A})=O_b(A^{-3})          \tag{6}
$$
for some $\kappa>0$. At an unretained site bound $|F|$ by $C(e^{(\rho+o(1))A}+A^2)|r|$. At a retained one compare the exponential directly with $e^a$. The removed ones account for $\sqrt{l/Q}$.

Set $P=A^3,\ t_*=P e^{-a}$, $v=p/P$ and $\tau=t/t_*$. In these units $v'$ is a first difference of $e^{-a}F$ and $r'$ a first difference of $v$ multiplied by $\gamma=P^2 e^{-a}$. On the strip $|r-r(0)|\le1$ the scaled force and its derivative are uniformly bounded. Thus $v$ stays bounded and $r-r(0)=O(\gamma)$ on $0\le\tau\le1$, closing the strip estimate. In rms, integrate the same Lipschitz equations starting from (6), obtaining
$$
 \sup_{0\le\tau\le1}
 \sqrt Q\left(\|v(\tau)-\tau(s_{j-1}-s_j)\|_{\rm rms}
                    +\|r(\tau)/P\|_{\rm rms}\right)\le C_b A^{-2}.      \tag{7}
$$

Small mean square error alone cannot control a mode entropy as $N\to\infty$. Define the nonnegative Fourier amplitude
$$
 X_n=\sqrt Q\left(\int_0^1
           (|\widehat v_n|^2+|\widehat r_n/P|^2)\,d\tau\right)^{1/2}.
$$
By (4), (7) and Parseval it is within $O_b(A^{-2})$ in rms over modes of
$Y_n=\sqrt{Q/3}\,|1-e^{-2\pi in/N}|\,|\widehat s_n|$ for $n\ne0$, with $Y_0=0$. The latter is uniformly bounded.

Here are the high-amplitude tail details. For every integer $J\ge A^3$, truncate the filter to $|h|\le J$ keeping the original constant mean correction. The error in $r(0)$ is at most $C_b A/J$ in sup norm and $C_b A/(J\sqrt Q)$ in rms. Approximate the scaled evolution for this input by $J$ Picard iterations of the integral equations starting from the constant initial trajectory. One can first clip the scaled force outside $[-a-2,a+2]$ to obtain a globally Lipschitz function with constant independent of $A,D,Q$. The truncation error and the strip argument ensure clipping has no effect on the exact trajectory. Iteration errors in sup and rms are bounded by $C^{J+1}/J!$ times respectively a constant and $C_b/\sqrt Q$, by the time-simplex estimate applied to the first iterate difference. Stability with respect to the initial filter error costs only a fixed factor. Each approximant therefore depends on at most $C_b J$ binary mask entries and known scalar constants, with bounded magnitude. Applying (5) at each time gives approximating amplitudes bounded by $e^{C_b J}$ on nonzero modes and within $C_b A/J$ in rms of $X$. Consequently
$$
  N^{-1}\sum_{X_n>2e^{C_b J}} X_n^2 \le C_b A^2/J^2 .                    \tag{8}
$$
The estimate is valid even when the window wraps around the ring, since (5) requires no independence.

Use natural logs and $0\log0=0$. On a fixed bounded range the function $x^2\log x^2$ is Lipschitz. Above twice a fixed upper bound on $Y$ (chosen larger than one), the mean of $X^2$ is $O_b(A^{-4})$ by (7). Integrate this tail bound in log amplitude up to $C_b A^3+\log 2$ and then use (8). Both contributions to mean $X^2\log X^2$ on that upper tail are $O_b(1/A)$. This proves convergence of the entropy statistic to that of $Y^2$ in the iterated large-$D$, large-$A$ sense, since the mean squares stay bounded away from zero.

The normalized limiting density for $Y^2$ relative to uniform modes is $1-\cos(2\pi \xi)$, with mean density times log density $1-\log 2$ by differentiating the integral of a sine power. Hence $\mathcal F_N(t_*)$ approaches $2/e>1/2$. Fix $A$ sufficiently large once and for all. At time zero the fraction is at most $2b+o(1)$. Continuity gives passage by $A^3 e^{1-A}$ uniformly for all large $D$ and all indicated $\eta$. This early signal is a redistribution of harmonic energy under a large *local* Toda force. It does not indicate equilibration of Toda actions.

### 4.4 Identical thermodynamic information with no passage

Take even $D$ and on the same $N$ repeat the construction for $D/2$ exactly $Q^{D/2}+1$ times. Tune its amplitude to the same $\varepsilon$ as above. The repeated subspace is invariant under the full dynamics by translation covariance and uniqueness. At every time the Fourier support has size at most $(Q^{D/2}-1)/(Q-1)-1$ among nonconstant modes. The entropy fraction is therefore $o(1)$ uniformly in time.

The two initial local laws agree in the limit by the identical Bernoulli window limits and summability of the filter. For completeness, local convergence propagates to each fixed time here. The initial site energies are bounded uniformly in $N$ at fixed $A,Q$. Use $e_j=p_j^2/2+V(r_j)$ with $V=e^{-r}+r-1+\eta r^4/4$ and $M(t)=1+\max_j e_j(t)$. The exact flux is $F_j p_{j+1}$ up to orientation and its magnitude is bounded by $C\sqrt{M(t)}(1+e_j(t))$ since $|F_j|\le C(1+V(r_j))$ uniformly for $0\le\eta\le1$. For each target $t$ and center weight the energy plus one by $\exp(-\operatorname{dist}/R)$ on the ring with fixed $R=1+\int_0^t\sqrt{M(s)}\,ds$. Summation by parts bounds the weighted sum's growth rate relative to itself by $C\sqrt M/R$. The initial sum is at most $C M(0)R$. Grönwall gives $M(t)\le C M(0)(1+\int_0^t\sqrt M)$, a size-independent finite bound on compact intervals. On this bounded range the nearest-neighbor flow is uniformly approximable by local Picard iterations, using clipping as before. This proves local convergence of the trajectories.

Every fixed trace moment per site of the periodic Toda matrix (diagonal $p_j$, neighboring entries $e^{-r_j/2}$) is a local average, and spectra are bounded at fixed time. The Fourier coefficients of the harmonic energy measure likewise are fixed-distance correlations. Thus both weak measures agree at every finite time and under finite running averages. Taking size first gives the announced obstruction. The example leaves open an action kinetic theory with stronger preparation and spectral regularity hypotheses. In particular the harmonic energy here initially accounts for a small fraction of the full energy. If low-band preparation also requires almost all full energy to be quadratic, the example addresses only the band-support condition.

## 5. A random-phase obstruction with entirely harmonic initial energy

There is another obstruction, with a different limitation. It works for a fixed band **just short of half the modes**, at arbitrary fixed $\varepsilon>0$. It does not settle an initial tenth of the modes. It uses genuinely independent phases on the active modes in the passing family, with all initial energy kinetic. This separates a near-threshold issue from the large initial compressions of §4.

For any sufficiently small fixed $u>0$ let $b=1/4-u^8$. Use $r=0$ initially. On $0<|n|/N<b$ give the momenta equal Fourier moduli $\sqrt{2\varepsilon N/m_N}$, where $m_N$ is the number of active modes. Set the other components to zero. Use independent uniform phases on positive modes and conjugacy. Take $0\le\eta\le1$. The following statements hold as size tends to infinity.

* With probability tending to one the measured fraction at time $u$ is greater than $1/2$. The estimates are uniform over the indicated parameter range (probability bounds at each parameter, not a joint event).
* On square sizes $N=M^2$ repeat the same random-phase prescription of period $M$ exactly $M$ times. The full-chain energy is unchanged per site. This family has the same weak thermodynamic data as in the comparison of §4.4, but the fraction is always $o(1)$. Only the first family has independent phases filling the entire band.

### 5.1 Uniform estimates for the random input

Here and below constants can depend on the fixed specific energy and any fixed time horizon, and can be taken uniform for $1/5<b<1/4$. The estimates are included because a Taylor expansion at fixed volume or an entropy continuity bound growing with $\log N$ would not suffice.

For every unit real vector $z$, $z\cdot p(0)$ is uniformly sub-Gaussian. Indeed its terms from different phases are independent centered bounded variables, with sum of squared bounds controlled by Parseval. A $1/2$ net of at most $5^l$ points gives a tail at most $C e^{-c s}$ for squared norm exceeding $C(l+s)$ on an interval of $l$ sites. Fix a site $i$ and write $d_j=1+\operatorname{dist}(i,j)$. Union bounds over centers $j$ and lengths show that, for a random $K_i\ge1$ with uniform exponential tail, the initial sum of $1+e$ on any centered interval of radius $l$ about $j$ is bounded by
$$
 C(K_i+l+\log d_j).
$$
Take the deviation threshold proportional to $s+l+3\log d_j$ with a large enough multiplier. The same bound holds when any deterministic subset of the initial momenta is multiplied by factors in $[0,1]$.

On a finite horizon let $M_i(t)=\max_j(1+e_j(t))/d_j$. At target time $t$ fix
$R=1+(\int_0^t\sqrt{M_i(s)}\,ds)^2$. For each $j$ use weights
$(1+\operatorname{dist}(j,k)/(R\sqrt{d_j}))^{-5}$ on sites $k$. By the initial interval bound and summation in dyadic annuli, the initial weighted energy plus one is at most $C(K_i+R\sqrt{d_j}+\log d_j)$. As in §4.4 the log derivative of the sum is bounded above by
$$
 C\sqrt{M_i(s)}
 \sup_{l\ge0}\frac{\sqrt{d_j+l+1}}{R\sqrt{d_j}+l}
 \le C'\sqrt{M_i(s)/R}.
$$
Here the denominator comes from the relative difference of neighboring weights. Integration costs a fixed factor, so $M_i(t)\le C(K_i+R)$. Cauchy–Schwarz and Grönwall on a bounded horizon give $M_i(t)\le C_t K_i$. In particular each site's energy has uniformly bounded exponential moments of some positive order.

We record a derivative consequence. For any fixed time horizon, any finite moment order $q\ge2$, and each of the site fields $p,r$ or their first four time derivatives, the Jacobian $J_{jk}$ with respect to the initial momenta satisfies
$$
 \sup_t\|J_{jk}(t)\|_{L^q(\mathrm{phases})}\le C_{q,\lambda}e^{-\lambda\operatorname{dist}(j,k)}
 \quad\text{for any fixed }\lambda>0.                                    \tag{9}
$$
For $p,r$ expand the linearized equation in time order. A path of length $l$ has at most $\lceil l/2\rceil$ factors of $V''$, because the stretch and momentum steps alternate. Each has $L^a$ norm at most $C a$ for $a\ge2$ by the energy estimate. There are at most $C^l$ paths from a starting point, each travelling at most $l$ bonds. Hölder and the simplex volume bound the contribution in $L^q$ by $(C_q(1+t))^l(1+l)^{\lceil l/2\rceil}/l!$, summable even with exponential weights. Time derivatives introduce only fixed local products of momenta and potential derivatives, with all fixed moments bounded, proving (9) by Hölder.

In particular the row and column sums of absolute derivatives are bounded in every fixed $L^q$. A unitary Fourier mode of any of these fields has gradient in the initial momenta with Euclidean norm bounded in each $L^q$, by summing the squares of column sums divided by $N$. The map from independent phases to initial momenta has uniformly bounded operator norm of its differential. The product-circle Poincaré inequality thus gives bounded moments of all fixed orders of the centered Fourier modes. For example for powers of two apply the variance inequality to the corresponding half power and use Hölder on the derivative term, starting at order two. Nonzero modes are centered by translation invariance, and the zero modes vanish identically.

### 5.2 Harmonic entropy at a small fixed time

Set $X_n=(2u\varepsilon)^{-1}\int_0^u(|\widehat p_n|^2+|\widehat r_n|^2)\,dt$, and $A_N=N/m_N$. In this section angle brackets denote the uniform average over the $N$ mode indices, including zero. Write $D p_j=p_{j+1}-p_j$ and $Bz_j=z_{j-1}-z_j$. Relative to the harmonic evolution with the same initial data,
$$
 p(t)-p^{\rm lin}(t)=\frac{t^3}{6}B[(D p(0))^2]+O(t^4),\qquad
 r(t)-r^{\rm lin}(t)=O(t^4).                                           \tag{10}
$$
These remainders hold on each Fourier mode in every fixed $L^q$, by (9) and the moment estimates. The coefficient follows from $e^{-r}-1-\eta r^3=-r+r^2/2+O(r^3)$. The harmonic modal energy is constant. Consequently on the initial band $\mathbb E(X_n-A_N)^2\le C u^6$, and outside it $\mathbb E X_n^2\le C u^{12}$.

Moreover $\mathbb E\langle{\bf1}_{\rm out} X\rangle\ge c u^6$. In the frequency subinterval $0.30<n/N<0.32$, the convolution in (10) has at least $c N$ pairs of distinct positive indices away from zero in the band, for example one index in $(0.14,0.15)N$ and the other fixed by their sum. All three difference multipliers are bounded away from zero there. Distinct unordered pairs are orthogonal under the independent phases and the two orderings add. The unitary convolution factor is $1/\sqrt N$. Thus the expected squared coefficient is bounded below, uniformly in large size. Integrating (10) gives the stated bound.

The three mode averages just bounded concentrate at fixed $u$. In detail the Euclidean gradient in the Fourier fields of any of
$\langle{\bf1}_{\rm in}(X-A_N)^2\rangle,\langle{\bf1}_{\rm out}X^2\rangle,\langle{\bf1}_{\rm out}X\rangle$
has norm $O(N^{-1/2})$ in each fixed $L^q$ when expressed as an integral against $dt/u$ (for each time separately). Entries are $1/N$ times bounded-degree products with bounded moments. The dynamical Jacobian operator norm is bounded by the geometric mean of the maximal absolute row and column sums. By (9) it costs $O(N^\delta)$ in each fixed moment for arbitrary $\delta>0$, using a sufficiently high moment before taking maxima. Compose with the unitary DFT and the bounded initial phase differential. Poincaré gives variance $O(N^{-1+2\delta})$. The upper bounds with enlarged constants and lower bound with reduced constant therefore hold simultaneously with probability tending to one.

Put $\mu=\langle X\rangle$ and $z=\langle{\bf1}_{\rm out} X\rangle$. Then $\mu=1+O(u^3)$, $z\ge c u^6$. On the band use $x\log(x/A_N)\le x-A_N+(x-A_N)^2/A_N$. Off the band use Jensen with weights proportional to $X$. This gives
$$
 \langle X\log(X/A_N)\rangle\le \mu-1-z+C u^6+
 z\log\!\left(\frac{\langle{\bf1}_{\rm out}X^2\rangle}{A_N z}\right).
$$
The log of the effective fraction relative to $m_N/(N-1)$ equals
$\log\mu-\mu^{-1}\langle X\log(X/A_N)\rangle$.
Using $\mu\log\mu\ge\mu-1$ it is at least $c' u^6|\log u|$ for small fixed $u$. This beats the relative initial deficit of order $u^8$ at large size. The threshold passage thus persists with no initial anharmonic energy, even for typical random phases in this near-threshold band.

### 5.3 Matching the weak histories

Initially any fixed set of sites has a Gaussian limit by the triangular-array central limit theorem on the independent phases, since each contribution is $O(N^{-1/2})$ and the covariance converges by a Riemann sum. Both families have the same limit. This extends to fixed-time local observables. In fact one can set initial momenta beyond a radius $R_0$ to zero with a local error tending to zero uniformly in size by integrating (9) along that interpolation and using Hölder. With initial support fixed the energy sum is bounded in probability and deterministic finite-range Picard approximation as in §4.4 identifies the same large-size evolution. Local polynomial moments converge by the established moment bounds. For the repeated family perform this argument on its fundamental period.

A spatial average of each fixed local polynomial in $p,r$ and the Toda off-diagonal entries concentrates by the row and column argument of §5.2, now with real-space derivatives. This also applies to fixed trace moments and to fixed-distance correlations. For the Lax measures the limiting moments determine the measure. Indeed the expected normalized trace of the $2j$-th power in absolute upper bound is at most $(C\sqrt{2j})^{2j}$ by path expansion and the site energy bounds, giving Carleman's condition. Thus both families have the same deterministic weak limits in probability, including finite running averages by integration. At fixed $g$ the horizon here may depend on $g$ but not on size. This comparison cannot force the ordinary narrow-band random-phase ensemble to pass early. It identifies an additional band-separation requirement for applying a kinetic-time argument to a first-passage observable.

## Reproduction

Run [the script](check.py) with Python and NumPy. It certifies the rational identities (3), checks the window rate normalization and tests the mask and short-time dynamics on two finite examples. Their finite parameters are chosen to test the mechanism and differ from the asymptotic inequalities of §4. The proof of entropy passage uses (4)–(8), independent of the numerical integration. [Output](check_output.txt).

The last test uses 131072 sites, flat random phases at specific energy 2 and observation time 0.22, with the band from §5. Compare the cubic leakage coefficient to a direct Runge–Kutta step. Simpson integration on 24 and 48 steps gives an effective fraction just above the threshold. This illustrates the sensitivity near half filling of the mode list. It does not estimate a generic kinetic exponent.

## Reproducing the local checks

Run the following command in this directory with python 3.14.0, numpy 2.4.3. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
