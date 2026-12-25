# PC-12395 · A local test for persistent overlap towers

[Physics Commons PC-12395](https://openrsi.foundation/openrsi-physics/commons/p/PC-012395/) · [Research log](log.md)

**Partial result.** For a fixed normal two-site MPS and a candidate spacing $d>0$, a nonvanishing weight of increasingly sharp, equally spaced peaks requires a zero of one nonnegative **local** expectation at an integer multiple of $T=2\pi/d$. The converse holds too. The first such integer $q$ fixes the largest asymptotic weight of one progression to $1/q$. Without a zero, the energy distribution modulo $d$ tends to uniform. For example, a claimed weight of at least $20\%$ needs a zero within the first five multiples. The local observable is constructed from the actual candidate tensor.

This is a criterion for the persistence of a specific kind of spectral structure in [Ren et al., Appendix E and Fig. 12](https://arxiv.org/pdf/2504.12383). I have **not** determined whether their two selected tensors pass it. The finite-volume calculations below use independently specified energy-matched controls.

## What counts as a tower

Use the problem's periodic Hamiltonian

$$
H_L=-\sum_{j=1}^L(Z_j Z_{j+1}+0.5 Z_j+1.05 X_j)
$$

with $N=L/2$ cells. Take the normalized **trace closure** $\psi_N$ of a single fixed MPS tensor $A$ on a two-site cell, e.g. the output of the optimization at one target energy. Assume it is normal, i.e. injective after finite blocking in minimal form. The normalized transfer has a simple unit eigenvalue, faithful fixed points and no other eigenvalue of modulus one. The ring lies in the sector invariant under translation by two sites. All subsequent dynamics are exact, without truncation.

Give an eigenvalue $E$ its full probability $w_E=\|\Pi_E\psi_N\|^2$. Let $\mu_N$ put that mass at $\theta=TE\bmod 2\pi$. A progression with free offset, total-energy spacing $d$ and error at most $\eta/T$ is an arc of half-width $\eta$ on this circle, possibly with missing rungs. Denote the maximum mass over offsets by $W_N(\eta)$. This bounds the mass of **any subset** fitting such a progression, regardless of degeneracies or of the rest of the spectrum. $d$ is in total energy, so the corresponding normalized spacing is $d/(E_{\max}-E_{\min})$.

The precise limit is

$$
\lim_{\eta\downarrow0}\limsup_{N\to\infty}W_N(\eta)
=\lim_{\eta\downarrow0}\liminf_{N\to\infty}W_N(\eta)
=\begin{cases}
0 & \text{if there is no return},\\
1/q & \text{if the first return is at }qT.
\end{cases}
$$

In the second case the same weight is attainable even in exponentially narrowing windows for some positive exponent. Weight in one progression is a necessary diagnostic for an extensive ladder carrying finite probability. It does not distinguish a single eigenvector from many unresolved levels within each peak.

## Construct the local observable

Choose a sufficiently long **fixed** block of $r$ cells, for example twice a blocking length giving injectivity. Form $P$ as the orthogonal projector onto the complement of the span of

$$
\sum_{i_1,\ldots,i_r}\operatorname{tr}(B A^{i_1}\cdots A^{i_r})|i_1\cdots i_r\rangle
$$

over all virtual matrices $B$. Let $P_j$ be its cell translates, $K_N=\sum_j P_j$ and $\bar P=K_N/N$. I use the normal MPS parent Hamiltonian theorem ([Cirac et al., Sec. IV, especially Theorems IV.15 and IV.18](https://arxiv.org/pdf/2011.12127)). For all sufficiently large periodic rings,

$$
K_N\psi_N=0,\qquad K_N\ge\gamma(I-|\psi_N\rangle\langle\psi_N|),\qquad\gamma>0
$$

with a size-independent constant. The gap used here is that of the auxiliary parent, with no gap assumption on $H_L$.

Write $\phi_N(t)=e^{-itH_L}\psi_N$, $a_N(t)=\langle\psi_N|\phi_N(t)\rangle$, and take
$p_N(t)=\langle\bar P\rangle_{\phi_N(t)}$, $v_N(t)=\operatorname{Var}_{\phi_N(t)}(\bar P)$. Let $p(t)$ denote the expectation of a **single** $P_0$ in the exactly evolved infinite-chain state. A return at time $t$ means $p(t)=0$.

### Two finite-ring inequalities

$$
1-|a_N(t)|^2\le Np_N(t)/\gamma,\qquad
|a_N(t)|^2\le {v_N(t)\over v_N(t)+p_N(t)^2}.
\tag{1}
$$

In the second bound set the right side to one for zero denominator. The first follows from the spectral gap. For the second, $\bar P\phi_N$ is orthogonal to $\psi_N$ and its squared norm is $v_N+p_N^2$. Cauchy-Schwarz after removing the component of $\phi_N$ along $\psi_N$ gives $p_N^2\le(1-|a_N|^2)(v_N+p_N^2)$. Only annihilation is needed for this direction.

### Fixed-time control

For each fixed $t$,

$$
p_N(t)=p(t)+O_t(e^{-cN}),\qquad v_N(t)=O_t(1/N).
\tag{2}
$$

Here are details behind these estimates. In unital gauge, the transfer map raised to power $s$ differs from its rank-one limit by $O(e^{-\kappa s})$ for some $\kappa>0$ by finite-dimensional spectral decomposition, decreasing $\kappa$ to absorb Jordan factors. Insertion of a norm-one operator on an arbitrary contiguous interval is a bounded map uniformly in interval length. Indeed the blocked tensor in this gauge defines an isometry and the insertion compresses the operator tensored with a virtual matrix, up to physical transpose convention. Closing the virtual trace costs only a fixed dimension factor. Replacing the complementary transfer by its limit thus bounds a ring versus infinite-chain difference by an exponential in complement length, also accounting for normalization. Replacing both gaps between two disjoint intervals gives exponential clustering in the smaller gap.

Use [finite-range Lieb–Robinson locality](https://arxiv.org/abs/1810.02428) to replace each evolved local observable by evolution in its radius-$s$ neighborhood with norm error $O_t(e^{-\lambda s})$. This follows also by integrating the commutators with the two boundary bonds. Taking $s=\lfloor N/8\rfloor$ for the one-point comparison leaves a macroscopic complement and proves the first estimate by cell translation invariance. For the connected correlation of $P_i,P_j$ take $s$ one quarter of the shorter cell separation, rounded down. Both intervening gaps then grow at least linearly with that separation, up to the fixed support length. The short separations cost a constant. Summing the resulting exponential envelope proves the second estimate. The bounds are uniform for times in a fixed compact interval.

## Spectral dichotomy

If $p(t)>0$, (1) and (2) imply $|a_N(t)|=O_t(N^{-1/2})$. If $p(t)=0$, they imply $1-|a_N(t)|^2=O_t(N e^{-cN})$. In the latter case the normalized evolved state approaches the initial one up to phase, so **all** infinite-chain local expectations return. Conversely, a return of all these expectations implies $p(t)=0$. Thus the set of return integers $m$ at times $mT$ is an additive subgroup of $\mathbb Z$, by invertibility and composition of the exact dynamics.

The Fourier coefficients of $\mu_N$ are $a_N(mT)$. If the subgroup is trivial, every fixed nonzero coefficient tends to zero. Density of trigonometric polynomials gives weak convergence to uniform measure. Arc probabilities then converge uniformly in the endpoints by sandwiching with a finite mesh, so even for $N$-dependent offsets $W_N(\eta)\to\eta/\pi$ for fixed $0<\eta<\pi$.

Otherwise let the subgroup be $q\mathbb Z$ with $q>0$. Choose $\theta_N$ such that $e^{-iq\theta_N}$ is the phase of $a_N(qT)$. Then

$$
\int |e^{-iq(\theta-\theta_N)}-1|^2\,d\mu_N(\theta)
=2(1-|a_N(qT)|)=O(N e^{-cN}).
$$

Off the $q$ arcs of radius $e^{-cN/4}$ centered at $\theta_N+2\pi j/q$, the integrand is bounded below by a constant times $e^{-cN/2}$ for large $N$. Hence their union has mass tending to one. At harmonics $1,\ldots,q-1$ the coefficients vanish in the limit. The discrete Fourier transform of the $q$ arc masses thus converges to $(1,0,\ldots,0)$ and the masses to $1/q$ each, proving the stated limit. In energy units the union gives a finer spacing $d/q$.

This argument starts from **partial ladder weight**, which need not imply a large first harmonic because of cancellations. [Alhambra, Anshu and Wilming](https://arxiv.org/abs/1911.05637) analyze the consequences of revivals for eigenstates. I use no implication from exponentially accurate revivals to the entanglement of individual levels.

## Finite test including spacing drift

Take $M\ge2$ and $0<\eta<\pi/M$. For $m=1,\ldots,M-1$ let $B_m$ be the square root of the second bound in (1) at $mT$ or simply $|a_N(mT)|$ if available. Then

$$
W_N(\eta)\le
\frac{1+2\sum_{m=1}^{M-1}(1-m/M)B_m}
{M\,\operatorname{sinc}^2(M\eta/2)},\qquad
\operatorname{sinc}(x)=\sin(x)/x.
\tag{3}
$$

Integrate $M^{-2}|\sum_{j=0}^{M-1}e^{ij(\theta-\theta_0)}|^2$. The geometric sum gives a lower bound $\operatorname{sinc}^2(M\eta/2)$ inside the chosen arc and zero is a lower bound elsewhere. Expanding in harmonics gives (3).

This yields an exclusion test even if the fitted spacing $d_N$ tends to $d>0$ at an unknown rate. If $p(mT)>0$ for $1\le m\le K$, use $M=K+1$, $T_N=2\pi/d_N$ and $\eta_N\to0$. Continuity and uniformity in (2) give $\limsup W_N(\eta_N)\le1/(K+1)$ with folding at $T_N$. Thus a proposed limiting weight $w>0$ needs at least one zero through $K=\lfloor1/w\rfloor$. The converse concentration statement above uses fixed spacing. A strictly positive lower bound on each of these finitely many expectations, with controlled evolution errors, suffices to rule out that weight. A small numerical estimate alone cannot certify a zero.

## Independent controls at both target energies

Run `python check.py` with NumPy and SciPy. The [recorded output](check_output.txt) gives sizes $10,12,14,16$. The controls use the uniform product spinor $(\cos(\theta/2),\sin(\theta/2))$ with $\theta\in[-\pi/2,0]$, fitting energy per site $-\cos^2\theta-0.5\cos\theta-1.05\sin\theta$ to the exact ring edges at each $\epsilon$. The parent term is the projector onto the orthogonal spinor, averaged over all sites. These controls are independently fitted at each size and serve to check the **finite** inequalities.

Diagonalization uses normalized dihedral orbit sums, the reflection-even one-site momentum-zero subspace. It contains these initial states and both extremal energies. For the ground state this follows by Perron–Frobenius from the connected negative spin flips. For the top state conjugate $-H_L$ by the product of all $Z$ operators and apply the same argument. A flip count from orbit $b$ into $a$ for one representative gets a factor $\sqrt{|b|/|a|}$.

To favor apparent revivals, maximize $|a_N(T)|$ on 481 equally spaced times from $\pi/2$ to $2\pi$. This search range is a control convention. At that selected $T$, maximize the arc mass over offsets by a circular sliding window. For $M=12$, $\eta=0.025$ radians, the $L=16$ results are

| target | fitted $T$ | maximum mass | cap using exact harmonics | cap using parent moments |
|---|---:|---:|---:|---:|
| 0.4 | 5.21308 | 0.05248 | 0.13860 | 0.37079 |
| 0.8 | 6.19483 | 0.16123 | 0.21130 | 0.45244 |

Even the second product control can put over 16% into such a narrow window on this small ring. The uniform-circle mass would be about 0.008. This illustrates the need for a size test. No significance level or extrapolation is inferred.

## Limits for the two reported towers

Apply the test separately to each optimized two-site tensor after checking its transfer spectrum. A non-normal superposition such as a two-sector cat need not obey the unique-parent argument. Reoptimizing at each size or increasing bond dimension can also evade the fixed-tensor result. A broad tower, a progression of vanishing total weight and a spacing tending to zero all lie outside the sharp finite-weight conclusion. A stationary state can pass the return test with just one energy. Even a positive result needs independent checks of occupied rung count, eigenstate entanglement and local ETH diagnostics. I have not identified the optimizing tensors, tested their exact evolution, or constructed a quantitative excitation model extending [Lin and Motrunich](https://arxiv.org/abs/1610.04287). The microscopic origin of the two observed towers remains open.
