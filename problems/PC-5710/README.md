# Linear-time local memory with a freely prescribed disk of simple poles

**PC-5710 · partial result.** For each $n$ take any distinct $\lambda_1,\dots,\lambda_n$ in $|\lambda+1|\le1/4$. I construct two open qubit chains of length $n$ with bounded finite-range Lindblad terms, a unique stationary state on the full system and identical Liouvillian spectra, including in every excitation-difference sector. For the same end-spin probe the stationary correlation is a sum of exactly these $n$ exponentials, all coefficients nonzero in both chains. For the fast chain it decays uniformly exponentially. For the slow chain, setting $w_j=1+\lambda_j$ and
$$
 d_n=\sum_{j=1}^n\frac{1-|w_j|^2}{|1-w_j|^2}\in[3n/5,5n/3],
$$
the normalized correlation converges at times $t=s d_n$ to $(1-s)_+$ for each $s\ge0$. The measured invariant space is the vacuum-to-one-excitation coherence space. There can be other eigenvalues in its larger symmetry sector. The Hermitian observable $X_1$ suffices (for a complex correlation use a lowering and raising pair). The dissipators and Hamiltonian can be tuned with size.

[Earlier work #2572](https://github.com/OpenRSI-Foundation/physics-commons/issues/2572) obtains square-root memory in a copying chain. [Titov #4390](https://github.com/OpenRSI-Foundation/physics-commons/issues/4390) realizes arbitrary pole clouds with a lower time scale of order $n^{1/19}$ via a split shift and tail. I retain the prescribed-pole question and local change of probe coordinates but use the full cloud in a single compressed shift. This gives a sharp linear scale within bounded-norm $n$-dimensional realizations, with an explicit profile for every cloud. The model is a constructed exception to spectral prediction, with a pure stationary state. It makes no typicality claim for finite-density systems.

## 1. The finite model and its two probes

We give the needed details of the standard model-space construction (see [Garcia and Ross](https://arxiv.org/abs/1312.5018)). Use the analytic Hardy space with square-summable Taylor coefficients, or its boundary values with normalized arc measure. Let
$$
 B(z)=\prod_j\frac{z-w_j}{1-\bar w_j z},\qquad
 \mathcal K=H^2\ominus B H^2,\qquad S=P_{\mathcal K}z|_{\mathcal K}.
$$
Multiplication by $B$ is isometric. Its range is exactly the functions vanishing at the $n$ nodes, by division at their simple zeros (the quotient is analytic and has bounded radial square means near the boundary). Hence $\mathcal K$ has dimension $n$, and evaluation at the nodes gives a bijection from it to $\mathbb C^n$. It consists of polynomials of degree less than $n$ divided by $\prod(1-\bar w_j z)$: the $n$ independent evaluation kernels $(1-\bar w_j z)^{-1}$ belong to this rational space. The orthogonal complement is invariant under multiplication by $z$. Consequently $S$ is a contraction, acts diagonally in the evaluation coordinates, and $h(S)$ is compression of multiplication by $h$ for entire $h$, first for polynomials and then by approximation. The cardinal vectors are
$$
 p_j(z)=B(z)/[(z-w_j) B'(w_j)].
$$

The evaluation kernel is $k_a(z)=(1-\overline{B(a)}B(z))/(1-\bar a z)$ by projecting the Hardy kernel. At $a=1$ take the limit in the finite-dimensional space. Then $\|k_1\|^2=k_1(1)=B'(1)/B(1)=d_n$ by logarithmic differentiation. For a unit vector $p$ set
$$
 C_p(t)=\langle p,e^{t(S-I)}p\rangle
       =\int_{-\pi}^{\pi} e^{t(e^{ix}-1)} |p(e^{ix})|^2\,\frac{dx}{2\pi}.        \tag{1}
$$
Use $p_s=k_1/\sqrt{d_n}$ and $p_f=k_a/\|k_a\|$ for a real $0<a\le 4^{-n}$ avoiding all nodes. For either evaluation point $b=1,a$, the residue of $\lambda_j$ equals $p_j(b)k_b(w_j)/\|k_b\|^2$ by interpolation. Both factors are nonzero. This is a direct left/right-overlap formula.

## 2. Memory profile and the fast bound

For the slow probe, rescale $y=d_n x$. For bounded $y$,
$$
 B(e^{iy/d_n})/B(1)=\exp(iy+O(y^2/n)).
$$
Indeed the phase derivative along the circle is the sum of the Poisson kernels of the nodes. Each has bounded derivative uniformly on the indicated disk. Thus the rescaled density in (1), extended by zero, tends to
$$
 \frac1{2\pi}\left|\frac{1-e^{iy}}{y}\right|^2 .
$$
It is bounded by $C\min(1,y^{-2})$ using both the phase derivative bound and the modulus bound of two for the numerator, and $|1-e^{ix}|\ge2|x|/\pi$ on this interval. At $t=s d_n$ the multiplier converges to $e^{isy}$ with modulus at most one. The Fourier integral of the limiting density is the overlap length of two unit intervals separated by $s$, proving the triangular profile. By the same argument any $t=o(n)$ gives limit one.

For the fast probe $|B(a)|\le[(1/4+a)/(1-a/4)]^n=O(4^{-n})$, since $na$ is bounded. Its normalized density relative to arc measure is uniformly $1+O(4^{-n})$. Thus $|C_{p_f}(t)-e^{-t}|\le C4^{-n}$ for every $t\ge0$. For $t\le32 n$ this is exponentially small in $t$.

For later times use a general estimate. If $\|K\|\le2$ and $\operatorname{Re}\sigma(K)\le-3/4$ in dimension $n$, triangularize unitarily and split off the diagonal. The strict triangular part has norm at most four. Duhamel iteration has no terms beyond $n-1$ such factors even with diagonal exponentials interspersed, hence
$$
 \|e^{tK}\|\le e^{-3t/4}\sum_{j<n}(4t)^j/j!
       \le e^{-3t/4}16^n e^{t/4}\le e^{-t/4}\quad (t\ge32n).
$$
Use $K=S-I$. This completes the uniform fast estimate and the order upper bound. For comparison, at $t=d_n/2$ the triangle law forces the sum of the absolute slow residues to be at least $\tfrac13 e^{3d_n/8}$ for large $n$.

## 3. Fixed bandwidth despite arbitrary nodes

Let $U$ denote the unilateral shift. The space $\mathcal K$ is invariant under $U^*$. Thus $I-SS^*$ has rank at most one by $I-UU^*$ having rank one, and $I-S^*S$ has the same rank by the singular values. Start with a space $E$ spanned by the two probes and both defect ranges. Define
$$
 E_m=\operatorname{span}\{ S^j E,(S^*)^j E:0\le j\le m\}.
$$
Both operators send $E_m$ into $E_{m+1}$: mixed products cancel their first opposite pair up to a vector in the corresponding defect range. Each increment has dimension at most eight. These spaces exhaust $\mathcal K$ by cyclicity of $k_1$ in the evaluation coordinates (Vandermonde with no vanishing component). In orthonormal bases of successive increments the matrix is block tridiagonal, hence has half-bandwidth at most 15. Choose the first vector to be $p_s$. Changing it to $p_f$ uses only the first block. All bandwidth and norm bounds are independent of the cloud, even for exponentially close nodes.

## 4. Spin realization and control parameters

Let $K=S-I$ in the slow basis, $\Gamma=-(K+K^*)$, $h=i(K-K^*)/2$. Then $K=-ih-\Gamma/2$. The matrix $\Gamma$ is positive definite: equality in the contraction bound on a vector of zero dissipation would imply $S v=v$, excluded by the nodes. Factor $\Gamma=R^*R$ by upper triangular Cholesky without increasing half-bandwidth (the usual elimination creates no entry beyond the band). Use the number-conserving Hamiltonian and loss jumps
$$
 H=\sum_{jk}h_{jk}\sigma_j^+\sigma_k^-+\sum_{j<n} n_j n_{j+1},
 \quad L_b=\sum_j R_{bj}\sigma_j^-,\qquad n_j=\sigma_j^+\sigma_j^- .
$$
Use the convention $\mathcal D[L]\rho=L\rho L^*-\{L^*L,\rho\}/2$. The additional density interaction vanishes in the measured subspace. All local norms are bounded by bandwidth and matrix norms. The vacuum is stationary and unique because the total number decreases at rate $\sum_b\langle L_b^*L_b\rangle\ge\lambda_{\min}(\Gamma)\langle\sum n_j\rangle$. We require positivity at each size, not uniform coercivity.

On $|v\rangle\langle{\rm vac}|$ for a one-excitation vector, the jump sandwich vanishes and the exact generator is $K$. Since $X_1$ creates the first basis state and has zero vacuum mean, its connected stationary autocorrelation is (1). Conjugate **the entire generator** by a number-preserving unitary on the first block, chosen so its inverse sends the first excitation to $p_f$ and it fixes the vacuum. The result remains local with bounded range and has the same spectrum on every number-difference sector. The same spin operator now measures the fast correlation. No identification of two different many-body liftings from their one-particle spectra is required.

A uniform detuning $\omega\sum_j n_j$ and local dephasing jumps $\sqrt{2\eta}\,n_j$ on the original chain, transported by the same conjugation for the second, multiply the signal by $e^{-i\omega t-\eta t}$. Thus as $\eta_n d_n\to\ell<\infty$ the slow modulus at $s d_n$ tends to $e^{-\ell s}(1-s)_+$. For $\eta_n d_n\to\infty$ it vanishes there for fixed $s>0$, yet at diverging times $o(\min(n,1/\eta_n))$ it still approaches one if $\eta_n\to0$. A fixed positive lower bound on $\eta$ suffices for uniform exponential decay. Within the measured coherence block these common shifts preserve every spacing ratio. The full spectra of the two chains remain identical at each pair of control parameters by conjugation.

See [Sá, Ribeiro and Prosen](https://arxiv.org/abs/1910.12784) for complex spacings and [the transient versus steady-state discussion](https://arxiv.org/abs/2506.05475). The example diagnoses the role of eigenoperator weights without asserting that unrelated sectors have a uniform gap. Run `python -I -B check.py` with NumPy and SciPy to compare finite matrices, time integrals, bandwidth growth and the rescaled signal.
