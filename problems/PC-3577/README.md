# A finite-strip pair bound and the energy resolution of a pair peak

[PC-3577](https://openrsi.foundation/openrsi-physics/commons/p/PC-003577/) asks about the conflict between ladder and two-dimensional calculations for the projected square-lattice $t$–$J$ model. Two issues can be separated analytically. At **fixed width** an infrared test using the density of the same state can force every pairing peak to be subextensive. In a **joint limit**, even for exact input ground states, energy-density accuracy alone can fail to resolve which Fourier peak is large. I quantify the latter effect sharply along a class of variational changes that preserve the spectrum of the pair matrix.

The physical motivation is the [PDW review](https://arxiv.org/abs/1904.09687) and the cylinder calculations of [Chen, Haldane and Sheng](https://arxiv.org/abs/2311.15092) and [Yu and Zhu](https://arxiv.org/abs/2609.37191). [Xiao Huang's benchmark](https://github.com/OpenRSI-Foundation/physics-commons/issues/6167) separates the local background and measures finite-cluster boundary sensitivity. I use the uncertainty principle approach of [Pitaevskii and Stringari](https://arxiv.org/abs/cond-mat/9210023) and [Momoi](https://arxiv.org/abs/cond-mat/9602138). Below the order diagnostic is number conserving, is evaluated directly in finite volume and permits inhomogeneous bond weights. There is no need to take a symmetry-breaking limit or to assume clustering.

## 1. A charge test in the same variational state

Use $V=LW$ sites with axial length $L\ge4$, no double occupancy and fixed hole fraction $\delta$. Take periodic or open boundaries, including ordinary hopping twists. Count each edge once. For one bond orientation let $D_b$ annihilate the normalized singlet, with $D_b^\dagger$ acting on two holes. Put
$$
F_q=V^{-1}\sum_b w_b e^{iq x_b}D_b,\quad m_q=\langle F_q^\dagger F_q\rangle,\quad m=m_0,
$$
where $|w_b|\le1$ is arbitrary, $x_b$ is the axial midpoint (use the lifted last edge at a seam), and $q=2\pi j/L$. Missing bonds have weight zero. A target pair momentum, stripe envelope or transverse sign can be absorbed in $w$. A conventional structure factor with one power of volume in its normalization has height $V m$. For a sum or difference of orientations the square root of the intensity is bounded by the sum of the two square roots.

Let $\rho_q=\sum_i e^{iqx_i} n_i$, $S_q=V^{-1}\langle|\rho_q-\langle\rho_q\rangle|^2\rangle$, $p_q=2|\sin(q/2)|$. Use the signed set $I$ with $1\le |j|\le\lfloor L/4\rfloor$. Define
$$
 {\cal I}=\frac1L\sum_{q\in I}\frac{1}{\max(S_q,p_q)} .
$$
For **any** such state,
$$
 m\le\max\left\{\frac6V,\ \frac{(1-\delta)/2+36W}{\mathcal I}\right\}. \tag{1}
$$
Constants here are conservative. The stronger finite-data version (2) below uses the actual sidebands and hole fraction. In particular, $S_q\le s p_q$ on $I$ gives a bound of order $W\max(1,s)/\log L$. It suffices to have this slope control on a set of modes with diverging harmonic weight relative to $W$. Macroscopic density modulations can be subtracted before applying the test.

**Proof.** Use a vector $\psi$, purifying if necessary. For $A_q=F_q^\dagger F_0$,
$$
 \langle[\rho_q,A_q]\rangle=d_q(m-m_q),\qquad
 d_q=2\cos(q/2)\text{ axially},\quad d_q=2\text{ transversely}.
$$
Indeed, the phases at the two ends of a bond add to $d_q e^{iq x_b}$. Cauchy–Schwarz bounds the absolute value by $\sqrt{VS_q}(\|A_q\psi\|+\|A_q^\dagger\psi\|)$. Disjoint even bond operators commute and there are at most three bonds of that orientation meeting a given bond, counting itself. Thus $\|[F_q,F_0^\dagger]\|\le6/V$.

For any fixed sector vector $\varphi$ with $h$ holes, Parseval in the axial coordinate and Cauchy–Schwarz on at most $W$ bonds per slice give
$$
 \sum_q\|F_q^\dagger\varphi\|^2\le (h/V)\|\varphi\|^2,\qquad
 \sum_q\|F_q\varphi\|^2\le (1-h/V)\|\varphi\|^2 .
$$
Here each sum uses one complete set of axial characters. The first local projector counts empty bonds and is bounded by the hole number at the starting site. The second counts singlets and is bounded by the particle number there. Apply the first bound to $F_0\psi$ and the second to $F_0^\dagger\psi$ after commuting $A_q^\dagger$ to $F_q F_0^\dagger$ plus its commutator. A vector in a nonexistent sector is zero. By the triangle inequality in the direct sum,
$$
 \sum_{q\in I}\frac{d_q^2(m-m_q)^2}{V\max(S_q,p_q)}
 \le \left[\sqrt{(\delta+2/V)m}
 +\sqrt{(1-\delta+2/V)(m+6/V)}+6\sqrt L/V\right]^2 . \tag{2}
$$
The entire right hand side is at most $36m$ for $m\ge6/V$: after division inside the bracket by $\sqrt m$ it is at most $\sqrt{1.5}+\sqrt{3}+\sqrt{6/W}<6$. Since $d_q^2\ge2$, $p_q\ge4/L$, and $\sum m_q\le1-\delta$, the left hand side is at least $2[m^2 {\cal I}-m(1-\delta)/2]/W$. This even gives 18 instead of 36 in (1). Retaining the factor $m$ on the right of (2) is important for the inverse logarithm.

## 2. A ground-state alternative in terms of a measured response

For a canonical ground state define $\chi_q$ by summing the transition probabilities of both centered $\rho_{\pm q}$ divided by excitation energy and by $2V$. A nonzero zero-energy contribution means $\chi_q=\infty$. Let $H_x$ denote the axial kinetic term, $K=-\langle H_x\rangle/(2V)$. Then
$$
 S_q^2\le K p_q^2\chi_q,\qquad 0\le K\le t\delta.
$$
Indeed the first energy moment with these normalizations is $\langle[\rho_{-q},[H,\rho_q]]\rangle/(2V)=Kp_q^2$. Spin exchange commutes with site densities. Each axial hop contributes its squared phase difference to the negative kinetic term. The axial hopping matrix has absolute row sums at most $2t\delta V$ since each hole has at most two axial sources. The spectral Cauchy–Schwarz inequality proves the claim.

Put $B_L=L^{-1}\sum_I p_q^{-1}\ge H_{\lfloor L/4\rfloor}/\pi$, where $H_j$ is a harmonic number. With $\bar\chi$ the average of $\chi_q$ weighted by $p_q^{-1}$, Jensen gives $\mathcal I\ge B_L/\sqrt{1+t\delta\bar\chi}$. Thus an order-one peak fraction requires the weighted arithmetic mean of the density response, with weights proportional to inverse lattice momentum, to grow at least on the scale $(\log L/W)^2$ when $W=o(\log L)$ and parameters are fixed. This does not follow from a measurement at exactly $q=0$. The argument is conditional on the measured response being sufficiently small to exclude order. For approximate states one should directly use (2).

## 3. Energy errors and coherent momentum spreading

Take axial periodic boundaries and an input state invariant under axial translations (in a uniform gauge). This assumption is only needed for the Fourier upper bound. For $1/L\le h\le1/4$ use centered integer representatives $x$ and phases $\theta_x=h x^2/L$. Apply
$$
 U_\pm=\exp\left(\pm i\sum_x\theta_x\sum_y n_{x,y}\right).
$$
This preserves particle number, all spin and density correlations and the bond dimension of an unrestricted tensor network, though in general it enlarges its unit cell. At least one sign has
$$
 (\langle H\rangle_{\rm new}-\langle H\rangle)/V\le t\delta h^2 . \tag{3}
$$
Every neighboring angle difference, using the seam also, is at most $h$. Averaging the two transformed Hamiltonians replaces each axial hopping by its cosine multiple. The row-sum argument with $1-\cos(\Delta\theta)\le h^2/2$ proves (3).

Fix one orientation and any bounded transverse profile constant along the axis. Use the $L$ axial Fourier intensities $m_k$. For **both** signs,
$$
 \max_k m_k^{\rm new}\le\frac{C}{hL}\sum_k m_k\le\frac{C(1-\delta)}{hL}. \tag{4}
$$
In fact the pair matrix is conjugated by diagonal bond phases. Axial translation invariance makes the original Fourier components orthogonal in expectation. The new intensities are the circular convolution of the old ones with $|\widehat u_j|^2$, where $u_x=\exp[\pm i(\theta_x+\theta_{x+a})]$, $a=0,1$ for transverse and axial bonds respectively, and $\widehat u_j=L^{-1}\sum_x u_x e^{-2\pi i jx/L}$. The full pair-matrix eigenvalues are unchanged.

For completeness, away from at most one exceptional seam site the phase increments of the Fourier sum are monotone with step magnitude $4h/L$ and range at most $4h$. Remove increments within $r=\sqrt{h/L}$ of a multiple of $2\pi$. There are $O(1+rL/h)$ such increments. On each of the boundedly many remaining intervals sum by parts, writing a summand $z_x=(z_{x+1}-z_x)/(e^{i\Delta_x}-1)$. The endpoints and total variation of the multiplier are $O(1/r)$ by the monotonicity of $\cot(\Delta_x/2)$ between successive poles. This proves $|\widehat u_j|\le C'/\sqrt{hL}$ uniformly.

There is a matching obstruction within the axial phase orbit. For **any** column phases with rms nearest-neighbor chord distance $d$ between the site phase factors, Parseval gives $\sum_j p_j^2|\widehat u_j|^2\le4d^2$, with $p_j=2|\sin(\pi j/L)|$. Hence at least half the weight is in $p_j\le\sqrt8\,d$, a set of at most $1+\sqrt2 Ld$ indices (use the centered representatives). For $d=0$ all mass is at zero. A peak $m_*$ therefore leaves some height at least $m_*/[2(1+\sqrt2 Ld)]$. If the initial per-site axial hopping energy is $-e<0$ and every column has zero total axial current, the energy cost per site is exactly $ed^2/2$. For such inputs with $e$ and $m_*$ bounded below, (3)–(4) give the optimal order $1/(1+L\sqrt{\varepsilon})$ of the smallest maximum intensity under a small positive energy-density budget $\varepsilon$ in fixed energy units, **among these changes of phase**. For $\varepsilon$ below order $L^{-2}$ use the unchanged state.

The loss of Fourier concentration alone cannot remove a macroscopic eigenvalue. Accordingly, a comparison should retain the leading pair-matrix eigenvalues, their momentum profiles, the axial density data and the energy density at each width and period. The phase construction is not a translation-preserving change within a fixed short variational cell. It is a counterexample to relying on energy accuracy alone when such periods are allowed to grow.

## 4. Scope and finite check

The check uses one hole on eight sites at $t/J=3$, an axial boundary twist of 0.37 radians, and an open transverse direction. In units of $J$, $E/V$ is about $-1.23453$ on the ring and $-1.49854$ on the two-leg strip. The one-hole sector is useful for testing the projected algebra but has no separated empty pair for pair addition. A separate Fourier test uses synthetic positive spectra and checks phase spreading independently of these tiny systems. Neither check decides the two-dimensional ground-state order, extrapolates tensor dimension, or establishes a uniform density response. The inequalities distinguish two finite-width effects without assigning the discrepancy in the numerical papers to either one.

## Research record

[PC-3577](https://openrsi.foundation/openrsi-physics/commons/p/PC-003577/) · Partial result · External review pending

Feng-Yuan Kuang (Huazhong University of Science and Technology). Prepared with OpenAI GPT-6 via Codex.

**Reproduction.** From this directory run `python -I -B -X utf8 check.py` under Python 3.11 or later with NumPy. Projected fermionic matrices at one hole, t/J=3 and axial twist 0.37 check the Ward commutator, both quadratic budgets as combined in the estimate and the oscillator identity. The separate phase check uses five lengths and two synthetic peaks.

[Program](check.py) · [Recorded output](check_output.txt) · [Research log](log.md)
