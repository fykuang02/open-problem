# Exact ground states on finite tori without a selecting field

This note concerns **every** state on the canonical ground space of the unmodified Hubbard Hamiltonian in [the main note](README.md). Keep the H14 normalization, $n=5V/12$ particles per spin, $V=L^2$, $6\mid L$. The statements allow degeneracy and do not assume spatial or spin symmetry of the finite-volume state. There are two unconditional comparisons, followed by a sufficient spectral test. We have not established that this model passes the test.

## 1. A zero-response case and a consequence of saturation

For any exact-count sequence with $\langle H/V\rangle\to e$ and any fixed $j\in\mathbb Z^2$,
$$
 \limsup_L P_L(j)\le m^2. \tag{1}
$$
Indeed twist only the up spin with phases $e^{2\pi i j\cdot x/L}$. The resulting energy density changes by $O_j(1/L)$, since each affected hopping has a phase within $O_j(1/L)$ of one, including across the seam. The twisted $B_0$ differs from $B_{2\pi j/L}$ by $O_j(1/L)$ in norm. This follows by moving the up-spin phase from the neighbor to the center in the second term of $\Delta_x$. Apply [the uniform upper bound](LOCALIZATION.md) to the twisted sequence. Consequently
$$
 m=0\quad\Longrightarrow\quad P,Q\longrightarrow0
$$
even in the entire class of energy-density minimizers with exact counts. Use (1) on finitely many modes and then the uniform tail and normal-subtraction estimates in [DISTANCE, Section 1](DISTANCE.md). No charge condition is required. For example [INFINITE, Section 6](INFINITE.md) proves that a corner of the unperturbed density energy at $5/6$, or an unbounded symmetric second difference divided by the squared step along steps decreasing to zero, implies this case.

For the same energy-density minimizing sequences there is also a local consequence if $P\to m^2$. Every local limit of the translation-averaged states is the gauge average of an infinite-volume energy minimizer with $\omega(\Delta_0)=m$. To see this, use the two Gaussian measurements and branchwise mean repair of [LOCALIZATION](LOCALIZATION.md) before passing to the compact limit. The repaired branch points $(a,b)$ at finite $L$ obey $a\ge e-8/L$, $\mathbb E a\to e$ and $\liminf\mathbb E|b|^2\ge m^2$. Compactness of the limiting set shows $\Pr(|b|>m+\epsilon)\to0$ for every $\epsilon>0$. Otherwise some such branches would have $a\to e$, a contradiction. Boundedness and the second moment lower bound then give $\mathbb E|b|\to m$ (also at $m=0$). Rotate each branch to make $b$ real nonnegative, mix and average over translations. Any local limit is a maximizer for $m$. For a fixed local gauge-invariant observable $O$, each commutator with a measured quadrature is $O_O(1/V)$ by disjoint even support. The unconditional change is $O_O(1/L)$ by the Gaussian estimate, uniformly in the location. The mean repair cost is $O_O(1/L)$ and the phase rotations cost nothing. Thus the input and output limits agree on all gauge-invariant observables. The input is gauge invariant by exact counts, proving the assertion by a further subsequence on the output side. In particular its infinite-volume modulus $A_\infty$ equals $m$ by [INFINITE](INFINITE.md). This argument gives no converse from local convergence alone.

## 2. An unconditional comparison for the annulus

Pass to any subsequence with $P\to p$, $Q\to q$ and a local limit $\omega$ of the translation averages. It lies in $\mathcal G$ of [LOCAL_TEST](LOCAL_TEST.md). Write $M=P_\infty(\omega)$ for the large-box pair weight in that state. The following inequalities require no hypothesis about the charge modes.
$$
 0\le p\le\min(m^2,M),\qquad
 c_-(M-p)\le q-p\le c_+(M-p). \tag{2}
$$
In fact for each fixed positive integer $R$,
$$
 \langle A_R\rangle=\sum_{j\bmod L} K_R(2\pi j/L) P_L(j),\qquad
 K_R(k)=\left|R^{-2}\sum_{u\in\{0,\ldots,R-1\}^2}e^{ik\cdot u}\right|^2 .
$$
The left side tends to $a_R(\omega)$ and the multiplier tends to one at each fixed integer $j$. Positivity bounds the limsup of the sum of pair weights on **every finite set** of fixed grid indices by $a_R(\omega)$. Send $R\to\infty$ to get $M$. On a further subsequence take limits $p_j$ on all fixed indices. The [annular Fourier tail](DISTANCE.md) gives
$$
 q-p=\sum_{j\ne0} w(j)p_j,\qquad
 \sum_{j\ne0} p_j\le M-p .
$$
The extremal coefficients in [TWIST](TWIST.md) prove (2). In particular $M=p$ implies $q=p$, while weight at indices diverging with $L$ can affect $M$ without affecting $q-p$.

The upper envelope for $M$ is given by [INFINITE, (VI)](INFINITE.md). If $r=5/6$ is an endpoint of a contact interval of the convex density energy for any supporting slope, the central density law there has mean $r$ and support in that interval. Hence it is concentrated at $r$, and $M\le m^2$. This recovers the triangle with $m^2$ in place of $M$ for any sequence as above. The same filter proof applied to $n_x-r$ gives (5) of [DISTANCE](DISTANCE.md) in this case. In general the total limiting nonzero fixed-index charge mass is at most $(r-u_-)(u_+-r)$ for contact interval $[u_-,u_+]$, since its upper bound is the variance of a law on that interval with mean $r$.

## 3. A test using only spectra of the original Hamiltonian and local observables

Use the width $J_R$ in [LOCAL_TEST, (2)](LOCAL_TEST.md). It is the limiting spectral diameter of the finite-range pair observable $A_R$ compressed to the original canonical low-energy window. The sum rule can be sharpened for this normalization. For each spin, the signed combination of the four neighbor annihilators divided by two is a normalized orbital orthogonal to the center. Then $\Delta_x$ is one half of the normalized singlet on the center and that orbital. Its squared modulus commutes with the center number and vanishes at center occupation zero. The singlet norm is one, so $\Delta_x^\dagger\Delta_x\le n_x/4$. Thus $\sum_j P_L(j)\le r/4=5/24=:\gamma$ in our sector. See [verify_profiles.py](verify_profiles.py).

Define a second nonnegative number
$$
 I_R=\limsup_{L\to\infty}\min_{0\le t\le1}\left[\gamma t+
 \sum_{j\bmod L,\ j\ne0} (K_R(2\pi j/L)-t)_+\, b_L(2\pi j/L)\right], \tag{3}
$$
where $b_L$ is the **unperturbed** charged-sector spectral estimate [SPECTRUM, (S1)](SPECTRUM.md). The sum uses one representative per momentum. No inverse of a nonpositive difference is taken. The scalar minimum needs only the two endpoints and the finitely many values of $K_R$, by piecewise linearity. For any $t$, the terms with multiplier truncated at $t$ have total at most $\gamma t$ by the pair sum rule. The positive parts bound the rest by (S2). Define $I_*=\liminf_{R\to\infty} I_R$, $J_\infty=\lim_R J_R$. For every joint limiting pair of exact ground states, and separately for every fixed $R$,
$$
 \begin{aligned}
 0\le m^2-p&\le J_R+I_R,\\
 c_- I_R\le q-p&\le c_+ I_R,\\
 |q-m^2|&\le J_R+(1-c_-)I_R .
 \end{aligned} \tag{4}
$$
All three conclusions hold with $J_\infty,I_*$ as well. In particular **$J_\infty=I_*=0$ is sufficient for $P,Q\to m^2$ in every exact zero-field ground state**. For the amplitude comparison at nonnegative limiting $q$, even a single $R$ with
$$
 J_R+1.322 I_R\le 0.000004
$$
suffices for $|\sqrt q-m|\le0.002$. A strict sufficient test is $J_R+I_R\le 0.000003$. Here we used $|\sqrt q-m|^2\le|q-m^2|$. Evaluating the two errors at the H14 parameters remains open.

Indeed, the filter identity, the total mass bound and (S2) imply
$$
 0\le M-p\le a_R(\omega)-p\le I_R .
$$
The middle comparison follows from [LOCAL_TEST, (4)](LOCAL_TEST.md) by taking the larger box to infinity. Also $a_R(\omega)\ge a_R^-\ge m^2-J_R$. Combine these with (1) and (2). Sending $R$ to infinity along the liminf proves the assertion. The first upper bound at infinite range can be tightened to $(m^2-a_\infty^-)_++I_*$. In particular if $I_*=0$ it suffices that $a_\infty^-\ge m^2$. Spin rotation averaging identifies the extrema here with those for the total-density class in [INFINITE](INFINITE.md), since the pair is a singlet. In particular the last local condition follows from vanishing limiting width of the compressed local **moduli** in [LOCAL_TEST, (6)](LOCAL_TEST.md), even if the squared weights have different limits.

This is a dichotomy for a possible positive deficit $\delta=m^2-p$. Either some translation-invariant zero-field energy minimizers have different large-box pair weights, or the spectral sum at nonzero momentum fails to tend to zero, with $J_\infty+I_*\ge\delta$. More precisely, the **actual** off-zero mass $M-p$, which can be smaller than the spectral estimate, satisfies $J_\infty+M-p\ge\delta$. Moreover $q\ne p$ forces a fixed $j\ne0$ with $p_j>0$. For some occupied ground momentum at each sufficiently large size of that subsequence, (S4) then forces $[d_{L,p_{\rm mom}}(2\pi j/L)]_+=O(1/V)$. Indeed after dephasing there must be a definite-momentum component with at least the average pair weight. The ground momentum can vary with $L$. In particular $Q-P\to0$ alone follows if $Vd_L(2\pi j/L)\to+\infty$ separately for each fixed nonzero integer $j$.

## 4. Ways to bound the spectral sum

An equivalent test for $I_*=0$ is
$$
 \lim_{\rho\downarrow0}\limsup_L
 \sum_{0<|j|_\infty\le\rho L} b_L(2\pi j/L)=0 .
 \tag{5}
$$
Indeed let $t=\min(1,1/(4\rho^2 R^2))$ in (3). The geometric sum gives $K_R(2\pi j/L)\le\min(1,L^2/(4R^2|j|_\infty^2))$ off zero, using representatives with $|j_i|\le L/2$. Thus only indices in (5) can contribute to the sum. First take $R$ large at fixed $\rho$, then decrease $\rho$.

In fact, writing $S_*$ for the left side of (5), the previous argument and $t=1$ give $\limsup_R I_R\le\min(\gamma,S_*)$. At fixed $R$ let $\kappa=\min_{|x|_\infty\le\rho}K_R(2\pi x)$ and let $S_L(\rho)$ be the sum in (5). The expression minimized in (3) is at least $\gamma t+(\kappa-t)_+ S_L(\rho)\ge\kappa\min(\gamma,S_L(\rho))$. Taking the limsup over $L$ and then $\rho\downarrow0$ shows $I_R\ge\min(\gamma,S_*)$ for every $R$. Hence $I_*=\lim_R I_R=\min(\gamma,S_*)$, including $S_*=+\infty$.

For example, suppose at every sufficiently large admissible $L$ one has
$$
 d_L(2\pi j/L)\ge v (|j|_\infty/L)^\alpha,\qquad
 0<|j|_\infty\le\rho_0 L,\qquad v>0,\quad 0\le\alpha<2.
$$
There are at most $8l$ representatives with $|j|_\infty=l$. For $\rho\le\rho_0$ the sum in (5) is bounded by
$$
 \frac{4}{L^2}\sum_{l\le\rho L}l+
 \frac{80}{v L^{2-\alpha}}\sum_{l\le\rho L}l^{1-\alpha}.
$$
Its limsup is $O(\rho^2+\rho^{2-\alpha})$ by integral comparison. At $\alpha=1$ there is the explicit finite-range bound
$$
 I_R\le \frac1{2R^2}+\frac{80}{vR}+\frac{5}{96\rho_0^2 R^2}
 \qquad (0<\rho_0\le1/2).
$$
Use $\sum_j K_R(2\pi j/L)=V/R^2$ for $L\ge R$ and
$\sum_{l\ge1}\min(1,L^2/(4R^2l^2))\le\int_0^\infty\min(1,L^2/(4R^2x^2))\,dx=L/R$.

Neither this dispersion hypothesis nor equality of the local extrema has been established at the H14 parameters. The integer checks in [verify_spectrum.py](verify_spectrum.py) certify the constants, including 80. They supply no many-body gap or local uniqueness data.

## 5. A second spectral obstruction in the original charge sector

There is a stronger conclusion when $P\to m^2$ but $Q$ does not tend to $m^2$. Both charged and **neutral** excitations are then necessary at a common fixed nonzero grid index, along a subsequence. Write
$$
 d^0_{L,p_{\rm mom}}(k)=E_{n,n}(p_{\rm mom}-k)+E_{n,n}(p_{\rm mom}+k)-2E_0\ge0 .
$$
This uses the momentum convention in [SPECTRUM](SPECTRUM.md). For a definite-momentum ground vector with positive $z_{L,j}=\langle Z_L(j)^\dagger Z_L(j)\rangle$ and $k=2\pi j/L$,
$$
 d^0_{L,p_{\rm mom}}(k)\, z_{L,j}
 \le \langle[Z_L(j)^\dagger,[H,Z_L(j)]]\rangle
 \le \frac{2}{V}\sum_{i=1}^2 |1-e^{ik_i}|^2
 \le \frac{8\pi^2 |j|_2^2}{V^2}. \tag{6}
$$
Indeed the two norms squared of the vectors obtained with $Z_L(j)$ and its adjoint are identical, since densities commute. The double commutator is the sum of their two energy excesses. Each site interaction commutes with the density. For a spin hopping term from $y$ to $x$ the first commutator gives the phase difference divided by $V$ up to sign, and the second contributes its conjugate up to sign. Thus the spin-summed Hermitian bond is multiplied in modulus by $|1-e^{ik_i}|^2/V^2$. Its norm is at most two, and there are $V$ bonds per direction. Finally $|1-e^{it}|\le|t|$ proves (6). This estimate permits degeneracy at the shifted momenta.

In the stated failure of annular agreement, [the saturation identity](COROLLARY.md) implies a common affine interval for $e(u)$ and $m(u)$ containing $r$ in its interior, with nonzero amplitude slope $s$. Choose a subsequence with $q\ne m^2$ and joint grid limits. Some fixed $j\ne0$ has $p_j=s^2z_j>0$. We can choose **the same ground momentum** in the estimates for this pair mode and the density mode. Decompose the states into unit ground vectors of definite momentum after translation averaging, which preserves the expectations of the mode-weight operators. The upper bound on $P$ holds uniformly up to $o(1)$ on the ground space by (1). Hence saturation in the original states forces $P$ to converge to $m^2$ in probability in these decompositions. A fraction bounded away from zero has charge weight at least $z_j/2$ by boundedness. Choose a sequence of components with both that property and $P\to m^2$. The saturation identity applies again to this sequence, giving a pair weight bounded away from zero at $j$. By (6) and [SPECTRUM, (S4)](SPECTRUM.md), along it
$$
 d^0_{L,p_{\rm mom}}(2\pi j/L)=O(L^{-4}),\qquad
 [d_{L,p_{\rm mom}}(2\pi j/L)]_+=O(L^{-2}). \tag{7}
$$
Thus a sufficient condition for saturation to imply agreement in all exact ground states is that at each fixed nonzero index the minimum over ground momenta of
$$
 \max\{V^2 d^0_{L,p_{\rm mom}}(2\pi j/L),\quad
       V[d_{L,p_{\rm mom}}(2\pi j/L)]_+\}
$$
diverges. This disjunctive test does not by itself imply saturation. A bound for just the neutral part in (6) permitting one to exclude the charge modes gives the triangle directly, even without saturation.
