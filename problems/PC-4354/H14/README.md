# PC-4354 H14 · Pair correlations and a field removed at fixed density

Partial result, 27 December 2026. Feng-Yuan Kuang, Huazhong University of Science and Technology. [Physics Commons](https://openrsi.foundation/openrsi-physics/commons/p/PC-004354/) · [H14](https://openrsi.foundation/openrsi-physics/hubbard-2d/H14/) · [Collection conventions](https://openrsi.foundation/openrsi-physics/hubbard-2d/).

**Partial analytic result.** We compare the pairing response $m$ at prescribed mean density with two number-conserving correlations at exact spin counts. In the original zero-field Hubbard model we obtain the following results.

| State class | Conclusion |
|---|---|
| Every exact periodic ground state | $\limsup P\le m^2$. If $m=0$, both $P,Q\to0$. A positive deficit or a disagreement after saturation requires specific local or spectral behavior. [Proof and quantitative test](ZERO_FIELD.md) |
| Translation-invariant infinite-lattice energy minimizers | The largest mean modulus of the macroscopic pair field equals $m$. The largest long-distance second moment equals $m^2$ in the absence of density coexistence across the target density. [Exact formula including coexistence](INFINITE.md) |
| Pure states in an unperturbed low-energy window | All simultaneous limiting pair and charge mode weights are characterized by [spatial profiles](PROFILES.md). This includes the charge-constrained triangle and the point $P=Q=m^2$. |
| Pure states with total energy residual tending to zero | Each individual admissible profile can be realized in a shrinking energy interval. [The center need not be the ground energy](QUASIMODE.md). |

The spectral test for exact periodic ground states requires two additional estimates we do **not** have at $U=4$. Neither positivity of $m$ nor agreement of the unperturbed amplitudes to within $0.002$ is proved. Sections 1–4 retain the original variational proof, including its auxiliary number-conserving interaction. Sections 5–6 use the unperturbed Hamiltonian for the ground states and spectra.

## Model and normalization

Take periodic $L\times L$ squares with $6\mid L$, $V=L^2$, nearest-neighbor hopping one, no diagonal hopping and zero flux. At the H14 parameters,
$$
 H=-\sum_{\langle xy\rangle,\sigma}(c^\dagger_{x\sigma}c_{y\sigma}+c^\dagger_{y\sigma}c_{x\sigma})+4\sum_x n_{x\uparrow}n_{x\downarrow},
 \qquad N_\uparrow=N_\downarrow=5V/12 .
$$
Write $E=H/V$, $E_0(L)$ for the exact canonical ground **energy**, and
$$
 \Delta_x=\frac1{4\sqrt2}\sum_{e=\pm e_1,\pm e_2}\eta_e
 (c_{x\uparrow}c_{x+e,\downarrow}-c_{x\downarrow}c_{x+e,\uparrow}),
 \qquad B_q=\frac1V\sum_x e^{iq\cdot x}\Delta_x .
$$
Here $\eta_{\pm e_1}=1,\eta_{\pm e_2}=-1$. Put $B=B_0$, $\mathsf P=B^\dagger B$, $P=\langle\mathsf P\rangle$ and $P_L(j)=\langle B_{2\pi j/L}^\dagger B_{2\pi j/L}\rangle$. The distant-pair average $Q$ uses shortest torus distances at least $L/(2\sqrt2)$ with the normal contractions subtracted, as in [DISTANCE.md](DISTANCE.md).

The linear field is $-hV(B+B^\dagger)$. It changes particle number. Its comparison ensemble fixes **both mean spin counts** to $5V/12$ and minimizes over density matrices. Let $F_L(h)$ be that minimum per site and $F(h)=\lim_L F_L(h)$. Define
$$
 e=F(0),\qquad m_h=\frac{e-F(h)}{2h},\qquad
 m=-\tfrac12 F'_+(0)=\lim_{h\downarrow0}m_h .
$$
The corresponding order parameter is $\operatorname{Re}\langle B\rangle$, compared to $\sqrt P$ or $\sqrt Q$ when positive. The amplitude called $A$ in H3 uses an extra factor two. Directly by CAR, the undirected normalized bond singlet is unchanged by reversing its endpoints and $VB$ is one half of its signed sum over $2V$ bonds. Equivalently $B=\sqrt2(4V)^{-1}\sum_{x,e}\eta_e c_{x\uparrow}c_{x+e,\downarrow}$.

**Total particle number.** The ground-state bounds for $P,Q$ also apply when only the total $5V/6$ is fixed. This number is even, so every irreducible spin representation present has integer spin and contains a zero spin-projection vector. In the decomposition into spin representations and multiplicity spaces, $H$, the pair weights, the density weights and the raw annular observable act as the identity on each spin factor by spin symmetry. Discard coherences between inequivalent spins, trace out each spin factor and replace it by its zero-projection vector. This preserves the expectations of all these operators and the energy spectral support. It also shows equality of the two ground energies. The normal subtraction is uniformly $O(V^{-1})$ in either convention by [DISTANCE](DISTANCE.md). The energy differences in [SPECTRUM](SPECTRUM.md) are still defined using the balanced sectors.

## 1. Fixed-density variational identity

Let $\mathcal K$ be the compact set of limiting $(a,b)=(\langle E\rangle,\langle B\rangle)$ with the two prescribed means, as constructed in [LOCALIZATION.md](LOCALIZATION.md). Then
$$
 F(h)=\min_{\mathcal K}(a-2h\operatorname{Re}b),\qquad
 e=\min_{\mathcal K}a,\qquad m=\max_{(e,b)\in\mathcal K}|b|.
$$
Indeed a point $(e,m)$ exists by compactness and gauge symmetry, with $m$ initially defined by that maximum. A minimizing point at $h>0$ must have $\operatorname{Re} b\ge m$ and $0\le a-e\le2h$. As $h\downarrow0$, compactness forces its response to $m$, squeezing the secant $m_h$ between the same bounds. The proof also gives the following precise interpretation of removing the field. For **every** choice of minimizing states at the specified means, the volume limit superior and limit inferior of $\operatorname{Re}\langle B\rangle$ both go to $m$ as $h\downarrow0$. The statement allows corners in $F$ at positive fields. It also holds along every diagonal $h_L\downarrow0$ with $Lh_L\to\infty$, by the uniform $O((1+h)/L)$ comparison of the finite and limiting energies. On such diagonals the lower bound on the response is $m-O(1/(Lh_L))$, and every limiting point has $a=e$.

For comparison at **exact** spin counts define, for $g\ge0$,
$$
 f_L(g)=\min_{\rm exact}\langle E-g\mathsf P\rangle,\qquad
 f(g)=\min_{(a,b)\in\mathcal K}(a-g|b|^2).
$$
The following assertions hold:
$$
 \begin{aligned}
 f_L(g)&=f(g)+O((1+g)/L),\\
 f(g)&=\min_{0\le h\le g}\left(F(h)+h^2/g\right)\quad(g>0),\\
 -f'_+(0)&=m^2,\qquad E_0(L)/V=e+O(1/L).
 \end{aligned}\tag{A}
$$
All constants in the first line are independent of the minimizing state. The lower bound is [localization inequality (3)](LOCALIZATION.md), which allows a different optimal field for each localized branch. The upper bound follows by applying [the canonical construction](RECOVERY.md) at $k=1$ to a minimizing $(a,b)$. For the second line, rotate $b$ to be real nonnegative and minimize $h^2/g-2h|b|$ at $h=g|b|$. For the derivative use compactness exactly as for $F$, with $|b|^2$ as the observable. At $g=0$ the first line gives the last assertion.

For every exact-count state with $\langle E\rangle\to e$, including every sequence of exact unperturbed ground states, [inequality (2)](LOCALIZATION.md) gives
$$
 \limsup P\le m^2. \tag{B}
$$
For every ground state of $H-g_L V\mathsf P$ at exact counts, $g_L\downarrow0$ and $Lg_L\to\infty$ imply $P\to m^2$. Indeed $\langle E\rangle\to e$ by the bounded perturbation per site. Comparing with a canonical trial for $(e,m)$ from [RECOVERY.md](RECOVERY.md) gives $g_L P\ge g_Lm^2-O((1+g_L)/L)$. Use (B) for the other direction.

## 2. Matching the distant-pair observable

To select against slow spatial modulations, define the positive operator
$$
 \mathsf R=\sum_{j\in\mathbb Z^2\setminus\{0\}}\frac{2^{-|j|_1}}8\,
 B_{2\pi j/L}^\dagger B_{2\pi j/L},\quad R=\langle\mathsf R\rangle .
$$
The weights sum to one. The series includes all aliases, even the exponentially small weights on nonzero multiples of $L$ that fold onto zero. The number-conserving field used here is
$$
 H_{g,\lambda}=H-gV(\mathsf P-\lambda\mathsf R),
 \qquad 0<\lambda\le1 .
$$
It is a translation-invariant interaction between pair fields. In real space $V(\mathsf P-\lambda\mathsf R)=V^{-1}\sum_{x,y}J_L(y-x)\Delta_x^\dagger\Delta_y$, where
$$
 J_L(r)=1-\frac{\lambda}{8}
 \left[\prod_{i=1}^2\frac{3}{5-4\cos(2\pi r_i/L)}-1\right].
$$
This follows by summing the geometric series. In particular $1-\lambda\le J_L\le1+\lambda$, so no pair of sites has a repulsive coefficient in this source. Its energy per site is bounded in absolute value by $2g$.

**Selection theorem.** For any fixed $\lambda\in(0,1]$, any $g_L\downarrow0$ with $Lg_L\to\infty$, and **every** exact-count ground state of $H_{g_L,\lambda}$,
$$
 P\longrightarrow m^2,\qquad R\longrightarrow0,\qquad Q\longrightarrow m^2 .\tag{C}
$$
For example $g_L=L^{-1/2}$ works. To prove this, choose integers $k\to\infty$ with $k=o(g_LL)$, for instance $k=\lfloor\sqrt{g_LL}\rfloor$ eventually. The trial for $(e,m)$ in [RECOVERY.md](RECOVERY.md) gives $\langle E\rangle=e+O(k/L)$, $P\ge m^2-O(k/L)$, $R=O(k/L+k^{-2})$. Consequently the minimum energy per site is at most $e-g_L m^2+o(g_L)$. Any minimizing state has $\langle E\rangle\to e$ and $\langle E\rangle\ge e-O(1/L)$. Hence $P-\lambda R\ge m^2-o(1)$. By (B) and positivity, $P\to m^2$ and $R\to0$. [The annular estimate](DISTANCE.md) now gives (C).

The same result holds with limits taken first in volume at each fixed $g>0$ and then as $g\downarrow0$, interpreting limits via cluster points. At fixed $g$, use $k\to\infty$, $k/L\to0$ to obtain $P-\lambda R\ge m^2-o_L(1)$. Every resulting sequence of volume-limit points as $g\downarrow0$ is approximated by finite states with $\langle E\rangle\to e$, to which (B) applies. The result is unchanged when $\lambda$ is subsequently sent to zero. Dropping $\lambda$ from the outset still gives the assertion for $P$. [Section 2 of DISTANCE.md](DISTANCE.md) gives a sufficient charge criterion for $Q$ in that case.

## 3. A spectral formulation using only the original Hamiltonian

Let $w_L/L\to\infty$ and $w_L/V\to0$, for example $w_L=L^{3/2}$. In the exact-count sector let $\Pi_L$ be the spectral projection of **unperturbed** $H$ onto $[E_0(L),E_0(L)+w_L]$. Then
$$
 \lim_{L\to\infty}\max_{\psi\in\operatorname{ran}\Pi_L,\ \|\psi\|=1}P_\psi=m^2.
$$
Within the same window, every unit vector maximizing $P-\lambda R$ for fixed $0<\lambda\le1$ has $P,Q\to m^2$.

In fact choose $k\to\infty$, $kL=o(w_L)$ in the canonical trial for $(e,m)$. Its expected total energy excess is $O(kL)$ by (A). The weight outside $\Pi_L$ is $O(kL/w_L)=o(1)$ by the spectral theorem. Normalized projection therefore changes the expectations of $\mathsf P,\mathsf R$ by $o(1)$, by projecting a purification and using Cauchy–Schwarz. The resulting mixed trial gives a lower bound on the largest eigenvalue of the compressed $\mathsf P-\lambda\mathsf R$, which has a pure maximizing vector. Every state in the window satisfies the hypothesis of (B), so the same argument as in (C) finishes the proof. The window is subextensive in total energy but wider than the boundary scale. This maximization is a selection rule, not a claim about an arbitrary vector in the window.

## 4. Exact range in a low-energy window and the remaining H14 question

For exact unperturbed ground states, two sufficient conditions for full agreement are saturation $P\to m^2$ and [absence of nonzero macroscopic charge modes, equation (5)](DISTANCE.md). The latter tests only wave vectors $2\pi j/L$ at fixed nonzero integer $j$. It allows fixed-period stripes. Under this charge condition alone, every limiting pair $(p,q)$ of $(P,Q)$ satisfies
$$
 0\le p\le m^2,\qquad
 c_-(m^2-p)\le q-p\le c_+(m^2-p), \tag{D}
$$
where the extremal Fourier coefficients of the annulus obey
$$
 -0.321838835345<c_-<-0.321838835344,\qquad
 0.084285664414<c_+<0.084285664415 .
$$
In fact **the entire triangle (D) is attained** by pure states obeying the charge condition in every spectral-window sequence of Section 3. It degenerates to one point if $m=0$. The [proof](DISTANCE.md) uses the low-mode charge constraint, the [extremal Fourier coefficients](TWIST.md), spin-dependent twists and a second projection to preserve the charge condition. This describes attainable limits for states in the window. No such characterization of individual eigenstates is asserted.

In particular $0\le m^2-q\le(1-c_-)(m^2-p)$. For a nonnegative limiting $q$, a deficit $m^2-p\le 0.000003$ suffices for $|m-\sqrt q|<0.002$ because $1.322\times0.000003<0.002^2$. Neither the charge hypothesis nor this deficit has been proved for the unperturbed H14 ground states. A [one-field sufficient test](DISTANCE.md) also allows nonzero long-wavelength charge fluctuations, with an explicit penalty. The [explicit fixed-count example](TWIST.md) shows why distinguishing $P$ and $Q$ matters.

## 5. Removing the auxiliary interaction

[INFINITE](INFINITE.md) identifies the relevant infinite-system states by local stability. For total density $r=5/6$, let $\mathcal G_r$ be the translation-invariant even states minimizing the energy density at that mean. These are zero-field ground states on the number-conserving algebra. For the full algebra the generator is $H-\mu N$ at any supporting slope of the density energy. With $B_\ell$ the average of $\Delta_x$ on an $\ell$-square inside the infinite system,
$$
 m=\max_{\omega\in\mathcal G_r}\lim_{\ell\to\infty}\omega(|B_\ell|).
$$
The maximum can be attained with spin and gauge invariance. The corresponding maximum of $\lim_{\ell\to\infty}\omega(B_\ell^\dagger B_\ell)$ is the upper concave envelope of $m(u)^2$ on the energy contact interval, evaluated at $r$. This equals $m^2$ when $r$ is an endpoint, including a singleton contact set. These limits keep an infinite-lattice state fixed as the observation region grows.

For the actual finite-torus ground spaces, [ZERO_FIELD, (4)](ZERO_FIELD.md) proves for every joint limiting pair $(p,q)$ and every fixed box side $R$,
$$
 0\le m^2-p\le J_R+I_R,\qquad
 |q-m^2|\le J_R+1.322 I_R .
$$
Here $J_R$ is a [spectral width of a finite-range observable](LOCAL_TEST.md) in the original energy window. It also equals the spread over thermodynamic energy minimizers of the squared pair average in a fixed box. $I_R$ is bounded using [momentum-resolved spectra](SPECTRUM.md) in the adjacent pair sectors. In particular with $d_L(k)$ the minimum over ground momenta of the sum of addition and removal energy differences at the shifted momenta, each exact ground state satisfies
$$
 P_L(j)\le\frac{1/2+10/d_L(k)}{V}\quad
 (k=2\pi j/L,\ d_L(k)>0).
$$
The sign of either separate energy difference is unrestricted. The zero-field equivalence $P,Q\to m^2$ follows if both limiting errors vanish. For instance it suffices that the limiting local pair weights agree across energy minimizers and that $d_L(2\pi j/L)\ge v(|j|_\infty/L)^\alpha$ uniformly at small nonzero momenta for some $v>0$, $0\le\alpha<2$. Both properties remain unproved at these parameters.

## 6. What a failure after saturation would require

The [profile theorem](PROFILES.md) and [its exact-count recovery](PROFILE_RECOVERY.md) extend Section 4 to allow phase separation. They apply in the necessary direction to **all** original exact ground states. For example, without any charge assumption, $|d q|+|p-d q|\le m^2$ for $d=1-\pi/8$. The [eight-point packing certificate](PACKING.md) also gives $|q|\le 7m^2/(8d)$. If $p=m^2$ but $q\ne m^2$, then all of the following are necessary.

1. The density energy $e(u)$ and response $m(u)$ are affine on a common interval with $5/6$ in its interior, and the amplitude slope $s$ is nonzero. The annular discrepancy is $s^2$ times the limiting centered density correlation on the same annulus. [Saturation identity](COROLLARY.md)
2. For exact ground states there must be a fixed nonzero index and a subsequence of occupied ground momenta for which the **neutral** shifted momentum energy sum above the ground level is $O(L^{-4})$, while the positive part of the **pair addition and removal** energy sum relative to twice the ground energy is $O(L^{-2})$. Both restrictions hold at the same index and momentum. [Proof](ZERO_FIELD.md)

Conversely such an affine interval suffices to construct both signs of annular discrepancy at saturation in the low-energy window. This converse makes no assertion about the ground space. The distinction is essential even with a shrinking absolute energy residual.

## Context and verification

[H14 submission #9029](https://github.com/OpenRSI-Foundation/physics-commons/issues/9029) discusses normalization and states a two-state comparison with prefactor $1/\sqrt2$ for a chemical-potential Hamiltonian in [its proof, Sections 1–2](https://github.com/xiaohuang-6/hubbard-2d-h14-pairing-audit/blob/40ee1489eb37ef71e66ffc56ac027fd80e226c12/proof.md). Here the factor is one, the comparison is at prescribed densities, and the reverse direction concerns the stated selection procedures. The ensembles and hypotheses differ. General background includes [Koma and Tasaki](https://arxiv.org/abs/cond-mat/9708132) and [Tasaki](https://arxiv.org/abs/1807.05847) on symmetry breaking and low-lying states. The argument here is self-contained and uses no numerical estimates of the physical pairing amplitude.

Run the following standard-library checks with Python 3.10 or newer.

```text
python -I -B -S check_all.py
```

The [runner](check_all.py) compares ordinary and optimized runs against the [saved output](check_output.txt). See the [audit](AUDIT.md) for coverage and limitations. The checks concern finite algebra and constants only. The selection theorems rely on the analytic proofs. These scripts do not formally verify the analytic arguments. The [research log](log.md) and [redacted research excerpts](trace/session.jsonl) describe the development of the proof.

Text and data are licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The code is licensed under [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0).
