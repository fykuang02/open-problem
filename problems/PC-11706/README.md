# PC-11706 · An interacting two-spinon threshold and its neutron intensity in Ce₂Zr₂O₇ β chains

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-011706/) · [Research record](log.md) · [Python calculation](check.py) · [Output](check_output.txt)

**Partial result.** For the isolated infinite spin-$1/2$ XYZ chain with the nominal exchanges $(63,62,11)$ in $\mu{\rm eV}$, zero effective field and zero mixing angle, I find a **zero-temperature dipole threshold of $0.522245\,\mu{\rm eV}$**. This is twice the single-kink mass. The longitudinal response has no ground-state elastic line, and its first continuum, up to $1.04449\,\mu{\rm eV}$, contains only kink pairs. A specific sum of two neutron cuts has a square-root onset at folded momentum zero, while its momentum integral has a linear onset. I give absolute coefficients in spin units. An auxiliary calculation at 30 mK quantifies the distinction between an elastic line and intensity at zero measured energy **in the free-chain limit only**.

These are model predictions. The interacting threshold corresponds to 6.06 mK. The data near 30 mK and the roughly $100\,\mu{\rm eV}$ instrumental scale do not resolve this test. No experimental gap, elastic fraction or evidence for deconfinement is inferred here.

## 1. Model and neutron cut

[Smith et al.](https://arxiv.org/pdf/2306.13183) give the fitted exchanges on p. 7 and in Appendix A, the free chain in Appendix B and the energy cuts in Fig. 23. [Potts, Moessner and Benton](https://arxiv.org/pdf/2311.03200) address the pair spectrum through nonlinear optical response and treat the third exchange by Hartree–Fock in Sec. III B. The order-$1\,\mu{\rm eV}$ estimate motivates resolving the effect of that coupling on both the mass and the *linear dipole* response. I specialize the exact [Lukyanov–Terras (LT) XYZ results, Sec. 3.1 and Appendix A](https://arxiv.org/html/hep-th/0206093) to these couplings. The spectrum and form factors themselves are existing results.

Drop interchain coupling, disorder, further neighbors, residual Zeeman and induced terms. Write
$$
 {\cal H}=\sum_n\sum_{\nu=x,y,z}J_\nu S^\nu_n S^\nu_{n+1},
 \qquad S^\nu=\sigma^\nu/2,\qquad
 J=(J_x+J_y)/2,\quad \gamma=(J_x-J_y)/2>0.
$$
Axes are the exchange eigenaxes. At zero mixing the local neutron dipole is $S^z$. Swapping $x,y$ then preserves the result. Use energy, positive for neutron energy loss, and a spectral density $S(q,E)$ per site for $S^z$. It is the thermal Lehmann sum of squared matrix elements of $N^{-1/2}\sum_n e^{-iqn}S_n^z$ with unit-area $\delta(E-E_f+E_i)$. Thus $S_{\rm loc}=\int_{-\pi}^{\pi}S(q,E)dq/(2\pi)$ integrates over all energies to $1/4$.

For the $[1,\bar1,0]$ field the β chains run along $\mathbf e=[110]/\sqrt2$ with steps $a(1,1,0)/4$ for cubic lattice constant $a$. Up to overall sign and origin, the local axes are
$\mathbf f/\sqrt3+(-1)^n\sqrt{2/3}\,\mathbf e$, with $\mathbf f=[001]$. After removing the common dipole form factor, moment squared, kinematic factors and β-site count, the ideal β intensity for $\mathbf Q=(H,H,L_{\rm cub})$ in reciprocal lattice units is
$$
 I=\frac{2H^2}{3(2H^2+L_{\rm cub}^2)}S(\pi H,E)
 +\frac{2L_{\rm cub}^2}{3(2H^2+L_{\rm cub}^2)}S(\pi H+\pi,E).
$$
The phase advance is $\pi H$. The coefficients come from projection perpendicular to $\mathbf Q$, and the cross term cancels by one-site translation invariance of the longitudinal correlator. Uncorrelated chains add incoherently. For $L_{\rm cub}=0$ only the first term remains. Write $I(H)$ for this cut at fixed energy. The folded response
$$
 S_f(P,E)=\frac{S(P,E)+S(P+\pi,E)}2
 =\frac32[I(H)+I(H+1)],\qquad P=\pi H\pmod\pi
$$
requires only momentum conservation under translation by two sites. The forward direction is excluded, so one can use $H=1,2$ at $P=0$ if competing signals can be removed. Integrating $S_f$ over one period with measure $dP/\pi$ recovers $S_{\rm loc}$. The published field and interplane **differences** in Fig. 23 are not absolute intensities of this type. The proposed sum requires unsubtracted β intensities after independent removal of background, nuclear and α contributions.

## 2. Interacting threshold without linearizing the splitting

A $\pi$ rotation around $z$ on alternate sites preserves the probe. It puts the Hamiltonian in LT Eq. (3.3), whose coefficients multiplying $-\sigma^\nu\sigma^\nu/2$ are
$(J_x/2,J_y/2,-J_z/2)$. The sign of the last coefficient matters. In this regime LT Sec. 3.1 gives no kink bound states, completeness of even-kink scattering states for local excitations, and a vanishing vacuum expectation of $\sigma^z$. The two ground-state sectors have no local matrix element connecting them. Thus the longitudinal zero-temperature elastic weight vanishes. The first possible positive energy is twice the minimum of the kink band. Section 3 checks its visibility.

Use LT Eqs. (A.1)–(A.6) with lattice length set to one. The theta functions $\vartheta_j(u,p)$ use argument of period one up to sign, with nome $p$. Suppressing this nome and differentiating in $u$, define
$$
 A=\frac{1-\eta}{\pi}
 \frac{\vartheta'_1(0)\vartheta_4(\eta)}
 {\vartheta_4(0)\vartheta_1(\eta)},\qquad
 B=\frac{1-\eta}{\pi}
 \left(\frac{\vartheta'_1(\eta)}{\vartheta_1(\eta)}
 -\frac{\vartheta'_4(\eta)}{\vartheta_4(\eta)}\right).
$$
Solve for $p,\eta$ and set the energy scale $\Lambda$ by
$$
 \frac{\gamma}{J}=\frac{\vartheta_1^2(\eta)}{\vartheta_4^2(\eta)},\qquad
 -\frac{J_z}{J}=\frac BA,\qquad
 \Lambda=\frac{J}{2A},\qquad
 \xi=\frac{\eta}{1-\eta},\quad r=p^{(1+\xi)/4},\quad L=-\log r .
$$
For the quoted fit I obtain $\eta=0.55631869$, $p=4.25998\times10^{-6}$, $\xi=1.25387003$, $L=6.96797785$ and $\Lambda=69.33273\,\mu{\rm eV}$. LT Eqs. (A.8)–(A.9) give the momentum $k$ and energy $\epsilon$ in terms of rapidity $t$ as
$$
 e^{ik(t)}=\frac{\vartheta_4(t/(2i\pi)-1/4,r)}
 {\vartheta_4(t/(2i\pi)+1/4,r)},\qquad
 \epsilon(t)=\Lambda k'(t)
 =\Lambda\sum_{n\in\mathbb Z}\operatorname{sech}(t+(2n+1)L).
$$
For the last identity, each theta product factor supplies phases $2\arctan(r^{2n-1}e^t)-2\arctan(r^{2n-1}e^{-t})$ for $n\ge1$. Differentiate and combine. Take $k(0)=0$. The sum is even and $2L$-periodic, and its integral divided by $\Lambda$ over a period is $\pi$. This covers the reduced momentum interval once for $-L\le t<L$.

For $x=(2n+1)L$, $n\ge0$, each pair of summands is
$$
 \frac{2\cosh x\cosh t}{\cosh^2 x+\sinh^2 t}\ge\frac{2}{\cosh x}
 \qquad (|t|\le L).
$$
Indeed $\cosh^2 x>1+\cosh t$ here. The minimum is unique per period. With $m=\epsilon(0)$ and $\kappa=\epsilon''(0)$,
$$
 m=4\Lambda\sum_{n\ge0}\frac{r^{2n+1}}{1+r^{4n+2}}
 =0.26112230\,\mu{\rm eV},\qquad
 \kappa=0.26112045\,\mu{\rm eV},\qquad k'(0)=m/\Lambda\equiv v.
$$
Here $v$ is a momentum derivative in rapidity, not a propagation velocity.

| $J_x-J_y$ | $J_z$ | Pair threshold $2m$ |
|---:|---:|---:|
| 1 | 0 | 1.00000 |
| 0.1 | 11 | 0.03899 |
| 0.5 | 11 | 0.23914 |
| 1 | 11 | 0.52224 |
| 2 | 11 | 1.14045 |
| 1 | 9 | 0.59420 |
| 1 | 13 | 0.45634 |

All columns are in $\mu{\rm eV}$, with $J=62.5$ fixed. The variations are sensitivity tests, not fitted error bars. For small splitting the theta products give $\gamma/J\sim4\sqrt p\sin^2(\pi\eta_0)$, $\eta_0=\arccos(-J_z/J)/\pi$, with $\eta-\eta_0=O(p)$. Thus $2m$ scales as $(\gamma/J)^{1/[2(1-\eta_0)]}$ times a fixed energy, consistent with [Vekua and Sun, Eq. (23)](https://arxiv.org/pdf/1604.00939). The exponent is 1.12693 here. Even the leading splitting dependence differs from the free result.

### Mixing-angle caveat

For a projected dipole $\cos\theta\,S^z+\sin\theta\,S^x$ in the same decoupled chain with $J_x>J_y$, LT Eqs. (3.13) and (A.7) give a staggered ordered component in the original variables. The Pauli order parameter is
$$
 F=(1+\xi)p^{\xi/8}\prod_{n\ge1}
 \left[
 \frac{(1-p^{n(1+\xi)})(1-p^{n-1/2})}
 {(1-p^{(n-1/2)(1+\xi)})(1-p^n)}
 \right]^2=0.323136 .
$$
The resulting ground-state elastic area in the *local* spectrum is $F^2\sin^2\theta/4$, or 0.002493 at the comparison angle $0.1\pi$ used by Smith et al. The projection misses this order if $y$ is the leading axis. This thermodynamic ground-state statement does not predict static order in a short-range isolated chain at 30 mK.

## 3. Absolute threshold law of the folded dipole spectrum at zero temperature

Let $F_1^z,F_2^z$ denote the LT Pauli form factors in Eqs. (A.16)–(A.17). Use the vacuum of either sector. By Eq. (3.16), summing the two allowed species gives $2(|F_1^z|^2+|F_2^z|^2)$ because the interference cancels. Divide by four to use spin operators, and by two to integrate over both orderings of the two rapidities. The two orderings have equal summed squared amplitude by exchange unitarity, also evident in the explicit expressions below. With Eq. (A.13) normalization, put $W=|F_1^z|^2+|F_2^z|^2$ and write
$$
 S_f(P,E)=\frac1{16\pi^2}\int_{[-L,L)^2}dt_1dt_2\,
 W\,\pi\delta_\pi(P-k_1-k_2)
 \delta(E-\epsilon_1-\epsilon_2),\qquad 0<E<4m .
$$
Here $\delta_\pi(x)=\sum_n\delta(x-n\pi)$ and the subscript on $k$ or $\epsilon$ denotes evaluation at $t_i$. This momentum projection follows from LT Eq. (3.10) for translations by two sites. Equivalently, the half-sum over momenta shifted by $\pi$ retains only even site separations in the Fourier transform. With $S^z$ unchanged by the sublattice rotation this is precisely the observable in Section 1. Integrating over $dP/\pi$ removes the momentum delta factor.

**Why the edge is visible but suppressed.** For transparency, define $s=t_1-t_2$, $w=t_1+t_2$, $D=\pi/L$ and
$$
 F_0=\frac{1+\xi}{\pi\xi}
 \frac{\vartheta'_1(0,r^2)\vartheta'_1(0,r^{2/\xi})}{\vartheta'_1(0,\sqrt p)} .
$$
Then for $\ell=2,3$ the magnitudes from LT are
$$
 |F_{\ell-1}^z|=
 \left|
 \frac{F_0\vartheta_2(0,\sqrt p)\,\bar G(s)}
 {\prod_{j=1}^2\vartheta_4(t_j/(2i\pi)-1/4,r)}
 \frac{\vartheta_\ell(w/(2i\pi),r^2)}
 {\vartheta_\ell((s+i\pi)/(2i\pi\xi),r^{2/\xi})}
 \right| .
$$
The series in LT Eq. (A.12) is defined initially below the real axis. Direct substitution of $s=0$ into its exponent is singular. To isolate the zero, put $z_n=e^{-\pi D n}$ and
$$
 b_n=\frac{1-z_n^{1+\xi}}{(1-z_n^2)(1-z_n^\xi)(1+z_n)} .
$$
The hyperbolic ratio in that exponent is $4z_n b_n$. Multiplying by $\sin^2[Dn(s+i\pi)/2]$ gives $b_n(2z_n-z_n^2e^{iDns}-e^{-iDns})$. Subtract the leading term $-e^{-iDns}$, whose sum with weights $1/n$ is $\log(1-e^{-iDs})$ below the real axis. The remainder converges exponentially in a neighborhood of the real axis. Taking real parts gives a stable formula,
$$
 \log\frac{|\bar G(s)|}{2|\sin(Ds/2)|}
 =\frac{D(1+\xi)(s^2-\pi^2)}{8\pi\xi}
 +\sum_{n\ge1}\frac{2z_n b_n+[1-(1+z_n^2)b_n]\cos(Dns)}n .
$$
Consequently $|\bar G'(0)|=0.55038406$, evaluated by multiplying the exponential of the right side at zero by $D$. For $\xi>1$ the other form factor denominators at the origin are nonzero since $0<1/(2\xi)<1/2$. Thus $W=s^2(C^2+o(1))$ as both rapidities tend to zero, with
$$
 C^2=\sum_{j=1,2}\left(\lim_{s\to0}
 \frac{|F_j^z(s/2,-s/2)|}{|s|}\right)^2
 =(0.011915785)^2+(0.007544282)^2
$$
to the displayed precision. In particular the first continuum has nonzero weight arbitrarily close to $2m$. The positive threshold is an infimum, with no pole at the endpoint.

**Exact support throughout the first continuum.** For these parameters and $2m<E<4m$ let $t_E>0$ be the small root of $2\epsilon(t_E)=E$. In the folded cell $|P|\le\pi/2$ the interior of support is exactly
$$
 |P|<2k(t_E).
$$
Here is a check beyond a quadratic approximation.

1. Each constituent must cost less than $3m$. For $2\le|t|\le L$, even the closest term of the sum gives $\epsilon(t)\ge\Lambda\operatorname{sech}(L-2)=3.69435m$ to the shown precision. Thus both $|t_i|<2$. Also $2k(2)<\pi/2$, so no momentum wraps around the cell.
2. The band as a function of $k$ is strictly convex in this range. Since $k'=\epsilon/\Lambda$, this is equivalent to $(\log\epsilon)''>0$ in rapidity. Each sech term has second derivative at least $1-2\operatorname{sech}^2(L-2)$ times itself. Each paired term from Section 2 has logarithmic derivative $\tanh t\,[1-2\cosh^2t/(\cosh^2 x+\sinh^2 t)]$ with $x=(2n+1)L$. Its magnitude is at most $\tanh 2$. Since $1-2\operatorname{sech}^2(L-2)>\tanh^2 2$, strict convexity follows.
3. For $P\ge0$ the lowest cost is at $k_1=k_2=P/2$. Increasing $u$ in $k_{1,2}=P/2\pm u$ increases the energy continuously until at least $4m$ when the higher momentum costs $3m$. This gives the claimed support, with the negative side by reflection. For unequal rapidities here $\bar G$ has no additional zero since $0<|s|<4<2L$. The $\vartheta_3$ numerator is positive for purely imaginary argument by its series. Its denominator cannot vanish since the real part of the argument lies strictly between zero and $1/2$, and the $\vartheta_4$ arguments have real part $-1/4$. Thus $W>0$ in the interior. At a fixed interior point, either ordering gives the density
$$
 S_f(P,E)=\frac{W}{8\pi\,|k'(t_1)\epsilon'(t_2)-k'(t_2)\epsilon'(t_1)|},
$$
where the prefactor includes both orderings.

| $E$ in $\mu{\rm eV}$ | Half-width in $H$ about an integer | $S_f(0,E)$ in $(\mu{\rm eV})^{-1}$ |
|---:|---:|---:|
| 0.532245 | 0.00047145 | 0.00264365 |
| 0.600000 | 0.00135620 | 0.00395303 |
| 0.800000 | 0.00278229 | 0.00389626 |
| 1.000000 | 0.00391526 | 0.00372425 |

Thus a bin extending 0.005 reciprocal lattice units to each side in $H$ would already span the entire first continuum in momentum up to $4m$, whose limiting half-width is 0.004153. The prediction requires the **folded** sum. It does not partition intensity between the individual momenta.

**Line shape.** Write $x=E-2m$ and $[y]_+=\max(y,0)$. In the limit $x\downarrow0$ with $P/\sqrt{x}$ fixed, the leading result is
$$
 S_f(P,2m+x)=
 \frac{C^2}{4\pi v\kappa^{3/2}}
 \sqrt{\left[x-\frac{\kappa P^2}{4v^2}\right]_+}
 +o(\sqrt{x}),\qquad
 S_{\rm loc}(2m+x)=\frac{C^2}{4\pi\kappa^2}x+o(x).
$$
Indeed $dt_1dt_2=dw\,ds/2$, $k_1+k_2=vw+O((|w|+|s|)^3)$ and $x=\kappa(w^2+s^2)/4+O((|w|+|s|)^4)$. After eliminating $w$ with the momentum delta, the $s$ integral of $s^2$ against the energy delta gives $8\sqrt{[x-\kappa P^2/(4v^2)]_+}/\kappa^{3/2}$ to leading order. Smoothness and symmetry under $s\mapsto-s$ ensure a quadratic minimum at $s=0$ for each small $P$. The exact threshold there is $2\epsilon(t)$ with $k(t)=P/2$, hence the neglected shift is $O(P^4)$. Integrating the semicircle over $dP/\pi$ gives the local result.

Using $\mu{\rm eV}$ throughout, the coefficient of $P^2$ is 4602.24, the folded prefactor is $0.0314965\,(\mu{\rm eV})^{-3/2}$ and the local slope is $2.32139\times10^{-4}\,(\mu{\rm eV})^{-2}$. At $x=0.01\,\mu{\rm eV}$ the leading momentum half-width is just 0.000469 reciprocal lattice units along $H$. The expansion is for the immediate edge. At $P=0$ and $x=0.01048\,\mu{\rm eV}$ the full pair expression gives about 83% of its leading estimate. To check this without any broadening, the script sets $t_1=-t_2=t>0$ and uses the two orderings and the Jacobian $2k'(t)\epsilon'(t)$ at $E=2\epsilon(t)$.

**Free limit check.** At $J_z=0$ one has $\xi=1$. The zero of the $\vartheta_2$ denominator cancels the simple zero in $\bar G$ in $F_1^z$, so the linear local onset no longer holds. The local density instead jumps by $|F_1^z(0,0)|^2/(8\pi\kappa)$, interpreted as a limit. Independently the free chain has two opposite minima with energy $\gamma+(J^2-\gamma^2)\Delta k^2/(2\gamma)+\cdots$. In the pair integral the density coherence factor tends to one at opposite minima and zero at equal minima. The two opposite orderings cancel the $1/2$ symmetry factor. Integrating the two quadratic momenta with measure $dk\,dk'/(2\pi)^2$ gives the step $\gamma/[2\pi(J^2-\gamma^2)]$. Both evaluations give $2.03731\times10^{-5}\,(\mu{\rm eV})^{-1}$. This normalization check matters because the absolute edge intensity depends on the spin versus Pauli convention.

## 4. What a zero-energy bin can contain at 30 mK

Return only for this benchmark to $J_z=0$ with the same $J,\gamma$ and zero mixing. I use the free longitudinal response of [Derzhko et al., Eqs. (2)–(3)](https://arxiv.org/pdf/cond-mat/0608359) at zero DM coupling and field. In the unrotated chain let
$$
 e_k=\sqrt{J^2\cos^2 k+\gamma^2\sin^2 k},\quad
 f_k=(1+e^{e_k/(k_BT)})^{-1},\quad
 V_0=\frac{\gamma^2\sin^2 k}{e_k^2},\quad V_\pi=1-V_0.
$$
For exactly $q=0,\pi$ the answer simplifies to
$$
\begin{aligned}
 S(q,E)=\int_{-\pi}^\pi\frac{dk}{2\pi}\bigg\{&
 (1-V_q) f_k(1-f_k)\delta(E)\\
 &+\frac{V_q}2\big[(1-f_k)^2\delta(E-2e_k)
                +f_k^2\delta(E+2e_k)\big]\bigg\}.
\end{aligned}
$$
To see the factors, define a Bogoliubov angle by $e^{i\phi_k}=(J\cos k+i\gamma\sin k)/e_k$. In the density bilinear the particle-scattering amplitude is $u_k u_{k+q}-v_k v_{k+q}$ with $u_k=\cos(\phi_k/2)$ and $v_k=\sin(\phi_k/2)$. The pair amplitude up to phase is $u_k v_{k+q}+v_k u_{k+q}$. Its square gives the stated $V_q$ since $\phi_{k+\pi}=\phi_k+\pi$ modulo $2\pi$. Count unordered pairs once. The intraband scattering term costs exactly zero because $e_{k+q}=e_k$ at these two momenta. Its thermal delta is distinct from an ordered moment. At generic nearby momentum $q+\Delta q$ the same process spreads over $|E|\le(J-\gamma)|\Delta q|$, since maximizing $|de_k/dk|$ gives $J-\gamma$. In a continuous momentum bin the isolated exact momenta alone have zero measure. For a half-width of 0.005 along $H$ this scattering can reach up to $0.974\,\mu{\rm eV}$ by the bound.

| Free chain at 30 mK | Delta area | Pair area, $E>0$ | Pair area, $E<0$ | Delta fraction of total | Delta share of broadened height at zero |
|---|---:|---:|---:|---:|---:|
| $q=0$ | 0.011309 | 0.001543 | 0.000635 | 83.85% | 84.13% |
| $q=\pi$ | 0.001791 | 0.482964 | 0.001758 | 0.368% | 1.34% |

The last column uses an illustrative Gaussian of FWHM $100\,\mu{\rm eV}$ at fixed momentum. The denominator weights each pair area by $\exp[-4\log(2)(2e_k/100)^2]$ with energies in $\mu{\rm eV}$. It is not a fit to the instrumental line shape. In particular, on $H=0,L_{\rm cub}\ne0$ the projection selects $\pi$ and the free-chain zero-bin signal would be dominated by resolution tails from the continuum.

A further free-chain test at matched energies $2\gamma<E<2J$ follows by cancelling the thermal factor and density of states,
$$
 \frac{S(0,E)}{S(\pi,E)}
 =\frac{\gamma^2}{J^2}\,\frac{4J^2-E^2}{E^2-4\gamma^2}.
$$
This requires separated pair intensities before convolution. Neither this ratio nor the thermal delta areas are predictions for $J_z=11$. Interactions change both the zero-temperature edge and the thermal scattering problem.

## 5. What remains

At 30 mK, $k_BT=2.585\,\mu{\rm eV}$ exceeds the calculated pair threshold by almost a factor of five. The zero-temperature onset cannot be used as a finite-temperature hard gap. The real material also has uncertain exchanges, possible mixing or misalignment, finite correlation lengths and residual couplings. The [experimental review, Sec. 7 and Fig. 8](https://neel.cnrs.fr/wp-content/uploads/2026/03/annurev-conmatphys-041124-015101.pdf) discusses the evidence for chain correlations. A quantitative experimental decomposition needs higher-resolution, momentum-resolved data and a treatment of interacting thermal dynamics. Measuring the folded quantity versus temperature and momentum acceptance would test the isolated-chain limit without assigning every resolution-limited event to static order.

Run **python -I -B -X utf8 check.py**. The standard-library script solves the two theta-ratio equations by nested bisection on the near-critical branch, checks the residuals, compares the mass to the theta derivative, checks the free density step, tests the edge Jacobian and integrates the finite-temperature benchmark on two grids. The reported numbers are floating-point evaluations of the formulas, without interval certification.
