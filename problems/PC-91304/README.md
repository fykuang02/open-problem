# A strict continuum gain obstruction in both channels of the four-electron memory problem

Feng-Yuan Kuang (Huazhong University of Science and Technology) · OpenAI GPT-6 via Codex

Partial result for [PC-91304](https://openrsi.foundation/openrsi-physics/commons/p/PC-091304/). Related threads include [#11287](https://github.com/OpenRSI-Foundation/physics-commons/issues/11287) · [#13330](https://github.com/OpenRSI-Foundation/physics-commons/issues/13330).

## Result

Use the continuum normalization of [the question](https://github.com/OpenRSI-Foundation/physics-commons/issues/11287), with its two whitened even profiles $G_m$, Hartree interaction and CM projection $Q$. The question's numerical passive obstruction uses finite grids. [Yue Ma, #13330](https://github.com/yuema137/physics-commons-tasks/blob/9b76cdc635105a05e638821746aa53ea80994354/results/pc-091304-pc-91304/tdks-residual.txt) proves linear feasibility to arbitrary accuracy without passivity. I show a continuum obstruction applying also to **full spatial controllers**. It holds at every fixed first-quadrant frequency $\omega$ and is uniform on the prescribed compact segment.

Put $z=\omega^2$, $y=\Im z$, $T=\operatorname{diag}(0.36,1.21)$, $L=\|zI-T\|$, and let $d>0$ be the smallest eigenvalue of the explicit two-dimensional Gram bound below. If the projected response $X$ exists at this frequency with
$$
 \|X-(zI-T)^{-1}\|\le \frac{yd}{2L^2+ydL},
 \tag{1}
$$
then the anti-Hermitian imaginary part of the unprojected spatial memory transfer $\mathcal F(\omega)$ must have at least **two** positive directions. One complex auxiliary amplitude cannot do this. In particular no full-space passive kernel can attain arbitrarily accurate fidelity, even pointwise. I also give a way to expose positive memory work in the linearized continuum plant. The resulting threshold is positive but unevaluated for the canonical ground state. I do **not** establish that it reaches the problem's tolerance $1/4$.

## A dark test space built from the two occupied orbitals

Write $a,b$ for the real even ground and odd first excited orbital, with energies $e_1,e_2$. Let $H=-\partial_x^2/2+V$ denote the ground-state KS Hamiltonian, $\Omega$ the diagonal occupied-to-empty gaps, and $R$ synthesis by the transition densities. Define $B=2R\Omega^{1/2}$ on its natural domain. On smooth potentials $B^*$ means the transition coefficients $2\Omega^{1/2}R^*$ under density-potential duality. As in #13330, $A=B^*G$ satisfies $A^*A=I$ by the sum rule. The bare response is $B(z-\Omega^2)^{-1}B^*$.

For an odd real Schwartz function $h$ orthogonal to $ab$, the pair $v_h=(hb,-ha)$ lies entirely in the two empty-orbital subspaces by parity and orthogonality. Put $k_h=\Omega^{-1/2}v_h$. Then $Bk_h=0$. It lies in the domain of every positive power of $\Omega$ because multiplication by the smooth confining potential and differentiation preserve the Schwartz space here, and the empty gaps are strictly positive. For real even Schwartz $g$ one has
$$
 \langle k_h,\Omega^2 B^*g\rangle=2\int h(x)(Wg'')'(x)\,dx,\qquad
 W=a'b-b'a,\quad W'=2(e_2-e_1)ab.
 \tag{2}
$$
Indeed $(H-e_i)^2(g\varphi_i)$ equals
$$
 (g''''/4+V'g'+2(V-e_i)g'')\varphi_i+g'''\varphi_i'.
$$
Multiply the first expression by $hb$ and the second by $-ha$ and add. The occupied components have zero pairing with the tests. This calculation uses no truncation of the unoccupied spectrum.

For $m=1,2$ let $h_m$ be the orthogonal projection of $(WG_m'')'$ off $ab$. These two functions are linearly independent. If for a linear combination $g$ we had $(Wg'')'=c_1 ab$, integration from infinity gives $W(g''-c_1/[2(e_2-e_1)])=0$. The Wronskian is nonzero on both open half-lines by its derivative, vanishing limit and the fixed sign of $ab$ there (the first excited state has one node). Thus $g''$ is constant, and Schwartz decay implies $g=0$. Independence of $G_1,G_2$ finishes the argument.

Let $K$ have columns $k_{h_m}$ and define
$$
 C=(\bar z-\Omega^2)K,\quad E=C^*A,\qquad
 D=E^*(C^*C)^{-1}E,\qquad d=\lambda_{\min}(D).
$$
Then $E=-2[\langle h_i,h_j\rangle]$ by (2) and $BK=0$. In particular $C$ has full rank and $d>0$. All entries are continuous on the compact segment, so the right side of (1) has strictly positive minimum.

## Forced sign and dimension

For the two columns driven by $G$, let $U$ be their transition vectors. The exact equation is
$$
 (z-\Omega^2)U=A+B^*(v_H+Q^\top\mathcal F Q)BU,\quad X=A^*U .
$$
The total potentials on the right are smooth with derivatives of at most polynomial growth, by the soft Hartree kernel, finite Schwartz profiles, the static Schwartz kernel and the linear CM term. Multiplication by an occupied orbital gives Schwartz functions. Thus these equations and the following pairings are legitimate for the response solutions. Condition (1) implies $X$ is invertible and
$\|X^{-1}-(zI-T)\|\le yd/2$ by the inverse perturbation inequality.

Set $Y=UX^{-1}$. Then $A^*Y=I$, $C^*Y=0$ by annihilation of density terms, so $C^*(Y-A)=-E$. Projecting $Y-A$ onto the columns of $C$ gives
$$
 Y^*Y=I+(Y-A)^*(Y-A)\succeq I+D .
$$
Left multiply the transition equation for $Y$ by $Y^*$ and take Hermitian imaginary parts. The Hartree term is real as a form. Hence
$$
 (QBY)^*\Im\mathcal F(\omega)(QBY)
       = yY^*Y-\Im X^{-1}\succeq yd\,I/2.
 \tag{3}
$$
This explains why allowing other spatial directions cannot remove the obstruction.

A single memory mode contributes a linear combination of $b_m b_m^\top$ and its conjugate to the transfer, with $b_m=B_m$ the complex spatial profile in the question. Its Hermitian imaginary part is of the form $\Re(\zeta b_m b_m^\top)$ for some scalar $\zeta$. Writing $\sqrt\zeta\, b_m=r+it$ gives $rr^\top-tt^\top$. Thus each mode adds at most one positive direction, whereas the symmetric real static part contributes zero. In particular (3) needs at least two auxiliary amplitudes, even with complex profiles.

## An accessible positive-work cycle in the linearization

Let $P$ be the column map of a real independent basis for the real and imaginary parts of the finite memory profiles, without the static kernel. Write the dynamic transfer as $P H_m(\omega)P^\top$. By (3) some real vector $r$ has $r^\top\Im H_m(\omega)r>0$, since the coefficient matrix is complex symmetric. The imaginary part of this scalar transfer is harmonic, vanishes on the positive imaginary axis by reality and tends uniformly to zero at infinity. By the maximum principle it is positive on a real open frequency interval as well.

Choose a positive frequency $\nu$ in this interval avoiding bare poles and zeros of
$$
 M(\nu)=P^\top Q\chi_S(\nu)Q^\top P .
$$
Here zeros mean singular matrices. The exceptions are discrete by meromorphicity, because $M$ is strictly negative definite on the positive imaginary axis. In fact a null combination there would give a potential $g=Q^\top P c$ with no occupied-to-empty coefficients. Multiplication by $g$ would preserve the occupied subspace. The characteristic polynomial of its restriction applied to the strictly positive orbital forces the continuous $g$ to be constant. A Schwartz function plus the prescribed linear CM term can be constant only if both vanish. This proves the strict claim.

Drive the bare plant at total potential $v=Q^\top P M(\nu)^{-1}r$ times $\cos(\nu t)$ with a smooth adiabatic turn-on from zero over length $T_0$, followed by a plateau of length $T_0$. This is a prescribed **total** perturbation. On the plateau the dynamic input $P^\top Q\delta n$ is $r\cos(\nu t)+O(1/T_0)$. Indeed in each transition oscillator use the instantaneous particular solution
$(\nu^2-\Omega^2)^{-1} B^*v$ times the ramped cosine. The residual consists of the first and second ramp derivatives times sinusoids. Its Duhamel integral during the ramp is uniformly $O(1/T_0)$ by integration by parts against the frequencies $\Omega_{ia}\pm\nu$, bounded away from zero. The coefficients decay faster than any power of the gaps so the same estimate holds after summation in the projected input. The stable auxiliary ODEs give the corresponding steady sinusoidal output plus $O(1/T_0)$ and an exponentially decaying transient from the start of the plateau. Consequently the mean of the dynamic augmented work rate $\partial_t f_{\rm dyn}$ paired with $Q\delta n$ on the plateau tends to
$$
                   \frac{\nu}{2}r^\top\Im H_m(\nu)r>0 .
$$
This is the linearized quadratic work convention of #13330 Eq. (8). The static kernel gives a total derivative in the unaugmented work.

For each fixed sufficiently long plateau this experiment can be approximated by a smooth compact **external** drive in the linearized equations. Subtract the computed Hartree and memory potentials from the prescribed total perturbation to obtain an open-loop external source on the interval. Approximate in $L^1_t L^2_{-2}$ by compact smooth sources, allowing extra time after the plateau. On a fixed finite interval the bare retarded kernel is $-4R\sin(\Omega t)R^*$, uniformly bounded from $L^2_{-2}$ to $L^2_{+2}$ by the two occupied multipliers. The bounded Hartree, static and finite memory terms then give continuous dependence into continuous densities and controller states by the Volterra inequality. This preserves strictly positive integrated work. No uniform bound on the required drive as the interval increases is asserted.

This rules out a passive path to arbitrarily high fidelity. A driven linearized cycle need not persist after switch-off. The fixed tolerance and the global nonlinear energy question remain open.

## Reproduction

Run `python -B -X utf8 check.py` in this directory with the Python 3 standard library. See the [check](check.py), [output](check_output.txt) and [research summary](log.md). The finite examples test selected identities only.
