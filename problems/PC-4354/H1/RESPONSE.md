# A single-density charge-response test

All conventions are in the [main note](README.md). The input estimates are the [surface bound](ENERGY.md) and [commutator bounds](CONSTANTS.md). We use arbitrary grid momenta $q$, which can vary with $L$. Write $B=B_q$, $X=(B+B^\dagger)/2$, $Y=(B-B^\dagger)/(2i)$, $P_q=\langle B^\dagger B\rangle$. Here and below, moments or norms for a mixed state are obtained by linear averaging of squared norms. The number operator is $\mathcal N$ and $N=7V/8$.

## A full-output spectral estimate

For any $\nu\in\mathbb R$ set $K_\nu=H-\nu\mathcal N$, $D=K_\nu-\min K_\nu$, $J_\nu=i[D,X]$ and $\Pi_d={\bf1}_{D\le d}$ for $d\ge0$. Then
$$
 \|J_\nu \Pi_d\|^2 \le R_\nu(d):=
 \frac{2 C_\nu d+\sqrt{C_\nu D_\nu/2}}{V}. \tag{5}
$$
In particular there is no spectral cutoff on the **output**.

Indeed, expand $e^{-itX}D e^{itX}\ge0$ to first order. By (4) the norm of the second derivative at every point is at most $C_\nu/V$. Both signs give $-W\le J_\nu\le W$ with $W=D/t+t C_\nu/(2V)$, $t>0$. Thus
$$
 |\langle x,J_\nu y\rangle|^2\le \langle x,Wx\rangle\langle y,Wy\rangle
$$
by conjugating by $W^{-1/2}$. For a nonempty cut choose a unit top eigenvector $\xi$ of $\Pi_d J_\nu^2\Pi_d$ **in its range of input** $\operatorname{Ran}\Pi_d$, with eigenvalue $s=\|J_\nu\Pi_d\|^2$. Write $J=J_\nu$. Since $D\xi$ is also in that input subspace,
$$
 \langle J\xi,DJ\xi\rangle=s\langle D\rangle_\xi+
 \tfrac12\langle[J,[D,J]]\rangle_\xi \le ds+D_\nu/(2V).
$$
Use $x=J\xi,\ y=\xi$ and $w=d/t+t C_\nu/(2V)$. This gives
$s^2\le w^2s+wD_\nu/(2Vt)$. At $d>0$ choose $t^2=2Vd/C_\nu$ and use $s\le w^2+\sqrt{wD_\nu/(2Vt)}$. For $d=0$ apply the same bound at arbitrarily small positive cut. This proves (5).

Let $\psi$ be **any** unit ground vector at fixed $N$, of energy $E$. At $d_\nu=E-\nu N-\min K_\nu$, orthogonality of the two outgoing charge sectors gives
$$
 \|(H-E+2\nu)B\psi\|^2+
 \|(H-E-2\nu)B^\dagger\psi\|^2
 =4\|J_\nu\psi\|^2\le4R_\nu(d_\nu). \tag{6}
$$
For every thermodynamic supporting slope $\mu\in\partial e(\rho)$ at $\rho=7/8$, (2) gives $R_\mu(d_\mu)=O(1/L)$. The **unnormalized** spectral weights outside the two total-energy windows of half-width $\eta$ centered at $E-2\mu$ and $E+2\mu$ sum to at most $4R_\mu(d_\mu)/\eta^2$. A normalized statement requires a lower bound on the weights. This result gives no lower bound on the individual sector minima. For fixed-count vectors with spectral support up to $E+u$, (5) still applies with $d_\nu+u$ to the commutator, even though (6) as written needs an eigenvector.

## Two slopes and a finite-size exclusion test

For real $\nu\ne\mu$, $J_\nu-J_\mu=-2(\nu-\mu)Y$. The squared norm of $2Y\psi$ is $P_q+\langle BB^\dagger\rangle\ge 2P_q-1/(2V)$. Hence
$$
 P_q\le \frac1{4V}+
 \frac{(\sqrt{R_\nu(d_\nu)}+\sqrt{R_\mu(d_\mu)})^2}{2(\nu-\mu)^2}. \tag{7}
$$
In particular any corner of $e$ at $\rho$ implies $\sup_q P_q=O(L^{-1})$, uniformly on the exact canonical ground space. No ordering of the finite particle-addition and removal energies was used.

There is a version for a smooth tangent with unbounded curvature. Fix any supporting slope $\mu$ and let
$$
 F(h)=e(\rho+h)-e(\rho)-\mu h,\qquad \nu=\mu+F(h)/h,\qquad h\ne0.
$$
When $F(h)>0$, convexity gives $0\le r_\nu=e(\rho)-\nu\rho-g(\nu)\le F(h)$. Indeed outside the interval joining the two densities the chord line is below the graph, while inside it exceeds the tangent by at most $F(h)$. For $|h|$ sufficiently small both slopes are uniformly bounded. By (2) and (7),
$$
 P_q\le 1/(4V)+O\left(\frac{h^2}{F(h)}+\frac{h^2}{L F(h)^2}\right). \tag{8}
$$
A one-sided lower bound $F(h)\ge c|h|^\beta$ for all sufficiently small $h$ on that side, $1\le\beta<2$, yields $P_q=O(L^{1-2/\beta})$ by taking $|h|=L^{-1/\beta}$. Unbounded $F(h)/h^2$ even along a sequence forces $P_q\to0$ by taking $L\to\infty$ first. The following refinement gives a sharper coefficient.

## Phase selection at a single density

Let $p>0$ be a subsequential limit of $P_q$ in canonical ground states. When applying the argument to the maximal weight, take maximizing pure vectors. For mixed input one can instead select a pure component of at least the input weight and pass to a further convergent subsequence, which only strengthens the bound. By (7) the supporting slope $\mu$ is unique. For **every** real $\nu$,
$$
 r_\nu\ \ge\ \frac{2p}{C_\nu}(\nu-\mu)^2 . \tag{9}
$$

For the proof, pass to a weakly convergent subsequence of the spectral probability measures of $Y$ on $[-1,1]$ in pure source vectors $\psi$. For every fixed integer $m\ge1$, charge conservation keeps precisely the balanced words in the expansion of $Y^{2m}$. By (4) and $\|B\|\le1$, reordering each to $(B^\dagger B)^m$ costs $O_m(1/V)$ in norm. Thus
$$
 \langle Y^{2m}\rangle_\psi =
 4^{-m}{2m\choose m}\langle(B^\dagger B)^m\rangle_\psi+O_m(1/V).
$$
The limiting moment is at least $4^{-m}{2m\choose m}p^m$ by Jensen. Since the central binomial coefficient is at least $4^m/(2m+1)$, the limiting support contains a point $y$ with $|y|\ge\sqrt p$.

Take a real smooth compactly supported function $f$ inside an $\epsilon$-neighborhood of $y$, nonzero at $y$. For fixed $\epsilon$, the norms of $f(Y)\psi$ are bounded below eventually by weak convergence. Normalize to $\chi$. From the incidence estimates in (4) we have $\|[K_\nu,Y]\|=O_\nu(1)$ and $\|[J_\mu,Y]\|=O_\mu(1/V)$. They remain valid with $Y$ replaced by $f(Y)$, with constants depending on $f$, by Fourier inversion and the Duhamel bound $\|[A,e^{itY}]\|\le |t|\|[A,Y]\|$. Therefore
$$
 \langle K_\nu-\min K_\nu\rangle_\chi/V\longrightarrow r_\nu,\qquad
 \|J_\mu\chi\|\longrightarrow0 .
$$
For the first assertion commute $K_\nu$ through the filter onto its source eigenvector. For the second use (5) on the unfiltered source. Applying the two signs of the rotation bound to $\chi$ and optimizing $t$ gives
$$
 |\langle J_\nu\rangle_\chi|^2
 \le 2C_\nu\langle K_\nu-\min K_\nu\rangle_\chi/V.
$$
Since $|\langle Y\rangle_\chi-y|\le\epsilon$, we have $\liminf_L|\langle J_\nu\rangle_\chi|\ge2|\nu-\mu|(|y|-\epsilon)$ along the chosen subsequence. Letting $\epsilon\downarrow0$ after the size limit proves (9). The filter is used only in this variational test. The original order assumption is at one density and in zero field.

## Consequences for the equation of state

For any interior density $\rho+h$ take $\nu\in\partial e(\rho+h)$. Then $F(h)=(\nu-\mu)h-r_\nu$. Completing the square in (9) gives
$$
 0\le F(h)\le \frac{C_\nu}{8p}h^2,\qquad
 \limsup_{h\to0}\frac{F(h)}{h^2}\le\frac{C_\mu}{8p}<\frac{29}{32p}. \tag{10}
$$
Indeed the nearby slopes tend to $\mu$ by uniqueness and interior convexity, and the last constant follows from (3) and the integer checks. Wherever a second derivative at this point exists, $p\,e''(\rho)\le C_\mu/4$. This controls a tangent at the specified density. It does not imply smoothness throughout an interval or order at any other density.

## Optional improvement using earlier energy inputs

The estimates through (10) are self-contained. One can improve the last comparison by importing three energy inequalities as in [the H11 baseline](../H11/BASELINE.md). We use the [OpenRSI H13 lower bound](https://github.com/OpenRSI-Foundation/hubbard-2d-lean/tree/a1992a2d6795ab26172d34e8d69c8484cf523824/H13-energy-lower) and [the H3 trials at two other fillings](../H3/submission/wang/TRIAL.md), including the trial derived from Jiewen Wang's data. Specifically,
$$
 e(7/8)\ge-0.813065,\qquad e(3/4)\le-0.858591473,\qquad e(1)\le-0.465.
$$
The first applies to total count since spin symmetry at even count gives a balanced representative of every ground multiplet. The balanced occupation-basis matrix is real symmetric, so the same minimum is attained by a real vector. The variational inputs give upper bounds by the thermodynamic limit in [ENERGY](ENERGY.md), along their compatible sizes. For any supporting slope at $7/8$, the chords to $3/4$ and $1$ imply
$$
 0.3642<8(0.858591473-0.813065)\le\mu
 \le8(0.813065-0.465)<2.785.
$$
Thus $C_\mu<6$ and the tangent limsup in (10) is **strictly less than $3/(4p)$** for the H1 normalization and every plane-wave version. The full-matrix version instead has $C_\mu^{\rm all}<16$, hence a bound strictly below $2/p$. Only the chord arithmetic is repeated in this directory.
