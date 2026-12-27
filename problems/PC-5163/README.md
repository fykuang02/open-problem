# PC-5163 · A strong-drive calculation for collisional dephasing of static bands

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-005163/) · [Research record](log.md) · [Checks](check.py) · [Output](check_output.txt)

## What the model predicts

I obtain two heating powers, their amplitudes, and a crossover function in a specified open-system model, including at drive amplitude three. There is a problem for this explanation of Fig. 5 of [Singh et al.](https://arxiv.org/pdf/1809.05554). At fixed dephasing rate the model predicts the **quarter power eventually at every fixed frequency**. Raising the frequency parametrically opens a **square-root** window before that tail. The ordering cautions against assigning the observed slow branch to simple broadening of single-particle transitions. This is an asymptotic test, with no exclusion of apparent slopes over short finite windows.

The observable here is the return averaged over a range of drive durations. This suppresses micromotion. The model keeps the sinusoidal potential, the static-band preparation and measurement and **all** couplings in the selected symmetry sector. The simplifying assumption concerns collisions. At Poisson rate $\gamma$ they erase coherence in the static band basis without transferring quasimomentum or changing band populations at that instant. Equivalently the density matrix obeys

$$
 \dot\rho=-i[H_0/\hbar+g B\cos(\omega t+\theta_0),\rho]
             -\gamma(\rho-\operatorname{diag}\rho).
 \tag{1}
$$

Use the same static lattice $H_0=-E_R\partial_y^2+V_0 B$ with $y=k_L x$, $B=\cos^2 y$, $V_0=10 E_R$, $g=\alpha V_0/\hbar$. Work at zero quasimomentum in the even sector, i.e. Neumann conditions on $[0,\pi/2]$. Let $E_n$, $n=0,1,\ldots$, be the increasing eigenvalues there. Start with the projector on $n=0$, and measure $f_0=\rho_{00}$. Since there is no quasimomentum redistribution this also counts the whole ground band in (1). Any initial phase, including a sine drive, is allowed.

Equation (1) is a model of band dephasing, without detailed balance at a finite bath temperature. A gas with measured decay of static-band Ramsey contrast at a common rate and negligible redistribution would motivate testing (1). It can also be tested with externally imposed band dephasing. This is **not** a derivation of a bath from the contact interaction. In particular there is no inferred value of $\gamma$ at 30 nm. The observed quasimomentum spreading, odd-band occupation and prethermal ensemble are outside this model. See the [review, Sec. VI](https://arxiv.org/pdf/2212.00041), [coherent multiphoton excitation](https://arxiv.org/abs/1604.00850) and [interaction-dependent heating and losses](https://arxiv.org/abs/1706.04819) for context.

## 1. Scales and statements

Use physical time and angular frequencies. Put

$$
 b=8 E_R/\hbar,\quad \nu=\omega/b,\quad \sigma=\gamma/b,\quad
 N=\sqrt{\nu^2+\sigma^2},\qquad A=\frac{g^2\gamma}{16 b^2}.
$$

With the experimental $\Omega=\hbar\omega/(2\sqrt{V_0 E_R})$ and $\alpha=3$, $\nu=\sqrt{10}\,\Omega/4$ and $A=225\gamma/256$. Write $\bar f(T)=T^{-1}\int_0^T f_0(t)\,dt$. This averages the fraction **before** inverting. Throughout, $g>0$ is fixed, with $\gamma$ and $\omega$ bounded away from zero. They may increase in the limits. I obtain

$$
 \begin{aligned}
 N\to\infty,\quad N^2\ll AT\ll N^4:\qquad
  &\bar f(T)\sim \frac{2N}{\sqrt{\pi AT}},\\
 AT\to\infty,\quad N^4\ll AT:\qquad
  &\bar f(T)\sim \frac{8}{3\Gamma(1/4)}(AT)^{-1/4}.
 \end{aligned}                                                      \tag{2}
$$

Here $\ll$ means the ratio tends to zero. More generally the measure $f_0(Tu)\,du$, multiplied by $\sqrt{AT}/N$ in the first regime or by $(AT)^{1/4}$ in the second, converges on bounded duration intervals to the densities

$$
  (\pi u)^{-1/2},\qquad
  \frac{2u^{-1/4}}{\Gamma(1/4)}
$$

respectively. Thus one can average over a fixed fractional bin about $T$ and shrink the relative bin width after taking the limit. No pointwise decay of the oscillations is assumed or proved.

In the crossover $N\to\infty$, $T=N^4/A$, $\nu/N\to q$, define the dimensionless transform

$$
 N\int_0^\infty e^{-s u} f_0(Tu)\,du\ \longrightarrow\
 \mathcal R_q(s)=
 \left[\inf_{v(0)=1}\int_0^\infty
      \left(s v^2+\frac{v'^2}{r_q(x)}\right)dx\right]^{-1},
 \quad
 r_q(x)=1+x^2-\frac{4q^2x^2}{1+x^2}.                                \tag{3}
$$

Here $s>0$, $v$ is real and locally absolutely continuous with finite displayed energy. At a zero of $r_q$ use the integral on the punctured domain with continuity across the zero. For $s=1$ the left side is $N$ times the mean return with an exponentially distributed duration of mean $T$. The transform decreases weakly in $q$ at fixed $s$ by comparison of energies. Certified values at three points are

| $q$ | $\mathcal R_q(1)$ |
|---:|---:|
| 0 | [1.12806, 1.12870] |
| 1/2 | [1.07151, 1.07208] |
| 1 | [0.78616, 0.78647] |

The crossover time scale $(\omega^2+\gamma^2)^2\,16/(b^2g^2\gamma)$ scales as $\alpha^{-2}$ at fixed linewidth. At fixed $\omega$ its dependence on linewidth has a minimum at $\gamma=\omega/\sqrt3$. These statements concern the scale in (3), not a fit-defined plateau lifetime. The first line of (2) requires many bands. Section 6 treats the onset separately. A test with changing scattering length would require independent linewidth measurements and verification of the dephasing hypothesis. For a direct two-frequency test, keep $\gamma$ and $g$ fixed. Hold the lower frequency fixed, let the upper one increase, and take $AT=N_{\rm high}^3$. For any fixed $c>1$ the predicted ratios $\bar f(T)/\bar f(cT)$ tend to $c^{1/4}$ at the lower frequency and $c^{1/2}$ at the upper one. This reverses the assignment suggested by the two finite-time slopes in Fig. 5. The finite $\Omega$ range of the experiment need not be in either limit.

## 2. A resolvent at arbitrary drive amplitude

We prove the statements without replacing the strong sinusoidal drive by golden-rule jumps. Work in the real Hilbert space of square-integrable Hermitian Hilbert–Schmidt observables on the phase circle with normalized phase measure. Write $D$ for deletion of the band diagonal, $P$ for projection onto **constant** diagonals, and $Q=1-P$. The backward resolvent for (1) is the inverse of

$$
 \mathcal L=\lambda+\gamma D
   -\omega\partial_\theta-i[H_0/\hbar,\,\cdot\,]+W,\qquad
 W=-i g\cos\theta[B,\,\cdot\,],\qquad \lambda>0 .
$$

Indeed advancing the drive phase and evolving an observable gives the negative of $\mathcal L-\lambda$ as generator. The free skew part is diagonal on matrix Fourier components after complexification. The remaining operators are bounded, with $W$ skew and $\|W\|\le2g$. Equivalently one can construct the evolution by averaging unitary intervals interrupted by the diagonal projections. The resolvent on the full space and on $Q$ exists by accretivity with the same bound for the adjoint.

Let $R=(Q\mathcal L Q)^{-1}$ on $Q$, $R_0$ its value with $W=0$, and $F=QWP$. Eliminating $Q$ gives the operator $S=\lambda+F^* R F$ on the real diagonal sequences. It is symmetric. In a real static eigenbasis the involution $X(\theta)\mapsto X(-\theta)^{\mathsf T}$ reverses all skew terms and fixes constant diagonals. It therefore conjugates the Schur complement to its adjoint while acting as the identity on its domain. For a real diagonal $p$ let $z=RFp$, $z_o=D z$, $z_d=(1-D)z$. Then

$$
 \langle p,S p\rangle=
 \lambda\|p\|^2+(\lambda+\gamma)\|z_o\|^2+\lambda\|z_d\|^2 .           \tag{4}
$$

With $e_0$ the ground projector, the phase-averaged Laplace transform is

$$
 G(\lambda)=\langle e_0,S^{-1}e_0\rangle
    =1/\inf_{p_0=1}\langle p,S p\rangle .
$$

For a definite starting phase the correction is the corresponding diagonal entry of $-z_d(\theta_0)$ with $p=S^{-1}e_0$. In fact $Fp$ is off diagonal and $W$ sends a diagonal to an off-diagonal matrix. The nonconstant diagonal Fourier modes satisfy

$$
 \|z_d\|\le(2g/\omega)\|z_o\|,\quad
 \sup_\theta\|z_d(\theta)\|_{\rm HS}
 \le (2g/\omega)\left(\sum_{j\ne0}j^{-2}\right)^{1/2}\|z_o\|.
$$

This follows by dividing their forcing by $\lambda-ij\omega$ and applying Cauchy–Schwarz. The continuous representative agrees with the Laplace integral, which is continuous in the starting phase by bounded perturbation on finite times and exponential time cutoff. Since (4) now equals $G$, the correction is $O(\sqrt{G/\gamma})$, negligible when $G\to\infty$.

Put $z^0=R_0 Fp$ (purely off diagonal). The resolvent identity and the diagonal bound give

$$
 \|z^0\|\le\left[1+\frac{2g}{\gamma}(1+2g/\omega)\right]\|z_o\| .
 \tag{5}
$$

Also, $R$ has bounded norm uniformly as $\lambda\downarrow0$ in the stated frequency range. For arbitrary forcing $a$ on $Q$, the diagonal bound becomes $\|(Ra)_d\|\le(\|a\|+2g\|(Ra)_o\|)/\omega$ and $\gamma\|(Ra)_o\|^2\le\|a\|\|Ra\|$, proving this assertion. Hence $\|z\|\le C\|z^0\|$ by $z=z^0-R QW z^0$.

The free quadratic form is explicit. Put $\Delta_{nj}=(E_{n+j}-E_n)/(\hbar b)$, $j\ge1$, and

$$
 c_{nj}=\frac{g^2(\lambda+\gamma)}{2 b^2}|B_{n,n+j}|^2
 \sum_{\pm}\frac{1}{(\Delta_{nj}\pm\nu)^2+((\gamma+\lambda)/b)^2}.
$$

The two Fourier components of the cosine and the two orientations of each pair give

$$
 (\lambda+\gamma)\|z^0\|^2=\sum_{n\ge0,j\ge1}c_{nj}(p_{n+j}-p_n)^2 . \tag{6}
$$

Crucially, (5) alone would give comparison constants. To get the amplitudes in (2) we next localize the *resolvent* estimate in band index.

## 3. Control of the static bands

Bounded perturbation of the Neumann Laplacian gives $E_n=4 E_R n^2+O(V_0)$, hence $\Delta_{nj}=j(n+j/2)+O(1)$. Choosing consistent eigenfunction signs gives

$$
 B_{n,n+1}\to1/4,\qquad
 |B_{n,n+j}|\le C_k(1+n)^{-1}(1+j)^{-k}\quad (j\ge2)
 \tag{7}
$$

for every fixed $k$. Indeed $B$ is tridiagonal in the normalized cosine basis $\cos(2my)$ with off-diagonal coefficient $1/4$ away from the endpoint. For the $n$th eigenvector the norm outside $|m-n|<l$ is bounded by $C^l/[l!(1+n)^l]$. To see this, project the eigenvalue equation there. For $(1+n)l$ sufficiently large the free diagonal separation is at least $c(1+n)l$, and the source is bounded by $V_0$ times the tail at $l-1$. Increasing $C$ covers the remaining finite set. For two centers separated by $j\ge2$, one tail must extend at least $\lceil(j-1)/2\rceil$ for the tridiagonal matrix to connect them. This proves (7).

No nearest step is missing. For consecutive real Neumann eigenfunctions $u,v$ oriented positive at zero, the Wronskian $u v'-u' v$ vanishes at both endpoints and its derivative is $-(E_{n+1}-E_n)uv/E_R$. By the Sturm oscillation theorem there are $n,n+1$ interior zeros. Each interval cut out by the zeros of $u$, including the end intervals, contains a zero of $v$ in its interior. Otherwise integrating the derivative there with both functions oriented positive contradicts the endpoint signs of the Wronskian. Thus the zeros strictly interlace, the Wronskian is negative at every interior extremum, and integration against $B'$ gives a nonzero overlap $\int Buv$. Together with (7) this bounds $|B_{n,n+1}|$ away from zero.

## 4. Variational limit

There are three choices of band scale $m\to\infty$ and auxiliary scale $h$.

| regime | $m$ | $h$ | limiting resistance $r(x)$ |
|---|---:|---:|---|
| square root | $\sqrt{AT}/N$ | $N$ | $1$ |
| crossover | $N$ | $N$ | $r_q(x)$ |
| quarter power | $(AT)^{1/4}$ | $m$ | $x^2$ |

In each case $T=m^2h^2/A$. Write $\lambda=s/T$ for fixed $s>0$, so $\lambda/\gamma\to0$. On compact subsets of $x=n/m>0$ avoiding $x=q$ in the crossover regime,

$$
 \frac{h^2}{A}c_{n1}\to\frac{1}{r(x)} .                             \tag{8}
$$

Convergence is uniform there by (7). In the crossover case use
$\tfrac12\sum_\pm[(x\pm q)^2+1-q^2]^{-1}=1/r_q(x)$.
On the entire range $0\le n\le C m$ the left side is bounded **below** by a strictly positive constant, by nonvanishing of each adjacent overlap, $\Delta_{n1}=O(1+n)$ and $N=O(h)$.

We claim

$$
 \lim \frac{T}{m}\inf_{p_0=1}\langle p,S p\rangle
 =\inf_{v(0)=1}\int_0^\infty(s v^2+v'^2/r)\,dx.                      \tag{9}
$$

**Lower bound.** Consider sequences of bounded scaled energy. By (4)–(6) and the uniform lower bound, the linear interpolants of $p_n$ on the mesh $1/m$ have locally bounded $H^1$ norm. Indeed $m\sum_{n\le C m}(p_{n+1}-p_n)^2$ is bounded, and the mass contribution is $s\sum_n p_n^2/m$. A subsequence converges locally uniformly and weakly in local $H^1$ to $v$ with $v(0)=1$. On the compact sets of (8) project onto the two orientations of the nearest step at the first Fourier harmonics. Call this projection $\Pi$. Then

$$
 \|\Pi(z_o-z^0)\|\le \|\Pi R_0\|\,2g\|z\|=o(\|z_o\|),
$$

since the relevant free denominators grow without bound, and $z_d$ is controlled by $z_o$. In particular the scaled squared-norm cost of replacing $\Pi z_o$ by $\Pi z^0$ is $o(1)$. Equations (6) and (8) give the asserted derivative term by lower semicontinuity. Exhaust the line except for the isolated excluded points. Local $H^1$ compactness already enforces continuity across them.

**Upper bound for the free form.** Sample a smooth real compactly supported profile $v$ equal to one near zero, and flat in neighborhoods of $q$ and $2q$ in the crossover case. The nearest steps give the integral in (9) by (8). The other steps cost $o(1)$. In fact for $j\ge2$ the quantities $h^2 c_{nj}/A$ are bounded by $C_k(1+j)^{-k}$ for any $k$. To check the bound, $h=O(N)$ in the first two regimes. If $\Delta_{nj}<N/2$ each denominator is at least $N^2/4$ by the triangle inequality. Otherwise $h\le C j(n+j)$ and (7), with the lower bound on $\gamma$, suffices. In the quarter-power regime only $n+j\ge c m$ can contribute, since $v$ is flat near zero. There $h=m\le C(n+j)$, so the same bound holds for contributing edges. For fixed $j$ and almost every $x>0$ these scaled weights vanish by (7), with at most isolated resonance exceptions in the crossover case. Use $|p_{n+j}-p_n|\le Cj/m$, $n\le C m$ on nonzero differences, and dominated convergence.

**Upper bound for the full form.** Use the norm scaled by $\sqrt{T(\lambda+\gamma)/m}$, denoted here by $\|\cdot\|_*$. We have $\|z^0\|_*=O(1)$, with its non-nearest part $o(1)$ in that norm. We show $\|z_o-z^0\|_*=o(1)$. When $\gamma\to\infty$ this follows from the off-diagonal version of (5), namely $\|z_o-z^0\|\le(2g/\gamma)\|z\|$. Otherwise pass to a bounded-$\gamma$ subsequence. It suffices to show

$$
 \|R_0 QW z^0\|_*=o(1)
$$

by $R=(1-R QWQ)R_0$ on $Q$ and the uniform bound on $R$. Discard the negligible part of $z^0$. Its remaining indices have $c m\le n\le C m$ and stay away from the flat neighborhoods' centers. In applying $W$ to this part one can discard matrix entries of $B$ beyond the tridiagonal up to $o(1)$ in scaled norm. Indeed (7) bounds both row and column sums of that discarded matrix restricted to high input indices by $o(1)$, splitting steps at $j=c m/2$.

The result has harmonics $0,\pm2$ and band steps at most two. For nonzero steps the free inverse on these components tends to zero uniformly. In the crossover regime a possible second-harmonic resonance for steps one and two lies at $2q$ or $q$, both excluded. In the square-root regime with bounded $\gamma$, $\nu\gg m$, and in the quarter-power regime $\nu\ll m$. The diagonal harmonic zero is projected out. For the other diagonal terms, $\omega\to\infty$ suffices. If $\omega$ also stays bounded, the relevant first-harmonic denominators in $z^0$ have leading term $-i(E_n-E_{n+1})/\hbar$ in one orientation and its conjugate in the other. Dropping the bounded remainder in each denominator incurs relative $O(m^{-1})$ error. The resulting matrix function is real symmetric at every phase because the forcing is $-i$ times a real antisymmetric matrix times a cosine. Its commutator with real symmetric $B$ has zero diagonal. This proves the claim in all subsequences. The remaining diagonal term in (4) is negligible since $\lambda/\gamma\to0$.

Finally the trial profiles used here are dense for the infimum. Clip values to $[0,1]$, then cut off far out, where $1/r$ is bounded. On finite intervals pass to the strictly increasing coordinate $a(x)=\int_0^x r(v)\,dv$. The derivative energy becomes the ordinary squared derivative integral in $a$ by change of variables and Cauchy–Schwarz. Approximate that derivative in $L^2(da)$ by smooth functions vanishing near the finitely many special points and endpoints, preserving its integral by a small correction away from those points. Integrating back gives uniform approximation and preserves the endpoint values. This completes (9).

## 5. Inversion

The infimum on the right of (9) is positive by the trace bound on $[0,1]$ and finite by trial functions. Since $T/m\to\infty$, the phase correction in Section 2 vanishes after multiplication by $m/T$. This proves (3) and its analogues with $r=1,x^2$.

For these last two cases the reciprocal infimum equals the time Laplace transform of $K(u,0)$, with

$$
 K(u,x)=\frac{e^{-x^2/(4u)}}{\sqrt{\pi u}}
 \quad\text{or}\quad
 K(u,x)=\frac{2e^{-x^4/(16u)}}{\Gamma(1/4)u^{1/4}}
$$

respectively. Direct differentiation gives $\partial_u K=\partial_x(K_x/r)$, with zero flux at the left endpoint for positive times. Each integrates to one on $x\ge0$ and tends weakly to unit mass at zero. Consequently its Laplace transform $k(x)$ satisfies $\int (s k v+k' v'/r)=v(0)$ by integration by parts. The integrals are well-defined. One has $K_x/r=-x K/(2u)$ for the Gaussian and $-x K/(4u)$ for the quartic. Integrating this expression against $e^{-s u}$ bounds $k'/r$ near zero, and both $k$ and its flux decay exponentially or faster at infinity. Thus $k/k(0)$ minimizes the form by completing the square. This proves the transform formula.

To deduce the duration-bin claims from the transforms, weight the nonnegative measures $m f_0(Tu)du$ by $e^{-u}$ and push them to $[0,1]$ via $e^{-u}$. Convergence of all polynomial moments, including the total mass, follows from the transforms at positive integers. Polynomial approximation gives weak convergence to the corresponding weighted measures from the displayed kernels. The endpoints of each finite duration bin have zero limiting mass, so one can remove the weight on that bin. Integrating up to $u=1$ yields (2).

## 6. A separate scale for departure from the initial band

There is a shorter scale $T_0=N^2/A$. In the limit $N\to\infty$ the return on this scale, in the same duration-bin sense as (2), is

$$
 f_0(T_0 u)\,du\ \longrightarrow\
 \langle e_0,e^{-u L_B}e_0\rangle\,du,\qquad
 (L_B p)_n=16\sum_{l\ne n}|B_{nl}|^2(p_n-p_l).
 \tag{10}
$$

This gives a second experimental discriminator. The scale for initial loss varies as $(\omega^2+\gamma^2)/(g^2\gamma)$ while the scale for the late crossover has an **extra** factor $N^2$. The normalized onset curve in (10) starts at one, with slope $-16(\langle B^2\rangle_0-\langle B\rangle_0^2)$ in the static ground state. It decreases to zero by the spectral theorem since the connected graph has no square-summable constant mode. The slope refers to the limit curve, not the microscopic quench at time zero.

Here is a proof of (10), including the extra cancellation needed at small band indices. Set $\lambda=s/T_0$. The limit of $T_0$ times the minimizing form in Section 2 is

$$
 \inf_{p_0=1}\big(s\|p\|^2+\langle p,L_B p\rangle\big).
$$

For the lower bound, bounded scaled energy gives weak subsequential compactness of the diagonal vectors. On any finite set of pairs and first harmonics the projected free inverse tends to zero, because either the frequency or damping is large. As in Section 4, (4) then bounds the energy below by the free contribution on these pairs up to a vanishing error. Each $T_0c_{nj}$ tends to $16|B_{n,n+j}|^2$. Exhausting all pairs proves the lower bound.

For the upper bound take a fixed finitely supported $p$. Such trials suffice since $\|L_B\|\le32$ by the row sums of $|B_{nl}|^2$. Formula (7) gives summable domination for the free energy by the same argument as in Section 4 with $h=N$, including the finitely many active nearest steps. Thus in the scaled norm $\sqrt{T_0(\lambda+\gamma)}\|\cdot\|$ the tails of $z^0$ outside finite sets are uniformly small. Large $\gamma$ is handled as before. If $\gamma$ remains bounded, then $\omega\to\infty$. For fixed indices the leading first-harmonic response is a matrix times $\sin\theta$ because the free denominators to leading order are $\mp i\omega$. Replacing the exact response on those indices by this one has vanishing scaled error. Multiplication by $\cos\theta$ in $W$ leaves only the second harmonics, so $R_0 QW$ applied to this response has vanishing scaled norm. Indeed after scaling the fixed-index leading matrix is bounded in a finite-dimensional subspace, and the free inverse on the second harmonics converges strongly to zero by pointwise convergence and uniform boundedness. There is no static second-order forcing left. Using the resolvent identity from Section 4 gives the desired upper bound. Since $T_0\to\infty$, the starting phase correction is negligible again. Taking the reciprocal and using the same moment argument proves (10).

## 7. Interval checks

For the table, let $s=1$ and partition $[0,12]$ into steps of size $h_0=1/2048$. On an interval with resistance $d_i=\int r_q$, the least derivative cost at fixed endpoint values is their squared difference divided by $d_i$, attained by linear interpolation in the resistance coordinate. A nonnegative nonincreasing profile suffices by taking the running minimum of the absolute value. Use mass $h_0$ at each right endpoint and discard the outer tail for a lower bound on the infimum. For an upper bound impose zero at 12 and put the mass at the left endpoints. The minimizing discrete nodal profile can also be taken nonnegative and nonincreasing by the same running-minimum argument, so its interpolation gives the stated upper bound. Reverse the bounds on taking reciprocals.

Eliminating a node carrying quadratic cost coefficient $B$ across one segment gives $B/(1+d_i B)$ by minimizing a scalar quadratic. Add the interval mass before elimination for the lower bound, after elimination for the upper bound. The [program](check.py) rounds the coefficients outward with integer scale $10^{36}$. For $a=4q^2$, integrate $r_q=x^2+1-a+a/(1+x^2)$. The inverse tangent difference across cell $i$ starting at zero-based index $i$ is $\arctan[D/(D^2+i(i+1))]$, $D=2048$. The alternating series through the cubic and quintic terms brackets it. The two extra rows in the output use $r=1,x^2$ as controls. The three scalar quadratures are numerical checks of the Lorentzian factors, independent of the certified table. A separate two-level test with unit energy splitting in angular frequency units, $B_{01}=1/\sqrt8$, $g=3$, $\gamma=0.8$ and harmonics from $-6$ through $6$ checks (4) and compares the onset resolvent to $(1+1/5)/2$ from (10) at $s=1$. It tests factors of two and the strong-drive calculation on a toy model, with no error claim for the Fourier truncation.

Run `python -B -I -X utf8 check.py` with Python 3.14.0 and the standard library. The problem specifies expert review. Neither the checks nor the limit theorem validate (1) for the experimental interacting gas.
