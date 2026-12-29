# PC-4572 · Energy-resolved orbit weight and variance-matched controls in finite spin-one rings

> **Scope correction, 29 December 2026.** The original counts depend on a one-sided control list. Adding the suggested negative parameter eliminates all factor-five orbit hits at these sizes. The counts below cannot identify orbit-specific enhancement. See the [review](https://github.com/OpenRSI-Foundation/physics-commons/issues/11709#issuecomment-8171889369) and [follow-up calculation](follow-up-11709/README.md).

[Problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-004572/) · [Original manuscript](https://github.com/fykuang02/open-problem/blob/1883fe4c1f2021b33919ed8f5564de23ec3d9cee/problems/PC-4572/README.md) · [Review by Schuture](https://github.com/OpenRSI-Foundation/physics-commons/issues/8718#issuecomment-8098399463)

**Correction by Feng-Yuan Kuang.** I withdraw the inference from the original contrast to special eigenstates on this orbit. Schuture pointed out that the reference must be conditioned on energy and supplied a nearby control with larger variance. I derive both signs of the variance shift below and construct arbitrarily close controls that exactly match the first two energy moments. On a short arc the limiting Gaussian argument then gives a ratio of one.

**New finite-size result.** I replace the original diagnostic by a whole-orbit weight, an average over neighboring levels in the same symmetry sector, and 14 families of off-orbit comparisons matched at each quadrature point. For $N=11,R=4$, four eigenstates in $|E|<0.5$ clear a factor of five on all three tests below. The strongest has 6.49 times the mean orbit weight of its 21-level neighborhood. Its orbit weight is 6.67 times the largest control weight and 8.68 times the largest control after each is divided by its own local mean, using the same normalization for the orbit. Its two-site trace distance from that neighborhood is 0.0227.

This is finite-size evidence of **individual matched contrasts**. Off-orbit controls also produce peaks at other eigenstates. The data do not show a statistical excess of peaks for the orbit or establish a thermodynamic scar sequence. The asymptotic ETH question remains open.

## 1. Orbit and references

Use the periodic Hamiltonian in the question at $p=1/2$,

$$
 H=p\sum_i s_i^x+\frac{1}{R}\sum_{i=1}^N\sum_{r=1}^R h_{i,i+r},\quad N>2R .
$$

In the ordered basis $(0,b,d)$, with $b=(|+1\rangle+|-1\rangle)/\sqrt2$ and $d=(|+1\rangle-|-1\rangle)/\sqrt2$, $s^x$ interchanges $0,b$ and annihilates $d$. The pair term interchanges $0b,b0$ and $0d,d0$, and flips both labels $b\leftrightarrow d$ when both sites are nonzero, each with amplitude $1/2$. Spin inversion is $F=\operatorname{diag}(1,1,-1)$. All data use the translation-, reflection- and global spin-inversion-even sector.

For the orbit through $0$ in [Evrard et al., Eq. (10) and Appendix E](https://arxiv.org/pdf/2401.06848), choose the bright component real and nonnegative. One half of the zero-energy pendulum orbit is

$$
 x=\sin^2\varphi,\qquad
 u(\varphi)=(-x\sqrt{1-x}+i\sqrt{x(1-x+x^2)},\sqrt{1-x},0),\qquad
 0<\varphi<\pi/2 .
$$

Indeed for $u=(A,B,0)$ the energy per site is $\operatorname{Re}(A^* B)+x(1-x)$ with $x=|A|^2$. Thus $|\dot x|^2=x(1-x)(1-x+x^2)$, and the other branch gives conjugate spinors. In a real eigenbasis the full time average $Q_i$ is the normalized integral of $|\langle i|u(\varphi)^{\otimes N}\rangle|^2$ with weight $(1-x+x^2)^{-1/2}d\varphi$. This time measure matters at both crossings.

### Why the original diagnostic fails

For a shell $s\le E/\sqrt N\le s+1$ and an arc weight $q_i$ normalized by the **full** period $T$, the sector average of $D_Nq_i$ in the shell tends to

$$
 \frac{T^{-1}\int_{\rm arc}g_{v(t)}(s)\,dt}{g_{v_{\rm tr}}(s)},
 \qquad v_{\rm tr}=\frac16+\frac{2}{9R}.
$$

Here $D_N$ is the sector dimension, $v$ the variance per site, and $g_v$ the centered Gaussian probability in the scaled interval. The numerator can decay much more slowly than the denominator. A large value relative to $1/D_N$ therefore needs no exceptional eigenstate at that energy.

For a normalized one-site spinor $u$, set $f=p s^x$, $Y=h(u\otimes u)$, $T_u=(I\otimes\langle u|)Y$, $P=I-|u\rangle\langle u|$. Grouping the one-site and two-site deviations in $H u^{\otimes N}$ gives the exact formulas

$$
 e=\langle u|fu+T_u\rangle,\qquad
 v=\|P(fu+2T_u)\|^2+R^{-1}\|(P\otimes P)Y\|^2 .
 \tag{1}
$$

A site meets $2R$ bonds, and the $NR$ double deviations are mutually orthogonal. At $u=b$, $v_b=1/4+1/(4R)$.

Take $u=(c,\sqrt{1-a-c^2},\sqrt a\,e^{i\theta})$, with $c$ real, $a>0$. Writing $B=\sqrt{1-a-c^2}$, the mean is $cB+c^2(1-c^2)+2B^2a\cos^2\theta$. Its derivative in $c$ is one at $a=c=0$. On the zero-mean branch $c=-2a\cos^2\theta+O(a^2)$, the one-site contribution in (1) is $1/4+a(-1/4+2\cos^2\theta)+O(a^2)$ and the unscaled double contribution is $1/4-2a\cos^2\theta+O(a^2)$. Thus

$$
 v-v_b=a\left[-\frac14+(2-2/R)\cos^2\theta\right]+O(a^2).
 \tag{2}
$$

The reviewer's real control has coefficient $7/4-2/R>0$ for $R\ge2$. The original imaginary control has coefficient $-1/4$. The original contrast may therefore reverse simply by changing a control's phase.

### Exactly matched nearby controls at fixed range

For $R\ge2$ first solve the mean constraint for $c$. Then $(v-v_b)/a$ extends analytically to zero since inversion symmetry makes the moments even in $\sqrt a$. Its zero at $\cos^2\theta=R/[8(R-1)]$ has nonzero angular derivative. The implicit function theorem therefore gives **exact matching** for every sufficiently small fixed $a>0$. The two-by-two Jacobian in $(c,\theta)$ at each such root is nonsingular. Vary the target variance along a sufficiently short bright arc to obtain a matching family. The arc size can depend on $a$.

The same conclusion holds after normalized even projection for sufficiently large $N$ at this fixed $a$, with a small readjustment of $(c,\theta)$. The norm squared of the projection is $(1+(1-2a)^N)/2$. The first two moments and their first derivatives differ from the product quantities by at most a polynomial in $N$ times $(1-2a)^{N-4}$ from untouched sites. This also holds for variance per site, using the product rule. On a compact subarc the Jacobian stays uniformly nonsingular, so the projected equations retain nearby roots by the implicit function theorem or contraction in small neighborhoods of the unprojected roots.

The fixed-range Gaussian limit proved in the appendix applies uniformly to these spinors by the same bounded word expansion. The projected and orbit families then have identical limiting shell mass when integrated with the same arc measure. In particular **the original Gaussian argument yields no contrast under matching**.

## 2. Finite calculation with two kinds of matching

[Program](matched.py) · [Output](matched_output.txt). At each orbit quadrature point solve for $c,\theta$ in

$$
 u_{\rm off}=(c+i\gamma,\sqrt{1-a-c^2-\gamma^2},\sqrt a\,e^{i\theta}).
$$

All spinors are off the orbit. For each row below and each listed $a$ the two equations fix mean energy zero and variance equal to that of the orbit spinor at that point.

| Moment constraints applied to | $\gamma$ | $a$ |
|---|---:|---|
| Normalized even projection | 0 | 0.19, 0.20, 0.21 |
| Unprojected product | 0.10 | 0.19, 0.20, 0.21 |
| Normalized even projection | 0.20 | 0.18, 0.20, 0.22, 0.24 |
| Normalized even projection | 0.30 | 0.17, 0.19, 0.20 |
| Normalized even projection | 0.35 | 0.16 |

These are finite, exploratory choices where the solver tracks roots across the orbit. They are distinct from the arbitrarily close short-arc construction above. Start at $(-0.32,0.9)$ and continue from the preceding root. The program checks both moment constraints at every sampled point. It uses (1) in the product case and the actual finite ring matrices otherwise. The largest residual in the two quantities per site is below $1.6\times10^{-13}$ on both grids, with the second quantity evaluated as the raw second moment per site on the projected zero-mean branch. Product controls are normalized in the comparison sector after computing the constraints. This multiplies their raw weights by the constant $2/(1+(1-2a)^N)\ge1$ and leaves their ratios to their own shell mean unchanged. The two types of matching are separate tests. Matching before projection need not persist after projection.

The orbit and each of the fourteen control averages use 128 midpoint nodes on $[0,\pi/2]$ and the same normalized time weights. The largest absolute change in any eigenstate weight on halving the grid size is below $7\times10^{-12}$. These checks give numerical accuracy diagnostics, not certified intervals or a uniqueness claim for the roots.

The code enumerates dihedral orbits of strings with an even number of $d$ labels. The normalized orbit sums form the sector basis. A transition from a representative in a class of size $m$ to a class of size $m'$ acquires the factor $\sqrt{m/m'}$. Uniform product amplitudes require only the occupation counts in the three labels. Real symmetric diagonalization yields the complete sector spectrum in each case. The minimum adjacent gaps exceed $10^{-5}$ and the displayed eigenpair residual norms are below $10^{-13}$. The choices avoid the all-to-all ring $N=2R+1$ and the ring missing just a matching $N=2R+2$, both of which have extra permutation symmetries.

### Energy neighborhoods and contrasts

Sort by energy in this sector, with ranks starting at one. For each candidate $|E_i|<0.5$, use the $2k+1$ consecutive levels centered at $i$, **including** $i$, even if the neighborhood extends just outside the scan interval. This compares at the available energy resolution. In a nondegenerate spectrum an exact energy eigenspace average would equal the observation. Write $m_i(P)$ for the neighborhood average of weights $P$. If $C^{(a')}$ denotes each normalized control average, use

$$
 A_i=\frac{Q_i}{m_i(Q)},\qquad
 B_i=\frac{Q_i}{\max_{a'}C_i^{(a')}},\qquad
 C_i=\frac{Q_i/m_i(Q)}{\max_{a'}[C_i^{(a')}/m_i(C^{(a')})]} .
$$

The first ratio removes the orbit's local spectral envelope. The second tests all controls on the same state. The third also removes each control's local envelope, allowing higher moments to differ. Define the score as the minimum of all three. The main choice is $k=10$. For sensitivity also use $k=5$ and $20$.

| $N,R$ | Sector dimension | Candidates | Score $>3$ | Score $>5$ | Score $>3$ at all three widths |
|---|---:|---:|---:|---:|---:|
| 9,3 | 630 | 157 | 2 | 0 | 1 |
| 10,3 | 1652 | 392 | 8 | 2 | 3 |
| 11,3 | 4270 | 989 | 27 | 3 | 13 |
| 11,4 | 4270 | 1031 | 18 | 4 | 12 |

The next table gives the highest score at each size. For a block of $\ell$ neighboring sites, $d_\ell$ is half the trace norm of the difference between that eigenstate's reduction and the reduction of the uniform mixture of the same 21 levels. The code constructs the full spin amplitudes and contracts the complementary indices.

| $N,R$ | Rank | Energy | $A_i$ | $B_i$ | $C_i$ | $d_1$ | $d_2$ |
|---|---:|---:|---:|---:|---:|---:|---:|
| 9,3 | 313 | −0.115490 | 3.814 | 8.440 | 8.990 | .04993 | .08646 |
| 10,3 | 775 | −0.249220 | 5.487 | 15.84 | 8.949 | .02506 | .05910 |
| 11,3 | 2731 | 0.490579 | 6.969 | 12.77 | 8.295 | .00972 | .02682 |
| 11,4 | 2496 | 0.202381 | 6.486 | 6.667 | 8.684 | .00200 | .02269 |

For the last row the energy interval is $[0.192148,0.212529]$ after rounding. Its orbit weight is $0.000775237$. At 11 and 41 levels its first ratio is 4.736 and 6.623 respectively, and the third is 6.676 and 12.494.

**Selection check.** I first used only the first six controls. Adding eight more lowers the $N=11,R=4$ count above five from eight to four and changes the maximizing level. Also, of the 1,031 candidates, 65 exceed three times the orbit's own shell mean before comparison with controls. The individual off-orbit families give 66 to 78 such exceedances against their respective means. These counts show why isolated large peaks should not be interpreted as evidence of a systematic statistical advantage. No significance test against a chaotic eigenvector model is implied. Neither the short list of sizes nor the distances of selected states establish ETH as $N$ grows. A larger fixed-range study with additional controls and finite-size scaling would be needed.

## Appendix · What survives of the original estimates

The following statements concern the **old**, unequal-width references only. They retain the mathematical bounds while separating them from the finite-size comparison above.

For fixed $R$ and a short arc $A$ about $b$, write $w(t)=u(t)^{\otimes N}$ and $q_n=T^{-1}\int_A|\langle n|w(t)\rangle|^2dt$. The original family used normalized even projections of $(\sqrt{1-a}\,b+i\sqrt a\,d)^{\otimes N}$, averaged uniformly on $[a_0,2a_0]$ with $0<a_0<1/4$. Call these older averaged weights $B_n^{\rm old}$.

**Shell mass.** These controls have zero mean and variance per site $(1-a)/4+1/(4R)$ before projection. The normalized trace variance per site is $1/6+2/(9R)$ by the traces of $(s^x)^2$ and $h^2$ (both equal two) and vanishing partial trace of $h$. For fixed moments of the centered Hamiltonian divided by $\sqrt N$, group occurrences in each word by intersecting supports. A singleton component vanishes. A fixed word pattern with $j$ connected components has $O_{k,R}(N^j)$ realizations by bounded range, where $k$ is the order. Only pair components contribute in the limit. Replacing the disjoint pair sums by unrestricted variance factors costs a power of $N$ because every new intersection removes a free placement. This yields the determining Gaussian moments with bounded errors uniform in the spinors at fixed order.

Projection interference vanishes by the untouched-site factor in Section 1. For the sector trace, average over the $4N$ joint symmetries. Nontrivial dihedral permutations have at most $N/2+1$ cycles, giving a trace bound $O_{k,R}(3^{N/2+1})$ against a fixed word by contraction around each cycle. Pure inversion alone gives a factor one at every untouched site. Thus $D_N\sim 3^N/(4N)$ and the same Gaussian law holds in the sector trace. Integrated shell probabilities follow by bounded convergence.

Shrink $A$ so its minimum variance exceeds both the trace and the maximum old control variance. For any fixed $K>0$, one may then choose a sufficiently large but fixed $s>0$ so that the limiting shell mass of $q_n$ exceeds $4K$ times the sum of the two old masses (sector Haar and old controls), by the Gaussian tail exponents. For sufficiently large $N$ the states satisfying $q_n>K(D_N^{-1}+B_n^{\rm old})$ in that shell carry a positive total arc mass bounded away from zero. This proves an unequal-envelope estimate alone.

**Individual and eigenspace bounds.** This step uses the mismatch of the exact and variational velocities. Define the orbit frame $W=T^{-1}\int_A |w(t)\rangle\langle w(t)|dt$ and its exact short-time average

$$
\bar W=\frac1{2s_0}\int_{-s_0}^{s_0} e^{-isH} W e^{isH}ds.
$$

The compression of $\bar W$ to any one eigenspace equals that of $W$. For **individual** $q_n$ an operator norm bound suffices. The total over a degenerate eigenspace needs a separate spectral measure argument.

At the bright crossing choose the parallel phase. The variational velocity of $w$ is the field contribution to $-iHw$ because the pair term contributes only two-site deviations. Their real Gram matrix per site on the projective tangent space is

$$
\begin{pmatrix}
1/4&1/4\\
1/4&1/4+1/(4R)
\end{pmatrix},\qquad \det=1/(16R).
$$

The two velocities stay independent on a sufficiently short arc for fixed $R$. For small enough $A,s_0$ there is consequently a $c_0>0$ such that

$$
|\langle w(t)|e^{-isH}|w(t+h)\rangle|
\le e^{-c_0 N(h^2+s^2)}
\quad (t,t+h\in A,\ |s|\le2s_0). \tag{A1}
$$

Here are the uniform remainder details. Divide the matrix element by $\langle u(t)|u(t+h)\rangle^N$. This evaluates the exponential in a normalized product functional whose one-site norm is at most two. Expand $e^{zH}$ in words of bounded local terms with labels linked when their supports meet. Group by connected components of the distinct labels. The functional factors on disjoint supports and the interleaving multinomials cancel the exponential factorials. The normalized sum is over mutually nonadjacent connected sets $S$ with absolute activities bounded by $(e^{4J|z|}-1)^{|S|}$, where $J$ bounds each term norm. This follows by summing each positive multiplicity and using at most two sites per occurrence.

If the label graph has maximum degree $\Delta$, the number of size $k$ sets through a specified vertex is at most $(1+\Delta)^{2k}$ by tracing a spanning tree. In the sum on any induced graph the ratio to the sum deleting a vertex differs from one by at most

$$
\sum_{k\ge1}(1+\Delta)^{2k}(e^{4J|z|}-1)^k 2^{(1+\Delta)k}.
$$

Induct on the number of vertices. A chosen component through the vertex deletes at most $(1+\Delta)k$ vertices, each smaller inverse deletion ratio bounded by two. Choose the disk so the sum is below $1/2$, closing the induction. Summing analytic logarithms gives a bound $O_R(N)$ on that disk. This extends the short-time expansion used in [PC-3548](https://github.com/OpenRSI-Foundation/physics-commons/issues/5623) to off-diagonal product functionals.

Cauchy bounds now give a uniform $O_R(N|s|^3)$ remainder after the second order in $s$. The coefficients per site are the local mean and the intersecting-term covariance sum in the product functional, smooth in $h$ with bounded derivatives. The factored single-site overlap is smooth and stays away from zero. Consequently the logarithm of the modulus divided by $N$ has uniform third-order remainder in $(h,s)$. Its quadratic part is minus one half the projective velocity Gram form per site, by differentiating the overlap of normalized vectors at coincidence. Positivity at the crossing and continuity prove (A1).

The synthesis operator with columns $e^{-isH}w(t)$ and measure $dt\,ds/(2s_0T)$ has product with its adjoint equal to $\bar W$. Its Gram kernel is bounded by (A1) on differences of the coordinates. Integrating this Gaussian in either variable pair costs $O(1/N)$. The elementary integral norm bound from Cauchy–Schwarz therefore gives $\|\bar W\|\le C/N$, and $q_n\le C/N$. Together with the positive mass above this proves an extensive count of orthogonal eigenstates under the old comparison.

For a distinct-energy count, fix $t$ and write $\mu_t$ for the spectral probability of $w(t)$. Equation (A1) at $h=0$ and the nonnegative triangular Fourier kernel imply

$$
\mu_t(\{a\})\le \int \operatorname{sinc}^2(s_0(E-a)/2)\,d\mu_t(E)
\le\frac1{s_0}\int_{-s_0}^{s_0}e^{-c_0Ns^2}ds=O(N^{-1/2}).
$$

Here $\operatorname{sinc} y=\sin(y)/y$. Integrating over $A$ gives this bound on the **total** $q_n$ in a single eigenspace, regardless of degeneracy. This implies at least order $\sqrt N$ distinct energies.

### Local test for the old comparison

For fixed $\ell,\epsilon$, at most $D_N e^{-\gamma N}$ basis states in the sector can fail the local test, for some $\gamma>0$ and large $N$. A finite Hermitian basis on the block converts trace-norm failure to deviation by a fixed amount in some traceless observable. Include both signs. All translations have the same expectation in a momentum-zero state, so average over $\lfloor N/\ell\rfloor$ disjoint blocks. For a fixed centered observable $O$, spectral Jensen gives

$$
e^{t\langle n|\sum_j O_j|n\rangle}\le
\langle n|e^{t\sum_j O_j}|n\rangle .
$$

Summing over the deviating states and bounding by the full trace costs $3^N(\operatorname{Tr}(e^{tO})/3^\ell)^{\lfloor N/\ell\rfloor}$. The centered log moment is $O(t^2)$, so a sufficiently small fixed $t>0$ proves exponential rarity after the threshold factor, since $3^N/D_N$ is polynomial. In particular the shell microcanonical local limit is also the infinite-temperature state.

Bad states with $D_N q_n<e^{\gamma N/2}$ carry at most $e^{-\gamma N/2}$ total arc mass. After discarding them, a positive mass in the old inequality remains. Either the good states or the exponentially enhanced bad states carry at least half of it. The individual bound $C/N$ yields at least $cN$ locally good states satisfying the old inequality, or at least $cN$ bad ones with $D_Nq_n\ge e^{\gamma N/2}$, for some $c>0$. If the second possibility is excluded by a subexponential upper bound on $D_N q_n$ in each such shell, take successively larger fixed $K,\ell$ and smaller $\epsilon$, raising the size thresholds so $E_n/N\to0$. This yields conditional local convergence to infinite temperature along a sequence satisfying the old inequality. Counting rarity alone does not supply that extra upper bound.


## Reproduction

Run `python -B -I -X utf8 matched.py` with Python 3.14.0, NumPy 2.4.3, SciPy 1.17.1 and threadpoolctl 3.6.0. The [original checks](https://github.com/fykuang02/open-problem/blob/1883fe4c1f2021b33919ed8f5564de23ec3d9cee/problems/PC-4572/check.py) and [original output](https://github.com/fykuang02/open-problem/blob/1883fe4c1f2021b33919ed8f5564de23ec3d9cee/problems/PC-4572/check_output.txt) test the older analytic estimates, independently of the new diagonalization. The calculations neither estimate the orbit instability nor resolve the thermodynamic question.
