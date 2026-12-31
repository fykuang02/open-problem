# A growing radius for mean energy loss around the phi-four kink without parity

Feng-Yuan Kuang (Huazhong University of Science and Technology)

[PC-90524](https://openrsi.foundation/openrsi-physics/commons/p/PC-090524/) · [Research summary](log.md) · [Check](check.py) · [Output](check_output.txt)

OpenAI Codex assisted with derivation, comparison, writing and verification. Partial result for expert review.

In the rescaled coordinates of [#13355](https://github.com/OpenRSI-Foundation/physics-commons/issues/13355) (both physical variables divided by $\sqrt2$), take the same $H^1\times L^2$ perturbation size at most $\delta$, modulation center and perturbation $u,w$. Under the same joint limit $\delta\downarrow0$, $|I|\delta^2\to\infty$, I obtain
$$
 \frac1{|I|}\int_I\int_{-R}^R(|u|^2+|u_x|^2+|w|^2)\,dx\,dt=o(\delta^2)
 \qquad\text{for any }1\le R=o(\delta^{-2/3}).
$$
The continuous part alone has bound $C R\delta^{8/3}$ on every interval of length at least $\delta^{-4/3}$. There is no parity or spatial-weight condition. The estimate also holds with the instantaneous boosted profile subtracted, since the energy-norm discrepancy is $O(\delta^2)$ uniformly on the line by exponential decay. This strengthens the spatial range of the fixed-radius mean estimate. It does not prove fixed-data asymptotic stability or velocity convergence in [#3897](https://github.com/OpenRSI-Foundation/physics-commons/issues/3897).

## Modulated free variables

For context see [#4768](https://github.com/OpenRSI-Foundation/physics-commons/issues/4768) for short-period rigidity and conditional modulation bounds. We use [the fixed-radius theorem, modulation equations and factorization in §1 of [#13355](https://github.com/OpenRSI-Foundation/physics-commons/issues/13355)](https://github.com/yuema137/physics-commons-tasks/blob/f6eca03741b093bb0faed2bb3dda38a383a4e42d/results/pc-090524-pc-90524/kink-mean.md) as inputs. Here $h=\tanh x$, $V=h'$, $Y=h\,\mathrm{sech}\,x$, $b=y'$, $D_t=\partial_t-b\partial_x$, $L=-\partial_x^2+4-6V$, and
$$
 D_t u=w,\qquad D_t w=-Lu-6hu^2-2u^3-b^2V'+b'V,\qquad
 \|u\|_{H^1}+\|w\|_2+|b|\le C\delta .
$$
Write $\Omega=(4-\partial_x^2)^{1/2}$, $D=\partial_x^2+3h\partial_x+2$, $M=[\Omega^2(\Omega^2-3)]^{-1/2}$ and $Q=MD$. Then $Q^*Q=P_c$ removes $V,Y$, $QQ^*=1$ and $QL=\Omega^2 Q$. Put $v=P_cu$, $z=P_cw$. Use $a_\pm=\Omega Qu\pm iQw$, bounded in $L^2$ by $C\delta$. They solve
$$
 (D_t\pm i\Omega)a_\pm=F_\pm+G_\pm,\qquad
 \|F_\pm\|_2\le C\delta\|v\|_\infty,\qquad
 \|\langle x\rangle^2G_\pm\|_2\le C\delta^2. \tag{1}
$$
Here $F_\pm=\mp iQ(6hv^2+2v^3)$. Terms in the nonlinear difference have a factor $u-v$ proportional to $Y$ and another factor $O(\delta)$ in sup norm. Also $QV=0$ and $b^2 V'$ is localized. The two transport commutators are multiples of $b\Omega M V\partial_xu$ and $bM V\partial_x w$ since $[D,\partial_x]=-3V\partial_x$. For the latter write $V\partial_xw=\partial_x(Vw)-V'w$. These weighted estimates follow by commuting $x,x^2$ through bounded Fourier multipliers with bounded first two symbol derivatives. For $Q$ first move derivatives to the left of $h$. The computations use distributional derivatives and give $L^2$ sources, so the free Duhamel formula follows by translation and Fourier integration.

## Two block bounds

Let $U(t,s)$ be the free half wave of either sign with translation $\int_s^t b$. On any block $J$ of length $T\ge1$, the following estimates hold for all the smooth order-zero multipliers $B$ below, whose symbols and their $j$th derivatives are bounded by $C_j\langle k\rangle^{-j}$ for $j\ge0$:
$$
 \sup_x\|[BU(\cdot,s)f](x)\|_{L^2(J)}
 \le C T^{1/4}\|f\|_2,\qquad
 \|\Omega^{-1}BU(\cdot,s)f\|_{L^2(J;L^\infty)}
 \le C T^{1/4}\|f\|_2. \tag{2}
$$
For the first inequality, on bounded frequencies the squared-operator kernel at fixed $x$ is bounded by $C|t-t'|^{-1/2}$ by the second derivative test for $\Omega$ (the extra phase is linear). On a smooth dyadic annulus $|k|\sim K\ge8$ the group speed is bounded away from the center speed, which is below $1/4$. Two integrations by parts give $CK(1+K|t-t'|)^{-2}$. A direct Schur sum of these absolute majorants would lose a logarithm. The following argument gives the requisite uniform estimate instead.

Split the high-frequency half wave into the linear phase $\pm |k|$ and a remainder **on each half-axis**. On $|t-t'|\le1$ subtract the linear-phase kernel before taking absolute values. One may first drop $B$ by absorbing it into $f$, so the kernel only has smooth low/high cutoffs. For the linear phase the full positive or negative half-wave evaluated at a fixed point is a one-sided Fourier transform at a monotone argument with derivative bounded away from zero, bounded by Plancherel and a change of variable. On a block of length one the difference of the kernels on the annulus has the improved bound
$C|t-t'|(1+K|t-t'|)^{-2}$
since $e^{\pm i(t-t')(\Omega-|k|)}-1$ and its first two rescaled derivatives are $O(|t-t'|/K)$. These bounds sum integrably. This proves the high-frequency estimate on blocks of length at most one. For longer intervals pair neighboring unit blocks by the same proof on intervals of length two and use the first annular bound for nonneighboring blocks, where it sums to $C|t-t'|^{-2}$. Equivalently apply Schur to the matrix of these block operator norms. The resulting high-frequency bound is $O(1)$, so the first estimate in (2) is understood with $1+T^{1/4}$ when $T<1$.

For the second estimate evaluate along any measurable spatial path. On each high annulus the second derivative test gives $CK^{-1/2}|t-t'|^{-1/2}$ for the output-operator kernel because $\Omega''\asymp K^{-3}$ and the squared multiplier costs $K^{-2}$. These bounds sum. Schur and approximation of the sup over a countable dense set give the second estimate as written.

Consequently either output norm on the left of (2), using the respective multiplier, is bounded for a retarded Duhamel term with source $G$ by
$$
 C T^{1/2}\|\langle x\rangle^2G\|_{L^2(J\times\mathbb R)},\qquad T\ge1. \tag{3}
$$
Indeed on a past half-block to its future half the map factors through free data by composition. The dual estimate from the first bound in (2), integrated against the weight, costs $C(1+\ell^{1/4})$ for half-length $\ell$, and the output costs the same. Split the triangle into dyadic sibling rectangles down to unit length; at each scale the input and output intervals separately are disjoint so the costs add in squares across rectangles. For the first norm take the supremum in space after the square sum. The scale costs sum to $O(\sqrt T)$. In each final diagonal block of length at most one simply integrate the homogeneous estimate using $L^1_t L^2_x$, bounded by $L^2_{t,x}$ there, and sum in squares. This proves (3) for both norms.

## Closing on the long block

Since $v=Q^*\Omega^{-1}(a_++a_-)/2$ and $z=Q^*(a_+-a_-)/(2i)$, the reconstruction of $v$ uses a finite sum of bounded coefficients times the second multipliers in (2), and $v_x,z$ use the first kind. For $T\ge1$, put $X=\|v\|_{L^2_tL^\infty_x(J)}$. By (1)–(3), applying Minkowski to $F$,
$$
 X+\sup_x\|(v_x,z)(\cdot,x)\|_{L^2(J)}
 \le C\delta T^{1/4}+ C\delta T^{3/4}X+C\delta^2 T.
$$
Choose $T=c\delta^{-4/3}$ with $c$ sufficiently small to absorb the middle term. The last term is then $O(\delta T^{1/4})$. The same estimate holds on lengths between $T/2$ and $T$. Partition any interval of length at least $\delta^{-4/3}$ into such blocks and integrate in $x$ to obtain the continuous-part bound. For the two omitted modes, their time-averaged squared coefficients are $o(\delta^2)$ by applying the fixed-radius theorem of [#13355](https://github.com/OpenRSI-Foundation/physics-commons/issues/13355) on $[-1,1]$, the continuous estimate there, and the invertible local Gram matrix of $V,Y$. Their global norms are finite. This proves the stated growing-radius result.

## Reproduction

Run `python -B -X utf8 check.py` here with Python 3.11 or later (standard library). This script checks the block exponents and the high-band dispersion inequalities at selected frequencies. The PDE bounds rely on the cited modulation and fixed-radius theorem.
