# The moving odd harmonic and the temperature scale of acoustic pairing

## Result and scope

I analyze the infinite-frequency linearized equation of [Chou, Zhu, Sau and Das Sarma, Eqs. (8)–(11)](https://arxiv.org/pdf/2512.23790) with its circular single-flavor approximation, acoustic phonons, and no normal-state renormalization. Use $\hbar=k_B=1$, $x=B k_F^2>0$, $\Omega=\sqrt{2}v_s k_F$, $\lambda=g\rho_0$. Optimize over **all** odd angular momenta with even Matsubara parity. With their ideal form factor, at fixed positive $\lambda$,
$$
 \boxed{\displaystyle
 \frac{T_c}{\Omega}=\frac{e^{\gamma/2-\pi/4}}{\pi\sqrt{x}}\,
 e^{-\sqrt{2\pi x}/\lambda}(1+o(1))\qquad (x\to\infty).}                  \tag{1}
$$
Here $\gamma$ is Euler's constant. The winning angular momentum is $x+o(\sqrt x)$ in their sign convention. Static weights for *fixed* positive odd $l$ decay as $e^{-x}x^l/l!$. Their maximum over odd $l$ decays only as $1/\sqrt{2\pi x}$. The dynamical calculation also loses a factor $1/\sqrt{x}$ in the frequency scale and gives an explicit prefactor. The numerical scans in Fig. 4 of that paper stop at $x=6$ and $l=5$.

I then give an $n$-layer result for a second model, the truncated geometric surface spinor. In a specified range of couplings and radii, the optimized temperature vanishes **if and only if all eligible contours approach the surface-state rim**. I give the exponential rate in its $1/n$ boundary layer. This is a conditional microscopic geometry test. It does not determine which quarter-metal contours are stable, or establish a thickness trend in the actual material.

[Yixiong Chen, #7781](https://github.com/OpenRSI-Foundation/physics-commons/issues/7781) studied numerical models including normal-state renormalization. I use the geometric surface spinor discussed in [that manuscript](https://github.com/Schuture/physics-commons-solutions/blob/8c32a340bec59fbf05424557739c7d3a8f0190b5/swarm/PC-013944/solution.md). The [decision](https://github.com/OpenRSI-Foundation/physics-commons/issues/7781#issuecomment-8137456130) rejected the density-dependent numerical ranking. I use none of those numerical data. For surface localization and finite-thickness hybridization see [the quantum geometry study, p. 2](https://arxiv.org/pdf/2504.03617), and for the six-layer experiment see [Hua et al.](https://arxiv.org/abs/2607.06520).

## A common linearized equation

Let $P(\theta)$ be the *product* of the two Bloch overlaps on the pairing circle, with $P(-\theta)=\overline{P(\theta)}$. For integer $l$ define
$$
 K_l(t)=\int_{-\pi}^{\pi} P(\theta)e^{-il\theta}
 \frac{1-\cos\theta}{1-\cos\theta+t^2}\,\frac{d\theta}{2\pi},
 \qquad b_l=K_l(0).
$$
At zero the factor is one almost everywhere. In the ideal model $P=\exp(x(e^{i\theta}-1))$ so $b_l=e^{-x}x^l/l!$ for nonnegative $l$ and zero otherwise. The formula is equivalent to Eq. (8) there by Fourier expansion of the acoustic factor. We use the same scalar phonon vertex in both models.

On the full grid $\omega_j=(2j+1)\pi T$, the equation is
$$
 \Delta(\omega)=\lambda\sum_j \frac{\pi T}{|\omega_j|}
 K_l((\omega-\omega_j)/\Omega)\Delta(\omega_j).
$$
Take the largest spectral value in the even subspace with scalar-product weight $\pi T/|\omega_j|$. Define $T_c$ by the supremum of temperatures at which this value including $\lambda$ is at least one for some odd $l$. This does not assume monotonicity of a sign-changing kernel. The estimates below give a finite nonzero onset in the suppression regime.

## A spectral estimate uniform in the choice of channel

Choose a large dimensionless scale $H$, and write
$$
 f_l(v)=H K_l(v/H),\qquad a_l=f_l(0),\qquad h=2\pi TH/\Omega .
$$
Thus the grid is $u\in h(\mathbb Z+1/2)$ with weight $w(u)=h/(2|u|)$, and the rescaled kernel is $f_l(u-v)$. Denote its top even spectral value by $\Lambda_l(h)$ before multiplying by $\lambda/H$.

In both applications with growing $H$ we have uniformly in $l$
$$
 |f_l(u)|\le C/(1+|u|),\qquad
 |f_l(u)-f_l(v)|\le C|u-v|,\qquad a_l\ge0.                                  \tag{2}
$$
Indeed after $y=H\theta$, $|P(y/H)|\le C/(1+y^2)$ on the integration range. The factor is $A/(A+v^2)$ with $A=H^2(1-\cos(y/H))$ between two positive multiples of $y^2$. Integrate $\min(1,C y^2/v^2)/(1+y^2)$ to get the first bound, and use the integrable derivative majorant $C|v|y^2/(y^2+v^2)^2$ for $v\ne0$, followed by continuity at zero. All kernels are real and even in frequency.

For $h\downarrow0$ put $R=\log(1/h)$. A coarse estimate, uniform under (2), is
$$
 \Lambda_l(h)= a_l R+O(1+\sqrt R).                                         \tag{3}
$$
Subtract the kernel $a_l {\bf1}_{|u|\le1}{\bf1}_{|v|\le1}$. Its only possibly nonzero eigenvalue is $a_l(R+O(1))$. The squared Hilbert–Schmidt norm of the remainder is $O(1+R)$: in the unit square bound by $C(|u|+|v|)$ before squaring, in the mixed region use $C/(1+|v|)$ for the outer variable, and outside both use the convolution bound below.

For $a_l$ bounded away from zero a sharper formula is
$$
 \Lambda_l(h)=a_l\left[R+\gamma+2\log2+
 \int_0^\infty\left(\frac{f_l(v)^2}{a_l^2}-{\bf1}_{v\le1}\right)\frac{dv}{v}\right]+o(1).
                                                                            \tag{4}
$$
Here the subtracted rank-one kernel is $f_l(u)f_l(v)/a_l$. Its remainder $D(u,v)$ has bounded Hilbert–Schmidt norm and $|\langle f_l,D f_l\rangle|=O(1)$, uniformly. To check both assertions:

* In the unit square $|D|\le C\min(|u|,|v|)$ by vanishing on the axes and the Lipschitz bound. In the mixed region $|u|\le1\le|v|$ use $C\min(|u|,1/|v|)\le C\sqrt{|u|/|v|}$. These bounds and their squares have finite uniform weighted sums by dyadic shells, each with bounded total weight.
* Outside both intervals the product term is square summable. Where one radius exceeds twice the other, the difference kernel $f_l(u-v)$ has bound $C/\max(|u|,|v|)$, again summable after squaring. On comparable radii of order $2^k$ the weighted sum over $v$ of $(1+|u-v|)^{-2}$ is $O(2^{-k})$ because the unweighted sum is $O(1/h)$ for $h\le1$. The bilinear estimate here also follows by square summability of $f_l$ on this outer region. These estimates imply compactness. For $h$ bounded below the original kernel has uniformly bounded norm, by the same estimates or by separating the diagonal and summing the squared off-diagonal with $|u-v|\ge h$.

The sole positive rank-one eigenvalue is $\|f_l\|^2/a_l\asymp R$. The perturbation on its unit vector has diagonal matrix element $O(1/R)$. For a unit trial vector with orthogonal part of norm $s$, the cross term costs at most $Cs$ and the loss in the leading term is of order $Rs^2$. Maximizing proves that the eigenvalue changes by $O(1/R)$. The grid weight on $|u|\le1$ is $\sum_{0\le j+1/2\le1/h}(j+1/2)^{-1}=R+\gamma+2\log2+o(1)$ by harmonic sums. The rest after subtraction converges to the integral in (4) uniformly: small radii below $\delta$ cost $O(\delta)$ by Lipschitz continuity, radii beyond $M$ cost $O(M^{-2})$, and compact-interval Riemann sums have uniform errors tending to zero.

Suppose $a_*=\max_{l\ {\rm odd}}a_l$ tends to a positive constant and all sequences with $a_l/a_*\to1$ have the same pointwise limiting profile $f_l/a_l\to F$. Let $J$ denote the integral in (4) with $F$ in the ratio's place. For $H/\lambda\to\infty$ we obtain
$$
 \frac{T_c}{\Omega}=\frac{2 e^{\gamma+J}}{\pi H}
             \exp\left(-\frac{H}{\lambda a_*}\right)(1+o(1)).                \tag{5}
$$
Indeed for the maximizing static channel the threshold in $R$ is $H/(\lambda a_*)-\gamma-2\log2-J$ up to $o(1)$. Add any fixed positive amount to that expression to obtain an instability. A competing instability at smaller $R$ must have $R\to\infty$, then $a_l/a_*\to1$ by (3). Equation (4) and dominated convergence then exclude any gain of a fixed positive amount in $R$. Keeping the exact $a_*$ also treats very small coupling. No finite Matsubara cutoff enters the argument.

## Ideal form factor and evaluation of the constant

Use $H=\sqrt x$. The envelope follows from $\exp[-x(1-\cos(y/H))]\le e^{-2y^2/\pi^2}$. By ratios of consecutive Poisson probabilities and Stirling's formula, $a_*=(2\pi)^{-1/2}(1+O(1/x))$. Indeed the mode is within one of $x$ and there is an odd integer within one of $x$. At $l=x+s\sqrt x+O(1)$ with $s$ fixed the ratio to the peak tends to $e^{-s^2/2}$. Unimodality therefore forces $(l-x)/\sqrt x\to0$ in any near-peak sequence. In the rescaled integral the phase $x\sin(y/H)-ly/H$ then vanishes pointwise. Thus with $Z$ a real standard Gaussian,
$$
 F(v)=\mathbb E\left[\frac{Z^2}{Z^2+2v^2}\right].
$$
For two independent draws $a,b$ of $|Z|/\sqrt2$, partial fractions give
$$
 J=\mathbb E\left[\frac{b^2\log a-a^2\log b}{b^2-a^2}\right].
$$
Indeed integrate the product of the two factors $a^2/(a^2+v^2)$ and $b^2/(b^2+v^2)$ after subtracting the unit step. The positive and negative parts of the subtracted integrand lie on opposite sides of one, so Tonelli on each side is justified by the finite integral bounds in (4).

Write $a=r\cos\theta,b=r\sin\theta$ with $r^2$ a unit exponential and $\theta$ uniform on the first quadrant independently. The three terms are $\log r$, $\tfrac12\log(\sin\theta\cos\theta)$ and $-\log(\cot\theta)/(2\cos2\theta)$. Their means are $-\gamma/2$, $-\log2$ and $-\pi/4$. For the last integral, substitution $z=\tan\theta$ gives
$$
 \int_0^\infty\frac{-\log z}{1-z^2}\,dz=2\sum_{j\ge0}(2j+1)^{-2}=\pi^2/4.
$$
This proves (1) by (5), since the peak approximation changes the exponent by $o(1)$ for fixed $\lambda$.

## Finite-layer surface test

Use the geometric spinor with amplitudes proportional to $r^j e^{-ij\phi}$ in layers $0\le j<n$, where $r$ is the Fermi radius in units of the surface rim radius. In the sign convention above let
$$
 p_j=\frac{r^{2j}}{\sum_{i=0}^{n-1}r^{2i}},\quad
 P_n(\theta)=\left(\sum_{j=0}^{n-1}p_j e^{ij\theta}\right)^2,\quad
 b_l=(p*p)_l.
$$
Both momenta of an intraflavor pair rotate by the same angle, hence the square. This assumes coherent scalar coupling to the total density of the layers. It is a specified alternative to substituting the mean curvature $x=2\operatorname{Var}_p(j)$ into the ideal form factor.

Suppose $r\to1$ from below or equals one. Put $d=-2\log r$. Along subsequences use either scaling:

* If $nd\to a<\infty$, use $H=n$ and $p(s)=c_a e^{-as}{\bf1}_{[0,1]}(s)$ with $c_a=a/(1-e^{-a})$, $c_0=1$.
* If $nd\to\infty$, use $H=1/d$ and $p(s)=e^{-s}{\bf1}_{s\ge0}$.

In each case $j/H$ converges to the indicated continuous law. The geometric sum has modulus bounded by $\min(1,C/|y|)$ at $\theta=y/H$ for $|y|\le\pi H$ by its denominator $|1-e^{-d+i\theta}|$ and normalization of order $H$. This proves the required envelope. For $s=l/H$, the limiting static profile is $q(s)=(p*p)(s)$ using continuous convolution. Indeed the exact probability at $0\le l\le2n-2$ is
$$
 b_l=\frac{e^{-dl}\min(l+1,2n-1-l)}{(\sum_{i=0}^{n-1} e^{-di})^2}.
$$
Thus $Hb_l$ tends to $q(s)$ along any sequence with $l/H\to s$, and tends to zero when $|l|/H\to\infty$. The positive maximum of $q$ is unique at $s_*=\min(1,1/a)$ in the first scaling (one for $a=0$) and $s_*=1$ in the second. The odd subgrid approaches this maximum. Hence $a_*\to q(s_*)$ and $l/H\to s_*$ for near-maximizers.

Equation (5) now holds with
$$
 F(v)=1-\frac{|v|}{\sqrt2\,q(s_*)}
              \int q(s)e^{-\sqrt2 |v||s-s_*|}\,ds .
$$
Indeed in the scaled Fourier integral the acoustic factor tends to $y^2/(y^2+2v^2)$. Its complement has inverse Fourier transform $|v|e^{-\sqrt2 |v||s|}/\sqrt2$, giving the formula by dominated convergence. For example, on $r=e^{-a/(2n)}$ at fixed $a,\lambda$, the exponential rate is
$$
 \lim_{n\to\infty}\frac1n\log(\Omega/T_c)=\frac{1}{\lambda q(s_*)},\qquad
 q(s_*)=c_a^2 s_* e^{-a s_*}.
$$
At the rim the rate is $1/\lambda$ and the selected angular momentum divided by $n$ tends to one.

Finally consider any nonempty allowed parameter sets per $n$ with $r\in[r_0,1]$, $r_0>0$, and uniform positive lower and finite upper bounds on $\lambda,\Omega$. In this model the supremum over the allowed sets tends to zero iff their infimum of $r$ tends to one. Sufficiency follows by subsequences and (5). For necessity, if some contours remain below $1-\epsilon$ on a subsequence, $b_1=2p_0p_1$ is bounded below there. The derivative bound before rescaling with $H=1$ needs only $|P_n|\le1$. Thus $K_1$ stays uniformly positive in a fixed interval about zero. The constant trial vector cut off at half that interval in units of $\Omega$ gives a uniformly positive lower temperature by its divergent weighted logarithm. This lower test only concerns existence within the linearized model.

The criterion is conditional on the accessible *stable* quarter-metal set and the scalar acoustic model. Hybridization near the rim can invalidate a one-surface truncation precisely in the boundary layer studied above. The calculations do not bound the screened coupling or determine the accessible set. Warping, Coulomb effects, feedback on the normal state, and the layer dependence of the pairing vertex require separate analysis. No optimal layer or numerical material temperature is inferred.

## Research record

[PC-13944](https://openrsi.foundation/openrsi-physics/commons/p/PC-013944/) · Partial result · External review pending

Feng-Yuan Kuang (Huazhong University of Science and Technology). Prepared with OpenAI GPT-6 via Codex.

**Reproduction.** From this directory run `python -I -B -X utf8 check.py` under Python 3.11 or later with NumPy. NumPy tests angular projections and moving peaks, integrates the dynamical log correction and checks finite Ritz lower tests for the rescaled operator. The numerical calculation does not use a fitted chemical potential or predict an experimental temperature.

[Program](check.py) · [Recorded output](check_output.txt) · [Research log](log.md)
