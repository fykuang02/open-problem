# PC-14860 · Torque-dependent response of a planar reversal layer at high angular noise

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-014860/) · [Work log](log.md) · [Standard-library tests](check.py) · [Output](check_output.txt)

**Partial result.** For the discrete particle rule on a fixed finite torus, I derive closed equations for the first stationary response in $\epsilon=1-\eta$ about full angular noise. No fitted escape probability enters. The first density contrast decreases strictly with repulsion, there is a positive interfacial excess beyond that contrast, and the signed nematic response has vanishing area and first moment at each isolated interface. Its second moment probes the *third* angular harmonic of the torque update. The first-order layers are exponentially localized on the scale of a step, with a bound independent of slab width. This expansion does not reach the ordered low-noise state in the question.

## 1. Microscopic convention

Use [Fava, Ch. 5, especially Eqs. (5.1.1)–(5.1.3) and Sec. 5.2](https://arxiv.org/html/2609.28593v1) and the self-neighbor convention of [the disk study, Eq. (1)](https://arxiv.org/pdf/2604.24232). Let $x$ be normal to the boundary on a rectangular torus of sides $L,H>2$. The bright slab is $-W<x<0$ modulo $L$, with $W,L-W>2v$. There are $N$ rods at mean density $\rho_0=N/(LH)$. The interaction radius is one. For stored headings $\theta_i$, form the angle $\psi_i$ of
$$
 e^{i\theta_i}+
 \sum_{j\ne i,\ d_{ij}\le1}
 \left[\operatorname{sgn}\cos(\theta_i-\theta_j)e^{i\theta_j}
             +\beta e^{i\alpha_{ji}}\right],
$$
where $\alpha_{ji}$ points from neighbor to focal particle using the shortest displacement. A zero vector can be assigned an arbitrary heading on the null set of ties. Independently add uniform rotations on $[-\pi\eta,\pi\eta]$. Stream distance $v$ in the resulting directions, then reverse the stored heading on every bright-to-dark crossing. The endpoint is retained, including the overshoot. Updates are synchronous.

Use angular measure $d\theta/(2\pi)$, denoting integration by brackets. Put $c=\cos\theta$, $C=\cos(2\theta)$. Report density, stored normal polarization and **signed** nematic density as moments with weights $1,c,C$ divided by $\rho_0$. Reflection along the wall makes the corresponding sine moments zero. A negative signed nematic density means tangential alignment. Its absolute value gives the amplitude in these units when forming the tensor from the ensemble mean. This differs from averaging a positive amplitude over noisy individual shots.

## 2. Closed mesoscopic response

Let $B$ be the bright indicator and $D=1-B$. The local reversal operator on an arriving angular density $f$ is
$$
 (\mathcal R f)(x,\theta)=[1-D(x)B(x-vc)]f(x,\theta)
                +D(x)B(x+vc)f(x,\theta+\pi).
$$
It preserves the two even moments. Define the known, antipodally odd function
$$
 h(x,\theta)=(\mathcal R1)-1
       =D(x)[B(x+vc)-B(x-vc)].
$$
For example, in the dark at distance $w v$ from the right edge, $0<w<1$, it equals $-\operatorname{sgn}(c)\mathbf 1_{w<|c|}$.

There is only one collision operator needed here. Draw $m$ from the binomial law with $N-1$ trials of probability $\pi/(LH)$. Independently draw $m$ angles $U_j$ uniformly on $[-\pi/2,\pi/2]$ and $m$ angles $V_j$ uniformly on the circle. Define
$$
 \Phi=\arg\left(1+\sum_{j=1}^{m}e^{iU_j}
                +\beta\sum_{j=1}^{m}e^{iV_j}\right),\quad
 T f(\theta)=\mathbb E f(\theta-\Phi),\qquad
 M_j=\mathbb E\cos(j\Phi).                                          \tag{1}
$$
The law is symmetric, so $T$ acts diagonally on both sine and cosine harmonics, and is self-adjoint. It acts on angle at fixed position **before** streaming.

The stored fields have expansions
$$
 (1,\langle c h\rangle,0)+\epsilon(r,p,s)+O(\epsilon^2).
$$
For a stationary solution drop the time subscripts in
$$
 \begin{aligned}
 Z_t(x,\theta)&=r_t(x-vc)+(Th)(x-vc,\theta),\\
 r_{t+1}(x)&=\langle Z_t\rangle,\qquad
 p_{t+1}(x)=\langle c\,\mathcal R Z_t\rangle,\qquad
 s_{t+1}(x)=\langle C Z_t\rangle.                                 \tag{2}
 \end{aligned}
$$
These equations also apply starting in the full-noise stationary ensemble with $r_0=0$. The closure is triangular. Feedback from the first corrections to polarization, alignment and pair correlations requires a second factor of $\epsilon$. The stored polarization is not the current carried by the preceding displacement. In particular it has a nonzero boundary term already at full noise.

For explicit periodic profiles use coefficients $f_n=L^{-1}\int f(x)e^{-ikx}dx$, $k=2\pi n/L$ and $q=kv$. Let
$$
 j_0=\langle e^{-iqc}\rangle,\quad j_2=\langle C e^{-iqc}\rangle,
 \qquad (F_n,G_n)=\left\langle(1,C)e^{-iqc}(T h_n)(\theta)\right\rangle .
$$
Then
$$
 r_n=F_n/(1-j_0),\qquad s_n=j_2 r_n+G_n\qquad(n\ne0).            \tag{3}
$$
Both zero modes vanish by mass conservation and oddness of $Th$. The denominator is strictly positive for $n\ne0$. Equation (2) gives $p$ by one more angular integral. This predicts the profiles at arbitrary allowed $W$ by inverse Fourier series, for instance with Fejér summation.

### Why this response is exact

At $\eta=1$ the streaming headings are independent and uniform regardless of the pre-update state. Starting with uniform independent positions gives uniform independent endpoints, independent of the latest streaming headings. Reversal then gives independent stored one-particle densities $1+h(x,\theta)$ relative to the uniform position and angle measure. Call this full stationary law $\pi_0$.

For a focal rod conditioned on position and stored heading, each other particle has uniform position and an exactly uniform **axis** even given that position, because $h$ changes sign under a half turn. Folding its heading toward the focal direction therefore gives an independent uniform relative angle on the half circle. The neighbor count and displacement angles have precisely the laws in (1). The deterministic output angle at fixed focal position consequently has density $1+Th$. Independence only enters this step at the exactly soluble reference state. For comparison, [Ihle's review](https://arxiv.org/abs/1401.8056) discusses the more general problem of closure via molecular chaos.

When the noise arc shrinks by the fraction $\epsilon$, it excludes an arc of half-width $\pi\epsilon$ at the antipode of the deterministic output. Applied to $1+Th$, the new heading density is
$$
 1+\frac{\epsilon}{1-\epsilon} A_\epsilon Th ,
$$
where $A_\epsilon$ averages on an angular interval of half-width $\pi\epsilon$ centered at the argument. This uses the oddness of $Th$ and is exact on the reference law. The angular variation of $h$ is uniformly bounded, hence $\|A_\epsilon Th-Th\|_1=O(\epsilon)$. On an arbitrary input the difference between the angular update and uniform resampling has total variation at most $\epsilon$ per particle (probability convention). The full input distribution changes by $O(\epsilon)$ in total variation as justified next. Thus this difference of update kernels acting on the input correction costs only $O(\epsilon^2)$. Uniform resampling itself propagates only the current position density. Streaming and reversing give (2).

For completeness, at fixed $N,L,H,v>0$ a power of the full-noise Markov kernel has a uniform minorization. A single position walk has torus Fourier multipliers $J_0(v|\mathbf k|)=\langle\exp(-iv|\mathbf k|c)\rangle$. Their moduli are strictly below one away from the zero mode and decay as $O(|\mathbf k|^{-1/2})$. For this bound cut out arcs of radius $|\mathbf k|^{-1/2}$ at the two stationary points and integrate by parts once on the complementary arcs. A power greater than four is absolutely summable in two dimensions. Taking higher powers makes the sum of the nonconstant moduli smaller than $1/2$. Joint position density then dominates $2^{-N}$ times the uniform product measure. One more step gives a kernel dominating $2^{-N}\pi_0$ even with the reversal. Its contraction coefficient in total variation is at most $1-2^{-N}$. The same fixed power of the perturbed kernel differs by $O(N\epsilon)$ uniformly by telescoping, hence still contracts for sufficiently small $\epsilon$. Contraction on probability measures gives a unique stationary law within $O(\epsilon)$ of $\pi_0$. The same bound holds uniformly in time from $\pi_0$ by the block contraction and finitely many intermediate steps.

Finally, the averaging walk $Pr=\langle r(x-vc)\rangle$ also contracts on zero-mass measures after a fixed number of steps. Hence $(I-P)^{-1}$ on that subspace is bounded. The one-step $O(\epsilon^2)$ residual above remains $O(\epsilon^2)$ for the stationary fields or from the stated initial law, in integrated absolute error at fixed box size. This proves the expansion but gives no useful uniform low-noise error estimate.

## 3. Width and three interfacial predictions

Use microscopic steps as length units, with $w=x/v$ positive outward from one isolated right edge. Put $H_-(w)=\mathbf 1_{w<0}$ and use this edge alone, $h(w,\theta)=-\operatorname{sgn}(c)\mathbf 1_{0<w<|c|}$. In this section $P$ shifts by $c$ in $w$. Up to an additive constant the solution is
$$
 r(w)=2M_1 H_-(w)+u(w),\qquad
 \int_{\mathbb R} u(w)\,dw=\frac{8M_1}{3\pi}.                         \tag{4}
$$
The localized part $u$ and the nematic field $s$ decay exponentially. For the latter,
$$
 \int_{\mathbb R} s\,dw=\int_{\mathbb R} w s\,dw=0,\qquad
 \int_{\mathbb R} w^2s(w)\,dw=-\frac{2M_3}{15\pi}.                    \tag{5}
$$
In a periodic slab use $2M_1 B(x)$ once, then sum $u$ over both oriented interfaces and their periodic copies and subtract the spatial mean. Use the same sum of the oriented $s$ for the signed nematic profile. This superposition is exact at first order because the two one-step source strips do not overlap and reflection reverses the normal direction. The interference of the localized tails is exponentially small for large separations in step units. The bound on these tails is uniform in slab width **for the response coefficient**, without interchanging the thermodynamic and finite-noise limits.

Three consequences follow.

1. For widely separated walls, the first coefficient of the bright minus dark plateau contrast is $2M_1$. For $N>1$ it decreases strictly with $\beta\ge0$. Indeed condition on $A=1+\sum e^{iU_j}$ and $R=|\sum e^{iV_j}|$. Averaging over the direction of the latter sum yields $\cos(\arg A)$ times
$$
 \mathbb E_\alpha\frac{1+b\cos\alpha}{\sqrt{1+2b\cos\alpha+b^2}},
 \qquad b=\beta R/|A|,
$$
   with uniform $\alpha$. The derivative of the integrand is $-b\sin^2\alpha/(1+2b\cos\alpha+b^2)^{3/2}$ almost everywhere in angle. Pointwise monotonicity for $\sin\alpha\ne0$ and the limiting average zero at infinity imply positivity and strict decrease for $R>0$. The prefactor is positive, and $R>0$ has positive probability.
2. The ratio of the integrated interfacial excess to the plateau contrast is $4v/(3\pi)$ in physical distance at first order. This is an area relative to a discontinuous plateau step. It need not be a density overshoot above the bright bulk.
3. For $M_3\ne0$ the signed nematic layer is nonzero and changes sign. Integrating the signed order without spatial weighting would miss it. As one rigorous example $M_3>0$ if $(1-\pi/(LH))^{N-1}>1/2$, by the no-neighbor event alone.

### Proof of (4)–(5)

Write $m_j(f)=\int w^j f(w)dw$ and $F(w)=\langle(Th)(w-c,\theta)\rangle$. Then $m_0(h)=-c$ and $m_1(h)=-c|c|/2$. Using the change of variables in the shift and $Tc=M_1c$ gives
$$
 m_0(F)=0,\qquad m_1(F)=-M_1/2,\qquad
 m_2(F)=-M_1\langle |c|^3\rangle=-4M_1/(3\pi).
$$
For the step,
$$
 \int w^j[H_-(w-c)-H_-(w)]\,dw=c^{j+1}/(j+1).
$$
Thus $g=F-2M_1(I-P)H_-$ is compactly supported with $m_0(g)=m_1(g)=0$ and $m_2(g)=m_2(F)$.

To solve $(I-P)u=g$, the Fourier quotient $\widehat g(z)/(1-J_0(z))$ is regular at zero since $1-J_0(z)=z^2/4+O(z^4)$. There is a strip around the real axis with no other denominator zeros. This follows by isolation at zero, strict inequality $|J_0|<1$ on the remaining real axis and the large-frequency estimate above, valid for bounded imaginary parts by inserting a smooth bounded angular weight. Invert as $g+Pg+P^2g$ plus the inverse transform of
$$
 J_0(z)^3\widehat g(z)/(1-J_0(z)).
$$
The latter is integrable along horizontal lines in a smaller strip, by the power $-3/2$ at infinity. Shifting the contour gives exponential tails uniformly because $g$ has bounded norm and fixed support. The formula for $s$ has the same localization since the constant plateau makes no signed nematic contribution. Now $m_2((I-P)u)=-m_0(u)/2$, proving (4).

For $s$ the zeroth moment vanishes by oddness in $c$. The first moment of the step term is $M_1\langle Cc^2\rangle$, exactly canceled by the shifted $Th$ term. The localized $u$ makes no first moment contribution by symmetry. At second order only two terms survive:
$$
 m_2(s)=\frac{m_0(u)}4-\langle Cc\,T(c|c|)\rangle .
$$
Use $Cc=(\cos(3\theta)+c)/2$, $\langle |c|^3\rangle=4/(3\pi)$ and $\langle\cos(3\theta)c|c|\rangle=4/(15\pi)$. This proves (5).

## 4. Checks against particle updates

The [code](check.py) uses $N=36,L=12,H=3,W=6,v=0.3$ and $\beta=0,0.3,0.8$. This small periodic test has $\rho_0=1$. There are no parameters fitted to the particle data. Run **python -B -I -X utf8 check.py** in this directory with Python 3.14 and its standard library. The [output](check_output.txt) reports numerical estimates, not rigorous interval enclosures. The stated verification for the problem is expert review.

**Fourier calculation.** For $W=L/2$ coefficients are real for even $n$ and imaginary for odd $n$. Report the real or imaginary component respectively. The two sources in (3), after dividing by $2v/L$, reduce to
$$
 \frac{1}{q}\left\langle A_n(\theta)\,T[(1,C)\sin(qc)]\,(\theta)\right\rangle,\qquad
 A_n=
 \begin{cases}
 \operatorname{sgn}(c)(1-\cos(qc))& n\ \text{even},\\
 \sin(qc)& n\ \text{odd}.
 \end{cases}
$$
Indeed the transform of the right-edge defect integrates $-\operatorname{sgn}(c)e^{-iqw}$ from zero to $|c|$, and the other edge contributes its conjugate times $(-1)^n$. Apply the symmetry of $T$ to transfer it to the second factor. The script uses 1,024 angular midpoints, the odd cosine harmonics through 39 and 64,000 samples of (1). For a finite-resolution profile it weights mode $n=1,\ldots,95$ by $1-n/96$ before adding its conjugate. For example at $\beta=0.3$ the resulting $(r,s)$ at $w=0$ is approximately $(0.43049,-0.07172)$ and at $w=0.5$ it is $(-0.13892,0.05560)$. These are slopes of the fields, not absolute densities. The numerical value at the edge depends on smoothing.

**Independent source estimate.** At full noise, sample actual uniform positions relative to the tagged rod and fold the axes by dot products in the unit disk. Condition its endpoint to lie uniformly in the right dark strip $0<w<1$. Draw its previous streaming angle uniformly. If $c\le w$ there was no exit, so the sample contributes zero. Otherwise evaluate the microscopic deterministic heading both without and with the stored reversal. The alignment vector changes sign, the repulsion vector does not. Take the difference (without minus with) of the next-step Fourier observables using the **antipodes** of those headings. The difference comes from the missing arc. The baseline without a flip is uniform when averaged over initial angles and positions, so this difference precisely samples the response source. Other rods' reversal signs can be omitted because only their axes enter. The script uses 64,000 samples, then applies the same position resolvent to both methods. For $\beta=0.3$, mode 20 gives $(0.006656,-0.003916)$ from the angular calculation and $(0.006586,-0.003893)$ from the direct source. The output columns SE_F and SE_G refer to the scaled direct sources before multiplying by $2v/L$ or applying the resolvent.

**Finite-noise trajectories.** The final test runs the full synchronous particle system at $\eta=0.99$ for six replicates per torque, dropping 1,500 initial steps and measuring the next 9,000. For a nonzero even mode use the stationary balance to reduce sampling noise. Given position $x$ and deterministic output $\psi$, sample $\delta$ uniformly in $[-\pi\epsilon,\pi\epsilon]$, independently of the actual update. Put $b=\cos(\psi+\delta)$. Average over rods and times the two quantities
$$
 (j_0,j_2)\cos(kx)-(1,2b^2-1)\cos(kx-qb).
$$
Divide by $1-\epsilon$ and substitute the result for $(F_n,G_n)$ in (3). Under stationarity this estimates the **finite-noise** even moments divided by $\epsilon$ exactly in expectation. Subtracting the antipodal missing arc from uniform noise gives this identity for the current particle distribution, regardless of correlations. It does not assume the reference law (1) at finite noise.

These comparisons show the limits of numerical agreement. Each pair is (density, signed nematic), in units of $\rho_0\epsilon$ for the nonzero modes. SE is the standard error of the mean over the six trajectory estimates.

| $\beta$ | Mode | First-order theory | Trajectories at 0.99 | Trajectory SE |
|---:|---:|---:|---:|---:|
| 0 | 10 | (0.02775, 0.00019) | (0.02683, 0.00040) | (0.00073, 0.00022) |
| 0 | 20 | (0.00670, −0.00393) | (0.00733, −0.00467) | (0.00037, 0.00032) |
| 0.3 | 10 | (0.02757, 0.00016) | (0.02671, 0.00027) | (0.00109, 0.00055) |
| 0.3 | 20 | (0.00666, −0.00392) | (0.00582, −0.00297) | (0.00033, 0.00024) |
| 0.8 | 10 | (0.02637, −0.00002) | (0.02822, −0.00028) | (0.00085, 0.00023) |
| 0.8 | 20 | (0.00636, −0.00375) | (0.00579, −0.00312) | (0.00044, 0.00036) |

The density mode 10 is prominent and mode 20 has negative signed order in all three runs. Some differences exceed the indicated SE substantially, particularly the nematic mode 20 at $\beta=0.3$. This SE excludes finite-noise corrections, equilibration bias and numerical error in the theory column. Six replicates do not establish quantitative agreement or resolve the predicted torque dependence. Random streams are reused across torque choices.

**Remaining problem.** The exact result is a tangent to the stationary profile at full noise. At the much lower noise of the ordered simulations, the angular law of the neighbors, the orientation response of a group and density correlations at the interface must be determined self-consistently. The expansion neither explains the collective change of director in that regime nor demonstrates that the low-noise density peak follows the same law. The checks are author calculations for a problem with no official checking program.
