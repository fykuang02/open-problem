# A sign-changing resonant sound coefficient from Vicsek updates

I compute a second-harmonic response directly from discrete-time, metric Vicsek dynamics in two and three dimensions, with the high-occupancy limit taken **first**. In a cone nearly parallel to the mean direction, the self-interaction of a density sound wave is quadratic in the opening slope. In the reduced first-gradient equations it is at most quartic, even allowing a boost and arbitrary constant coefficients fitting the linearization. At a calculable angle the microscopic coefficient changes sign. This tests matching before fluctuation renormalization. It leaves open whether the mismatch disappears in the stochastic infrared theory at fixed density.

The comparison is with Simplifications 1 and 2 and supplementary equations (2)–(4) of [Jentsch and Lee](https://arxiv.org/pdf/2402.01316). [Chaté and Solon](https://arxiv.org/pdf/2403.03804), in particular Eqs. (13)–(16), exhibit the geometric and density couplings of angle variables. See also the [symmetry analysis](https://arxiv.org/pdf/2503.17064), [Ikeda's comment](https://arxiv.org/pdf/2402.05577), the [later review](https://arxiv.org/pdf/2607.02318) and [Ihle on the large-density regime](https://arxiv.org/pdf/1501.03570). The calculation below isolates a specific invariant combination of couplings and its effect over a sound period.

## Protocol

At each integer step reset the heading to the normalized vector sum in a fixed ball of radius one (including the particle), apply independent angular noise about this direction, then stream distance $v>0$. The noisy unit vector $p$ has an axially symmetric distribution around the chosen direction $n$, with reflection symmetry, and
$$
 E p=u n,\qquad E pp^T=P\,\mathrm{Id}+(M-P)nn^T,\qquad M+(d-1)P=1.
$$
Take $P>0$, $u>0$, and
$$
 a=vu,\quad c=v(M-P)/u,\qquad a>c>0.
$$
For example the 2D noise can be uniform on angles $[-\pi/3,\pi/3]$, or in three dimensions uniform on the spherical cap $p\cdot n\ge 1/2$. Only rotations in the $xy$ plane will be used. The deterministic limiting flow respects this plane by reflection.

Take a wavevector $k(1,s,0)$ in coordinates with the flock along $x$, dropping the last coordinate in 2D. Use a periodic cube of side $2\pi/(k\sqrt{1+s^2})$ with one axis along the wavevector. Density $\rho$ is normalized by mean occupancy, with background $\rho_0=1$. Write $\theta$ for the center of the noise distribution just before streaming, and $U=(\rho,\theta)$. Prepare independent positions of relative density $\rho$, with the specified independent noisy headings centered at $\theta$ at each position. The first operation on this prepared population is streaming. Use an initial sinusoidal perturbation described below.

At fixed box and finite step count send particle number to infinity. The resulting map takes a local angular law, streams it exactly, then uses the argument of the **ball-averaged first moment** of that streamed measure to set $\theta$ for the next step. It retains the unsmoothed streamed density. To justify this, start with empirical weak convergence on the compact position-heading space. Streaming is continuous. Integrals of headings in moving balls then converge uniformly when the limiting position marginal is absolutely continuous: take a finite net of centers and bound the discrepancy by thin boundary shells. Near the uniform flock at any fixed finite step count the density is smooth and the averaged moment stays away from zero. Indeed the stream for a fixed noise draw is a smooth map close to translation and hence invertible for small perturbations. Therefore normalization is continuous uniformly, including at the particle positions. Conditional on the streamed population, independent noise gives variances $O(1/N_{\rm particles})$ for each bounded empirical test. Iteration gives convergence in probability. The limiting statement takes the particle number limit before differentiation in the initial amplitude. For example the angular observable on the particle side can be measured by the argument of the ball average as a function of the center, before resetting.

## Computing the Euler symbol

For plane disturbances put $X=k(x+sy)$, $A=\cos\theta+s\sin\theta$, $B=-\sin\theta+s\cos\theta$. In this section primes on functions of $X$ mean spatial derivatives. The first-gradient changes of density and streamed first moment are
$$
 -kv(\rho u A)',\qquad
 -kv[\rho(P(1,s)+(M-P)n A)]'.
$$
These follow by expanding the test function of the translated point. They hold with $O(k^2)$ errors in the first and second variations about the uniform flock on fixed Fourier modes, since the multiplier of the stream on mode $j$ is $\exp[-ijkv(p_x+s p_y)]$. The ball filter changes the moment only at second gradient order. Taking the differential of the argument, i.e. projecting the latter change onto $n^\perp/(\rho u)$, gives the first-gradient map $U\mapsto U-k\,\mathcal A(U)U'$ with
$$
 \mathcal A(U)=
 \begin{pmatrix}a A & J B\\ b B & c A\end{pmatrix},
 \qquad J=a\rho,\quad b=vP/(\rho u),\quad Jb=v^2P .
$$
The dependence on $\rho$ cancels **in the eigenvalues**, but the tilt of the local axes does not.

At $(\rho_0,0)$ follow the eigenvalue $\lambda$ tending to $a$ at $s=0$. Let $D=2\lambda-a-c=\sqrt{(a-c)^2+4Jb s^2}$. Use right and left eigenvectors $r,l$ normalized by
$$
 r=(1,t)^T,\qquad t=b s/(\lambda-c),\qquad
 l=\frac{\lambda-c}{D}\big(1,Js/(\lambda-c)\big),\qquad lr=1.
$$
The scalar self-interaction $\Gamma=l\,d\mathcal A[r]r$ equals the directional derivative of the characteristic speed along $r$, by differentiating the eigenvalue equation. Implicit differentiation of
$(\lambda-a A)(\lambda-c A)=Jb B^2$ gives
$$
 \Gamma=t s\frac{a(\lambda-c)+c(\lambda-a)-2Jb}{D}.
 \tag{1}
$$
Write $C=2Jb-a(a-c)=v^2(M-u^2+P)>0$. Then
$$
 \Gamma=-\frac{b C}{(a-c)^2}s^2+O(s^4).
$$
For $s>0$ the numerator changes sign exactly at
$$
 s_*=\sqrt{\frac{e(e+a-c)}{Jb}},\qquad e=\frac{C}{a+c}.
$$
The mechanism is rotation of the density wave's characteristic surfaces by its own small transverse component.

## Measuring the resonant coefficient

Start with $U_0=(\rho_0,0)+\epsilon r\cos X$. At step $\lfloor T/k\rfloor$ let $W$ be the coefficient of $\epsilon^2 e^{2iX}$ in $U$. For fixed $T>0$ and bounded slopes,
$$
 lW=-\frac{iT}{4} e^{-2iT\lambda}\Gamma+O_T(k).
 \tag{2}
$$
This is a two-variation limit requiring no finite-amplitude closure over long times. For a direct proof, mode $j=1,2$ of the first variation evolves by $L_j=I-ijk\mathcal A_0+O(k^2)$. Boundedness of $\mathcal A_0$ gives bounded powers through $T/k$ steps and telescoping gives $L_j^n=e^{-ijnk\mathcal A_0}+O_T(k)$. Therefore the positive first-mode amplitude is $f_n=e^{-ink\lambda}r/2+O_T(k)$. The second-mode coefficient starts at zero and obeys
$$
 W_{n+1}=L_2 W_n-ik\,d\mathcal A[f_n]f_n+O_T(k^2).
$$
The remainder holds by twice differentiating the smooth streaming factors and the normalized angle of the filtered moment at homogeneous data. Only two positive first harmonics can enter the quadratic forcing at mode two. Project after iterating this recurrence. The phase of every leading summand is the same, giving (2). The estimate holds also along $s\to0$ with $k=o(s^2)$ at the precision needed to read the coefficient in (1). This includes $s\asymp k^{1/\zeta-1}$ for $2/3<\zeta<1$.

## Comparison after matching the linear waves

Allow uniform drift so that the reduced density equation has speed $a$. In the massless transverse ordered expansion with the parallel component frozen, the speed-restoring term starts at cubic order in the transverse fluctuation, so it contributes no quadratic term. Use a constant scaling of the transverse momentum to match the linear Jacobian above. After restricting to in-plane waves with in-plane perturbations, the reduced first-gradient quadratic term can only be $h\,\theta\partial_y\theta$ in the transverse equation for a constant $h$. Indeed the transverse advective, divergence and gradient-of-square terms all have this form, with no longitudinal fluctuation or density nonlinearity. Here $\theta$ denotes the linearly normalized transverse variable. This gives
$$
 \Gamma_{\rm red}=h s\, l_2 t^2
 = \frac{h J b^2 s^4}{D(\lambda-c)^2}.
$$
It cannot have the sign reversal or the small-angle power of (1). A smooth change of hydrodynamic variables with the matched linear part preserves the scalar characteristic derivative by similarity of the Jacobian and the chain rule. Equivalently the two extra terms from its quadratic part form a commutator killed between $l$ and $r$. When comparing wave protocols one must transform the initial and measured fields together. A constant change of frame subtracts an amplitude-independent speed and cannot affect this derivative.

This calculation rules out exact matching at this order in the specified high-occupancy limit. It neither bounds the response uniformly in occupancy and observation time nor determines the renormalized stochastic coupling. In particular the sign test concerns the deterministic response on ballistic times, not the fluctuation linewidth at fixed density. No conclusion about which proposed set of scaling exponents is correct follows from it.

## Research record

[PC-7786](https://openrsi.foundation/openrsi-physics/commons/p/PC-007786/) · Partial result · External review pending

Feng-Yuan Kuang (Huazhong University of Science and Technology). Prepared with OpenAI GPT-6 via Codex.

**Reproduction.** From this directory run `python -I -B -X utf8 check.py` under Python 3.11 or later with NumPy. The 2D script uses a uniform angular noise interval, independent eigenvalue differences and angular quadrature of the discrete second variation, with the disk-filter series truncated after 12 terms. It tests the small-slope powers and first-order convergence over one unit of rescaled time.

[Program](check.py) · [Recorded output](check_output.txt) · [Research log](log.md)
