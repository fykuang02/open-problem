# Does a twin wall guide a longer-ranged spin signal?

Feng-Yuan Kuang · Huazhong University of Science and Technology

[Physics Commons PC-6298](https://openrsi.foundation/openrsi-physics/commons/p/PC-006298/) · Partial result

A nonlocal signal recorded on a wall can include spin that escaped into the two-dimensional sheet and returned. I give a test in a scalar, linear line-plus-sheet model. It yields a threshold for an isolated guided contribution, an inversion using four spatial Fourier components at each of two Laplace rates, and a separate estimate for the range of direct ballistic propagation. The inversion tolerates an unknown overall gain at each Laplace rate. The calculation uses no measured wall transport data and cannot decide whether the channel exists in SrTiO₃.

## 1. Dynamical model

The question arises in the outlook of [When electrons meet ferroelastic domain walls in Strontium Titanate](https://arxiv.org/pdf/2601.13654). For related context see [strain-tunable wall magnetism](https://www.nature.com/articles/s41567-018-0363-x) and [nonlocal multi-electrode spin transport](https://arxiv.org/abs/0811.3138). A static magnetic image fixes neither the spin conductivity nor its spatial confinement.

Take an infinite straight wall on $y=0$ with equal populations of available right- and left-moving states of speeds $\pm v$. Use a collinear small spin imbalance. Let $w$ be the common spin potential variable (the mean of the two directional potentials), $j$ half their difference times $v$, and $C$ the line spin susceptibility. Let $b$ be the potential in a homogeneous sheet with spin conductivity $\Sigma$ and diffusivity $D$. Use intrinsic line and sheet relaxation rates $r,r_b>0$, direction-flip rate $f\ge0$, and interface spin conductance per length $g>0$. Assume escape at rate $e=g/C$, unpolarized in direction upon return. With initially zero signal and spin injected symmetrically on the line,

$$
 \begin{aligned}
 \partial_t w+\partial_x j&=-rw-e(w-b_0)+I,\\
 \partial_t j+v^2\partial_x w&=-\nu j,\qquad \nu=r+e+2f,\\
 (\Sigma/D)\partial_t b&=\Sigma\nabla^2 b-(\Sigma/D)r_b b+
                  g(w-b_0)\delta(y),\qquad b_0=b(x,0,t).
 \end{aligned}
$$

These equations follow by adding and subtracting the two streaming equations with escape acting on both streams and isotropic reinjection. The exchange term cancels in the total spin balance. The reported length test assumes a common sheet on both sides of the wall and noninvasive detection. Lateral edges, drift, precession, matrix-valued susceptibility, strong spin sinks and multiple nearby walls require additional modeling.

For spatial wavenumber $k$ along the wall and real Laplace rate $s\ge0$, set

$$
 \kappa^2=(s+r_b)/D,\quad \lambda=\sqrt{k^2+\kappa^2},\quad
 h=g/(2\Sigma),\quad D_s=v^2/(s+\nu).
$$

The decaying transverse solution is $b=b_0e^{-\lambda|y|}$ in transformed variables. The derivative jump gives $2\Sigma\lambda b_0=g(w-b_0)$. Hence the line response to the source is

$$
 H_s(k)=\frac{w}{I}=\frac{1}{s+r+D_s k^2+e\lambda/(\lambda+h)}. \tag{1}
$$

An off-wall scan tests both the transverse exponential and the ratio $b_0/w=h/(\lambda+h)$. Estimate $\kappa$ independently from a matched wall-free sheet. All operations below involve Fourier components of a spatial scan or known injection gratings. Four point-contact distances do not by themselves measure four Fourier components.

## 2. A threshold for a longer attenuation length

For a point source, there is a separate guided term with longitudinal inverse length $0<q<\kappa$ **if and only if**

$$
                  D_s\kappa^2>s+r.                         \tag{2}
$$

It is the unique root of

$$
 s+r-D_s q^2+e\,\frac{\sqrt{\kappa^2-q^2}}{\sqrt{\kappa^2-q^2}+h}=0.
$$

Indeed the expression decreases strictly from positive at zero to $s+r-D_s\kappa^2$. Its transverse length is $1/\sqrt{\kappa^2-q^2}$, which diverges at the threshold. At $s=0$ the attenuation length $1/q$ exceeds the reference sheet value $1/\kappa$ yet is below the value $\sqrt{D_0/r}$ obtained by suppressing the net leakage term at fixed $D_0$. Since $\nu$ includes escape, changing interface transparency can itself move the threshold.

For completeness, no off-axis pole can give a still longer tail. Write $z=k^2$ and denote the denominator in (1) by $F(z)$ on the principal square-root sheet. For $\operatorname{Im}z>0$ its imaginary part is strictly positive since
$\operatorname{Im}[\lambda/(\lambda+h)]=h\operatorname{Im}\lambda/|\lambda+h|^2$.
Use conjugation below the real axis. On the real axis above the cut $F$ increases, and on the cut interior its upper boundary value has nonzero imaginary part. Cauchy's formula around the cut gives the exact inverse spatial transform

$$
 \frac{e^{-q|x|}}{2qF'(-q^2)}
 +\int_{\kappa^2}^{\infty}
 \frac{\operatorname{Im}F(-t+i0)}{\pi|F(-t+i0)|^2}
 \frac{e^{-\sqrt t |x|}}{2\sqrt t}\,dt .                    \tag{3}
$$

Omit the first term if (2) fails. Indeed $1/F=O(1/z)$ at infinity and is at worst inverse square root at the endpoint, so the small endpoint arc vanishes. The cut density is proportional near threshold to $(t-\kappa^2)^{1/2}$ unless $s+r=D_s\kappa^2$, when the power is $-1/2$. Substituting $t-\kappa^2=u/|x|$ gives a continuum tail proportional to $e^{-\kappa|x|}|x|^{-3/2}$ or, at equality, $e^{-\kappa|x|}|x|^{-1/2}$. Pure single-exponential fits near threshold can thus be misleading even on long finite scans.

## 3. Recover the dynamics with an unknown gain

Assume calibrated spatial injection and detection shapes have been divided out. At a given $s$, let $Y_i$ be the reciprocal measured response at four $k_i$ with $0<\lambda_1<\cdots<\lambda_4$. The unknown positive gain $G_s$ does not vary with $k$. We must have

$$
 Y_i=A+B\lambda_i^2-p/(\lambda_i+h),\qquad
 (A,B,p)=\frac1{G_s}(s+r+e-D_s\kappa^2,D_s,eh).
$$

Compute $S_{ij}=(Y_j-Y_i)/(\lambda_j^2-\lambda_i^2)$. For the consecutive triples form

$$
 T_{ijk}=\frac{S_{ij}-S_{jk}}{\lambda_k^2-\lambda_i^2}
   (\lambda_i+\lambda_j)(\lambda_i+\lambda_k)(\lambda_j+\lambda_k).
$$

Substitution gives
$S_{ij}=B+p/[(\lambda_i+\lambda_j)(\lambda_i+h)(\lambda_j+h)]$
and $T_{ijk}=p(h+\lambda_i+\lambda_j+\lambda_k)/[(h+\lambda_i)(h+\lambda_j)(h+\lambda_k)]$.
Writing $a,b,c,d$ for the ordered $\lambda$ values, obtain

$$
 R=\frac{T_{123}}{T_{234}}=
 1+\frac{(d-a)(b+c)}{(h+a)(h+b+c+d)}.                       \tag{4}
$$

Both $T$ must be positive. The right side maps $h>0$ strictly decreasingly onto $(1,1+(d-a)(b+c)/[a(b+c+d)])$. Thus recover $h$ uniquely by a quadratic equation, then $p,B,A$ by substitution. Require $p,B>0$. At two distinct rates, check the same $h$ and form

$$
 X_s=(A+B\kappa^2)h/p-1=(s+r)/e,\qquad
 Y_s^*=\frac{p}{Bh}=\frac{e(s+\nu)}{v^2}.
$$

Let the two slopes be $u,w_*$ respectively. Then $e=1/u$, $r=eX_s-s$, $v^2=e/w_*$, $\nu=Y_s^* v^2/e-s$ and $f=(\nu-r-e)/2$. Positive slopes, positive $r$ and $f\ge0$ are required. With these tests, the reconstruction also suffices in this model: choose $G_s=eh/p$, and any positive $\Sigma$ with $g=2\Sigma h$ and $C=g/e$, retaining the measured $D,r_b$. This reproduces the measured inputs. Absolute conductance and susceptibility are not separately identified. Additional wavenumbers and Laplace rates can falsify the model. A constant $Y_s^*$ instead corresponds to a frequency-independent wall diffusivity, outside this finite-speed fit.

Identifiability in exact arithmetic is distinct from experimental stability. In particular nearly vanishing $T$, a ratio near 1, or a slope comparable to its uncertainty makes the inversion unreliable. To propagate deterministic intervals, enclose each $S$ and $T$ by interval arithmetic with the measured gain convention held fixed within each scan. If the entire resulting $R$ interval lies in the positive-root range, invert (4) in reverse endpoint order. Propagate the resulting $h$ and the remaining operations with outward rounding. An interval crossing a pole or a slope of zero can be reported as inconclusive. The overestimate from repeated variables is conservative.

## 4. Direct flight versus the stationary tail

At distance $x>0$ the component that has never flipped direction or left the line contributes

$$
 \frac{1}{2v}e^{-(r+e+f)x/v}\,\delta(t-x/v)
$$

to the line response to a unit impulse. This follows by streaming the right-going half with its loss hazard. It predicts a direct-flight length $v/(r+e+f)$. The sheet equation has infinite propagation speed, so an early smooth signal alone does not certify a ballistic front. Seek a translating pulse with calibrated temporal broadening and the predicted attenuation, as well as the transverse test. Neither a long steady-state length nor a static stripe proves ballistic transport.

[check.py](check.py) takes arbitrary length and time units. For $(r,e,f,v,h,r_b,D)=(0.08,0.4,0.26,1.6,0.9,0.9,1.1)$ the direct-flight length is 2.1622, the stationary guided length 3.0594 and its transverse length 1.1857, versus 1.1055 for the sheet. Reducing only the speed to 0.25 removes the guided term. The [output](check_output.txt) includes 300 synthetic inversions and checks at an unused fifth wavenumber and third Laplace rate. These calculations establish no material parameters. Matched, spatially resolved injection and detection on a single imaged wall are still needed.
