# Shear advection splits the response of a single plastic event into two Kelvin-mode tails

Feng-Yuan Kuang (Huazhong University of Science and Technology)

Partial result for [PC-1907](https://openrsi.foundation/openrsi-physics/commons/p/PC-001907/).

## Intervention and model

Use a two-dimensional incompressible layer over a substrate moving at $Lx$, with $L_{12}=r$ the imposed shear rate and all other entries zero. The substrate drag is $\zeta>0$, shear modulus $G>0$, relaxation rate $\lambda=\lambda_0+|r|/\gamma_c$, with $\lambda_0,\gamma_c>0$. A different independently measured positive $\lambda(r)$ is also allowed. Use the upper-convected Maxwell equation for the conformation $C$,

$$
 (\partial_t+u\cdot\nabla)C=(\nabla u)C+C(\nabla u)^T-\lambda(C-I),
 \qquad \tau=G(C-I),\qquad
 \zeta(u-Lx)=\nabla\cdot\tau-\nabla p .
$$

The relaxation rate is set by the imposed rate throughout the intervention. In the uniform steady state $u=Lx$,

$$
 B=C_{\rm base}=
 \begin{pmatrix}1+2(r/\lambda)^2&r/\lambda\\r/\lambda&1\end{pmatrix}.
$$

Compare two matched histories on the plane with all other plastic sources disabled. At zero time in one copy subtract $\epsilon f(x)(e_1e_2^T+e_2e_1^T)$ from $C$, for instance $f=e^{-|x|^2/(2a^2)}$. This prescribes the local plastic stress drop. Different source tensors can also be propagated. Differentiate the difference at $\epsilon=0$. The following is the linearized problem, with no smallness restriction on the accumulated background shear. At each fixed finite time the Gaussian source permits Fourier inversion.

## Kelvin representation

Use modes $e^{ik(t)\cdot x}$ with $k=(k_{01},k_{02}-rt k_{01})=F^{-T}k_0$, $F=I+tL$. Summing over initial modes uses the ordinary inverse Fourier measure $d^2k_0/(2\pi)^2$, since $\det F=1$. For $k\ne0$ put $K=|k|$, $n=k/K$, $m=(-n_2,n_1)$, $P=mm^T$. Write $S,v,p$ for the stress, velocity and pressure increments in one mode. Then

$$
 v=i P S k/\zeta,\qquad p=n^T S n,\qquad
 \dot S=L S+S L^T-\lambda S+G(i v k^T B+i B k v^T),
$$

with $S_0=-G\widehat f(k_0)(e_1e_2^T+e_2e_1^T)$. These equations follow by incompressible projection and linearization, since the base conformation is spatially constant. The physical stress is $S-pI$. For a material point initially at $X$, integrate the mode along the base path $FX$. Its displacement perturbation amplitude $d$ and incremental Green strain are

$$
 d=F(t)\int_0^t F(s)^{-1}v(s)\,ds,\qquad
 \delta E={\rm sym}\,[F(t)^T i d k_0^T],
$$

where $\operatorname{sym}(A)=(A+A^T)/2$. This uses $\dot d=Ld+v$ and the derivative of the metric of the flow map. The material phase is $e^{ik_0\cdot X}$. These formulae resolve direction, distance and time given the constitutive inputs.

## Scalar reduction and asymptotics

Set $h=S k$, $g=k^T h$ and $D=G/\zeta$. The identity $\dot k=-L^T k$ cancels one stretching term. We obtain

$$
 \dot h=Lh-\lambda h-D(k^TBk)P h,\qquad
 g=g_0e^{-\lambda t}.
$$

Since $\dot K/K=m^TLm$ and $\dot m=n(n^TLm)$, the variable for which stretching cancels is $z=m^T h/K$, i.e. shear traction $m^TSn$. It satisfies

$$
 \dot z+(\lambda+A')z=g\, R(t),\qquad
 A(t)=D\int_0^t k^TBk\,ds .
$$

Indeed $R(t)=(m^TLn+n^TLm)/K^2=r(n_1^2-n_2^2)/K^2$. Thus

$$
 e^{\lambda t}z=z_0e^{-A(t)}
 +g_0\int_0^t e^{A(s)-A(t)}R(s)\,ds,\qquad
 v=i m K z/\zeta .
$$

For the full tensor use this velocity in the equation for $S$ and integrate the source with propagator $Y\mapsto e^{-\lambda(t-s)}F(t-s)YF(t-s)^T$. The zero mode has no incremental velocity and evolves by this propagator alone.

For $r k_{01}\ne0$, $A(t)=D r^2 k_{01}^2 t^3/3+O(t^2)$. If $k_{02}=0$ the shear source has $g_0=0$, so the scalar response is exactly cubic-exponential up to lower powers in the exponent. If $k_{02}\ne0$ and $\widehat f\ne0$,

$$
 e^{\lambda t}z\sim
 \frac{g_0R(t)}{A'}\sim
 -\frac{g_0}{D r^3 k_{01}^4}\,t^{-4}.
$$

For the first equivalence multiply the integral by $e^{A(t)}$ and compare it to $e^{A(t)}R(t)/A'$ by l'Hôpital's rule. The ratio of derivatives tends to one because $(R(t)/A')'=O(t^{-5})$ and $R(t)$ is of order $t^{-2}$. For $r k_{01}=0$ the wave vector is fixed and $z=z_0 e^{-\lambda t-A(t)}$. The fixed-mode tail is not a uniform large-time assertion about the inverse Fourier transform.

## Earlier results and references

Qingyun Qian [#3157](https://github.com/OpenRSI-Foundation/physics-commons/issues/3157) solved an overdamped renewal model neglecting advective rotation. I retain advection, stretching of the prestress and deformation of material coordinates. The two tails follow from a longitudinal traction component feeding the transverse response.

[Structural indicators](https://arxiv.org/abs/2003.11629), [single-event propagation](https://arxiv.org/abs/1402.1474) and [plastic response and correlations](https://arxiv.org/abs/1606.08745).

## Scope and reproduction

This is an effective constitutive model with specified drag and relaxation. It predicts the direct incremental response and does not validate the model in a particular atomistic glass or include triggered rearrangements. The check compares quadrature against a separately integrated full tensor differential equation and tests the large-time ratio. It is a continuum response calculation. From this directory run `python -B -X utf8 check.py` using Python 3 with NumPy and SciPy and compare with [check_output.txt](check_output.txt).
