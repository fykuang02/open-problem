# A certified intensity prediction for a random periodic perturbation

## Statistic and answer

In $i q_t+q_{xx}+2|q|^2q=0$ on the $2\pi$ circle, take
$$
 q(x,0)=A+\varepsilon\cos(x+\theta),\qquad
 A=3/4,\quad \varepsilon=1/8,\quad \theta\sim{\rm Uniform}[0,2\pi).
$$
This is a homogeneous, single-mode random modulation. It has only one random phase and is distinct from Gaussian noise. At $T=1/4$ the normalized fourth moment satisfies
$$
 \boxed{1.0588511873\ \le\ \kappa(T)=
 \frac{\mathbb E|q(0,T)|^4}{(\mathbb E|q(0,T)|^2)^2}
 \ \le\ 1.0588511876.}
$$
It starts at $11235/10658$. The denominator used throughout is $M^2$, where $M=A^2+\varepsilon^2/2=73/128$. This follows from translation covariance and conservation of continuum mass by integration by parts. We do not assume ordinary discrete mass conservation for the Ablowitz–Ladik (AL) flow.

The [integer calculation](ensemble.py) retains the random phase symbolically, makes polynomial time steps on the lattice equation and takes one expectation by extracting the constant phase coefficient. It uses the direct field coordinates allowed in the revised theorem. The example is small enough that an independent spatial average also works.

## The two evolutions on phase functions

Set $y=x+\theta$. In the continuum write the field as $q(y,t)$ with deterministic initial profile $f(y)=A+\varepsilon\cos y$. For the lattice use $v_j(t,\theta)=V(jh+\theta,t)$ and
$$
 V_t=i\{\Delta_h V+|V|^2 S_h V\},\qquad
 S_h V(y)=V(y+h)+V(y-h),\qquad \Delta_h=(S_h-2)/h^2 .
$$
Here $h=2\pi/N$, $N=2^{30}$. Restricting to any orbit of shifts by $h$ gives exactly the $N$-site AL system in the rescaled field. Fourier indices on the **phase** circle are never folded modulo $N$. The size $N$ enters only via the two symbols. There is no allocation proportional to this number of lattice sites.

Write $\|g\|_r=\sum_{k\in\mathbb Z}r^{|k|}|g_k|$ for the Wiener norm using the complex modulus of Fourier coefficients. Here $r=1$ or $3/2$. Multiplication is submultiplicative by the triangle inequality on the indices, conjugation and the linear propagators are isometries, and $S_h$ has norm at most two. These facts give local mild solutions by contraction, with continuation while bounded. For either evolution
$$
 X(t)\le X_0+2\int_0^t X(s)^3\,ds,\qquad
 X(t)\le X_0/\sqrt{1-4tX_0^2}
$$
by differentiating the majorant on the right of the first inequality. The two initial bounds are $7/8,15/16$. Through $T$ the respective bounds are $7/\sqrt{15}<2$ and $15/\sqrt{31}<3$. The weighted bound permits termwise spatial differentiation in the unweighted space. Both nonlinearities have Lipschitz constant 24 on the unweighted radius-two ball by expanding a difference of three factors. For a continuous, piecewise differentiable trial solution in this ball with the correct initial data, a uniform defect $D_*$ in the equation gives an error no larger than
$$
 D_*(e^{24T}-1)/24 <17D_*
$$
by variation of constants and Gronwall (with zero error for zero defect).

## Explicit mesh bound

The symbol differences from the continuum linear term and the nonlinear shift factor satisfy
$$
 |2(\cos(kh)-1)/h^2+k^2|\le h^2 k^4/12,\qquad
 |2\cos(kh)-2|\le h^2 k^2 .
$$
These are Taylor remainder bounds valid at every real argument. For integers $k$, $k^2\le4(3/2)^{|k|}$ and $k^4\le256(3/2)^{|k|}$. For example the ratios of consecutive terms $m^a(2/3)^m$ decrease through one for $a=2,4$, with maxima at $m=5,10$, respectively. Substituting $q$ into the AL equation therefore leaves defect at most
$$
 h^2\left(256\cdot3/12+2^2\cdot4\cdot3\right)=112h^2.
$$
Consequently $\|V(T)-q(T)\|_1\le17\cdot112\cdot49/N^2\le 8.0922\cdot10^{-14}$, using $2\pi<7$. This sharper bound uses the special smooth profile. The [general mesh theorem](mesh.md) needs only $H^1$ input.

## Integer polynomial certificate

Divide the interval into 32 equal steps of length $\delta=1/128$. On each step form
$$
 p(y,s)=\sum_{m=0}^{12}\sum_{|k|\le12} p_{m,k}\,s^m e^{iky},\qquad
 s=(t-t_{\rm left})/\delta\in[0,1].
$$
Use the previous endpoint as the new constant coefficient. The first one is $f$. Let $a,c$ be diagonal multipliers with values $-k^2+40k^4/(12N^2)$ and $2-40k^2/N^2$ rounded to multiples of $2^{-128}$. Compute
$$
 p_{m+1}=\operatorname{round}\left\{
 \frac{i\delta}{m+1}\Pi_{12}\left(a p_m+[s^m]\,(p\bar p\, c p)\right)\right\}
$$
on the same grid for real and imaginary parts, where $c$ acts only on the last factor and $\Pi_{12}$ retains $|k|\le12$. Thus the trial construction uses rational approximations to the AL multipliers. Formally the unrounded Taylor coefficients for exact multipliers are the Lie derivatives of each coordinate divided by factorials and scaled by $\delta^m$. Products give the observable polynomials by the Leibniz rule. Here propagation is forward on the phase polynomials instead of backward on the observable. We need no error assumption on the rounded multipliers or on convergence of the formal series, because we check the resulting trial polynomial in the actual equation.

For a polynomial $g$ on a step define $B_a(g)=\sum_{m,k}|k|^a(|\Re g_{m,k}|+|\Im g_{m,k}|)$, using weight one for $a=0$. This upper bounds the corresponding complex-modulus norm throughout the step. Compute maxima over steps
$$
 B=\max B_0(p),\quad R=\max B_0(\delta^{-1}\partial_s p-i(p_{yy}+2p\bar p p)),\quad
 H=\max\{B_4(p)/12+B_0(p)^2 B_2(p)\}.
$$
For the defect we include all powers through 36 and all modes through absolute value 36, including discarded terms. The substitution bound above now gives the **exact AL** defect at most $R+49H/N^2$. This includes the effects of time truncation, phase projection, the approximate multipliers and roundoff. No stability claim about an unprojected explicit method at this very fine mesh is needed.

In [ensemble.py](ensemble.py) let $S=2^{128}$. The field coefficients are integer pairs divided by $S$. Phase conjugation reverses the index. The density and shifted field have denominator $S^2$, the cubic defect terms $S^3$, and the trial recursion numerator before rescaling has denominator $S^4$. Exact integer convolution gives [the following bounds](ensemble_output.txt) with upward rounding
$$
 B<1.138,\qquad R\le3.8497\cdot10^{-14},\qquad H<0.336,\qquad
 \|p(T)-V(T)\|_1\le6.54687\cdot10^{-13}.
$$
The last number uses the unrounded rational bounds. Finally, if $b_k$ are the coefficients of $|p(T)|^2$, the approximate numerator is $\sum_k |b_k|^2$ by orthogonality. This is an exact expectation of a polynomial in the initial random phase. Using $|u|,|v|\le2$ gives $||u|^4-|v|^4|\le32|u-v|$. The program applies $32/M^2$ to the sum of the unrounded field bounds and rounds the resulting rational interval outward. The uncertainty before decimal rounding is at most $7.237203\cdot10^{-11}$. A direct continuum check using only $17R$ is also possible.

## Independent comparisons

Write $\langle\cdot\rangle$ for uniform phase average and $g=f''+2f^3$. At zero time $q_t=ig$, $q_{tt}=-g''-2f^2g$. Thus $I=|q|^2$ has $I_t=0$, $I_{tt}=2(g f''-fg'')$. Integrating by parts gives
$$
 [t^2]\langle I^2\rangle
 =4\langle(f')^4-f^2(f'')^2+4f^4(f')^2\rangle
 =\varepsilon^2(8A^4-2A^2+12A^2\varepsilon^2+\varepsilon^4).
$$
The identity follows by inserting $f$ and averaging powers of cosine, whose even moments are $\binom{2j}{j}/4^j$. Smoothness and conjugation under time reversal give $\kappa(t)=11235/10658+(6193/85264)t^2+O(t^4)$. This checks the initial increase. It is not used to extrapolate to $T$.

An independent [split-step reference](reference.py) evolves the continuum Fourier collocation equations by exact half linear, full local cubic and half linear steps. At 64 and 128 grid points, the estimates at 512 and 1024 steps are $1.0588511870$ and $1.0588511874$ to ten decimals. Cancelling the leading quadratic step error gives $1.0588511875$ on each grid, inside the enclosure. [Reference output](reference_output.txt) is a numerical comparison only. The integer residual argument supplies the certificate.

Run `python -I -B -X utf8 ensemble.py` with the standard library and `python -I -B -X utf8 reference.py` with NumPy.
