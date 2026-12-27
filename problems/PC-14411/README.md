# PC-14411 · How weak loss changes the geometric-mean current through a disordered cavity wire

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-014411/) · Partial theoretical result with synthetic checks · [Work record](log.md)

**Result.** A state almost decoupled from the drain can hold up injection for a very long time. Leakage can release this blockage even while reducing the number of successful transfers per injected excitation. In a three-emitter version of the proposed cavity model with independent box disorder, I derive a positive correction proportional to the **square root of the parasitic loss rate** to the mean log current at fixed pump. Its coefficient depends on the disorder width. If the pump is itself weak on the scale of the loss, the correction can reverse sign. Both coefficients are explicit below. The results extend locally to an isolated simple drain-dark resonance in a longer wire.

This gives an experimental check on identifying a rise or plateau from a weak-pump scan. It does not establish either regime in a macroscopic molecular wire. No experimental currents are reported here.

## 1. A current and a diagnostic

Use the single-mode Hamiltonian of [Chávez et al., Eqs. 2 and 12](https://arxiv.org/pdf/2010.08060), in units of nearest-neighbor coupling $\Omega$ for energy and $\hbar/\Omega$ for time. On molecular sites $1,\ldots,N$, $H_{ii}=\epsilon_i$ independently uniform on $[-W/2,W/2]$, $H_{i,i+1}=1$. Also $H_{cc}=0$ and $H_{ic}=g$ for a cavity state $c$. Use the real symmetric completion and set other entries to zero. The collective coupling is $g_c=g\sqrt N$.

The pump injects at 1 at rate $p$ **only when empty**. The desired exit is site $N$ with population rate $d>0$. Parasitic losses are $\lambda L$, with $L$ diagonal of value $m$ on molecules and $k$ on the cavity, $m,k\ge0$ and $m+k>0$. Each exit restores the vacuum. This model assumes single-excitation exclusion or active gating, incoherent injection and Markov losses, without dephasing. Define

$$
 U(t)=\exp\!\left[t\left(-iH-\frac{d|N\rangle\langle N|+\lambda L}{2}\right)\right],
\qquad
 T=\int_0^\infty\|U(t)|1\rangle\|^2dt,\qquad
 P=d\int_0^\infty |U_{N1}(t)|^2dt .
$$

When the excitation eventually leaves, $T$ is mean occupied time and $P$ the drain success probability. Integration of norm loss gives
$P=1-\lambda\int_0^\infty \langle1|U^\dagger L U|1\rangle dt$.
The cycle consists of one empty wait and one occupied wait. Its mean number of successes is $P$. Thus

$$
 J_{\lambda,p}=\frac{P}{1/p+T},\qquad
 \frac1{J_{\lambda,p}}=\frac{1}{P}\frac1p+\frac{T}{P}.
 \tag{1}
$$

For a diagnostic of the source bottleneck one can also use the exact derivative $\partial_{\log p}\log J=1-f$ at fixed device parameters. The deficit from unit slope is the occupation itself. The first formula reduces to the source paper's Eq. 9 at unit success probability. $T$ includes unsuccessful cycles. A conditional transit time of detected excitations cannot replace it.

Fit the second formula **per device** using at least two calibrated auxiliary pump rates, reserving a third to check linearity. The slope gives $1/P$, and intercept divided by slope gives $T$. Keep one pump setting fixed for the main disorder comparison. For each device the occupied fraction is $f=pT/(1+pT)$ and $J/p=P(1-f)$. If $f\le0.05$ and $P=1$ throughout, the largest possible ratio of geometric-mean currents at two disorder widths is only $1/0.95$. A flat profile can be forced by injection alone. With loss and $f\ll1$, the same plot mainly measures success probability. These statements do not require a particular Hamiltonian.

## 2. A solvable disorder ensemble

For the following theorem take $N=3$, $g>2$, fixed $d>0$, and

$$
 \frac4{2+g^{-2}}< W < 2(g^2-1).
$$

These are conditions for a particular drain resonance, unrelated to the long-wire localization thresholds. Introduce $y=(\epsilon_2,\epsilon_3)$ and

$$
 E=\frac{\epsilon_2-2}{1+g^{-2}},\quad x=\epsilon_1-E,\quad
 r=1+E/g^2,\quad D=1+r^2+g^{-2},
\quad a=\frac{r^2}{D},\quad c_*=\frac{g^{-2}}{D},
$$

$$
 b=\frac{d\,a(1-a)^2}{(\epsilon_3-E)^2+d^2/4},
 \qquad \ell=m(1-c_*)+k c_* .
$$

Write $\int_\Sigma F$ for $W^{-3}\int F(y)\,d\epsilon_2\,d\epsilon_3$ on the rectangle
$2-(1+g^{-2})W/2\le\epsilon_2\le W/2$, $|\epsilon_3|\le W/2$. This is the uniform disorder density in the coordinates $(x,y)$ evaluated on $x=0$. All of $a,1-a,b,\ell$ are bounded away from zero at fixed parameters there.

Let $G_{\lambda,p}(W)=\mathbb E\log J_{\lambda,p}$, using the dimensionless current. At every **fixed** $p>0$,

$$
 \Pr(J_{0,p}<z)=A(W)\sqrt z+o(\sqrt z),\qquad
 A(W)=2\int_\Sigma\sqrt{a/b},
 \tag{2}
$$

$$
 G_{\lambda,p}(W)-G_{0,p}(W)=C(W)\sqrt{\lambda}+o(\sqrt{\lambda}),
 \qquad C(W)=2\pi\int_\Sigma\sqrt{(1-a)\ell/b}.
 \tag{3}
$$

Thus the low-current tail controls a weak-loss response. For example $C/(\pi A)$ is the average of $\sqrt{(1-a)\ell/a}$ over the resonance weighted by $\sqrt{a/b}$. Ordinary first-order expansion inside the disorder average would miss (3). If $0<W<4/(2+g^{-2})$, there is no such resonance and the fixed-pump correction is $O(\lambda)$.

For a **joint** weak-pump and weak-loss limit $p=\sigma\lambda$, $\sigma>0$ fixed, compare two systems at the same pump. The coefficient replacing $C$ in (3) is

$$
 C_\sigma(W)=2\pi\int_\Sigma
 \frac{\sqrt{(1-a)\ell}+\sqrt{\sigma a}-\sqrt{\ell+\sigma a}}{\sqrt b}.
 \tag{4}
$$

The integrand changes from negative to positive at $\sigma=a\ell/[4(1-a)]$ by squaring. Thus a sufficiently small pump relative to the loss reverses the sign even for the full ensemble. The limit $\sigma\to\infty$ in this coefficient agrees with (3).

### 2.1. The mode that causes the effect

At zero parasitic loss, a nondecaying eigenmode must vanish on site 3, by taking the norm derivative. Such a mode is an eigenstate of $H$. Its site-2 component cannot vanish, since the third row would then force the cavity amplitude to vanish and the cavity row would force the first component to vanish too. Normalize the second component to one. The third and cavity rows give the vector $(-r,1,0,-1/g)$ at energy $E$, and the second row fixes $E$ as above. The first row then imposes $\epsilon_1=E$. The exceptional alternative $r=0$ would require $\epsilon_2=1-g^2$ outside the box. This proves the stated locus and the lower threshold for its intersection with the box.

The undamped state spans a reducing subspace of the generator and is simple, since any other eigenvector at the same real energy would also have to vanish on site 3. The complement is strictly decaying. This is darkness to the **drain**, with nonzero cavity participation $c_*$. The injection overlap squared is $a$.

Continue this simple mode near $x=\lambda=0$ using the effective Hamiltonian $H-i(d|3\rangle\langle3|+\lambda L)/2$. Write the complex energy as $\zeta$, its population decay rate as $\delta=-2\,{\rm Im}\,\zeta$ and keep the second component of the eigenvector $v$ equal to one. At the resonance $\partial_x\zeta=a$ by the reducing property. Differentiating rows one and three gives

$$
 g\partial_x v_c=r(1-a),\qquad
 \partial_x v_3=-\frac{r(1-a)}{\epsilon_3-E-id/2}.
$$

The exact norm identity
$\delta\|v\|^2=d|v_3|^2+\lambda\langle v|L|v\rangle$
therefore yields

$$
 \delta_0=b x^2+O(|x|^3),\qquad
 \delta_\lambda=\delta_0+\lambda[\ell+O(|x|+\lambda)] .
 \tag{5}
$$

The expansions hold uniformly on a small neighborhood of the compact resonance, including its box boundaries.

### 2.2. Singular residence time and success probability

Let $\Pi$ be the spectral projector of that simple complex mode. Put $a_\lambda=\|\Pi|1\rangle\|^2$ and $h_\lambda=\langle1|\Pi^\dagger L\Pi|1\rangle$. These equal $a$ and $a\ell$ at the resonance. The fast part of $U$ has a uniform exponential bound, including after reducing the exponent to bound first derivatives. This follows by a contour integral around the separated fast spectrum on each of finitely many local patches. The fast-fast and fast-slow time integrals are consequently bounded and smooth. Hence

$$
 T=\frac{a_\lambda}{\delta_\lambda}+R_\lambda,\qquad
 P=1-\lambda\left(\frac{h_\lambda}{\delta_\lambda}+S_\lambda\right),
$$

with smooth bounded remainders. Combining them **before** taking logarithms gives

$$
 J_{\lambda,p}=
 \frac{\delta_\lambda-\lambda h_\lambda-\lambda\delta_\lambda S_\lambda}
 {a_\lambda+\delta_\lambda(1/p+R_\lambda)}.
 \tag{6}
$$

At $\lambda=0$ this is $b x^2/a+O(|x|^3)$ for fixed $p$. The exact dark plane is null under box disorder. Away from it all zero-loss modes decay, so the zero-loss current is positive and uniformly bounded below on closed sets disjoint from it. Integrating the resulting small-current interval in $x$ gives (2). The mean log current exists even though the mean dwell time diverges in this ideal ensemble.

### 2.3. Taking the ensemble limit

For fixed pump the log change of the denominator of (6) is uniformly $O(\lambda)$ near the plane. The numerator is

$$
 \delta_0+\lambda[(1-a)\ell+O(|x|+\lambda)].
$$

For $x=\sqrt\lambda\,t$ its log ratio to $\delta_0$ tends to $\log(1+(1-a)\ell/(bt^2))$. The absolute value is bounded by $\log(1+K/t^2)$ near the plane, for a constant $K$ independent of $y,\lambda$, since $(1-a)\ell$ stays positive. This bound is integrable on the real line. Away from the plane the log change is uniformly $O(\lambda)$. The rescaled box indicator converges almost everywhere to the indicator of $\Sigma$ in $y$. Dominated convergence and

$$
 \int_{\mathbb R}\log(1+q/t^2)\,dt=2\pi\sqrt q
$$

give (3), where the integral follows by differentiating in $q>0$ and scaling to fix the constant.

For (4) multiply the denominator in (6) by $p$ in both systems. It becomes $\delta_\lambda+p a_\lambda+p\delta_\lambda R_\lambda$. Under the same rescaling its log ratio to the zero-loss expression tends to
$\log[(bt^2+\ell+\sigma a)/(bt^2+\sigma a)]$.
Indeed the denominator at zero loss after this multiplication is bounded below by a constant times $x^2+\lambda$ near the resonance, and its increment is $\lambda[\ell+O(|x|+\lambda)]$. The same integrable majorant works. Subtract its integral to get (4).

The proof applies in any finite chain on a compact patch with one simple slow mode, positive overlap and loss weights as above, a smooth disorder density, a transverse coordinate $x$ of quadratic leakage and a uniformly decaying complement. Include the density and coordinate Jacobian in the surface integral. It gives the contribution of that patch. Intersections, multiple slow modes and the large-$N$ limit need separate analysis.

## 3. Quantitative checks and consequences for a disorder scan

At $g=4,d=1$ the box coefficients from the formulas are as follows. Common loss means $m=k=1$, cavity only means $m=0,k=1$. Values are rounded.

| Width $W$ | Low-current $A$ | Common $C$ | Cavity-only $C$ |
|---:|---:|---:|---:|
|1|0|0|0|
|2|0.0652|0.2246|0.0403|
|4|0.7144|2.4858|0.4475|
|8|0.9133|3.2351|0.5876|
|12|0.9988|3.5909|0.6576|

In particular the log contrast between widths 8 and 4 acquires an **additional** $0.7493\sqrt{\lambda}+o(\sqrt{\lambda})$ from common loss at fixed pump. The correction is positive even if the underlying width contrast is negative. Its dependence on $W$ matters for distinguishing disorder dependence of transport from loss-induced emptying.

For a possible short-wire control, fix $E=-1$, $\epsilon_2=1-g^{-2}$, $\epsilon_3=0$ and vary $x$ uniformly over $[-1/2,1/2]$. This is a conditional scan, distinct from box sampling. The predicted coefficients and independent current evaluations are

| Rates | Log contrast divided by $\sqrt\lambda$, limit | Numerical at $\lambda=10^{-6}$ |
|---|---:|---:|
|Common, $p=1$|14.1129|14.0846|
|Cavity only, $p=1$|2.5322|2.5305|
|Common, $p=0.05\lambda$|−2.3086|−2.2967|
|Common, $p=\lambda$|3.9554|3.9673|

Here the log contrast compares loss with no parasitic loss at the same pump. The local crossing of (4) is at $\sigma\simeq0.2068$ in the common-loss example. A finite sample of devices almost surely has no exact dark state, so at sufficiently small $\lambda$ a fixed sample can have an ordinary analytic response. To resolve the ensemble effect one must populate the $|x|\sim\sqrt{\lambda}$ region. At fixed parameters the expected number in that region scales as sample size times $\sqrt{\lambda}$. Detuning scans around known resonances can probe that region deliberately. The dwell time there is of order $1/\lambda$, a further constraint on integration time.

**Longer synthetic control.** For six emitters with $g_c=30,d=1$, 96 common uniform disorder draws scaled to each $W$, compare no loss with molecular and cavity population loss rates 0.01 and 0.08. The entries are sample geometric means. This finite example is sensitive to individual near-dark draws.

| $W$ | No loss, $p=1$ | Loss, $p=1$ | Loss, $p=10^{-4}$ | Success $P$ with loss |
|---:|---:|---:|---:|---:|
|8|0.005071|0.017846|0.00005580|0.5600|
|16|0.005225|0.017273|0.00005322|0.5342|
|32|0.006552|0.018084|0.00005174|0.5192|

The 8-to-32 change is about +29%, +1.3% and −7.3% respectively. The weak-pump lossy run has $T\le100$ since the minimum parasitic rate is 0.01, hence $f<0.01$. These differences illustrate how pump and leakage affect the readout. They are neither estimates for large wires nor evidence of statistical significance.

## 4. Experimental scope and checks

For each width report the main fixed-setting mean log current and, from auxiliary scans or timed pulses, mean log success and mean log empty fraction. Their sum plus $\log p$ must reproduce the main observable under (1). Timed pulses after a verified empty reset can test the model independently by counting exits and measuring total residence time. If low currents fall below detection, retain the count of censored devices. Dropping them or inserting a common floor biases the geometric mean. Upper limits alone allow no finite model-free lower bound on the population mean log current when such devices may have arbitrarily small currents. Within the zero-loss three-emitter model one can quantify the bias. If $J$ is replaced by $\max(J,z)$, the excess in mean log current is

$$
 \mathbb E[\log \max(J,z)-\log J]
 =\int_0^z \Pr(J<t)\,\frac{dt}{t}
 =2A(W)\sqrt z+o(\sqrt z)
$$

by (2) and nonnegative integration. Hence raising the reporting floor at fixed raw data provides another check for width-dependent sensitivity in a resolved low-current tail. The formula requires the zero-loss tail and does not justify imputing missing measurements.

[Chávez et al., Fig. 3 and supplement Fig. S11](https://arxiv.org/pdf/2010.08060) motivate the geometric mean and the full distribution. [Allard and Weick](https://arxiv.org/abs/2207.10584) study disorder enhancement with lossy dipoles and multimode driving. [Thiel, Kessler and Barkai](https://arxiv.org/pdf/1912.08649) analyze mean decay and weakly decaying modes for a rank-one sink. The beneficial effect of restarting long waits has a broader [first-passage literature](https://arxiv.org/abs/1512.01600). The calculation here links the small-current coefficient, the population loss channel and the pump-dependent log response for a particular cavity ensemble.

[Controlled energetic disorder in P3HT](https://arxiv.org/pdf/2309.13178) provides a spectroscopy precedent. [Optical imaging of a molecular layer](https://arxiv.org/abs/2205.06683) addresses spreading. Neither supplies the matched terminal-current ensembles needed here. Check that changing disorder or leakage leaves $g_c$, hopping, the gap, and terminal rates controlled. [Sahu and Pullerits](https://arxiv.org/abs/2607.09559) also caution that spectral splitting can persist with localization. Molecular dephasing, multiple simultaneous excitations, correlated disorder or many cavity modes can change the slow-mode law. Extrapolation to zero loss requires a controlled loss variation near that limit. Adding small loss to an already lossy system need not produce a square-root cusp there.

Run [check.py](check.py) with Python 3 and compare [output](check_output.txt). It solves $AX+XA^\dagger=-|1\rangle\langle1|$ for the generator in $U(t)=e^{At}$, giving $T={\rm tr}\,X$ and $P=dX_{NN}$. The line test solves a real block system with 40 decimal digits after forming the coefficients in double precision, subtracting and integrating the leading logarithmic kernels analytically before quadrature of the remaining log contrast. A second quadrature at $\lambda=10^{-6}$ uses $x=\pm u^3/2$ without subtracting any predicted singularity. Its scaled values agree to within 0.002. The box test integrates the $\epsilon_3$ dependence analytically and doubles the midpoint resolution in $\epsilon_2$. The six-emitter calculation uses double precision, verifies probability balance and recovers $(P,T)$ from two synthetic pump settings. Numerical checks are illustrative. The asymptotic claims follow from the local spectral expansion.
