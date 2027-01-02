# A sharp heterogeneity budget and a matched two-probe dispersity experiment

## Scope

[Simon et al., Fig. 8](https://arxiv.org/abs/2506.21290) compare a molecular orientational relaxation with a point-particle proxy. I use their $1/e$ convention for correlation times. The following gives a falsifiable common-mobility benchmark, then computes controlled changes of diameter spread in a reversible stochastic model. It does not infer a percentage for the simulated liquids from that figure.

## A sharp test using the translational non-Gaussian parameter

In three dimensions let a stationary nonnegative mobility $V(t)$ of finite second moment, mean $\mu>0$, drive both the translational diffusivity $D_* V$ and rotational diffusivity $r_* V$ on the unit sphere. Conditional on this path the motions are independent time-changed Brownian motions. Average over permanent tags as well as trajectories. The ensemble long-time diffusion is $D_t=D_*\mu$. At fixed wave number $k$ the center-of-mass self scattering function and the second-Legendre correlation both take the form
$$
 F_c(t)=\mathbb E e^{-c A_t},\qquad A_t=\int_0^t V(u)\,du,
 \qquad c_\alpha=k^2D_*,\quad c_2=6r_*,
$$
by the Fourier and spherical harmonic eigenvalues. This proxy is a self correlation. The claim does not extend directly to collective relaxation.

At a finite crossing $\tau$ put $X=A_\tau/(\mu\tau)$, $s=c\mu\tau$. Conditional Gaussian second and fourth moments give
$$
 \mathbb E X=1,\quad \mathbb E e^{-sX}=e^{-1},\qquad
 v=\operatorname{Var}(X)=\frac{3\,\mathbb E|\Delta r(\tau)|^4}
 {5(\mathbb E|\Delta r(\tau)|^2)^2}-1.
$$
Use translational displacements at **that probe's** time, also for $\tau_2$. If $D_*/c$ is unchanged from the high-temperature reference, the observed normalized product is $R=s/s_{\rm high}$. Jensen gives $s_{\rm high},s\ge1$.

For $b=1+v$, interpolate $f(x)=e^{-sx}$ by the quadratic $P$ matching $f(0),f(b),f'(b)$. Hermite's remainder $f'''(\xi)x(x-b)^2/6$ is nonpositive on $x\ge0$. The law with masses $v/b,1/b$ at $0,b$ has the same first two moments as $X$ and saturates $P=f$. Consequently
$$
 e^{-1}\le\mathbb E P(X)=\frac{v+e^{-s(1+v)}}{1+v},\qquad
 s\le\frac{-\log[(1+v)/e-v]}{1+v}\quad\text{if }v<1/(e-1).
$$
This ceiling is sharp even for stationary paths by freezing the two mobilities over time. Strictly positive mobilities can approach the bound. For $v\ge1/(e-1)$ choose two positive support points $\epsilon,1+v/(1-\epsilon)$ with weights fixed by the mean. As $\epsilon\downarrow0$ the limiting correlator at every finite $s$ exceeds $1/e$, so there is no finite ceiling. Frozen populations allow nonergodic paths, as is natural for permanent labels.

For a measured $R>1$, use $s\ge R$ and invert the first inequality at $s=R$ for the minimum $v$. Its right side increases strictly in $v$ since $1-(1+sb)e^{-sb}>0$. If $s_{\rm high}$ is independently known, use $R s_{\rm high}$ instead.

| Product $R$ | 1.1 | 1.2 | 1.5 | 2 | 5 |
|---|---|---|---|---|---|
| Minimum $v$ | 0.12102 | 0.21294 | 0.38336 | 0.50381 | 0.58139 |

For permanent species $i$ with stationary conditional means $\mu_i$, the between-species term $v_B=\operatorname{Var}(\mu_i)/\mu^2$ can be obtained from species-resolved diffusivities. The average conditional variance $v_W=\mathbb E\operatorname{Var}(X\mid i)$ must be at least $\max(0,v_{\min}(R)-v_B)$. E.g. at $R=2$ and $v_B=0.10$ one needs at least $0.4038$ within species. This tests static composition alone. A size distribution can also change the within-species dynamics.

## Exact controlled comparison

Take equal numbers of permanent diameters $d=1\pm\delta$, $0\le\delta<1$. Use dimensionless cooling $x\ge0$, with the high and onset references both at $x=0$. Specify the size dependence of the activation barrier explicitly,
$$
 V=e^{-dx}(1+hZ),\qquad h=h_m(1-e^{-x/3}),\qquad
 \rho=e^{-x},
$$
where $Z=\pm1$ switches symmetrically at rate $\rho$ in stationarity. Conditional on diameter this is reversible with a uniform spatial and angular equilibrium (translation may be lifted from a torus). Changing $\delta$ varies only the spread of a barrier proportional to diameter. The within-species fluctuation law is held fixed at fixed $x$. With $h_m=0$ only composition remains. If size merely multiplied all activities by temperature-independent factors and there were no switching fluctuations, time rescaling would instead give $R=1$ for any fixed dispersity.

For each probe fix the degree of supercooling $S=\tau/\tau_{\rm on}=c\tau$. Set $a=S e^{-dx}$, $r=\rho S/c$, $b=\sqrt{r^2+h^2a^2}$. Exponentiating the two-state switching generator minus the diagonal killing rates $ce^{-dx}(1\pm h)$ gives the species correlation
$$
 G(a,r,h)=e^{-a-r}[\cosh b+(r/b)\sinh b].
$$
Indeed after subtracting the scalar diagonal $-a-r$ from the time-integrated generator, the remaining matrix squares to $b^2I$ and its uniform-state expectation is $r$. Solve $\mathbb E_d G=1/e$ for $x$. The outputs are
$$
 R=S e^{-x}\cosh(\delta x),\quad v_B=\tanh^2(\delta x),\quad
 v_W=(1+v_B)h^2\frac{2(u-1+e^{-u})}{u^2},\qquad u=2r .
$$
The last expression integrates the telegraph covariance $e^{-2\rho|t|}$ twice over the measurement interval.

For $h_m<1$ the correlation decreases strictly in $a$, increases with $h$ by sign symmetry, and decreases with $r$ because $\partial_r G$ is
$e^{-a-r}(ha)^2(\sinh b-b\cosh b)/b^3\le0$. Thus the matching equation for $S>1$ has a unique solution. To see that a product threshold marks the first crossing, fix trial $R$ instead. Then the two $a$ values are $R(1\pm\tanh(\delta x))$, and $r=R/[c\cosh(\delta x)]$. Their widening spread increases mean $G$ by convexity in $a$ at fixed $r,h$ (a Laplace transform). Decreasing $r$ and increasing $h$ act in the same direction. At fixed $x$ the correlation is strictly decreasing with trial $R$ by positivity of both mobilities. Hence $R$ increases with cooling when the dispersive or fluctuating mechanism is active.

### Measurements in the model

Set $h_m=0.7$, $c_2=1$, $c_\alpha=10$. These rates are chosen to sample different amounts of exchange. Each row is independently matched to $S=10^4$.

| Probe | $\delta$ | $x$ | $R$ | $v_B$ | $v_W$ | $S$ at $R=1.2$ |
|---|---|---|---|---|---|---|
| rank 2 | 0 | 9.071 | 1.150 | 0 | 0.235 | never |
| rank 2 | 0.05 | 9.055 | 1.289 | 0.180 | 0.275 | 882.70 |
| rank 2 | 0.10 | 8.999 | 1.771 | 0.513 | 0.341 | 77.92 |
| rank 2 | 0.20 | 8.620 | 5.219 | 0.880 | 0.332 | 13.71 |
| self | 0 | 8.934 | 1.318 | 0 | 0.405 | 170.85 |
| self | 0.05 | 8.910 | 1.486 | 0.175 | 0.475 | 83.54 |
| self | 0.10 | 8.847 | 2.039 | 0.502 | 0.602 | 33.32 |
| self | 0.20 | 8.561 | 5.476 | 0.878 | 0.722 | 10.80 |

For the first row the limiting $G(1.2,1.2,0.7)<1/e$, proving the threshold cannot be reached. At $\delta=0.10$ switching off fluctuations gives $R=1.504$, $v_B=0.525$, $v_W=0$ for either probe, with the threshold at $S=452.83$.

The mixed comparison at $S=10^4$ from monodisperse rank 2 to 10% spread self scattering gains about 0.890 in $R$. Changing spread first accounts for 0.621, changing spread last for 0.721. Their difference is an interaction of 0.100. Averaging the two orders attributes about 0.671 to spread and 0.218 to the probe in this specified model. With $r_{ij}$ indexing the change of spread and probe in that order, compute the probe term as $[(r_{01}-r_{00})+(r_{11}-r_{10})]/2$ **before rounding**. The two contributions are 0.6712908885 and 0.2183597549, for total 0.8896506433. Rounding each separately explains why the printed three-place values do not add to the rounded total. The much earlier crossing for the self probe occurs even though both motions have exactly the same instantaneous mobility multiplier.

## Transfer limits

This is an explicit calibration and a necessary moment test for a null model. It omits caging correlations, independent orientational barriers, and collective rearrangements. The calculated share is sensitive to the assumed size dependence and exchange rates. It cannot be transferred to the molecular simulations without testing the shared-clock hypothesis and measuring matched controls. [Pihlajamaa et al.](https://arxiv.org/abs/2302.09549) motivate size-resolved measurements, and [Abraham and Bagchi](https://arxiv.org/abs/0809.0368) study heterogeneity across dispersities. The sign of the effect here is model dependent. [Work on long-time rotation](https://arxiv.org/abs/2604.21512) also motivates keeping the finite rank-two crossing distinct from rotational diffusion.

## Research record

[PC-5694](https://openrsi.foundation/openrsi-physics/commons/p/PC-005694/) · Partial result · External review pending

Feng-Yuan Kuang (Huazhong University of Science and Technology). Prepared with OpenAI GPT-6 via Codex.

**Reproduction.** From this directory run `python -I -B -X utf8 check.py` under Python 3.11 or later (standard library). The script inverts the sharp bound, evaluates three target slowdowns for four diameter spreads and three probe or switching controls, checks moment feasibility and computes the 20% crossings by bisection.

[Program](check.py) · [Recorded output](check_output.txt) · [Research log](log.md)
