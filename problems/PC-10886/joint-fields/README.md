# From critical bond insertions to a joint random field and two-sided pressure scaling

[B4, PC-10886](https://openrsi.foundation/openrsi-physics/ising-3d/B4/) with links to [B3](https://openrsi.foundation/openrsi-physics/ising-3d/B3/), Research note, 30 December 2026.

**Conditional theorems.** We take specific lattice-to-spin and lattice-to-bond assertions of two recent preprints as inputs. They have not been independently certified here. We do not assume convergence of the energy random distribution. The conclusions are for the isotropic simple cubic model. They do not establish universality across coupling ratios.

The conformal covariance of the spin and of separated primary insertions is an input. The B4 contribution is the passage to the joint law of the lattice spin and centered energy as random distributions, including coincident points. The argument leaves the unconditional construction in B4 and exact numerical operator data open.

The distinction between a separated insertion and a random distribution matters. Our answer for the latter depends on which side of $3/2$ the first spin-even dimension $E$ occupies. We leave the sign of $E-3/2$ open, as in [Goel, Open Question 11.3](https://hexagonmath.org/pdf/2612.03280v2#page=20). No numerical estimate of a dimension is used.

## Model and normalizations

Use the zero-field nearest-neighbour cubic Ising model at $\beta_c$, with unit couplings and every bond counted once. For $e=uv$ put $B_e=\sigma_u\sigma_v-\langle\sigma_u\sigma_v\rangle$. Write
$$
 \varepsilon_x=\sum_{e\ni x}B_e,\qquad
 H(x)=\langle\varepsilon_0\varepsilon_x\rangle,\qquad
 a_R=\sqrt{\langle\sigma_0\sigma_{R e_1}\rangle},\qquad
 d_R=\|\mathbb E[B_{0e_1}\mid \sigma_x,\ |x|_2>R]\|_2 .
$$
Use integer $R$ and extend by floors when needed, keeping all normalizations positive and bounded at small radii. The single-bond exterior norm is the one in Goel. Let $V_R=\sum_{|x|_2\le R}H(x)$. On bounded, compactly supported Riemann-integrable real tests use
$$
 X_R(f)=\frac{\sum_x f(x/R)\sigma_x}{R^3 a_R},\qquad
 Y_R(f)=\frac{\sum_x f(x/R)\varepsilon_x}{N_R},\qquad
 N_R=
 \begin{cases}
 6R^3d_R&E<3/2,\\
 (R^3V_R)^{1/2}&E\ge3/2 .
 \end{cases}
$$

## Results

1. [Separated points and random distributions](fields.md). For separated lattice points divided by $R$ in a compact configuration set, every mixed moment with factors $\sigma_x/a_R$ and $B_e/d_R$ converges locally uniformly to the corresponding spin and scalar-primary correlation. This includes arbitrary convergent sequences of bond directions and positions and the six-bond average $\varepsilon_x/(6d_R)$. In particular $H(x)\sim36d_{|x|_2}^2$. The spin and scalar primaries have unit two-point coefficient and the sign of the scalar has positive spin-pair coefficient.
2. The joint laws of $(X_R,Y_R)$ converge, with all joint test moments and exponential moments, and weakly in $H^{-s}_{\rm loc}$ for any $s>3/2$. If $E<3/2$, the second field is a non-Gaussian random distribution measurable from the spin field. Its moments are precisely the locally integrable separated correlations above. It transforms jointly with the spin under conformal changes of coordinates with dimensions $(\Delta,E)$. If $E\ge3/2$, the second field is standard white noise **independent** of the spin, transforming with dimension $3/2$. This includes the borderline with either a finite or an infinite sum of bond covariances.
3. [Thermal and magnetic pressure](pressure.md). With $P$ the pressure per lattice site, put
$$
 \delta_R=2/N_R,\qquad \eta_R=1/(R^3a_R).
$$
Then, locally uniformly for real $s,t$,
$$
 R^3\,[P(\beta_c+s\delta_R,t\eta_R)-P(\beta_c,0)
                  -s\delta_R\,\partial_\beta P(\beta_c,0)]
 \ \longrightarrow\ \mathcal P(s,t).
$$
The limit equals the pressure per continuum volume of the joint critical fields. This argument works on both sides of the Curie point. In the non-Gaussian case $\mathcal P(s,0)=A_\pm |s|^{3/(3-E)}$ according to the sign of $s$, with $0<A_\pm<\infty$. In the white-noise case $\mathcal P(s,t)=s^2/2+\mathcal P(0,t)$. The thermal normalization here then measures the integrated covariance, and can be strictly smaller than the scale $1/(3R^3d_R)$ relevant to the spin response.
4. [Spatial profiles and exact tails](profiles.md). For $E<3/2$ we obtain the two-sided logarithmic tails of integrated energy, with exponent $3/E$ and constants determined by $A_\pm$. There is a joint spatial large-deviation principle with rate $\int\mathcal P^*$ and speed $L^3$, also at possible coexistence cusps. It applies to the limiting pair $(L^{-D}Y,L^{-\Delta}\Phi)$ with $D=\min(E,3/2)$ and separately to lattice observables in boxes of side $LR$ for arbitrary simultaneous divergence of $L$ and $R$. The isotropic single-field tail question in two dimensions has a classical counterpart in [Camia, Garban and Newman](https://arxiv.org/abs/1307.3926).

## External inputs and scope

We name the inputs to avoid conflating the preprint results with consequences here.

* **H** denotes T. C. Huang, [2612.02399v2](https://hexagonmath.org/pdf/2612.02399v2). We use [Theorem 1.1](https://hexagonmath.org/pdf/2612.02399v2#page=4) for the spin law, moments and $1/2<\Delta<3/4$, [Lemma 3.8](https://hexagonmath.org/pdf/2612.02399v2#page=25) for equicontinuity away from spin collisions, and [Corollary 14.10](https://hexagonmath.org/pdf/2612.02399v2#page=78) for conditional probabilities across a gap. For identification of the limiting scalar field we use the sphere-germ and primary transformation results of [§§35–36](https://hexagonmath.org/pdf/2612.02399v2#page=269), in particular (36.1), Theorem 36.1 and (36.5).
* **G** denotes D. Goel, [2612.07009v1](https://hexagonmath.org/pdf/2612.07009v1). [Theorem 2.1](https://hexagonmath.org/pdf/2612.07009v1#page=3) gives the unique direction of the first non-vacuum even energy. [Proposition 5.1](https://hexagonmath.org/pdf/2612.07009v1#page=24) gives regular variation of $d_R$ with index $-E$ and approximation of the normalized microscopic prediction by an annular spin polynomial. The normalization of the spin is G (2.1). [G §3](https://hexagonmath.org/pdf/2612.07009v1#page=12) describes the spin variance scale. [G Proposition 5.2](https://hexagonmath.org/pdf/2612.07009v1#page=25) concerns thermal derivatives expressed as integrated joint cumulants with a product of spins in one slot. For a constant product the cumulants of that type vanish. They do not determine pure energy fluctuations across a diagonal.
* Earlier constructions and related results include [Chang, Liu, Ma and Xu II](https://hexagonmath.org/2612.03251v1), [Goel on thermal exponents](https://hexagonmath.org/pdf/2612.03280v2), [Goel on the two sides of the transition](https://hexagonmath.org/pdf/2612.04100v2), and [Goel on a random magnetic field](https://hexagonmath.org/pdf/2612.03684v1). These citations do not imply independent certification of H or G. We make no claim of priority for the construction, the single-bond limit direction, its regular variation, the thermal exponents, or the representation of the primary at separated points.

Critical uniqueness follows from [Aizenman, Duminil-Copin and Sidoravicius](https://arxiv.org/abs/1311.1937) by monotone comparison of the plus and minus states. We use finite-volume ferromagnetic inequalities, convexity, and the stated H and G inputs. The steps comparing finite and infinite pressure use the joint exponential moment convergence, the uniform cell bound and the bounded conditional density across fixed relative gaps. We use no Monte Carlo or bootstrap inputs.

## Checks

Run the standalone [finite checks](checks.py) in either mode.

~~~text
python -I -B checks.py
python -I -B -OO checks.py
~~~

The [research record](log.md) contains the output and scope of the tests. The [local review](review.md) covers the normalization change, mathematical checks and limitations. The program does not establish any preprint assertion or asymptotic theorem.

## Research record

[Work log](log.md) · [Redacted trajectory](trace/README.md) · [Dated excerpts](trace/events.jsonl)
