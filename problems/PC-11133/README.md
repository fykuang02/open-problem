# PC-11133 · A finite trigger for seeded growth and a phase-uniform bound on the halo

[Problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-011133/) · Partial model result · [Research record](log.md) · [Program](check.py) · [Output](check_output.txt)

I study a specified contact model in which each absorbed site reduces the bath level spacing and the coupling to the original seed decays with distance. A $3\times3$ seed in the separable quasiperiodic potential of [Hur et al., p. 3](https://arxiv.org/pdf/2508.20699) absorbs **at most 47 additional sites for every choice of the two phases** at the parameters below. With independent uniform site disorder of the same variance, at least one axial fourth layer is reached by time $35.55/\Gamma_0$ with probability **greater than 0.6342**. There is a finite trigger for indefinite growth. Once triggered, the inner and outer radii both grow as $\log(\Gamma_0 t)/(2\log 1.006)+O(1)$.

These are theorems about an effective model. The rates and threshold have not been measured or derived for the isolated gas. In particular, the contrast could result from the geometry of detuning barriers **even when spontaneous rare thermal seeds play no role**. An engineered-seed comparison alone would therefore need additional controls.

## 1. Model and hypotheses

Measure energies in units of the width of a centered uniform random potential. Compare the following exterior site values $V_{xy}$:

* Independent uniform draws on $[-1/2,1/2]$.
* The ideal quasiperiodic pattern
$$
 V_{xy}=\frac{\cos(2\pi\beta_x x+\phi_x)+\cos(2\pi\beta_y y+\phi_y)}{2\sqrt3},
 \qquad(\beta_x,\beta_y)=(0.721,0.693).
$$
* A second independent control with the same one-site law as the phase-randomized quasiperiodic pattern, drawing both phases anew at every site.

All have variance $1/12$ under independent uniform phases or independent site sampling. This corresponds to $W_r=\sqrt3 W_q/2$ in the ideal site formulas of Hur et al. It does not equate the measured, optically blurred distribution widths. Only short blocks of the two frequencies are used in the halo proof. The decimal frequencies need not be irrational.

The sites in $S=\{0,1,2\}^2$ start active with $V=0$. A site can activate through a nearest-neighbor contact with an active site. There is no other nucleation. Let $k$ be the number added to $S$, $r$ the target's Manhattan distance to $S$, and $d=|V_i-V_j|$. Use

$$
 A=1.006,\qquad
 \Gamma(r,d)=\frac{\Gamma_0 A^{-2(r-1)}}{1+100d^2},\qquad
 \delta(k)=\frac{\Gamma_0}{9A^k},\qquad
 \Gamma(r,d)\ge\delta(k) . \tag{1}
$$

The inequality enables an edge, with $\hbar=1$. The deterministic delay from first enablement to arrival is $1/\Gamma(r,d)$. Multiple contacts run concurrently. The first arrival activates the site irreversibly. This models a local relaxation time, with no assumptions about number transport after activation. For a stochastic variant one can use independent exponential edge clocks of rate $\Gamma$. The eventual closure and halo proofs are unchanged. The finite-time numbers below use deterministic delays.

The physical ingredients are a Lorentzian spectral factor, an exponentially attenuated matrix element and an effective entropy gain $\log A$ per absorbed site. Comparing the linewidth with the bath spacing is motivated by the [ergodic-grain picture](https://arxiv.org/abs/1608.01815). I impose the sharp inequality, the small effective entropy gain, and the use of **neighboring site differences** in the rate. These are testable assumptions. In particular the entropy gain is far smaller than $\log 2$. The choice permits an explicit separation of the two outcomes and is not a fit to an imbalance curve.

Because the threshold decreases with $k$, every enabled edge to an inactive site stays enabled until the site activates. Consequently the eventual closure can be computed by adding any eligible neighbor until none remains, using no delays. Every such finite sequence occurs at least as a subset of the eventual physical activation set by induction. Conversely every arrival uses an eligible contact. This explains why the program can use the smallest threshold cost first.

## 2. Why quasiperiodic growth stops despite feedback

While $k\le47$, even dropping all radial attenuation in (1) would require

$$
 d\le d_*=\sqrt{9A^{47}-1}/10=0.330484\ldots .
$$

Consider external horizontal bonds from coordinate $i$ to $i+1$, with both endpoints outside the seed. In every row the same detuning occurs:

$$
 d_i=\frac{|\sin(\pi\beta_x)|}{\sqrt3}
 \left|\sin(2\pi\beta_x i+\pi\beta_x+\phi_x)\right|.
$$

The vertical cuts satisfy the corresponding formula with $\beta_y$. A forbidden bond therefore blocks **an entire line** wherever unmodified. For an axis with frequency $\beta$, a collection of bond indices $I$ can all pass only if $\{2\beta i\bmod 1:i\in I\}$ fits inside a circular arc of length $2\arcsin(\sqrt3 d_*/|\sin\pi\beta|)/\pi$. This is less than 0.54 horizontally and 0.50 vertically. The [rational checks](check.py) verify the strict inequalities with a lower Taylor bound on sine.

Allow all contacts directly out of the seed for free. The first unmodified cut to its left has index $-2$ and to its right index 3. Write $j,l$ for the consecutive passable cuts extending outwards from these positions. The minimum covering length for a set of indices is one minus the largest circular gap.

| Indices required to pass | Horizontal covering length | Vertical covering length |
|---|---:|---:|
| Three consecutive | 0.558 | 0.614 |
| $-2,3,4$ | 0.558 | 0.386 |
| $-3,-2,3$ | 0.558 | 0.386 |
| $-3,-2,3,4$ | 0.652 | 0.684 |

Neither $j$ nor $l$ can exceed two. In the horizontal direction $j+l\le2$, and in the vertical direction $j+l\le3$. The first blocked cuts on the four sides enclose at most $(3+2+2)(3+2+3)=56$ sites. They lie outside the modified bonds and have no detour. If a 48th addition were possible, all contacts through that step would satisfy the necessary bound $d\le d_*$. Only $56-9=47$ additions fit inside. This contradiction closes the feedback argument. The halo extends at most three sites beyond a seed face in **either coordinate**, irrespective of the elapsed time.

Two sensitivities follow immediately.

1. The same proof tolerates absolute perturbations to each exterior site value of at most $0.0005$, with the gate unchanged. At the specified arc boundaries the unperturbed detunings exceed $0.332$, and the pair difference changes by at most $0.001$.
2. If every forbidden directed contact can leak with conditional hazard at most $\gamma$, the probability of a first escape by time $t$ is at most $\min(1,30\gamma t)$. The enclosing rectangle has at most 30 outward bonds and its interior cannot supply a 48th addition. This controls only leakage across nearest-neighbor edges. Long jumps over the boundary require separate estimates.

## 3. A finite trigger and the asymptotic clock

Let $d_{\max}$ bound all site differences, including seed contacts. Define

$$
 q=\left\lceil\log_A[(1+100d_{\max}^2)/9]\right\rceil,
 \quad V(r)=12r+2r(r-1),\quad K=q+2(r_*-1),
$$

where $V(r)$ counts the sites outside the seed within Manhattan radius $r$. Choose $r_*\ge1$ so $V(r_*)\ge q+2r_*$. For uniform disorder $d_{\max}=1$ gives $q=405$, $r_*=13$, $K=429$. For either cosine law $d_{\max}=2/\sqrt3$ gives $q=452$, $r_*=14$, $K=478$.

**Reaching $K$ additional sites anywhere suffices and is necessary for unbounded growth on the infinite lattice.** Once $k\ge K$, every contact into layers up to $r_*$ passes (1), so all those layers fill. The count $V(r_*)$ then enables every contact into layer $r_*+1$. This repeats because the increments of $V$ exceed two. Necessity is immediate. In particular a finite crop reaching the trigger certifies unbounded growth for any admissible exterior completion by monotonicity. A crop ending below the trigger cannot certify failure if growth was clipped by its boundary.

For deterministic clocks, reaching any point in layer $r$ takes at least $A^{2(r-1)}/\Gamma_0$ since the last contact alone takes that long. After the finite trigger time $t_*$ the entire diamond through $r\ge r_*$ is filled by

$$
 t_*+\frac{1+100d_{\max}^2}{\Gamma_0}
 \sum_{j=1}^r A^{2(j-1)} .
$$

Indeed the previous layer supplies an inward neighbor to each site, and all contacts of the next layer can operate in parallel. Inverting gives the logarithmic law claimed above for both the largest reached radius and the largest completely filled radius. The coefficient is $83.58\ldots$ in lattice units. This large value warns against fitting an asymptotic logarithm on a $24\times24$ array. The geometric sum is nearly linear at radii much smaller than this coefficient. With radial attenuation removed entirely and the same spacing rule, the post-trigger radii would instead be bounded above and below by positive multiples of time.

In either independent ensemble the event that all exterior sites through $r_*$ are in $[-0.139,0.139]$ has positive probability. Their differences are at most 0.278. Filling in complete layers satisfies (1) since $1+100(0.278)^2<9$ and $V(r-1)\ge2(r-1)$. This suffices to trigger indefinite growth. Conversely the event that all twelve first neighbors have absolute value above $\sqrt8/10$ also has positive probability and prevents the first addition. Thus even a fixed background law need not have a unique fate from one finite seed.

## 4. A finite-time test on the experimental scale

Consider twelve disjoint straight outward paths, three from each seed face. If the four potential steps along a path are all at most 0.278, the first four contacts pass (1). Indeed at the $r$th step $k\ge r-1$, and $[1+100(0.278)^2]A^3<9$. The total delay is below $35.55/\Gamma_0$. Under independent uniform disorder partition each site interval into 500 equiprobable bins. Start with indices 111 through 388, counting from zero. Thereafter allow index changes of at most 138. Even worst-case positions in the bins meet the detuning limit.

The integer recurrence adding all allowed predecessor counts gives $5\,024\,550\,720$ words out of $500^4$. Independence of the twelve paths yields a lower bound
$$
 1-(1-5\,024\,550\,720/500^4)^{12}=0.63421298\ldots
$$
for reaching at least one of the twelve fourth sites. This is **not** a bound on full thermalization. The quasiperiodic prediction for the same event is zero in the sharp model.

A separate exploratory closure computation uses the square $[-10,13]^2$, seed $[0,2]^2$, and 1,024 realizations per law. The [saved run](check_output.txt) gives the following counts. The simulation uses the ideal patterns and gate exactly as specified up to floating-point evaluation.

| Exterior disorder | Added-site range | Reached finite trigger | Filled crop |
|---|---:|---:|---:|
| Independent uniform | 1–567 | 1,002 | 1,002 |
| Independent cosine draws | 2–567 | 1,013 | 1,013 |
| Separable cosine | 6–27 | 0 | 0 |

The frequencies in this table are illustrative, with no inference of an exact ensemble probability. The independent cosine control keeps the one-site marginal but changes the spatial correlations. No fitted critical disorder enters the calculation.

## 5. Relation to the experiment

[Hur et al.](https://arxiv.org/pdf/2508.20699) report size trends in imbalance. [Léonard et al.](https://arxiv.org/abs/2012.15270) used a one-dimensional inclusion. [Crowley and Chandran](https://arxiv.org/pdf/2204.09688) studied failed avalanches in a grain model, and [Štrkalj et al.](https://arxiv.org/abs/2204.05198) discuss deterministic lines supporting transport in quasiperiodic backgrounds. The new calculation here isolates a different geometric effect, straight **blocking** cuts in the separable pattern, and gives a quantitative competition between their finite enclosure and a falling level spacing.

A site-resolved test could compare a weak patch and no patch under the same disorder, condition on local charge relaxation and check the actual detuning map for bypasses. Measure the first arrival on the twelve outward rays separately from the fraction of the entire diamond relaxed. Use independent on-site phase draws as a control. Track local entropy or multipoint memory in addition to imbalance, since a density signal alone need not imply thermalization. The [quasiperiodic chain study](https://arxiv.org/abs/2607.21708) also found that diagnostics can disagree.

The proof does not infer the rates from a Bose–Hubbard Hamiltonian. Particle conservation, interaction-assisted hops, optical smoothing, changes to the bath spectral function, coherent multiparticle resonances and unseeded thermal regions can invalidate (1). The deterministic front is a contact response, without a proof of ETH behind it. Neither the actual growth law nor the fate of a real two-dimensional MBL candidate is decided here.
