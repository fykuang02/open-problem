# Cooling-rate dependence strengthens after freeze-out in colloidal monolayers

**PC-15717, partial result from the original ramps.** The rate dependence of defect spacing strengthens substantially after freeze-out. The eight-rate log slope is 0.0602 at freeze-out, 0.0615 near the equilibrium crystal boundary and 0.1403 late in the ramp. The domain-area proxy gives a similar trend. Most of the net change in slope occurs on the cold side of the crystal boundary. The observed growth also fails a test for any single power of length growing at a rate set by the instantaneous coupling alone.

## Comparing the same part of the cooling ramp

I reanalyzed Fig. 4 in [Deutschländer et al., arXiv:1503.08698v1](https://arxiv.org/pdf/1503.08698), pp. 4–7, the preprint of the [2015 PNAS study](https://doi.org/10.1073/pnas.1500763112). The experiment uses a dipolar monolayer and linear ramps of inverse temperature $\Gamma$. I use the rounded labels of Fig. 4 for $r=\dot\Gamma$ in inverse seconds, the non-sixfold fraction $\rho$, and the plotted mean area $A$ in units of squared mean spacing. The length proxies are $L_d=\rho^{-1/2}$ and $L_A=\sqrt A$. A defect in a wall counts in $\rho$ even when it is not an isolated disclination.

Each freeze-out value comes from the large colored marker for that rate. To compare at common $\Gamma$, I average each plotted observable at eleven equally spaced arguments from $\Gamma-0.5$ to $\Gamma+0.5$, interpolating the vector polyline before converting to length. The original curves are already binned ($\Delta\Gamma=0.4$). I use 96 as a common late slice, also checking 94 and 97. The experiment has differing endpoints around 100. The images in Fig. 6 include unequal subsequent waiting times and would confound the comparison.

| $r$ | freeze $\Gamma$ | $L_d$ freeze | $L_d$ at 96 | $L_A$ freeze | $L_A$ at 96 |
|---:|---:|---:|---:|---:|---:|
| 0.033 | 30.28 | 1.564 | 2.084 | 1.629 | 2.245 |
| 0.020 | 41.37 | 1.625 | 2.179 | 1.655 | 2.520 |
| 0.011 | 50.43 | 1.711 | 2.330 | 1.764 | 2.623 |
| 0.0060 | 55.89 | 1.824 | 2.511 | 1.909 | 2.972 |
| 0.0023 | 61.31 | 1.914 | 2.948 | 2.044 | 3.406 |
| 0.0011 | 63.58 | 1.973 | 3.404 | 2.092 | 4.022* |
| 0.00037 | 65.45 | 2.089 | 3.624 | 2.250 | 4.459* |
| 0.000042 | 66.76 | 2.355 | 5.283 | 2.574 | 5.652* |

**Domain caveats.** The PDF preserves the vector lines above the displayed area limit of about 13.9. Stars mark the three late values recovered from that clipped geometry. They are conditional on the paths continuing to represent the measurements. All defect values and the five fastest rows at 96 are in frame. The domain markers here give different values from the paper's separate freeze-out analysis in Fig. 7, which excludes edge-touching domains. For example the slowest marker gives 2.574 while the text gives 2.30. I keep the Fig. 4 observable throughout. An average area of connected orientational domains is a proxy for grain size, with possible effects of the field of view and classification threshold.

## Where the rate dependence develops

Let $x_i=-\ln r_i$ using numerical rates in the stated units, $b_i=(x_i-\bar x)/\sum_j(x_j-\bar x)^2$ and $\beta(L)=\sum_i b_i\ln L_i$. This is a descriptive log regression slope over the observed rates. It does not presume KTHNY scaling is a power law. Using the same rates at each slice gives the exact decomposition

$$
\beta(L_{96})=\beta(L_{\rm freeze})
+\beta(L_{70.3}/L_{\rm freeze})
+\beta(L_{96}/L_{70.3}).
$$

| Slice | Defects, eight | Domains, eight (full paths) | Domains, fastest five |
|---|---:|---:|---:|
| freeze-out | 0.06023 | 0.06983 | 0.09133 |
| 67.3 | 0.04305 | 0.04823 | 0.05148 |
| 70.3 | 0.06147 | 0.06586 | 0.06982 |
| 80 | 0.11425 | 0.11005 | 0.09379 |
| 94 | 0.13831 | 0.13906 | 0.15107 |
| 96 | 0.14034 | 0.14086 | 0.15250 |
| 97 | 0.13753 | 0.13924 | 0.16789 |

The two equilibrium landmarks are the isotropic–hexatic boundary at about 67.3 and hexatic–crystal boundary at about 70.3. Their use as time markers does not assume the nonequilibrium ramp visits an equilibrated hexatic. The near equality of the defect slopes at freeze-out and 70.3 hides an initial decrease followed by recovery. From 70.3 to 96 the slope increases by 0.07887. Even replacing all three starred areas by 13.9 gives a domain slope of 0.08041, a lower bound **if** they exceed that threshold, since each corresponding $b_i$ is positive.

With fixed rate labels and independent relative errors up to 5% on every length, the change in slope between two slices can shift by at most $\ln(1.05/0.95)\sum_i |b_i|=0.039832$ for eight rates. Thus the defect increase of 0.08011 is robust at this tolerance. This is a deterministic sensitivity exercise. The actual experimental errors may be correlated or larger.

## A constraint on post-transition kinetics

Suppose, over one common late interval $[g,h]$, that some $m>0$ and rate-independent function $H$ obey $dL^m/dt=H(\Gamma)$. The starting length can depend arbitrarily on the preparation. Integrating along each ramp requires

$$
Q_i(m)=r_i[L_i(h)^m-L_i(g)^m]=\int_g^h H(u)\,du
$$

to be the same for every rate. Even the $m=2$ example gives a largest-to-smallest ratio of 42.3 for defects over 70.3 to 96.

One comparison at $m=7$ suffices to test **all** positive powers. Let each measured length vary independently by a fraction $\epsilon$ and each rate by 5%. Use the fastest and slowest of a selected triple at their **upper** increments, increasing rate and final length and decreasing initial length. Use the middle at its **lower** increment with the reverse choices. The script verifies that the resulting initial and final lengths both increase strictly in the order fast, middle, slow, and each interval has positive length.

| Proxy and interval | Rates in triple | $\epsilon$ | Fast upper | Middle lower | Slow upper |
|---|---|---:|---:|---:|---:|
| Defects, 80–96 | 0.0060, 0.0011, 0.00037 | 0.025 | 3.36042 | 3.60152 | 3.26021 |
| Domains, 70.3–96, full paths | 0.033, 0.0011, 0.000042 | 0.045 | 11.62771 | 12.25123 | 10.98773 |

To prove the extension in $m$, write $Q=rm\int_a^b u^{m-1}du$. For two intervals ordered in both endpoints, the ratio of the right interval's $Q$ to the left one's increases with $m$. The log derivative of that ratio is the difference of weighted means of $\ln u$ with density proportional to $u^{m-1}$ on the respective intervals. Moving both endpoints right increases this mean, by deleting low values and adding high ones, or by disjoint ordering. Therefore for $m\ge7$ the middle lower bound stays above the fast upper bound. For $0<m\le7$ it stays above the slow upper bound. Equality is impossible throughout. The triples and tolerances were chosen after exploring the curves. The result is conditional on the stated boxes containing the instantaneous lengths represented by these local averages.

This rules out a simple family of additive growth laws within those tolerances. The measurements leave room for history, changing defect composition, or a more general dependence on length. [Valizadeh et al.](https://arxiv.org/pdf/2411.13433), Fig. 3 and discussion, study growth after very rapid quenches. Their time protocol differs from these linear ramps. This analysis localizes the observed amplification in the ramp and cannot by itself distinguish critical from ordinary coarsening, establish a microscopic mechanism, or measure an asymptotic final-grain exponent.

## Reproduction

Run `python -B -I -X utf8 check.py` with standard Python 3. Add the [preprint PDF](https://arxiv.org/pdf/1503.08698) as a path argument to regenerate the embedded measurements and check the clipping flags. The script verifies the file digest, reads Fig. 4 objects 253 and 254, and calibrates the drawing coordinates against horizontal ticks 30 and 90 and vertical tick pairs 0 to 0.4 and 2 to 12. The freeze markers are radius-80 circles in these coordinates. The repeated digits in the numerical output support replication only.
