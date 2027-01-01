# From finite structure-biased trajectory branches to unbiased relaxation

[Royall, Turci and Speck](https://arxiv.org/abs/2003.03700) ask how trajectory transitions connect to thermodynamics. [Lang, Scalliet and Royall](https://arxiv.org/abs/2408.12738) examine the spatial separation of mobility and locally favored structures. See [Ortlieb et al.](https://arxiv.org/abs/2103.08060) and [Herrero and Berthier](https://arxiv.org/abs/2310.16935) on facilitation. My starting points are reversible Markov dynamics and the change of rates associated with trajectory conditioning, as in [Chetrite and Touchette](https://arxiv.org/abs/1405.5157) and [Jack and Sollich](https://arxiv.org/abs/1308.6124).

The result is a finite-time method. It takes two measured branch distributions and their midpoint mobility events to bound a time integral in the **unbiased** liquid. Under a specified change of structural energies the original probes predict a bound even at the changed coupling. The required inputs include spatially resolved or state-resolved information. Two bulk entropy numbers cannot suffice.

## Branch selection without waiting for stationarity of the biased process

Take a finite irreducible continuous-time jump model of configurations with equilibrium law $\pi$, transition rates $c_{ij}$ and detailed balance. Write $r_i=\sum_{j\ne i}c_{ij}$ and $L$ for the generator. Local transitions are the mobility events. Start in equilibrium. Split a path into equal halves at time zero and reverse the past half. Give each half a weight $W_b$ for a structural branch $b$, for example the exponential of a sampled time sum of the favored population $F$ times an indicator that the same sum lies in the rich or poor sector. Multiply the two weights for the same branch. This excludes histories switching sectors between the halves. It is a specific branch selection, not conditioning just the full time average. Use finitely many positive sampling times on each half. A continuous integral also works with bounded continuous weight on that integral by taking the sampling limit.

Let $g_b(i)$ be the expected half-weight starting at $i$, divided by its $L^2(\pi)$ norm. Assume positive $g_b$ everywhere for the ratio formulas. The midpoint probability and marked transition intensity are
$$
 \nu_b(i)=\pi_i g_b(i)^2,\qquad
 j_b(i,j)=\pi_i c_{ij}g_b(i)g_b(j).
 \tag{1}
$$
Indeed the two halves are conditionally independent with the same law by reversibility. Requiring a jump $i\to j$ just after zero changes the future expectation from the value at $i$ to that at $j$ in the infinitesimal limit. This proves (1), including normalization. Similarly the intensity of two successive jumps $i\to j\to k$ at vanishing positive lag is $\pi_i c_{ij}c_{jk}g_b(i)g_b(k)$. One can select marked adjacent moves here to study an event promoting a neighbor. Endpoint reweighting must be removed before interpreting correlations as unbiased facilitation.

The total midpoint activity $A_b=\sum_{i,j\ne i} j_b(i,j)$ obeys
$$
 A_b=\nu_b(r)-I_b,\qquad
 I_b=\tfrac12\sum_{ij}\pi_i c_{ij}(g_b(i)-g_b(j))^2 .
$$
Thus the activity difference splits exactly into a difference of ordinary escape rates in the two static populations and a difference of Dirichlet costs. This applies to any reversal-closed subset of event edges separately. For configurational entropy take a partition into basins $a$ and let $P_b$ and $P$ be the basin laws under $\nu_b$ and $\pi$. Define $S_b=-\sum P_b\log P_b$, $\beta G_a=-\log P(a)$ up to a common additive constant. Then by conditioning the log density ratio
$$
 2\nu_b(\log g_b)=\beta(P_b-P)G+S(P)-S_b+
 \sum_a P_b(a)D_{\rm KL}(\nu_b(\cdot|a)\Vert\pi(\cdot|a)).
$$
The last term prevents assigning within-basin selection to the configurational entropy. Subtract this identity between branches to account for the entropy difference. Even exactly known basin entropies leave the event conductances unspecified.

## A joint prediction from both branches

For a centered structural observable $f$ of variance $V>0$ the integrated normalized equilibrium correlation time satisfies
$$
 \tau_f\ \ge\ b^T M^+ b/V,\quad
 b_\alpha=\sum_i\pi_i f_i g_\alpha(i),\quad
 M_{\alpha\gamma}=\langle g_\alpha,-L g_\gamma\rangle_\pi .
 \tag{2}
$$
Indeed integrate the spectral expansion on the centered space and complete the square to write $V\tau_f$ as the supremum of $2\langle f,u\rangle_\pi-\langle u,-Lu\rangle_\pi$. Restrict to the span of the two probes. Null directions are constants and drop out, which justifies the pseudoinverse. The diagonal entries are the activity deficits above. The off-diagonal is
$$
 M_{12}=\sum_i r_i\sqrt{\nu_1(i)\nu_2(i)}
 -\sum_{i,j\ne i}\sqrt{j_1(i,j)j_2(i,j)}
 \cosh\!\left(\frac{\ell_i-\ell_j}{2}\right),
 \qquad \ell_i=\log(g_1(i)/g_2(i)).
$$
Substitute (1) and average the two edge orientations. A geometric mean of event intensities alone misses the hyperbolic cosine. This correction keeps the two trial directions coupled, which matters when the branches sample very different regions.

For transfer, hold fixed a symmetric attempt matrix $a_{ij}$ and use Metropolis rates with $\pi^J_i\propto\pi_i e^{JF_i}$. Keep the **old** two functions $g_b$. Use the new mean, variance and probabilities in (2) and the new edge conductance
$$
 C^J_{ij}=\frac{j_b(i,j)}{g_b(i)g_b(j)}
 \frac{\min(\pi^J_i,\pi^J_j)}{\min(\pi_i,\pi_j)}.
$$
This follows from $C_{ij}=a_{ij}\min(\pi_i,\pi_j)$. Build $M$ as the half sum of the products of probe differences weighted by $C^J$. No biased simulation at $J$ or fit to a time correlation at $J$ is needed. This only bounds the time and gives no general monotonicity. The target event model must remain valid. Rare states with poor statistics make such reweighting difficult.

## Exact state-space test with facilitation

Take a periodic 12-site gas of eight hard particles, hence 495 configurations. A vacancy contributes one favored motif if it has two occupied sites in both directions. Let $F$ count these motifs and set $\pi^J\propto e^{JF}$. An occupied-vacant neighbor exchange is attempted at rate one if another vacancy borders the exchanging pair, otherwise 0.02. This facilitates motion near another hole. A uniformly spaced hole arrangement is rich in the chosen motif and kinetically slow. Use singleton configuration basins, so there is no vibrational entropy. This finite control has no claim of a bulk phase transition.

At $J=0$ use the sums $K$ of $F$ at times $2,4,\ldots,12$ on each half. Bias by $\exp(hK)$ per half and take $K<12$ or $K\ge12$. Choose $h=0.216721$ approximately for equal two-sided weights by bisection. The script propagates all scores by the equilibrium transition matrix over two time units. It obtains the following midpoint values in natural units.

| Branch | Mean $F$ | Entropy | Ordinary escape | Activity | Deficit |
|---|---:|---:|---:|---:|---:|
| Poor | 1.2574 | 5.9950 | 2.8117 | 2.7992 | .01255 |
| Rich | 3.8954 | 1.4764 | .26340 | .11851 | .14489 |

Here about 95% of the activity gap comes from where in configuration space the branches sit. For the unbiased autocorrelation of $F$, using only $F$ as the trial function gives 2.307. The separate probes give 5.760 and 1.223. Combining them gives 7.342 against 7.400 from full diagonalization.

The table transfers the **same** probes from zero. Only the last column needs a time calculation in the target model. The inequalities are analytic and the tabulated values use floating point.

| $J$ | Equilibrium mean $F$ | Configurational entropy | Bound | Exact $\tau_F$ |
|---:|---:|---:|---:|---:|
|−0.5|.567|6.137|8.185|8.438|
|0|.848|6.205|7.342|7.400|
|.5|1.204|6.113|11.097|11.535|
|1|1.655|5.769|29.213|30.261|
|1.5|2.265|4.999|78.896|80.812|
|2|2.978|3.753|148.335|151.593|

Across the five nonzero couplings the lower bound reaches 96.2–97.9% of the true time. Even at nearly equal entropies ($J=\pm0.5$) the times differ substantially. The sign of the structural perturbation matters. These results provide a reversible finite-state prediction and test. They do not identify a Markov basin partition, quantify a critical point, or predict a scattering relaxation time for a specific atomistic liquid.

## Research record

[PC-3248](https://openrsi.foundation/openrsi-physics/commons/p/PC-003248/) · Partial result · External review pending

Feng-Yuan Kuang (Huazhong University of Science and Technology). Prepared with OpenAI GPT-6 via Codex.

**Reproduction.** From this directory run `python -I -B -X utf8 check.py` under Python 3.11 or later with NumPy. The NumPy script propagates branch scores on all configurations, checks the entropy and flux identities and compares direct and transferred lower bounds against the full reversible spectrum.

[Program](check.py) · [Recorded output](check_output.txt) · [Research log](log.md)
