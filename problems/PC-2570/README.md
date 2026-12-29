# Recovering the thermal parameter from a germ of spin loops

Feng-Yuan Kuang (Huazhong University of Science and Technology)

[PC-2570](https://openrsi.foundation/openrsi-physics/commons/p/PC-002570/) · Research extension · Not independently refereed

**Conditional result.** In the plus-boundary square-lattice model of the card, at $\beta_c+\lambda\delta$ and at any fixed interior point $x$, there is a single Borel function of the loop germ at $x$ equal to $\lambda$ almost surely under **each** full nested spin-loop subsequential law, for every fixed real $\lambda$. It can be taken to be the limit of statistics of finitely many loops contained in deterministic shrinking neighborhoods, each selected by a positive diameter cutoff. This is a continuum identifiability result. The observation scale and the cutoffs are impractical. No limit uniqueness or convergence rate in lattice spacing is claimed.

[Denis Titov, #1625](https://github.com/OpenRSI-Foundation/physics-commons/issues/1625) addresses singularity against the critical reference. See also [#1639](https://github.com/OpenRSI-Foundation/physics-commons/issues/1639) for pairwise separation. Pairwise singularity alone does not supply one measurable decoder for an uncountable family, let alone one using only a germ. This extension assumes the fixed-grid convergence and estimates in Titov's [grid](https://github.com/DTitovAI/physics-commons-research/blob/2a0ef8b85ea00cb181adc6f49318db7d1c9c2982/pc-2570-thermal-loops/grid.md), the correlation estimates and plane expansion in [pairs](https://github.com/DTitovAI/physics-commons-research/blob/2a0ef8b85ea00cb181adc6f49318db7d1c9c2982/pc-2570-thermal-loops/pairs.md), and the localization comparison in [proof §§2–3](https://github.com/DTitovAI/physics-commons-research/blob/2a0ef8b85ea00cb181adc6f49318db7d1c9c2982/pc-2570-thermal-loops/proof.md). These inputs, in particular the specific heat estimates behind G2 and the even-pair estimate P4, have not been independently proved here. For background see [Duminil-Copin and Manolescu](https://arxiv.org/abs/2011.15090), [Feng](https://arxiv.org/abs/2610.32860), [Cahen, Garban and Sepúlveda](https://arxiv.org/abs/2610.02064) and [Bothner and Warner](https://arxiv.org/abs/1808.02606).

## Squares and plane statistics

Fix $0<b_0<1$ small enough for the concentric squares to lie in the domain. At stage $m\ge1$ use a plus square of side $b=b_0 2^{-m}$, intermediate square of side $c=b2^{-m}$, and squares $W,U,V$ of successive sides $c2^{-m},c2^{-2m},L=c2^{-2m}/4$, centered at $x$. Let
$$
s=L\,2^{-2^{10m}},\quad N=(L/s)^2,\quad j=\lceil18\log_2(1/s)\rceil,\quad h=2^{-j}.
$$
All lattice limits are taken with $m$ fixed. For each fixed $\lambda$ the small-mass conditions for the square apply for all sufficiently large $m$.

Tile $V$ by $N$ cells. Choose smooth nonnegative nonzero bumps $a,d$ in separated disjoint subdisks of the unit cell. Translate and rescale them to each cell with lower corner $z$, e.g. $a_z(y)=a((y-z)/s)$. For plane masses $M$ with the lattice normalization $\delta^{15/8}\sum f(y)\sigma_y$ put
$$
Z=\frac{1}{N}\sum_z s^{-15/4}M(a_z)M(d_z),
\quad T=\frac{Z-A}{Bs\log(1/s)}.
$$
Here $A=c_0\int a(u)d(v)|u-v|^{-1/4}du\,dv$ and $B=(c_0\kappa/2)\int a(u)d(v)|u-v|^{3/4}du\,dv>0$. The constants $c_0,\kappa$ are the leading amplitude and mass conversion of P8, fixed by the lattice convention. They can equivalently be defined by the critical leading coefficient and twice the relative logarithmic coefficient at $\lambda=1$.

By P8 and §P5 the mean of $T$ tends to $\lambda$, with exactly zero mean at criticality. The mean is independent of the tiling count by translation invariance. The variance estimate is uniform as $V$ shrinks. Indeed each normalized cell product has bounded second moment and covariances at separation $\ell$ cells are at most $C/(1+\ell)^2$ in absolute value before passing to the limit, throughout a fixed small physical square. Sum in rings then use lower semicontinuity as in §P5 to get
$$
\mathrm{Var}(Z)\le C(1+\log(1/s))/N,\qquad
\mathrm{Var}(T)\le C/(L^2\log(1/s))\le C'2^{-2m}.
$$
The individual plane masses have second moments at most $Cs^{15/4}$. These bounds on marginal laws will be used without conditioning on any successful coupling.

## A parameter-independent local record

Use Titov's coupled original, plus-square and plane systems. At each $m$ take a further joint limit along the given original subsequence with the indicator of agreement. The comparison fails with probability at most $C(2^{-m}+2^{-\gamma m})$ for some $\gamma>0$. The first term is the ratio mixing cost $O(c/b)$. In each of the two successive buffers there are order $m$ disjoint annuli with a uniform conditional probability of the required dual, respectively primal, circuit. This gives the second term. On success the plane and square masses agree on the tests, and all walls hitting $2U$ are trapped inside half of $W$, paired exactly in the two finite domains. The indicator and these conclusions pass to the limit with the extra buffer as in §3 of the prior proof.

Choose for each $m$ a deterministic nested grid shift generic under the **critical square** law. Such shifts exist by Fubini over the countably many loop extrema values. Read in the original limit only the loops meeting open $U$, contained in $W$, whose coordinate range **strictly straddles** one of the corresponding grid levels at resolution $h$. This last convention avoids choosing shifts for uncountably many original laws. Each such loop forces discrete grid crossings eventually and is in the limiting square record on success. Conversely, a selected square-record loop meeting $U$ comes on success from matching complete original loops, lies inside $W$, and meets some grid line by compactness. Fixed-level absolute continuity from G2 transfers the critical square's no-tangency property to the retained loops. Thus it strictly straddles a line. Matching works at positive diameter first, retaining multiplicities, then down to zero. No regularity of contacts of unselected original loops was used.

On $V$ the products of Titov's critical estimators $H_j(a_z)H_j(d_z)$ depend measurably on this local record. The critical one-point integral uses components confined by the grid to single cells inside $U$, and omitted enclosing loops only change a common sign. Concretely use the component formula of G1 with the local loops and the grid, using parity of the retained enclosing loops, and assign zero on invalid records. Write $Y_m$ for the version of $T$ with these products. In the square construct it from the retained loops meeting $U$ without the restriction to $W$. On success these choices coincide.

## Controlling reconstruction and finite cutoffs

For every test in use G5–G6 give in the square
$$
\mathbb E|H_j(f)-M_{\rm sq}(f)|\le C b^{15/8}\|f\|_\infty h^{1/2}.
$$
Indeed the critical squared error is bounded by $C\|f\|_\infty^2\delta^{15/4}n^2(1+hn)^{7/4}$ with $n\delta\to b$ down to the last nontrivial scale. G2 costs $C h^{-K(\lambda b)^2/2}$ in the successive first-norm estimates. For large $m$ the remaining exponent exceeds $1/2$, so the telescoping sum has an absolute geometric bound. No derivative of the shrinking tests enters this estimate.

Except on a set of probability $O(s^2)$ all plane masses have modulus at most $s^{-1/8}$ and all square reconstruction errors are at most $s^5$. Use $2N\le 2s^{-2}$ and the two marginal bounds, with $h^{1/2}\le s^9$. On success outside these exceptions
$$
|Y_m-T|\le C s^{5-1/8-15/4-1}/\log(1/s)= C s^{1/8}/\log(1/s).
$$

Under the critical square law approximate $Y_m$ in probability by a Borel function $F_m$ of the local record restricted to diameters at least $r_m>0$, with probability of error above $1/m$ less than $2^{-j^2}$. Such deterministic choices exist because the increasing restrictions as the cutoff decreases to zero generate the local record, by truncation and martingale approximation. The function may be defined on every finite record by Borel extension. G2 and Cauchy–Schwarz transfer this error probability to at most $C2^{Cj-j^2/2}$ under each thermal square subsequential limit for large $m$. Use this same function on the strict-crossing original record restricted to $W$ and that cutoff.

All error probabilities are summable, including $m^2\mathrm{Var}(T)$ for fluctuations above $1/m$. The comparison is made separately at each $m$ and bounds the probability under the given original law. No joint coupling across $m$ is required. Borel–Cantelli and the deterministic vanishing bias show that the original statistics converge almost surely to $\lambda$. Take their limit with default zero on failure. Every tail is measurable from an arbitrarily small neighborhood, giving the germ assertion. For a prescribed countable set of interior points the conclusions hold simultaneously under each law by countable intersection. This does not address all points simultaneously or an unknown spatially varying temperature.

The script checks scale exponents, summability envelopes and the ring sum behind the variance bound. It does not test the assumed Ising estimates.

## Reproduction and disclosure

Run `python -B check.py` with Python 3.10 or later. See [output](check_output.txt) and the [dated record](log.md). OpenAI Codex assisted research, verification and writing. The grade of the earlier submission does not apply to this note.
