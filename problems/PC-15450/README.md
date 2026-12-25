# When a preassigned sequence of exteriors can force every spin pattern

**[PC-15450](https://openrsi.foundation/openrsi-physics/commons/p/PC-015450/) · Partial result on the boundary quantifiers.**

In the question, independence from the couplings is imposed on a **sequence** of configurations and exhausting intervals. Suppose the exterior may vary with the interval and the two endpoints need only tend to opposite infinities. Under these quantifiers the asserted almost-sure convergence fails at **every** fixed $0<\beta<\infty$ for every $1<\alpha\le2$. This also happens at high temperature. The effect is sensitive to how often an exterior can be changed at a given distance.

The [original report, pp. 3–4](https://digicoll.lib.berkeley.edu/nanna/record/85923/files/374.pdf?registerDownload=1&version=1&withMetadata=0&withWatermark=0#page=4) describes a boundary configuration and compares it to another one. A single frozen configuration restricted at all volumes, or the usual centered boxes, excludes the construction below. **The conventional low-temperature question under those restrictions remains open here.** The distinction matters in view of the discussion of high-temperature weak uniqueness and coupling-dependent states in [Pei, ch. 12, especially Warning 12.16](https://peabrane.github.io/files/pei-2026-dancing-with-frustration.pdf#page=167). No exotic limiting configuration will be asserted to satisfy the Gibbs equations.

## Claim

There is a single deterministic exhaustion and deterministic list of exterior signs with the following properties.

* Each successive interval acquires exactly one site. At most one spin changes on the common exterior per step.
* At each fixed $\alpha,\beta$ as above, almost surely, for **every** finite $F\subset\mathbb Z$ and pattern $s\in\{-1,1\}^F$ the limsup of its finite-volume Gibbs probability is one. In particular, every point mass on an infinite configuration occurs as a subsequential local limit, by diagonal selection.

The sequence itself never uses the realized couplings. Witnessing indices for a limsup may depend on them. The result concerns almost-sure convergence along that sequence, with the distinction between this mode of convergence and convergence in probability left intact.

Use Hamiltonian $-\sum J_{xy}\sigma_x\sigma_y$ including the incident exterior terms once. For each prescribed volume every needed exterior field converges almost surely by square summability. Intersect these full-probability events over the countable list of volumes and sites.

## A schedule

Start at $[-2,2]$. In stage $R\ge2$ hold the right endpoint at $R$ and vary signs on the exterior shell $S_R=\{R+1,\ldots,R^2\}$. All other exterior signs are plus. Visit all sign words on the shell, starting at all plus, in binary reflected Gray order (bit vector of $k$ XOR $\lfloor k/2\rfloor$, zero for plus). Each move adds one site on the left. The last word differs from all plus in one sign. Add one more site on the left while resetting that sign. Start the next stage by extending to the right by one, still with all plus. All stages are finite, so both endpoints escape. The exhaustion is extremely asymmetric.

## Finite-temperature estimate

Fix nonempty $F$ and $s$, and consider sufficiently large stages, with $F$ already interior. Assign shell sites cyclically to the $m=|F|$ sites of $F$ in increasing order. For the proof, look at the visited word whose sign at $y$ assigned to $i$ is $s_i\,\mathrm{sign}(J_{iy})$. Denote by $M_i$ the sum of $|J_{iy}|$ on the sites assigned to $i$.

Condition on the assigned bonds, the bonds internal to $F$, and **all bonds with both ends outside $F$**. This determines the witnessing interval and the Gibbs law $\nu$ on its sites outside $F$ with $F$ deleted and the selected exterior. After conditioning, all remaining bonds from $F$ to its complement are still independent centered Gaussians. In particular this remains true despite the random left endpoint. Write $U(a)=\sum_{i<j\in F}J_{ij}a_i a_j$ with the sum over unordered pairs in $F$. The weight ratio for $a\ne s$ versus $s$ is

$$
\frac{p(a)}{p(s)}=
\exp\left\{\beta[U(a)-U(s)]-2\beta\sum_{i:a_i\ne s_i} M_i\right\}
\frac{\nu(e^{\beta X_a})}{\nu(e^{\beta X_s})}.
$$

Here $X_a(\xi)$ sums the remaining bonds multiplied by $a_i$ and the corresponding complement spin, either in the cavity configuration $\xi$ or in the fixed exterior. For two arbitrary cavity samples $\xi,\xi'$, the conditional variance of $X_a(\xi)-X_s(\xi')$ is bounded by $8m\zeta(\alpha)$ since the coefficients have absolute value at most two. Convexity gives $1/\nu(e^{\beta X_s})\le\nu(e^{-\beta X_s})$. Multiplying by the numerator, integrating over two independent cavity samples and using the Gaussian exponential moment bounds the conditional mean of the last ratio by $e^{4\beta^2m\zeta(\alpha)}$. This estimate is uniform in the length and couplings of the cavity.

The internal factor has a finite Gaussian exponential moment independent of the assigned bonds. For $Z$ standard normal, $0\le\sigma\le1$, convexity on the unit interval gives

$$
\mathbb E e^{-2\beta\sigma |Z|}
\le 1-c_\beta\sigma \le e^{-c_\beta\sigma},
\qquad c_\beta=1-\mathbb E e^{-2\beta|Z|}>0.
$$

Apply this independently to the assigned bonds. Each changed site has sum of standard deviations at least $c_F\log R$ for sufficiently large $R$. Indeed $(y-i)^{-\alpha/2}\ge 1/(2y)$ there, and each site receives every $m$th term. Summing over competing patterns yields

$$
\mathbb E[1-p(s)]\le \sum_{a\ne s}\mathbb E[p(a)/p(s)]
\le K_{F,\alpha,\beta} R^{-\delta_{F,\beta}},\qquad \delta_{F,\beta}>0 .
$$

At $R=2^k$ the expected errors are summable. The selected probabilities therefore tend to one almost surely, without any independence assumption between stages. Countably many finite patterns suffice. Taking $F=\{0\}$ and both signs already rules out local convergence of the preassigned full sequence.

## How many prescriptions at one distance?

There is a sharp scale for the **direct exterior field**, which can be separated from the issue of interaction-mediated order. Consider any deterministic list of $n_R$ intervals containing $[-R,R]$ and deterministic exteriors. Each direct field at zero is centered Gaussian with variance at most $C_\alpha R^{1-\alpha}$. The probability that their maximum absolute value exceeds $u$ is bounded by

$$
2 n_R\exp(-u^2R^{\alpha-1}/(2C_\alpha)).
$$

Thus $\log n_R=o(R^{\alpha-1})$ forces this maximum to vanish almost surely by summability for each rational $u>0$. A bound $O(R^{\alpha-1})$ on $\log n_R$ gives an almost-sure eventual constant upper bound. For a single frozen exterior, direct fields vanish along arbitrary increasing intervals by convergence of the two fixed one-sided series.

For sharpness take $K=\lfloor R^{\alpha-1}\rfloor$ almost equally sized nonempty groups partitioning $(R,2R]$. Visit the $2^K$ group-sign words, keeping the right endpoint at $R$ as before. Group flips can be spread over individual steps, at a factor at most $R+1$ in stage length. Each group sum of the origin couplings is independent Gaussian with standard deviation comparable to $(R^{1-\alpha}/K)^{1/2}$. Align each sign to that sum at a witnessing index. The sum of absolute group sums has mean bounded below by a positive constant and variance $O(R^{1-\alpha})$. The remaining exterior tail, including the left tail at the selected volume, has conditional mean zero and variance $O(R^{1-\alpha})$ by independence. Along dyadic stages this proves an almost-sure positive lower bound on the maximum direct field.

Even the full pattern assertion can be obtained with a smaller schedule than the first construction. For $1<\alpha<2$, take $K=\lceil R^{\alpha-1}\log R\rceil\le R$ eventually and assign whole groups cyclically to the sites of $F$ at the witnessing step. Replace each matched bond above by its Gaussian group sum. The assigned bonds are all conditioned on, and the bound on the remaining variance is unchanged. Each site's sum of group standard deviations is at least $c_{F,\alpha}\sqrt{\log R}$ and individual deviations are eventually below one. The error is therefore at most $K' e^{-c'\sqrt{\log R}}$, still summable on dyadic stages. At $\alpha=2$ one can use singleton groups on $(R,\lceil R\log R\rceil]$, giving a sum of deviations of order $\log\log R$ and summable errors on $R_k=\lceil\exp(\exp k)\rceil$. In both cases $\log n_R=O(R^{\alpha-1}\log R)$. The sharp-scale statement concerns the direct field only. Vanishing of that field by itself does not prove weak uniqueness.

## Verification

Run `python -I -B check.py` with Python 3.10 or later and compare [check_output.txt](check_output.txt). It exhausts the first three Gray schedules, checks the grouped-scale estimates on sample sizes, and tests the two-copy inequality by finite enumeration. The latter test uses symmetric two-point variables and the corresponding moment generating function as an algebra check. The Gaussian bounds and convergence above are analytic.
