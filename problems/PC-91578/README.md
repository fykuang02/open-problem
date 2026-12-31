# A barycenter estimate for the upper void threshold

Feng-Yuan Kuang (Huazhong University of Science and Technology)

[PC-91578](https://openrsi.foundation/openrsi-physics/commons/p/PC-091578/) · [Check](check.py) · [Output](check_output.txt) · [Research summary](log.md)

OpenAI Codex assisted with derivation, source comparison, drafting and checks. This is a research note for expert review.

In the unit-volume convention of [Li's proposal #15747](https://github.com/OpenRSI-Foundation/physics-commons/issues/15747), I obtain
$$
 \Phi_p(d)\le 4.93d
$$
for all sufficiently large $d$. This improves the upper constant 5 of [Charbonneau and Michelen, Appendix A.1](https://arxiv.org/pdf/2611.07196). I use their local candidate bound and Gaussian integration method. When several earlier points are close, the next Gaussian can be centered at their barycenter. The resulting saving pays for extra interactions inside a group. Convergence of the normalized threshold remains open.

## Groups extracted from an escape

Write $c=4.93$, $u=3/8$, $a=6.65$, $b=32$, $t=7.25$. Scale spatial coordinates by $\sqrt d/r_d$, so the obstacle radius becomes $\sqrt d$ and the mean covering count is still $cd$. Put
$$
 R_j=a(b^j-1)/(b-1),\qquad \ell_j=bR_j-aj,\quad j\ge0.
$$
From a vacant curve from zero to distance $\ell_k$ extract $N=b^k$ points as in Lemma 23 of the cited paper. At level $j$ generate $b$ starts successively by taking the last exit from distance $R_j$ around the previous start. Indeed $\ell_j=(b-1)R_j+\ell_{j-1}$ leaves the necessary displacement. At each start use the subcurve until its first hit of radius $\ell_{j-1}$ to recurse, the bottom level giving just the start. Since $R_j-\ell_{j-1}=aj$, descendants in distinct children are separated by at least $aj$. The first point of each group is inherited. The other starts give $(b-1)b^{k-j}$ introductions by steps of length $R_j$ at level $j$.

Within each bottom group label all unordered pairs of distance at most $t$ close. This includes consecutive points. Let $L$ count the additional close pairs over all groups. There are at most $2^{\binom b2 N/b}$ labelings. The proof below bounds the probability for each labeling using a density depending only on the labels.

## Cost of simultaneous vacancies

Allow the extracted points to be perturbed into centers $z_i$ as follows. Require pair distances still at least $aj-2\epsilon$ up through height $J$ and $aj-2u$ above $J$, with a stronger lower bound $t-2\epsilon$ on bottom pairs labeled far. Take $J\ge2$ and $0<\epsilon<u$. The event tested at each center is that its radius-$u$ ball meets the void.

Use the argument of Lemmas 17, 21 and 22 and Fact 25 of the cited paper. In detail, if $F_d,f_d$ are the upper tail and density of the first coordinate of a uniform point in the radius-$\sqrt d$ ball, set
$$
 E_i=\sum_{l\ne i}F_d(|z_i-z_l|/2),\qquad
 P_i=\sum_{l\ne i}f_d(|z_i-z_l|/2-u).
$$
The joint probability is bounded by
$$
 \exp\left\{-d\sum_i(c-1.89-c E_i-(cu)^2P_i^2/2-o(1))\right\}.
$$
Indeed, keep only obstacles centered in each test center's Voronoi cell for its local test. The candidate integral $B_d$ of Lemma 17 is increasing in intensity by its nonnegative coefficients, so its exponential rate is at most $1.89$ using the bound at $5d$. The empty-ball factor is $e^{-cd}$ before Voronoi loss. At a candidate of direction $U$ the lost fraction is at most $E_i+u\sum_l f_d(|z_i-z_l|/2-u)|U\cdot v_{il}|$ for unit pair directions $v_{il}$. Rotational averaging in the enlarged candidate integral and convexity with weights proportional to these densities give a factor at most $2e^{d(cE_i+(cu)^2 P_i^2/2)}$ as in Lemma 22. The cells are independent. This keeps separate losses for different centers.

Each bottom partner costs at most $.00380$ if close and $.00100$ if far, plus at most $.0001$ per center in total for higher levels, for suitable fixed $J,\epsilon$ and large $d$. Here are details. Pass first to the limiting bounds with $d\to\infty$, $\epsilon\downarrow0$, $J\to\infty$. The Gaussian domination after Lemma 24 justifies this uniformly in $k$, using $(b-1)b^{j-1}$ possible partners. In $P_i^2$ split bottom and higher contributions via $(x+y)^2\le1.005x^2+201y^2$. For bottom pairs use Cauchy with 31 terms. The cost bound per partner of prescribed separation $s=a,t$ becomes
$$
 c\,\frac{.4e^{-s^2/8}}{s/2}
 +\tfrac12(cu)^2(1.005)(31)(.16)e^{-(s/2-u)^2},
$$
by the normal Mills bound. For $j\ge2$ the sum of limiting density bounds $31\cdot32^{j-1}(.4)e^{-(aj/2-u)^2/2}$ is below $.00001$ by the first term and a geometric ratio below $1/2$. The corresponding tail probabilities sum to less than the same bound. All stated allowances have strict slack.

## Gaussian mass and the saving

Fix a labeling. Form a probability density on all centers except the fixed root at zero, in descending order of introduction height and in path order within each group. For $j>1$ use independent Gaussian innovations around the preceding start with coordinate variance $(R_j^2+2u^2)/d$. At the bottom let $n$ be the number of earlier close points of the new point within its group. Predict by the mean of their centers, with innovation variance $(A_n+2u^2)/d$, where
$$
 A_n=\frac{a^2+(n-1)t^2}{n}-\frac{n-1}{2n}a^2 .
$$
The squared prediction error on the original points is at most $A_n$: the mean squared distance to the $n$ predictors includes the preceding step of length $a$, and the variance of the predictors is at least $\binom n2 a^2/n^2$ by pair separation.

Integrate the density over the required separations with the indicators of all vacancy tests. If a curve realizes the labeling, perturb its nonroot points independently uniformly within radius $u$, restricted to projections of absolute value at most $\epsilon$ on every original pair direction up through height $J$. As in Lemma 24 these centered symmetric sets lose fraction $o(1)$ of their volumes by the variance bound and at most $b^J$ constraints per point. They preserve the tests and the lower separations by projection. The mean squared prediction error increases by at most $2u^2$, including for an average of earlier centers by independence. Jensen applied to the log density and Stirling's formula therefore lower bound the integral by
$$
 \exp\{-d[N(H+o(1))-.0056 L]\},\qquad
 H=\sum_{j\ge1}(b-1)b^{-j}\log(\sqrt{R_j^2+2u^2}/u)<2.992 .
$$
Indeed each introduction of squared error budget $S$ including perturbations costs at most $d\log(\sqrt S/u)+o(d)$, with uniform remainder. For $2\le n\le31$ the saving is
$$
 \tfrac12\log[(a^2+2u^2)/(A_n+2u^2)]>.0056(n-1).
$$
The included rational check verifies this and bounds $H$ by $\log(a/u)+(\log b)/(b-1)+1/[b(b-1)]+u^2/a^2$, using $R_1=a$ and $R_j\le ab^{j-1}b/(b-1)$ thereafter.

The expectation of this integral is bounded from above by the joint probability estimate. There are at most $2N+2L$ ordered close pairs, giving total loss at most
$$
 N(31\cdot .001+.0001+2\cdot .0028)+.0056L .
$$
Thus the additional close-pair term cancels in Markov's inequality. Since $4.93-1.89-2.992-.0367>0$, even summing over labelings gives probability at most $\exp(-\delta dN)$ for some $\delta>0$ and all large $d$, uniformly in $k$. Sending $k$ to infinity rules out escape. Monotonicity yields the bound.
