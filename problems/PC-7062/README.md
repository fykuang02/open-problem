# Uniform Local-TQO with finite-capacity mobile defects and pair production in the test region

Feng-Yuan Kuang (Huazhong University of Science and Technology)

Partial result for [Physics Commons PC-7062](https://openrsi.foundation/openrsi-physics/commons/p/PC-007062/).

## Local terms

Use the square torus in graph distance, with outgoing edge qubits at each site. Write $A_x$ for the star of $X$ at vertex $x$, $B_f$ for a plaquette of $Z$, and $n_x=(1-A_x)/2$. Fix an integer $p\ge2$, $0<\lambda<1$. Include the following translates with coefficient one.

* Every flux projector $(1-B_f)/2$.
* The run test $\prod_{j=0}^p n_{x+je_1}$.
* For $y=x+e_i$ write $R=n_x(1-n_y)$, $S=(1-n_x)n_y$ and $U=Z_{xy}$. Take the projector
$$
 h_{xy}=\frac{q^2R+S-q\, U(R+S)}{1+q^2},
 \qquad q=\lambda\ (i=1),\quad q=1\ (i=2).
$$

Indeed $U$ interchanges $R,S$ and $U^2=1$. The kernel equation is $Sv=q\,URv$. The two-occupied block is unconstrained. Neighboring hop terms do not commute, as seen on single-particle motion along two successive edges with a compensating charge far away. More generally each positive term can be replaced on the same patch by any positive matrix with the same kernel and fixed lower bound on its nonzero eigenvalues. This preserves all kernel conclusions and multiplies the gap bound by that lower bound.

## Periodic estimate

On every periodic horizontal row the numbers of $10$ and $01$ bonds agree. Cauchy–Schwarz in the direct sum over bonds gives for the horizontal energy at least
$(1-\lambda)^2/(1+\lambda^2)$ times the expected number of $10$ bonds. In a binary row the number of occupied sites is bounded by $p$ times the number of $10$ bonds plus the number of fully occupied windows of length $p+1$: an occupied run of length $a$ contributes $(a-p)_+$ windows, and a full row is immediate. Thus the Hamiltonian dominates
$$
 \frac{(1-\lambda)^2}{p(1+\lambda^2)}\sum_x n_x+\sum_f(1-B_f)/2 .
$$
It annihilates the toric-code sector, which therefore is the entire ground space. This proves the gap and global order, since Pauli operators in a contractible disk either create a syndrome or reduce to stabilizers. We use $r\le L/8$ and $r+\ell\le L/2$. Finite tori are taken large enough to fit the chosen range.

## Local counting in two nested diamonds

All constants below depend only on $p,\lambda$. Work at $\ell\ge p+10$, since smaller buffers can be covered by increasing the constant. Inside the test and buffer balls take two vertex diamonds
$D$ of radius $r+2$ and $C$ of radius $r+\ell-3$ about the common center. All hops internal to $C$, all run tests lying in $C$ and flux checks near $D$ are supported inside the buffer ball. The horizontal coordinates lift to ordinary integers centered at zero.

In any unit vector of the local ground space, measure the joint star occupations on $C$. Swapping a particle into a vacancy to its right multiplies the probability of that configuration by $\lambda^2$. Vertical swaps leave it unchanged. This follows from the kernel equation after projecting all other occupations, since $U$ flips just the two endpoint charges. At fixed count $k$ all subsets of $C$ are connected by such swaps: edge transpositions on a connected graph generate all permutations and exchanges of equal bits can be dropped. Counts above $p$ therefore have zero weight, since one configuration contains a forbidden run. Conditional on any positive-probability count $k\le p$, the weight of a subset is proportional to $\prod_x w_x$ over occupied vertices, where $w_x=\lambda^{2(x_1+R_C)}$ and $R_C$ is the radius of $C$.

The sum of the weights on $C$ is bounded by $\sum_{j\ge0}(2j+1)\lambda^{2j}=:M$, since the column at distance $j$ from the left tip has at most $2j+1$ sites. On $D$ the sum is at most $M\lambda^{2(\ell-5)}$. The normalizing elementary symmetric sum of order $k$ on $C$ is at least $\lambda^{k(k-1)}$ by the first $k$ horizontal sites from the left tip. For $j=1,2$ the total unnormalized weight of configurations with at least $j$ particles in $D$ is at most
$(\sum_D w)^j M^{k-j}$ for $k\ge j$, by marking $j$ sites and overcounting the rest. Thus
$$
 \Pr(N_D\ge j)\le C_p\lambda^{2j\ell},\qquad j=1,2 .
$$

## Coherences and normalized trace

Every test $O$ on the radius-$r$ ball commutes with the product of stars in $D$, since the entire endpoints of each tested edge lie there. There is no matrix element from the zero sector of $N_D$ to the one-particle sector. On the zero sector with the local fluxes fixed, the compression of $O$ is the toric-code scalar $c_*(O)$. Indeed a tested Pauli either changes a checked star or plaquette, or its direct and dual loops bound products of checked stabilizers in the enlarged diamond. The zero-sector projection preserves the flux checks. For unit local-ground vectors on both sides, the positive-count to positive-count contribution to $O-c_* I$ is bounded by $2\|O\| C_p\lambda^{2\ell}$ by Cauchy–Schwarz. Each remaining cross term uses the square root of the **two**-particle probability bound. This proves the required compressed norm estimate with $c_*$, and taking the normalized trace in the local kernel costs at most another factor two.

## Sharpness

Fix $r=2$ and let $L>4(r+\ell+3)$. In the radius-$(r+\ell+2)$ diamond superpose all unordered pairs of electric defects, starting from a fixed toric-code ground vector and applying a direct $Z$ string for each pair inside the diamond. Paths give identical vectors for each pair because the fluxes vanish. Distinct pairs are orthogonal. Give each pair amplitude $\lambda^{x_1+y_1+2(r+\ell+2)}$. This satisfies every hop equation supported in the buffer ball and every run and flux test there. The normalization squared is bounded above by $M^2$. Pairing the center with the left tip alone gives central occupation probability at least $\lambda^{2(r+\ell+2)}/M^2$. The toric-code state has zero occupation. Therefore compression of $n_0$ differs from any scalar by at least half this separation. In particular the exponent cannot be improved.

## Prior results and scope

I extend the charge-motion method of [#2508](https://github.com/OpenRSI-Foundation/physics-commons/issues/2508), reviewed in [#2515](https://github.com/OpenRSI-Foundation/physics-commons/issues/2515). Its bondwise exclusion forbids two interior charges of one species. I remove that condition, allow adjacent charges, and bound even-parity coherences with the vacuum by a second factorial moment. [#8239](https://github.com/OpenRSI-Foundation/physics-commons/issues/8239) addresses a citation on the problem card.

See [Michalakis and Zwolak](https://arxiv.org/abs/1109.1588) on stability of frustration-free Hamiltonians and [the earlier charge test](https://github.com/DTitovAI/physics-commons-research/blob/92142aee4295a8f49e92d668e3a76df8f5b69298/pc-7062-charge-motion/proof.md).

The motion and finite-capacity hypotheses are sufficient. They do not give a necessary condition for general frustration-free interactions.

## Verification

The test exhausts binary rings for the gap counting lemma and verifies the one- and two-defect probability estimates by exact symmetric sums on finite diamonds. Run `python -B -X utf8 check.py` using Python 3 (standard library) and compare with [check_output.txt](check_output.txt).
