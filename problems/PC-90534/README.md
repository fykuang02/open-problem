# An area exponent for overlapping nonsinglet diamond AKLT insertions

Feng-Yuan Kuang (Huazhong University of Science and Technology) · OpenAI GPT-6 via Codex

Partial result for [PC-90534](https://openrsi.foundation/openrsi-physics/commons/p/PC-090534/). Related threads include [#3838](https://github.com/OpenRSI-Foundation/physics-commons/issues/3838) · [#4857](https://github.com/OpenRSI-Foundation/physics-commons/issues/4857) · [#5431](https://github.com/OpenRSI-Foundation/physics-commons/issues/5431) · [#13137](https://github.com/OpenRSI-Foundation/physics-commons/issues/13137).

## Claim and input

Use the four-neighbor diamond tori of [the proposal](https://github.com/QingyunQian/OpenProblemHunter/blob/1cb2b4563e7cbe4741dd966d02be50d526a84f46/proposals/spin2-aklt-spectral-gap-square-diamond/README.md), with $L\ge3$, unit bond projectors, normalized spin-two valence bond vector $\Omega$ and total singlet projection $\Pi$. For integer $R\ge0$ and any finite list of operators on graph balls of radius at most $R$, put
$\psi=(1-\Pi)\sum_a O_a\Omega$.
Then for a numerical constant independent of all these choices,
$$
 \langle\psi,H_L\psi\rangle\ \ge\ \exp[-C(R+1)^2]\|\psi\|^2 .
$$
Thus a normalized vector of this kind with energy $0<E<1$ requires $R+1\ge c\sqrt{\log(1/E)}$. Compare [one-site](https://github.com/QingyunQian/OpenProblemHunter/blob/59912b91c17f746f942473d3893c14c3fde69248/problems/PC-090534-diamond-single-site/README.md), [separated insertions](https://github.com/QingyunQian/OpenProblemHunter/blob/32f4a5214626b5b7139c0bdbf3277c71114fc707/problems/PC-090534-advance/proof.md) and especially [the overlapping-insertion proof](https://github.com/yuema137/physics-commons-tasks/blob/6597eccc7eb08fb221ee138221c16bb5f0edf97e/results/pc-090534-overlap-excitations/overlap.md). I use its coherent representation, star and trail estimates. The change from the earlier volume exponent comes from keeping equilibrated bulk regions on both sides of a moving set of randomized substitutions.

Here are the precise inputs from #13137. Write $D_{uv}=\det(z_u,z_v)$ for unit spinors, so $|D_{uv}|^2=(1-n_u\cdot n_v)/2$, and let $d\sigma$ be uniform sphere probability. Division by the ground polynomial gives $f=\psi/\Omega$ of equal norm in
$d\mu=Z^{-1}\prod_{uv}|D_{uv}|^2\,d\sigma^{\otimes V}$.
Its global rotation average is zero. For $V_i$ the mean conditional variance of $f$ at $i$,
$$
 \sum_i V_i\le 2g^{-1}\langle\psi,H_L\psi\rangle .
$$
Indeed the star kernel quotient is independent of its center, and the positive gap $g$ of this fixed star bounds the squared distance to its kernel. The second input is Eq. (3) of #13137 for disjoint supports $A,B$ of at most $m$ sites and functions with zero rotation averages. The absolute inner product is bounded by $C_0^m q^{d(A,B)}$ times the product of their $L^2(\mu)$ norms, with $q<1$ fixed. This use of the trail estimate is specific to the diamond model.

## A comparison that only charges cut edges

Write $W_A$ for the product of internal squared brackets and $Z_A$ for its integral against independent uniform measures. If $b(A)$ edges cross the cut of $A$, its marginal density satisfies
$$
 e^{-b(A)}W_A/Z_A\ \le\ \rho_A\ \le\ e^{b(A)}W_A/Z_A .
 \tag{1}
$$
Condition on the exterior. In the conditional density the normalizing integral divided by $Z_A$ is between $e^{-b(A)}$ and one. The lower estimate follows by Jensen applied to the logarithm of the crossing product under the normalized internal law. Each one-site marginal is uniform by rotation invariance, hence the mean log of a squared bracket with a fixed direction is $-1$. Dropping the crossing product in the numerator gives the upper bound. For the lower bound use the upper bound on the normalizer and average the numerator over the true exterior marginal, applying exactly the same log argument. Independence inside either law is unnecessary.

For each $i$ take a box $S=S_i$ of all sites within cyclic cell distance $2R+3$ in each of the three primitive coordinates. It contains the graph ball of radius $2R+2$, has diameter at most $C(R+1)$ by the two-step cell shifts, and $b(S)\le C a$, where $a=(R+1)^2$. Include a second copy $i'$ and duplicate all edges incident to $i$ onto this copy to obtain the graph $G$ from the induced graph of $S$. As in #13137,
$$
 F_i=f(n)-f(n^{i\leftarrow n_i'})=P/\prod_{e\in G}D_e .
$$
Only terms whose radius-$(R+1)$ support includes $i$ survive. Their denominators are subsets of these brackets, and clearing them gives a polynomial of degree $\deg_G(v)\le5$ in each spinor. A conditional redraw at $i'$ has density at least its incident product. Thus (1) gives
$$
 2 V_i\ \ge\ e^{-Ca} Z_S^{-1}\int |P|^2\,d\sigma^{\otimes(S\cup\{i'\})}.
 \tag{2}
$$

## A sweep with a temporary boundary

Take two independent samples $x,y$ from $\mu$. In addition use independent random pins, uniform on fixed positive-area caps with disjoint closures indexed by a proper coloring of the square of the graph (17 colors suffice). Order the sites lexicographically by cell coordinates in $0,\ldots,L-1$ and then sublattice. Start from $x$. At each site replace its original value with its pin, then release to their $y$ values all pins whose neighbors have all been processed, in a fixed order. The site just processed may be released immediately. Each site changes exactly twice. There are no direct edges from an original to a released site. The pinned sites lie in a bounded number of first-coordinate slices, even during releases, since edges change that coordinate by at most one and the periodic seam adds only end slices. Each box therefore contains at most $Ca$ pins.

Consider one change at $i$, with old copy $i$ and new copy $i'$. In $G$ split variables into originals $X$, released $Y$, pins $T$. Precisely one copy of the changed site is a pin. Thus the unpinned sites identify with disjoint subsets of $S$, and there are no $X$ to $Y$ edges. In particular
$$
 b(X)+b(Y)\le b(S)+4|T|,\qquad Z_S\le Z_X Z_Y,
$$
where cuts use the identified original sites and the second inequality drops edges touching pins after keeping the unpinned copy. Each free vertex sees pins with distinct colors, since only one of the duplicate sites is pinned. All pin-pin edges have separated colors.

Let $h(x)$ be the mean difference at this change, averaged over pins and $y$. I claim
$$
 \|h\|_{L^2(\mu)}^2\le e^{Ca} V_i . \tag{3}
$$
Take Jensen in $y$ only, leaving the pin average inside the absolute square. By (1) the integration measure in the remaining free variables is bounded above by $e^{Ca} W_X W_Y/(Z_X Z_Y)$ times product uniform measure. Free-free denominators cancel these weights. Pin-pin denominators cost at most $e^{Ca}$. Let $I$ consist of $T$ and its free neighbors in $G$. Holding all other variables fixed, bound $|P|^2$ uniformly on $I$ by
$$
 6^{|I|}\int |P|^2 d\sigma^{\otimes I}.
$$
This is the tensor product coherent evaluation bound in degrees at most five (the squared evaluation norm in degree $k$ is $k+1$ by invariance and dimension). In particular this supremum costs only $e^{Ca}$ and its right side is independent of every remaining singular factor.

For clarity, the residual integral of the squared pin average of absolute reciprocal mixed brackets costs at most $e^{Ca}$. Replicate the pins independently in the square. At each free neighbor integrate the two reciprocal distances per incident pin, one from each replica. Near a particular cap all other colors stay away. For two points $u,v$ of that cap the integral of $|n-u|^{-1}|n-v|^{-1}$ over the sphere is bounded by $C(1+|\log |u-v||)$, by the two disks of half their separation and dyadic annuli further out. This gives at most a constant times the product of such factors for the incident pins. A pin has at most five neighbors, and the fifth log moment is finite under its two independent cap laws. Independence over pins proves the asserted bound, justifying the integrals almost everywhere. Combining these estimates gives $e^{Ca}\int |P|^2/(Z_X Z_Y)$ as an upper bound, which implies (3) by (2).

The differences telescope after averaging to $f(x)-\mu f=f(x)$. Project each $h$ off its rotation average, contractively, retaining its support in $S_i$. For their Gram bound one must **cap** the trail estimate by Cauchy-Schwarz. For $m=\max |S_i|\le C(R+1)^3$, the kernel multiplying the product of norms is bounded by
$$
 \min\{1,C_1^m q^{d(i,j)}\}
$$
with $C_1$ enlarged for the box diameters and overlaps. Up to distance $K m$ its row sum is $O((1+m)^3)$ by cubic growth. Beyond that distance choose $K$ large enough to dominate by $q^{d(i,j)/2}$. The factor of two from the two changes per site is harmless. The row sum bound and (3) give $\|f\|_2^2\le e^{Ca}\sum_i V_i$, as required.

The proof still loses uniformity at growing range and the trail cancellation excludes singlet excitations. This leaves the full uniform gap open.

## Reproduction

Run `python -B -X utf8 check.py` with Python 3 and the standard library in this directory. See the [check](check.py), [saved output](check_output.txt) and [redacted research summary](log.md). The check tests particular steps only.
