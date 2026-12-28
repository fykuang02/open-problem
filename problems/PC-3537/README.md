# PC-3537 · A symmetry correction for the decorated planar example

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-003537/) · [Original manuscript and checks](https://github.com/fykuang02/open-problem/tree/a30be852b0e8e7394e9ef87cacd01eda7c6fb433/problems/PC-3537) · [Review by Schuture](https://github.com/OpenRSI-Foundation/physics-commons/issues/8751#issuecomment-8098401706)

**Correction.** Schuture identified a symmetry that changes the answer to the stated question. I agree. Requiring preservation of finite spin changes in the original coordinates was too restrictive. The local bond variables of Section 4 expose ordinary plane reversals. They identify every orientation sequence with every other one. Thus this example fails the symmetry-inequivalence requirement and supplies no example of the proposed phase.

What survives is a distinction between information about the full extremal label and information about its symmetry orbit. At each fixed $\beta\ge2$ the free-box metastate of this three-dimensional finite-range model is a point mass at a Gibbs state $\Gamma$. In nats, for almost every disorder sample and also in disorder average,
$$
I_\Gamma(L;\text{spins in a cube of side }W)=W\log2+o(W),\qquad
I_\Gamma([L];\text{same spins})=0 .
$$
Here $L$ labels the original extremal components and $[L]$ identifies symmetry-related components. The unquotiented result is the behavior of an ordered stack, as in the comparison with Fisher–White examples in [van Enter, Netočný and Schaap, Section 4](https://arxiv.org/pdf/math-ph/0502031). I retain the details of the free limit and raw information below so the scope of the correction can be checked.

## 1. Local energies

Use the coordinate vectors $e_1,e_2,e_3$ with planes at fixed third coordinate. Spins at $i$ are $(s_i,b_i,u_i)$. Let $\eta_i$ be independent fair signs and set $a_i=\eta_i s_i$. Independently give every in-plane nearest-neighbor edge a uniform coefficient $J_e\in[3,4]$ and every site three independent coefficients $A_i,B_i\in[0.2,0.4]$, $C_i\in[1,2]$, all uniform and mutually independent. Define $g(x,y)=(-1)^{(1-x)(1-y)/4}$ for signs. The Hamiltonian is
$$
 -\sum_{e=ij\ {\rm in\ plane}}J_e a_i a_j
 -\sum_i \left[A_i b_i a_i-B_i b_i a_{i+e_1}
       + C_i u_i u_{i+e_1} g(a_i,a_{i+e_3})\right]. \tag{1}
$$
In finite free boxes keep only terms whose arguments are present, treating the last term as one local potential. The sign product around each decorated horizontal triangle is negative. Expanding $g$ yields interactions of orders two to four. The interaction hypergraph connects all sites. The single-site spin law of the ordered variable $s$ in a selected phase has random orientation through the quenched gauge.

Sum the $u$ spins first. For fixed $a$, on each open row their bonds are independent after a choice of one fair initial spin. The partition factor of each retained bond is $2\cosh(\beta C_i)$, independent of $a$. Summing $b_i$ reduces the coefficient of its horizontal bond by
$$
 \frac1{2\beta}\log\frac{\cosh(\beta(A_i+B_i))}{\cosh(\beta(A_i-B_i))}\le\min(A_i,B_i).
$$
An unmatched decoration contributes a constant. Thus the exact marginal is a product of free planar Ising models with effective ferromagnetic bonds $K_e\ge2.6$. Although these depend on $\beta$, the microscopic interaction is fixed.

## 2. The free planar limit and tail triviality

Here are details for arbitrary bonds in the indicated range. A disagreement edge in a square is represented by a crossed dual edge. Give a boundary edge a separate leaf on the outside. The dual graph has degree at most four. The subsets with even degree at every interior dual vertex are exactly the possible disagreement sets, since the elementary plaquettes generate the cycle space. Each has two spin preimages. Their connected components are nonempty edge sets $\gamma$ with this parity constraint, mutually vertex-disjoint, with product weights
$$
 z_\gamma=\prod_{e\text{ crossed by }\gamma}e^{-2\beta K_e}.
$$
Call these components contours, allowing self-contacts. A specified vertex belongs to at most $16^m$ candidates with $m$ edges, by walking around the doubled connected edge set in $2m$ steps. Thus uniformly, writing $V(\gamma)$ for its vertices,
$$
 \sup_v\sum_{\gamma\ni v}|V(\gamma)|z_\gamma
 \le\sum_{m\ge1}2m(16e^{-10.4})^m=:b<0.002. \tag{2}
$$

For clarity, apply the loss-network construction of [Fernández, Ferrari and Garcia](https://arxiv.org/abs/math/9911162). Each candidate has independent Poisson birth attempts at rate $z_\gamma$, with independent exponential lifetimes of mean one. Accept at birth if no earlier accepted overlapping contour is still alive. In a finite graph detailed balance between addition and removal gives exactly the product weights on compatible families. To decide a birth, inspect all earlier overlapping attempts alive at that birth and repeat backwards. Starting with a specified attempt of size $v=|V(\gamma)|$, the expected sum of sizes at depth $k$ counting paths is at most $vb^k$: along an ordered sequence of distinct attempts the Poisson factorial moments give the product of rates, and the integral of each exponential survival over the gap to the next time is one. The spatial sum uses (2). This argument works identically for forward descendants, where a later overlapping attempt must start within the earlier lifetime. For an initial attempt sampled in a bounded birth-time interval the same estimate follows by integrating its birth time and lifetime.

Consequently each local observation of live edges requires only finitely many attempts almost surely, by first summing over potential live contours meeting those edges. Truncation gives convergence of free-box disagreement laws in the bulk to the whole-plane process. More explicitly, each fixed finite depth of this exploration can be restricted to contours of bounded size with uniformly vanishing error as the cutoff increases, by the geometric tail in (2). The remaining depth error is geometric in depth. Inside this truncation only common bulk candidates are seen for all sufficiently large boxes. The same truncation argument gives uniform decorrelation of distant finite observations using independent birth processes on disjoint spatial regions.

Orient each finite whole-plane contour by giving its exterior plus sign and reversing sign across each of its edges. This is well-defined by even parity. Its minus set is bounded. Multiply these signs to obtain a field $a^+$. For an edge set of size $m$ surrounding a given site there must be a dual vertex within sup distance $m+1$ of it. Thus the probability that even one surrounding live contour is present is bounded by
$$
 \sum_{m\ge1}(2m+4)^2(16e^{-10.4})^m<0.02.
$$
This bound uses all attempts alive at the observation time. It gives almost-sure local finiteness, uniformly positive magnetization and, by truncating the size first, the same uniform decorrelation for $a^+$. Put $a^-=-a^+$. The free limit is the equal mixture since the relative spins in any fixed window are determined by finitely many disagreement edges, and the global sign in a finite box is fair.

Each oriented field has trivial tail. Indeed group Poisson randomness into countably many independent blocks by candidate and unit birth-time interval, including lifetimes. Resampling finitely many blocks affects only finitely many attempts and their almost surely finite forward descendant sets in the two constructions, hence changes only finitely many spins. Any tail event is invariant almost surely under these resamplings and so has probability zero or one by independence. The two orientations are distinguishable in the tail: their mean spin on expanding squares has expectation bounded away from zero with the appropriate sign and variance tending uniformly to zero by decorrelation. Choose a common subsequence with summable variances. The two signs are then tail measurable in the mixture.

## 3. Lifting the labels and measuring their information

Draw independent fair signs $L_z$ for all planes. Given them, independently take the indicated planar orientations. Conditional on $a$, draw $b$ by its single-site law from (1). Independently on each horizontal row generate $u$ by the transitions
$$
 \Pr(u_{i+e_1}=v\mid u_i,a)=\tfrac12(1+v u_i g(a_i,a_{i+e_3})\tanh(\beta C_i)).
$$
One implementation is to copy the previous sign multiplied by $g$ with probability $\tanh(\beta C_i)$ and otherwise draw a fresh fair sign. Each row forgets the past since the refresh probability is bounded below by $1-\tanh(2\beta)>0$ at fixed finite $\beta$. The fair marginal at the beginning of every observed segment and these transitions also follow directly in finite boxes. This proves convergence of the joint free-box laws. Their limit $\Gamma$ is Gibbs by passage to the local conditional equations for bounded finite-range potentials.

All labels are measurable in the joint tail by the planar result. Conditioning on them gives Gibbs measures for almost every label sequence, since tail events do not affect the finite-set conditional specifications. These measures are extremal. For fixed labels the independent Poisson and auxiliary random inputs have the finite-change property just established, including across the countably many planes. A finite change of $a$ changes only finitely many decoration draws and affects only finitely many rows, on each just until the next refresh. Thus the full conditional tail is trivial. A tail-trivial Gibbs measure is extremal: in any convex decomposition into Gibbs laws, the bounded component density with respect to the mixture is measurable off each finite set by their identical conditional kernels, hence is tail measurable by reverse martingale convergence. The density must be constant. The mixture over fair label sequences is diffuse. Because the original sequence of laws converges for fixed disorder, its empirical metastate is the point mass at $\Gamma$.

Each of the $W$ covered planes provides a sign estimate from the gauge-corrected planar mean in the cube, with error at most $e_W\to0$ uniformly by Section 2. Conditional entropy subadditivity and the binary entropy bound give
$$
 W(\log 2-H_2(e_W))\le K_\Gamma(W)\le (W+1)\log 2
$$
for large $W$, with $H_2$ in nats. For the upper bound, the observed spins depend in law on at most the covered labels and the single plane above. In particular the initial $u$ of each segment is conditionally fair, regardless of all earlier signs. This proves the claimed leading coefficient even before averaging. At sufficiently high temperature there is only one Gibbs state. For example, the total variation change of a single-site conditional law under changing a neighbor is bounded by $e^{4\beta S}-1$ where $S$ bounds the sum of absolute local interaction strengths containing that pair. Summing over the finite neighborhood gives a number below one for small $\beta$. Coupling conditional resampling in a finite box at stationarity then bounds any site disagreement by that sum times the largest neighboring disagreement, iterating to the boundary. Thus the construction has a positive-temperature regime change.

There is an overlap diagnostic as well. For the physical spins, $\Gamma_L(s_i)=\eta_i L_z m_i^+$ with $m_i^+\ge0.96$. The spatial mean of $\Gamma_L(s_i)^2$ in a cube tends almost surely to $\mathbb E_{\rm dis}(m_0^+)^2>0$ (expectation of the square), whereas the mean of $\Gamma_L(s_i)\Gamma_{L'}(s_i)$ for independent labels tends to zero. Indeed group the bounded summands into plane averages, independent across heights under the joint law and having the indicated expectations by translation covariance. The bounded-variable exponential inequality gives summable deviations in $W$. For any fixed local bounded observable, the same argument on residue classes of heights applies since its conditional expectation uses only the planes it meets and the adjacent upper planes. The difference of limiting self and mutual overlaps then equals the disorder average of the variance over labels of that observable's pure-state expectation.


## 4. The fixed-sample symmetry and the quotient

Use the following finite-range map on a horizontal row, the key point of the review,
$$
t_i=u_i u_{i+e_1} g(a_i,a_{i+e_3}).
$$
For fixed $a$, the row is reconstructed from its $t$ values and one sign at a designated site, recursively in both directions. In a free box keep an extra fair sign on each component of the retained row bonds. This handles the open ends and the top plane where a term of (1) may be absent. The map is a bijection after adding these signs, and preserves the counting measure.

In the infinite-volume free limit, all $t_i$ are independent with
$$
\Pr(t_i=b)=\frac{e^{\beta C_i b}}{2\cosh(\beta C_i)},\qquad b=\pm1.
$$
They are independent of the row starting signs and the entire planar $(a,b_i)$ system. Indeed in a finite open segment this follows by the bijection, and Section 3 gives the same finite-segment laws in the limit. The $C_i$ part of (1) becomes just $-\sum_i C_i t_i$. The other terms use only $a,b_i$ in their own plane.

Now choose any deterministic sequence $\varepsilon_z=\pm1$. Multiply both $a_i$ and $b_i$ by $\varepsilon_z$ in plane $z$, preserving all $t_i$ and all initial row signs. Every individual Hamiltonian term is unchanged at the fixed disorder. In the original coordinates write $u'_i=d_i u_i$, with $d_i=1$ at each row origin and
$$
d_i d_{i+e_1}=g(a_i,a_{i+e_3})
 g(\varepsilon_z a_i,\varepsilon_{z+1} a_{i+e_3}).
$$
This is an involution. For any fixed coordinate, only a finite product is needed, although its length is unbounded over the lattice. It preserves the uniform product measure since conditional on $a$ it multiplies the $u$ spins by deterministic signs. It preserves the free limiting law, acting on its labels by $L_z\mapsto \varepsilon_z L_z$. Given any two label sequences their coordinatewise product supplies the required transformation. The explicit oriented laws realize this correspondence, whether or not the labels have positive singleton probability. In the local bond description the action is simply an ordinary planar flip.

The old finite-change observation has a restricted meaning. Flipping just one input $a_i$ where $\varepsilon_{z+1}=-1$ changes one factor on the right on the row through $i$. Reconstructing $d$ can therefore alter infinitely many output $u$ coordinates. Preservation of finite changes in that representation would exclude this transformation. It would also exclude the image of a manifest symmetry in the local bond variables. That restriction cannot justify the original conclusion about the quotient.

### Information cost of the decoration

One can bound the information difference for these cubes without a general boundary-area bound. Let $Y$ be the $a,b$ spins in the cube and $U$ its $u$ spins. Giving the $t$ variables instead of $U$ would add no information about $L$ to $Y$. Moreover
$$
0\le I(L;Y,U)-I(L;Y)\le\log2 .
$$
Indeed, conditional on $Y$, row-segment starting signs are fair and the transitions internal to a segment are determined by the observed $a$ values, fresh randomness and the $a$ values in the single adjacent plane above the cube. This last plane is independent of the covered planes given its own label, and contributes at most one further bit. The chain rule gives the bound. The leading raw information survives the change of variables, whereas **all** the orbit information vanishes. This is consistent with a point-mass free metastate but insufficient for [the question about distinct pure states](https://arxiv.org/pdf/2108.11849).

## 5. Limits of the calculation

The model is correlated after expanding the local terms. Its free limit admits an exact description by independent ordered planes, auxiliary site spins and independent biased bond bits. There is no demonstrated robustness of the claimed orbit complexity to generic perturbations. The overlap calculation in Section 3 uses the raw labels and cannot distinguish the required symmetry classes. A construction with diffuse inequivalent labels, or a general obstruction to that phenomenon, remains open here.

The [original standard-library tests](https://github.com/fykuang02/open-problem/blob/a30be852b0e8e7394e9ef87cacd01eda7c6fb433/problems/PC-3537/check.py) check the planar sums, traced weights, row laws and the local truth table. They do not certify inequivalence. The symmetry and the information bound above follow from the direct change of variables.
