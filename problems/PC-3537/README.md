# PC-3537 · A connected, frustrated finite-range model with one free-boundary limit and diffuse pure-state labels

**Construction and scope.** On $\mathbb Z^3$ I give a stationary finite-range disordered classical model, with three Ising variables per site, frustrated triangles and a mixed interaction involving spins in adjacent planes. For almost every sample and each $\beta\ge2$ the free-box laws converge to one Gibbs state $\Gamma$. Its extremal decomposition is atomless even modulo fixed-sample symmetries preserving finite changes and their energy differences. For a cube of side $W$, in nats,
$$
 K_\Gamma(W)=W\log 2+o(W)
$$
also after disorder averaging. This realizes $\zeta'=2$ for a specific class of finite-range interactions.

The model has a special exact marginal on planes. It is not the independent-bond Edwards–Anderson model. I do not infer stability under general perturbations, or claim that every notion of glass phase includes this example. In particular an operation allowed to integrate a configuration-dependent sign along an entire line could relate the labels, but need not preserve even the relation of differing on finitely many sites. Section 4 makes the distinction precise.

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

## 4. Why ordinary plane symmetries cannot identify these states

Consider any fixed-sample symmetry $T$ that maps finitely differing configurations to finitely differing configurations and preserves their finite energy differences. This includes on-site symmetries, disorder-preserving lattice symmetries and local invertible rules preserving the energy cocycle. Almost surely all the independent continuous coefficients in (1) are rationally independent in every finite subset. Hence for any finite change, the increment of **each** sign observable multiplying an individual coefficient is preserved by $T$. Each observable takes both values within every finite-change class. Comparing to a configuration with the opposite sign shows the observable itself is preserved pointwise. The same argument works modulo a Gibbs null set by removing also its countably many finite-spin translates, which are null by finite positive conditional probabilities.

The $J$ observables force $a'_i=e_z a_i$ in each plane, where primes indicate the transformed variables. The factor $e_z$ is unchanged under finite changes because a change of this factor would alter infinitely many transformed spins. Write $d_i=u'_i u_i$. The $C$ observables give
$$
 d_i d_{i+e_1}=g(a_i,a_{i+e_3})g(e_z a_i,e_{z+1} a_{i+e_3}).
$$
Flip just $a_i$ in the input and compare the two versions of this equation along its horizontal row. On the left the product of the ratios over the row is one, since changed $d$'s have finite support. On the right only one factor changes, with ratio $e_{z+1}$ by the truth table of $g$. Thus $e_{z+1}=1$ for every plane. No such symmetry changes even a single plane label.

There is also a locality obstruction without assuming preservation of finite changes. Fix any source Gibbs state. Suppose a transformation preserves each individual sign observable in (1), and along each row the output $u'$ coordinates are approximable in $L^1$ by bounded local functions around their respective sites with radius uniform along the row at each accuracy. This includes fixed-radius rules. To exclude plane flips, set $E=\{e_z=p,e_{z+1}=q\}$ for a fixed pair other than $(+,+)$. With $P=(1-p)/2$ and $Q=(1-q)/2$, let $R_i=(-1)^{PQ}a_i^Q a_{i+e_3}^P$. On $E$ this is exactly the right side in the equation for $d_i d_{i+e_1}$. Thus
$$
 \Pr(E)=\mathbb E\left[\mathbf 1_E d_i d_{i+ne_1}\prod_{j=0}^{n-1}R_{i+je_1}\right].
$$
Approximate $\mathbf1_E d_i$ by one fixed cylinder function and $d_{i+ne_1}$ by a cylinder of fixed radius at the far endpoint, with arbitrarily small uniform expectation error and both bounded by one. For a positive fraction of widely separated interior indices select one $a$ appearing to the first power in each $R$. Given all remaining spins those selected variables are independent by finite range and have conditional means of magnitude at most $1-c_\beta$ with $c_\beta>0$ by bounded energies. Thus the approximating expectation tends to zero. Sending the error to zero gives $\Pr(E)=0$.

Conversely fix any deterministic plane flips and integrate the $d$ equation in both directions from an origin in each row, setting $d=1$ there. Flip each $b_i$ along with its plane. This gives a continuous involution for the product topology preserving each potential and mapping the conditional states to those with flipped labels, since the conditional bond variables are preserved and the row origin remains fair. The required radius is unbounded, and for any nontrivial plane flip this map fails to preserve finite changes. If one identifies states by arbitrary nonlocal probability-space isomorphisms or requires a generic, independently perturbed interaction law, this argument does not establish the requested phase under that convention. The exact planar marginal is a restriction of the result.

## Context and checks

[Read](https://arxiv.org/abs/2108.11849) describes the mutual-information complexity, and [Höller and Read](https://arxiv.org/abs/1909.03284) and [Read](https://arxiv.org/abs/2406.13071) discuss the frozen-state question and structural assumptions. Here the mixed interactions have correlated coefficients after polynomial expansion. I make no inference for the generic mixed-spin perturbations of the latter work.

Run `python -B -I -X utf8 check.py` using the standard library. It tests the sign obstruction, the two contour sums, the traced decoration and the conditional row law by full enumeration. [Output](check_output.txt).
