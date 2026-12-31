# Anti-concentration of the column height of a pinned tilted Ising interface

Partial result for Physics Commons PC-12300, block C2. The low-temperature limit below is joint in size and inverse temperature. The main problem at a fixed positive temperature remains open.

## 1. Result

Use cubic sites $u=(x_1,x_2,z)$ represented by cubes $u+[0,1]^3$. The energy counts disagreeing nearest-neighbor bonds meeting the box. Thus $\beta$ is the price in log weight per broken bond. Write $B_n=[1,n]^2\cap\mathbb Z^2$ and take the vertical range $[-M_n,M_n)$, where $M_n=\lceil(2+\theta_1+\theta_2)n\rceil$. Fix $\theta_i>0$ and exterior plus spins precisely at $z<-\theta\cdot x$ (a bounded intercept is harmless). Reflecting the horizontal axes changes the slope signs. Take the edge-connected component of the dual disagreement plaquettes continuing the exterior staircase, fill all separate finite contours, and put

$$
H(x)=\sum_{z\in\mathbb Z}\left(1_{\{\text{filled sign at }(x,z)\text{ is plus}\}}-1_{\{z<0\}}\right).
$$

The same conclusions hold with the deterministic reference plane subtracted.

**Theorem 1.** Along every sequence $n\to\infty,\ \beta\to\infty$ with no relative rate condition, for the actual full Ising model,

$$
\frac{1}{n^2}\sum_{x\in B_n}\sup_{a\in\mathbb Z}\Pr(H(x)=a)\longrightarrow 0.
\tag{1}
$$

Consequently, for any fixed $K<\infty$ the fraction of columns with $\operatorname{Var}H(x)\le K$ vanishes. For every continuous nonzero real $f$ on the horizontal unit square,

$$
\frac{1}{n^2}\sum_x f(x/n)^2\operatorname{Var}H(x)\longrightarrow\infty.
\tag{2}
$$

Indeed a bounded variance puts a fixed mass on a bounded number of integers by Chebyshev. The sum in (2) is a sum of individual variances and leaves all off-diagonal covariances undetermined. The fixed-temperature implication is uniform in the following sense. Given any desired small bound in (1), it holds for all $n\ge n_0$ and all $\beta\ge\beta_0$ with thresholds depending on the bound. No rate or fixed-$\beta$ delocalization follows.

We also compute the first coefficient of the pressure loss from excluding bubbles at the interface and prove strict internal pressure gaps previously conditional in [Huang, theorem 3](https://github.com/xiaohuang-6/ising-3d-c2-tilted-quantitative/blob/0a43a6c966827ce6a53a4df932e9f5d9d3f78cd2/proof.md). See §7–8.

## 2. Setup and the cost of droplets

The exterior staircase is one connected surface outside a sufficiently large finite region. In the full lattice, each edge-connected disagreement component separately has even incidence around every edge. This follows by taking the parity around each elementary square of spins. Each finite component therefore has a unique finite mod-two spin filling by path integration in the simply connected lattice. The exterior of the box is connected and these fillings vanish there. Removing all finite components gives precisely the interface $I$ in §1, uniquely. Conversely, one can superpose by parity any compatible family of finite connected closed contours with fillings supported in the box, provided their plaquettes share no edge with the extended interface or one another. Common plaquettes are also forbidden. This is the contour convention of [Huang, proposition 1.1](https://github.com/OpenRSI-Foundation/physics-commons/issues/9017).

Write $A$ for its area on bonds meeting the box. The four ensembles D, Hm, S and I use weight $e^{-\beta A}$ and respectively enforce monotonicity of the filled plus set in all directions, directions 2 and 3, direction 3, and none. For I we require the extended separating component alone. Every vertically monotone configuration has this property, since a finite disagreement component would separate a finite set from infinity while every spin connects vertically to its prescribed phase. The full ensemble F after filling has weight $e^{-\beta A+U}$, normalized here by the all-plus partition function. If $\Xi$ is the unconstrained contour gas and $\Xi_I$ excludes contours incompatible with the extended sheet, then $U=\log(\Xi_I/\Xi)\le0$. With $D_I$ counting cubes **inside** the box sharing a face or edge with that sheet,

$$
-U=e^{-6\beta}D_I+O\left((A+n)e^{-10\beta}\right).
\tag{3}
$$

Here is a direct gas estimate. Delete the incompatible contours one at a time. At each step the decrease in log partition function from deleting $\gamma$ is $\log(1+e^{-\beta|\gamma|}r_\gamma)$ with $r_\gamma$ the probability in the remaining gas of no incompatible contour. A specified plaquette belongs to at most $C^m$ connected sets of $m$ plaquettes, by a walk around a spanning tree. A nonempty finite filling has at least six faces and, for at least two cubes, at least ten by counting the two crossings on each occupied coordinate line in all directions. A single cube thus has $1-r_\gamma=O(e^{-6\beta})$ by a union bound. Summing the higher areas gives (3), since only $O(A+n)$ sheet faces meet or neighbor possible contours, including the fixed rim.

Let $A_0$ be the ground area and $E=A-A_0$. The net oriented counts in each direction are fixed by telescoping along each line, so $E$ equals twice the total number of reversed disagreements (minus followed by plus in a positive coordinate direction). In particular $A_0=(1+\theta_1+\theta_2)n^2+O(n)$. Put $S_0=1+\theta_1+\theta_2$ and $p=(\theta_1,\theta_2,1)/S_0$.


## 3. Closing the box and erasing multiply covered triangles

Extend a sample of the filled signs periodically with periods
$\gamma_i=(m e_i,-\Theta_i)$, $m=n+8$, $\Theta_i$ nearest integers to $m\theta_i$. Keep the box over $B_n$ and fill every other column in the period cell $[-3,n+4]^2$ by the original given plane. Repeat this whole cell with the indicated shifts. The width-four collar preserves all original boundary bonds. The seam may have $O(1)$ new disagreements per horizontal edge, so contributes $O(n)$ plaquettes. The new sheet in the quotient is connected. Indeed every interior face has a path to the exterior staircase up to its first all-exterior plaquette. That plaquette and the path survive in the collar (there are no exterior disagreements near the top or bottom above $B_n$). The staircase over the connected collar is itself connected, including any seam steps, because neighboring single-switch columns are joined by the intervening vertical strip.

Write $\pi(x,z)=x-z{\bf1}$ for projection parallel to $d=(1,1,1)$ and $T=\mathbb Z^2/\pi\langle\gamma_1,\gamma_2\rangle$. The triangular lattice uses directions $e_1,e_2,e_1+e_2$. It has

$$
N=|T|=m^2+m(\Theta_1+\Theta_2)=S_0 n^2+O(n)
$$

vertices and $2N$ triangles. Its shortest nontrivial period is of order $n$, by convergence of its basis divided by $n$ to an invertible matrix. The signed counts of the three face types are $m\Theta_1,m\Theta_2,m^2$ by telescoping the net plus column masses. Thus its total area is $N+E'$ with $E'=E+O(n)\ge0$. The area on bonds meeting the box differs from the quotient area by a deterministic $O(n)$.

Each plaquette projects to one lozenge. Each open triangle has signed covering number one, since a generic line parallel to $d$ runs from plus to minus, crossing plaquettes transversely. The unsigned multiplicity is therefore $1+2k$ and the sum of multiplicities in excess of one equals $2E'$. Erase all plaquettes whose lozenge touches a triangle of multiplicity greater than one, where touching here means covering the triangle. The erased plaquette count and number of unmatched triangles are $O(E')$. The rest forms a partial perfect matching $P$ of the honeycomb graph.

Two retained triangles on opposite sides of a common edge have consistent lifts. For distinct lozenges the lifted edge of the first has another incident face by parity. Any such face projects onto one of those two triangles near the shared side, so uniqueness on both forces this face to be the prescribed second lozenge at its unique touching lift. Within one lozenge consistency is automatic. Hence in a disk without unmatched triangles all lifts form a genuine stepped surface patch. Its height, the third coordinate at projected vertices, has increments in $\{0,-1\}$ on the three forward directions. Its differences are determined by the matching. A regular vertex means that all six incident triangles are retained.

**Coding bound.** Given $P$ and $E'$, the sheet can be specified in $O(E'+\log(n+1))$ additional bits. Choose any first retained face in a fixed order, or any sheet face when none is retained. Specify its actual position and orientation, using that the physical height cutoff is $O(n)$ within one cell. Trace the sheet by breadth-first search in the quotient in a fixed order. For a retained face each perimeter edge across which the neighboring triangle is retained has prescribed continuation and no other continuation. At its remaining edges record the incident subset of the three other possible faces and for each its retained flag. At an erased face do this for all edges. Keep a list of discovered actual positions to avoid revisiting. The number of paid retained edges is at most three per unmatched triangle, and each erased face costs bounded bits. Connectivity ends the decoding. The signs are uniquely recovered from the sheet and lower end. This avoids any bound on individual overhang heights.

For future use, all arguments for a single sheet also apply on a sheared torus without a collar at slope $(1,1)$, $m=n$, modulo vertical translations as in [Laslier and Lubetzky](https://arxiv.org/abs/2611.16943). Choose a representative with an upward crossing over the horizontal origin at level zero, taking the lowest such crossing. Connectivity bounds its vertical span by $O(n+A)$ in a cell, or equivalently use the periodic coordinate $x_1+x_2+z$. The root then needs $O(\log(n+A))$ bits. In particular all areas admit a rough counting bound $C^{N+E'}$ by a connected-set walk from the anchor, also in the pinned case. On this torus the gas in (3) is interpreted for the **single-sheet** ensemble with the infinite-height zero-end contour gas of Laslier and Lubetzky. The estimate follows in a cutoff first, then in its limit, by the same deletion proof. For large $n$ all contours below area ten lift as finite contours since the period length exceeds their diameter, hence the singleton term is unchanged. We make no assertion about an unrestricted infinite-height spin partition sum.


More precisely, the periodic input is [Laslier–Lubetzky v2, §6.6.1, proposition 6.23](https://arxiv.org/abs/2611.16943v2). It takes $K=1$, allows winding zero-end contours, uses coincidence or edge contact for incompatibility, and gives the infinite-height limit of $U$ for each fixed finite-area periodic sheet. In this note the periodic F weights use that limit.

## 4. Entropy in the prescribed slope sector

We use the honeycomb variational theorem. Among stationary perfect matchings with edge proportions $p$, all positive, there is a unique entropy maximizer $\mu_p$ with entropy per triangular vertex

$$
s(p)=\pi^{-1}\sum_{i=1}^3 L(\pi p_i),\qquad
L(t)=-\int_0^t\log(2\sin u)\,du .
$$

See [Sheffield, Random Surfaces, chapters 7–9](https://arxiv.org/abs/math/0304049), [Kenyon, Okounkov and Sheffield, sections 2–4](https://annals.math.princeton.edu/2006/163-3/p06) and the honeycomb conventions in [Aggarwal, section 1](https://arxiv.org/abs/1907.09991). Equivalently one uses the dimer variational principle, strict concavity at interior slopes, and uniqueness of the ergodic Gibbs law there. Under this law the projected height $h$ anchored at zero differs from $\ell(v)=-p_1v_1-p_2v_2$ by $o(n)$ uniformly on each box of radius $Cn$ in probability. Indeed each fixed rational direction has the law of large numbers for its increments by mixing (also immediate from decay of the inverse Kasteleyn entries). Use a finite rational mesh and the deterministic Lipschitz bound.

Here are details ensuring the entropy lower bound uses the literal spin boundary condition. Let $A_\theta=I+{\bf1}\theta^\top$. Inside $D=A_\theta[0,n]^2$ take the concentric inset parallelogram $D_1$ obtained by trimming $\delta n$ on each side **before** applying $A_\theta$, and $D_2$ with trim $\delta n/2$. Sample $\mu_p$ on $D_1$ with anchored height (using the whole-plane height anchored at the origin). Profiles within $\epsilon n$ of $\ell$ have at least

$$
\exp\big\{s(p)|D_1|-o(n^2)\big\}
$$

distinct restrictions for every fixed $\epsilon>0$. Here $|D_1|$ denotes its Euclidean area. Indeed the entropy of a matching restricted to cells strictly inside this Følner region is at least $s(p)$ times their number by the entropy infimum formula (or covering a large square by all translates and using Shearer's inequality). The exceptional event costs $o(n^2)$ entropy by its vanishing probability and the finite alphabet. Heights on this region determine these cells.

Prescribe those heights inside $D_1$ and the plane staircase $h_0(v)=\lceil\ell(v)\rceil$ outside $D_2$. These are compatible. For each directed edge $u\to v$ impose $h(v)\le h(u)+c(u,v)$ with cost zero forward and one backward. The affine $\ell$ has slack at least $\min p_i$ per edge. Therefore all cross-region constraints with shortest directed cost $d_c$ hold for $\epsilon$ small relative to $\delta$. Extend by the integral minimum of $h(w)+d_c(w,v)$ over prescribed $w$. To keep the whole extension close to $\ell$, clamp it between $h_0\pm\lceil \epsilon n+1\rceil$ using pointwise minima and maxima, which preserve the constraints. Equivalently these heights prescribe plus cubes at $(v+k{\bf1},k)$ exactly for $k<h(v)$. The three edge constraints ensure this is a down-set in all three axes. Changed cubes have horizontal position within $O(\epsilon n+1)$ of $A_\theta^{-1}v$, since $v+\ell(v){\bf1}=A_\theta^{-1}v$. Thus changes lie strictly inside the required box. In the periodic case at $(1,1)$ repeat these pinned boxes directly, losing at most a polynomial number of configurations upon quotienting by height shifts. Sending $\delta$ down to zero proves

$$
\log\#\{E=0\}\ge Ns(p)-o(n^2).
\tag{4}
$$

For the optional bounded intercept $z<b-\theta\cdot x$ replace $h_0(v)$ by $\lceil\ell(v)+b/S_0\rceil$. The comparison to $\ell$ and the clamping margin both change by at most an additive constant.

The connected-set count in §3, the nonpositive correction $U$ and (3) applied to one ground state imply $\mathbb E E=o(n^2)$ in the joint limit. In detail $\Pr(E=k)\le \exp(CN+Ck-\beta k)$, so split at $k=2CN/(\beta-C)$ and sum the tail (increasing $C$ if necessary). In every ensemble the entropy of the sheet is at least the log of its excess-weight partition sum, because each excess weight is at most one. This sum includes all ground states, each of weight at least $\exp(-CNe^{-6\beta})$. Conditional on the partial matching the entropy loss is $o(n^2)$ by the coding bound, since the entropy of an integer of mean $O(N)$ is $O(\log(N+1))$ by comparison with a geometric law. We conclude

$$
\mathcal H(P)\ \ge\ Ns(p)-o(N).
\tag{5}
$$

Choose a uniformly random projected vertex and look at any fixed window around it. Every limiting law is stationary, is a perfect matching almost surely by the erasure bound, and has proportions $p$ by the oriented counts. For any fixed $k$, represent a matching by the two triangle symbols per cell (partner direction or unmatched). Cover $T$ by all $k\times k$ translates with multiplicity $k^2$. By Shearer's inequality and concavity, the entropy of the rooted window is at least $k^2\mathcal H(P)/N$. Taking the limit, then $k\to\infty$, proves the limiting law is $\mu_p$.


## 5. Independent replicas at a common projected point

Two independent samples $P,P'$ rooted at the **same** uniform projected vertex have joint local limit $\mu_p\otimes\mu_p$. Independence at a deterministic point alone would not guarantee this after randomizing the point.

Indeed the two-copy entropy before rooting is $2\mathcal H(P)$, so every joint rooted limit has entropy density at least $2s(p)$ by the identical covering argument. Each marginal has density $s(p)$, so equality holds. We record why in this setting this forces the product.

First the joint limit has the uniform Gibbs property for replacements in both layers. In a finite set of triangles condition on both exteriors, including all edges crossing its boundary. The allowed fillings are a Cartesian product and the condition fixes the number of each lozenge type in each layer. For example the sum of white endpoints minus the sum of black endpoints of the unmatched interior vertices is fixed, and the three displacement vectors are affinely independent. If uniform resampling had positive expected conditional entropy gain, that gain would still be positive when conditioning only on some sufficiently large finite surrounding ring, by martingale convergence. Resample simultaneously and independently on widely spaced periodic translates of the set, with those rings disjoint from all resampled sets. The unchanged symbols have unchanged entropy. Conditional on them, the new interiors contribute the sum of their log numbers of choices. The old conditional entropy is at most the sum of their individual entropies conditioned only on their respective rings. On large squares this gives a positive gain per area, ignoring an $O(\text{perimeter})$ boundary strip of cells. Randomizing the grid offset restores stationarity and preserves the proportions in each layer. This contradicts the upper bound $2s(p)$. Here triangle symbols are used so that exterior crossing edges are directly visible.

**Independence via extremality.** Use [Sheffield, Random Surfaces, theorem 9.1.1 and chapter 3](https://arxiv.org/abs/math/0304049). Here extremality concerns the whole convex set of gradient Gibbs measures for a specification. Translation ergodicity alone would be insufficient.

To check the nearest-neighbor hypothesis precisely, realize the triangular height as an integer height on the square grid. Replace vertex $(i,j)$ by the horizontal pair $(2i-j,j),(2i-j+1,j)$ with equal heights. The unused horizontal bonds connect pairs separated by $(1,0)$. The two upward bonds go to pairs separated by $(0,1)$ and $(1,1)$. Impose the interval $\{0\}$ on the internal differences and $[-1,0]$ on these forward external differences, reversing signs if the chosen orientation reverses. Each potential has value zero on its interval and infinity elsewhere. These are convex extended-real potentials diverging at both ends, with bounded allowed differences. Sheffield's definition of simply attractive permits hard constraints and imposes no positive minimum width on a single edge. The full-rank period lattice is generated by $(2,0),(-1,1)$. The two independent periods identify slopes by an invertible linear change. The three deterministic affine tilings realize the three corners of the allowed slope triangle, so $p$ is interior. The correspondence of gradient measures is bijective and rescales entropy per vertex by one half. The entropy maximizer is therefore a minimal gradient phase for this square-grid specification.

By the product Gibbs property, conditioning the first layer on the whole second layer still gives a Gibbs measure in the first layer, almost surely. This also holds for the square-grid height gradients. Indeed any finite height replacement preserving exterior heights changes only finitely many dimer choices. In a larger region containing all affected triangles, condition uniform dimer resampling further on those exterior height differences. This gives uniform weights on exactly the legal height replacements, including when one member of a split pair is fixed. The exterior heights are specified up to one common constant. Connected exteriors of enlarging boxes suffice, since the same finite conditional resampling then applies to subsets. Thus the first marginal is a mixture of gradient Gibbs measures. Its extremality forces all conditional laws to equal $\mu_p$ almost surely, proving independence.

## 6. Collision bound

At every regular vertex the lifted vertex is unique, with height $h(v)$. For $v$ in the projected torus compare the lifts of two sheets using the same representative of $v$ in the plane. Changing the representative shifts both heights equally. Define $J(v)$ to be one if both are regular there and their heights agree, zero otherwise. For $V$ uniform on $T$ and fixed integer $L\ge1$,

$$
\big(\mathbb E J(V)\big)^2
\le \mathbb E\left[\left(\frac{1}{L}\sum_{j=1}^L J(V+je_1)\right)^2\right].
$$

With probability tending to one the whole fixed segment and its stars are retained in both copies. A simultaneous hit at two distinct indices forces the height increments between them to agree. Those increments are local functions of the matching on this event. By §5 the upper limit of the right side is bounded by

$$
L^{-1}+2L^{-2}\sum_{r=1}^{L-1}(L-r)q_r,\qquad
q_r=\Pr_{\mu_p\otimes\mu_p}\{\Delta_r h=\Delta_r h'\}.
\tag{6}
$$

Here $\Delta_r h=h(re_1)-h(0)$. Under $\mu_p$, $-\Delta_r h$ is a count of one lozenge type along a row. From the equal-row extended sine kernel in [Aggarwal, section 1](https://arxiv.org/abs/1907.09991), after diagonal conjugation its determinantal kernel on that row is the projection
$K(a,b)=\sin(\pi p_1(a-b))/(\pi(a-b))$ with diagonal $p_1$. The generating function on $[1,r]$ is $\det(I+(z-1)K_r)$ by expansion in principal minors. Thus the count has the law of a sum of independent Bernoulli variables with parameters the eigenvalues of $K_r$. Its variance is

$$
V_r=\operatorname{Tr}(K_r-K_r^2)
=2\sum_{j\ge1}\min(j,r)\frac{\sin^2(\pi p_1j)}{\pi^2j^2}
=\pi^{-2}\log r+O_p(1),
$$

by the bounded partial sums of $\cos(2\pi p_1j)$. Here $O_p$ means a deterministic constant depending on $p$. Fourier inversion of the difference of two counts yields

$$
q_r\le (2\pi)^{-1}\int_{-\pi}^{\pi}
\exp[-4V_r\sin^2(t/2)]\,dt\to0.
$$

Let $L\to\infty$ in (6), giving $\mathbb E J(V)\to0$.

Finally pass back to actual horizontal columns. Each sheet has at most $E/2$ columns with multiple switches. On remaining columns the unique horizontal face is at level $H(x)$. Apart from $O(E')$ more columns its lower horizontal corner $(x,H(x))$ projects to a regular vertex. Indeed erased faces number $O(E')$, and each nonregular vertex touches at most six retained lozenges. Two good columns at the same $x$ with equal heights give a hit $J=1$. These hits are injective as $x$ varies, since a regular projected vertex has one lift modulo the two physical periods and $B_n$ has no repeated horizontal residues. Therefore

$$
\frac1{n^2}\sum_{x\in B_n}\sum_a\Pr(H(x)=a)^2
=\frac1{n^2}\sum_x\Pr(H(x)=H'(x))
\ \le\ \frac N{n^2}\mathbb E J(V)+o(1)\to0.
$$

Cauchy–Schwarz proves (1).


## 7. Exact first pressure loss from excluding bubbles

Use finite-size $\tau_X=-n^{-2}\log Z_X$ with the full partition normalized by the all-plus gas as above, and otherwise precisely the same area convention. Denote by $\phi(p)$ the probability under $\mu_p$ that a specified honeycomb hexagon is flippable, counting either of its two alternating coverings.

**Theorem 2.** In the joint limit of §1,

$$
\tau_{\rm F}-\tau_{\rm I}
=\left[S_0(2-\phi(p))+o(1)\right]e^{-6\beta}.
\tag{7}
$$

This also holds at $(1,1)$ in the periodic single-sheet pressure convention of §3. In particular the coefficient there is exactly $6-6(2a+b)(a-b)^2$, with $a=1/3$ and $b=-\sqrt3/(2\pi)$. No existence of pressure limits at fixed temperature is needed for the finite-size statements.

We first justify how to transfer local three-dimensional counts. Count any fixed-radius occupied pattern anchored at one plaquette, bounded per anchor and determined by the local sheet, including any signs obtained by paths from the anchor. The anchor is intrinsically oriented by plus to minus. Erased faces and retained faces whose projection lies in a fixed-radius neighborhood of a hole contribute $O(E')$. At remaining anchors a sufficiently large, fixed projected disk determines the whole physical patch. Indeed every physical face in the patch projects into that disk, the disk lifts by edge consistency, and uniqueness of triangle coverage precludes any extra face. The anchor's orientation is positive there. Thus its expectation per projected cell converges to the corresponding expectation on the lift of $\mu_p$ by §4, counting each match once via its upward triangle. Counts of nearby cubes can be charged once to a chosen witnessing face using a fixed ordering of relative offsets.

For the box, boundary anchors cost $o(n^2)$ in expectation. Here are details since small excess alone does not exclude a macroscopic wall along a side. Fix a radius $R$. Except for an expected fraction bounded in the limit by the probability of a dimer patch of radius $R$ missing some face orientation, a face has within $O(R)$ physical distance a witness face of each orientation. This follows by lifting adjacent retained triangles and using §4. The exceptional bound tends to zero as $R\to\infty$ by ergodicity and $p_i>0$. For a lateral strip choose a horizontal witness. There are $O_R(n)+O(E')$ horizontal faces in the enlarged strip by counting one per column plus extra switches. For a top or bottom strip choose a face perpendicular to axis 1. Each physical line parallel to that axis within the original cell has at most one switch plus twice the reversed switches, and there are $O_R(n)$ such lines in the enlarged strip. The fixed collar contributes $O(n)$ extra faces in total. Within fixed $R$ of quotient seams one may include adjacent translated cells, of bounded number with the same counts at shifted heights. More explicitly the reversed-bond count in each translated cell remains $E'/2$, so any translated fixed-width height strip costs $O_R(n)+O_R(E')$ in each such cell. Each witness serves only $O_R(1)$ anchors. Let $n,\beta$ grow, then $R$ grow. This proves the boundary assertion and justifies restricting the counted cubes to the actual box.

On any infinite stepped surface take one body-diagonal line of cubes with top plus cube $u$ and first minus cube $w=u+d$. A plus cube $c$ touches the sheet by face or edge exactly when some $c+e_i+e_j$ with $i<j$ is minus. Indeed the neighboring cubes sharing a face or edge are displacement vectors with at most two nonzero coordinates in $\{-1,0,1\}$. If one is minus, monotonicity gives such a positive pair, and a two-step path to it exhibits a touching face. Only $u$ on the plus side can qualify. It fails to qualify exactly when all $w-e_i$ are plus, so $w$ is addable. On the minus side only $w$ can qualify, failing exactly when all $u+e_i$ are minus, so $u$ is removable. These are precisely the two alternating dimer coverings around the projected vertex. Thus the density of incompatible cubes is $2-\phi(p)$ per projected cell. This agrees with the density when counted via witnessing faces by translation invariance, since every charge moves a bounded projected distance. In particular under both I and F, $\mathbb E D_I/n^2\to S_0(2-\phi(p))$. The required comparison follows from (3) and

$$
\mathbb E_{\rm F}[-U]\le n^2(\tau_{\rm F}-\tau_{\rm I})
=-\log\mathbb E_{\rm I}e^U\le\mathbb E_{\rm I}[-U].
$$

For completeness, at the symmetric slope take black neighbors of index $x$ to be white vertices indexed $x,x+e_1,x+e_2$. In the inverse Kasteleyn matrix the entries for adjacent and opposite black-white pairs of a hexagon are $a$ and $b$ respectively by symmetry. Adjacency has value $1/3$. For the opposite pair at offset $(1,1)$ integrate $zw/(1+z+w)$ against normalized Haar measure on the two unit circles, using the standard uniform honeycomb inverse kernel. Integrating $w$ first leaves $z$ on $|1+z|<1$ and zero elsewhere, giving $b$. The minor for any two prescribed alternating dimers is $a^2-ab$. The minor for all three is $t=(2a+b)(a-b)^2$ since the three entries $b$ occupy a cyclic permutation. Thus $\phi=2t$ and the pressure coefficient is approximately $5.1299145767$.


## 8. Internal gaps without a pattern hypothesis

**Theorem 3.** At $\theta=(1,1)$ both in the box and in the periodic convention above, put $c=3(a^2-ab-t)>0$, approximately $0.1739550694$. Each of

$$
\tau_{\rm D}-\tau_{\rm Hm},\qquad
\tau_{\rm Hm}-\tau_{\rm S},\qquad
\tau_{\rm S}-\tau_{\rm I},\qquad
\tau_{\rm S}-\tau_{\rm F}
$$

is at least $(c-o(1))e^{-2\beta}$ in the joint limit. This implies strict ordering at all sufficiently large fixed $\beta$ and large $n$, and for the corresponding thermodynamic pressures whenever defined. The assertion concerns large systems and requires no convergence assumption uniform down to small tori.

For one of the first three transitions let $i$ be the newly released coordinate, respectively $1,2,3$. In the smaller ensemble mark every interior minus cube $w$ with all $w+e_j$ minus, $w-e_i$ minus and the other two negative neighbors plus. An insertion of plus at $w$ costs two extra broken bonds and preserves all still-required monotonicities. In any subset of marks with no face-neighbor pair, changes of area add, since changed bonds are disjoint. In the last transition the result remains a single sheet. The added plus cubes connect to original plus neighbors. Original minus paths going vertically upward past a changed cube can bypass it using a positive horizontal neighbor of that cube. It is still minus by exclusion, and shares an edge with both vertical neighbors, themselves still minus. Thus both phases remain connected to their ends using face or edge steps. For clarity, such a same-sign edge step crosses each individual disagreement component evenly, since a two-bond route across the corresponding square has either zero crossings or two crossings meeting at the common dual edge. Connect the positive and negative endpoints of any two disagreeing bonds separately to the corresponding common end planes by those same-sign steps. Connect within each end plane. The resulting closed walk crosses each component evenly, so its two disagreeing bonds must be in the same component. This excludes an extra closed component. In the lifted periodic lattice at slope $(1,1)$, the common ends can be taken as the two connected half-spaces $\pm(x_1+x_2+z)>K$ for large $K$, since the sheet is finite modulo periods that preserve $x_1+x_2+z$. All newly reversed bonds in direction $i$ identify the inserted sites exactly by their upper endpoints. There were none in the source. This also gives injectivity on translation classes.

The number $B$ of marks has expectation $(c+o(1))n^2$ by the local-count argument in §7. On an infinite down-set the two required plus predecessors force $w-d$ plus, so $w$ is the first minus along its diagonal. The two incoming faces at $w$ are two specified alternating lozenges about that projected vertex. Conversely those lozenges force the incoming faces. The missing predecessor means the third lozenge is absent. Hence the probability is $a^2-ab-t$ per projected vertex. Positivity also follows directly from the displayed constants.

On the induced graph of the $B$ marks with face-neighbor exclusion and activity $q=e^{-2\beta}$, add the vertices one by one. At each step the partition sum increases by a factor at least $1+q(1-6q)$, because each earlier neighbor has occupancy probability at most $q$. Injectivity and Jensen now bound the log partition gain from below by $\mathbb E[B]\log(1+q(1-6q))$. Divide by $n^2$. The last inequality in the theorem follows by (7).

## 9. Scope and checks

The new step specific to the spin model is retaining single-cover triangles of the actual filled sheet at subextensive information loss, including the case of two independent Ising samples aligned by the same physical boundary. The determinantal count is used only after the entropy argument in the joint limit. The fixed-$\beta$ scaling of smooth tests, identification of the limiting covariance and any continuum boundary condition remain unresolved. The pressure estimates are independent conclusions and do not control those covariances.

The companion Python checker exercises the discrete geometry and injections on finite configurations and separately checks the two dimer minors. It cannot verify the entropy or infinite-volume arguments. Sources and the search trail are in the research log.

The standard-library scripts check projections, injections, and a finite-patch bubble count. In pinned.py the two runs use slopes (0.04, 1.33) and (0.17, 1.33), with 12 free sites. These are finite tests of the lifted geometry, not samples of the thermodynamic law.

## Reproduction and review

Run from this directory with Python 3.14. These are supporting checks for expert review. They do not certify the infinite-volume arguments.

```text
python -I -B verify.py
python -I -B pinned.py
python -I -B pinned.py 17
```

[Recorded output](checks-run.txt) · [Research log](log.md) · [Redacted research trajectory](trace/README.md)
