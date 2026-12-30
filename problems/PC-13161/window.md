# Rigidity at bounded surface-order deficit

Use the nearest-neighbour Ising model at zero field and $\beta\ge10^5$ in natural units. Let $V_N=[-N,N]^3\cap\mathbb Z^3$, $m=\pi^+(\sigma_0)$, and let $\mathcal E$ consist of the two constant signs and the signs on opposite sides of any coordinate plane between lattice levels, in either orientation. Write
$$
 B_N(\mu)=\min_{\xi\in\mathcal E}
              \sum_{v\in V_N}\left(m-\xi_v\mu(\sigma_v)\right).
$$

**Theorem.** For any Gibbs state $\mu$,
$$
 \liminf_{N\to\infty} B_N(\mu)/N^2<\infty                         \tag{W1}
$$
if and only if it is one of the two homogeneous phases or a mixture of translates of a single axial Dobrushin state with fixed orientation and **finite first absolute moment of the height**. In particular every pure state outside these families has $B_N(\mu)/N^2\to\infty$, even with the best plane chosen separately at each scale. No period or rate of convergence of one-point functions is assumed. This is a surface-order criterion. It leaves open pure states outside this size regime.

For comparison, [Huang, Theorem 3](https://github.com/xiaohuang-6/ising-3d-c3-sharp-rigidity/blob/ab386326c2dcb175286fba05954cb7eec597f927/proof.md) excludes a fixed small normalized deficit for other pure states at $\beta\ge 7\log 2$. The normalization there uses a split-symmetric box and a factor $8N^2$. The conclusion here allows any finite bound along a subsequence, at a much more restrictive sufficient inverse temperature. We make no claim about optimizing this temperature. The full [PC-13161](https://openrsi.foundation/openrsi-physics/commons/p/PC-013161/) classification remains open.

The argument uses [the local gas construction](lowT.md), [the density lemma](density.md) and [the entropy test](test.md). We use the residual field $\alpha$ and physical bubble laws from §2 of the gas construction without any assumptions on infinite column tails. Its geometric argument for a finite wall will be applied only inside a region with two clear layers. The coupling lemma §5 and the flat reference construction §8 do not require a periodic unknown state.

## 1. Locating the plane and clearing the caps

Take a subsequence for (W1) with bound $C N^2$, and minimizing templates. If the signs are constant on a cube about the origin with radius at least a fixed positive fraction of $N$ along a further subsequence, with a common sign $s$, apply (D5) to an interior cube there. With probability tending to one the residual field agrees with $s$ in a cube growing to the whole lattice. Thus $\alpha$ is identically $s$ almost surely. The unique conditional bubble gas identifies the homogeneous phase.

Otherwise, after choosing axes and signs and passing to a subsequence, the split is between heights $k_N,k_N+1$ with $|k_N|=o(N)$, plus above. Use coordinates relative to $(0,0,k_N)$ until §6. Set $L=\lfloor N/100\rfloor$, denote the planar square of radius $r$ by $Q_r$, and let $s_z$ denote the template relative to the split. For $1\le j\le3$ define
$$
 A_j=\{\alpha_{x,z}=s_z:\ x\in Q_L,\ jL\le |z|\le8L\}.
$$
By a cover of both slabs by a bounded number of cubes of radius comparable with $L$ with doubled buffers away from the split, (D5) gives
$$
 \Pr_\mu(A_1)=1-o(1).                                               \tag{W2}
$$
There is a radius $\rho\in[30L,40L]$ with
$$
 {\cal H}(\mu_{V_\rho}\mid D_{V_\rho})\le C'L,                     \tag{W3}
$$
where $D$ is the cylinder limit with split at zero. Indeed use the same monotone coupling to the two homogeneous phases for both laws. This is obtained by taking the prescribed two exteriors in a large box together with constant extreme exteriors and running a common monotone heat bath, then passing to limits. The disagreement probability is bounded by half the sum of deficits from the chosen sign. The total in the enlarged cube is $O(L^2)$ by (W1) and (L15). Average over the radii, then use joint convexity and the bound $4\beta$ per mismatched entering bond for the relative entropy of the two conditional Gibbs kernels.

In all changes of variables below we may retain the spin tail label $\lambda$ indexing the pure Gibbs component $\mu_\lambda$ in the standard extremal decomposition of $\mu$. Indeed each finite flip and (L3) hold within each component. The bounds in (W2) and (W3) are needed only after averaging, with (W3) for the marginal itself.

## 2. A finite record system

On $A_3$ make an auxiliary profile field $\widetilde\alpha$ by keeping the residual field in $Q_L\times[-8L,8L]$ and putting $s_z$ elsewhere. This is a device for recording heights. It need not be a residual field on the entire lattice. Use the bad set and independent decoration scheme (L4)–(L6) for this field, restricting the catalogue **globally** to $m_\Gamma\le L/100$. Its constant $A$ becomes the corresponding translation-invariant sum $A_L^*=\sum_{B_\Gamma\ni0,\,m_\Gamma\le L/100}a_\Gamma$. Only finitely many indices have positive activation probability because their supports must meet the finite positive-cost set.

Let $\delta=10^{-4}$. Call an eight-connected component of the enlarged set movable if
$$
 S\subset Q_{3L/4},\qquad b(W):=|S|+E(W)\le\delta L.             \tag{W4}
$$
Every other component is frozen. Let $I$ be the union of the frozen supports. A record retains the profiles relative to its outer collar and the active indices in it. Its weight $w_L(W)$ is (L7) with $A_L^*$ and the truncated catalogue. The activity estimates (L8) with the same constants hold by exactly the same majorants. The admissible list of movable templates obeying (W4) is finite at fixed $L$, with no dependence on absolute heights.

Here are the details allowing use of §4 of the gas construction inside this window.

* For a movable support $S$, the filled support $H(S)$ lies inside $Q_{3L/4}$. Its collars also lie strictly inside $Q_L$. All vertical switches and faces between these columns occur strictly within the clear caps, in the sense that their absolute heights are at most $3L+1$. Any true residual face of this part has a path out to infinity. Before leaving the window that path from inside the filled support must reach the outer collar, since no face crosses a clear slab there. Likewise every piece in a hole must reach its own collar. Thus the template tests and the connected animal bound apply. The actual exterior piece through the outer collar continues to infinity. Otherwise all the finitely many faces inside the cut and the finite exterior piece together would contradict infinitude. This reasoning cuts only the low portion of the column inside the window. Faces above or below the clear slabs are left alone.
* The deletion and its inverse shift all contents of each hole together in the auxiliary field, including any frozen components there. On the true field perform just the change in the retained window, leaving both distant ends and all other sites alone. These are permissible operations as long as the profiles stay clear on $3L\le|z|\le8L$ and the auxiliary field remains equal to the template beyond. The collar argument then rules out any new finite true face component. For insertion the pre-existing hole contents reach their collars by the same reasoning. For deletion the new flat piece joins them to the outer collar.
* Each such move changes the largest absolute switch height in the affected profiles by at most $20 b(W)$ as an upper increment. For hole shifts use the bound $|h_i|\le E(W)$ from the axial variation. For the inserted profiles use the connected animal of size $\le9|S|+E(W)$ rooted at the outer collar. A deletion makes $S$ flat at a height already present at its collar. In a list of moves the bound at one column is summed just over the filled supports covering it. For this last assertion on insertion, before each insertion the column in $S$ is flat at the outer height. On deletion a column of $S$ might not have that height, but the same normalized animal bounds the difference by $20b(W)$.

For a prescribed legal insertion list $F$ starting from a configuration missing those records, the joint relative density for the residual field and decorations is
$$
  \exp(\Delta)\prod_{W\in F} w_L(W),\qquad
  |\Delta|\le C L^3 e^{-cL}.                                     \tag{W5}
$$
The change is injective by deletion of the specified list. Treat it as a **single** change between the two true residual fields, integrating out all physical bubbles in (L3). Every contributing tuple touches the symmetric difference of the surfaces, which has at most $C L^3$ faces in the core at heights at most $3L+1$. For $m_\Gamma\le L/100$ all its contacts take place where the auxiliary and true fields agree. This follows from its connected support and the distances to the lateral and vertical cuts. Accordingly the small terms agree exactly with the change of (L4), after grouping vertical translates. The larger terms are bounded by (L2) at those faces. The sum of the changes of the auxiliary $e_x$ equals the true change of surface area, since profiles remain clear. All old active factors are unchanged by the common shifts including those of nested frozen components. The cancellation in (L6) gives (W5). For precision, one can partition by the two finite activation lists and the spin assignments affected by the map, using (L3) on each piece. In the insertion direction the preimage is recoverable by the specified deletions. Keeping the physical bubbles fixed as part of this conditioning would invalidate the ratio.

## 3. A safe subset of almost full mass

For any movable list $F$ put
$$
 T(F)=\max_{x}\sum_{W\in F:\,x\in H(S(W))} b(W).
$$
Call it safe if $T(F)\le\delta L$. By (L8), uniformly for a specified $x$,
$$
 \sum_{W:\,x\in H(S(W))} e^{b(W)}w_L(W)\le C,                    \tag{W6}
$$
summing over all movable templates, since there is a site of $S(W)$ within distance $|S(W)|$. No randomness of the reference height is involved.

On $A_1$, if the whole movable list is unsafe, at some $x$ one can select a sublist covering $x$ with total $b$ between $\delta L$ and $2\delta L$. Delete just that list. The height increments keep all intermediate states within $A_3$. Each specified sublist on $A_1$ has probability at most $e^{C L^3e^{-cL}}\prod w_L(W)$ by (W5) on the image of this deletion. Using (W6), expansion over subsets and a union bound over $x$, the probability on $A_1$ of an unsafe movable list is at most $C L^2 e^{-\delta L}$. This is an unconditional upper bound on the intersection, without assuming an exact gas law conditional on $A_1$.

Take as bases all admissible residual fields and truncated decorations in $A_2$ with empty movable list. A base includes the full true residual field after deletion and the remaining activation indices. Write $\zeta$ for its auxiliary profile field. The occupied frozen set $I$ is then the whole enlarged set of this base. At each such base insert any safe, mutually compatible movable list at sup distance greater than one from $I$. The geometric insertion test is automatic off this exclusion neighbourhood. The successive insertion heights stay within $A_3$, since $20\delta<1/2$. All other records retain their relative profiles and indices. The union $\mathcal H$ of the images over these lists is disjoint by uniqueness of the records and the base obtained on deletion. The operations commute by the nesting argument of §4, which uses only the finite planar geometry. Every sample in $A_1$ with a safe movable list belongs to $\mathcal H$, since deleting the full movable list leaves a base in $A_2$. Consequently
$$
 \Pr(\mathcal H)=1-o(1).                                          \tag{W7}
$$

Condition on $\mathcal H$ and disintegrate over the base and the pure label. For each base the relative weight of a safe list versus the empty list is exactly (W5). This follows by integrating the image density over arbitrary measurable sets of bases, including their labels. The reference measure on bases is the restriction of the original joint law to the empty-list base event. It is finite and nonzero since the list catalogue is finite and (W7) holds. All safe lists can be compared to this same event.

Replace this conditional list law by the ordinary finite hard-core gas of all movable records compatible with the base, with weights $w_L$. In that gas the probability of a specified sublist is bounded by the product of weights, by deletion. Thus (W6) bounds the unsafe probability by $C L^2 e^{-\delta L}$ uniformly in bases. The uniform density error on safe lists in (W5) gives total variation error $o(1)$ for this replacement. For the approximating gas we use **formal** insertion on the auxiliary field everywhere, even on the exceptional unsafe lists. This always defines spin profiles. No claim that such exceptional insertions are legal changes of the true residual field is needed.

Finally restore an ordinary physical bubble gas with the auxiliary surface as obstacle, as in §2 of the gas construction. This is defined for any surface by the same small-activity argument. On the shared safe samples the true and auxiliary residual fields coincide in $Q_L\times[-8L,8L]$. Thus (L11) for physical bubbles, summed over fillings as in §6, bounds the error on all of $V_{L/2}$ by $C L^3 e^{-cL}$. The decoration and safety events condition only the residual field and the new coins, so the true conditional bubble law used here is unchanged, also given the pure label. We have constructed a spin law $\bar\mu_L$ with a retained label such that
$$
 \left\|\mathcal L_{\bar\mu_L}(\lambda,\sigma_{V_{L/2}})
        -\mathcal L_\mu(\lambda,\sigma_{V_{L/2}})\right\|_{\rm TV}=o(1).
                                                                    \tag{W8}
$$
This is a joint-law statement. Neither a rate uniform in the pure label nor a comparison of entropy through a total variation error is needed.

## 4. How much of the base can be frozen?

For the base distribution retained in the approximation,
$$
 E\sum_{x\in Q_{L/2}}1_{\{x\in I\}}\left(1+e_x(\zeta)\right)
       \le C L .                                                   \tag{W9}
$$
To see this use the [local test](test.md) at radius $\rho$ from (W3). First sample under the original law, also generating the truncated activations by thinning the independent proposals there. On $A_3$ every residual face relevant over $Q_{3L/4+3}$ is present in the test, since the true component goes to infinity and the clear caps justify truncating the columns. Thus all bad columns there and all activated supports there are covered by the test. For the latter, a support reaching this square has diameter at most $18L/100$ and every required proposal is available. At an interior site the test has at least $2e_x$ slots. Indeed a column with $t>1$ contributes $2t$ slots and a vertical face contributes one at each end. The test includes the columns within one step from any slot, accounting also for diagonal differences.

Every frozen component reaching $Q_{L/2}$ either leaves $Q_{3L/4}$, producing a connected path of length at least $L/4-2$ in the covered part, or has $|S|+E(W)>\delta L$ there. In the second case the test component has at least $\delta L$ columns plus slots. In the first case the same conclusion holds for each interior point by following its own path. On $\mathcal H\subset A_3$ the frozen supports and their costs are unchanged by deletion of the movable records, since a displaced frozen record and its one-step neighbourhood move together. Therefore the left side in (W9) is bounded by the expectation of the test under the original law divided by $\Pr(\mathcal H)$, up to an absolute factor. Use (W3), the exponential moment of the test and (W7). At other sites one may use $e_x(\zeta)\le C L$ deterministically, by the definition of a base and the finite auxiliary window.

## 5. Coupling to a unit translate

For a horizontal coordinate unit vector $g$, compare the approximating law with its translate, including the translation of the entire auxiliary window. Use the same label and the same sampled base, translated for the second law. Conditional on this parameter, use (L11) for the two movable record gases. The template types and weights agree, and the two planar support domains are translated. The obstacle differences are contained in
$$
 O=I\cup(I-g)\cup(\mathbb Z^2\setminus Q_{3L/4-2}).
$$
Exclude a record if its support meets the exterior of its planar domain or is within one of a frozen component. These are local tests for (L11). For all $x$,
$$
 \sum_z1_{\{\zeta_{x,z}\ne\zeta_{x+g,z}\}}
       \le 2 e_x(\zeta)1_{\{x\in I\}} .                            \tag{W10}
$$
Indeed every site outside $I$ is good after removal. This holds even in the auxiliary extension.

We detail the estimates to avoid a cost proportional to the height of a column at a typical unoccupied site. For the first gas let $B_x$ be the sum of $E(W)$ over occupied movable records with filled support covering $x$. The mismatch from its own base in a column is bounded by $t_x(\zeta) B_x$. Outside $I$ this is (L10) starting from a flat column, with insertion in outer to inner order. At a frozen site a movable wall can surround the site, shifting its nonflat profile. Its shift has magnitude at most $E(W)$, and each unit of shift costs at most $t_x(\zeta)$ mismatches. Thus one must retain this extra factor on the frozen set. The conditional second moment of $B_x$ alone is bounded by a constant by (L8) and the product upper bounds for one and two records. The second gas has the translated estimate. For $x\notin O$, the two inserted profiles agree unless a differently occupied record has filled support covering $x$. By (L11) this event has conditional probability at most $C e^{-c\,{\rm dist}(x,O)}$, summing as in (W6) with the additional tilt from (L8). Cauchy–Schwarz gives the same form of estimate for expected column mismatch. For $x\in O$ use the first moments of the two sums, multiply by the corresponding $t_x\le1+e_x$ on frozen sites, and add (W10). Restoring physical bubbles increases this bound by at most a convolution with a summable exponential kernel, by (L11) and the argument of §6 of the gas construction. The convolution is legitimate also for artificial profiles, since that argument uses only the obstacle difference and the conditional physical gases.

Consequently (W9) and the coarse $O(L)$ bound per distant site give a joint coupling with a common label such that
$$
 \sum_{x\in Q_{L/3}}\sum_z
       \Pr_{\rm coupling}(X_{x,z}\ne Y_{x,z})\le C L .             \tag{W11}
$$
The exterior of $Q_{L/2}$ contributes at most $C L^3 e^{-cL}$ by its distance. No union bound over sites was used on the total variation error (W8).

## 6. Removing the approximation on the boundary

Take integer radii between $L/8$ and $L/4$ about the shifted split centre. For at least one such cube the expected number of mismatched entering bonds in (W11) is bounded by a constant. This follows by summing over shells, each site having at most six incident bonds. Return to the original coordinates. These cubes exhaust the lattice in the sense of eventually containing each fixed finite set, because $|k_N|=o(L)$. Resample the inside by the finite-volume Gibbs kernel for each marginal, retaining its label. The two resulting joint inside laws have relative entropy bounded by a constant by joint convexity and the cost $4\beta$ per mismatched entering bond.

By (W8) each resampled joint law is within $o(1)$ in total variation of the **actual** corresponding joint law on that cube. Indeed the resampling is a probability kernel on the label and exterior neighbour spins. The actual pure states and their translates satisfy precisely these Gibbs kernels. The comparison for the translate uses the shifted version of (W8), with all neighbour spins inside its controlled region. For every fixed finite set the relative entropy of the two actual joint marginals is therefore bounded by the same constant by data processing and lower semicontinuity, for example by taking finite measurable partitions first. Increasing finite sets, or equivalently the generating-algebra characterization of entropy, gives
$$
 {\cal H}\left(\int \delta_\lambda\otimes\mu_\lambda\,d\nu(\lambda)
 \;\middle|\;
 \int \delta_\lambda\otimes\theta_g\mu_\lambda\,d\nu(\lambda)\right)<\infty, \tag{W12}
$$
where $\nu$ is the original label distribution. To see the last passage directly, the probability of a joint event can be approximated simultaneously under both laws by events involving the label and finitely many spins. The binary entropy bound already implies absolute continuity. Disintegrate this absolute continuity over the common label. Distinct extremal Gibbs states are mutually singular, as seen by their different tail limits of conditional expectations on some local function. Hence $\mu_\lambda=\theta_g\mu_\lambda$ for almost every label. Apply this to both planar generators. In particular $\mu$ is horizontally invariant.

## 7. Identifying the law

There is a short identification that needs no general classification theorem for periodic states. In (W8) choose a uniform independent $x\in Q_{L/8}$ and inspect any fixed finite block about $(x,0)$ in **original** coordinates. This lies in the comparison region for large $N$. By horizontal invariance the true block law is independent of $x$. By (W9) the probability of a frozen site within horizontal distance $r=\lfloor L^{1/4}\rfloor$ of $x$ is $O((1+r)^2/L)$. Otherwise the base throughout this square is flat at one common height $h$, expressed in original coordinates.

Compare the approximating gas there with that of the infinite flat state $D_h$. For the same list of movable types in the two gases, (L11) controls the effect of the frozen sites and the edge of the window by $Ce^{-c r}$ near $x$. We give the details of the different catalogues. First sample the base, label and observation column, determining $h$. Then sample the occupations of the omitted types from their marginal in the complete $D_h$ gas and condition that gas on them. The retained types obey (W4) and the truncated decoration list. Horizontal invariance of $D_h$ follows from the constant base and uniqueness of the two gases. Types outside the planar domain are distant unless their filled support or exclusion neighbourhood reaches far inside it. An occupied omitted record within distance $r/2$ of $x$ **by its filled support**, including those with support outside the domain, has $\ell(W)\ge c_\delta L$. Indeed it must violate the mass cutoff, contain a large decoration, or span a distance of order $L$. Its probability summed over that square is at most $C L^2 e^{-c_\delta L}$ by (L8) and the anchor bound.

For the retained common types the weights in the two gases differ only by the constant $A$ in (L7). Its missing tail is $\le C e^{-cL}$ by (L5). In every compatible list the sum of $E$ for the retained types is bounded by $C L^3$ since the supports are disjoint and (W4) holds. Consequently conditional on the omitted types the density change after normalization costs at most $\exp(C L^3 e^{-cL})$ in either direction. Apply (L11) at the common weights with the additional obstacles from the omitted records. Outside the exceptional event these are at distance at least $r/2-1$ from $x$. By (W6) with the larger available tilt, differing occupied records whose filled support meets $Q_{r/4}(x)$ have probability at most $C(1+r)^2 e^{-c r}$. Thus the auxiliary profiles agree there, including the base height, except with probability tending to zero. Restoring bubbles by (L11) gives agreement on each fixed block with probability tending to one. All errors are uniform in the absolute height.

The block law is therefore approximated by mixing $D_h$ over the sampled heights, using an arbitrary height on the exceptional base event. The same height distribution works simultaneously for each fixed block. Compactify the integer heights by two ends. The family extends continuously to these ends with values $\pi^\mp$ at $h\to\pm\infty$, by (L15) and monotone coupling to the corresponding homogeneous state. Take a subsequential limit of the mixing distributions.

By horizontal invariance the deficit sum on the vertical segment $[-N,N]$ relative to the chosen split $k_N$ is bounded by a fixed constant after dividing the original bound by $(2N+1)^2$. Pass to a subsequence where $k_N$ has a finite or infinite limit in the compactification. By Fatou the full vertical deficit relative to that limiting template has finite sum. Each component deficit is nonnegative. Here $m>0$ follows already by counting the homogeneous plus bubbles enclosing the origin as in §2 of the gas construction,
$$
 1-m\le 2\sum_{s\ge1}3(2s+5)^3\,48^{2s} e^{-2\beta s}<1 .
$$

For a constant limiting template only its own homogeneous state can have finite sum. For a finite limiting split $k$, neither homogeneous phase can occur. A state with height $h$ contributes at least $2m|h-k|-C$ to this sum by (L15), since the signs differ for $|h-k|$ levels and the depth error is summable uniformly in $h$. Hence the height has finite first absolute moment.

Conversely, (L15) bounds the full column cost relative to the zero split by $C+2m|h|$ for every height $h$. Averaging and multiplying by the horizontal area gives (W1). For either homogeneous phase the minimum cost is zero. This proves the theorem.

## Checks and scope

The [finite regression tests](check_window.py) cover collars on every eight-connected subset of a four-by-four square, switches of nonflat frozen profiles, and all compatible raw and residual assignments on a two-by-two-by-two cube. [Recorded output](check_window.txt) includes cases where omitting the switch count would be wrong. The infinite-volume gas comparison, density lemma and entropy passages are analytic arguments. None follows from finite enumeration.
