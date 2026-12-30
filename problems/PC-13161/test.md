# A local test for a finite axial window

Use the notation, finite-cylinder references $D_M$, limit $D=D_0$, and bounds of [lowT.md](lowT.md) §§2–4,8–9. All norms here are sup norms. Take $\beta\ge10^5$, $L$ a large integer, $Q_L=[-L,L]^2\cap\mathbb Z^2$ and $V_\rho=[-\rho,\rho]^3\cap\mathbb Z^3$. We give a test built from spins of $V_\rho$ and independent auxiliary coins, with $30L\le\rho\le40L$. Whenever

$$
 H(\mu_{V_\rho}\mid D_{V_\rho})\le C L,                               \tag{T1}
$$

its expectation under $\mu$ is $O(L)$. No assumption about the global geometry of the remaining surface of $\mu$ is needed for this expectation.

## Finding a radius

For a Gibbs law $\nu$ let $d^\nu_{x,k}=m-s_k\nu(\sigma_{x,k})$, where $s_k=+1$ for $k\ge1$ and $-1$ otherwise. If $\sum_{V_{41L}}d^\mu\le C L^2$, some radius in the stated interval satisfies (T1). Indeed (L15) gives the same sum bound for $D$. Couple both laws between $\pi^-$ and $\pi^+$ by common monotone heat baths in increasing boxes, using their own sampled exteriors and the two constant exteriors, and take a joint limit. Their disagreement probability at each site is at most $(d^\mu+d^D)/2$, using the upper extreme for positive levels and the lower extreme otherwise.

For each radius use just this coupling of the exteriors. Joint convexity bounds the entropy of the inside marginals by the mean relative entropy of the two finite Gibbs kernels. A differing exterior spin costs at most $4\beta$ per crossing bond, by comparing the two exponents and the two log normalizers. Each exterior ring has bounded bond multiplicity and different radii have disjoint exterior rings. Averaging over the interval proves (T1).

## Construction and deterministic coverage

Take the plaquettes of broken bonds with both endpoints in $V_\rho$. Retain those connected by common-vertex adjacency to a plaquette whose bond has an endpoint of norm at least $\rho-2$. In the inner cube $V_{\lfloor\rho/2\rfloor}$, using bonds with both endpoints there, give every retained vertical plaquette one slot at each incident column. Where a column has at least two retained horizontal plaquettes in this inner cube, give **each** of these horizontal plaquettes two slots at that column.

Start the test set with all columns at distance at most one from a slot. Independently at every slot of column $x$ and for every $\Gamma$ with $x\in B_\Gamma$ and $m_\Gamma\le L/100$, add the entire $B_\Gamma$ on a coin success of probability $1-e^{-a_\Gamma}$. Coins can be indexed by column, slot number and $\Gamma$, with the slots ordered given the spins. For a component $A$ in eight-neighbour adjacency let

$$
 u(A)=|A|+\#\{\text{all slots based in } A\},\qquad
 Y=\sum_{A:\ u(A)\ge\delta L}u(A),\qquad\delta=1/10000 .
$$

Only the component total is tested against the threshold. All slots count, including ones with no successes. The test is bounded at each fixed $L,\rho$ by the number of possible inner slots and the finite neighbourhood reachable by the cutoff. Countably many coin indices cause no issue by monotone approximation.

For the coverage statement, fill finite physical bubbles as in (L) §2. Suppose on $Q_L$ that the residual spins $\alpha$ agree with $s_k$ throughout $3L\le |k|\le8L$. Use their profiles on $[-8L,8L]$ continued by $s_k$ outside. Compute $t_x,D(x,y),e_x$ and badness from these profiles in the interior. All differing edges of these profiles in the window are actual residual edges. Each such plaquette lies in the inner cube and is retained, by following its infinite path of broken bonds until the outer strip. At a column $x\in Q_{L-1}$ we therefore have at least

$$
 2(t_x-1)+\sum_{y\sim x}D(x,y)=2e_x
$$

slots. A multiple-cut column itself has slots. An unequal pair of diagonal neighbours forces an unequal axial pair on a two-step path through the unit square. Thus every bad column of $Q_{L-1}$ is covered, including those with no slots of their own. For decorations supported inside $Q_{L-1}$ under the mass cutoff, use the first $2e_x$ slots at each support column to make the upper proposals of (L) §3. Independent conditional activations with the indicated upper probabilities are realized by thinning the successful proposals. Every such activated support is covered. In particular any support of mass at most $L/100$ meeting $Q_{3L/4+3}$ fits inside $Q_{L-1}$ for large $L$, by its diameter bound $18m_\Gamma$. A connected set covered in this way with at least $\delta L$ columns plus available slots lies in a counted test component.

## Exponential moment of the reference

We prove, with constants independent of $L,\rho$,

$$
 \log E_D e^Y\le C L^2 e^{-cL}.                                      \tag{T2}
$$

Work first under $D_M$ with $M>2\rho$, using the decorated finite records of (L) §8. The test coins are **fresh and independent** of the hidden decorations of these records. For simultaneous distinct records $W$ and distinct physical bubbles $C$, (L14) bounds the probability by the product of their weights $w_M(W)$ and $e^{-2\beta |C|}$.

Use a record of mass $s=\ell(W)$ with anchor set $S(W)$, or a physical bubble of mass $s=|C|\ge\rho/4$ meeting the inner cube with anchor set the columns incident to its plaquettes. The size of either anchor set is at most $2s$. A retained inner bubble plaquette requires such a large bubble, since a path in the same component reaches the outer strip. Each slot can be assigned to one of these objects as follows.

* A residual vertical plaquette is charged to the record containing both incident columns. A multiple-cut residual column with $t\ge3$ uses at most $2t\le3(t-1)$ slots at its own record.
* Bubble plaquettes use their own slots. A single residual horizontal cut with slots has a retained horizontal bubble partner in that column. Assign its two slots to a reserved pair on one such bubble plaquette.

A record needs at most $3E(W)$ possible slots by the internal energy sum in (L) §4. A bubble needs at most four per plaquette, including the reserved pairs. Thus $4s$ slots suffice in either case. The possible slot columns are fixed by the object, since vertical translations of records preserve their projected cuts and differences. Give each possible slot its own fresh test coins. Given the spins and hidden records, match the actual slots injectively to the possible slots without looking at coin values. This realizes the desired independent test law. Including successes at unused slots only enlarges the covering sets.

At any specified anchor column the sum of object weights multiplied by $e^{129s}$ is at most one. For records use (L8) and §9 with $\beta/512\ge129$. For bubbles the marked face at that column has at most $100s$ height and orientation choices since the bubble meets the inner cube and $s\ge\rho/4$. The remaining animal count is at most $e^{8s}$, giving a sum bounded by $\sum_{s\ge1}100s e^{-(2\beta-137)s}$.

Enlarge an object by the list of its successful slot–index pairs, counting an index again if successful at a different slot. Give it mass $l=s+\sum m_\Gamma$ and weight equal to the old weight times $\prod a_\Gamma$ over the list. Its footprint consists of the one-step neighbourhood of its anchor set and the listed supports. The footprint contains at most $18l$ columns. The total list weight factor tilted by $e^{128\sum m_\Gamma}$ is bounded by $\exp(4s A_\beta^*)\le e^s$ by (L5) and §9. If the footprint contains a specified column then an anchor lies within $18l$ of it, with at most $1600l^2$ choices. Thus the sum of enlarged weights with mass $l$ through a specified column is at most

$$
 1600l^2 e^{-128l}\le e^{-118l}.
$$

Join enlarged objects whose footprints overlap or touch as eight-neighbours. Consider the actual objects contributing slots, keeping one enlarged object per base. Their clusters cover the test components and all slots. At total mass $l$ a cluster covers at most $18l$ columns and $4l$ slots. Consequently $Y$ is at most the sum of $22l$ over actual maximal clusters of mass $l\ge\delta L/22$ with footprint meeting $Q_\rho$.

For completeness the sum of product weights of connected lists of mass $l$ with such a root location is at most $C L^2 e^{-100l}$. Use an ordered rooted spanning tree. The number of tree shapes together with positive node masses summing to $l$ is at most $\sum_{k=1}^l4^{k-1}\binom{l-1}{k-1}=5^{l-1}$. Choose a root column in $Q_\rho$. At each node of mass $j$ with $b$ children, order them by the parent attachment column, with fixed rules for ties. The nondecreasing list of attachments costs at most $\binom{18j+b}{b}\le2^{18j+b}$, and the child columns have at most $9^b$ offsets. Apply the specified-column estimate recursively. These factors cost at most $(5\cdot 2^{19}\cdot9)^l\le e^{18l}$ in addition to the root location.

Expand the product of $1+(e^{22l}-1)$ over the qualifying actual maximal clusters. Distinct clusters use disjoint lists of bases and distinct coin trials. Their simultaneous probability is bounded by the product of enlarged weights using (L14) and requiring just the listed successes. Dropping compatibility after this bound, the sum over unordered cluster selections is bounded by the exponential series. Hence

$$
 \log E_{D_M} e^Y
 \le C L^2\sum_{l\ge\delta L/22}e^{-78l}.
$$

The local spin limit of (L) §8 at fixed $L,\rho$ proves (T2) because the independent coin average of $e^Y$ is a bounded function of the finitely many spins. Finally (T1) is unchanged by adjoining the same independent coins. The entropy inequality yields $E_\mu Y\le C L+\log E_D e^Y=O(L)$.
