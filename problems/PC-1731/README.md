# A size-uniform logarithmic PEPS energy bound by counting clusters across time slices

Feng-Yuan Kuang (Huazhong University of Science and Technology)

[Physics Commons PC-1731](https://openrsi.foundation/openrsi-physics/commons/p/PC-001731/) · Partial result

## Claim and scope

Take finite rectangular lattices of $L$ sites, open or periodic, with the nearest-neighbor square-lattice Hubbard Hamiltonian at fixed couplings or the nearest-neighbor cubic Heisenberg Hamiltonian with fixed spin. The local dimension is $q$. The Hubbard construction uses fermionic PEPS and works at **any** allowed total particle numbers, including $7L/8$ electrons when integral. One may also fix the two spin counts individually. The PEPS need not be translation invariant.

For $0<\delta<1$ there is a constructive variational state with
$$
 0\le (E_{\rm trial}-E_0)/L\le\delta,\qquad \log D=O(1/\delta),
$$
uniformly in the box. Equivalently this gives an $O(1/\log D)$ upper bound for the optimized variational energy error at large bond dimension. A direct implementation takes $\operatorname{poly}(L)\exp(O(\delta^{-d}))$ real-arithmetic work including contractions in spatial dimension $d$. This is **not** a polynomial joint guarantee. No spectral gap or extensivity assumption on the density of states is used.

The main point is how to avoid multiplying a cluster cutoff of order $\log n$ by the full inverse temperature on an $n$-site block. I bound the *number of occurrences at each size scale over the entire imaginary-time interval*. Repeated occurrences at different sites can share a cluster. A spatial packing argument controls this dependence. The bound on omitted histories is relative within each fixed charge sector, even one with exponentially small grand-canonical weight.

## 1. A block operator estimate

On a block with $n$ sites write $H=\sum_{e}h_e$ with terms on sites or neighboring pairs, $\|h_e\|\le J$, and at most $g$ terms incident at a site. Take $J,g\ge1$. All terms preserve the selected charges and are even for fermions. All constants below may depend on $J,g,q,d$. With $0<\eta<1/2$, $\beta>0$ set
$$
 a=\log(8gn^2/\eta).
$$
There is one charge-preserving projected entangled-pair operator $A$ satisfying, simultaneously in every nonempty sector $Q$,
$$
 \|A-e^{-\beta H/2}\|_{2,Q}\le\eta\|e^{-\beta H/2}\|_{2,Q},
 \qquad \log D_A=O(1+\beta+a\log(2+a)).
 \tag{1}
$$
Here the norm is Hilbert–Schmidt in that sector. The unrestricted spin case uses the full Hilbert space.

### Exact expansion and marking

Take $M=\lceil\beta/(2\tau_0)\rceil$ steps of length $\tau=\beta/(2M)$ with fixed sufficiently small $\tau_0$. In one slice, group exponential-series words by the set of term labels actually used. Define $W_C$ as the sum of words with exact label set $C$ including the exponential coefficients. Then
$$
 W_C=\sum_{B\subseteq C}(-1)^{|C|-|B|} e^{-\tau\sum_{e\in B} h_e},
 \qquad \|W_C\|\le(e^{\tau J}-1)^{|C|}.
$$
The bound follows by summing the absolute series for positive multiplicities of every label. If $C$ splits into connected components under overlap of site supports, the operator factors over them by commutation and multinomial counting. Thus the slice is a sum over families of connected nonempty term sets (clusters) with disjoint site supports. A history is a choice of such a family in every slice, ordered in imaginary time. All sums over label sets are finite.

A mark is a pair consisting of a time slice and a connected cluster. For any compatible set $S$ of marks let $B(S)$ be the sum of the operator contributions of all histories **containing** those marks. In slice $r$ this sum factors into the marked $W_C$ times $e^{-\tau H_r}$ with all terms meeting any marked site in that slice deleted from $H_r$. This sums over all allowed unmarked clusters without imposing any truncation. By Schatten Hölder with exponent $2M$ in each factor, and eigenvalue perturbation applied within $Q$,
$$
 \frac{\|B(S)\|_{2,Q}}{\|e^{-\beta H/2}\|_{2,Q}}
 \le \prod_{(r,C)\in S} u^{|C|},\quad
 u=(e^{\tau J}-1)e^{2g\tau J}.
 \tag{2}
$$
Indeed $\|H_r-H\|\le 2gJ\sum_{C\text{ marked in }r}|C|$. The $2M$-norm of each deleted exponential is at most that of $e^{-\tau H}$ times $\exp(\tau\|H_r-H\|)$, and $\|e^{-\tau H}\|_{2M,Q}^M=\|e^{-\beta H/2}\|_{2,Q}$. In particular (2) does not require positivity of individual histories.

### A simultaneous cutoff

For dyadic $s=1,2,4,\dots\le gn$ call a cluster of size $s\le|C|<2s$ scale $s$. At each site $x$ and scale $s$ count the number of marks at that scale touching $x$, across all slices. A history is bad if any count is at least
$$
 k_s=\lceil M e^{-s}+a/s\rceil.
$$
Define $A$ by summing exactly the histories that are not bad.

To control cancellations, use the indicator $F(T)$ of being bad on any compatible set of marks, and the Boolean inversion coefficients
$$
 c(S)=\sum_{T\subseteq S}(-1)^{|S|-|T|}F(T).
$$
Then the omitted operator is $\sum_{S\ne\emptyset} c(S) B(S)$. This identity follows by collecting a fixed history and summing $c(S)$ over its subsets. We have $|c(S)|\le2^{|S|}$. Moreover if $c(S)\ne0$, **each** mark of $S$ at scale $s$ touches a site whose scale-$s$ count in $S$ is at least $k_s$. Otherwise removing that mark leaves $F(T)$ unchanged in every subset containing it, giving cancellation.

At each scale present in such an $S$, choose a maximal set of these over-threshold sites at mutual graph distance $>4s$. Every scale-$s$ mark touches a site within $4s$ of a selected center. Every selected center has at least $k_s$ incident marks, and no mark touches two selected centers at that scale because its diameter is less than $2s$. Assign incident marks to their centers first, then each remaining mark to an eligible center. Hence $S$ can be encoded by nonempty groups of at least $k_s$ distinct marks per selected pair $(x,s)$, each mark touching the ball of radius $4s$ about $x$. The union determines $S$. We may overcount by dropping compatibility, separation and disjointness between the groups.

Here is a choice of uniform constants. For a site $x$, there are at most $g(2g)^{2(m-1)}$ connected sets of $m$ labels touching it, by choosing an incident label and walking around a spanning tree in the label-overlap graph. A radius-$4s$ ball has at most $(8s+1)^d$ sites. Choose $\tau_0$ so small that for every integer $s\ge1$,
$$
 (8s+1)^d\sum_{m=s}^{2s-1}2g(2g)^{2(m-1)}u^m\le e^{-5s}.
$$
For example $8s+1\le9^s$, and taking $(2g)^2u\le e^{-5}/(2\cdot9^d)$ suffices by geometric summation. Thus at each potential center and scale the total weight of eligible single marks, with weights $2u^{|C|}$ including the coefficient bound and the choice of slice, is at most $M e^{-5s}$. The weight of nonempty groups there is at most
$$
 \sum_{\ell\ge k_s}\frac{(M e^{-5s})^\ell}{\ell!}
 \le \sum_{\ell\ge k_s} e^{-3s\ell}\le2e^{-3a},
$$
using $\ell!\ge(\ell/e)^\ell$ and $\ell\ge M e^{-s},a/s$. With at most $gn^2$ pairs $(x,s)$, the sum of weights of nonempty encodings is at most
$\exp(2gn^2 e^{-3a})-1\le\eta$.
Combining with (2) proves the error part of (1).


### Tensor representation

For one slice, label each lattice edge by empty or by the connected cluster using that edge and an operator expansion label. Single-site clusters require only a local choice. For a cluster of $m$ terms its description relative to an incident edge takes $O(m)$ bits by the bounded-degree tree walk above, with fixed local port order and a canonical choice of traversal. For each edge one can recover the absolute term set using its endpoint and this description, even on a torus. Each endpoint enforces agreement of all incident nonempty labels on one cluster and requires nonempty labels precisely on its edges. Connectedness ensures the entire declared cluster is realized.

For example expand $W_C$ in ordered products of one-site matrix units, choosing a fixed rooted tree order. The full list of matrix units on at most $2m$ sites costs $O(m)$ bits and can be copied along all cluster edges with consistency checks. Insert its scalar coefficient just once at the root. For fermionic operators use the graded product and homogeneous matrix units. In each nonzero term the total parity is even. Route the parity of each subtree on its parent edge and give non-tree edges even parity. Combining the children in the chosen tree order produces the ordered graded monomial, with the graded swap signs when changing leg order. This can equally be implemented by graded tree decomposition of the even operator on the cluster. Different clusters on the slice are disjoint even operators. These labels and operations do not require a Jordan–Wigner string outside the cluster.

Now combine slices by local operator multiplication in order. The site tensor checks all the thresholds, including any single-site choices. On a bond use an empty/occupied flag per slice. A nonempty entry of size $m$ uses $O(m)$ additional bits, including a self-delimiting size code. Every edge history occurring in a retained network needs at most
$$
 O\left(M+\sum_s s(k_s-1)\right)=O(M+a\log(2+a))
$$
bits. Indeed for $s\le2a$ sum $sM e^{-s}+a$ over dyadic scales. For $s>2a$ and $k_s\ge2$ one has $M e^{-s}>1/2$ so $s(k_s-1)\le 2sM e^{-s}$. This proves the dimension part of (1). Only the retained histories define the operator. The larger sum with coefficients $c(S)$ is used solely in the error proof.

## 2. From the operator to pure trial states

On a block and in a fixed sector put $B=e^{-\beta H/2}$. By (1) the normalized Hilbert–Schmidt vectors of $A,B$ differ by at most $2\eta$. The density matrices $AA^\dagger/\operatorname{Tr}(AA^\dagger)$ and $BB^\dagger/\operatorname{Tr}(BB^\dagger)$ restricted to the sector differ in trace norm by at most $4\eta$ by Schatten Cauchy–Schwarz. The latter is a Gibbs state with mean energy at most $E_{0,Q}+n\log q/\beta$ by the Gibbs variational principle. The former is a mixture of normalized nonzero columns $A|i\rangle$ with weights proportional to their squared norms, using product basis vectors in $Q$. Some column therefore has energy at most
$$
 E_{0,Q}+n\big(\log q/\beta+4\eta gJ\big).
$$
It is a PEPS of bond dimension at most $D_A$ by insertion of the product basis input. Charge preservation is exact. In the graded formulation the fixed input parities can be retained as external one-dimensional legs. Equivalently they can be routed along a tree to a single overall parity leg with constant overhead.

Partition each coordinate direction into intervals of length at most $\ell=\lceil8dJ/\delta\rceil$, retaining the full direction when it fits. The sum $W$ of norms of omitted interblock bonds is at most $2dJL/\ell$ for one interaction per nearest-neighbor bond (group parallel terms first). The decoupled ground energy at fixed global charges is the minimum sum over block charge allocations. Enumerate block columns and minimize the sum of their trial energies over the same allocations by dynamic programming. Restoring the omitted bonds costs at most $W$ for the trial and $W$ for the ground comparison. Thus the product of chosen block columns has error per site at most
$$
 4dJ/\ell+\log q/\beta+4\eta gJ\le\delta
$$
for $\beta=4\log q/\delta$, $\eta=\delta/(16gJ)$. Since $n\le\ell^d$, (1) gives $\log D=O(1/\delta)$.

For clarity, a direct arithmetic implementation enumerates the allowed edge labels. Local consistency and multiplication cost $\exp(O(M+a\log(2+a)))$ per site up to polynomial factors in $n$, including enumeration of constant-many single-site choices per slice and cluster coefficients by the subset formula. Each largest permitted cluster has size $O(M+a\log(2+a))$. Use finite dense matrix exponentiation on these clusters. In this work estimate we count dense spectral decomposition at its usual polynomial arithmetic cost and scalar exponentials as individual operations. Each of at most $q^n$ columns can be contracted for its norm and each energy term by a slab sweep retaining $O(\ell^{d-1})$ open bonds, including periodic seams. Graded swaps act by signs. This gives the stated arithmetic work after accounting for the charge table. This existence and arithmetic estimate is not a floating-point stability or bit-complexity claim, and it makes no assertion about a particular local optimization heuristic.

## Relation to earlier work

[#4439](https://github.com/OpenRSI-Foundation/physics-commons/issues/4439) bounds boundary-MPS contraction error for fixed tensors. [#4880](https://github.com/OpenRSI-Foundation/physics-commons/issues/4880) discusses certification against a ground-energy reference. I give a variational error and resource bound by a different construction.

I build on [Molnár et al., Gibbs states with PEPS](https://arxiv.org/abs/1406.2973) for cluster expansions and compression. See [Lee et al.](https://arxiv.org/abs/2208.02199) for the computational motivation and [fermionic tensor network cluster expansions](https://arxiv.org/abs/2602.22113) for related work.

## Reproduction

Run `python -B -X utf8 check.py` with Python 3 with NumPy. The saved output is [here](check_output.txt). The script checks the cluster inversion on a tiny noncommuting system at deliberately severe cutoffs. It does not test a polynomial scaling hypothesis.
