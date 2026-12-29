# One thermal switch sheet per line gives a five-dimensional passive memory

Feng-Yuan Kuang (Huazhong University of Science and Technology)

[PC-1406](https://openrsi.foundation/openrsi-physics/commons/p/PC-001406/) · Research extension · Not independently refereed

## Result and comparison

The distinction between passive lifetime after encoding and equilibrium correlations in [Brown et al.](https://arxiv.org/abs/1411.6643) was addressed in six spatial dimensions by Denis Titov [#353](https://github.com/OpenRSI-Foundation/physics-commons/issues/353), [full proof](https://github.com/DTitovAI/physics-commons-research/blob/796075c773272c74cdd988501091cdac7578a62a/pc-1406/proof.md). We retain that work's switch mechanism, syndrome decoder, CSS entropy identity and conditional replica method. The new step here is to **share a sheet between a whole line of checks**. This changes both the defect law and the geometry of replica connections. Below we control these dependencies without assuming independent switches within a line.

On a five-dimensional periodic lattice of side $L$, a fixed finite set of commuting bounded local interactions at inverse temperature one and primitive single-qubit thermal noise give, for suitable encoding, storage of six qubits with logical failure probability at most $e^{-cL}$ up to $e^{cL}$. For the unrestricted Gibbs state and arbitrary disjoint register sets,
$$
I(A:C\mid B)\le K(1+|A|+|C|)^2 e^{-c'\operatorname{dist}(A,C)}.
$$
For maximally mixed logical input, initialization costs $\Theta(L^4)$ in relative entropy versus $\Theta(L^5)$ in #353. The initialization is still highly atypical. We offer no equilibrium-preserving encoder, three-dimensional memory, or proof of minimal dimension.

## 1. Geometry and weights

On the slice $x_5=0$ put the four-dimensional toric code with one qubit per square, $X$ checks at edges and $Z$ checks at cubes. There are eight check types anchored per cell. For each type and fixed $(x_2,x_3,x_4)$ put a square Ising torus in $(x_1,x_5)$. Its $L$ sites on $x_5=0$ control the corresponding $L$ checks individually. The opposite row $x_5=\lfloor L/2\rfloor$ carries 80 additional bits per site. These choices require a bounded number of qubits per cell.

Use diagonal spins $\sigma=\pm1$, $Q=2^{2048}$, $t=1-2^{-12}$, and on the bit row use independent conditional probabilities $r_+(0)=3/4$, $r_+(1)=1/4$, $r_-(0)=r_-(1)=1/2$. Define $H$ as minus the sum of logs of the following commuting positive factors:

* $Q^{\sigma_v\sigma_{v'}}$ per sheet bond,
* $2^{-16\sigma_v}\prod_{j=1}^{80}r_{\sigma_v}(z_{vj})$ per bit-row site,
* $1+t g_a S_a$ per check, $S_a$ its Pauli and $g_a$ the indicator of plus at the controlling site.

The row factor can equally be split into one field and individual bit bonds. There is a uniform gap since the joint local maxima (grouping each row site with its bits) are simultaneously attained and the list is finite. Indeed $(3/2)^{80}>2^{32}$ makes plus and all-zero bits optimal, and the ground data space is the code of dimension $2^6$ by cellular homology. Summing bits at inverse temperature one instead favors minus by $2^{32}$ per row site. A specified check sign changes the spin likelihood ratio at its site by at most $2^{13}$.

## 2. Sheet bounds uniform over all external signs

Condition on **any** assigned check signs, even ones not arising from data. After summing bits, the product of the two rows of external weights varies by a factor at most $2^{45L}$. Set $u=Q^{-2}=2^{-4096}$, $\lambda=2^{-4000}$, $s=\lfloor L/16\rfloor$. Form connected components of the dual domain walls, keeping degree-four intersections joined. Call a sheet regular if all lengths are less than $s$. Each such even component of length $\ell$ lifts to a planar box and is the boundary of a bounded binary filling there. The filling fits in a box with at most $\ell+3\le 2\ell$ sites per side. Flipping all these fillings modulo two leaves a constant background. Denote the regular sectors by $P,M$ for plus and minus.

Without either field row the wall law is proportional to $u^{|\mathrm{walls}|}$ on even graphs conditioned on zero homology. In the unconditioned even graph law a specified component costs at most $u^\ell$ by deletion. There are at most $L^2 4^\ell$ possibilities by closed Euler walks. Nonzero homology requires a component of length at least $L$, so conditioning costs a factor at most two for large $L$. Irregular probability even with both rows is at most
$$
2^{45L+1} L^2(4u)^s/(1-4u)=O(e^{-c_1 L}).
$$
Within either regular sector, deleting any specified collection of distinct components by flipping their fillings is injective and preserves the background. Both rows together cost at most $2^{90\ell}$ per removal. Thus the joint probability is at most $\lambda^{\sum\ell}$.

For any set $J$ of sites on a sheet let $W_J$ sum the lengths of components whose boxes contain any site in $J$. Counting a walk start near any such site gives at most $|J|(4\ell+9)^2 4^\ell$ possibilities. Expanding the product over candidate components with factors $1+(2^{24\ell}-1){\bf1}_{\mathrm{present}}$, and using joint deletion gives
$$
\mathbb E[2^{24W_J}\mid \mathcal E]\le
\exp\left[|J|\sum_{\ell\ge4}(4\ell+9)^2(4\cdot2^{24}\lambda)^\ell\right]\le e^{|J|/1000}.
$$
Here $\mathcal E$ is either $P$ or $M$. The last sum is dominated by twice its first term. At most $2W_J$ sites of $J$ differ from background if $J$ lies on one row.

Take $J$ the bit row. In $P$ with probability at least $1-e^{-c_2L}$ we have $W_J<L/16$. Reversal of every spin on this event gains at least $2^{32(3/4)L-13L}=2^{11L}$ and sends the configuration injectively to $M$. Conversely every configuration in $M$ maps to $P$ with loss at most $2^{45L}$. Thus uniformly in signs
$$
2^{-45L-1}\le\Pr(P)\le 2^{1-11L},\qquad \Pr(M^c)=O(e^{-c_3L}).
$$
Conditional on $P$, a possible one-spin exit has exponentially small probability. If all lengths are below $s/16$, a flip toggles four edges touching at most four components, with new total length below $s$. Their old and new fillings and the flip lie in a proper local box, leaving the background unchanged away from it. A length at least $s/16$ is exponentially unlikely by deletion.

## 3. Storage despite dependent check weights

Prepare the joint Gibbs syndrome and sheet law conditioned on all $8L^3$ sheets lying in $P$. Given the signs the sheets are independent, so the bounds above prove the entropy cost by taking minus the log of this event probability. Equal logical degeneracy makes this exactly the relative entropy for maximally mixed logical input. For other inputs, encode into the syndrome subspace by the inverse of the decoder's Pauli correction, using the sampled syndrome. Only the current syndrome is needed at readout.

The two syndrome types are independently weighted zero-homology even graphs in the primal and dual four-dimensional torus. These are the images of the square boundary maps, as in #353. **Within** one graph the edges no longer have independent fugacities. Define weights also for arbitrary assignments by summing the sheets in $P$. If $J$ currently satisfied checks are changed to violated, the weight ratio is
$$
\mathbb E_{\mathrm{old}}\prod_{a\in J}(1-tg_a)/(1+tg_a)
\le 2^{-12|J|}\prod_{\mathrm{sheets}}\mathbb E_{\mathrm{old}}2^{24W_{J\cap\mathrm{sheet}}}
\le (2^{-11})^{|J|}.
$$
Here an active check costs at most $2^{-12}$, and the inactive sites on its row are covered by the small boxes. This estimate is uniform in the other checks.

Consequently in the weighted ensemble of all even graphs any specified connected component of length $j$ costs at most $2^{-11j}$ by comparison with its deletion. There are at most $L^4 8^j$ Euler walks. Homology conditioning again costs at most two. A defect component of length at least $\lfloor L/100\rfloor$ in either graph is exponentially unlikely. For shorter components use deterministic bounded-box fillings as corrections. A single square flip connecting good syndromes changes only fillings meeting the toggled square through the affected components. The changed fillings together with the flip form a closed surface in a contractible box of side at most $2\lfloor L/100\rfloor+6$, hence a stabilizer. This applies dually to both Pauli types, as in the [four-dimensional memory mechanism](https://arxiv.org/abs/0811.0033).

Use exactly the local thermal prescription of #353. Each single-site $X,Z$ proposal $P_0$ has rate one, with jump operators $\sqrt{\min(1,e^{-\Delta})}P_0\Pi_\Delta$ where $\Pi_\Delta$ resolves $P_0 H P_0-H$, and Hamiltonian part $H$. These local projectors commute with $H$. Rates have a size-independent positive lower bound and detailed balance holds. The faithful stationary state and the dissipation identity imply any undamped Heisenberg eigenoperator commutes with all jumps and thus all single-site Paulis, proving primitivity. On definite syndrome and sheet sectors jumps are Pauli updates with input-independent rates. The comparison process reflecting attempted exits from all-$P$ is stationary under the prepared classical law. Uniformizing its $O(L^5)$ proposal rate and coupling until first attempted exit bounds the probability of exit or a bad syndrome before time $T$ by $(1+T)\mathrm{poly}(L)e^{-c_4 L}$. The physical dynamics has no reflection. A sufficiently small $c>0$ gives the claimed lifetime, also for a logical system entangled with a reference.

## 4. Equilibrium connections can return to the same sheet

In equilibrium form two classical models, one per CSS type. Give every data square an independent uniform base sign and use all the sheet factors of that type, replacing each check by the product of its incident signs. For a region with data squares $R$ and sheet observations $W_X,W_Z$, the entropy equals
$$
H_X(x_R,Y_{W_X})+H_Z(x_R,Y_{W_Z})-|R|\log 2.
$$
The derivation in #353 only needs separation **between types**. In the Pauli expansion a term survives partial trace precisely if both its X and Z parts separately vanish outside $R$. In each retained classical block the two surviving data operators commute, diagonal in the respective product bases. Their normalized trace factorizes by mutual unbiasedness, and the log of their product splits. Summing block entropies gives the identity even with partially observed sheets. The volume term cancels in conditional information.

In either classical model take two independent replicas conditional on the same random observation on $B$. Each separately has the original law after averaging. Join differing variables by sheet bonds and bit bonds. In each check join all differing arguments if either copy has an active control. Swapping disagreement components touching $C$ preserves the joint law because every nonconstant factor swaps all its differing arguments or none, and the graph is unchanged. It replaces the first $C$ by the second, leaving $A$ unchanged unless connected. Thus the averaged conditional total variation from the product is bounded by connection probability.

Both replicas have all sheets in $M$ except with probability $O(L^3 e^{-c_3 L})$ by conditioning each marginal on its data signs. When both have all sheets in $M$, every differing spin, and every control active in either copy, is covered by a filling box in that copy. Row bits are leaves. Each active data interaction can be assigned to such a box at its control, including an interaction with identical plus controls. Hence any connection over a large distance $r$ yields a chain of distinct replica-labeled boxes with consecutive boxes within a fixed distance (at most 8 in cell sup norm), from within 8 of one endpoint to within 8 of the other. This follows by assigning each sheet step to its endpoint boxes and each check step to its control box. Consecutive checks share a data cell. Erase loops in the resulting box walk. The total contour length $j$ is at least a constant times $r$ since each box has diameter at most $2\ell$ and each $\ell\ge4$.

For a specified chain the unconditional probability with both copies in the minus sectors is at most $\lambda^{j/2}$ by Cauchy–Schwarz between replicas, using joint deletion within each sheet and conditional independence between sheets given the signs. No independence of different visits to one sheet is used. From a fixed endpoint there are at most $2^{40j}$ chains. Indeed for successive lengths $h,\ell$ with $h=0$ initially, the next Euler start has at most $[128(h+1)(\ell+1)]^5$ choices by the box diameters and step bound, with at most 16 choices of type and replica, then $4^\ell$ walks. Multiplying and charging both occurrences of each length gives at most $2^{32\ell}$ per length since $\ell\ge4$. Compositions cost at most $2^j$. Thus the averaged variation is bounded by $K_1(1+|A|+|C|)e^{-c_5r}$, absorbing the rare event since the system diameter is $O(L)$. The entropy continuity bound $v\log D+h_2(v)$ on alphabet size $D$, with $h_2(v)\le2\sqrt v$, gives the stated conditional information estimate by averaging and summing the two types.

This estimate concerns the stated equilibrium diagnostic and does not bound every entanglement measure. The argument needs a row of external factors per shared sheet. Filling a whole sheet with independently specified external signs would invalidate the uniform perimeter estimate.

## Reproduction and disclosure

Run `python -B check.py` with Python 3.10 or later and NumPy. See the [output](check_output.txt) and [research record](log.md). The program checks numerical margins and exact reweighting on a small restricted hole ensemble with four controls per sheet. A second check computes all 256 subsystem entropies of a four-qubit CSS example with correlated controls by dense matrices and compares them to the classical reduction. The toy ensemble is not a finite-size test of the lifetime or entropy theorem. Development, checks and writing used OpenAI Codex. The grades of earlier contributions do not apply to this note.
