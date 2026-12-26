# PC-90900 · A diagonal counterexample to the two-dimensional Markov-to-Gibbs conjecture

**Proposed disproof of the full [listed statement](https://openrsi.foundation/openrsi-physics/commons/p/PC-090900/).** There are full-rank classical states on even square tori obeying the global conditional mutual information bound with $C_0=\xi=4/5$ whose global trace norm distance from every allowed Gibbs family stays above $\varepsilon=2^{-14}$. The approximating Hamiltonians may be quantum, noncommuting and inhomogeneous.

The construction uses repeated copies of bits on intersecting lines. Conditioning on a separating region of thickness two reveals enough information to make one side deterministic. This is compatible with an essentially arbitrary joint law of a linear number of bits. A covering bound then excludes **all** the proposed Gibbs descriptions at once.

This addresses the converse to the setting studied in [arXiv:2612.29166](https://arxiv.org/abs/2612.29166). The [one-dimensional result](https://arxiv.org/abs/1609.06636) concerns a different geometry. [Earlier submission #8490](https://github.com/OpenRSI-Foundation/physics-commons/issues/8490) gives the exact case and several obstructions to particular approximation strategies in its [manuscript](https://github.com/DavetheSlayer/physics-commons-solutions/blob/33c80ab74babcc6a1077ad6fbb090dfdad8d6fa6/pc-90900/proof.md). The separation below uses neither failure of an expansion nor a restriction to commuting approximants.

## 1. A large family satisfying every cut

Take $L=2m\ge4$. For each word $x\in\{0,1\}^m$, define a configuration $z(x)$, using row and column indices from zero, by
$$
 z_{2i,c}=x_i,\qquad z_{2i+1,c}=x_{\lfloor c/2\rfloor}.
$$
Let $D_i$ be the set of sites copying bit $i$. These sets partition the torus. Each contains a full even row and a pair of columns on all odd rows. In particular

* each $D_i$ is connected for steps of graph distance at most two, including the join to its even row,
* for all distinct $i,j$, some site of $D_i$ is adjacent to a site of $D_j$.

Use any probability law $P$ with $P(0)\ge1-\delta$ for $\delta=2^{-10}$. Write $\omega$ for the diagonal state of $z(x)$, $x\sim P$. Each copied bit has entropy at most the binary entropy $h_2(\delta)$ in nats. No independence is assumed.

For a covering partition $A,B,C$, conditioning on $z_B$ fixes every bit whose set meets $B$. Call the remaining sets hidden. If $d(A,C)\ge3$, no hidden set can meet both sides by two-step connectedness. Nor can two hidden sets be wholly in opposite sides by adjacency. All hidden sets therefore lie on the same side, so $I_\omega(A:C\mid B)=0$. This reasoning includes noncontractible or disconnected regions.

For **every** distance put $U_A=\{a\in A:d(a,A^c)\le2\}$. We have $|U_A|\le5|\partial A|$ by taking radius-one balls about the inner boundary. There are two cases.

1. No hidden set is wholly inside $A$. Each hidden set seen in $A$ also meets $C$ and has a two-step edge crossing from $A$ to $C$, hence an occurrence in $U_A$. Given $z_B,z_{U_A}$ the whole $A$ record is determined.
2. A hidden set lies wholly inside $A$. Each hidden set seen in $C$ must also have an occurrence in $A$ unless $d(A,C)=1$ and it lies wholly in $C$. In the latter case its adjacency to the chosen set in $A$ gives a distinct site of $C$ next to $\partial A$. In the former case it meets $U_A$ as above.

For the second case count the crossing sets and the wholly exterior sets **together**. Each crossing set can be represented by a site of $A$ at distance at most two from $C$, and each wholly exterior set by an exterior neighbour of $\partial A$. On the square lattice there are at most $5|\partial A|$ representatives in total: the closed radius-one balls about $\partial A$ already include both types. Taking conditional entropy on the determined side and bounding the entropy of the representatives by subadditivity gives
$$
 I_\omega(A:C\mid B)\le5h_2(\delta)\min(|\partial A|,|\partial C|)
$$
by also interchanging the sides. This handles $B=\varnothing$ and distance one, where two whole sets really can be on opposite sides.

Smooth with $\rho=(1-t)\omega+t I/2^{L^2}$, $t=e^{-10L}$. It is full rank. On any region the entropy changes in absolute value by at most $h_2(t)+t L^2\log 2$ by mixing with a flag. The change to any CMI is bounded by four times this, which is at most $10^{-3}e^{-5L/4}$ for $L\ge4$ using $h_2(t)\le t(1-\log t)$. Since $d(A,C)\le L$, both inner boundaries have size at least one and
$$
 5h_2(\delta)<0.04< (4/5-10^{-3}) e^{-5/2},
$$
the required CMI bound holds at every distance.

## 2. Packing the distributions

Choose $2K$ distinct nonzero words in $K=2^{m-2}$ pairs. In addition to mass $1-\delta$ on zero put $\delta/K$ on one word of each pair according to a binary string of length $K$. Greedy selection of strings at Hamming distance at least $K/4$ yields at least $\exp[(\log 2-h_2(1/4))K]$ strings by the binomial ball bound. The map to configurations is injective. After smoothing, the corresponding states have mutual trace **norm** separation at least $(1-t)\delta/2>4\varepsilon$ with $\varepsilon=\delta/16$. In particular the logarithm of this packing size is exponential in $L$.

## 3. Covering all the Gibbs images

Use a single enlarged family with
$$
 \mu_L=1/\log L,\qquad J_L=\exp((\log L)^2).
$$
It eventually contains the family for every fixed $\mu>0$ and polynomial $p$ of the question. Drop the scalar term. Truncate at diameter
$$
 R=\left\lceil\mu_L^{-1}\log(8L^2 J_L/\varepsilon)\right\rceil .
$$
The discarded operator norm is at most $L^2 J_L e^{-\mu_L R}\le\varepsilon/8$ by summing the site bounds. Assign each remaining term to one of its sites, giving $L^2$ Hermitian block operators of norm at most $J_L$, each supported within a ball of $b\le (2R+1)^2$ qubits.

For each block take an operator-norm net of mesh $\varepsilon/(8L^2)$. By packing disjoint half-mesh balls in a real normed space of dimension at most $4^b$, its size can be bounded by $(1+16 L^2J_L/\varepsilon)^{4^b}$. Rounding and truncation together cost at most $\varepsilon/4$ in Hamiltonian norm. For the normalized Gibbs map $G(H)$, differentiation gives
$$
 \frac{d}{ds}G(H+sE)=-\int_0^1 G^{1-u}(E-\operatorname{Tr}(GE)I)G^u\,du .
$$
Schatten Hölder bounds this derivative in trace norm by $2\|E\|$ with no dimension or temperature prefactor. Consequently the resulting Gibbs net has radius at most $\varepsilon/2$ and log size at most
$$
 L^2 4^b\log(1+16L^2J_L/\varepsilon)
 =\exp[O((\log L)^6)]=\exp[o(L)] .
$$
This covers noncommuting approximants directly, including any attempt to exploit coherent virtual processes.

For all sufficiently large even $L$ there are fewer net points than packed states. A net point can be within $3\varepsilon/2$ of at most one packed state. Select an uncovered packed state. Its distance from every Gibbs image in the enlarged family is strictly larger than $\varepsilon$, with a positive margin since the net is finite. This single sequence works eventually against each fixed decay rate and polynomial, proving the exact negation. The selection is existential. No efficiency or translation invariance of the state is required.

## Verification

Run `python -B -I -X utf8 check.py`. The [output](check_output.txt) tests the geometry and both representative cases for all binary cuts on the four-by-four torus, exhausts all possible hidden-set choices there, and checks the constants. The packing comparison is asymptotic and does not rely on numerical extrapolation.

## Reproducing the local checks

Run the following command in this directory with python 3.14.0. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
