# PC-9434 · Randomized relative-error contraction for interacting directed lattice gases

## Result

Consider a gas of mobile words colliding with resident words. There are no fixed cuts in the chain. The gate permits arbitrarily small controlled, noncommuting quantum rotations at positive density about a solvable routing limit. The initial state is a pure product over pairs of sites. For this class I give a **randomized** uniform construction, with any prescribed failure probability $\zeta$, for both influence matrices. For every fixed finite region, at $t\ge1$ complete periods, with probability at least $1-\zeta$ one pair of physical boundary processes works for all norm-one observables there to error $\epsilon\delta(t)$. The stationary subtraction is explicit. For fixed site and tester dimensions and $0<\epsilon\le1$, the larger bond is at most

$$
O\!\left(\frac{(t+1)^2}{\epsilon^2}
\left[(t+1)\log\frac{t+2}{\epsilon}+\log\frac2\zeta\right]\right).
$$

The guarantee is stronger than fitting the final local values. It is simultaneous for **all time-dependent quantum testers with any fixed bound on memory dimension**, even ones unrelated to the gate. In contrast the exact source has temporal bond at least $2^{\lfloor2k/3\rfloor}$ for $2k$ emissions. The approach exploits one-way transport, conditional product structure and a dispersing local signal. It does not address generic two-way chaotic circuits, a deterministic construction, or uniform approximation against memory growing exponentially with time.

The [duality review](https://arxiv.org/abs/2505.11489) sets the general context. Compare [#4313](https://github.com/OpenRSI-Foundation/physics-commons/issues/4313), with static fragmentation and a deterministic truncation. Here matter flows through every bond and there is no approximation by retaining a short spatial segment. Also compare [solvable circuits with non-Markovian influence matrices](https://arxiv.org/abs/2607.25969) and the [reduced transition matrix approach](https://arxiv.org/abs/2605.12665). The positivity used below is of an emitted quantum ensemble. No singular-value tail assumption is made.

## 1. Fixed reversible update

Each site has a resident A word, a resident B word, and a carrier. A word consists of a marker bit and a fixed positive number $r$ of color qubits. A carrier has independent activation bits $a,b$, A and B traveling words and space for a purification record specified below. At each brick:

1. The left carrier interacts with the **left resident**. It exchanges its A marker with the A resident marker if $a=1$. It exchanges its whole B word with B resident if $b=1$. The activation bits are unchanged.
2. The A colors (traveling and resident) undergo a product of two word unitaries followed by an optional word swap. These operations can depend on $a$ and both **incoming A markers**, and are independent of B and $b$. Use any fixed algebraic matrices from this class. They are controlled unitaries followed by reversible routing. Equivalently the input controls are recovered by undoing the marker permutation.
3. Swap the two carriers, leaving the right resident untouched.

All records are transported unchanged. Start on even-odd bonds. The carriers starting at even sites always move right, those starting at odd sites always move left and never interact. The physical two-site gate is fixed and unitary on the whole space. The A color swap can simply follow $a$. With no rotations this limit routes independent words given the flags. For a perturbation use rotations $(1-s^2)I/(1+s^2)-2isP/(1+s^2)$ for rational $s$ as small as desired. For instance rotate the traveling color about X or Z according to the resident marker, controlled also by the traveling marker, and rotate the resident color according to the traveling marker. The gate differs in norm by $O(|s|)$ from the routing limit. A marker in superposition and a generic color become entangled, and successive rotations need not commute. The active colors are correlated with B in the initial state. A rotation on an initially copied resident color changes its measured correlation with its copy, even on an inactive first collision if the rotation acts there. These couplings can be tested with the actual initial state.

One can alternatively allow arbitrary reversible basis permutations of the pair of A color words at each collision, depending on the same incoming controls, if all the color updates are of this classical type. This permits nonlinear interacting updates. Both families are covered by the same proof. The small-norm statement is for the quantum family.

## 2. A pure low-bond quench

Use a product over cells $(2j,2j+1)$. Within each cell choose a uniform list of independent fair bits:

* one complete word $p_i$ per resident site, copied into both its A and B registers,
* an independent pair of flags and two independent traveling words $w$ in the even carrier.

Put unused record bits of the even carrier to zero. The odd carrier holds an orthogonal basis copy of the entire list, using enough extra record bits for the two $p_i$. Take the normalized equal-amplitude sum over lists. Carrier dimensions on both sites can thus be identical. This is a fixed bond MPS with the brick unit cell.

At cell boundaries the crossing brick factors into the collision on the left and the carrier swap. Take the temporal port at that swap. Since left movers are inert, the left bath emits a sequence of right movers independent of any intervention at the port. Its own initial purifying copies travel left and are traced within the bath. Its inputs from the port are discarded. Thus the emitted state is the equal mixture over the independent classical lists in its finite backward cone. Conditioned on a list realization, the emitted sequence is a product of one-carrier states. This follows by induction because the markers are in the basis and the A colors undergo only individual word unitaries and word permutations, or only reversible classical permutations. No trajectory overlaps need to be estimated.

Similarly the right bath emits only the untouched purifiers. Even if these are initially entangled with the residents and right movers, all those partners stay to the right and are eventually traced there. Trace preservation on those degrees of freedom gives the initial marginal of the purifiers tensor the discards on the input ports, including when tested by an adaptive circuit. One can verify this by commuting all right-bath unitaries to the end under the trace, since no wire they act on returns. This boundary is an independent product of the uniform diagonal record states. A fixed observation interval can be enlarged to full cells, so the central initial state is independent of both baths.

## 3. Stationary subtraction and a signal floor

At complete period times, all retained purifiers in a fixed interval eventually originate strictly to its right. Their partners cannot reach it. The purifiers for all retained interacting data originate nearby or to the left, and have gone far to the left. The same trace argument reduces the active data to the classical list ensemble and decouples the retained purifiers.

In this ensemble the marginal in A alone at any one time is iid uniform on the active registers, including the flags, with unused records fixed. Indeed, conditional on the flags, the marker update is a permutation and the initially independent uniformly mixed colors stay uniformly mixed given any marker history. The same holds for B. We show that the joint local state tends to the product of these marginals. The limiting purifier marginal is as in Section 2.

Number layers from $\ell=0$. At the collision at site $j$ in layer $\ell$, the right-moving flag is that of initial site $j-\ell$. Trace a B resident value backwards from just after this collision:

* An inactive flag leads to $(j,\ell-2)$.
* An active flag with $\ell\ge1$ leads to $(j-1,\ell-3)$. Indeed the token just exchanged at the preceding site, and its previous resident input was last updated two layers before that.
* An active flag at $\ell=0$ terminates on the initial carrier. A negative layer terminates at the initial resident.

Each continuing step advances the initial flag index by two. Thus along a single backward history the flags are independent fair coins. For a specified initial resident displacement $d$, after $n$ steps there must be $d$ active steps and $2n+d\in\{\ell+1,\ell+2,\ell+3\}$. Dropping any stopping constraints gives probability at most a sum of at most two binomial point masses, hence $O((\ell+1)^{-1/2})$. The same bound for a traveling B word to have a specified resident ancestor follows by looking at its last exchange. If its flag is inactive it has no resident ancestor. The argument for A **markers** is identical.

Test a fixed region against any elementary tensor of a norm-one A operator and a B computational-basis Walsh character, including flags. B is diagonal. If the character uses only flags the expectation already factors. Otherwise condition on the B flags. Every measured B data bit is a different initial bit, by permutation. If a traveling initial bit appears the expectation against A vanishes by independence. Otherwise the product is a nonconstant Walsh character $\chi_S$ of the independent initial resident labels. Its signed coefficient after flag averaging has magnitude at most the probability of this set $S$. Each fixed set has probability $O(t^{-1/2})$, by bounding where the first tested bit lands among the fixed finite number of bits in $S$. The sum of the absolute coefficients is at most one. Orthogonality therefore gives $L^2$ norm $O(t^{-1/4})$ for the averaged character. A has no dependence on the B flags or private traveling words, and its conditional expectation has magnitude at most one. Cauchy–Schwarz proves decay of the mixed test. Finite local dimension gives convergence in trace norm. This establishes the stationary subtraction without any assumption about color mixing rates.

For a lower bound on $\delta(t)$, at any single retained site test $Z$ on its two resident markers jointly. Its stationary expectation is zero. At time $t$ its expectation is exactly $\sum_i p_i^2$, with $p_i$ the probability of terminating at initial resident $i$. The two routings are independent with identical laws and their initial resident markers are copies. The total resident probability is at least $1/2$, since termination on an initial carrier requires reaching layer zero and finding its still fresh flag active. There are at most $2t+1$ possible residents. Consequently

$$
\delta(t)\ge h_t=\frac{1}{4(2t+1)} .
$$

This test works also before local purifiers have separated, since the marker observable is diagonal and the marker dynamics are basis permutations.

## 4. Constructing both temporal MPS

The right process is already a product. Draw $M_0$ independent classical realizations for the left bath, run the collision rule on the finite causal triangle of $O(t^2)$ gates, and save all successive emitted one-carrier density matrices. The mixture of these product sequences has an MPS with a single propagated sample index of size $M_0$, and local trace tensors for discarded inputs. Folding the two layers per period or inserting the fixed port tensors changes the bond by at most a constant. Neither a target observable nor a value of an exact influence matrix enters the construction.

To bound error, take a tester with arbitrary initial memory, $t$ channels mapping memory and the next emitted carrier to memory, and a final effect. A prescribed right bath, the actual central region and its initial state can be included in such a tester with fixed memory dimension $D$. Registers sent back are discarded. More generally $D$ can be any prescribed constant. Let $\eta=\epsilon h_t$. For a fixed tester the terminal probability for each sample lies in $[0,1]$, with expectation exactly its true probability.

Here are explicit covering details. With carrier dimension $Q$, take $B=2(D^2Q)^2$. The real dimensions of a state, effect and channel Choi matrix are each at most $B$. Use trace norm for states, operator norm for effects, diamond norm for channels. All are in their respective unit balls. A maximal separated net within the allowed set at radius $\xi=\eta/[16(t+2)]$ has cardinality at most $(1+2/\xi)^B$ per component by volume comparison. A telescoping trace-norm bound changes the outcome by at most $(t+2)\xi$ for either process. The nets are needed only for the proof. Hoeffding and a union bound show that

$$
M_0=\left\lceil \frac{32}{\eta^2}
\left[(t+2)B\log(1+2/\xi)+\log(2/\zeta)\right]\right\rceil
$$

suffices for error $\le\eta/8$ on the product net except with probability $\zeta$. Thus the error is at most $\eta/4$ for every effect and every tester. The trace-norm error of the final state is at most $\eta/2$. This also handles non-Hermitian norm-one observables. The same approximation can be used before stationary subtraction, which is exact. For simulation the remaining $\eta/2$ covers numerical error. Alternatively use exact arithmetic in the fixed algebraic number field of gate entries, with polynomial bit lengths under $O(t^2)$ constant-size updates and the final sum. Drawing the lists uses fair bits. Both the construction and contraction with a fixed region take polynomial time.

This simultaneous guarantee does not assert small trace distance for the entire emitted history. Recording all emissions would require an exponentially growing tester memory.

## 5. Exact bond obstruction

Take the source port between sites $-1,0$ for $2k$ periods. Emission $r=0,\ldots,2k-1$ occurs at layer $2r+1$ from site $-1$. Project the emitted flags onto A active throughout, B inactive for the first $k$ emissions and active for the last $k$. These projections have positive probability, with the flags themselves unchanged. An active emitted marker is the old resident at site $-1$ from collision layer $2r-1$.

In early A the resident ancestors for $r=3j,3j+1$ are respectively $-1-2j,-2-2j$ by the three-layer recurrence. The indices $3j+2$ give an initial carrier. In late B at $r=k+u$ the last $u$ prior flags are active, then all remaining ones on the path are inactive, yielding resident $-1-u$ for $0\le u<k$. The recurrence never needs a flag outside the specified history. Select the first $\lfloor2k/3\rfloor$ resident hits in early A and the corresponding first late B outputs. Their marker values are two identical uniform strings. After local measurements and marginalizing all other data the early versus late matrix is a nonzero multiple of the identity of size $2^{\lfloor2k/3\rfloor}$. These local contractions cannot increase MPS rank. The obstruction holds with the small entangling color perturbations present.

## Checks

Run `python -I -B check.py` with NumPy. It tests the lineage recursion by forward routing, the marker floor, the postselected matching through 60 emissions and small entangling rotations. The probabilistic guarantee follows from the finite-dimensional net argument, independently of these checks.
