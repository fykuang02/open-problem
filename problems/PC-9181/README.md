# Matched outputs force a growing SEBD bond dimension at fixed sampling tolerance

[PC-009181](https://openrsi.foundation/openrsi-physics/#commons/p/PC-009181) · Feng-Yuan Kuang

## Partial result and precise scope

Consider [Napp et al., Algorithm 1](https://arxiv.org/pdf/2001.00021#page=21), sweeping left to right, with deterministic MPS compression given the gates and sampled prefix, then the prescribed column isometry and Born measurement. Include the possibility of failure. Take fixed local dimension $q\ge2$, product input, a fixed periodic nearest-neighbor layout and any fixed number $k\ge2$ of independent copies. Let $b$ denote total depth. For the geometric hypothesis, require the infinite undirected graph of available two-site bonds in **one** copy to have a component invariant under two linearly independent lattice translations of the periodic pattern. This includes ordinary brickwork with horizontal edges in every row and staggered vertical edges.

For rectangles with $N$ sites and both sides at least a sufficiently large constant times $\sqrt{\ln N/\ln\ln N}$, with probability tending to one over the gates, the following are necessary for fixed nontrivial accuracy. If the success probability is at least $p_0>0$ and the law conditional on success is within TV $\eta<1$ of the ideal output on that instance, the post-compression cutoff must satisfy
$$
 D\ \ge\ \exp\!\left(\Omega\left(\sqrt{\ln N/\ln\ln N}\right)\right). \tag{1}
$$
Constants may depend on the fixed parameters. This is a bound on **sampling TV**, not only on state fidelity. It still permits polynomial time. It establishes neither the proposed transition nor a counterexample. It does not assume either of the two starting-family properties, nor prove them for a particular layout. It applies whenever the geometric hypothesis holds. It concerns the stated SEBD update, without hidden shared randomness for choosing a mixture of compressed states at a fixed prefix.

I also give a single-cut lower bound for the exact conditional boundary. Write $\tau_s$ for its discarded squared Schmidt weight after retaining $s$ terms. At a bulk cut with room for a box of side $C r$, after the corresponding column prefix is measured,
$$
 \Pr_{U,\text{Born prefix}}\{\tau_{\lfloor q^r/2\rfloor}\ge e^{-C' r^2}\}
 \ \ge\ 1-e^{-c' r^2}. \tag{2}
$$
In (2) one can choose any sufficiently large integer $r$ fitting in the bulk. This is a lower bound on the truncation tail at the log-squared scale in the actual Haar model. [Napp et al., Lemma 7 and Eq. (15)](https://arxiv.org/pdf/2001.00021#page=30) discuss that scale in a toy model. No matching upper bound follows here. The related [#4135](https://github.com/OpenRSI-Foundation/physics-commons/issues/4135) asks for extensive min-entropy after a different strip measurement. Neither (1) nor (2) asserts that. See also [McGinley, Ho and Malz](https://arxiv.org/abs/2410.23248) on long-range measurement-induced entanglement.

## 1. Local paths and an exactly solvable assignment

In a box of side $C r$ around the intersection of the column front and a horizontal row cut, take $r$ vertex-disjoint simple paths. Each joins a port above to a port below in the **next** column. Every internal vertex lies in the measured prefix. This is the only geometry needed. For the periodic hypothesis it follows as follows.

The translation subgroup contains a positive horizontal and a positive vertical period by taking integer linear combinations. Choose a vertex and finite paths to its two translates. Translating and concatenating gives a rectangular grid of walks within a fixed distance $B$ of the corresponding straight grid segments. Choose a coarse spacing in each direction a multiple of the period and larger than $10(B+1)$. Use nested U-shaped grid routes. Route $i$ runs horizontally from beyond the column front above the cut to a trunk $i$ spacings to the left, vertically down that trunk, then horizontally back beyond the front below the cut. The upper and lower rows are $i$ spacings above and below the cut. Start the grid at an available translate within a fixed period of the intersection, increasing the spacings to allow for this offset. Distinct straight routes are separated by at least one spacing. Thus their walk neighborhoods are disjoint. Starting at the trunk along each arm stop at the first crossing to the unmeasured side, which is in the next column. Erase loops. All constants are independent of $r$ and the bulk position. The box can include a margin larger than $b+1$. For a full sweep use many disjoint such boxes with disjoint one-site enlargements.

Every gate touching a path internal vertex belongs to the past of the prefix outputs by the vertical time wire. In particular every path edge is available in each copy in the exact SEBD boundary circuit after measuring the prefix. Let $F_{ij}=q^{-1/2}\omega^{ij}$, $\omega=e^{2\pi i/q}$, with symbols starting at zero. The first copy prepares $|+\rangle=q^{-1/2}\sum_i |i\rangle$ at each path vertex by a product rotation at its first path gate. Use each path edge once in the second copy for the diagonal phase $\omega^{ij}$. After the last chosen phase at each internal vertex apply $F$ there, folding this into that gate. These operations only need the given edge order, since all edge phases commute. All other gates touching a path are identities, with arbitrary product operations on spectators allowed.

On a path of $h$ edges, measuring the internal outcomes $y_1,\ldots,y_{h-1}$ leaves the unnormalized coefficient matrix on the ports
$$
 q^{-h/2}F Z_{y_1}F Z_{y_2}\cdots Z_{y_{h-1}}F,\quad
 Z_y=\operatorname{diag}(\omega^{jy})_{j=0}^{q-1}.
$$
This follows by summing the phase product over the internal symbols. It is proportional to a unitary for every outcome. Moreover $FZ_yF^*$ is a cyclic translation and $F^2$ a reversal. If $h$ is odd, add one $F$ on the first port after its last chosen edge. With this convention the coefficient matrix is proportional to a monomial unitary for every path. After the prefix, measuring the two groups of ports gives a uniform symbol on $m=q^r$ possibilities and its permutation image, the permutation determined by the prefix. The remainder of the circuit is decoupled from the paths in this assignment.

## 2. A TV argument for the algorithm

A pure state of Schmidt rank at most $s$ across the row cut, measured locally on the two port groups and ignoring any other legs, has distribution $Q$ obeying
$$
 \sum_x \sqrt{Q(x,\pi x)/m}\le\sqrt{s/m} \tag{3}
$$
for every permutation $\pi$. Indeed write the Schmidt decomposition as $\sum_{j=1}^s \lambda_j u_j\otimes v_j$. Apply the projectors for $x,\pi x$, take the triangle inequality, and sum over $x$. Each product of projected norms sums to at most one by Cauchy–Schwarz, and $\sum\lambda_j\le\sqrt s$. The left side is classical affinity to the uniform matched law.

Given an algorithmic prefix, the compressed boundary rank is at most $D$. The newly applied isometry includes gates only in the backward cone of the next column. At most $b(2b+1)$ two-site gates there cross the chosen horizontal cut. Each multiplies Schmidt rank by at most $q^2$, by expanding on a matrix-unit basis on one site. Fresh legs are product. Thus $s\le C_bD$, $C_b=q^{2b(2b+1)}$, before drawing that column. This argument uses the same cut for the whole column, including when its joint Born distribution is sampled one site at a time.

Let $P$ be the full output law under the special assignment, and $Q_{\rm succ}$ the actual sampler's law conditioned on success, which may include future failure tests. Marginalize to the prefix $y$ and the two port groups. Prior to normalization the successful output mass at $(y,x,x')$ is bounded by the probability of reaching that prefix times the conditional column probability. Future failure can only remove mass. Applying (3) at each prefix and Cauchy–Schwarz to the two prefix distributions gives
$$
 1-\operatorname{TV}(P,Q_{\rm succ})
 \ \le\ \text{affinity of the marginals}
 \ \le\ \sqrt{C_b D/(m p_0)}. \tag{4}
$$
This holds for any compression choices meeting the stated rank and history restrictions. The ideal comparison circuit and the sampler need not have the same gates.

Fix $0<\zeta<1-\eta$. At most $C_0r^2$ gates touch these paths over all copies. The event that each is within operator distance $\zeta/(C_0r^2)$ of its prescribed value has probability at least $\exp[-C_2 r^2\ln(r+1)]$. Indeed a Haar ball in each fixed unitary group has at least a constant times its radius to the real dimension, by local exponential coordinates and translation. On this event the actual output law differs from $P$ in TV by at most $\zeta$, by telescoping the unitaries and contractivity at measurement. Equation (4) forces $D\ge p_0(1-\eta-\zeta)^2q^r/C_b$.

There are at least $cN/r^2$ independent boxes, allowing different sweep positions and row cuts. Choose $r=\lfloor c_0\sqrt{\ln N/\ln\ln N}\rfloor$ for sufficiently small $c_0$. Each event has probability at least $N^{-1/2}$ for large $N$. The probability none occurs is at most $\exp(-c\sqrt N/r^2)$. This proves (1). The favorable location can depend on the gate realization, as the same sampler and cutoff must serve the entire output law.

## 3. Typical truncation at a specified bulk cut

The rest proves (2). It uses no rare near-ideal boxes.

**Negative moment lemma.** Suppose $P$ is a polynomial in entries of $g$ independent Haar gates, each of size at most $q^2$, of degree at most $m$ in each gate, with no conjugated variables. For any fixed assignment $U_*$ with $P(U_*)\ne0$,
$$
 \mathbb E|P(U)|^{-1/(2m)}\le 2^{g q^4}|P(U_*)|^{-1/(2m)}. \tag{5}
$$
For a single scalar circle polynomial of degree at most $m$, factor at its roots and use Hölder with exponent $m$ (pad by constants). Each factor requires the integral of $|(1-z)/(e^{i\theta}-z)|^{1/2}$ with uniform angle. It is at most two because $|1-z|\le1+|z|$ and $|e^{i\theta}-z|\ge(1+|z|)|\sin((\theta-\arg z)/2)|$. The last integral is bounded by the straight chord bound for sine on $[0,\pi/2]$. For a gate of size $l$ write it as its assigned value times $V\operatorname{diag}(e^{i\theta_j})V^*$, with independent Haar eigenbasis and eigenangles with the [Weyl integration density](https://arxiv.org/pdf/1109.0227#page=7). The latter is bounded by $2^{l(l-1)}/l!$ relative to product uniform angles. Apply the scalar bound in succession, setting each angle to zero. This costs at most $2^{l^2}$ and leaves the assigned value independent of $V$. Iterate over gates by positivity, allowing infinite right sides on intermediate null sets. The proof applies to negative moments by monotone truncation of the Haar integral.

**Localizing the conditioning.** Take the exact untruncated prefix circuit, i.e. just the gates in the union of the prefix lightcones. In addition to measuring the prefix, measure all remaining wires except the $2r$ ports in the computational basis. These extra measurements are local on the two sides of the row cut and can be performed after the prefix. All projections commute on the output wires of this circuit.

Instead condition first on all outcomes outside the chosen box and on the gates in their backward cones in the prefix circuit. The remaining gates are still independent Haar, since this conditioning probability uses none of them. Every remaining gate is inside the box by following both of its output wires straight to the end. The path vertices with margin greater than $b$ are untouched by the conditioned cones. Let $S$ be the set of wires touched by remaining gates. Also condition on any nonport outputs outside $S$ still unspecified, since they have no remaining incident gate. For non-null outcomes this leaves a normalized pure input on $S$ at the interface, possibly with wires entering at different times. Its path vertices are fresh product inputs. All other wires may be entangled arbitrarily. This reordering uses only the ancestor partial order. Both $|S|$ and the number $g$ of free gates are at most a constant times $r^2$.

For each assignment $z$ of the remaining nonport outputs let $A_z$ be the $m\times m$ unnormalized port coefficient matrix. Its determinant is a polynomial as in (5), since each amplitude uses each free gate once. There exists an assignment with
$$
 |\det A_z|^{1/m}\ge q^{-|S|/2}.
$$
Use the graph paths above. On spectator wires select a basis coefficient of the normalized spectator input with modulus at least $q^{-\#\mathrm{spectators}/2}$. Map this basis string to the desired outputs by product permutations at their last free gates, keeping earlier spectator operations trivial. This works also at a gate touching one path vertex by using a tensor product. Each path of $h$ edges contributes singular value $q^{-h/2}$ and uses $h+1$ vertices. The witness is allowed to depend on $z$ and the conditioned input.

Apply (5), Markov's inequality and the union bound over at most $q^{|S|}$ strings $z$. For a sufficiently large constant $A$, except with probability at most $e^{-2c r^2}$,
$$
 |\det A_z|^{1/m}\ge e^{-A r^2}
$$
for all $z$ at once. Indeed the probability cost before summing is bounded by $2^{gq^4}q^{|S|/4}e^{-Ar^2/2}$. Every singular value is at most one by normalization of the input. At least half are at least $e^{-2Ar^2}$, and more precisely the singular value at index $\lfloor m/2\rfloor+1$ is at least this number since at least $m/2$ values are no larger than it. Dividing by the norm of the branch can only increase the singular values. Thus the projected normalized state has tail at rank $\lfloor m/2\rfloor$ at least $e^{-4Ar^2}$. The probability estimate is uniform in the earlier conditioning, hence valid for the full joint Born sample.

Finally the tail cannot increase **on average** under these extra local projections. For a pure bipartite state it is one minus the sum of the largest $s$ eigenvalues of the opposite reduced density matrix. This is concave by the variational principle, and the opposite marginal is unchanged on average by a local measurement. Iterate over the spectator measurements. Markov's inequality for the conditional probability of a bad projected outcome shows that, except on prefix and gate probability at most $2e^{-2cr^2}$, the good projected outcomes have conditional weight at least one half. This proves (2) after adjusting constants. The argument also gives rank at least $q^r$ almost surely since the determinants vanish with probability zero. Neither rank alone nor the small tail lower bound suffices to decide polynomial behavior at fixed accuracy.

## Checks

Run `python -B -X utf8 check.py` with NumPy. The [output](output.txt) tests path contractions against direct state sums including composite $q$, nested paths for staggered vertical bonds, and the affinity inequality with spectators and sharp examples. The finite checks do not establish asymptotic probabilities. [Log](log.md) · [events](trace/events.jsonl).
