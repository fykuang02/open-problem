# PC-11726 · Two-fold cumulant decay in an open brickwork circuit and its stability under a perturbed gate

**Partial result.** The new construction in Section 5A realizes (1) through $H=2$ for every cyclic time list and every norm-one letter on the first two sites. For a repeated perturbation there this gives a fixed nonzero stability window for centered second and fourth moments. The explicit reference fails freeness at eighth order. The general argument for every fixed order at a common radius remains conditional on an all-fold hypothesis, with no such example proved here.

## 1. Criterion

Use the thermodynamic-limit trace $\tau$ and one-period automorphism $\alpha$. For fixed local observables and a fixed number of steps these are computed on finite cones. Change $\alpha$ to
$$
 \beta=\operatorname{Ad}_{e^{igW}}\circ\alpha,\qquad
 W=W^\dagger,\quad \|W\|\le1,\qquad
 \operatorname{Ad}_U X=UXU^\dagger .
$$
We can also use a finite ordered product of such kicks per period and take $|g|$ below to mean the sum of their absolute angles. This covers changing any fixed finite set of gates every period, with no dual-unitarity constraint on the new gates. Indeed move each two-site relative unitary through the preceding reference layers by conjugation. Its Hermitian logarithm has norm of the order of the gate change and still has finite support. Kicks need not commute.

Fix a bounded interval containing the kicks and the probes. Use the scalar free cumulants of $\tau$, defined by expanding moments over noncrossing partitions, with a cumulant for each block taken in argument order. They are cyclically invariant by induction and traciality. For cyclic times $t_1,\ldots,t_m\ge0$ in whole periods, define
$$
 V=\sum_i |t_i-t_{i+1}|,\qquad
 r_j=\#\{i:\min(t_i,t_{i+1})\le j<\max(t_i,t_{i+1})\}.
$$
Thus $V=\sum_{j\ge0} r_j$. Write $H$ for half the number of cyclic sign changes of the nonzero increments, with $H=1$ for a constant list. A single rise and fall has $H=1$.

Assume for arbitrary norm-one letters $X_i$ on the interval
$$
 |\kappa_m(\alpha^{t_1}X_1,\ldots,\alpha^{t_m}X_m)|
 \le C_H D^m e^{-\mu V},
 \qquad D\ge1,\quad\mu>0. \tag{1}
$$
The prefactors $C_H\ge1$ may grow arbitrarily. The constants $D,\mu$ must be common to all folds for the all-order result. It suffices to test letters from the given probes and kicks. The hypothesis then applies also to words made only of kicks. There is no condition on the perturbed cumulants.

**Conclusion.** Choose $K\ge D C_1\sup_{m\ge1}m^{3/m}$, for example $K=4D C_1$. If
$$
 33K |g|<\mu ,
$$
then for every fixed $k$, all alternating moments of $k$ centered evolved probes $\beta^n(A_i)$ and $k$ centered static probes $B_i$ decay as
$$
 O_k\!\left(\exp[-2(\mu-33K|g|)n]\right). \tag{2}
$$
Here probes have bounded norm, may differ between slots and may include centered polynomials. Under the all-fold assumption, the bound holds for every fixed order in one common window. If (1) is verified only through $H=k$, the conclusion still holds through that order. The constants may depend on the chosen interval. Section 5 describes a uniform variant for arbitrary local probes.

## 2. A derivative across one time cut

Work first with a single basic kick. In the interaction picture,
$$
 \beta^n(A)=U_0\cdots U_{n-1}\,\alpha^n(A)\,U_{n-1}^\dagger\cdots U_0^\dagger,\qquad
 U_j=e^{ig\,\alpha^j(W)}.
$$
Expand outer conjugations first. At cut $j$ each letter of time $t_i>j$ is conjugated and the others are left alone. The derivative inserts $P=\alpha^j(W)$ with time label $j$. A letter can still carry all its inner conjugations, which are treated as fixed at this step.

Put $f_i=\mathbf1_{t_i>j}$ and suppress the time labels on the matrices $Y_i$ being conjugated. The derivative at zero of one cumulant, divided by $i=\sqrt{-1}$, is as follows.

1. For every gap after letter $a$, insert $P$ in that gap in the cumulant of length $m+1$, with coefficient $f_{a+1}-f_a$.
2. For every proper consecutive cyclic arc $B$ of length $b\ge2$, starting at $a$ and ending at $d$, include
$$
 (f_a-f_d)\,\kappa_b(Y_B)\,\kappa_{m-b+1}(P,Y_{B^c}).
 \tag{3}
$$
Here $B^c$ starts right after $d$.

Indeed each differentiable letter contributes $P Y_i-Y_i P$ when its flag is one. By the [Krawczyk–Speicher product rule, Theorem 2.2](https://arxiv.org/pdf/math/9905094), splitting a product argument into two neighbors gives the cumulant on the longer word and products for partitions joined to one block by identifying those neighbors. With one pair of neighbors these latter partitions must be two complementary cyclic intervals separating the pair. Equivalently, merging neighboring blocks preserves noncrossing, so more than two blocks cannot contribute. Grouping the two ways to put the commutator at the ends of the arc without $P$ gives (3). Singleton arcs cancel. The contributions with $P$ alone cancel after cyclic summation. This proves the rule, including for repeated arguments. On products of cumulants apply Leibniz's rule. Repetition gives every Taylor coefficient, since the new letter has flag zero and all existing flags remain unchanged.

## 3. Why the number of folds costs no radius

For each derivative term, sum the cut counts over its resulting cumulants. **No cut count decreases**, including counts at cuts other than $j$. Insertion places $j$ between the two neighboring times and preserves every count. For an arc split let $a,d$ now denote its endpoint times. They are on opposite sides of $j$, so at any other cut $s$, writing $d_s(x,y)=|\mathbf1_{x>s}-\mathbf1_{y>s}|$,
$$
 d_s(d,a)=d_s(d,j)+d_s(j,a).
$$
The new closing edge of the arc contributes the left side. Its complement now connects both neighboring exterior times to $j$. Triangle inequalities show that their combined new contribution dominates the two old edges crossing the arc boundary.

For insertion the fold count is unchanged. For a split the two new counts satisfy
$$
 H_1+H_2\le H+1. \tag{4}
$$
To prove this reverse the orientation for counting if needed, so the arc runs from $a>j$ to $d\le j$. Let $R$ be the sign string of its increments from $a$ to $d$ and $S$ that of the complementary path **from $d$ to $a$**, deleting zeros. Both are nonempty. The arc now closes with one positive increment. The other cycle can be obtained from $S$ closed by one negative increment from $a$ to $d$, subdividing this last edge at $j$ and deleting $a,d$. Taking a subsequence cannot increase the number of cyclic turns, since each new nonzero step has its sign represented among the steps it replaces. A constant subsequence has the minimum fold count one. In replacing cyclic $RS$ by the cycles $R+$ and $S-$, at each of the two old joins one sign comparison changes into two with opposite fixed signs. The increase is at most one per join. This proves (4).

For a target with at most $k$ folds, use weights
$$
 w(m,H)=K^m m^{-3} L^{H-1}
$$
with $L\ge1$ large enough to absorb $C_2,\ldots,C_k$ in (1). For products use product weights. By (4) no derivative increases the total excess $\sum(H-1)$, so the choice of $L$ will not affect the radius. The ratio of new to old weights for one insertion is at most $K$. For one split it is at most
$$
 K\,m^3/[b^3(m-b+1)^3].
$$
There are at most $r_j\min(b-1,m-b+1)$ admissible arcs of length $b$. Each has a crossing of $j$ on its internal path and another on its complementary path. Count possible starting points by either path. Since $\max(b,m-b+1)\ge m/2$, the sum of the ratios over splits is at most
$$
 16 K r_j \sum_{l\ge1}l^{-2}\le 32 K r_j .
$$
With the insertions, the total absolute derivative weight is at most $33 K r_j$ times the starting weight. The same assertion holds on products by addition of cut counts. It is important to count crossings in place of the full word length.

## 4. Summing the expansion at fixed nonzero perturbation

Regard each word product as a state. Let $M_j$ have nonnegative entries given by the absolute derivative coefficients from that state to its descendants at cut $j$, times their weight ratios. The sum in any row is at most $33 K r_j$ for that state. All sums at a fixed derivative order are finite. For a function on states
$$
 u(z)=\exp\left[-\sum_s \mu_s r_s+33Kz r_j\right]
$$
with $\mu_s\ge0$ and $0\le33Kz\le\mu_j$, monotonicity of every cut gives
$$
 M_j u(z)\le33K r_j u(z)=u'(z).
$$
Integrating and iterating the inequality bounds **every** partial sum $\sum_{a=0}^N z^a M_j^a u(0)/a!$ by $u(z)$, without assuming a bounded matrix on the infinite state space.

Apply the outer expansions in order $j=0,\ldots,n-1$ and estimate the resulting series from the innermost cut outward. At the terminal words the weight-normalized bound (1) is $e^{-\mu V}$. The preceding inequality pays for cut $j$ by decreasing only its coefficient from $\mu$ to $\mu-33K|g|$. Multiple kicks at the same cut use the same inequality successively. This bounds the full absolute series by the initial weight times $e^{-(\mu-33K|g|)V}$. For fixed $n$ the actual expansions equal the matrix conjugations by ordinary analyticity on a finite cone. Alternatively the absolutely convergent series agrees coefficient by coefficient with the interaction-picture Taylor series. No estimate involves the full volume.

Finally expand the requested centered alternating moment in free cumulants. Every contributing noncrossing partition has a block containing both times 0 and $n$. Otherwise an interval block would be a singleton because the colors alternate, and its trace would vanish. The interval-block fact follows by choosing a block with shortest span and checking the gaps between its vertices. A mixed block has variation at least $2n$, and each initial block has at most $k$ folds. The bound just proved yields (2).

## 5. Checks on the hypotheses and scope

**One fold on the infinite line.** For any fixed interval of length $l$, (1) restricted to $H=1$ holds for *every* dual-unitary brickwork reference with alternating layers, in whole periods of an even number of layers. Here is an elementary verification.

When following a single rise and fall of times in a trace, start with the product at the largest time. Apply reference evolution for the gap to the next time, multiplying on its two sides by the next letters. Iterate down to the minimum time. This computes the word by cyclicity and multiplicativity. At every layer expansion in a product basis of identities and traceless matrices permits immediate tracing of everything emitted from the interval. Indeed a nonidentity outer endpoint meeting a fresh identity must put a traceless factor on the *new* outward site by dual unitarity (trace of the outward output vanishes by the space reshuffling). It then keeps advancing, even with interventions in the interval, and can never contribute to a final trace. This argument traces each emitted component separately.

With no intervention for $2l+2$ layers the reduced map is the trace followed by insertion of the identity. To see this, for any nonidentity string either an endpoint is paired outward and travels out of the interval, or both endpoints are paired inward. In the second case each endpoint that stays in place will be paired outward next. Otherwise the support interval strictly shrinks until outward propagation is forced. Each branch remains traceless under the unitary updates. Thus the stated time suffices.

Consequently at a gap larger than $2l+2$ periods the one-fold word factors in trace across the gap. The two sides are cyclic intervals. The same is true for every mixed subword, so by induction its mixed cumulant is zero. Indeed the noncrossing partitions confined to the two sides already sum to the product of moments. Thus for a nonzero one-fold cumulant $V\le2(2l+2)(m-1)$. A general crude norm bound on the cumulant is $16^m$, by noncrossing Möbius inversion with at most $4^m$ partitions and Möbius numbers bounded by $4^m$ from the Catalan product formula ([Fritzsch et al., Appendix A](https://arxiv.org/pdf/2509.08060)). This verifies (1) for one fold with any fixed $\mu>0$ on the interval. It does not prove the required estimates for multiple folds.

**Uniform probe extension.** For the same perturbation radius to cover probes outside a fixed kick region, one may assume (1) with the same $D,\mu$ for all such probes, allowing additional constants $C_{H,p}$ depending on the chosen probes and the number $p$ of probe letters in a word. For $p=0$ use the original kick-only constants. Multiply the weights by $J^p$ for $J$ sufficiently large for the finitely many initial probe counts and folds. Since insertions introduce no new probe and splitting preserves their total count, the same proof applies. This extension is conditional.

[Free Probability in a Minimal Quantum Circuit Model](https://arxiv.org/pdf/2506.11197) derives decay for a maximally random environment. [Free Cumulants and Full Eigenstate Thermalization from Boundary Scrambling](https://arxiv.org/pdf/2509.08060) treats a boundary geometry and a projected influence matrix away from dual unitarity. The test here uses reference multi-time cumulants and sums all orders of repeated local perturbations. It does not justify a volume-independent window for a uniform change on every spatial bond.

## 5A. An open brickwork example through two folds

I now verify (1) for **every** norm-one letter on the first two sites and **every cyclic time list of at most two folds**. The gates can be chosen once and for all, varying with position but periodic in time. There is no averaging over gate choices in the result. This answers the finite-fold issue raised in [the review](https://github.com/OpenRSI-Foundation/physics-commons/issues/8758#issuecomment-8097871276). The zigzag reference of [Fritzsch et al., Section II](https://arxiv.org/pdf/2509.08060) is a different geometry, with a sweep whose depth grows with the bath size. Here one period has depth ten.

### Routing and gates

Use an open half-chain with sites $0,1,\ldots$ of dimension four, i.e. two qubits per site. Layer $t$ puts swaps on bonds $(x,x+1)$ with $x\equiv t\bmod2$. Work in wire coordinates following these swaps. A wire numbered $a$ leaves site zero for the right at layer $2a$. Before that it travels left and waits at zero for a layer. For $a<b$ the two wires cross at bond $x=b-a-1$ and layer $t=a+b-1$. This is verified by following the two trajectories at unit speed. Negative indices are the wires already moving right at the initial time. For any finite time the relevant portion is realized exactly by sufficiently long even open chains.

Group wires $5i,\ldots,5i+4$ into the following roles.

* Slots 0 and 1 jointly give a four-qubit register $P_i$. At the beginning of period $i$, layer $10i$, these are precisely the first two sites.
* Slots 2 and 3 are a second four-qubit register $P'_i$. No letter is inserted on it at this period.
* Slot 4 has a mediator qubit $B_i$ and a control bit $R_i$ in its computational basis. The gates preserve $R_i$ in wire coordinates. Thus the normalized trace averages independent fair bits $R_i$ exactly.

Choose two sequences $f_l,g_l\in\mathbb F_2^8$ for $l\ge0$ as specified below. For a binary label $v$ write $P_i(v)$ for the corresponding four-qubit Hermitian Pauli. Write $D_i(v)=P_i(v)P'_i(v)$. For each $i$ all the $D_i(v)$ commute because their two commutation signs cancel. Write $[u,v]$ for the nondegenerate binary symplectic form giving the commutation sign $(-1)^{[u,v]}$ between single-register Paulis.

At a crossing apply the following controlled gate before the swap. The control wire is the mediator. Each crossing acts on just one two-qubit factor of the indicated $D$, with the same Pauli choice for the corresponding primed and unprimed factors.

1. When the outgoing register group $i$ crosses the incoming mediator $s\ge i$, apply the corresponding factor of $D_i(f_{s-i})$ on the minus eigenspace of $X_{B_s}$.
2. When outgoing mediator $s$ crosses incoming register group $j>s$, apply the factor of $D_j(g_{j-s-1})$ if $R_s=1$ and $Z_{B_s}=-1$.
3. All other crossings just swap.

Each gate is dual unitary. In the control basis a controlled unitary followed by swap has entries $\delta_{d,a}(V_a)_{c,b}$ for input $(a,b)$ and output $(c,d)$. Its space reshuffling is a direct sum of unitaries up to permutations. Local basis changes and the reverse control orientation preserve this property. The crossing formulas give $a=(t-x)/2$, $b=a+x+1$. Increasing $t$ by ten increases both wire indices by five. Thus gate choice uses only the layer modulo ten and the bond location, with no dependence on the length.

### Exact commutation formula

In each fixed control sector, let $W_i(u)$ denote the Pauli of label $u$ inserted on the first two sites at period $i$, pulled back to initial time. It is a Pauli up to sign. For $i<j$ the commutation exponent between $W_i(u)$ and $W_j(v)$ is
$$
 \sum_{i\le s<j} R_s [u,f_{s-i}]\,[v,g_{j-s-1}]
 \quad\text{in }\mathbb F_2 .                                             \tag{5}
$$

Here are details of the wire calculation. Along a register group the incoming interactions with older mediators precede its insertion, and the outgoing interactions with later mediators follow it. Along each mediator the $X$ controls precede the $Z$ controls. The four gates comprising an indicated $D$ can be grouped, preserving order on each wire. Indeed each mediator meets the four consecutive slots in order, and on those slots it occupies the same place relative to all other mediators of each pass. Equivalently each rectangle of crossings can be moved into grouped order by commuting gates on disjoint wires. Negative outgoing wires require no return pass. Their interactions with incoming nonnegative wires all precede the latter wires' interactions with any nonnegative outgoing wire. They can be placed first in the initial state, where they preserve the normalized trace. None touches the two slots of the time-zero insertion after the initial time.

Pull $P_j(v)$ back through its incoming interactions. This appends $Z_{B_s}$ to power $e_s=R_s[v,g_{j-s-1}]$ for $0\le s<j$. Pulling these through the $X$ controls appends $\prod_{i\le s}D_i(f_{s-i})^{e_s}$ with $0\le i\le s$. Those factors propagate no further because they commute with every other paired Pauli. Thus the only commutation in comparing to $W_i(u)$ is with its unpaired $P_i(u)$, giving (5). The second register is essential for this cancellation.

In a time word, the trace vanishes identically unless each time separately has total binary label zero. This follows first at the greatest time from its unpaired Pauli, then at each preceding time. Call such a word balanced. For a balanced word, sorting in ascending time by (5) gives the product of same-time scalar traces times a binary sign. Its exponent is linear in the independent $R_s$. If any coefficient is nonzero, the trace vanishes on averaging the controls. Operators inserted at identical times are kept in their original order.

### Two folds force rank at most one at every cut

For a balanced word let $C_{ij}$, $i<j$, be the binary sum of $u_i\otimes u_j$ over wrong-order pairs, i.e. an occurrence at time $j$ before one at time $i$, using the labels of the individual occurrences. These coefficients are unchanged by cyclic rotation of the word, since the total label at every other time is zero. At cut $s$ collect the matrix with blocks $C_{ij}$ for $i\le s<j$. By two folds there are at most four changes between low and high times. With only two changes the matrix is zero by balance. With four changes rotate the word into low, high, low, high arcs. The crossing matrix is the outer product of the per-time label sums in the second low arc and in the first high arc, so its rank is at most one.

Take the union of open intervals $(i,j)$ with $C_{ij}\ne0$. Each connected component $(a,b)$ has $C_{ab}\ne0$. In fact any two strictly overlapping intervals with outer endpoints $a,b$ have a cut in common and the rank-one matrix at that cut has a nonzero block at $(a,b)$. Iterate over the intervals. For every $a\le s<b$ the crossing matrix is supported inside that span and has nonzero block at $(a,b)$. Write a rank-one factorization into blocks $u_{s,i},v_{s,j}$ by low and high times. The coefficient of $R_s$ in the sorting sign is
$$
 \left(\sum_{i=a}^s [u_{s,i},f_{s-i}]\right)
 \left(\sum_{j=s+1}^b [v_{s,j},g_{j-s-1}]\right).                         \tag{6}
$$
The factors at $i=a$ and $j=b$ have nonzero labels for every cut.

### Fixing deterministic gates

Temporarily choose the $f_l,g_l$ independently uniformly. For a fixed component translated to $(0,n)$, the first factors in (6) for $s=0,\ldots,n-1$ are independent fair bits by triangularity. The newest variable $f_s$ enters through a nonzero linear form. The second factors are independent fair bits by the same argument in reverse order, using $g_{n-s-1}$. The two collections are independent. Thus all $n$ products vanish with probability $(3/4)^n$.

This can be excluded simultaneously whenever the number $m'$ of occurrences inside the **closed** span is at most $n/128$. Restricting the word to these times preserves balance and does not increase folds. Its crossing matrices inside the span are unchanged, since no interval through an interior cut reaches outside. Up to cyclic rotation, any such word is composed of four weakly monotone runs of alternating direction, allowing empty runs. For each length $m'\ge1$ there are at most
$$
 2\cdot256^{m'}\binom{4(n+1)+m'-1}{m'}
$$
possibilities by counting multiplicities in the four runs and assigning the Pauli labels. Translation in time requires no further factor, since (6) depends on differences. For $n\ge128$, $m'\le n/128$, the factors other than two are bounded by $\exp(0.12 n)$ by $\binom Nk\le(eN/k)^k$. The expected count of violations is below $\sum_{n\ge128}2n e^{-0.16n}<1/2$. Hence one fixed choice of all gates excludes every such violation.

These sequences can also be selected computably, without an efficiency claim. Having fixed the first $p$ pairs of labels, compute conditional expected counts truncated in $n$ for each possible next pair. The discarded expectation is bounded by the displayed tail times $2^{16(p+1)}$. Make that bound less than $2^{-p-3}$ and choose the lexicographically first minimizer of the finite conditional expectation. By the averaging property, the expected count increases by at most $2^{-p-3}$ at that step, hence stays below one. Each possible violation depends on only finitely many labels, so none occurs in the limit.

### From moments to free cumulants

Consider a full list of length $m$ with time span $n>384m$. Call a closed interval of integer endpoints dense when its length is positive and at most 128 times the number of occurrences of the list it contains. The union of dense intervals within the span has length at most $384m$. Greedily select a longest interval and discard all those meeting it, then repeat. The discarded intervals at each step are covered by the triple dilation of the selected interval. Selected closed intervals have disjoint occurrences. Hence some unit cut $s$ inside the span is crossed by no dense interval.

At that cut **all subsequences** have the moments of free low and high families, retaining their within-side moments. It suffices by multilinearity to use Pauli labels. Unbalanced words have zero trace and zero free prediction, since any nonzero within-side block moment requires balance. For a balanced word with just two alternating arcs, the crossing matrix is zero and the internal signs of the low and high factors use disjoint ranges of $R_s$ variables. This gives the product of their moments. With four arcs, if the crossing matrix is zero, one side has zero per-time labels in each of its arcs. Both of those arc products are scalars. Indeed with two folds each high arc has a single maximum run and each low arc a single minimum run, so equal-time labels in a balanced arc can be contracted from its extremum outwards without any commutation. This again gives precisely the free prediction. If the matrix is nonzero, all four arcs are centered by imbalance. Freeness predicts zero. The actual moment is also zero because the component crossing the cut has length greater than 128 times its number of occurrences, by the choice of cut, and (6) has a nonzero coefficient somewhere inside. This proves the asserted agreement. By moment–cumulant inversion the mixed cumulant on the full list vanishes.

For the remaining lists $V\le4n\le1536m$, so the general $16^m$ bound suffices for (1), for instance with $\mu=1/1536$, $D=16e$ and $C_1=C_2=1$. This proves (2) through $k=2$ for arbitrary small repeated kicks on these two boundary sites. Such kicks can genuinely break dual unitarity. For example at the first swap use an additional $e^{ig\,{\rm SWAP}}$ on the same bond. Its product with swap has a nonzero identity component and fails the spatial unitarity test for small nonzero $g$ (a computational input initially on one site leaves a nonzero same-site traceless component after tracing the second).

This example only demonstrates the finite-fold test requested in review. In fact the reference is **not** free to all orders. For two Hermitian Pauli probes in the stated interval, at any fixed control labels they commute or anticommute, so their product to the fourth power is the identity. The normalized eighth-order moment is one. Thus this reference cannot establish the original all-order target. It gives a nontrivial stability result for second and fourth moments and also separates the finite-fold and all-order requirements.

[Finite checks](boundary.py) · [Output](boundary_output.txt). The code checks the conditional commutation formula by following individual wires, the cut rank on finite lists and the counting exponent. The argument for the full infinite gate choice is the probability bound above.

## Reproduction

Run `python -B -I -X utf8 check.py` with NumPy and SciPy. The [output](check_output.txt) covers the cut and fold inequalities on ternary time labels through length seven, the insertion and split derivative against direct evolution on a four-qubit Floquet ring, and a two-site interval with dual-unitary exterior gates. These test identities independently of any multi-fold decay hypothesis. Run the additional boundary check separately with the same Python flags.
