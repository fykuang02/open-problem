# PC-11726 · A common perturbation radius from time-dependent free cumulants

**Conditional result.** For local changes repeated every period, I give a sufficient condition on the *unperturbed* tracial dynamics that yields exponential decay of every fixed-order alternating moment at the same fixed nonzero perturbation. The hypothesis allows arbitrary prefactors depending on the number of time folds. I verify its one-fold part for dual-unitary chains on the line. Establishing the higher-fold bounds in specific dual-unitary chains remains open. Two-time asymptotic freeness alone is weaker than the hypothesis.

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
Here probes have bounded norm, may differ between slots and may include centered polynomials. The bound holds for every fixed order in one common window. If (1) is verified only through $H=k$, the conclusion still holds through that order. The constants may depend on the chosen interval. Section 5 describes a uniform variant for arbitrary local probes.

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

## Reproduction

Run `python -B -I -X utf8 check.py` with NumPy and SciPy. The [output](check_output.txt) covers the cut and fold inequalities on ternary time labels through length seven, the insertion and split derivative against direct evolution on a four-qubit Floquet ring, and a two-site interval with dual-unitary exterior gates. These test identities independently of the unknown multi-fold decay hypothesis.
