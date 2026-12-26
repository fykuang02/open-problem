# PC-6413 · A strict extension past the Dobrushin interval for complex hard-core dynamics

**Partial result.** Put $D=\Delta\ge3$. There is a graph-independent complex neighborhood of
$$
 \left[0,\frac{1+a/8}{D-1-a/8}\right],
 \qquad z=e^{-2(D+1)^3}[4D(D+3)]^{-(D+3)},\quad M=(D+1)^6,\quad a=\frac{z}{100M},
$$
on which the random-scan matrix has spectral radius below one modulo constants. Each vertex can choose its own activity in this neighborhood. In particular the interval goes strictly past $1/(D-1)$. The extension is extremely small. This does not reach $2/(D-2)$ or the tree threshold.

[Sokal, Section 4](https://arxiv.org/pdf/cond-mat/0004231) discusses the spectral question and higher differences. Partition-function zero-freeness, as in [Peters and Regts](https://arxiv.org/pdf/1701.08049), is distinct from contraction of this particular update. The key here is to sum mixed differences by their final support, and to test a local obstruction to propagation along a whole history. The obstruction works irrespective of the initial unmarked configuration. This permits a complex perturbation even when the ordinary one-step branching estimate is marginal.

## 1. Reduction and norm

Set $p_x=w_x/(1+w_x)$, $p_*=(1+a/4)/D$, $h=a/(8\cdot 2^D)$ and $\tau=ah/8$. First take a connected graph on $n>D+1$ vertices. It suffices to assume $|p_x|\le p_*$ and $|p_x-r_x|\le\tau$ with real $0\le r_x\le p_*$. The intervals in the result transform into $[0,(1+a/8)/D]$, strictly within these constraints.

For independent nonempty $A$, write $I$ for any independent set disjoint from $A$ and its neighbors. Define
$$
 F_A(I)=h^{|A|}\sum_{S\subseteq A}(-1)^{|A|-|S|} f(I\cup S),
 \qquad \|F\|=\sum_A\sup_I |F_A(I)|.
$$
The singletons detect every nonconstant function. We construct a nonnegative matrix $R$ on pairs $(A,I)$ such that the array associated with $nP f$ satisfies $|F(nP f)|\le R|F(f)|$ entrywise. Each row is a sum over updated sites $x$. Call $A$ the marks.

* A marked site contributes zero, since its resampling is independent of its old value.
* An unmarked site with no marked neighbor contributes an ordinary real heat-bath update of $I$ at $r_x$. In addition, when no neighbor of $x$ belongs to $I$, include the entry to $(A\cup\{x\},I\setminus\{x\})$ with weight $\tau/h$. This bounds the difference between the real and complex updates.
* An unmarked site with $S=A\cap N(x)$ nonempty contributes the identity. In addition, if no neighbor of $x$ is in $I$, include the entry to $((A\setminus S)\cup\{x\},I)$ with weight $|p_x|h^{|S|-1}$. Indeed $x$ was vacant, and the occupation term occurs only when every coordinate in $S$ is absent. Differencing those coordinates contributes the sign $(-1)^{|S|}$.

The ordinary part for an unmarked site adjacent to a mark can also be viewed as an update with that mark fixed occupied. Its output at the site is always zero. In particular, every ordinary part has total weight one. A change of marks has a deterministic background map with a feasibility test.

## 2. Reading a positive matrix expansion backwards

For a fixed final support $B$, expand $e^{R-n\,\mathrm{Id}}$ over unit time as the exponential series with ordered event times. Bound the row sum to that support, taking the supremum over the initial background **separately at each initial support**, then summing over initial supports. We describe an upper bound by a reverse process started with $B$. It will be strictly less than one.

The reverse event at an unmarked site has rate one and leaves marks unchanged. Its auxiliary independent uniform number is used later for the ordinary forward update. At a mark $x$ propose these events:
1. Replace it by one neighboring mark, at rate $p_*$ for each of $D$ neighbor slots. Missing neighbors kill the history. A real slot must pass an independent uniform test with probability $|p_x|/p_*$.
2. Replace it by a subset $S\subseteq N(x)$ of size at least two, at rate $p_* h^{|S|-1}$ for each such subset. Require the same uniform test.
3. Delete it at rate $\tau/h$.

An incompatible replacement, including a collision or resulting adjacency of marks, kills the history. So does deleting the last mark. The reverse of a deletion is the addition in the second row rule. The reverse of a replacement is the last rule there, since the other marks are not adjacent to $x$. Test all remaining background constraints in forward order, using the recorded uniform numbers for real updates. History weights are zero on failure. We may upper bound the survival indicator by the existence of **some** compatible forward initial background for that history.

For precision, the ordinary part of each forward matrix entry is the integral of a deterministic map over a uniform number. The extra terms are rates times such maps with possible rejection. Ignoring background tests, each labeled forward history ending at $B$ has a unique reverse list of marks, sites and replacements. Integrating the tests reproduces the rate products, and moving a background supremum inside the integrals only increases the bound. The reverse proposal total $\ell(A)$, counting rejected proposals, satisfies
$$
 \ell(A)\le n+a|A|,\qquad
 b:=p_* 2^D h\le a/8.
$$
Indeed each unmarked site contributes one, each mark at most $Dp_*+b+\tau/h$. The exponential series has prefactor $e^{-n}$ while the ordered reverse history density contains $\exp(-\int_0^1\ell(A_s)\,ds)$. Thus the desired upper bound is
$$
 \mathbb E_B\left[\exp\left(a\int_0^1 |A_s|\,ds\right)
 \mathbf1_{\{\text{no rejection and some feasible background}\}}\right]. \tag{1}
$$
For convenience continue the reverse proposals after any failure, performing invalid mark changes as null events. No ordinary forward update uses a future random number to decide its occupation.

## 3. A uniformly fatal event

Implement the proposals with independent rate-two clocks at every site, thinning by marks at the instant of the clock. Unused rings are null. Assign independent auxiliary uniforms, including to rings never used. Choose greedily a subset of the initial reverse marks $B$ at mutual distances greater than six. There are at least $|B|/M$ chosen centers, by the radius-six volume bound.

At such a center $i$ choose a two-edge path $i,x,y$ with $y$ at distance two from $i$. It exists because the component has more than $D+1$ vertices. Use only clocks in the radius-three ball. Require exactly the following rings, in **reverse** order, one per successive slot of length $1/(D+3)$, with no other rings in that ball. If fewer slots are used, leave the remainder empty.
* Propose the single hop $i\to x$ and then $x\to y$ by the specified neighbor slots. For the first acceptance uniform require a value above $3/4$.
* Give $i$ an ordinary ring with occupation uniform below $1/(2D)$.
* Give every neighbor of $i$ one ordinary ring with uniform above $1/2$, in a prescribed order.

These are restrictions on clock labels independent of actual acceptance. If both hops pass, then $r_i\ge3p_*/4-\tau>1/(2D)$. The mark now at $y$ is not adjacent to $i$. No other mark can be adjacent to $i$ at these ordinary rings, since initially $i$ was marked and no outside event can reach its neighbors in one step. In particular all required ordinary rings are at unmarked sites. In **forward** order the neighbors are cleared, including any forced vacancies. Then $i$ becomes occupied. No outside update can remove it before the forward move $y\to x$. That move requires all background neighbors of $x$ vacant, contradicted by the occupation of $i$. Thus either some earlier test fails or this move necessarily fails. This argument is independent of every initial background choice.

The event has probability at least $z$. The no-other-ring factor is at least $e^{-2(D+1)^3}$. Each prescribed label has rate at least $1/(4D)$ including its uniform requirement. The balls are disjoint and use independent labels. Consequently the survival probability in (1) is at most $\exp(-z|B|/M)$.

## 4. Cost of changes of order and the discrete-time conclusion

Only the multi-neighbor replacements can increase $k=|A|$, at total rate at most $b k$, by at most $D$ each. For $0\le s\le1$ write $H(s)=1+4as$, so $H(s)^D\le2$. Then
$$
 H'(s)/H(s)\ge 2a + b(H(s)^D-1).
$$
The function $H(s)^k$ therefore dominates the exponential moment with potential $2ak$ and terminal value one over time $s$. Directly, multiply $H(1-s)^{|A_s|}$ by $\exp(2a\int_0^s|A_u|du)$ and take its drift, which is nonpositive. By Cauchy–Schwarz, (1) is at most
$$
 \exp\{(2a-z/(2M))|B|\}\le e^{-48a}.
$$
Summing the resulting column estimates against the background suprema gives $\|e^{R-n\,\mathrm{Id}}g\|\le e^{-48a}\|g\|$ for nonnegative arrays. For a quotient eigenfunction with eigenvalue $\lambda$, $n|\lambda|\,|F|\le R|F|$. Positivity and exponentiation yield $e^{n(|\lambda|-1)}\le e^{-48a}$. This step controls the **modulus** for discrete time, including complex eigenvalues.

For connected graphs of size at most $D+1$ compactness suffices. At any allowed real vector every state can reach the empty set by a sequence of clearings of positive probability, and that set has a self-loop. The only closed class is aperiodic, giving strict contraction in spectral radius on the quotient. There are only finitely many such graphs and the real parameter cubes are compact. By continuity one common open tube of positive radius about the interval works also on these graphs and can be shrunk to satisfy Section 1. Finally, independent components give a weighted sum of commuting single-component transition operators, with weights equal to their size fractions. Triangularizing each factor shows that every eigenvalue other than the simple constant one is strictly inside the disk. This proves the stated connected neighborhood result.

## Checks

Run `python -B -I -X utf8 check.py` with NumPy. The script checks the signed mixed-difference identity for every input delta function on small graphs, including triangles and a star with a high-order change. It exhausts marked supports on a six-cycle and a graph with a triangle and tests the fatal event against every feasible starting background in the forward direction. See [output](check_output.txt). The inequalities above, rather than numerical diagonalization of an exponentially small margin, give the extension.
