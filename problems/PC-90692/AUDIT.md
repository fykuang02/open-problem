# Independent check of the odd input and shell masses

The relevant input to [proof.md](proof.md) is a susceptibility inequality at $a=\log(P/U)/2$. Its construction comes from [Hübner #398130 as pinned by He](https://github.com/Greyyy-HJC/ising-3d/tree/4e36f0ba0bacf6c1c0287b9d94e56119049c572d/N8/huebner21-7). The shell enclosures come from [He #13270](https://github.com/OpenRSI-Foundation/physics-commons/issues/13270). We did not adopt the floating contractions or run any downloaded program. The numerical arrays are extracted as data from the pinned files. This note describes the checks required by our proof. It does not certify unrelated later chapters or other variants of the upstream submissions.

## The field step

Let $F$ be the signed odd polynomial of [proof.md](proof.md), $S_C$ the sum of core spins and $L_h$ the core restoration map with extra factor $\exp(h S_C)$. A central reflection leaves the puncture invariant. A displaced reflection acts in the full lattice. Pairing each site with its reflected partner and conditioning on all relative signs turns paired edges into couplings $a(1+r_i r_j)$ and edges to the mirror plane into $a(1+r_i)$. Terms joining partners directly are constants. Uniform fields become nonnegative after folding. Thus the sign-selected product on the retained half has nonnegative expectation. Translation invariance cancels every congruence term. In particular the **three full-lattice reflection tests enter $F$ with a minus sign**, giving $\langle F\rangle_h\le-Mm(h)$.

On the punctured graph use the universal tests $T$ and the displaced stripped tests $D_\ell(h)$ of Hübner. Write $D(h)$ for their positively weighted sum. The odd certificate gives a nonnegative orbit sum for every coefficient of $L_0(F)-D(0)-\sum wT$. Cubic invariance and GKS in the punctured plus state at uniform field $h\ge0$ therefore give
$$
 E_h^*[L_0(F)-D(0)]\ge0 .
$$
The stripped tests require restoring the field on every core spin, even in the graph with a subset of the core bonds erased. After this restoration $E_h^*D(h)\ge0$ by the displaced reflection argument. The fields on the shell are already in $E_h^*$. The expansion $D(0)=D(h)-hD'(0)+O(h^2)$ is uniform on the finite shell. Consequently
$$
 0\le\langle F e^{-h S_C}\rangle_h+h\langle D'(0)/L_h(1)\rangle_h+O(h^2).
$$
At zero field this implies zero spontaneous magnetization. The ordered plus and minus coupling gives uniqueness. Letting $h\downarrow0$ after division by $h$ bounds the limsup of $M m(h)/h$ by the right hand side of (1) in [proof.md](proof.md). At fixed finite free volume, monotonicity bounds the origin magnetization by $m(h)$ for $h>0$. The zero-field limits of both magnetizations vanish, so taking the one-sided quotient and then exhausting the free volumes proves the claimed inequality for susceptibility. There is no interchange of an infinite-volume derivative with the Taylor series of a strip.

## Row checks

The untrusted numeric payloads are parsed by [verify.py](verify.py). The two compressed arrays are hash-pinned. The list of 78 compensated projections is read with literal evaluation. Only masks, integer parameters and row multipliers are used. For every numerical type, [odd.py](odd.py), [stars.py](stars.py), [graphs.py](graphs.py) and [sum_graphs.py](sum_graphs.py) check the geometric assumptions as part of their computation.

* The 115 congruences are checked by actual translations and signed coordinate permutations. The 540 folded masks are checked for retained-half support, positive weights and valid sign masks, and are expanded by multiplying one pair factor at a time. The odd polynomial and the even source assembled from it agree with the independent expansion in [verify.py](verify.py). In particular the latter has 43,242 entries for the stated candidate.
* For a displaced strip, erase every core bond whose reflected endpoints both lie in the ball. This is an invariant deletion since a bond internal to the ball necessarily meets the core. The remaining bond counts are 21, 30 and 24. The five or one prescribed core spins are substituted and the unmatched arms summed. The four types of masks obey the restrictions of Appendix B of the pinned witness. [direct.py](direct.py) instead directly sums the original 128 assignments for each of 48 shell words and checks both the signed odd numerator and the first derivative including the core fields. It uses all 6,144 assignments, without spin reversal.
* The 1,130 reinforced paths use central folds. With a moving endpoint only paths with positive relative sign are retained. In the coordinate plane, two possible reinforcements per cardinal point give 16 choices. All 28 bonds in each choice are checked to be distinct. Averaging the two strength assignments per pair of paths leaves an extra nonnegative multiple of the monomial with the two far endpoint spins inserted. This has retained-half support. The three individual paths use GKS. The 507 planar rows are checked by summing the 12 middle spins of the three-layer planar ring and taking the independent spin averages at its inner and outer sites.
* For the 38 disagreement tests and 55 recoloring tests, all moving shell labels are nonadjacent. Conditional on relative signs, a negative-sector spin has zero field. Upon summing it, the prescribed factor $1+\epsilon\gamma\sigma$ costs $1+\epsilon\gamma\tanh(2a s)$, nonnegative because $\gamma\tanh(2a d)\le1$ at strict-side degree $d$. A recolored label contributes the difference of a positive-sector hyperbolic cosine and $\lambda$ times the negative-sector hyperbolic cosine. The positive-sector spin expansion has nonnegative coefficients and constant term at least $\cosh(2a)^b$ at fixed-plane degree $b$. The latter dominates $\lambda\cosh(2ad)$ as checked with integers. A nonnegative field on the positive sector only improves the constant term. The final spin sum of an inserted monomial is nonnegative by the high-temperature expansion.
* In the compensated comparisons each projector identifies hostile labels to a negative anchor and positive labels to the anchor. For every third-layer vertex meeting a hostile incidence the code finds exactly one hostile label and at least one positive incidence from the same block. Cancel one such pair without copying either edge. The remaining field on the anchor is nonnegative by the checked cardinalities. Couplings on copied bonds remain nonnegative after fixing all auxiliary spins relative to the physical ones. Graphs with one or two paths use distinct allowed fourth-layer intermediates. The six sets of 397, 2, 79, 103, 72 and 440 rows are all computed by a common alternative procedure. For each shell assignment after projection, sum the at most four configurations of the fourth-layer auxiliary spins. With $r$ signed incidences of which $p$ prefer a positive spin, the third-layer spin contributes
$$
  \frac{(2P)^p(2U)^{r-p}+(2U)^p(2P)^{r-p}}{2(P+U)^r}.
$$
  At most 78 inner and 6 outer bonds are used. Pad all terms to denominator $(P+U)^{84}$. An untouched one-leg spin contributes one. The procedure uses no tabulated ratio formulas. Walsh transformation over the unpinned labels recovers the inserted polynomial. Lifting to odd masks and expanding the projectors recovers the coefficients on the original shell.
* In a comparison graph repeated physical vertex images are allowed. For each physical configuration the auxiliary-to-relative spin map is still a bijection on the labeled vertices. Each retained comparison edge maps injectively to a physical bond. At coupling $\log(R/U)/2$ its effect in absolute value is at most $a$, since $U<R<P$. Conditional on the relative signs the physical law remains ferromagnetic. Every graph tests all 18 marked sites using the first label with each given image. The checker validates all odd insertion masks, all relative sign masks, and all 1,284 positive multipliers.

## Error bounds and assembly

The arithmetic for graph contraction in [contract.py](contract.py) represents a positive number as $(1+f/2^{52})2^e$, stored as a 64-bit integer with high 12 bits $e$. Factors are either one or $R/U$ and are exact. Multiplication splits the 53-bit mantissa into 26 low and 27 high bits, adds the carry from the low part, and truncates downward. Addition aligns the smaller exponent with a downward shift, ignoring gaps of at least 63 because the shifted mantissa contributes zero. The final normalization in either case rounds down. A positive gate has relative loss less than $2^{-52}$. All partial weights lie between one and $(R/U)^{2250}2^{982}<2^{2482}$ since $R^3<4U^3$. Products combine disjoint edge histories.

The contraction tree has one leaf per retained edge. The checker verifies that each non-root node is used exactly once, every nonmarked vertex is summed out exactly once, all retained axes agree with the marks, and each sum eliminates at most four vertices. The product gate count is one less than the number of leaves. For $k$ simultaneous spins charge $2^k-1$ addition gates. The sum of these charges and the number of leaves is at most 3,600 for each tree. Conditional table reuse under global spin reversal preserves the exact weight and the same relative bound even if it changes the order of sums. The output relative loss is at most $\delta=3600/2^{52}$. The 2,304 boundary arithmetic checks are diagnostic.

Use arbitrary-size integers for the Walsh transform, then floor the ratio to the empty moment at scale $2^{60}$. Every signed nonempty coefficient is increased by $2^{21}$ units since
$$
  2\delta/(1-\delta)+2^{-60}<2^{21}/2^{60}.
$$
The empty coefficient is exact. For each graph test the XOR shift maps the even masks bijectively to all odd masks. Each cubic orbit has size at most 48. The signed limbs at radix $2^{30}$ therefore sum within signed 64-bit range, and recombination and multiplication use arbitrary precision. The non-graph penalties are separately rounded upward at scale $2^{288}$ and their sum upward at scale $2^{60}$. The exact restored polynomial is recovered from the rotation sum by dividing each orbit coefficient by 48, checking divisibility. Its remaining denominator is $128\,2^{18}(PU)^{18}$. The residual test in [audit.py](audit.py) requires each of the 3,220 signed integer residuals to be nonnegative. The printed digest is a diagnostic.

## Shell table rerun

[recompute.py](recompute.py) implements the lexicographic construction of layers 2 through 5, optionally wiring layer 6 to plus. It checks the edge counts 78, 150 and 246 before the outer boundary. Each layer-five spin can be summed directly for fixed adjacent layer-four spins. The 104 variables on layers three and four are eliminated using the pinned numeric order from He. The output factors have at most 17 remaining arguments. Each interval has a common exponent and an upper mantissa in $[2^{62},2^{63})$. Split either input mantissa into 31 low and at most 32 high bits. The sum of cross products is below $2(2^{31}-1)(2^{32}-1)+1<2^{64}$, and the 62-bit shifted result is below $2^{64}$. The code rounds each product or aligned sum outward and accounts for a final carry. For a shift of 64 or more the aligned smaller mantissa is enclosed by $[0,1]$. Intermediate exponents fit signed 32 bits by the 840-bond and 206-spin counts. Each binary operation can contribute at most a factor two per normalization in the upper bound. A 40,000 exponent limit is ample. Each of the two tables of 6,456 weights was reproduced byte for byte.

## Reproduction

Use the three files in [proof.md](proof.md) and Python, NumPy 2 and Numba. In a fresh directory run the following commands. For a clean rerun exclude any existing recomputed tables and graph caches.

~~~text
python -I -B recompute.py --all
python -I -B contract.py --all
python -I -B audit.py --fresh
python -I -B direct.py
python -I -B verify.py
python -I -B rank.py
python -I -B endpoint.py
~~~

Single-threaded throughout. The graph outputs are the only long-lived checkpoints required between commands. Optional acceleration variants and numerical search scripts are not needed for the proof.

## Two orders of contraction

The commands above give the first replay with a reversal cache. It had zero negative residuals and a scaled minimum of $95\,524\,194\,405\,729$ after downward rounding at $10^9$. Its residual digest differs from He's. Reversing spins in an intermediate tensor may reverse the order of arithmetic operations. The signed error bound applies to either ordering.

The second replay shared identical subtrees across related graphs and cached only the same pin words in those subtrees. Use the following two commands instead of the contract and audit commands above to reproduce this order.

~~~text
python -I -B batch.py --all --direct --write
python -I -B audit.py --direct --fresh
~~~

In this mode the audit gave a minimum of $95\,524\,197\,830\,496$ at the same scale, and the complete residual hash matched the target. The [actual run](ordered.txt) used the already generated, digest-checked non-graph rows from the first replay. The second contraction ran with the resume flag in a separate directory and recorded all 27 output digests. All 54 binary files were later checked against both their manifests and the corresponding penalty records. The independent test of positivity uses the actual integer residuals. Matching a digest alone would be insufficient.
