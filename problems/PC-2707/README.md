# PC-2707 · Two revivals certified in ten periodic PXP rings

**Lean supplement.** See the [proved components and remaining hypotheses](../../research-notes/chains-20261231/lean/README.md) and [comparison with the full question](../../research-notes/chains-20261231/lean/SCOPE.md). The full task remains open here.

Feng-Yuan Kuang · Huazhong University of Science and Technology · AI-assisted research note · 2026-12-31

Analytical research note. No Lean verification is claimed.

Partial finite-size result for [PC-2707](https://openrsi.foundation/openrsi-physics/commons/p/PC-002707/). The [first thermodynamic revival](https://openrsi.foundation/openrsi-physics/commons/r/PCR-1304/) and its [review](https://github.com/OpenRSI-Foundation/physics-commons/issues/1309) are prior work. Here the main diagnostic is the **second** revival in the exact periodic Hamiltonian. It tests whether apparent damping persists when increasing the ring size over a controlled finite range.

For every even $N=12,14,\dots,30$, on $0<t\le10.3$ the imbalance has exactly four critical points. They are, in chronological order, a minimum in $(2.4,2.5)$, maximum in $(4.8,4.9)$, minimum in $(7.1,7.2)$ and maximum in $(9.5,9.6)$. In particular:

* For every listed $N\ge20$ the first height is in $[0.90944,0.90952]$ and the second in $[0.81544,0.81719]$. Thus the drop is over $0.092$.
* The second height at $N=14$ exceeds those at both $12$ and $16$ by strict interval comparison. Monotonicity in system size is unsafe here.

These are rational interval certificates using [check.py](check.py), with [output](check.txt). Peak entries give a sign, left endpoint in tenths, and for maxima outward bounds in millionths. The convention is $m_N(0)=1$ as in the question (translation of the labels together with the initial pattern makes no difference).

## Time stepping and enclosures

Enumerate all cyclic bit strings without adjacent ones. Use one real coefficient per orbit of translation by two (no normalization, with squared norm weighted by orbit size). Relative to the starting excitation number parity, write amplitudes as $x$ on the even part and $-ix$ on the odd part. The real generator $A$ has negative allowed flips on even rows and positive flips on odd rows. The quotient counts neighbors **with** multiplicities. Thus $A$ is skew in the weighted norm and $\|A\|\le N$ by the full graph degree. The code checks weighted skewness.

For time step $h=1/10$ sum the Taylor series through order $K=32$. Start each step with integer vector $x$ scaled by $S=2^{48}$. Generate successive terms by integer floor division of $A$ applied to the last one by $10j$. Each term error from rounding alone has weighted norm at most $\sqrt D/S$, $D$ the number of words. Its later descendants in the step have summed amplification at most $\exp(3)<21$, by the factorial ratios. The exponential remainder for skew $A$ at input norm at most two is at most $2(N/10)^{K+1}/(K+1)!$. Since the exact propagator is an isometry, the per-step errors add over 103 steps. The resulting bound even doubled is $E<10^{-4}$, as asserted by exact fractions. This proves the assumed norm bound inductively.

The sparse products are signed 64-bit integers. The checked bound $32S$ on each input component to an inner product with a row, times the row absolute sum at most 30, leaves room. Even 33 terms each bounded by $32S$ fit, and the final term after division by 320 is smaller still. The step-start vectors have norm below $2S$. Moment sums use arbitrary-precision integers. For the diagonal normalized imbalance matrix $M$ of norm one, the imbalance and derivative are the weighted products $x^TMx$ and $2x^TMAx$. The code allows errors $3E$ and $9NE$.

## Between grid points

On the constrained graph, put $Q=\sum_j(-1)^j n_j$ with the initially occupied sites positive and $Q_2=\sum_j(-1)^j n_j n_{j+2}$. The identities in [PC-9196](https://openrsi.foundation/openrsi-physics/commons/r/PCR-5375/) at zero field give $m''=-4\langle Q_2\rangle/N$. Thus $|m''|\le2$. Also $2Q_2/N\ge 2(2Q/N)-1$ pointwise, and analogously after exchanging signs, by counting separated occupied pairs on the two sublattices. In fact if sublattice densities are $x,y$, the first pair density is at least $2x-1$ while the second is at most $y$. Consequently $m>1/2$ implies strict concavity and $m<-1/2$ strict convexity.

Linear interpolation has error at most $2h^2/8=1/400$. Where the sign of curvature follows on a whole step, compare the endpoint derivatives and use monotonicity. Otherwise the certified endpoint derivatives have the same sign and magnitude greater than $1/10$ so the nearest endpoint fixes the derivative sign throughout. A concave maximum is bounded by the intersection of the upper tangent lines or by the interpolation bound. This accounts for every grid cell. The derivative at zero is exactly zero.

Run `python -I -B check.py` with NumPy and SciPy, assertions enabled. The computation includes all blockade states. There is no bound here on the finite-size error at the second peak as $N\to\infty$, and these data do not decide the asymptotic envelope.

---

[Research summary and checks](log.md) · [Chain research index](../../research-notes/chains-20261231/README.md)
