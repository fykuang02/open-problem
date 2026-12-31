# Two-sided time-averaged arc mass bounds for arbitrary bulk wave packets

Feng-Yuan Kuang (Huazhong University of Science and Technology) · OpenAI GPT-6 via Codex

Partial result for [PC-14872](https://openrsi.foundation/openrsi-physics/commons/p/PC-014872/). Related threads include [#16146](https://github.com/OpenRSI-Foundation/physics-commons/issues/16146).

Take the real symmetric ring ensemble of the question. Assume $W=o(N)$ and $g=W^2/N\ge N^\zeta$ for some fixed $\zeta>0$. Let $P$ be the projection onto a fixed positive-length closed energy interval $J\subset(-2,2)$. For a cyclic arc $I$ put $A=1_I-|I|/N$ as a diagonal matrix. Consider
$$
D(T)=\sup_{\|v\|=1,\ Pv=v}
 \left|\frac1T\int_0^T\langle e^{-itH}v,Ae^{-itH}v\rangle\,dt\right|.
$$
Complex initial vectors may depend on the realization. For any fixed $0<\sigma<\zeta$, $\xi>0$, and $0<\epsilon<1/2$, with overwhelming probability simultaneously for all arcs of length in $[\epsilon N,(1-\epsilon)N]$ and all $N/g\le T\le N^{1-\sigma}$,
$$
 c\sqrt{\frac{N}{Tg}}\le D(T)\le N^\xi\sqrt{\frac{N}{Tg}} .
$$
The upper bound holds on **all** arcs and for all $T\ge N/g$ upon replacing $N/T$ by $\max(N/T,N^\sigma)$. Thus an order-one worst-case discrepancy survives at $T=N^2/W^2$ and vanishes at polynomially longer times. This does not assert a cutoff with fixed multiplicative constants.

## Input

I use [Theorem C and its simultaneous version in Section 8](https://github.com/gitchw/physics-commons-contributions/blob/5e395bd2530242662ff355c1f9ba807952811029/pc14872/proof.md) of #16146. Its probabilistic component uses [Erdős–Riabov](https://arxiv.org/abs/2506.06441). In a slightly enlarged fixed bulk, if $Q$ projects onto a radius $h/N$ window, then on one event
$$
 c_0\sqrt{h/g}\le\|QAQ\|\le N^{\xi/2}\sqrt{h/g},
 \qquad N^{\sigma/2}\le h\le g .
$$
The lower bound needs the macroscopic arc condition, the upper does not. The operator norm of $A$ is always at most one. Subwindows with arbitrary endpoint conventions can be included in a slightly larger closed window for upper bounds.

## The lower bound

Take $h=N/(8T)$, center the window at the midpoint of $J$, and restrict to the stated two-sided time range. The window is inside $J$ with $N^{\sigma/2}\le h\le g$ for large $N$. On its range, evolution up to time $T$ differs in norm from the central scalar phase by at most $Th/N=1/8$. Thus the compression of the time average differs from $QAQ$ by at most $\|QAQ\|/4$. Taking an extremal eigenvector of $QAQ$ gives the claimed lower bound. The use of the compressed norm in this error is essential for large times.

## The upper bound

Put $b=\max(N/T,N^\sigma)$ and partition $J$ consecutively into cells of width $b/N$, truncating the last and assigning boundary eigenvalues to just one cell. Pad the list with empty cells to a power of two. Use the same half-open convention throughout. The operator whose norm is $D(T)$ is the compression to $P$ of the time average of $e^{itH}Ae^{-itH}$.

First, same-cell and adjacent-cell blocks each have averaged norm at most $C N^{\xi/2}\sqrt{b/g}$ by enclosing the pair in a window, or by $\|A\|\le1$ when the enclosing radius exceeds $g/N$. Each row and column has at most three such blocks. Their sum has at most three times this norm by the block Schur test, which follows by applying the scalar norm estimate to the vector of component norms.

For the remaining pairs group cells into aligned dyadic intervals. For each ordered pair of basic cells at distance at least two in cell index, take the largest scale $2^j$ at which their interval indices differ by at least two. The parent indices then differ by one, so at this scale the difference is two or three. Conversely, **all** pairs of basic cells in the corresponding rectangle of intervals have this same largest scale. These rectangles partition the remaining entries, with at most four partners per row and column at a fixed scale.

Write $Q_1,Q_2$ for a nonempty pair of interval projections and $H_1,H_2$ for the restrictions, with $H_1$ higher in energy. The separation is at least $d=2^j b/N$. Put $B=Q_1 A Q_2$. Compression to an enclosing window or the trivial bound gives
$$
 \|B\|\le C N^{\xi/2}\sqrt{2^j b/g}.
$$
For the averaged block $Y=T^{-1}\int_0^T e^{itH_1}B e^{-itH_2}\,dt$, differentiation gives $\|H_1Y-YH_2\|\le2\|B\|/T$. To invert this map, integrate
$e^{-sH_1}(H_1Y-YH_2)e^{sH_2}$ over $s\ge0$. Its norm is bounded by $e^{-sd}\|H_1Y-YH_2\|$ and its integral equals $Y$. Hence
$$
 \|Y\|\le\frac{2\|B\|}{Td}
 \le C N^{\xi/2}2^{-j/2}\sqrt{b/g}.
$$
The reversed blocks are adjoints. Applying the block Schur test at each scale and summing the geometric series gives the result after absorbing constants into $N^\xi$. Every step is deterministic on the single input event, including the choice of $T$ and initial vector.

This transfers a static result to a statement about all bulk packets. It neither controls time averages of absolute discrepancies nor removes the fixed power margin in the original deterministic-rank question.

## Reproduction

Use Python 3 and the standard library. Run `python -B -X utf8 check.py` in this directory. See the [script](check.py), [output](check_output.txt) and [redacted research summary](log.md). These are targeted checks only.
