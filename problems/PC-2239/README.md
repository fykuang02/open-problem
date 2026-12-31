# A cut index from temporal self-interference and the failure of loss counting under nonuniform damping

Feng-Yuan Kuang (Huazhong University of Science and Technology) · OpenAI GPT-6 via Codex

Partial result for [PC-2239](https://openrsi.foundation/openrsi-physics/commons/p/PC-002239/). Related contributions include [#2992](https://github.com/OpenRSI-Foundation/physics-commons/issues/2992) · [#5681](https://github.com/OpenRSI-Foundation/physics-commons/issues/5681) · [#14483](https://github.com/OpenRSI-Foundation/physics-commons/issues/14483).

The [loss-displacement method](https://arxiv.org/abs/1611.09670) and [single-cut formulation](https://github.com/QingyunQian/OpenProblemHunter/blob/7f978806756354ee75dc75d1ebc2a20f25e2e249/problems/PC-002239-single-cut-loss-index/proof.md) motivate the following test. Keep the two-block input–drain geometry but permit nonuniform damping. I compare two readouts on the **same systems**. The new one uses only temporal interference in a single launch and output channel. In contrast, the more general [paired-pulse approach](https://github.com/DTitovAI/physics-commons-research/blob/ac8b644918ed92a8ad6717a7c20d895d32fbc4c7/pc-2239-paired-pulses/proof.md) treats point gaps by a covariance inversion. The boundary determinant response of #14483 uses another observable.

## Bulk invariant

On two copies of $\ell^2(\mathbb Z;\mathbb C^q)$ use
$$
i\dot a=A^\dagger b,\qquad i\dot b=Aa-i\Gamma b,
$$
where $A$ is finite range $R$, $\|A\|\le M$, $\|A^{-1}\|\le1/\sigma$, and $\Gamma$ diagonal with $0<\gamma\le\Gamma\le G<2\sigma$. This is a passive linear-wave model with input $a$ and drain $b$. There is a line gap at zero real part. Indeed at spectral parameter $-iy$, $y\ne0$, the Schur complement reduces after scaling to $-y^2 I+y\Gamma-AA^\dagger$, bounded above by $-(\sigma^2-G^2/4)I$ for positive $y$, with a stronger bound for negative $y$. At zero use invertibility of both off-diagonal blocks. Reducing the loss continuously to zero keeps this line gap.

Use the chiral invariant of that constrained deformation, $\nu=-\operatorname{ind}(PAP)$ on the right half with projection $P$ and indicators $p_i$. It is stable under small local perturbations in this class and is the determinant winding for periodic chains in the right-shift-positive convention. This is the off-diagonal invariant, not the winding of the full determinant.

## Readout

For each input mode $j$ within range $R$ of the cut launch $a(0)=e_j,b(0)=0$. With $b_i^{(j)}(t)$ the outgoing drain amplitude, define
$$
C(h,T)=\sum_{|i-j|\le R}(p_i-p_j)
 \frac1h\int_0^T\mathrm{Re}\,[\overline{b_i^{(j)}(h)} b_i^{(j)}(t)]\,dt .
$$
Here distances are in cells and only crossing pairs are used. Measure the real product by differencing the two intensities $|b_i(t)+b_i(h)|^2$ and $|b_i(t)-b_i(h)|^2$ and dividing by four, with known splitter gains removed. This requires phase-stable delay or coherent storage, but no common launch phase across experiments or between sites. For detection through a leak $\sqrt{2\Gamma_i}b_i$ calibrate its gain first. The setup measures amplitudes in the classical linear system or corresponding coherent-state experiment. It does not assume that a single destructive jump record contains time coherence.

In the bulk
$$
C(h,T)=\nu+O(h+e^{-cT})
$$
with constants independent of size at fixed margins. To prove it let $B(t)$ be the operator from initial input to drain. Then $B(h)=-ihA+O(h^2)$. Integration of the input equation with complete decay gives $\int_0^\infty B(t)dt=-i(A^\dagger)^{-1}$. Thus the limiting sum is
$$
\mathrm{Re}\operatorname{Tr}(A^{-1}[P,A])=\nu.
$$
Indeed $[P,A]$ is finite rank. With $A=US$ its polar decomposition, $[P,S]$ and $[P,\log S]$ are trace class by the resolvent identity on a contour separated from zero. The trace of $S^{-1}[P,S]$ equals that of $[P,\log S]$ by cycling the resolvents in the contour formula. This last trace vanishes by the diagonal cut blocks. The remaining $\operatorname{Tr}(U^\dagger P U-P)$ equals minus the half-line Fredholm index by cancellation of the paired nonzero singular-value contributions to the two defect traces of $PUP$, as in #2992. The compression of $S$ is positive invertible and the product of compressions differs from $PAP$ by a compact operator, so the indices agree.

## Decay and locality

The same error bound for the same coupling index holds if the drain block is replaced by $K(t)-i\Gamma(t)$, with bounded measurable Hermitian $K$, $\Gamma(t)\ge\gamma I$ and $\|\Gamma(t)+iK(t)\|\le D$. These variations need not define a static line gap. Set $Y=\mathrm{Re}\langle b,iAa\rangle$. Then
$$
\dot Y\le-\|Aa\|^2/2+(M^2+D^2/2)\|b\|^2 .
$$
This follows directly by differentiating and applying Young's inequality to the drain term. The total squared norm has derivative at most $-2\gamma\|b\|^2$. Adding $\epsilon Y$ with $\epsilon M\le1$ and $\epsilon(M^2+D^2/2)\le\gamma$ therefore gives an equivalent positive energy with uniform exponential decay. The short-time estimate needs only bounded coefficients, since $b(t)=O(t)$ and $a(t)-a(0)=O(t^2)$. The integrated input equation is unchanged. There are finitely many crossing terms, so truncating both estimates gives the asserted error.

For finite open samples assume uniformly bounded finite-range dynamics agreeing with the bulk up to distance $L$ from the measuring region. At times up to $T$ the local propagator difference is at most $2\sum_{m\ge \lfloor L/R'\rfloor}(C T)^m/m!$ by the time-ordered series, with $R'$ the common range bound. Bounding this tail by $2\exp(e C T-\lfloor L/R'\rfloor)$ and using bounded amplitudes gives an additional $O((T/h)\exp(e C T-\lfloor L/R'\rfloor))$ error. For example choose $T$ a sufficiently small positive multiple of $L$ and $h=L^{-1}$. No uniform spectral assumption on the open ends is required.

## Loss-only counterexample

Use a defect spanning one cell on each side, with real
$$
A=\begin{pmatrix}a&u\\u&a\end{pmatrix},\qquad
\Gamma=\operatorname{diag}(g_1,g_2),\qquad a>u>0,\quad 0<g_j<2(a-u).
$$
Elsewhere use uncoupled intra-cell pairs of strength $a$ and admissible loss. The index is zero. Write $W_{ij}=2g_i\int_0^\infty |B_{ij}(t)|^2dt$. In Laplace space
$$
\widehat B(s)=-i(s^2I+s\Gamma+AA^\dagger)^{-1}A.
$$
The 21 entry has numerator $-iu(s^2+s g_1-a^2+u^2)$ over the common determinant $D(s)$ of the inverted matrix, and 12 has $g_2$. Parseval yields
$$
W_{21}-W_{12}
=2u^2(g_2-g_1)\int_\mathbb R
\frac{(\omega^2+a^2-u^2)^2-g_1 g_2\omega^2}{|D(i\omega)|^2}\frac{d\omega}{2\pi}.
$$
This integral is strictly positive since $g_1g_2<4(a^2-u^2)$, by the arithmetic–geometric mean inequality. Thus arbitrarily weak differences in drain losses change the count continuously away from zero with its sign fixed by the loss imbalance, even though the interference readout stays quantized.

## Reproduction

Run `python -B -X utf8 check.py` from this folder using the Python 3 standard library. See [the calculation](check.py), [its output](check_output.txt) and [the research summary](log.md). The script tests selected steps only.
