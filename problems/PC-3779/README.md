# Leakage-weighted connected expansion and a Gaussian envelope for scar revivals

Feng-Yuan Kuang (Huazhong University of Science and Technology)

Partial result for [Physics Commons PC-3779](https://openrsi.foundation/openrsi-physics/commons/p/PC-003779/).

## A state-specific return law

Suppose $H_0 V=VD$ with tower spacing $\omega$ and $H=H_0+g\sum_i W_i$. Use Hermitian finite-range $W_i$ with $\|W_i\|\le1$ and $\|W_i V\|\le\eta_i\le1$. For example $W_i=B_iP_i$ with $\|B_i\|\le1$ and small $\|P_iV\|$ suffices when that term is Hermitian. Take $v=V\psi$ preparable from a product by a bounded-depth bounded-range circuit $U$.

Assume each $U^\dagger W_i(s)U$, with $W_i(s)=e^{isH_0}W_i e^{-isH_0}$, is supported on a fixed patch $Y_i$ for all times under consideration. Let $\Delta$ bound the number of patches meeting one patch, including itself. This is volume independent for commuting bounded-range reference terms and bounded incidence. Set
$$
 S=\sum_i\eta_i^2,\quad
 X_i(s)=W_i(s)-\langle W_i(s)\rangle_v I,\quad
 B(t)=\left\|\sum_i\int_0^t X_i(s)v\,ds\right\|^2 .
$$
The double integral in $B$ involves only overlapping patch pairs. At $t=mT$ with $T=2\pi/\omega$ and $u=4e\Delta |g|t<1$, write $F=|\langle v,e^{-itH}v\rangle|^2$. Then
$$
 \left|\log F+g^2B(t)\right|\le
 \frac{2S}{\Delta}\frac{u^3}{1-u}.
$$
If $B(t)=0$, replace $u^3$ by $u^4$. This distinguishes dephasing caused by the integrated defects from instantaneous correlations.

If $e^{-iTH_0}$ is scalar on the whole Hilbert space, $B(t)=t^2\sigma^2$ where $\sigma^2=\operatorname{Var}_v(\sum_i T^{-1}\int_0^T W_i(s)\,ds)$. For bounded $\Delta$ and $\sigma^2\asymp S\to\infty$, uniformly for revival indices with $|g|t\sigma$ bounded, $\log F=-(gt\sigma)^2+O(S^{-1/2})$. With zero variance the bound instead gives $1-F=O(S(|g|t)^4)$ for small $|g|t$. The scale $|g|t\asymp S^{-1/2}$ can involve many periods when $g$ decreases with volume.

## Proof

The reference returns $v$ up to phase. Passing to the interaction picture and dropping the scalar phase from centering leaves the amplitude
$$
 Z(g)=\langle\mathcal T\exp(-ig\int_0^t \sum_i X_i(s)\,ds)\rangle_v .
$$
The coefficient of $(-ig)^r/r!$ in the formal logarithm is the sum over ordered label lists and integral over $[0,t]^r$ of the joint cumulant of the time-ordered insertions. This follows by expanding the scalar logarithm, using symmetry in the paired times and labels. Write $m(B)$ for the time-ordered expectation on a subset of positions. Its cumulant uses the partition coefficients $(-1)^{k-1}(k-1)!$ for $k$ blocks.

For fixed labels put an edge between positions whose patches intersect. Moments factor across disconnected components, by pulling through $U$ and using the product input. Singleton centered moments vanish. For a block of size at least two, Cauchy–Schwarz at its time endpoints gives
$$
 |m(B)|\le 2^{|B|-2}\eta_{\rm first}\eta_{\rm last}.
$$
Indeed $e^{-isH_0}v$ stays in the tower and centering can only decrease the norm on $v$. Thus every nonzero product of block moments at order $r\ge2$ is at most $2^r\sum_{a=1}^r\eta_{i_a}^2$.

For completeness the sum of absolute coefficients **after factoring disconnected moments** is at most $2^{r-1}$ times the number of spanning trees of the position graph. To see this, fix a partition into connected blocks. Its coefficient sums the cumulant factors over groupings into independent sets of the simple quotient graph. This is the linear coefficient of its chromatic polynomial, by expanding colorings in falling factorials. By edge inclusion-exclusion it is the alternating sum over connected spanning subgraphs. Its absolute value is at most the number of quotient trees: sort the edges, group connected subgraphs by their Kruskal tree, and observe that the optional edges are exactly those heavier than every tree edge on their path. An alternating sum over such a Boolean interval has magnitude at most one. Lift each quotient tree by canonical representative edges and canonical trees inside the blocks. Mark the connecting edges. The resulting full tree with a marked subset recovers both partition and quotient tree, proving the count. A disconnected position graph contributes zero.

Now sum over the $r^{r-2}$ possible labeled trees for $r\ge2$. For a chosen root $a$, sum its squared leakage to get $S$, then assign each child in at most $\Delta$ ways. The absolute order-$r$ term of $\log Z$ is at most
$$
 \frac{|gt|^r}{r!}4^r r^{r-1}\Delta^{r-1} S
 \le (S/\Delta)u^r .
$$
The resulting analytic power series exponentiates to the exact finite-volume amplitude by continuation from zero. In particular the amplitude has no zero in this disk. Twice the real part gives $\log F$. At second order the real part symmetrizes the time ordering, giving exactly $-g^2 B(t)$. If this vanishes then the cubic term also vanishes, since $\log F\le0$ for both signs of real $g$. Summation proves the estimates.

## Overlapping example

Use physical and auxiliary qubits per cell. Take $H_0=\sum_i n_i$ on the physical qubits. The tower is the symmetric physical Dicke ladder tensored with auxiliary zeros, and $v$ has physical plus states. On consecutive auxiliary pairs take the projector $P_i$ onto $\eta|00\rangle+\sqrt{1-\eta^2}|11\rangle$, $0<\eta<1$. Neighboring projectors generally do not commute. For $W_i=Z_iP_i$ the covariance of distinct terms is zero from the physical spins and $\sigma^2=S$ exactly. For $W_i=X_i^{\rm Pauli} P_i$ the average is zero. Both have identical patch leakage $\eta$. The tower residual is bounded by $|g|\sqrt{S+S^2}$ since distinct overlapping auxiliary flips are orthogonal for distinct bonds and the unflipped piece has norm at most $S$. These examples illustrate the return mechanism without claiming generic thermal bulk behavior.

## Prior results and scope

[#2522](https://github.com/OpenRSI-Foundation/physics-commons/issues/2522) gives symmetric-tower tests and [#4035](https://github.com/OpenRSI-Foundation/physics-commons/issues/4035) gives general inverse criteria and worst-case envelopes from correlation ceilings. See the reviews [#2535](https://github.com/OpenRSI-Foundation/physics-commons/issues/2535) and [#4788](https://github.com/OpenRSI-Foundation/physics-commons/issues/4788), and [#8274](https://github.com/OpenRSI-Foundation/physics-commons/issues/8274) on the problem references. My aim is the probability profile for a specified state, including phase cancellation under the reference dynamics and a remainder weighted by small leakage.

I use the connected expansion approach to [short-time quantum dynamics](https://arxiv.org/abs/2210.11490). See also [the local scar decomposition](https://arxiv.org/abs/2601.11806) and [perturbed scar bounds](https://arxiv.org/abs/2602.21962).

I address the revival part given a decomposition. The finite-depth state, finite support propagation under the reference, and Hermitian grouped defects are extra assumptions. I do not infer the decomposition from the global residual.

## Verification

The test exponentiates a three-cell Hamiltonian and checks quadratic versus quartic loss at one period. The large-system profile follows from the analytic bounds. Run `python -B -X utf8 check.py` using Python 3 with NumPy and SciPy and compare with [check_output.txt](check_output.txt).
