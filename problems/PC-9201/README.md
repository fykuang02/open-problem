# PC-9201 · Support and frequency dependence of an initial entropy-slope test

[Physics Commons PC-9201](https://openrsi.foundation/openrsi-physics/commons/p/PC-009201/) · Partial result

For $H=\sum(ZZ+X+0.4 Z)$ I test which initial slopes can be distinguished by the means of translation-invariant commutator eigenmodes together with energy and initial entropy. **This tests only the derivative at zero.** Through width six I obtain an exact exclusion for speeds at most 0.85. At that same cutoff the pair becomes distinguishable at widths seven and eight. With the more restrictive speed 0.5 the numerical obstruction persists through width eight, retaining nontrivial even modes. None of these cutoffs is a fitted relaxation rate.

The two conjugate preparations have energy density $0.19$ and equal initial entropy in $(0.080,0.081)$. Their slopes differ by more than 1.078 nats per unit time. Opposite signs alone follow from time reversal because the Hamiltonian is real. The calculation identifies which *restricted lists* of initial means fail to see that sign change. I withdraw any conclusion about predicting growth over a finite time window, including the times in Fig. 7 of the source. The [review](https://github.com/OpenRSI-Foundation/physics-commons/issues/8685) reports a reversal of the entropy ordering by time 0.5.

## 1. The entropy derivative at arbitrary phases

Write $B$ for the two rows in the question stacked into a matrix,

$$
B=\begin{pmatrix}
\cos\theta\cos\xi\,e^{i\eta/2}&\cos\theta\sin\xi\,e^{-i\eta/2}\\
\sin\theta\sin\xi\,e^{i(\phi-\eta/2)}&\sin\theta\cos\xi\,e^{i(\phi+\eta/2)}
\end{pmatrix}.
$$

The amplitude of a periodic word is proportional to $\prod_j B_{s_j,s_{j+1}}$. This also proves reflection symmetry, since the numbers of $01$ and $10$ edges agree in any ring word. The squared-amplitude transfer matrix is $T_{ij}=|B_{ij}|^2$. In the parameter intervals below it is positive. Use left and right Perron vectors $l,r$ with eigenvalue $\lambda$ and $l^T r=1$.

At one cut, separate the two halves by the two spins touching the cut. Each half has orthogonal vectors for its two endpoint labels. Their squared weights, obtained by contracting all the other bonds, are proportional to $l_i$ and $r_j$. Therefore the coefficient matrix is $\sqrt{l_i} B_{ij}\sqrt{r_j}/\sqrt{\lambda}$. Its squared singular values are $y,1-y$ where $y\le1/2$ and

$$
d=y(1-y)=
\frac{l_0l_1r_0r_1\cos^2\theta\sin^2\theta}{\lambda^2}
\left(1-\sin^2(2\xi)\cos^2\eta\right).
$$

To first order only the bond across this cut affects the entropy. The corresponding gate multiplies the two equal-spin amplitudes by $e^{-it}$ and the two opposite-spin amplitudes by $e^{it}$. This shifts $\eta$ on the cut by $-2t$ without changing the squared-amplitude transfers. For $0<y<1/2$ and $q=\sin^2(2\xi)$ one obtains

$$
S'(0)=
\log\!\left(\frac{1-y}{y}\right)
\frac{-2q\sin(2\eta)\,d}{(1-2y)(1-q\cos^2\eta)} . \tag{1}
$$

Here is justification for taking this derivative in the infinite chain. In the interaction picture with each half evolved separately, the generator is the conjugate of the single cut bond by the split dynamics. Its Taylor coefficient of order $k$ is supported at most $k$ sites farther on each side and has norm at most $C^{k+1}$. Indeed at commutator depth $j$ only $O(j+1)$ terms meet the current support and division by $k!$ absorbs this product. The evolution then has coefficients with the same support bound and an exponential norm bound by the convolution recursion for its differential equation. These estimates are uniform in the half lengths. Truncating at order $k\ge1$ gives an amplitude error $O((C'|t|)^{k+1})$ and Schmidt rank at most $2\cdot4^{k+1}$, by expanding in matrices on the leftmost part of the cut neighborhood. The order-one approximant has rank at most four and differs from the single-bond gate evolution by $O(t^2)$. In fact the gate itself has rank at most two on this initial state from the endpoint construction. Thus the squared Schmidt tail beyond two is $O(t^4)$. For indices beyond $2\cdot4^{k+1}$ the tail is $O((C'|t|)^{2k+2})$. Summing the entropy bounds for these geometric groups, using $p\log(n/p)$ for total mass $p$ on $n$ entries, gives $O(t^4|\log |t||)$ beyond two. The two leading probabilities differ from their single-bond values by $O(t^2)$, sufficient for (1).

## 2. Matching a published section and its conjugate

[The source, Appendix D.1 and Fig. 12](https://arxiv.org/pdf/1905.08564#page=23), reports the section of the short orbit using rounded phase coordinates. Use its first coordinate as $\eta$ in the posted convention. Set $\xi=0.9$, $\phi=4.888$, $\eta=0.2607$ and tune $\theta$ in $[0.4325,0.4326]$ to energy $0.19$. This lies close to the reported $\theta=0.4308$. We use the actual energy constraint, without assuming the tuned point lies exactly on a TDVP orbit.

With $z_i=(-1)^i$, the energy formula for this step is

$$
\begin{aligned}
\langle Z\rangle &=\sum_i z_i l_i r_i,\qquad
\langle ZZ\rangle =\sum_{ij} z_i z_j l_i T_{ij} r_j/\lambda,\\
\langle X\rangle &=
2\operatorname{Re}\sum_{ij}
l_i r_j B_{i0}B_{0j}\overline{B_{i1}B_{1j}}/\lambda^2.
\end{aligned}
$$

These follow by fixing one bond or flipping the central spin of two adjacent bonds in the amplitude contraction. The [interval check](check.py) evaluates the larger quadratic root for $\lambda$ and the two Perron vectors, then the three expressions and (1). The energy is above $0.1901$ at the left endpoint and below $0.18999$ at the right. Continuity gives a root. Throughout the bracket $0.080<S(0)<0.081$ and $-0.544<S'(0)<-0.539$.

Take the partner with $(\phi,\eta)$ both negated. This conjugates the initial state in the computational basis. Its energy and Schmidt values agree exactly, but (1) changes sign. The partner need not lie on the same oriented Poincaré section. This is an ensemble test at fixed energy and initial entropy.

## 3. Which slow modes can tell the pair apart?

Use Pauli words summed over translations. Drop external identities, omit the scalar and normalize by the tracial Hilbert–Schmidt norm per square root of volume. Thus distinct trimmed words give an orthonormal basis under the squared-norm convention

$$
\|Q\|_*^2=\lim_{L\to\infty}2^{-L}\operatorname{tr}(Q^\dagger Q)/L .
$$

For words of width at most six, diagonalize the positive quadratic form $\|i[H,Q]\|_*^2$ relative to this norm. The output may have width seven and is kept in full. The square roots of eigenvalues are the mode speeds, in the spirit of [Izotova's translationally invariant slow operators](https://arxiv.org/abs/2302.07995). A speed is a second moment of frequency, not a fitted decay constant. The form commutes with reflection and preserves the even/odd decomposition under computational-basis conjugation, since $i[H,\cdot]$ interchanges the latter sectors. Reflection-odd means vanish for our states. Conjugation-even means agree automatically.

**Integer certificate.** In the reflection-even, conjugation-odd sector the minimum speed exceeds $17/20$ on the full space through six sites. Use as a density the average of a word and its reversal, with one representative per pair. The doubled Gram matrix $B_*$ is diagonal with entry two for a palindrome and one otherwise. Let $A$ represent $(5/2)i[H,\cdot]$ by commuting with each intersecting field and bond, including both exterior bonds. The integer coefficients after using $XY=iZ$ and cyclic permutations are accumulated into reversal classes. Applying the commutator to a representative and symmetrizing the output produces the required map because reflection commutes with the dynamics. With the corresponding output metric $B_{\rm out}$ set $G=A^TB_{\rm out}A$. The squared speed quotient is $4G/(25B_*)$ in quadratic-form notation.

The script verifies that $M=64G-289B_*$ is positive definite in dimension 768. A floating-point inverse Cholesky factor is used only to propose an integer matrix $D$ by scaling with $T_*=10^5$ and rounding. Exact integer multiplication and summation check

$$
4\|D^TMD-T_*^2 I\|_F^2<T_*^4.
$$

This implies positive definiteness by the operator-norm bound and forces $D$ invertible. The initial sparse Gram product is safe since there are fewer than $10^5$ rows and each column has absolute sum at most $6(5+2)+7\cdot5$. The dense products have explicit integer overflow checks and the final squares use arbitrary precision. This proves the speed exclusion independent of the displayed numerical eigenvalues. Consequently every mean in the stated spectral subspace agrees on the conjugate pair. Even a nonlinear predictor of the initial slope using only these data must err by more than $0.539$ on at least one of the pair. The result concerns the span of selected eigenmodes. A general trial operator with small average speed could mix a fast odd component into an even slow one.

### Varying support and speed

Width six and $17/20$ specify a finite algebraic test. Six is the last width in this scan with the odd sector above 0.85. The rational cutoff lies just below its measured minimum 0.86177 and makes the integer certificate simple. Neither choice has a claim to physical universality. To separate the effects, I repeated the diagonalization at widths seven and eight and also tested a common tighter cutoff $1/2$. The latter corresponds to a two-time-unit scale for the tracial bound $\|Q(t)-Q\|_*\le |t|\|i[H,Q]\|_*$ by integration, with $\|Q\|_*=1$. This bound controls a tracial norm, without implying thermalization at that time.

| Width | Lowest odd speed | Odd count below 0.85 | Conjugate contrast at 0.85 | Positive even count below 0.5 |
|---:|---:|---:|---:|---:|
| 7 | 0.69173 | 5 | 0.13186 | 7 |
| 8 | 0.56158 | 38 | 0.40524 | 12 |

The contrast is the norm of the difference of the per-site mean vectors in the selected orthonormal subspace. Since all odd means reverse sign it is computed from twice one state's odd projection. The width-seven and width-eight checks use sparse floating-point diagonalization with the full commutator output, expanding the requested eigenvalue count until it passes the cutoff. The residual is checked explicitly. These checks reproduce the reviewer's wider-support diagnosis. At cutoff 0.5 the odd count is zero at both widths, so this tighter selection still fails to predict the initial derivative even with the extra sites. These wide-support statements are numerical, without the integer certificate used above. See [ranges.py](ranges.py) and [output](ranges_output.txt). Run python -I -B -X utf8 ranges.py with NumPy, SciPy and threadpoolctl.

## 4. Contrast on the slow and fast examples

For a separate numerical diagnostic take the two published rounded tuples $(\eta,\xi,\phi,\theta)=(0.1,0.9,1.17,3.86)$ and $(-0.32,0.9,1.6,4.28)$. Hold the first three coordinates fixed and retune $\theta$ to the same energy $0.19$. The resulting angles are about $3.87128$ and $4.28568$, with entropies $0.07917$ and $0.09555$. Their slopes are approximately $-0.39951$ and $+0.60373$. The small retuning means that we do not assume exact agreement with the source's later-time curves.

The following contrasts are the Euclidean norm of the difference of the two *per-site means* in an orthonormal reflection-even eigenbasis, restricted to positive speeds below $0.85$. This is the maximum absolute difference over unit vectors in that subspace. The energy contribution vanishes by construction.

| Maximum width | First nonenergy speed | Mode count | Contrast |
|---|---:|---:|---:|
| 3 | 0.71918 | 1 | 0.26526 |
| 4 | 0.51842 | 3 | 0.45674 |
| 5 | 0.36853 | 6 | 0.65901 |
| 6 | 0.29422 | 14 | 0.87335 |

Thus the selected modes have nonzero discriminating power for the two energy-matched source examples. Distinguishing two examples alone is insufficient to reconstruct even the initial derivative over the ensemble. The analysis leaves open longer modes, correlations and higher moments of modes, or variables that predict only the later growth.

Run `python -B -I check.py` using NumPy, SciPy and mpmath. [Recorded output](check_output.txt) · [Log](log.md). [Our earlier PC-12374 work](https://github.com/OpenRSI-Foundation/physics-commons/issues/7527) uses a related Pauli-word representation for different fields and an infinite-time stationarity test. Here the spectral problem, prepared-state test and entropy derivative use the couplings and ensemble of PC-9201.
