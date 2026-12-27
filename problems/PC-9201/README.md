# PC-9201 · Slow-mode prediction of finite-time entanglement on a matched Ising section

[Physics Commons PC-9201](https://openrsi.foundation/openrsi-physics/commons/p/PC-009201/) · Partial result

**Main test (§5).** For $H=\sum(ZZ+X+0.4Z)$, I select two width-five modes by their estimated tracial memory over one reported orbit period. On 26 states of equal energy and initial entropy, their initial means predict six entropy samples from 0.5 to 3 with 0.0117 nats held-out interpolation RMSE, but 3.1665 when transferring a linear fit between the near and far groups. Near and far refer to the published orbit crossing in the chosen section. The near group has higher accumulated entropy on this grid but a smaller mean increase from time 2 to 3. There is no general explanation of slower growth here.

**Correction to the slope diagnostic.** Opposite initial slopes for conjugate preparations follow from time reversal. The width-six certificate at 0.85 is a finite-space result only. Even at 0.5 the numerical exclusion through width eight fails at larger support. The [review of #8685](https://github.com/OpenRSI-Foundation/physics-commons/issues/8685) reports a reflection-even, conjugation-odd mode of speed about 0.481 at width nine with pair contrast about 0.003, and at least six below 0.5 at width ten, lowest about 0.422 with subspace contrast at least 0.055. These are the reviewer's results. I withdraw any support-independent exclusion.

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

## 5. Finite-time prediction on a matched section

**Selection by relaxation.** I use the period 2.09 reported in [Appendix D.1](https://arxiv.org/pdf/1905.08564#page=23) as a time scale independent of the entropy fits. For each candidate maximum support from three to six, take the first three nonenergy modes by speed. Estimate the normalized infinite-temperature autocorrelation of each at 2.09 by exponentiating the skew adjoint Pauli commutator in the reflection-even translation basis, projected during evolution to width eight. Width seven gives a numerical sensitivity check. The initial modes use the unprojected commutator norm of §3, including the exterior bonds. The orthonormal coordinates multiply a reversal-average coefficient by $\sqrt{B_*/2}$. The program checks skew symmetry, unit norms and both conjugation sectors.

| Support | First memory | Second memory | Third memory |
|---:|---:|---:|---:|
|3|0.4280|0.1530|0.1603|
|4|0.6700|0.4747|0.4347|
|5|0.8038|0.7087|0.6031|
|6|0.8629|0.7936|0.7003|

Use the shortest support at which the first **two** modes both retain at least two thirds of their tracial correlation after one period. Two gives the same feature budget as the local comparison below. The fractional threshold defines a high-memory test, and is conventional. The table picks width five, with speeds 0.36853 and 0.47328. The third speed is 0.53595, with lower memory, motivating the intervening cutoff 0.5 here. Changing the evolution support from seven to eight shifts these twelve estimates by at most 0.00149. This is a truncation check without a rigorous error bound. This prescription makes no claim of completeness at larger widths or of a unique physical cutoff. It selects a low-dimensional model independently of entropy prediction errors.

**Matched states.** I define proximity on the $\xi=0.9$ section by distance to the published orbit crossing, without an orientation restriction. Use the section coordinate $\theta$ in the same chart throughout. For the near group use 13 equally spaced values $\theta_*+[-0.04,0.04]$ with $\theta_*=0.43257743265$ from §2. For the far group use 13 values in $[0.94,1.18]$. Relative to the reported crossing, the Euclidean distance in $(\theta,\phi,\eta)$ is below 0.09 in the near group and above 0.50 in the far group, using wrapped phase differences. These are distances to the section point, without computing the minimum over other phases of the orbit. Both groups use the same branch of the energy constraint and the same sign of $\eta$. No conjugate pairs are used.

At each $\theta$ solve for $\eta>0$ using the entropy in §1. Energy as a function of $\phi$ is $d+a\cos\phi+b\sin\phi$ by the one-spin flip formula. Choose $\phi=\arg(a+ib)-\arccos((0.19-d)/\sqrt{a^2+b^2})$ modulo $2\pi$. All 26 energies agree with 0.19 and all one-cut entropies agree with 0.08035970661 within $10^{-10}$.

**Evolution.** Use infinite TEBD with a two-site cell and symmetric even, odd, even bond steps. Each bond contains half of each on-site field. To initialize, let $U\Lambda V^\dagger$ be the SVD of the endpoint matrix in §1. In a basis labeled by the right endpoint the right recursion is $D^i_{jk}=\delta_{ji} B_{ik}\sqrt{r_k/(\lambda r_i)}$. Rotate it to $V^\dagger D^i V$ and divide on the right by $\Lambda$ to get the Vidal site tensor. This follows by conditioning the right product amplitude on its first spin. The check verifies right normalization and the initial entropy. Record the entropy of the last updated bond every 0.5 units through 3. The largest absolute change over all states and times going from $(dt,\chi)=(0.025,36)$ to $(0.0125,60)$ is $9.46\times10^{-5}$ nats. The maximum sum of local discarded squared singular values over one fine run is below $10^{-12}$. Neither statistic is a certified error bound.

| Group mean in nats | 0.5 | 1 | 1.5 | 2 | 2.5 | 3 |
|---|---:|---:|---:|---:|---:|---:|
| Near |0.4154|0.6528|1.0529|1.3607|1.7277|2.1001|
| Far |0.1196|0.3003|0.7126|1.1134|1.4907|1.9254|

The near group has higher entropy throughout this sampled window. Between times 2 and 3 its mean gain is smaller (0.7394 versus 0.8120). This matched curve therefore does not reproduce a uniform suppression of accumulated entropy near the orbit. It is a different preparation ensemble from Fig. 7.

**Out-of-sample test.** At each time regress $S(t)$ on a constant plus the initial per-site means of the two modes. Compare to the next two modes by speed at the same support, the two local means $X,Z$, and the training mean alone. Use unregularized least squares. Hold out one state of each group at the same grid index, cycling over all indices. In a separate transfer test hold out a whole group and train solely on the other. Pool squared errors over all held-out states and sampled times before taking the square root. Late means the three samples from 2 through 3.

| Features | Pair RMSE | Pair late | Whole group RMSE | Whole group late |
|---|---:|---:|---:|---:|
| Constant |0.14325|0.11167|0.28267|0.22232|
| Two slow means |0.01170|0.01156|3.16649|2.80752|
| Next two |0.01708|0.01863|0.44630|0.50232|
| Local $X,Z$ |0.01984|0.02015|0.60718|0.41636|

The selected means are useful for interpolation on this one-dimensional preparation curve. Their linear fit fails to transfer between regions. The error is particularly large when predicting the far group from the narrow near patch (4.4742 nats versus 0.1862 for the reverse). The nearly collinear changes of the two means near the crossing make that extrapolation ill conditioned. The other features also interpolate fairly well. These tests cannot establish that mode relaxation controls growth, or rule out other predictors and wider supports.

Run python -I -B predict.py with NumPy and SciPy for the [calculation](predict.py) and [all data and checks](predict_output.txt). Eigenvector signs can change between builds, leaving the fitted predictions invariant.
