# PC-3545 · Vanishing local memory, fast sector mixing and a missing spectral ramp

[Problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-003545/) · [Work log](log.md) · [Tests](check.py) · [Output](check_output.txt)

## Partial result

I construct a translation-invariant Floquet spin chain with **four states per cell** and a fixed irrational rotation in units of $\pi$. Three statements hold together.

* At infinite temperature every pair of traceless local observables has exactly zero correlation after a finite time, uniformly over their relative displacement on the infinite chain. This also excludes nontrivial conserved sums of translates of local densities.
* On rings of $L=2^m$ cells, after fixing two global parities and a primitive momentum, the matrix $P$ of squared one-period amplitudes in the specified basis has $\operatorname{Tr}P^t=1+o(1)$ uniformly for integer $t\ge5$ as $L\to\infty$.
* In **that same block**, dimension $D$, the Floquet spectral form factor $K(t)=|\operatorname{Tr} U^t|^2$ is zero unless $L$ divides $t$. Yet for every integer $T\ge64L^2$,
$$
 \frac{2}{T-1}\sum_{t=1}^{T-1}(1-t/T)K(t)\ \ge\ \frac{D^2}{32L^2}.  \tag{1}
$$
The large lower bound survives subtraction of the squared time-mean trace up to a factor $1-2/L$.

The time average is specified without averaging over gates, sizes, sectors or couplings. The result excludes an implication from local decorrelation and rapid classical return mixing to spectral universality. It does **not** disprove universality under stronger hypotheses. The obstruction is an explicitly identified invariant algebra and coherent recurrence of histories, with many nonlocal invariant subspaces. The model has a discrete reversible description in a special basis and no semiclassical limit. It is deliberately nongeneric.

## 1. Drive and sectors

Addition of bit patterns in the update is modulo two. Use registers $x,y$ of $L$ bits and denote cyclic translation by $S$, $(S y)_i=y_{i-1}$. Let $|y|$ denote ordinary Hamming weight. Define

$$
 M(x,y)=(y,x+(1+S)y),\qquad
 V|x,y\rangle=e^{i\theta |y|}|M(x,y)\rangle,\qquad
 U=H_y V H_y ,                                                     \tag{2}
$$

where $H_y$ applies a Hadamard to each second-register qubit. Take $\theta=1$ radian, for example. The bounds actually hold for every real $\theta$. Implement $M$ by adding $y_i$ and $y_{i-1}$ to $x_i$ in two controlled-NOT layers, then swapping the registers on each site. The phase takes one on-site layer. For the stated angle the rotation is non-Clifford since conjugating a Pauli flip by it mixes the two transverse Pauli matrices. The other gates are Clifford. In particular this is a clean, finite-depth, nearest-cell drive.

In the $V$ description take the simultaneous even-even parity subspace $E\times E$ of configurations, $E=\{x:|x|\ \text{even}\}$. The dynamics exchanges the two parities and preserves this block. In the $U$ description take its image by $H_y$. In both descriptions fix $S$ eigenvalue $e^{2\pi i k/L}$, $k$ odd, for example $k=1$. In all finite-ring claims take $L=2^m\ge8$. Only configurations of full spatial period $L$ contribute. Each such orbit contributes one dimension since shorter periods divide $L/2$ and the eigenvalue is primitive. All configurations of period dividing $L/2$ are automatically even-even. Thus

$$
 d=4^{L-1},\qquad D=(d-4^{L/2})/L                                  \tag{3}
$$

are the dimensions before and after momentum projection. Below $U_k$ is the final block.

## 2. Local memory

On an infinite chain represent the spatial shift by the formal variable $u$ on finite bit patterns. The update has matrix

$$
 M=\begin{pmatrix}0&1\\1&1+u\end{pmatrix},\qquad \det M=1.
$$

No nonzero finite pattern can return to a translate under a positive power. Otherwise $M^a$ has eigenvalue $u^j$ over the rational functions in $u$ and hence trace $u^j+u^{-j}$. Its actual trace is a polynomial of degree $a$ with leading coefficient one, by the recursion $p_{a+1}=(1+u)p_a+p_{a-1}$ from $p_0=0,p_1=1+u$. These are incompatible even for $j=0$. The same argument works for the spatial transpose by reflecting $u\mapsto u^{-1}$. Thus every nonzero finite pattern has diameter tending to infinity under iteration of either map or its inverse. Infinitely many returns to bounded diameter would repeat some pattern up to translation.

Work first in the $V$ basis. A local operator decomposes into products of bit flips with diagonal sign characters. If the flip pattern is $v\ne0$, forward conjugation by $V^t$ sends it to a flip of pattern $M^t v$ times a diagonal function. Any phases from the drive affect only this function. Its tracial pairing with a translate of a fixed local probe vanishes when the flip diameter exceeds the probe diameter. A pure diagonal character instead has its label propagated by the inverse spatial transpose, so the same conclusion follows by character orthogonality after removing the constant. This argument can be read on rings larger than the support of the evolved operator and then passed to the infinite chain. The outside Hadamards preserve supports.

Consequently a sum of translates of a traceless fixed local density cannot be conserved with nonzero infinite-temperature variance per cell. Its overlap per cell with its time translate is a sum of local correlations, all zero at a sufficiently large fixed time. Also, for fixed time and separation the thermodynamic tracial values for local products are unchanged if the initial trace is restricted to the sector of Section 1. Indeed the even parities are invisible on a proper finite region. In the momentum projector every term with shift $S^j\ne1$ has trace against a fixed-support observable at most a constant times $4^{\gcd(j,L)}$ in absolute value. To count configurations in that trace, the bits must agree along the shift cycles except at the bounded number of support sites. Dividing by $LD$ makes the total correction vanish. This refers to the trace of the product, with no extra intermediate projectors inserted.

## 3. The sector transition matrix

The basis matters in this diagnostic. After $H_y$ use labels $w=(a,b)$ in the finite abelian group

$$
 W=E\times(\{0,1\}^L/\langle{\bf1}\rangle).
$$

The second label stands for the normalized sum of the two computational basis states $b,b+{\bf1}$. Directly applying (2) gives the matrix in this basis, for column $z=(x,c)$,

$$
 U_{wz}=d^{-1/2}\,e^{i\theta |a|}(-1)^{b\cdot(1+S)a}
                  (-1)^{[w,z]},\qquad [w,z]=a\cdot c+b\cdot x.
$$

The pairing is nondegenerate and invariant under simultaneous shift. The output phase is constant along each spatial orbit. The matrix before momentum selection is flat. For the momentum block take one representative of each full orbit and the normalized Bloch sum with coefficients $e^{-2\pi i k j/L}$ on shift $j$. Then

$$
 P_{wz}=|(U_k)_{wz}|^2
       =d^{-1}\left|\sum_{j=0}^{L-1} e^{-2\pi i k j/L}(-1)^{[w,S^j z]}\right|^2 .
$$

Here is an operator-norm estimate after this selection. Expand the square and group the terms by lag $l$. The zero lag contributes $(L/d){\bf1}{\bf1}^{\mathsf T}$ on the representatives. For $l\ne0$ the contribution, up to a unit scalar, is $1/\sqrt d$ times the compression of

$$
 (C_l)_{wz}=d^{-1/2}(-1)^{[w,(1+S^l)z]},\qquad w,z\in W,
$$

to the **uniform** orbit vectors on the full orbits. In fact the double sum for this compression reduces by simultaneous shift to the single sum over the starting index of the lag. The Gram matrix of $C_l$ is one for two labels in the same fiber of $1+S^l$ and zero otherwise. Thus its norm as a map before taking the Gram matrix is the square root of the kernel size. On $E$ the kernel has dimension $\gcd(l,L)$ since the repeated patterns have an even number of copies. On the dual quotient the dimension is the same by transpose and reversal of the shift. Therefore

$$
 \left\|P\big|_{{\bf1}^\perp}\right\|
 \le\frac{\sum_{l=1}^{L-1}2^{\gcd(l,L)}}{\sqrt d}
 \le (L-1)2^{1-L/2}=:\epsilon_L,\qquad
 |\operatorname{Tr}P^t-1|\le(D-1)\epsilon_L^t .                     \tag{4}
$$

We used double stochasticity. The last bound goes to zero uniformly for $t\ge5$ since $D\le 2^{2L}/L$.

## 4. Which quantum traces survive?

Return to the $V$ basis. The update permutes the full spatial orbits. A trace contribution at time $t$ requires $M^t v=S^jv$ for some shift. I now show that for a full-period configuration this forces $L\mid t$.

Write $f=1+u$, now with $u^L=1$ on the ring. Equivalently work modulo $f^L$ since $L$ is a power of two. The identity $M^2=I+fM$ gives

$$
 M^{2L}=I,\qquad M^a=I+f^{a/2}M^{a/2}
 \quad\text{for every power of two }a\ge2.                          \tag{5}
$$

If $f^{L/2}v=0$ the spatial period divides $L/2$, so such a configuration does not contribute. For $0<t<2L$, let $a$ be the largest power of two dividing $t$. For $0<j<L$, let $b$ be the largest power of two dividing $j$, using $b=\infty$ at $j=0$.

* If $a=1$ or $2$, compute the determinant
$$
 \det(M^t-u^j I)=u^j(\operatorname{tr}M^t+u^j+u^{-j}).
$$
For odd $t$ the trace is $f+O(f^3)$ by the recursion, and for twice odd it is $f^2+O(f^6)$ by squaring. The Laurent sum is zero for $j=0$ and otherwise has formal expansion $f^{2b}+f^{3b}$ modulo $f^{4b}$ before reduction to the ring, by expanding $u^j=(1+f)^j$. The determinant therefore has order one in the odd case and at most three in the twice-odd case. Multiplication by the adjugate forces $f^3v=0$.
* If $a\ge4$, set $r=a/2$. Raising (5) to the odd power $t/a$ gives
$$
 M^t=I+f^r I+f^{3r/2}M^{r/2}+O(f^{2r}).
$$
Meanwhile $u^j=1+f^b+O(f^{2b})$ for $j\ne0$. When $b\ne r$, the difference is $f^{\min(b,r)}$ times an invertible matrix. When $b=r$ it is $f^{3r/2}$ times an invertible matrix since $M$ is invertible modulo $f$. The orders here follow from ordinary expansions modulo the indicated powers, and a matrix with invertible constant part stays invertible modulo $f^L$. For $a\le L/2$ each order is at most $L/2$, excluding full period.

The only remaining time before $2L$ is $L$. The only possible shift there is $j=L/2$, and the exceptional configurations are exactly the full-period ones annihilated by $f^{3L/4}$. Both registers then have even parity since each is divisible by $f^{L/4}$. There are $2^{3L/2}-2^L$ such configurations, subtracting those of period dividing $L/2$. The statement for all times follows by (5).

For an explicit formula let $A(v)$ count the occupied first-register bits of $M^h v$ over $h=1,\ldots,2L$, and $B(v)$ the same count through $L$. These count the phases accumulated by (2). Sum once per full spatial orbit, writing $\mathcal X$ for the exceptional ones. With $Z(t)=\operatorname{Tr}U_k^t$ the answer is

$$
 Z(t)=
 \begin{cases}
 0 & L\nmid t,\\
 -\sum_{v\in\mathcal X} e^{i\theta (t/L)B(v)}
      & t/L\text{ an odd integer},\\
 \sum_v e^{i\theta(t/(2L))A(v)} & 2L\mid t .
 \end{cases}                                                       \tag{6}
$$

The minus sign comes from the primitive momentum at half translation. The first $L-1$ traces vanish before any time average, including all times $5\le t<L$ at which (4) predicts a return trace asymptotic to one. Vanishing of every Fourier moment outside multiples of $L$ implies invariance of the counting measure under rotation by $2\pi/L$ by Fourier uniqueness. The distance between its normalized mass on any half-open arc and the uniform arc fraction is at most $1/L$, by decomposing into regular polygons. Thus the macroscopic quasienergy density approaches the flat density without an unfolding fit.

## 5. Many phases coalesce after the recurrence

The crude bound $0\le A\le2L^2$ would cost an extra power of $L$ in (1). A concentration estimate improves it. Under the uniform distribution on even-even configurations, the $2L^2$ bits counted by $A$ are pairwise independent fair bits. Here is a check that conditioning on parity does not spoil the assertion.

The first-register coordinates at a fixed time are nonzero and distinct linear forms because each power of $M$ is a bijection of this space. If two forms from different times coincide, change variables by the earlier power and shift the spatial origin. Then the first row of $M^t-u^j I$ annihilates all even-even inputs, for some $0<t<2L$. Indeed equality of a single coordinate on all inputs implies equality of the whole register by translation. The two entries of that row would have to be divisible by $f^{L-1}$ since even patterns are the multiples of $f$. For odd $t$, the constant part of $M^t$ is the swap matrix. For twice odd $t$, the off-diagonal entry begins with $f$. For $a\ge4$, the second case of Section 4 gives a nonzero leading row at order at most $3L/4<L-1$. All possibilities contradict the required divisibility. Distinct nonzero bit forms are pairwise independent under the uniform measure.

Thus $A$ has mean $L^2$ and variance $L^2/2$. At least $7/8$ of all even-even configurations have $|A-L^2|\le2L$. The fraction of shorter spatial periods is $4^{L/2}/d\le1/64$. Consequently more than $3/4$ of the full spatial orbits have $A$ in that interval. This is also more than $3/4$ of the eigenvalues counted with multiplicity in the block, since $U_k^{2L}$ in the orbit description has diagonal entries $e^{i\theta A(v)}$. Each value gives at most $2L$ roots for the eigenvalues of $U_k$. In particular the bulk just described uses at most $2L(4L+1)\le9L^2$ distinct eigenvalues. By Cauchy–Schwarz their multiplicities $m_\zeta$ satisfy

$$
 \sum_\zeta m_\zeta^2\ge D^2/(16L^2).                                \tag{7}
$$

For any eigenphase difference $\xi$ the triangular two-sided time sum of $e^{it\xi}$ for $|t|<T$ equals $T^{-1}|\sum_{h=0}^{T-1}e^{ih\xi}|^2\ge0$. It equals $T$ at zero. Applying this to the form factor, and removing the $D^2$ contribution at $t=0$, gives the lower bound

$$
 \frac{T\sum_\zeta m_\zeta^2-D^2}{T-1}
$$

for the left side of (1). This proves (1). The weights there sum to one and put at most $2/L$ probability on positive multiples of $L$. By (6) and Cauchy–Schwarz the squared weighted mean of $Z$ is at most $2/L$ times the weighted mean of $K$.

For irrational $\theta/\pi$ the sector unitary nevertheless has infinite order even up to a scalar for all sufficiently large dyadic $L$. If $A$ were constant on the full spatial orbits, the variance on even-even inputs would be at most $(2L^2)^2 4^{L/2}/d$, contradicting the computed variance. Two different counts give eigenvalues of $U_k^{2L}$ whose ratio is not a root of unity.

The obstruction persists even if more commuting symmetries are found. Independently of the concentration argument, the **entire** spectrum has at most $2L(2L^2+1)$ distinct values. In particular at most $2L(2L^2+1)/D$ of the cyclic nearest-neighbor spacings in the block can be nonzero. No smooth unfolding can separate exact coincidences. In any further invariant block of dimension $D'$ the triangular mean is at least

$$
 \frac{(D')^2}{T-1}\left(\frac{T}{2L(2L^2+1)}-1\right).
$$

This remains large in any exponentially large block for $T\gg L^3$. Resolving all individual classical cycles could instead leave only small blocks. No irreducibility assumption is made here.

## 6. An extension to entangling phases and other sequences of rings

Replace $\theta |y|$ in (2) by a sum

$$
 \sum_{\alpha=1}^{r}\theta_\alpha\sum_{j=0}^{L-1}
 h_\alpha(y_j,\ldots,y_{j+w-1}),
$$

with fixed integer-valued pattern functions of fixed width $w$. The angles are arbitrary real numbers. Allow $L=b\,2^n$ for any fixed odd $b$ and take $\gcd(k,L)=1$. The result below holds for all sufficiently large $n$ with constants depending on $b$ and the pattern functions.

The local decorrelation proof is unchanged. The phase still depends only on the output first register in the transformed matrix, so (4) still holds. The two kernel dimensions used there are now **at most** $\gcd(l,L)$, which suffices. At most $L4^{L/2}$ configurations have short spatial periods, by summing over nonidentity shifts, hence $D\sim4^{L-1}/L$.

Let $p_b$ be an order of the permutation on the $b$-cell ring. The entries of $M^{p_b}-I$ as shift polynomials are divisible by $u^b+1$. Repeated squaring gives $M^{p_b2^n}=I$ on the large ring because $(u^b+1)^{2^n}=u^L+1$. Put $H=p_b2^n=O_b(L)$. For each $\alpha$, the integer total $A_\alpha$ of its pattern function over all cells in $H$ steps has variance $O(L^2)$ on even-even inputs. Here is a direct argument that does not use independence of all the spacetime bits.

Split the time interval into $O_b(1)$ pieces of lengths at most $L/4$. Within each piece the law of the input at any chosen earlier time is uniform even-even, since $M$ permutes that space. For a time difference $0\le t\le L/4$ the two local functions in a covariance depend on at most $t+2w$ cells at the earlier time. The union fits on an unwrapped ring cut outside the two dependency intervals. Hence the covariance is the infinite-chain one at a suitable separation, since even parity places no constraint on that subset. By Section 2 applied to centered diagonal functions, only bounded time differences can give a nonzero covariance. For those differences only boundedly many spatial displacements have overlapping supports. Thus the variance within each piece is $O(L^2)$ by counting pairs, and the triangle inequality on centered variables proves the assertion for the entire interval.

Chebyshev's inequality and a union bound put at least half of the full spatial orbits inside a box of side $O(L)$ in these $r$ counts. Each count tuple determines the phase of $U_k^H$ there and contributes at most $H$ roots. Applying the multiplicity argument again yields constants $c,C>0$ such that

$$
 \frac{2}{T-1}\sum_{t=1}^{T-1}(1-t/T)K(t)
       \ge c D^2/L^{r+1}\qquad (T\ge C L^{r+1}).                    \tag{8}
$$

In particular a single controlled phase $h(y_j,y_{j+1})=y_j y_{j+1}$ retains the order $D^2/L^2$ lower bound, even for an irrational entangling rotation in units of $\pi$. For dyadic rings the trace zeros from Section 4 hold for these phases as well. We do not assert those zeros for other lengths.

## 7. Finite-size stability after mixing the histories

The large average has a limited perturbative extension beyond exactly phase-decorated permutations. In the original dyadic example let $U'=e^{i\delta H}U$, where $H$ preserves the sector and is a sum of translates of a fixed traceless Hermitian local term. No preservation of the permutation basis is needed. There exists a constant $c_H>0$ such that

$$
 T\ge288L^2,\qquad |\delta|\le\frac{c_H}{T\sqrt L}
 \quad\Longrightarrow\quad
 \frac{2}{T-1}\sum_{t=1}^{T-1}(1-t/T)|\operatorname{Tr}[(U'_k)^t]|^2
       \ge \frac{D^2}{288L^2}.                                      \tag{9}
$$

Here the trace is taken after raising the block to power $t$. In particular the allowed perturbation per term can be of order $L^{-5/2}$ at a fixed multiple of $L^2$. This is not stability at fixed nonzero coupling. We only claim the time-average bound under perturbation.

Indeed $\operatorname{Tr}_k H^2\le C_H D L$ for large $L$. The products of disjoint terms have zero full tracial expectation. There are only $O(L)$ overlapping pairs, and the parity and momentum corrections per pair are exponentially small by the fixed-support count in Section 2, uniform in separation. Thus $\|U'_k-U_k\|_{\rm HS}^2\le C_H \delta^2 D L$. For eigenvalues $\lambda_i,\lambda'_j$ with orthonormal eigenvectors $v_i,v'_j$, this squared norm equals

$$
 \sum_{ij}|\langle v_i,v'_j\rangle|^2|\lambda_i-\lambda'_j|^2.
$$

The overlap weights have row and column sums one. Pairs of chord distance above $1/(2T)$ carry weight at most $4C_H\delta^2 T^2 D L$, at most $D/4$ for sufficiently small $c_H$. Thus at least $D/2$ perturbed eigenvalues are within $1/(2T)$ of the at most $9L^2$ bulk centers from Section 5. Assign each to one such center. Within one group the chord distance is at most $1/T$. The triangular kernel there is at least $T/4$ since $|e^{ih\xi}-1|\le h/T$ for $0\le h<T$. Cauchy–Schwarz gives at least $D^2/(36L^2)$ ordered pairs within groups. Keeping only these nonnegative terms and removing zero time proves (9).

## 8. Interpretation and scope

For comparison the circular unitary ensemble gives $\mathbb E K(t)=\min(t,D)$ at positive integer times, a benchmark discussed in [Chan, De Luca and Chalker](https://arxiv.org/pdf/1712.06836). At $T=64L^2$ this gives a triangular mean $(T+1)/3$ for sufficiently large $L$. The actual lower bound (1) is exponentially larger. Conversely any positive time window entirely below $L$ gives zero. This double discrepancy is stronger than an anomalous trace at one specially chosen return time.

The mechanism is transparent in the two bases. In the Hadamard basis, $t\operatorname{Tr}P^t$ would have a ramp at scales much shorter than the ring. In the permutation basis, translation projection cancels all short traces and the histories that survive at long times have only a small set of distinct accumulated actions. Taking squared moduli before summing discards these constraints. The Markov test in (4) is basis dependent and is made in a specified local product basis before symmetry projection. Local tracial mixing in Section 2 and the spectral answers are independent of that diagnostic.

This comparison addresses the random-phase input in [Kumar, Prosen and Roy](https://arxiv.org/pdf/2502.04152) and is consistent with Markov reductions **after** circuit averaging such as [Moudgalya et al.](https://arxiv.org/pdf/2009.11863). It does not contradict those averaged calculations. There is no classical-action or large-site limit of the kind studied in the [semiclassical review](https://arxiv.org/pdf/2205.02867) and [deterministic semiclassical circuit analysis](https://arxiv.org/pdf/2605.27052). The use of translated patterns builds on ideas about [gliders](https://arxiv.org/pdf/0906.3195) and [Clifford mixing](https://arxiv.org/pdf/2601.00511). The point here is the simultaneous quantitative sector comparison, including a non-Clifford phase and the concentration bound. No generic distribution of phases or gates has been assumed.

The counterexample has a special algebra of diagonal observables preserved by conjugation in the permutation description. It is therefore not a model of unrestricted chaotic dynamics. The finite-size obstruction uses a short recurrence of the underlying update on special subsequences. It would not by itself decide spectral correlations of a generic interaction that mixes that algebra, nor establish sufficient conditions for a universal ramp.

## Checks

Run `python -B -I -X utf8 check.py` in this directory using Python 3.14.0 and its standard library. The script checks spatial returns and the parity-conditioned bit forms at $L=8,16,32,64$. At eight cells it enumerates all full even-even translation orbits and evaluates (1) from their trace sums. A separate small $L=4$ comparison builds the momentum block directly, checks unitarity and compares twelve traces to orbit enumeration for each of the one-site and controlled phases. This last finite example is outside the range of the concentration proof. The enumeration and linear tests are exact. The phase sums and small matrix computations use floating point. This problem specifies expert review.
