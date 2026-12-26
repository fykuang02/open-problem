# PC-5046 · A single-spin resonance rule for the dihedral circuit

**Partial answer.** For irrational $K$ and $L=2h\ge4$, write $N=L+1$. The undeformed quasienergies and all first derivatives on the prescribed rotation path can be obtained from a binary orbit problem. The fraction of levels with nonzero first derivative is of order $N^{-1/2}$. All other first derivatives vanish exactly. At $L=8$ at least **75** of the 183 repeated gaps are $O(\theta^2)$ or smaller. Using a threshold equal to $\theta^2$ counts only 64 at $K=\ln 2$. The distinction matters for the interpretation of [discussion #7616](https://github.com/OpenRSI-Foundation/physics-commons/issues/7616).

There is no proper coordinate invariant sector in the orbit basis at the specified nonzero angle. This leaves open exact non-coordinate sectors and the large-$L$ gap-ratio distribution at fixed angle in [PC-5046](https://openrsi.foundation/openrsi-physics/commons/p/PC-005046/). The conventions are those of [the source, Eqs. (19), (25), (27) and Fig. 5](https://arxiv.org/pdf/2510.21927).

## 1. Conjugacy and orbit spectrum

Label bonds $1,\ldots,L-1$. The temporal ordering of their gates is immaterial to the spectrum when each is used once. Disjoint bonds commute and cycling the first gate to the end gives a similarity. If there is an inversion of consecutive labels, take the largest $i$ for which $i+1$ precedes $i$. Both neighbors of $i+1$ are later if present. Commute it to the front and cycle it to the end. The inversion moves one step right or disappears at the end. Iterating sorts the list. Thus start with an ascending staircase. Each undeformed gate maps bits $(x,y)$ to $(y,x\oplus y)$ with phase $\exp[-i\pi K(-1)^x{\bf1}_{y=0}]$.

Write $v=\exp(-i\theta Y)$, and let $U$ be the undeformed staircase. During a staircase only the moving first input is rotated, then becomes the second output. Neighboring rotations cancel, leaving the deformed staircase exactly
$$
 U_\theta=v_L U v_1^\dagger .
$$
Adjoin $x_N=x_1\oplus\cdots\oplus x_L$. Thus $N$ bits have even parity. The staircase cyclically shifts them to the left. Introduce spins $s_i=\pm1$ by $(-1)^{x_i}=s_i s_{i+1}$ on the cycle. Identify $s$ and $-s$. The dimension is $2^{N-1}$. Put
$$
 M=\sum_i s_i,\quad f_j=s_j\left(M-s_j-\tfrac12(s_{j-1}+s_{j+1})\right),\qquad
 F=M^2-N-\sum_i s_i s_{i+1}.
$$
The phase per step is $\exp(-i\pi K f_1)$. Indeed the running first input on bond $j$ has sign $s_1s_{j+1}$ and the second control is zero if $s_{j+1}=s_{j+2}$. Summing $s_1(s_{j+1}+s_{j+2})/2$ over $1\le j<L$ yields $f_1$. Thus $U^N$ is diagonal with phase $\exp(-i\pi K F)$, since $\sum f_j=F$.

A translation orbit of length $d\mid N$ contributes the eigenvalues
$$
 \exp(-i\pi K F/N+2\pi i j/d),\qquad 0\le j<d .
$$
This follows by multiplying the phases for $d$ steps. Distinct $F$ cannot lead to a common eigenvalue because $K$ is irrational. With $|F|\le N^2+2N$ and all denominators dividing $N$, there are at most $O(N^3)$ distinct eigenvalues.

## 2. Which degeneracies can split linearly?

Use $U_\theta=U(I-i\theta G+O(\theta^2))$ with $G=U^\dagger Y_L U-Y_1$. Denote by $P_\lambda$ the spectral projections of $U$. The signed first phase velocities in the convention $\lambda(\theta)=\lambda\exp(-i\theta v+O(\theta^2))$ are the eigenvalues of
$$
 B=\sum_\lambda P_\lambda G P_\lambda.
$$
This is finite-dimensional degenerate perturbation theory, also obtained by taking a local analytic Hermitian logarithm on each isolated spectral cluster. Equivalently first remove matrix elements of $G$ between unequal $F$ and then average the conjugates by $U^j$, $0\le j<N$. This implements the same projection because within each $F$ the eigenvalue ratios are $N$th roots of unity.

Both terms of $G$ flip $s_1$ only. The flip changes $F$ by
$$
 -4Ms_1+4+2s_1(s_N+s_2).
$$
For odd $N$ equality to zero requires $Ms_1=1$ and $s_N=-s_2$. Thus only flips of majority sites with opposite neighbors at $|M|=1$ survive. Conversely at such a flip the original and final $f_1$ vanish, and the amplitude in $G$ is $i s_1(s_N-s_2)$ since $Y|x\rangle=i(-1)^x|1-x\rangle$. Its modulus is two. After the average, the resulting Hermitian matrix $B$ connects exactly the allowed single-spin flips anywhere, with modulus $2/N$ on each edge. The translation phases need not vanish, but each directed edge comes from exactly one summand. Distinct sites give distinct flipped configurations even after the global identification.

Select the representatives with $M=1$ on this central subspace. Its dimension is $D_c=\binom{N}{h}$. Among the $h+1$ majority sites the conditional probability of opposite neighbors is $h/(2h-1)$ by sampling two of the remaining $h$ spins of each sign without replacement. Hence
$$
 \operatorname{Tr} B^2=\frac{4D_c}{N^2}\frac{(h+1)h}{2h-1},\qquad
 \operatorname{rank} B\le D_c.
$$
There is also a matching order lower bound on rank. A length-four return on this graph can only use each flipped site an even number of times, as $N>4$. At most $3N^2$ words per starting point have this property. Thus
$$
 \operatorname{Tr} B^4\le48D_c/N^2,\qquad
 \operatorname{rank} B\ge(\operatorname{Tr} B^2)^2/\operatorname{Tr} B^4
 \ge D_c/48 .
$$
The last inequality uses $(h+1)h/(2h-1)\ge N/4$. Stirling's formula proves the claimed fraction. In particular the number of initial zero gaps staying $O_L(\theta^2)$ is at least $2^L-D_c-O(N^3)$ by grouping the zero velocities in each cluster.

## 3. Eight sites and the role of the threshold

At $N=9$ there are 130 off-central states. Enumeration of the binary orbits gives these off-central counts.

| $F$ | −5 | −1 | 3 | 11 | 15 | 35 | 63 |
|---|---:|---:|---:|---:|---:|---:|---:|
| length 9 | 1 | 5 | 3 | 1 | 3 | 1 | 0 |
| length 3 | 0 | 0 | 1 | 0 | 0 | 0 | 0 |
| length 1 | 0 | 0 | 0 | 0 | 0 | 0 | 1 |

These states have only $6\cdot9+1=55$ distinct phases, giving at least 75 gaps of quadratic or higher order. The full list adds the labels $F=-13,-9$ with nine phases each, giving $256-73=183$ repeats. Numerical diagonalization of the first derivatives finds exactly 75 equal-velocity gaps within clusters. For $\theta=10^{-4}$ and $K=\ln 2$ the independently built brickwork gives 64 gaps below $\theta^2$ and 75 below $20\theta^2$. The first cutoff misses gaps whose quadratic coefficient exceeds one. This explains why assigning all remaining 119 gaps to linear splitting from the cutoff alone is unjustified. A zero velocity difference is a statement about Taylor order, with no common bound on its quadratic coefficient.

## 4. What survives away from the origin?

In the staircase basis a single step has two possible outputs on a binary configuration. With $P=e^{-i\pi K f_1}$ their amplitudes for shifting without or with a prior flip of $s_1$ are respectively
$$
 \cos^2\theta\,P+\sin^2\theta\,s_Ns_2\,\bar P,\qquad
 \cos\theta\sin\theta\,s_1(s_N P-s_2\bar P).
$$
The first cannot vanish for $0<\theta<\pi/4$. In the second, if $s_N=s_2$ then $f_1$ is an odd integer, and irrationality prevents cancellation. If $s_N=-s_2$, cancellation would require a half-integer value of $Kf_1$, impossible. Thus both edges are always present. In $N$ steps arbitrary subsets of spins can be flipped by following individual edges. The directed support is strongly connected, so a subspace spanned by any subset of these coordinate vectors and invariant under $U_\theta$ is trivial or full. This is a support argument, independent of cancellations between different paths in a power of the unitary.

The first-order resonant space is therefore a perturbative object. The argument does not establish exact integrability, its absence in other bases, or a spacing-ratio law. Phase cluster separation can shrink with size. No fixed-angle extrapolation from the Taylor series is assumed.

Run `python -B -I -X utf8 check.py` with NumPy and one BLAS thread. [Code](check.py) compares orbit slopes with direct brickwork spectra and checks the trace count. [Output](check_output.txt).

## Reproducing the local checks

Run the following command in this directory with python 3.14.0, numpy 2.4.3. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
