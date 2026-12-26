# PC-90901 · A strict locality penalty for erasure and a single-orbit exclusion

**Partial result for [PC-90901](https://openrsi.foundation/openrsi-physics/commons/p/PC-090901/).** For each fixed $D,k,r$ there exists $c(D,k,r)>0$ such that every allowed protocol satisfies
$$
 \liminf n^2\Sigma_n\ \ge\ 2\pi^2+c(D,k,r).
$$
The improvement over the unrestricted coefficient is uniform in $\beta,J,h$. It is very small in the proof below. A separate result rules out quadratic convergence for any single translation orbit of a mutually commuting Pauli word, including one qubit per site in arbitrary dimension. The general $k=1$ existence question remains open here.

[Reeb and Wolf](https://arxiv.org/abs/1306.4352) and [Lipka-Bartosik and Perarnau-Llobet](https://arxiv.org/abs/2411.00944) give the background on finite baths. I credit [K. Choi, second manuscript](https://zenodo.org/records/25345168) for the sharp unrestricted coefficient and the Fisher information approach. I include the needed spectral lower bound directly. [#8553](https://github.com/OpenRSI-Foundation/physics-commons/issues/8553) treats several concentration and dyadic-shell obstructions in its [proof](https://github.com/DavetheSlayer/physics-commons-solutions/blob/559aad990dd66752bd4ccb0e469b0c2d7d08003f/pc-90901/proof.md). [#8700](https://github.com/OpenRSI-Foundation/physics-commons/issues/8700) proposes a [positive construction with 64 qubits per site](https://github.com/sultan11th/physics-commons-research/blob/01c75d2cbf288479cbfa48dd83e6e84512e236eb/pc-90901/proof.md). No correctness assumption on that construction is needed. A strict penalty in the coefficient allows quadratic convergence.

## 1. Spectral width forces dissipation

Let $a=\log2$. For the bath eigenvalues $b_i$ sampled with their own probabilities define $X_n=-n^{-1}\log b_i$. All weak limits are supported on $[0,a]$ by counting. If along a subsequence the law tends to $\nu$ supported in an interval of length $w$, then on this subsequence
$$
 \liminf n^2\Sigma_n\ge 2\pi^2 a^2/w^2. \tag{1}
$$
Zero length means infinity. In fact finite liminf requires a density with square root in $H^1(\mathbb R)$.

Pass to a further subsequence realizing a finite liminf. Sort into decreasing order the two probability vectors
$$
 A=(b_i/2,b_i/2)_i,\qquad B=((1-u)b_i,u b_i)_i
$$
where $u$ is the smaller eigenvalue of the final system state. Then $0<u\le q_n$. By diagonalizing in the relative entropy and applying the rearrangement inequality to the doubly stochastic overlap matrix, $D(A\Vert B)\le\Sigma_n=O(n^{-2})$. Put $Y_i=-n^{-1}\log B_i$. For bounded smooth compactly supported $f$,
$$
 n(\mathbb E_A f(Y)-\mathbb E_B f(Y))\longrightarrow a\int f'\,d\nu .
$$
Indeed replacing $Y_i$ under $A$ by $-n^{-1}\log A_i$ costs, after multiplication by $n$, at most
$\|f'\|_\infty(D(A\Vert B)+\|A-B\|_1)=o(1)$ by $\log x\le x-1$ on the negative log-ratio part and Pinsker. This new variable has law $X_n+a/n$. Under $B$ the expected nonnegative shift from $X_n$ is $h_2(u)/n$ where $h_2$ is binary entropy.

Testing the relative entropy with $f(Y)/n$ and expanding the bounded exponential yields the lower bound
$$
 \sup_f\left\{ a\int f'\,d\nu-\tfrac12\operatorname{Var}_\nu f\right\}.
$$
If finite, rescaling each test shows $\int f'\,d\nu=\int fg\,d\nu$ for a centered $g\in L^2(\nu)$ by the Hilbert space representation theorem. The supremum equals $a^2\int g^2\,d\nu/2$. To see the regularity, convolve $\nu$ with a positive Gaussian of variance tending to zero, giving densities $p_\eta$. Cauchy–Schwarz applied to $p_\eta'=-(g\nu)*G_\eta$ gives $\int |(\sqrt{p_\eta})'|^2\le\int g^2\,d\nu/4$. Local compactness and weak lower semicontinuity give $\nu=\psi^2 dx$ and the same derivative bound on $\psi$. It has zero trace at the ends of any supporting interval. Dirichlet Poincaré proves (1).

## 2. A uniform missing interval for local baths

Expand the dimensionless Hamiltonian in Pauli words, remove the identity, and merge identical translates. For all sufficiently large tori each nonidentity shape has $L^D$ distinct translates. Write the result as $tX$, where $t$ is the largest absolute merged coefficient and the coefficients in $X$ have absolute value at most one. If the expansion vanishes the bath cannot erase. For instance use the bounds
$$
 M=4^{k|B_r|},\qquad G=M(4r+1)^D,\qquad t_0=a/(4M).
$$
There are at most $M$ shapes with a representative in $B_r$. In particular $\|X\|\le Mn$. For $t<t_0$ all surprisals per qubit are at least $a-2tM\ge a/2$.

Suppose $t\ge t_0$. Set $b=1/(k(8r+1)^D)$, $z=t_0/2$, $\gamma=bz/4$. Pick a maximal set of centers at mutual lattice distances greater than $4r$. Its size $s$ satisfies $s\ge bn$. Around each center take the local state proportional to $I-z\,\operatorname{sgn}(c)P$ on the radius-$r$ ball, for the same translated unit-coefficient word $P$ with coefficient $c=\pm1$ in $X$. Take the maximally mixed state elsewhere and multiply the block states. No term of $X$ meets two selected balls. By Pauli orthogonality the mean of $X$ is exactly $-sz$. The entropy loss relative to maximal mixing is
$$
 s[(1+z)\log(1+z)+(1-z)\log(1-z)]/2\le sz^2.
$$
The Gibbs variational principle therefore gives
$$
 \log\operatorname{Tr}e^{-tX}\ge na+s(tz-z^2)\ge na+2t\gamma n .
$$
Consequently the Gibbs probability of $X\ge-\gamma n$ is at most $e^{-t\gamma n}$.

On the other hand the low-energy subspace has exponentially small relative dimension. Colour the terms into at most $G$ classes with disjoint supporting balls inside each class, by using separate palettes per shape and greedy colouring of centers within distance $2r$. Write the class sums as $X_j$, padding by zero. For $\lambda>0$, trace convexity and independence under the normalized trace give
$$
 2^{-n}\operatorname{Tr} e^{-\lambda X}
 \le G^{-1}\sum_j 2^{-n}\operatorname{Tr}e^{-\lambda G X_j}
 \le e^{\lambda^2 G^2 n/2}
$$
since each class has at most $n$ traceless disjoint Pauli terms and $\cosh x\le e^{x^2/2}$. Thus the number of eigenvalues below $-\gamma n$ is at most $\exp[n(a-\gamma^2/(2G^2))]$. Their total Gibbs weight at surprisal per qubit greater than $a-\eta$, with $\eta=\gamma^2/(4G^2)$, is at most $e^{-\eta n}$. Together with the previous Gibbs tail this puts every limiting law in $[0,a-\eta]$.

In both cases one can use $w=a-\eta$ in (1), giving
$$
 c(D,k,r)=2\pi^2[(a/(a-\eta))^2-1]>0.
$$
No phase uniqueness, commutation or interaction-strength bound was used in this width estimate beyond the fixed local architecture. In particular a sequence approaching the unrestricted prefactor must change that architecture.

## 3. One commuting orbit

Take $k=1$ and let the only nonconstant local term be a scalar times a nonidentity Pauli word whose translates commute. Drop the $O(L^{D-1})$ terms with centers in the width-$r$ seam of the torus so each remaining support lies without wrap in the box. The remaining $m_L$ words are independent under normalized trace. Indeed in any nonempty product the lexicographically greatest center plus the greatest offset in the support contributes a single unpaired Pauli matrix at that site. The product has trace zero, so every joint sign pattern has equal multiplicity by expanding the spectral projections.

With $Y$ the sum of all the words and $t$ now the signed coefficient, this proves
$$
 \lim n^{-1}\log\operatorname{Tr}e^{-tY}=a+\log\cosh t
$$
for every real $t$. The omitted terms cost at most $|t|(n-m_L)$ in log partition function. Differentiability and exponential Markov bounds at $t\pm u$ give concentration of $Y/n$ at $-\tanh t$ for fixed $t$ (take $u>0$ sufficiently small for the specified deviation). Thus $X_n$ has a point-mass limit and (1) excludes quadratic convergence for **every** unitary. The same proof works with many-qubit cells after scaling the pressure by the number of translates per qubit. It does not assume that different shapes in a multi-orbit interaction are independent.

Run `python -B -I -X utf8 check.py` for finite tests of the seam argument, noncommuting pressure estimates and the spectral shift. See [output](check_output.txt).

## Reproducing the local checks

Run the following command in this directory with python 3.14.0, numpy 2.4.3, scipy 1.17.1. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
