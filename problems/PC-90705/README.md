# PC-90705 · A logarithmic entanglement lower bound from smoothed charge fluctuations

**Partial result.** For the [antiferromagnetic spin-1/2 XXX chain](https://openrsi.foundation/openrsi-physics/commons/p/PC-090705/) there is a constant $c>0$ such that
$$
 \liminf_{L\to\infty,\ L\ \mathrm{even}} S_L(\ell)\ \ge\ c\ln\ell-O(1).
$$
I use the order of limits in the question. The coefficient is not identified and the upper bound remains open. The key step is to measure **many smooth charges on the two sides of a cut**. A single sharp charge with variance of order $\ln\ell$ need not carry order $\ln\ell$ bits. Below all information is in nats.

## Probabilistic input and the order of limits

In the infinite-volume limit of the periodic singlets, write $V_0(n)=\langle(\sum_{i=1}^n Z_i)^2\rangle$ for $Z=S^z$. The input needed here is just
$$
 c_0\ln n \le V_0(n)\le C_0\ln n\quad(n\ge2).                       \tag{1}
$$
Here is a route to (1) specifying the ensembles.

* Rotate alternating spins by $\pi$ about $z$ to put the Hamiltonian in the XXZ convention $\Delta=-1$ of [Ryan, Proposition 3.1, Eq. (39) and Lemma 2.4](https://arxiv.org/pdf/2608.21306). The rotation preserves $Z$. With six-vertex weights $a=b=1,\ c=2$, the fixed-ring ground-state diagonal law is the limiting row law on a torus as its height tends to infinity. This follows from the common leading transfer eigenvector. Each $2Z_i$ is a signed vertical arrow, so twice the charge is a height difference along the row, up to overall sign. Lemma 2.4 then gives the infinite-plane arrow law. We use only the transfer and convergence results, **no pointwise unaveraged spin asymptotic**.
* [Duminil-Copin, Karrila, Manolescu and Oulamara, Theorem 1.1](https://arxiv.org/pdf/2012.13750) gives both logarithmic bounds on balanced square tori, including $c=2$. To check the passage to the same law, take any local limit of these tori. It is a translation-invariant gradient Gibbs measure, since finite contractible resampling preserves both winding numbers. In either coordinate direction its displacement-$n$ height increment has second moment at most $C\ln n$. Consequently every ergodic component except a null set has zero slope: Jensen in each component bounds the mean square of that slope by $C\ln n/n^2$ for every $n$. The zero-slope ergodic Gibbs law is unique here by the roughness and uniqueness result used just before Lemma 2.4 of Ryan. Hence this limit is the same arrow measure. Fixed-distance squared increments are bounded local observables. This yields (1) with the factor $1/4$ from spin normalization.

This argument avoids assuming a uniform-aspect-ratio estimate for tall rectangles. For comparison, the predicted sharp value relies on a continuum description in [Korepin](https://arxiv.org/abs/cond-mat/0311056) and [Calabrese and Cardy](https://arxiv.org/abs/hep-th/0405152).

The next estimate uses the bond-field argument also used in the earlier study PC-14055. Its role here is exponential integrability for sums with *arbitrary* signs across scales.

## A finite-ring rotation bound

Here are details of the reflection input, in the spirit of [Lieb and Schupp](https://arxiv.org/abs/math-ph/9910037). Let $Z_j=S^z_j$, $E_0$ be the ground energy, and $K$ bound the norm of a single transverse exchange $S^xS^x+S^yS^y$ across a bond. On an even ring, for all real bond fields,
$$
 H-\sum_j h_j(Z_j+Z_{j+1})+\tfrac12\sum_j h_j^2\ \ge E_0.
$$
To see this, minimize the ground energy of the left side over fields and choose a minimizer with as many zero bonds as possible. Coercivity ensures existence. If a field is nonzero, bisect across that bond and its opposite. Use a left basis and its reflected time reversal on the right, so that a state is a coefficient matrix $C$ with Hilbert-Schmidt norm one. Up to constants each cut bond contributes half the sum of squared norms $\|XC-CX-u C\|_2^2$, with $X$ an end spin component and $u$ the cut field for the $z$ component only. If $C=UDV^*$ is a singular value decomposition then
$$
 \|XC-CX-u C\|_2^2\ge\tfrac12\|[X,UDU^*]\|_2^2+\tfrac12\|[X,VDV^*]\|_2^2 .
$$
Indeed in the bases of $U,V$ the diagonal terms cost nonnegative squares, and the excess for each pair $i<j$ is $2D_iD_j|(U^*XU-V^*XV)_{ij}|^2$. Reflect one internal half to the other with reversed field signs and both cut fields zero, using $UDU^*$ for the left choice and $VDV^*$ for the right. The average of the two internal energies equals the old one by the reduced density matrices. Thus both choices still minimize, and at least one has more zero bonds, a contradiction. At zero field the same comparison and ground-state uniqueness allow a choice $C\ge0$ for every cut separately. In particular
$$
 \langle A\otimes\Theta A\Theta^{-1}\rangle=\operatorname{Tr}(C A C A^*)\ge |\langle A\rangle|^2                       \tag{R}
$$
where $\Theta$ includes reflection. The inequality follows by Cauchy-Schwarz applied to $C^{1/2}AC^{1/2}$ and $C$.

Put $f_j=(g_j+g_{j-1})/2$ for real piecewise smooth bond profiles $g_j(s)$ in imaginary time, and $F(s)=\sum f_j(s)Z_j$. For $s\ge t$ the log norm of $e^{F(s)}e^{-(s-t)(H-E_0)}e^{-F(t)}$ is at most
$$
 \int_t^s\left\{\tfrac18\sum_j \dot g_j^2+
 K\sum_j [\cosh(f_j-f_{j+1})-1]\right\}du.                       \tag{A}
$$
The Hermitian part of the left generator is bounded by the integrand. Indeed apply the field bound with $h_j=\dot g_j/2$ and note that the two transverse hopping factors average to a hyperbolic cosine in that part. Differentiation of squared norms proves (A). Rotation invariance allows any common axis.

## Charge smoothing and the available sum of correlations

Pair sites into cells indexed by $i$, and define
$$
 Y_i=(Z_{2i-1}+3Z_{2i}+3Z_{2i+1}+Z_{2i+2})/4,\quad
 a_k=-\langle Y_0Y_k\rangle .
$$
Work first with the infinite-volume moments given above. For $k\ge2$ we have $a_k\ge0$ by (R) on finite rings large enough to fit the two disjoint supports. The reflecting cut is at $k+1/2$ and time reversal negates the second spin sum. The sign of $a_1$ need not be used. Put $V(n)=\langle(\sum_{i=1}^n Y_i)^2\rangle$. The difference of this sum from the sharp $2n$-spin sum has bounded norm, involving only the ends. Thus $c_1\ln n\le V(n)\le C_1\ln n$ for large $n$ by the triangle inequality in the state norm.

The second difference of $V$ at $k$ is $-2a_k$. The first differences $V(n+1)-V(n)$ therefore decrease from $n=1$ onward to zero by sublinearity. In particular $\sum_{k\ge2}a_k<\infty$ and
$$
 V(n)=2\sum_{k\ge1}\min(k,n)a_k.
$$
With $m=\lfloor\sqrt n\rfloor$, the tail $2m\sum_{k>n}a_k=m[V(n+1)-V(n)]$ is $O(m\ln n/n)$ by concavity. Applying the identity at $m$ thus shows
$$
 \sum_{k=2}^n k a_k\ge c_2\ln n-O(1).                              \tag{2}
$$

Take the cut between $-1$ and 0. For dyadic $R\ge8$, use a piecewise linear weight $w$ supported on $[1/2,5]$, equal to one on $[1,4]$ and linear on the two flanks. Define
$$
 X_R=\sum_{i\ge0} w(i/R)Y_i,\qquad B_R=-\sum_{i\ge0} w(i/R)Y_{-1-i}.
$$
For $4R\le k<8R$ at least $R$ pairs with $i+j+1=k$ have both weights at least $1/2$. Indeed count $i,j\in[R,9R/2]$. Their multiplicity is a triangular function of $k$ and is at least $R$ even at the two extreme values. All other contributions are nonnegative. Hence for the $m_\ell$ dyadic scales with $8\le R\le\ell/16$,
$$
 \sum_R\langle X_R B_R\rangle\ \ge c_3 m_\ell-O(1),\qquad m_\ell=\frac{\ln\ell}{\ln 2}+O(1).   \tag{3}
$$
Only one boundary of the block is used. For fixed $\ell$, the same lower bound with a smaller positive coefficient holds on all sufficiently large finite rings, by convergence of the finitely many moments.

## A joint exponential bound

For any $|t_R|\le1$,
$$
 \ln\langle\exp(\sum_R t_R X_R)\rangle\le C\sum_R t_R^2,             \tag{4}
$$
and likewise for $B_R$. Indeed $X_R$ has the $F(0)$ form of (A) with $g_{2i}=w(i/R)$ and $g_{2i+1}=(w(i/R)+w((i+1)/R))/2$. Use this bond profile times $t_R(1+s/R)_+$ on $s\le0$, summing all scales. Each scale has space-time support $O(R^2)$, with time derivative and bond increments $O(|t_R|/R)$. At any site only boundedly many scales have nonzero profiles or gradients. Thus all increments stay bounded, the cosh cost is bounded by a constant times its quadratic approximation, and the total action is at most $C\sum_R t_R^2$. Apply (A) to the ground state, starting where the profiles vanish. This proves (4) uniformly in the ring length. Smoothing over four sites ensured the required small bond increments.

## Extracting information

In the classical distribution of the $Z$ measurements let $P$ be the joint law of the two vectors and $Q$ the product of their marginals. By (4) the second and fourth moments of every component are bounded uniformly. Clip $B_R$ to $B'_R$ in $[-M,M]$. The loss per scale is at most
$$
 \mathbb E|X_R(B_R-B'_R)|\le (\mathbb EX_R^2\,\mathbb EB_R^4)^{1/2}/M .
$$
Choose a fixed $M$ large enough to retain at least $c_3/2$ per scale in (3), reducing $c_3$ beforehand for the finite rings. For $0<\lambda\le1/M$, conditioning on the left vector under $Q$ in (4) yields
$$
 D(P\Vert Q)\ge\lambda\mathbb E_P\sum_R X_R B'_R-
 \ln\mathbb E_Q e^{\lambda\sum_R X_R B'_R}
 \ \ge\ (\lambda c_3/2-C\lambda^2 M^2)m_\ell-O(1).
$$
The first inequality follows by tilting $Q$ and using nonnegativity of relative entropy. A sufficiently small **fixed** $\lambda$ gives a positive coefficient. The quantum mutual information between the full block and its complement in the finite pure ground state is $2S_L(\ell)$. Local measurement and postprocessing cannot increase it. This proves the claim. In fact the classical mutual information of these two specific families of smoothed charges alone grows at least logarithmically.

Run `python -B -I -X utf8 check.py` with NumPy and SciPy. [Code](check.py) tests the six-vertex transfer normalization, reflection signs, smoothed variance identity and variational relative entropy on small rings. [Output](check_output.txt) · [Log](log.md).

## Reproducing the local checks

Run the following command in this directory with python 3.14.0, numpy 2.4.3, scipy 1.17.1. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
