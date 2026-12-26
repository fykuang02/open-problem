# PC-6104 · Central overlap weight in an ordered hierarchical spin glass

The [question](https://openrsi.foundation/openrsi-physics/commons/p/PC-006104/) concerns a possible large ordered-phase crossover in short-range systems. We bound an observable in an exact Migdal–Kadanoff (MK) model. Its geometry matters. The result gives no implication for the existence of $L^*$ on a Euclidean lattice.

Start with one edge. Each replacement puts $b$ parallel two-edge paths between its endpoints, giving length $L=2^N$ after $N\ge1$ steps and dimension $1+\log_2 b$. Put Ising spins on all vertices, with free boundary, zero field and independent identically distributed bonds $J$ of density at most $M$. Write $R$ for the mean site overlap of two Gibbs samples at temperature $T$. For integer $b\ge4$, take
$$
 \kappa_b=\frac{2}{(2b-1)!}\sum_{j=0}^b(-1)^j {2b\choose j}(b-j)^{2b-1},
 \qquad \max\{\kappa_b,1/(2b)\}<\gamma<1,\qquad \alpha=-\log_2\gamma.
$$
Then for all sufficiently small $MT$ depending on $b,\gamma$,
$$
 W_N=\mathbb E\langle{\bf1}_{\{|R|\le 1/2\}}\rangle
 \le C_{b,\gamma} MT\,L^{-\alpha}.                              \tag{1}
$$
For even $b$, symmetric bonds and $s^2=\mathbb E J^2<\infty$ we also get
$$
 W_N\ge c_b\min\{1,(T/s)L^{-(\log_2 b)/2}\}                       \tag{2}
$$
at all positive temperatures. The powers can differ considerably. The bounds concern integrated mass in a fixed central window. They do not give the density at zero or the stiffness exponent.

[The chain study](https://arxiv.org/abs/2410.19069) and the [discussion of low-temperature crossover](https://arxiv.org/abs/2510.27507) motivate separating this test from near-critical behavior. [Pei, Theorem A and Lemmas 5.2, 5.8–5.9](https://arxiv.org/pdf/2609.38220#page=21) proves MK order and supplies the small-interval estimates we use. A uniform $1-O(MT)$ lower bound on the second moment alone allows a central mass of order $MT$ independent of size. Our extra steps are a bound on fluctuations of the *fraction* affected at each level and a reverse estimate from exchanging the two ends of a branch.

## 1. A simultaneous bound across all parent spins

With Boltzmann weight $\exp(\sum J_{xy}\sigma_x\sigma_y/T)$ the dimensionless interaction $X_0=J/T$ iterates exactly as
$$
 X_{k+1}=\sum_{i=1}^b S(X_{ki},Y_{ki}),\qquad
 S(x,y)=\tfrac12\log[\cosh(x+y)/\cosh(x-y)].
$$
The inputs are independent copies at depth $k$. This follows by summing one intermediate spin and multiplying the two-pole weights. Put $r_k=MT\gamma^k$. For $MT$ small the law of $X_k$ is the sum of a subprobability of density at most $r_k$ and a remainder of mass at most $r_k^2$. This is precisely Pei's Lemma 5.9 with the following rate choice. In its proof choose the two auxiliary cutoffs so that $\vartheta\kappa_b<\gamma$. As $r\downarrow0$, the multiplier in (T1) tends to $\vartheta\kappa_b$ and the left side of (T2) is $O(r^b)=o(r^2)$. Thus the same induction works with this $\gamma$ and $A=1$ in that lemma.

By an independent global flip in each sample set the first pole to $+$, preserving $|R|$. Sample the other pole with field $X_N$, then sample each intermediate spin given its two endpoints $a,c$ with field $H=ax+cy$ from its two child interactions. At every step use independent uniforms for each replica and vertex. Choose the less likely sign when the uniform is below $(1+e^{2|H|})^{-1}$, breaking ties by a fixed convention.

Flag the second pole if either uniform there is at most $e^{-2|X_N|}$. Flag each intermediate vertex above two depth-$k$ children if either uniform there is at most
$$
 e^{-2\left||x|-|y|\right|}.
$$
Unflagged vertices whose endpoints agree across replicas must agree too. These flags omit the actual endpoint values. For $MT\le1$ the flag probabilities obey
$$
 p_{\rm pole}\le 2(r_N+r_N^2),\qquad p_k\le 2(2r_k+r_k^2).
$$
Indeed integrating $e^{-2||x|-u|}$ over the line gives at most two for every fixed $u\ge0$. The two children are independent before the endpoints are sampled. Flags at the same level are independent under the joint disorder and sampling law since their child edge sets and uniforms are disjoint.

## 2. Concentration of the affected fraction

There are $n_k=b(2b)^{N-k-1}$ intermediate vertices of this kind. A flag there can affect the vertex and the interiors of its two child diamonds. Such sets are disjoint at fixed $k$ and have equal size $1+2b((2b)^k-1)/(2b-1)$. A mismatch must trace back to some flag. Consequently the mismatched fraction after alignment is at most
$$
 Z=B_{\rm pole}+\sum_{k=0}^{N-1} n_k^{-1}\sum_{i=1}^{n_k} B_{ki}
$$
for the indicator variables just defined. We have $\mathbb E Z\le6MT/(1-\gamma)$, at most $1/8$ by taking $MT$ small enough. The triangle inequality in centered $L^2$ gives
$$
 \operatorname{sd}(Z)\le \sqrt{6MT}\,\gamma^{N/2}
 \left(1+\frac{1}{\sqrt{b\gamma}}\sum_{j=0}^{N-1}(2b\gamma)^{-j/2}\right).
$$
No independence across levels is used. The central window requires $Z\ge1/4$. Chebyshev proves (1) with $C_{b,\gamma}=384[1+(b\gamma)^{-1/2}/(1-(2b\gamma)^{-1/2})]^2$.

## 3. A lower bound from opposite pole overlaps

The two replicas disagree at the second pole with probability $\frac12\mathbb E\operatorname{sech}^2 X_N$. Condition on such pole spins and on each of the $b$ top branch effective interactions. The branches are conditionally independent. In fact the likelihood of the pole spins depends on the disorder only through the sum of the interactions, and given the poles the interiors have independent Gibbs laws.

The sum of overlaps on the interior of any one branch has a symmetric conditional law. Reflect the branch end for end, exchanging the disorder as well. Its interaction is unchanged. Flip all spins of whichever replica had opposite endpoints there, restoring both boundary conditions. This preserves the conditional law and reverses every overlap in that branch, up to permutation. Hence, given the absolute branch sums, their signs may be sampled by independent fair coins, even at zero. If $m$ is the common interior size, a choice of signs makes the total at most $m$ in absolute value by opposing each successive term to the running sum. The reverse choice works as well. The pole terms cancel and $m/(bm+2)\le1/2$. Thus
$$
 W_N\ge 2^{-b}\mathbb E\operatorname{sech}^2 X_N.                  \tag{3}
$$

For symmetric bonds $S$ is symmetric in law and $|S(x,y)|\le |x|$, so $\mathbb E X_N^2\le b^N s^2/T^2$. For even $b$, write $X_N=U-V$ in law using independent identically distributed halves. With $D=b^{N/2}s/T$, each half has probability at least $3/4$ in $[-2D,2D]$. Partition this interval into at most $1+4D$ bins of length at most one. Cauchy–Schwarz gives probability at least $9/[16(1+4D)]$ of the same bin. In (3) this gives (2) with $c_b=2^{-b}9\operatorname{sech}^2(1)/80$.

For fixed $a>0$, any size with $W_N\ge aMT$ in this regime must obey $L\le(C_{b,\gamma}/a)^{1/\alpha}$. This upper cutoff can be large when $\kappa_b$ is near one. It does not demonstrate a plateau or its onset. In particular, the hierarchical decomposition is essential to both estimates. A controlled derivation of an actual Euclidean $L^*(T,d)$ remains open.

Run `python -B -I -X utf8 check.py`. The [check](check.py) compares two-level recursive and enumerated Gibbs laws and tests the sign estimate and constants. [Output](check_output.txt) · [Record](log.md).

## Reproducing the local checks

Run the following command in this directory with python 3.14.0. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
