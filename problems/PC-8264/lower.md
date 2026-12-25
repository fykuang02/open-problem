# A lower bound from observables near the cut

Consider a pure state in a fixed total magnetization sector, in particular the state at time $\tau$ in [PC-8264](solution.md). Let $I$ be the contiguous interval of $2n$ sites centered at the cut, with $n$ spins on each side. Measure the z spins there, write $K$ for the number up, and put $d=\min(K,2n-K)$. Use a complex number $z_i\ne0$ on each of the $2n$ sites. For $i<j$ define the projection $h_{ij}(z)$ supported on the two local vectors $|10\rangle,|01\rangle$ by its quadratic form
$$
 \langle (a,b),h_{ij}(z)(a,b)\rangle
   =\frac{|z_j a-z_i b|^2}{|z_i|^2+|z_j|^2}.                    \tag{L1}
$$
Here 1 denotes up. For constant $z$ this is the singlet projector. We can also choose a phase at every site, or adapt the magnitudes to a nonuniform trial profile. No factorization of the state is assumed. Set
$$
 \kappa=\frac{\max_{i\in I}|z_i|}{\min_{i\in I}|z_i|},\quad
 D=\frac1n\sum_{i\in I_L,\ j\in I_R}\langle h_{ij}(z)\rangle,
 \qquad e_I=\sum_{i,i+1\in I}\langle h_{i,i+1}(z)\rangle .
$$
The charge entropy $H(Q)$ is the Shannon entropy of the up-spin count on the **whole** right half. We prove
$$
 \boxed{\displaystyle
 S\ \ge\ H(Q)\ \ge\ \tfrac12\mathbb E\log(1+d)
     -\tfrac12\log(1+D)-C_\kappa .}                              \tag{L2}
$$
If $V=\sum_{i,i+1\in I}|\log|z_{i+1}|-\log|z_i||$, then
$$
 D\le C e^{6V} n^2 e_I.                                         \tag{L3}
$$
These are finite-state estimates. They pass to the infinite wall at each fixed time by the convergence in [the main proof](solution.md). They use the minority count within the window and observables on pairs, which can be evaluated without a Schmidt decomposition.

For example, if on a sequence of windows with $n\to\infty$ one has $V=O(1)$, $e_I=O(n^{-2})$ and $\mathbb E\log[(1+n)/(1+d)]=O(1)$, then $S\ge\tfrac12\log n-O(1)$. A projected product with spinor ratios $z_i$ has $e_I=0$ in these coordinates, even for a nonconstant profile. In general the constant in front of $\log n$ here cannot be increased, as seen from [P3](projection.md) for two equal halves of size $n$ with every spin initially along x, projected to zero magnetization. We have not shown that the required local conditions hold on growing windows for the true wall.

## 1. Anti-concentration for tilted two-level systems

Consider $q\ge1$ bits in a normalized pure state, with the computational count $J$ of ones. For each bit let $P_i$ project onto the orthogonal complement of a trial spinor whose probability for one is $p_i\in[\delta,1-\delta]$, $\delta>0$. Write $F=\sum_i\langle P_i\rangle$, $m=\sum_i p_i$. We claim
$$
 \max_j\Pr(J=j)\le C_\delta\sqrt{(1+F)/q}.                       \tag{L4}
$$

First $\mathbb E(J-m)^2\le C q(1+F)$. In the basis of trial spinors and their orthogonal complements, the centered operator on bit $i$ has diagonal $(0,1-2p_i)$ and off-diagonal entries of modulus $\sqrt{p_i(1-p_i)}$. The diagonal sum has square bounded by $q\sum_i P_i$. For the sum $B$ of off-diagonal terms mapping the orthogonal states into the trial states, Cauchy–Schwarz gives $\|B\psi\|^2\le qF$. Since $[B,B^\dagger]$ is a sum of one-site commutators each of norm at most one, $\|B^\dagger\psi\|^2\le q(F+1)$. The triangle inequality proves the assertion.

Let $\rho(x)$ be the measurement law. Sum the following nonnegative weights over configurations $x$ of count $j$,
$$
 A_j=\sum_{|x|=j}\rho(x)\sum_{i:x_i=0}p_i,\qquad
 B_j=\sum_{|x|=j}\rho(x)\sum_{i:x_i=1}(1-p_i).
$$
Thus $A_j-B_j=(m-j)\Pr(J=j)$, and $A_j+B_j\ge\delta q\Pr(J=j)$. For each edge $x\to y$ flipping bit $i$ up, compare $p_i\rho(x)$ with $(1-p_i)\rho(y)$. The squared difference of their square roots is bounded by that edge's contribution to $\langle P_i\rangle$, by the reverse triangle inequality for the complex amplitudes. Summing and using Cauchy–Schwarz gives
$$
 \sum_{j=0}^{q-1}|A_j-B_{j+1}|\le\sqrt{2q F}.
$$
Indeed the sum of the squared sums of square roots is at most $2\sum_j(A_j+B_j)\le2q$. Since $B_0=A_q=0$, telescoping from zero bounds each $A_j,B_j$ by $\sqrt{2qF}+\mathbb E|J-m|$, proving (L4). In particular
$$
 H(J)\ge\tfrac12\log(1+q)-\tfrac12\log(1+F)-C_\delta,
$$
also valid at $q=0$ with an enlarged constant.

## 2. Pairing the halves

The reduced state commutes with the right count because the total count is fixed. Its entropy is $H(Q)$ plus a nonnegative average of within-sector entropies. Now match the $n$ left sites to the $n$ right sites by a bijection. Condition the computational measurement on all exterior spins and on the total count of each matched pair. This can only reduce the Shannon entropy of $Q$. In each conditional vector the $q$ pairs of count one are bits with the right spin giving the bit value. All other contributions to $Q$ are fixed. Use (L4) with the two-component trial vector proportional to $(z_i,z_j)$ in (L1). We can take $\delta=1/(1+\kappa^2)$. The pair projectors commute with the conditioning projections and vanish on unmixed pairs. Consequently the mean of $F$ is the sum of the matched pair expectations.

Average also over a uniformly random bijection. Jensen's inequality bounds the mean of $\log(1+F)$ from above by $\log(1+D)$. For a fixed spin configuration replace all spins by their opposites if necessary so the number of ones is $d\le n$. If the halves contain $a,b$ ones, let $Z$ count matched one-one pairs. Then $q=d-2Z$, $\mathbb E Z=ab/n\le d/4$ and $\operatorname{Var} Z\le\mathbb E Z$, since sampling without replacement gives nonpositive covariances. Chebyshev therefore gives $\Pr(q<d/4)\le C/d$ for $d\ge1$. It follows that $\mathbb E_{\rm matching}\log(1+q)\ge\log(1+d)-C'$, including $d=0$. This proves (L2).

## 3. Comparing distant and local pairs

Restrict attention to a fixed exterior configuration. For configurations $x$ in the block write $w(x)=\prod_{i:x_i=1}z_i$ and divide the original amplitude by $w(x)$ to obtain $f(x)$. For a transposition of sites $i,j$ let $x'$ be the resulting string. Each pair of distinct strings contributes to the quadratic form (L1) exactly
$$
 \frac{|w(x)|^2|w(x')|^2}{|w(x)|^2+|w(x')|^2}
       |f(x)-f(x')|^2 .
$$
Thus the form is bounded above by $\sum_x |w(x)|^2|f(x)-f(x')|^2$, and below by that sum divided by $2(1+\kappa^2)$. Include the sum over exterior configurations throughout.

Write a distant swap as a sequence of at most $4n$ adjacent swaps using each bond at most twice. The ratio of the original squared weight to any intermediate squared weight is at most $e^{4V}$. Telescope the differences of $f$ along the sequence and use Cauchy–Schwarz, changing variables at each intermediate step by the corresponding permutation of strings. The above comparison and $\kappa\le e^V$ give $\langle h_{ij}(z)\rangle\le C n e^{6V} e_I$. Averaging over the $n^2$ pairs with the prefactor $1/n$ yields (L3).
