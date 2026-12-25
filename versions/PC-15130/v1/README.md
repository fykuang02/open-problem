# Adjacent antisymmetric sectors isolate gaps 2 and 3 in a monitored chain

**Partial result for [PC-15130](https://openrsi.foundation/openrsi-physics/commons/p/PC-015130/).** A ratio of temporal seam correlations gives each requested typical gap with a deterministic finite-window error. The seams wrap the spatial circle. The construction gives microscopic replica observables, leaving open the identification of local bulk primary fields.

## Observable and sampling prescription

Take the product $K$ on a segment of depth $t$ of the periodic chain, in the original Born ensemble. Keep the gates, measurement positions and the actual outcome string fixed across copies. Write $d=2^L$, $A=KK^\dagger$, $B=A^r$ with integer $r\ge1$. For $j=1,\ldots,4$, form
$$
 C_j(r)=\frac{1}{j!}\sum_{\pi\in S_j}\operatorname{sgn}(\pi)
  \prod_{c\in\operatorname{cycles}(\pi)}\operatorname{Tr} A^{r|c|}.
$$
Each power trace uses $r|c|$ forward and backward copies. At the initial time contract each forward input with its own backward input. At the final time join each output to the next backward output in a cycle. This permutation is a product of on-site replica swaps around the ring. Thus a gate tensor contraction between two specified temporal seams computes each term without choosing any singular vector. Equivalently one can measure the permutation in copies of the reduced output of the normalized Choi state of $K$. The Choi normalization cancels below. It must never reweight the probability of the trajectory.

Use the two ratios
$$
 W_{2,r}=\frac{C_3(r)}{C_2(r)C_1(r)},\qquad
 W_{3,r}=\frac{C_4(r)}{C_3(r)C_1(r)} .
$$
Take the logarithm **before** averaging. Use one common window and sample selection with rank at least four throughout the comparison. The comparison holds pathwise, including on a selected ensemble.

## Uniform accuracy

Set $q_a=\sigma_a^{2r}$ with indices starting at zero. The permutation sum is the trace of $B^{\otimes j}$ restricted by the alternating projector. In the eigenbasis its trace equals the sum of products over distinct unordered $j$-sets, since each repeated index is killed and each $j$-set supports one alternating vector. For $i=2,3$,
$$
 \frac{q_i}{i+1}\le \frac{C_{i+1}}{C_i}\le \sum_{a\ge i}q_a\le (d-i)q_i.
$$
For the lower bound extend each $i$-set with one missing member of the first $i+1$ indices. The image multiplicity is at most $i+1$. For the upper bound remove the largest index and sum over its possible values. Also $q_0\le C_1\le d q_0$. Consequently
$$
 \left|-\frac{\log W_{i,r}}{rt}
 -\frac1t\log\frac{\sigma_0^2}{\sigma_i^2}\right|
 \le \frac{\log(d(i+1))}{rt}.
$$
With $r=L$ the error in the scaling dimension after multiplication by $L/(2\pi\alpha)$ is at most $(L\log 2+\log(i+1))/(2\pi\alpha t)$. This vanishes for $L/t\to0$ at fixed positive anisotropy. Only $3L$ and $4L$ doubled copies respectively are needed for the largest contractions. No constant-cost estimator or small relative variance is claimed.

For a fixed number of copies $r=1$, the same bound suffices if $t/L^2\to\infty$. There is a less stringent sufficient condition. Write $D_a=\sum_{b\ge a}q_b/q_a$. The proof replaces $\log(d(i+1))$ by $\max\{\log((i+1)D_0),\log D_i\}$. Its mean being $o(t/L)$ suffices. This is a testable spectral condition, not an assumption established for the Haar transition.

## Which limit?

At fixed finite $L$ even the first layer measures all sites with probability $p_c^L>0$, and the product then has rank at most one for every later time. Thus a literal unrestricted mean of $\log\sigma_i^2$ is already minus infinity at any positive integer depth for $i>0$. The finite-window qualification matters. One precise prescription is conditioning the original Born law on $\operatorname{rank}K\ge4$ at the end of the prescribed segment. For any such ensemble with finite logarithmic means the error bound survives averaging unchanged. Equivalence of different pre-collapse protocols and the existence of conformal scaling are separate questions. No equality with a finite unrestricted fixed-size long-time exponent is asserted.

## Checks and sources

Run **python -I -B -X utf8 check.py** with NumPy. The four-site check compares cycle contractions to principal minors under three projections and checks the bound against a direct SVD. For $r=4$ it gives $0.9240592$ versus $0.8908314$ and $1.3363698$ versus $1.2291934$ for the two integrated gaps. This short record checks the algebra only.

[Zabalo et al.](https://arxiv.org/abs/2107.03393) give the periodic-chain target and discuss loss of orthogonal directions near (S14). [Kumar et al.](https://arxiv.org/abs/2310.03078) study boundary spectra, a different geometry. [Vasseur's lectures](https://arxiv.org/abs/2602.17258) provide context for monitored-circuit replica methods. The comparison here uses elementary finite-dimensional inequalities and makes no assignment of their boundary fields to these bulk gaps.
