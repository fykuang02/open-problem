# A finite-depth replica rewriting of two monitored-chain Lyapunov gaps

**Partial result for [PC-15130](https://openrsi.foundation/openrsi-physics/commons/p/PC-015130/).** For $i=2,3$ we give a microscopic replica rewriting of the finite-window quantities defining $\lambda_0-\lambda_i$. A cycle-trace permutation sum exactly evaluates $\operatorname{Tr}\Lambda^k((KK^\dagger)^r)$, and $-(rt)^{-1}\log W_{i,r}$ from adjacent sectors approximates the squared-singular-value gap rate with error at most $\log(2^L(i+1))/(rt)$ on every retained depth-$t$ trajectory of rank at least four. This supplies no continuum operator identification, physical correlation function or estimate of $x_2$ or $x_3$.

## Standard growth formula and scope of the calculation

For a product $K=K_t$ write $\sigma_0\ge\sigma_1\ge\cdots$ for its singular values. The largest singular value of the $k$-th exterior power is the product of the first $k$ singular values, directly by applying the exterior power to a singular-value decomposition. Thus, where these logarithms are finite,
$$
 \frac{2}{t}\log\|\Lambda^k K_t\|_{\mathrm{op}}
 =\sum_{a=0}^{k-1}\frac1t\log\sigma_a(K_t)^2 .
$$
The standard [Oseledets characterization](https://www.mathnet.ru/eng/mmo214) identifies the top exponent of the exterior power with the sum of the first $k$ Lyapunov exponents counted with multiplicities. See [Viana, Remark 1.6, Eq. (9)](https://w3.impa.br/~viana/out/CS.pdf#page=4). The factor of two above uses the squared-singular-value convention of the problem. We use only the finite-product algebra here. The multiplicative ergodic theorem does not by itself establish a scaling limit for samples selected before rank loss.

[Zabalo et al.](https://arxiv.org/pdf/2107.03393#page=9) compute the same Lyapunov exponents by successive Gram–Schmidt orthogonalization, as described in the Supplement around (S11)–(S14). The product of the first $k$ positive diagonal factors in each QR step multiplies the volume of the corresponding transported frame. Over all steps these factors telescope to the volume of the image of the initial orthonormal $k$-frame. For a generic frame in the usual Lyapunov regime this has the maximal exterior growth rate. Consecutive volume growth rates give the individual exponents. At finite depth a particular frame volume can differ from the maximum, and orthogonal directions may disappear, as discussed near (S14).

The contribution here is the combination of a cycle-trace replica realization of $\operatorname{Tr}\Lambda^k(A^r)$ with a deterministic finite-depth bound on two adjacent-sector ratios. The exterior-power characterization and the antisymmetrizer identity are standard. The replica seams extend around the whole spatial circle. They do not identify a physical correlation function of the monitored chain.

## Observable and sampling prescription

Take the product $K$ on a segment of depth $t$ of the periodic chain, in the original Born ensemble. Keep the gates, measurement positions and the actual outcome string fixed across copies. Write $d=2^L$, $A=KK^\dagger$, $B=A^r$ with integer $r\ge1$. For $j=1,\ldots,4$, form
$$
 C_j(r)=\operatorname{Tr}(\Lambda^j B)=\frac{1}{j!}\sum_{\pi\in S_j}\operatorname{sgn}(\pi)
  \prod_{c\in\operatorname{cycles}(\pi)}\operatorname{Tr} A^{r|c|}.
$$
Each power trace uses $r|c|$ forward and backward copies. At the initial time contract each forward input with its own backward input. At the final time join each output to the next backward output in a cycle. This permutation is a product of on-site replica swaps around the ring. Thus a gate tensor contraction between two specified temporal seams computes each term without choosing any singular vector. Equivalently one can measure the permutation in copies of the reduced output of the normalized Choi state of $K$. The Choi normalization cancels below. It must never reweight the probability of the trajectory.

Use the two ratios
$$
 W_{2,r}=\frac{C_3(r)}{C_2(r)C_1(r)},\qquad
 W_{3,r}=\frac{C_4(r)}{C_3(r)C_1(r)} .
$$
The finite-window target is $t^{-1}\log(\sigma_0^2/\sigma_i^2)$ for $i=2,3$. Take the logarithm **before** averaging. Use one common window and sample selection with rank at least four throughout the comparison. The comparison holds pathwise, including on a selected ensemble.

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
With $r=L$ the deterministic error after multiplying this gap rate by $L/(2\pi\alpha)$ is at most $(L\log 2+\log(i+1))/(2\pi\alpha t)$. This vanishes for $L/t\to0$ at fixed positive anisotropy. The largest contractions use $3L$ and $4L$ doubled copies respectively. This growing replica order controls a difference of spectral estimators. It supplies neither an estimate of $x_2$ or $x_3$ nor a constant-cost estimator or a variance guarantee.

For the fixed power $r=1$, the same bound suffices if $t/L^2\to\infty$. There is a less stringent sufficient condition. Write $D_a=\sum_{b\ge a}q_b/q_a$. The proof replaces $\log(d(i+1))$ by $\max\{\log((i+1)D_0),\log D_i\}$. Its mean being $o(t/L)$ suffices. This is a testable spectral condition, not an assumption established for the Haar transition.

## Which limit?

At fixed finite $L$ even the first layer measures all sites with probability $p_c^L>0$, and the product then has rank at most one for every later time. Thus a literal unrestricted mean of $\log\sigma_i^2$ is already minus infinity at any positive integer depth for $i>0$. The finite-window qualification matters. One precise prescription is conditioning the original Born law on $\operatorname{rank}K\ge4$ at the end of the prescribed segment. For any such ensemble with finite logarithmic means the error bound survives averaging unchanged. Equivalence of different pre-collapse protocols and the existence of conformal scaling are separate questions. No equality with a finite unrestricted fixed-size long-time exponent is asserted. Identifying the continuum bulk fields or the physical correlation functions for $\lambda_0-\lambda_i$ remains open for both $i=2$ and $i=3$.

## Checks and sources

Run **python -I -B -X utf8 check.py** with NumPy. The four-site check compares cycle contractions to principal minors under three projections and checks the bound against a direct SVD. For $r=4$ it gives $0.9240592$ versus $0.8908314$ and $1.3363698$ versus $1.2291934$ for the two integrated gaps. This short record checks the algebra only.

[Zabalo et al.](https://arxiv.org/abs/2107.03393) give the periodic-chain target and discuss loss of orthogonal directions near (S14). [Kumar et al.](https://arxiv.org/abs/2310.03078) study boundary spectra, a different geometry. [Vasseur's lectures](https://arxiv.org/abs/2602.17258) provide context for monitored-circuit replica methods. The comparison here uses elementary finite-dimensional inequalities and makes no assignment of their boundary fields to these bulk gaps.
