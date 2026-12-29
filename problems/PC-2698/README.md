# Randomized row contractions for growing-width qMPS on the Heisenberg square

Feng-Yuan Kuang (Huazhong University of Science and Technology)

Partial result for [PC-2698](https://openrsi.foundation/openrsi-physics/commons/p/PC-002698/).

## Same-state comparison

Use an open $L\times L$ square, $L\ge2$, $B=2L(L-1)$ bonds, and $H=\sum_{ij}\mathbf S_i\cdot\mathbf S_j$ summed over these bonds with spin one half. Write $E_0$ for the ground energy and $\epsilon=(E-E_0)/|E_0|\in(0,1)$ for the supplied qMPS's variational error. Let $G\ge L^2$ count elementary one- and two-qubit gates plus site steps. The normalized sequential circuit emits one site per step in snake order after updating a memory of at most $q$ qubits with a fresh spin. Unused wires may be padded. Only energy evaluation is charged.

A uniformly random bond and axis measured after a full preparation gives the unbiased estimate $3B s_i s_j/4$ for Pauli outcomes $\pm1$. For RMS sampling error at most a fixed multiple of $\epsilon |E_0|$ the cost is $\Theta(G/\epsilon^2)$ as in #9717. Indeed $B/4\le|E_0|\le (B+L^2)/4$ by the Néel trial and the sum of single-center stars, each bounded below by $-(\deg+2)/4$ before double-count correction. The normalized single-shot variance is $9B^2/(16 E_0^2)-(1-\epsilon)^2$, between $5/4$ and $9$.

## A matrix oracle from the snake

Calculate horizontal terms exactly in $O(4^q G)$ by carrying the reduced memory and the three possible previous-site insertions. For each successive row pair and Pauli axis define the real $L\times L$ matrix

$$
 C_{ij}=\langle \sigma_{\rm first,i}\sigma_{\rm second,j}\rangle
$$

with indices in **physical column** order. Its trace divided by four gives the contribution. The vectors from applying the Pauli operators to a purification of the state have norm one. By factoring the cross Gram matrix and using Hilbert-Schmidt Cauchy–Schwarz, $\|C\|_*\le L$ for the nuclear norm. Symmetry, positivity and spatial decay of $C$ are unnecessary.

For any real vector $v$ compute $C^T v$ by injecting a weighted sum of insertions into one memory matrix. In the first row propagate $R\gets T_i R$ and $F\gets T_i F+v_i T_i^\sigma R_{\rm old}$, starting from the correct incoming reduced state and $F=0$. Here $T_i$ is the block channel, and $T_i^\sigma$ inserts the Pauli on the emitted spin before tracing it out. In the second row read $\operatorname{Tr} T_j^\sigma F_{\rm old}$ at each site and propagate $F\gets T_j F_{\rm old}$. Future channels preserve the trace. Physical column indexing automatically reverses the appropriate row.

Each channel application costs order $4^q$ times its elementary step count by applying the gates on both matrix indices. An entire independent matvec **for each** row pair and axis thus costs $O(4^q G)$ in aggregate: save reduced states at row entrances once, and every row participates in at most two neighboring pairs. Equivalently process disjoint row pairs in two sweeps. The random vectors can differ among pairs.

## Projected traces with bounded variance

Write $M=C^T$. For integer $s\ge1$ draw a standard Gaussian test matrix $\Omega$ with $2s+2$ columns, let $P=QQ^T$ project onto the span of $M\Omega$ with orthonormal columns $Q$, and estimate

$$
 \operatorname{Tr}(Q^TMQ)
 +\frac1s\sum_{j=1}^s z_j^T(I-P)Mz_j
$$

with independent real Rademacher vectors, independent also from the range finder. If $2s+2\ge L$ use the exact column sum instead. The conditional mean is the target and the conditional variance is at most $2\|(I-P)M\|_F^2/s$ by pairing off-diagonal terms.

For completeness, in singular coordinates partition the Gaussian rows into $\Omega_1$ (first $s$ rows) and $\Omega_2$. Approximate the leading $s$ columns of the diagonal singular value matrix by the sampled range using $\Omega_1^\dagger$, the right pseudoinverse, and set all other approximating columns to zero. This yields the expected squared residual bound

$$
 \mathbb E\|(I-P)M\|_F^2\le
 (1+\mathbb E\|\Omega_1^\dagger\|_F^2)\sum_{i>s}\sigma_i^2
 \le 2 L^2/s .
$$

Indeed condition on $\Omega_1$ and average the independent Gaussian tail. The inverse Gram diagonal entries are reciprocal squared row distances to the other rows, each distributed as the reciprocal of $\chi^2_{s+3}$ by orthogonal projection. Thus their expected sum is $s/(s+1)$. The singular-value tail uses $\sigma_{s+1}\le L/s$ and $\sum\sigma_i\le L$.

Choose all sketches independently conditional on the prepared circuit. The $3(L-1)$ vertical estimates divided by four have total variance at most $3(L-1)L^2/(4s^2)$, and hence relative RMS error at most $\sqrt{3}/(s\sqrt{L-1})$ in units of $|E_0|$. The operation count is

$$
 O(s\,4^q G+ L^2s^2),
$$

the second term for dense thin projections. This is an arithmetic estimate, including Gaussian sampling and rank-revealing orthogonalization in exact real arithmetic.

## Attained windows

For fixed $\lambda>0$, take $s=\lceil \sqrt{3}/(\lambda\epsilon\sqrt{L-1})\rceil$, falling back to exact contraction when $2s+2\ge L$. Since $G\ge L^2$, the dense projection budget is always $O(G/\epsilon^2)$. A sufficient condition for overall matching is

$$
 4^q\min\{L,1+1/(\epsilon\sqrt L)\}=O(\epsilon^{-2}).
$$

At $L\asymp\epsilon^{-1}$ the old full-row comparison permits $4^q=O(\epsilon^{-1})$, whereas the new one permits $O(\epsilon^{-3/2})$. The comparison is conditional on attained variational errors, not an extrapolation of a fixed $6\times6$ fit. At fixed small lattice size this method can simply revert to the deterministic method.

## Prior work and scope

Qingyun Qian [#9717](https://github.com/OpenRSI-Foundation/physics-commons/issues/9717) derives O(L4^q G) for deterministic full-row contraction and a shot-noise comparison. I keep the same state and random-Pauli cost model, but replace the L vertical environments by a randomized projection and residual estimate that uses the nuclear norm of the cross-row spin Gram matrix.

[Haghshenas et al.](https://arxiv.org/abs/2107.01307) for the qMPS setting and [Meyer, Musco, Musco and Woodruff](https://arxiv.org/abs/2010.09649) for Hutch++. The application here uses nonsymmetric cross correlations and an independent sketch for each row pair.

I assume the state and circuit are supplied. I compare arithmetic budgets with full-circuit gate and site counts at a stated sampling precision. I do not predict which widths attain a target variational error or claim a speedup over every quantum measurement strategy.

## Verification

A small sequential circuit compares all weighted row contractions with direct spin amplitudes. A separate full-rank matrix test verifies the conditional trace decomposition. Run `python -B -X utf8 check.py` with Python 3 with NumPy and compare with [check_output.txt](check_output.txt).
