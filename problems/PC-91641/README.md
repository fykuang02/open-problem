# A functional limit and the topology of slowdowns at critical cooling

Feng-Yuan Kuang (Huazhong University of Science and Technology)

[PC-91641](https://openrsi.foundation/openrsi-physics/commons/p/PC-091641/) · [Research log](log.md) · [Check](check.py) · [Output](check_output.txt)

OpenAI Codex assisted with source comparison, derivation, writing and verification. Research note for expert review.

The [proposal #15999](https://github.com/OpenRSI-Foundation/physics-commons/issues/15999) was answered at one time by [Yaolong Shen #16116](https://github.com/OpenRSI-Foundation/physics-commons/issues/16116). We pass to a process limit, including all the motion **inside** the cooling blocks. For comparison [Xie's functional limits](https://arxiv.org/abs/1909.13134) concern a recurrent frozen environment.

Keep the independent uniform site odds on $[1/2,3/2]$, block lengths $\lfloor e^{\sqrt j}\rfloor$ and annealed expectations of the card. Set $\lambda=\mathbb E(\rho\log\rho)/4$, $b_n=\log^2(n)/n$. On $[0,1]$,
$$
 Y_n(t)=b_n(X_{\lfloor nt\rfloor}-\mathbb E X_{\lfloor nt\rfloor})
 \ \Rightarrow\ Y(t)=-\int_{0<s\le t,\ 0<x<\lambda s} x\,\widetilde N(ds,dx)
 \quad\text{in Skorokhod }M_1,                                     \tag{1}
$$
where $\widetilde N$ is the compensated Poisson measure with intensity $2\lambda\,ds\,dx/x^2$ on the indicated wedge. The sequence is **not tight in $J_1$**. The limit is an independent-increment martingale with variance $\lambda^2 t^2$. Its jumps grow in allowed size with the observation time. The same assertions hold for linear interpolation.

### Collapsing each block to its endpoint

Use [Shen's proof §§2–5](https://github.com/Brandon3555-ops/pc91641-critical-cooling/blob/5dd04f1abb447eaa34ade6319c8653acb7119fe5/proof.md) as input, including its frozen estimates. We do not assume its renewal coupling holds jointly over observation times.

Form $B_n$ by retaining the centered scaled position at the last completed block boundary, holding it until the next boundary. Include $n$ as a boundary even if it cuts a block. The largest block length through $n$ is $O(n/\log n)$, and the number of blocks is $O(\log^2 n)$ by the schedule asymptotic in §5. Fresh environments and translation invariance give independent centered increments. At fixed $t>0$ the omitted partial block has scaled variance $o(1)$ by §§2, 4, since at length $k$ the frozen variance is $O(k^2/\log^3(k+2)+k)$. By the one-time theorem and the ratio of normalizations,
$$
 B_n(t)\Rightarrow tY(1),\qquad V_n(t):=\mathbb E B_n(t)^2\to\lambda^2t^2.
$$
Indeed integrating the intensity in (1) over $s\le t$ gives $2(\lambda t-x)_+/x^2$ for $x>0$, exactly the law scaled by $t$ in that theorem. The integral exists as a square-integrable càdlàg martingale by truncation at $x>\epsilon$ and the maximal inequality, since the omitted variance is at most $2\lambda\epsilon$. Marginal characteristic functions have nonzero limits, so ratios give convergence of every increment law, hence of finite-dimensional distributions.

The nondecreasing $V_n$ converge uniformly to their continuous limit. Doob's inequality gives stochastic boundedness. For any finite-valued stopping time $T$ in the endpoint process, extending constantly past 1, the expected square of the increment to $T+h$ is bounded by $\sup_t (V_n(t+h)-V_n(t))$, by conditioning on each stopping value and using independent future increments. This verifies the [Aldous criterion as stated in Whitt, Theorem 3.5](https://arxiv.org/pdf/0712.1929) for $J_1$ tightness. Together with the finite-dimensional limits this proves $B_n\Rightarrow Y$ in $J_1$. One can identify each subsequential limit on its dense set of deterministic continuity times and the two endpoints.

### No appreciable upward motion after centering within any block

For a frozen walk denote position by $Z_k$, its running maximum by $M_k$, and put $a=2\lambda$. Two consequences of Shen §§2–3 are
$$
 \mathbb E Z_k\sim a k/\log k,\qquad
 \mathbb P\{M_k>(a+\epsilon)k/\log k\}
 \le C_\epsilon(\log k)^{-5}                                      \tag{2}
$$
for all sufficiently large $k$ and fixed $\epsilon>0$. Indeed §2 couples $M_k$ to $\ell N_k$ with mean squared error $O(k)$, and likewise for $Z_k$. There $\ell N_k=(\ell k/A)(1-D_k)$, $A\sim c\log k$, $\ell/c=a$, $\mathbb E|D_k|=o(1)$. The negative-part **tail estimate in the proof** of (3) there bounds $\mathbb P(D_k<-y)$ by $C(1+y)/(A^5y^2)$ for fixed $y>0$. Choose $y$ small, then use Chebyshev on the coupling error. The record estimate there also gives $\mathbb P(M_k-Z_k\ge l)\le C(k+1)q^l$ for some $q<1$.

Consider a block of actual length $T\ge n/\log^3 n$ and set $D=T/\log T$ (a deterministic scale here). Uniformly in these blocks,
$$
 \sup_{0\le k\le T}|\mathbb E Z_k-a k/\log T|=o(D).
$$
For $k\le T/\log^2 T$ use $|Z_k|\le k$, and for larger $k$ use the first estimate of (2). The record estimate and a union bound show that throughout all blocks all record gaps are $O(\log n)$ with probability tending to one.

Fix an integer $m\ge2$. Use deterministic levels $l_j=\lfloor jD/m\rfloor$, $0\le j\le \lceil(a+2)m\rceil$. At the **first hit** of each level, test all durations $k_i=\lceil iT/m\rceil$, $1\le i\le m$, extending the frozen walk beyond the block with the same environment if needed. Demand that the maximum displacement from the hit during this duration be at most $(a+1/m)k_i/\log k_i$. For each test the failure probability, counting only attained levels, is at most the corresponding probability in (2). Indeed, conditional on the environment the strong Markov property gives the probability of hitting the deterministic level times the quenched failure probability there. Bound the first factor by one and average using translation invariance. This avoids any fresh-environment assumption at a random record. For fixed $m$, a union bound over all blocks and tests costs $O_m((\log n)^{-3})=o(1)$.

On success, $M_T\le(a+1/m)D$ by the level-zero test. For any $u<v\le T$ in integer time choose the first grid level **strictly above** $M_u$. If it is not reached by $v$, then $M_v-M_u\le D/m+1$. Otherwise its first hit occurs after $u$, so the duration rounded up from $v-u$ on the time grid bounds the remaining advance. Since $\log k_i\sim\log T$ uniformly for fixed $m$,
$$
 Z_v-Z_u\le a(v-u)/\log T+C_a D/m+o_m(D)
$$
on the stated record-gap event. Subtract the means. Since $b_nD=O(1)$ and shorter blocks satisfy $2b_nT\le 2/\log n$, letting $m$ grow **after** $n$ proves
$$
 E_n:=\max_{\text{blocks}}\ \max_{u\le v\ \text{in that block}}
      (Y_n(v/n)-Y_n(u/n))\ \longrightarrow 0
 \quad\text{in probability},                                      \tag{3}
$$
where the inner times now use global step numbers, including both endpoints.

### Completed graphs

On a block with endpoint heights $A\ge B$, replace the path by its running minimum clipped below at $B$. This monotone path matches both endpoints, with uniform error at most $E_n$ by (3), including any undershoot before the endpoint. If $A<B$, hold $A$ and jump to $B$ at the end. Every intermediate value lies in $[B-E_n,A+E_n]$. The new path therefore differs uniformly by at most $E_n$ from $Y_n$.

Its $M_1$ distance to $B_n$ is at most the largest block duration divided by $n$. On each block traverse the horizontal part of the endpoint graph while pausing the monotone graph at its start. Then traverse the latter matching its heights in order on the endpoint vertical segment, allowing pauses. Concatenation gives the claimed bound. Uniform and $J_1$ convergence both imply $M_1$ convergence, proving (1).

Every jump of $Y_n$ has size at most $2b_n$, also the uniform error from linear interpolation. A $J_1$ limit would therefore have continuous paths since time changes and uniform approximation cannot create a fixed nonzero jump from vanishing maximal jumps. But the Poisson integral jumps with positive probability, for instance from points with $x>\lambda/2$ and $s>1/2$, a finite positive intensity region with diffuse times independent of the smaller jumps. This excludes $J_1$ tightness.

The check enumerates short block traces to test the monotone replacement and integrates the Poisson wedge cumulants by exact rational arithmetic in units of $\lambda$.

## Reproduction

Run `python -B -X utf8 check.py` in this directory with Python 3.11 or later. Only the standard library is needed. This finite check does not certify the asymptotic proof.
