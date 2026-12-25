# PC-11126 · A long equilibrium window and a distant transfer covariance in strictly flat states

[Physics Commons PC-11126](https://openrsi.foundation/openrsi-physics/commons/p/PC-011126/) · Partial result on initial-state dependence

Measure time in $J^{-1}$ and take the infinite spin-half XXX chain. Write $h_x(t)$ for the integrated current across $(x,x+1)$, positive to the right, and use ordinary operator products, taking the real part for symmetrized covariances. Let $\omega$ be the infinite-temperature product trace and $V(t)=\omega(h_0(t)^2)$. No transport exponent is assumed.

I construct a family of pure flat states, and also translation-invariant mixtures, with these two properties.

* All integrated current means and two-point functions at separations up to $L/2$ agree with equilibrium up to $O_p(L^{-p})$ through time $L/200$. The height bound for **every interval** in the initial state is $B=O_p(\sqrt{L\log L})$. Thus a uniform change from equilibrium by a fixed absolute tolerance cannot be required earlier than order $B^2/\log B$ along this family.
* In the same window some cuts a distance $L$ apart instead have connected covariance
$$
\frac{V(t+s)-V(t)-V(s)}{2}+O_p(L^{-p})
$$
at observation times $t,s$. In particular if $V(t)\sim A t^{2/3}$, $A>0$, the equal-time covariance divided by the variance at such paired cuts tends to $2^{-1/3}-1$, even though their distance greatly exceeds the equilibrium scaling width. The translation-invariant version has half this ratio in the subwindow $t=o(L)$.

Here $p>0$ is any fixed accuracy exponent, chosen before constructing the family. These statements concern a **joint limit over preparations and time**. They do not decide the long-time class of a single fixed state such as the Néel state.

## 1. Construction and height bound

Tile the line by blocks of $2L$ sites. In each block pair site $j$ with $j+L$ for $1\le j\le L$, in a spin singlet. Denote the product over all pairs and blocks by $\Omega_L$. Its one-block expansion is, up to phase,

$$
2^{-L/2}\sum_{z\in\{-1,1\}^L}
(-1)^{\#\{i:z_i=1\}} |z\rangle|-z\rangle,
\qquad S_i^z|z\rangle=(z_i/2)|z\rangle.
$$

Every interval of at most $L$ sites contains at most one member of each pair. Its marginal is exactly maximally mixed. This is the local property of antipodal entangled pairs used in [Wei and Yoneta](https://arxiv.org/pdf/2412.18610). Here many finite paired blocks are placed on the infinite line, with the original uniform Hamiltonian including every bond between blocks.

Within each block retain just the terms satisfying

$$
\max_{0\le r\le L}|P_r|\le w,\qquad
P_r=\sum_{i=1}^r z_i,\qquad
w=\left\lceil 2\sqrt{(p+4)L\log L}\right\rceil .
$$

Renormalize each block separately to define the pure state $\Psi_L$. In the first half a doubled-height prefix is $P_r$, and in the second it is $P_L-P_r$. Each whole block has total spin component zero. Hence every interval sum of $S^z$ has measurement outcomes bounded by $B=2w$, even across many blocks. This is a support bound, stronger than bounded height variance. The construction is invariant under reversing all $z$ spins up to phase. In particular the current means vanish exactly. Mixing the $2L$ translations preserves both conclusions.

In the unfiltered state the discarded squared amplitude in one block is at most $2\exp(-w^2/(2L))$, by applying the exponential martingale maximum inequality to the symmetric walk and its negative (use $\cosh a\le e^{a^2/2}$ and optimize at $a=w/L$). The trace norm distance for one block is therefore at most $2\sqrt2\, L^{-p-4}$. On any fixed number of blocks the bound adds by telescoping. This local comparison never uses a global fidelity on the infinite line.

**Cost of thermal marginals.** The height scale is optimal in order for this local approximation strategy. Suppose a state with strict interval bound $B$ has an $L$-site marginal within trace norm $O(L^{-p})$ of the product trace. Measuring the event $|M_L|>B$ in the trace then has probability $O(L^{-p})$. Necessarily

$$
\liminf_{L\to\infty}\frac{B}{\sqrt{L\log L}}\ge\sqrt{p/2}.
$$

Indeed if $B\le a\sqrt{L\log L}$ on a subsequence with $0<a<\sqrt{p/2}$, sum the trace probabilities at admissible magnetizations in $(a\sqrt{L\log L},a\sqrt{L\log L}+\sqrt L]$. Each is $2^{-L}\binom{L}{L/2+M_L}=L^{-1/2-2a^2+o(1)}$ uniformly by Stirling expansion (the next exponent term is $O(M_L^4/L^3)$). There are order $\sqrt L$ terms, a contradiction. This lower bound concerns matching an entire marginal. Matching just transfer correlations may admit other constructions.

## 2. Why the window survives in the coupled chain

Write $h_x^{(R)}(t)$ for the transfer on the open interval of $2R$ sites centered at the cut. It equals the change of the right-half magnetization there. The bond Hamiltonian, up to an additive constant, is $\mathrm{SWAP}/2$ and the current has norm $1/2$. Hence $\|h_x(t)\|,\|h_x^{(R)}(t)\|\le t/2$ for $t\ge0$. A useful explicit localization estimate is

$$
\|h_x(t)-h_x^{(R)}(t)\|
\le (t^2/2)\exp(3 e t-R+1). \tag{1}
$$

Here is a derivation. For an exterior boundary bond $B'$ of norm $1/2$, the commutator of a unit observable initially in $X$ evolved in the interval with $B'$ is bounded by the supremum $C(X,v)$ over those observables. Jacobi's identity in the derivative gives a norm-preserving homogeneous commutator with the evolved sum of bonds meeting $X$, plus terms bounded by $\sum_{b\cap X\ne\varnothing}2\|H_b\|C(b,v)$. Integrate this inequality after removing the homogeneous rotation. In the resulting recursion $C(X,0)$ vanishes for disjoint supports and is at most $2\|B'\|$ otherwise. Starting at the central bond, successive bonds have at most three choices, and at least $R-1$ steps are needed to meet $B'$. The factorial integration volumes make the bounded remainder vanish. For the initial current this gives $\tfrac12\sum_{k\ge R-1}(3v)^k/k!\le \tfrac12 e^{3ev-R+1}$. Duhamel comparison to a larger chain involves only the two crossing bonds. Integrating once for the comparison and once for the transfer proves (1), uniformly in the larger size.

Take $R=\lfloor L/5\rfloor$. Through times $0\le t,s\le L/200$ the errors in all the products below are exponentially small, by (1) and the norm bounds. If $|x-y|\le L/2$ the two truncated supports fit in an interval of length at most $L$. In $\Omega_L$ they therefore give exactly the thermal products. Filtering touches at most two blocks in evaluating these expectations and costs $O_p(L^{-p-2})$, even after multiplying by the operator norms. Consequently

$$
\left|\langle h_x(t)h_y(s)\rangle_{\Psi_L}
-\omega(h_x(t)h_y(s))\right|\le C_p L^{-p}.
\tag{2}
$$

The same holds after translation averaging. This includes the transfer variance and all subballistic distances $O(t^{2/3})$ in this time window.

## 3. The separated signal

Choose a cut near the middle of the first half of a block and its translate by $L$. The truncated supports are exactly paired. In $\Omega_L$ their reduced state is a tensor product of singlets, pure on these two intervals. If $\Theta$ is spin time reversal on one interval and $A,B'$ are Hermitian, the paired expectation is

$$
\langle A\otimes B'\rangle_{\rm pairs}
=2^{-2R}\operatorname{Tr}(A\,\Theta^{-1} B'\Theta).
$$

Indeed the paired vector is a normalized sum of $|i\rangle\otimes\Theta|i\rangle$ in the computational basis. Time reversal fixes the Hamiltonian, reverses the magnetization and sends $i$ to $-i$. Hence $\Theta^{-1}h^{(R)}(s)\Theta=-h^{(R)}(-s)$. The sign of this last expression matters.

Let $V_R(t)$ be the trace variance on the open interval. The operator $h^{(R)}(t)-h^{(R)}(-s)$ is a time translate of $h^{(R)}(t+s)$. Expanding its trace square shows that the paired product equals

$$
-\omega_R(h^{(R)}(t)h^{(R)}(-s))
=\tfrac12[V_R(t+s)-V_R(t)-V_R(s)].
$$

Estimate (1) applies even to $t+s\le L/100$ for this choice of $R$. Undo truncation and use the one-block filtering estimate to prove the second claim for the pure state. The thermal expectation at the same distant cuts is exponentially small by disjointness and zero means after truncation.

For the translation-invariant mixture use equal times and $R=\lceil 20t+(p+8)\log L\rceil$ for $t=o(L)$. A proportion $1/2+O(R/L)$ of positions have exactly paired supports. Another proportion $1/2+O(R/L)$ have the first support in a second half and the next in a different block, giving zero in $\Omega_L$. The remaining $O(R/L)$ straddle seams and have absolute truncated covariance bounded by $V_R(t)$ by Cauchy–Schwarz, since each marginal is maximally mixed. Therefore the averaged covariance is

$$
\frac{V(2t)-2V(t)}4+
O_p\left(\frac{t+\log L}{L} V(t)\right)+O_p(L^{-p}).
\tag{3}
$$

## 4. Implications and limits

If the stationary two-point scaling in the question holds, (2) transfers exactly its amplitudes and scaling function to these strictly flat preparations along $t\to\infty$, $t\le L/200$. Equations (2) and (3) also separate local agreement from correlations retained at a remote distance. This gives a lower time scale for any **uniform** transition to a law with a distinct variance amplitude. The height bound grows with the preparation, and the local weak limit of the preparations is thermal. For each fixed $L$, behavior beyond this window, including any eventual Airy1 covariance or diffusion, remains undetermined. The construction imposes flatness on $S^z$ only. It does not assume a bound on entanglement independent of $L$.

[Takeuchi et al.](https://arxiv.org/pdf/2406.07150), especially the flat-state discussion and Fig. 5, motivate the distinction between stationary and flat KPZ statistics. [Cecile, De Nardis and Ilievski](https://arxiv.org/pdf/2303.08832) compare the Néel and dimer quenches in a different order of limits, with a fixed microscopic preparation as time grows. See also the [quantum spin-chain study](https://arxiv.org/pdf/2508.17535) listed in the question. The construction uses antipodal pairs followed by a partial-sum projection. It does not import the dynamics of a classical growth model.

## Checks

Run `python -B -I check.py` with Python 3.10+ and NumPy. [Code](check.py) enumerates small blocks, checks the height cap and retained weight, constructs two identical open XXX intervals and evaluates the paired expectation directly from their state matrix. The predicted value uses separate single-interval variances. It also checks the discarded-weight inequality by counting paths through half-length 240. The open-copy experiment tests the finite identity. Estimate (1) is what connects it to the uniform infinite chain. [Output](check_output.txt) · [Work log](log.md)
