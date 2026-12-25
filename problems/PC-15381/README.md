# PC-15381 · An ordered correlation criterion for Gaussian right-weight fronts in fixed circuits

[Physics Commons PC-15381](https://openrsi.foundation/openrsi-physics/commons/p/PC-015381/) · Partial result

Which dynamical estimates would actually imply Gaussian broadening without an ensemble of circuits? Summable velocity correlations control the variance. To get the shape I use a second test involving at most two increments and **one** earlier position. The proof keeps their order, including a commutator in the second increment. It yields an error bound with the measured variance even before a diffusivity has converged.

## Right endpoints as operators

Use the Hilbert space of operator strings on the integer lattice completed in the infinite-temperature Hilbert-Schmidt norm, excluding the all-identity string. The product basis uses the identity and orthonormal traceless factors. Write $U$ for the unitary implementing one Heisenberg period of a fixed finite-depth finite-range circuit, $\psi$ for the unit initial traceless operator at site zero and $\langle D\rangle=\langle\psi,D\psi\rangle$. Let $P_x$ select strings ending at $x$, and $X=\sum_x xP_x$. Put

$$
P_x(n)=U^{-n}P_xU^n,\quad X_n=U^{-n}XU^n,\quad
m_n=\langle X_n\rangle,\quad Z_n=X_n-m_n,\quad s_n^2=\langle Z_n^2\rangle .
$$

The actual right-weight law is $\langle P_x(n)\rangle$. Choose a common propagation radius $R$ for one period and its inverse. Then $P_y U P_x=0$ for $|y-x|>R$, using the adjoint for the leftward bound. Each $U_a=\sum_x P_{x+a}UP_x$ is a contraction by orthogonality. On the finite-string core, $X_1-X=\sum_{|a|\le R} a U^\dagger U_a$ is bounded. Hence $d_n=m_{n+1}-m_n$ is uniformly bounded too.

Define $A_n=Z_{n+1}-Z_n$ and $B_n=Z_{n+1}^2+Z_n^2-2Z_{n+1}Z_n=A_n^2+[Z_n,Z_{n+1}]$. For $E_n=e^{i\theta Z_n}$ one has

$$
E_{n+1} E_n^\dagger
=U^{-n}\left(\sum_{a=-R}^R e^{i\theta(a-d_n)}U^\dagger U_a\right)U^n
= I+i\theta A_n-\theta^2 B_n/2+O_R(|\theta|^3).
$$

Indeed the first equality follows by resolving both ends of a period. Differentiation on the core identifies the coefficients, and the finite sum gives bounded extensions and a uniform norm remainder. In particular $\|E_n-E_j\|\le C|n-j||\theta|$. These products contain no intermediate measurement.

## Two sufficient estimates and a quantitative conclusion

Assume the following bounds with uniform constants.

1. For $j<n$, $|\langle A_n A_j\rangle|\le C(1+n-j)^{-1-\delta}$ with $\delta>0$.
2. Take $D=A_n$ or $B_n$ with $j=n$, or $D=A_n A_j$ with $j<n$. For $0\le l\le j$ suppose that for some $p>2$,

$$
\sum_x|\langle D P_x(l)\rangle-\langle D\rangle\langle P_x(l)\rangle|
\le C(1+j-l)^{-p}.
$$

The second test permits complex matrix elements. It bounds correlations against all bounded functions of one earlier position. In fact it suffices to test just the phases $E_l$ uniformly for $|\theta|\le1$. There is no stationarity assumption.

Choose $1/(2p)<b<1/4$, and let

$$
\gamma=\min\{bp-1/2,\ b(p-1),\ b\delta,\ 1/2-2b\}>0,\qquad
H_T=\max_{0\le n\le T}s_n^2-s_T^2 .
$$

**Claim.** The variance is $O(T)$ and for $|u|\le\sqrt T$,

$$
\left|\langle e^{iuZ_T/\sqrt T}\rangle-e^{-u^2s_T^2/(2T)}\right|
\le C e^{u^2 H_T/(2T)}T^{-\gamma}(|u|+u^2+|u|^3).
$$

In particular the characteristic functions agree asymptotically at every fixed $u$. Whenever $s_T^2\ge cT$ for fixed $c>0$, the Kolmogorov distance to the indicated centered Gaussian on this scale is

$$
O_c\left(T^{-\gamma/4}+\sqrt{(1+H_T)/T}\right).
$$

At variance records $H_T=0$. If $s_T^2/T\to s^2>0$ then $H_T=o(T)$, by splitting off finitely many early indices and using the linear asymptote on the rest. Thus all fixed interior quantile differences scale as $\sqrt T$ times the corresponding differences for $N(0,s^2)$. The cumulative profile is the Gaussian error function centered at $m_T$. Replacing that center by $v_B T$ on this scale requires $m_T-v_B T=o(\sqrt T)$.

### Proof

Set $\Delta_n=s_{n+1}^2-s_n^2$. Since $Z_0\psi=0$,

$$
\Delta_n=\langle B_n\rangle+2\langle A_n Z_n\rangle
=\langle B_n\rangle+2\sum_{j<n}\langle A_n A_j\rangle .
$$

This expression is real and uniformly bounded by the first estimate. Its sign can change. Put $F_n=\langle E_n\rangle$, $\theta=u/\sqrt T$, $g=\lfloor T^b\rfloor$, $l=\max(0,n-g)$. Telescoping $E_n$ and using the ordered expansion gives

$$
\langle A_n E_n\rangle
=\langle A_n E_l\rangle+i\theta\sum_{j=l}^{n-1}\langle A_n A_j E_j\rangle
+O(g\theta^2).
$$

The first term is $O(g^{-p})$ by centering and estimate 2, or zero if $l=0$. In each summand replace $E_j$ by $E_{\max(0,j-g)}$, factor the expectation using estimate 2, then move the scalar phase expectation to $F_n$. At index zero factorization is exact because $E_0\psi=\psi$. The cost per summand is $O(g|\theta|+g^{-p})$. Extending the resulting pair sum to all $j<n$ costs $O(g^{-\delta})$ before multiplication by $\theta$. Thus

$$
\langle A_n E_n\rangle=i\theta F_n\sum_{j<n}\langle A_n A_j\rangle
+O(g^{-p}+|\theta|g^{1-p}+\theta^2g^2+|\theta|g^{-\delta}).
$$

The same single shift gives $\langle B_n E_n\rangle=\langle B_n\rangle F_n+O(g|\theta|+g^{-p})$. Inserting both estimates into $F_{n+1}$ and using bounded $\Delta_n$ gives

$$
F_{n+1}=e^{-\theta^2\Delta_n/2}F_n+
O\left(|\theta|g^{-p}+\theta^2(g^{1-p}+g^{-\delta})+|\theta|^3g^2\right).
$$

The one-step scalar exponential replacement costs $O(\theta^4)$, absorbed for $|\theta|\le1$. Iterating from $F_0=1$, the multiplier of each error telescopes to $\exp((s_{n+1}^2-s_T^2)\theta^2/2)$. Summing the errors proves the first bound. Apply [Esseen's smoothing inequality](https://www.math.uci.edu/~rvershyn/papers/berry-esseen.pdf) with cutoff $K=\min(T^{\gamma/4},\sqrt{T/(1+H_T)})$. The Gaussian density is bounded in terms of $c$. The integral of the characteristic error divided by $|u|$ on $[-K,K]$ is $O(T^{-\gamma}(K+K^2+K^3))$, and the smoothing cost is $O_c(1/K)$. This proves the distribution bound.

## Extracting a coefficient or ruling out summability

Without estimate 2 the identities already give

$$
s_T^2=\sum_{n<T}\langle A_n^2\rangle
+2\sum_{0\le j<n<T}\operatorname{Re}\langle A_n A_j\rangle .
$$

This also follows by squaring $\sum A_n$ on the initial vector. Suppose the fixed-lag averages $T^{-1}\sum_{k\le n<T}\operatorname{Re}\langle A_n A_{n-k}\rangle$ tend to $c_k$ for each $k\ge0$. Estimate 1 permits passage through the sum. Then $2D=s^2=c_0+2\sum_{k\ge1}c_k$. Positivity follows if a partial sum through $K$ exceeds $2C(1+K)^{-\delta}/\delta$. The velocity is the limit of $T^{-1}\sum_{n<T}d_n$ when it exists. Neither its positivity nor strict separation from the light-cone speed follows from the estimates.

Conversely, suppose quantiles at $0<\alpha<\beta<1$ have separation $w_T$. Using two independent samples of the **final** distribution, $s_T^2$ equals half the expected squared difference, hence $s_T^2\ge\alpha(1-\beta)w_T^2$. Unconditionally,

$$
\frac{2}{T}\sum_{0\le j<n<T}|\langle A_n A_j\rangle|
\ge \alpha(1-\beta)w_T^2/T-\sup_n\|A_n\|^2.
$$

Sustained $T^{0.6}$ quantile broadening would force at least order $T^{0.2}$ growth on the left. This tests an anomaly without fitting a front shape.

## Relation to earlier work and checks

[Von Keyserlingk et al.](https://arxiv.org/abs/1705.08910) motivate the deterministic question with a random-circuit solution and kicked-chain numerics. [McCulloch and von Keyserlingk](https://arxiv.org/abs/2111.08727) developed a memory-matrix description. [Rampp, Moessner and Claeys](https://arxiv.org/abs/2210.13490) analyze scattering near dual unitarity. Here the extra step is an explicit finite-time Gaussian error estimate from ordered correlations in a single operator state. Proving these decay bounds for generic gates remains open. A specific local OTOC would also require information about string content behind the endpoint.

Run `python -B -I -X utf8 check.py` with NumPy and SciPy. The [output](check_output.txt) checks the ordered identities on four open sites with a fixed kicked Ising period. The column TV is the sum in estimate 2 at $l=1$ for $D=A_n$. The negative variance increment at the fourth step illustrates the need to allow decreases. A small reflecting system cannot establish the infinite-chain hypotheses. [Research log](log.md)
