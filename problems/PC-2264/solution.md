# An inverse-seven-thirds lifetime bound in the weakly perturbed XXX chain

[Physics Commons PC-2264](https://openrsi.foundation/openrsi-physics/commons/p/PC-002264/) · Partial result

## Statement

Use the dimensionless nearest-neighbor Hamiltonian $H$ and second-neighbor exchange $V$ of [the current estimate](dressed.md). The physical Hamiltonian is $J(H+\lambda V)$, $J\ne0$. Put $a=|\lambda|$ and measure the local scalar chirality
$$
 q_j=\mathbf S_j\cdot(\mathbf S_{j+1}\times\mathbf S_{j+2}),\qquad
 \mathbf S=\boldsymbol\sigma/2.
$$
Prepare disjoint trimers in the identical density matrix $(I+\mu q)/8$, where $q$ is this chirality on the three trimer sites and $\mu=a^{7/6}$. Mix the three translates of the resulting product state with equal weights. This gives a one-site translation invariant, rotation invariant mixed quench. For $0<a\le1$ the matrix is positive since $\|q\|_{\rm op}\le 6/8$.

Let $m_a(t)$ be the infinite-chain expectation of $q_0$. The integrable reference is $m_{\rm int}=\mu/32$ and the energy-and-spin thermal reference is zero. For constants independent of small $a$ we obtain
$$
 \sup_{|Jt|\le b a^{-7/3}}
 \frac{|m_a(t)-m_{\rm int}|}{m_{\rm int}}
 \le C(a+b)+o(1),\qquad 0<b\le1 .
 \tag{1}
$$
In particular, for every $|Jt|=o(a^{-7/3})$ the normalized signal tends to one. Any nonnegative normalized time average supported within the protected interval differs by at most the same fraction. Choosing a fixed sufficiently small $b$ gives a lower bound $b |J|^{-1}a^{-7/3}$ for the half-gap time of the running average, including when there is no finite crossing. For a sliding average indexed by its right endpoint the same statement holds whenever its support lies in the interval. We make no monotonicity assumption.

The preparation is a **family** parametrized by coupling. At each fixed nonzero coupling the reference gap is nonzero, but it shrinks in the weak-coupling limit. A fixed finite-bias lifetime, the decay beyond this interval, equilibration itself, and the leading lifetime exponent remain open here. A separate result, (D7), controls an infinite-temperature autocorrelation with unit normalization and no preparation parameter.

## Reference values and concentration

Each one- or two-site trimer marginal is maximally mixed since every Pauli word in $q$ is nontrivial on all three sites. Thus both energy densities and each total spin density have mean zero. Within each translated product, disjoint trimer sets are independent. Finite-range sums have variance $O(B)$ on $B$ sites, and the translated components have identical mean for the quantities in question, so the mixture retains sharp densities. This includes vanishing total spin per site in mean square via the sum of the three component variances.

The maximum entropy state at these constraints is the tracial state. It has zero chirality. In the product component, only a full trimer contributes to the mean chirality. The six orthogonal Pauli words give $\operatorname{tr}(q^2)/8=6/64=3/32$, and exactly one of the three translates aligns. Hence $m_a(0)=\mu/32$. For each $a$ we keep the same prepared state and bias $\mu$ in the integrable reference, switching off the perturbation only in the generator. At the integrable point the translation sum $Q=\sum_j q_j$ is an exact charge. Homogeneity fixes the local mean to this initial value at every time, and any homogeneous integrable generalized Gibbs ensemble including that charge has the same value. No assumption about the completeness of a charge basis or convergence of other observables is needed. The chosen observable starts on its plateau.

## From the translation-sum bound to a local signal

The main step is [the perturbed resolvent argument](dressed.md), based on [a boost relative to the end of a Pauli string](boost.md). It gives
$$
 \|(e^{isL_\lambda}-I)Q\|_{\mathcal H}
 \le C_0 (a+|s|a^{7/3}),\qquad s=Jt,
 \tag{2}
$$
where $\mathcal H$ is the infinite-temperature Hilbert space of translation sums per site. This norm alone is insufficient to control the expectation in a general state. We give the finite-window argument for the specified preparation.

For each small $a$ take an auxiliary ring of $B$ sites divisible by three with $B=D a^{-7/3}+O(1)$, with $D$ a sufficiently large fixed constant. This ring estimates the infinite-chain quantity at each time. Two localities are useful.

1. **Usual operator locality.** Place the periodic seam opposite the observable. The ring trimer mixture and the infinite mixture have identical marginals on a centered interval of length $B/2$ up to integer rounding. By the finite-range Lieb–Robinson bound (for example [Nachtergaele and Sims, Theorems 2.3 and 3.1](https://arxiv.org/pdf/1004.2086)), replacing either dynamics by the open dynamics on that interval costs at most $C_1e^{-c_1 B+v_1|s|}$ in operator norm for this fixed observable. Indeed the Duhamel difference involves commutators with only a bounded number of bonds crossing the interval ends, all at distance $B/4-O(1)$. The bounded interactions of range at most three make the constants uniform in $a\le1$.
2. **Length of strings in the Hilbert space.** Put $\tau_B=2^{-B}\operatorname{Tr}$ and let $Q_B$ be the periodic translation sum. Then
   $$
   \left(\frac{\tau_B((Q_B(s)-Q_B)^2)}B\right)^{1/2}
   \le C_0(a+|s|a^{7/3})+C_2e^{-c_2 B+v_2|s|}.
   \tag{3}
   $$
   Here is a direct justification. Up to length $m=\lfloor B/4\rfloor$ plus two sites, orbit vectors embed isometrically as ring sums with norm squared $\tau_B(\cdot^\dagger\cdot)/B$. The long exterior gap is unique, so different short orbits remain distinct and none acquires a shorter period. Matrix entries of the commutator agree, including the exit from the cutoff. In the length-truncated generator split off its Hermitian block diagonal in length. The remainder has uniformly bounded norm $K_0$ by the row and column estimates in (B3), and changes length by at most two. In the interaction picture of the block diagonal, starting at length three, reaching length at least $m-1$ requires at least $(m-4)/2$ insertions. The norm there is bounded by $\|Q\|\sum_{j\ge(m-4)/2}(K_0|s|)^j/j!\le\|Q\|\exp[e K_0|s|-(m-4)/2]$. Duhamel comparison with either full evolution uses only these boundary components and a uniformly bounded exit operator. Integrating the bound and using unitarity gives (3) after changing constants.

Choose $D$ so both errors are exponentially small in $B$ for $|s|\le a^{-7/3}$. Write $R_B$ for the density of the ring mixture relative to $\tau_B$. Jensen's inequality for the squared Hilbert norm and the exact product formula give
$$
 \tau_B((R_B-I)^2)
 \le (1+3\mu^2/32)^{B/3}-1\le C_D\mu^2 B .
$$
The last inequality uses $\mu^2 B=D+O(1)$. Translation invariance and the traceless difference of the two translation sums therefore yield
$$
 |m_a(t)-m_a(0)|
 \le C_3 e^{-c_3 B}
 +\frac{1}{B}\left|\tau_B((R_B-I)(Q_B(s)-Q_B))\right|
 \le C_4 e^{-c_4 B}+C_5\mu(a+|s|a^{7/3}).
$$
Dividing by the exact initial value proves (1). The auxiliary ring construction bounds an already defined infinite-chain expectation. It does not assume that taking long times on a single finite ring reproduces thermodynamic relaxation.

## Relation to previous work

The broad question of noncommuting charges is discussed by [Majidy et al.](https://arxiv.org/pdf/2306.00054), with related transport and thermalization diagnostics in [Wang and Moore](https://arxiv.org/pdf/2501.08866) and [Patil and Rigol](https://arxiv.org/pdf/2503.01846). The first-order improvement of the energy current predates this calculation. See [Jung, Helmes and Rosch](https://arxiv.org/pdf/cond-mat/0509615) and [Surace and Motrunich, Eqs. (36)–(37), (79) and Appendix F](https://arxiv.org/pdf/2302.12804). Other studies include [Malikis, Kurlov and Gritsev](https://arxiv.org/pdf/2007.01715) and [Kurlov, Malikis and Gritsev](https://arxiv.org/pdf/2107.04505).

The elementary first-order dressed charge has commutator of order $a^2$. We use the special form of its residual and an estimate for the commutator with a boost to improve the Hilbert-space derivative to order $a^{7/3}$. The resulting lower bound concerns this signal and these preparations. It neither verifies a fourth-power kinetic prediction nor gives a conductivity.
