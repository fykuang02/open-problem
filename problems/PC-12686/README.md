# A Gibbs-weighted replacement for the longest arithmetic progression in Davies mixing

**PC-12686 · partial result for exact Davies dynamics.** Fix $\beta>0$. Use the reversible interaction-picture generator with Hermitian single-site channels, independent positive rates and the question's detailed balance. Let $\lambda_0$ be the Poincaré gap restricted to observables commuting with $H$, including the full matrices inside degenerate eigenspaces. Let $\lambda$ be the full dissipative gap. Write $r_E$ for energy multiplicity and $p_E=e^{-\beta E}/Z$ for the weight **per vector**. Put missing multiplicities equal to zero. For a positive energy difference $d$ set
$$
 m_d=1-\frac12\sum_{E:\,r_E r_{E+d}>0}
       (p_E+p_{E+d})\min(r_E,r_{E+d}),\qquad m=\min_{d>0} m_d ,
$$
with minimum over positive differences, or one for none. Then
$$
                         m\lambda_0\le\lambda\le\lambda_0 .       \tag{1}
$$
Only the eigenvalues and multiplicities of the Gibbs state enter $m$. It is the average of the unmatched source and target masses under a spectral shift. I claim optimality only **in the absolute-value variance step below**.

The [quantum-to-classical comparison, Theorems 3.2 and 3.7](https://arxiv.org/abs/2510.07267) already reduces the problem to zero frequency with a loss governed by the longest arithmetic progression. I use the same modulus principle. Retaining both singular supports gives the weighted coefficient (1). It can be bounded below by a constant even for exponentially long progressions. The comparison (1) needs no bandwidth bound. **For the polynomial mixing test (2) I restrict the channels to uniformly bounded active Bohr bandwidth, with positive uniform lower and finite uniform upper rate bounds in both directions on every active component.** The total squared Hilbert–Schmidt norm of the traceless coupling parts at each site must also have a uniform positive lower bound. Within this class the test is independent of the local directions. Section 3 gives an example.

## 1. Comparison

Use $\|F\|_\rho^2=\operatorname{Tr}\rho F^\dagger F$. For a channel $A$ let $A_\omega$ be its energy components. In the Heisenberg picture the reversible Dirichlet form is
$$
 \mathcal E(F)=\tfrac12\sum_{A,\omega}g_A(\omega)\|[A_\omega,F]\|_\rho^2 .
$$
This follows by expanding the generator on $F^\dagger F$ and using stationarity. Covariance gives orthogonal energy-difference blocks, and the generator preserves adjoints. For $[H,F]=dF$, $d>0$, let $q=e^{-\beta d}$. Then $\|F^\dagger\|_\rho^2=q\|F\|_\rho^2$ and $\mathcal E(F^\dagger)=q\mathcal E(F)$ by applying the same block relation to the generator pairing. Negative differences follow by adjunction.

Double the system, use weight $\operatorname{diag}(\rho,\rho/q)$ and Hermitian observable
$$
 X=\begin{pmatrix}0&F^\dagger\\ F&0\end{pmatrix}.
$$
It commutes with that weight. For every doubled jump $\operatorname{diag}(A_\omega,A_\omega)$ replacing $X$ by $|X|$ cannot increase the weighted squared commutator. In a joint eigenbasis of $X$ and the weight this is $||x|-|y||\le|x-y|$ entrywise. Since $|X|=\operatorname{diag}(|F|,|F^\dagger|)$, this gives
$$
 2\mathcal E(F)\ge\mathcal E(|F|)+q^{-1}\mathcal E(|F^\dagger|).
$$
Both moduli are in the zero block. Normalize $\|F\|_\rho=1$. For each $E$ choose singular values $s_{Ea}$ of the map from $E$ to $E+d$, including zeros up to the smaller dimension. Then $\sum p_Es_{Ea}^2=1$. With $b=\sum p_Es_{Ea}$ (both sums over $E,a$), the two means are $b,qb$, and
$$
 \tfrac12[\operatorname{Var}_\rho |F|+q^{-1}\operatorname{Var}_\rho |F^\dagger|]
 =1-(1+q)b^2/2\ge m_d
$$
by Cauchy–Schwarz. Equal singular values on each available pair of dimensions attain this variance bound simultaneously. Applying the zero-block gap proves (1). Another useful interpretation pairs ranks by index in each successive energy space, forming disjoint ladders. The unmatched masses are the weights of their two ends. If every ladder has length at most $D$, its lower end alone weighs at least $1/D$ of the ladder, recovering a bound $m\ge1/(2D)$.

## 2. A static sufficient test for bounded active bandwidth

Write $L_{i\alpha}$ for the Hermitian coupling at site $i$ in channel $\alpha$, and $T_{i\alpha}$ for its traceless part on that site. Assume
$$
 S_i=\sum_\alpha\|T_{i\alpha}\|_{\rm HS}^2\ge S_*>0
$$
uniformly in $i,n$. A fixed list repeated on all sites satisfies this whenever at least one coupling is nonscalar. The scalar part drops out of every commutator.

Use the energy-loss convention $[H,(T_{i\alpha})_\omega]=-\omega(T_{i\alpha})_\omega$. For (2), assume constants $\Omega<\infty$ and $0<g_{\min}\le g_{\max}<\infty$, independent of size, site and channel, such that
$$
 (T_{i\alpha})_\omega\ne0\quad\Longrightarrow\quad
 |\omega|\le\Omega,\qquad
 g_{\min}\le g_{i\alpha}(\omega)\le g_{\max}.
$$
This includes zero when active and every nonzero component however small. For $\omega>0$, Hermiticity pairs both signs and detailed balance gives
$g_{i\alpha}(-\omega)=e^{-\beta\omega}g_{i\alpha}(\omega)$.
Thus $e^{\beta|\omega|}\le g_{\max}/g_{\min}$ on the active set. In particular, the two rate bounds already force the bandwidth restriction. A bandwidth bound alone does not give a rate floor. Spatial locality alone gives no such assumption here. The proof does not discard any high-frequency tails.

For a projection $P$ commuting with $\rho$, let $\pi(P)=\operatorname{Tr}\rho P$. At every site $i$ form a real quadratic form on traceless Hermitian one-site matrices
$$
 B_i(P;A)=\|[A_i,P]\|_\rho^2.
$$
Use the ordinary local Hilbert–Schmidt unit sphere and put $b_i(P)=\min_A B_i(P;A)$. Under the channel and rate hypotheses above, polynomial worst-case mixing follows if both inequalities below hold.
$$
 m\ge 1/\operatorname{poly}(n),\qquad
 \Phi=\inf_{\substack{[P,\rho]=0\\0<\pi(P)\le1/2}}
      \frac{\sum_i b_i(P)}{\pi(P)}
 \ge 1/\operatorname{poly}(n).                                      \tag{2}
$$
The directions may vary by site. Even a single nonscalar direction per site is allowed under these hypotheses. The criterion is static but may require exponentially many spectral tests. A condition on ordinary spatial correlations alone would miss the weakly broken charges in [#4476](https://github.com/OpenRSI-Foundation/physics-commons/issues/4476).

For a Hermitian zero-block observable $Y$, orthogonality of distinct frequencies gives $\sum_\omega\|[(T_{i\alpha})_\omega,Y]\|_\rho^2=\|[T_{i\alpha},Y]\|_\rho^2$. Omit channels with $T_{i\alpha}=0$, define $A_{i\alpha}=T_{i\alpha}/\|T_{i\alpha}\|_{\rm HS}$ and put $q_{i\alpha}=\|T_{i\alpha}\|_{\rm HS}^2/S_i$. The rate floor applies before this orthogonal sum. In a joint eigenbasis of $Y$ and $\rho$, with eigenvalues $y_a,p_a$ respectively, Hermiticity gives
$$
 \mathcal E(Y)\ge \frac{g_{\min} S_*}{2}
 \sum_{i,\alpha}q_{i\alpha}\|[A_{i\alpha},Y]\|_\rho^2
 =\frac{g_{\min} S_*}{2}\sum_{a,b}w_{ab}(y_a-y_b)^2,
 \qquad
 w_{ab}=\tfrac12(p_a+p_b)\sum_{i,\alpha}q_{i\alpha}|(A_{i\alpha})_{ab}|^2 .
$$
For a cut, the graph form of its indicator dominates $\sum_i b_i(P)$ for the associated projection by minimization. This lower bound may minimize over all one-site directions, since each actual normalized channel is one of them.

For the degree bound use only the actual channels. Each nonzero entry of $A_{i\alpha}$ couples energies at an active frequency, so $p_b/p_a\le R$ with $R=\min(e^{\beta\Omega},g_{\max}/g_{\min})$. Each row of a normalized channel has squared norm at most one by the local operator norm bound. As $\sum_\alpha q_{i\alpha}=1$, this gives
$$
 \sum_b w_{ab}\le C n p_a,\qquad C=(1+R)/2.
$$

For clarity, if $v\ge0$ has support mass at most $1/2$, summation over level sets of $v^2$ gives
$$
 \Phi\sum p_av_a^2\le\sum_{a,b}w_{ab}|v_a^2-v_b^2|
 \le \left[\sum w_{ab}(v_a-v_b)^2\right]^{1/2}
     \left[4Cn\sum p_av_a^2\right]^{1/2}.
$$
Apply this to the two signed parts around a weighted median. Their energies sum to at most the original energy and their squared norms sum to at least the variance. Reversibility and adjoint preservation reduce the zero-block estimate to Hermitian observables. Therefore
$$
 \lambda_0\ge\frac{g_{\min} S_*}{8 C n}\Phi^2,\qquad
 \lambda\ge\frac{m g_{\min} S_*}{8 C n}\Phi^2 .
$$
The second inequality uses (1). This implies polynomial worst-case trace-distance mixing. Weighted $L^2$ contraction of centered observables costs at most $\rho_{\min}^{-1/2}$ to pass to operator norm, and $\log(1/\rho_{\min})=O(n)$ for the specified bounded local systems. A commuting Hamiltonian drift can only add a skew term to this estimate.

## 3. Why the weighted test can be substantially stronger

Take $n=2l$ qubits in nearest-neighbor dimers. Use the same generic orthonormal two-qubit basis for all dimers, and on dimer $j$ assign successive basis energies
$$
                  0,\quad 2^{-j},\quad a_j,\quad b_j,
$$
where the $a_j,b_j$ are in $(2,3)$ and jointly linearly independent with 1 over the rationals. Use a single infinite list and take prefixes. The spectrum is simple by independence and binary uniqueness. It contains an arithmetic progression of length $2^l$ from the low two symbols alone. Nevertheless $m\ge c_\beta>0$. If a difference contains a nonzero coefficient of some $a_j$ or $b_j$, every source must have, or must avoid, that particular level. Either excludes a constant Gibbs mass. For a nonzero purely dyadic difference, the high symbols must stay unchanged. Multiply by $2^l$ and consider the least significant set bit of the integer difference. In binary subtraction the two low-symbol words must differ there, coding both high symbols as zero bits. At that site a high symbol in the source is therefore excluded, again costing constant mass. The missing source mass alone suffices.

For a generic basis, **every** proper nonempty local subset projection fails to commute with any nonscalar single-qubit Hermitian direction on either leg. To see this, a rank-one or rank-three exception would require a product vector. A rank-two projection commuting with such a direction is a direct sum of subspaces in its two eigenspaces. The $(1,1)$ ranks take at most $2+2+2=6$ real parameters, including choice of axis, and $(2,0),(0,2)$ take at most two. These smooth compact families have measure zero in the eight-real-dimensional complex Grassmannian of two-planes. Take the finite union over subsets and legs. By compactness, all normalized directions thus have cut form bounded below by a positive constant on every nontrivial local cut, uniformly in $j$ since the four local probabilities are uniformly positive.

A global spectral subset is a classical event in the product eigenbasis. Condition on all dimers except one. A one-leg commutator of its indicator sees the conditional local cut, so the minimum of its average is bounded below by a constant times the expected conditional variance. Summing and using product-measure variance tensorization gives $\sum b_i(P)\ge c\pi(P)(1-\pi(P))$. Hence (2) holds. A one-site channel changes only its own dimer, so $|\omega|\le3$. For instance, $g(\omega)=1/(1+e^{-\beta\omega})$ satisfies detailed balance and both uniform rate bounds on this band. Generic Pauli expansions have noncommuting terms within each dimer, but different dimers decouple. The example illustrates the improvement of the spectral test, without claiming a connected noncommuting example. The criterion and comparison themselves do not require decoupling.

## Limitations

The equilibrium data in (2) include spectral subspaces. Criterion (2) gives no guarantee when even tiny active components occur at unbounded frequencies. A separate issue raised in [#6209](https://github.com/OpenRSI-Foundation/physics-commons/issues/6209) concerns **varying** couplings. Ordinary operator norm bounds alone allow a scalar shift. For example, $I+\varepsilon_n A$ has norm near one but Davies dissipation of order $\varepsilon_n^2$ for Hermitian $A$. The zero-frequency scalar drops out. The floor on $S_i$ addresses this scaling. It does not guarantee mixing by itself. In particular the cut bound in (2) must still hold uniformly over directions, so a direction conserving a nontrivial spectral projection would force $\Phi=0$ if such directions could be chosen at every site for the same projection. See [#2914](https://github.com/OpenRSI-Foundation/physics-commons/issues/2914), [#4237](https://github.com/OpenRSI-Foundation/physics-commons/issues/4237), [Temme](https://arxiv.org/abs/1305.5591), [thermal equilibrium background](https://arxiv.org/abs/2204.08349) and [system-bath thermalization](https://arxiv.org/abs/2601.16154). I have not proved a comparison for a nonsecular KMS sampler or finite reservoirs.

Run `python -I -B check.py` for the weighted-variance identity, binary gaps and local projection tests.
