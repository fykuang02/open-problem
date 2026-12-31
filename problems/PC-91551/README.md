# Gaussian fluctuations of the slowest linewidth for growing dilute excitation sectors

Feng-Yuan Kuang (Huazhong University of Science and Technology)

[PC-91551](https://openrsi.foundation/openrsi-physics/commons/p/PC-091551/) · [Check](check.py) · [Output](check_output.txt) · [Research summary](log.md)

OpenAI Codex assisted with the literature comparison, derivation, drafting and checks. Partial result for independent review.

## Result and dependence

Use the uniform detunings and the amplitude convention of [#15685](https://github.com/OpenRSI-Foundation/physics-commons/issues/15685). For every $0<\kappa<4/17$, if $k\to\infty$ and $k\le N^\kappa$, I obtain
$$
 \sqrt{k}\left(\frac{24N^3\Gamma_{N,k}}{k^3}-1\right)
 \ \Longrightarrow\ {\cal N}(0,24/5).
$$
This is an extension in precision on a smaller range. It depends on the finite deterministic lemmas of [#15903](https://github.com/OpenRSI-Foundation/physics-commons/issues/15903), [fixed proof](https://github.com/sultan11th/physics-commons-research/blob/4d1f0fc2b5dee34e816fac78963a47f2e59a154b/pc-91551/proof.md), still subject to review. I do not independently establish its lower bound at $k=\lfloor\sqrt N\rfloor$. The Richardson construction was already used in the [proposers' proof](https://github.com/DelicateNorman/random-detunings-collective-loss/blob/d17930ef4fe805e09eec9d136c3fa1fa7bf91ab4/proof.md). An unspecified relative error tending to zero in the spacing approximation is insufficient for this fluctuation statement.

## Two separation scales

For a small fixed $\epsilon>0$ set
$$ b=1/2+\kappa/8+2\epsilon,\quad a=1/2-\kappa/8-\epsilon,
 \quad s=N^{-1-b},\quad w=N^{-1-a}. $$
Choose it small enough that
$$
 b+2\kappa<1,\quad 2(b-a)>\kappa/2,\quad 3a+5\kappa/2<2,\quad 0<a<b.
$$
Indeed the first and third tight inequalities at zero slack both reduce to $17\kappa/8<1/2$. With probability tending to one no pair at distance $\le s$ has a third point within $w$ of either member, by the union bound $O(N^3sw)=O(N^{-\epsilon})$. Partition at gaps larger than $s$. Components are singletons and pairs. Every interval of length $1/N$ contains $O(\log N)$ points with high probability by the binomial tail on a fixed mesh and a two-bin covering. Also $d_{(k)}\le D=4k/N^2<s$ with high probability for the ordered internal spacings, by the exponential representation below.

For the off-cluster matrix of absolute inverse spacings divided by $N$ in §3 of #15903 the maximum row sum, enlarged to at least one, is
$\Lambda=O(N^b\log^2 N)$. This follows by using the minimum distance in the first bin and harmonic summation thereafter. **On rows belonging to pairs** one can use $\Lambda_p=O(N^a\log^2 N)$ by the larger exclusion radius. The rectangular restriction to those rows has column sums with the same bound: every retained nonzero entry has distance at least $w$ from the column site, so the same bin argument applies from that site. This distinction also bounds the rectangular operator on $\ell^2$ by $\Lambda_p$.

## Lower estimate at the fluctuation scale

Let $A_k=(N/8)\sum_{i\le k}d_{(i)}^2$. It suffices to consider $\Gamma\le A_k$. Use the simultaneous eigenvector in §§2–3 of #15903, with $b_0=S^-\psi$, $\beta=\|b_0\|=\sqrt{N\Gamma}\le Ck^{3/2}/N$. Then
$$
 \Lambda\beta=o(k^{-1/2}),\qquad (\Lambda_p Ns)^2=o(k^{-1/2}).
$$
Apply Lemma 5 there with cluster size two. It bounds the summed bright weight by $O(k(\Lambda\beta)^2)$. In Lemma 7 the singlet dichotomy uses only one pair row of the charge and its norm, hence uses $\Lambda_p$ in alternative (S). For the summed error of alternative (N), its proof bounds $\|E_a\psi\|$ by $(1+2\Lambda_p)q_1+2(\mathcal K q)_1$ at the first site of each pair, with $\sum q_j^2=k$. The rectangular estimate just proved gives total singlet weight $O(k(Ns\Lambda_p)^2)$ on (N). Assign ties to (S). By the occupation inequality (8) there, at least $K\ge k-o(\sqrt k)$ pairs are of type (S).

For each such pair of gap $d_i$, Lemma 8 uses the small triplet bounds of (S), so its relative error is $O((\Lambda_p Ns)^2+\Lambda\beta+\beta)=o(k^{-1/2})$. Lemma 6(b) with the original $\Lambda$ bounds the sum of squared removed-singlet overlaps by $(1+8\beta\Lambda)\beta^2$. Consequently
$$
 \Gamma\ge (1-o(k^{-1/2}))A_{\min(K,k)} .
$$
The lost squares cost at most $o(\sqrt k)D^2$. Since $\sum_{i\le k}d_{(i)}^2\sim k^3/(3N^4)$ in probability, the lower relative loss is $o_{\mathbb P}(k^{-1/2})$.

## Matching upper estimate

Use exactly the first $k$ pairs with midpoints $m_i$. In the fixed-point equation (18) of #15903 the regular term
$$ R_i(t)=\sum_{j\notin P_i}(m_i+t_i-\omega_j)^{-1}
 -2\sum_{c\ne i}(m_i+t_i-m_c-t_c)^{-1} $$
has size $O(B)$ and Lipschitz constant $O(B^2)$ in sup norm for $B=N^{1+a}\log^2 N$, on $|t_i|\le C B d_i^2$. Indeed $BD=o(1)$ and $D=o(w)$, so the same reciprocal row bound applies and the sum of squares is bounded by its square. For sufficiently large constant $C$, the map $(i_{\rm im}N-R_i(t))(t_i^2-d_i^2/4)/2$, where $i_{\rm im}=\sqrt{-1}$, maps this polydisc into itself and contracts by $O(B^2D^2)$. The coefficient permanent after row normalization has off-diagonal row sums $O(BD)$ and is nonzero by Lemma 11 there. Thus Lemma 10 supplies an eigenvalue with these roots. As $R_i(0)$ is real, replacing it by $R_i(t)$ and retaining the quadratic term costs $O(B^3D^2 d_i^2)$ in each imaginary part. The relative error $O(B^3D^2/N)=o(k^{-1/2})$ by the third strict inequality. Together the bounds give $\Gamma/A_k=1+o_{\mathbb P}(k^{-1/2})$.

## Random spacing fluctuations

Uniform spacings have the law of $N+1$ independent unit exponentials divided by their sum $S$ (constant density on the simplex after changing variables). For the $N-1$ internal exponentials the ordered values are $\sum_{j\le i}E_j/(N-j)$ with independent unit exponentials $E_j$, by successive exponential races. No independence from $S$ is needed. Uniformly for $i\le k$,
$$ d_{(i)}=N^{-2}T_i(1+O_{\mathbb P}(N^{-1/2}+k/N)),\qquad T_i=\sum_{j\le i}E_j. $$
The multiplicative error is negligible here. Put $U_i=T_i-i$. In $\sum T_i^2$ the squared deviations have mean sum $O(k^2)$, and $\sum i^2=k^3/3+O(k^2)$. The linear term is
$$
 2\sum_{i=1}^k i U_i=\sum_{j=1}^k [k(k+1)-(j-1)j](E_j-1).
$$
Its variance divided by $k^5$ tends to $\int_0^1(1-x^2)^2dx=8/15$. The maximum coefficient is $O(k^2)$, so Lyapunov's condition holds by the finite third absolute moment. This proves both the spacing equivalent used above and the displayed Gaussian limit after multiplication by three.

## Running the archived check

From this directory run `python -B -X utf8 check.py` with Python 3. Compare standard output with [check_output.txt](check_output.txt).

## Scope relative to other work

The leading asymptotics in [#15903](https://github.com/OpenRSI-Foundation/physics-commons/issues/15903) have been accepted. The new assertion is a distributional limit for fluctuations in a more restricted growing sector.
