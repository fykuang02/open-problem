# PC-1547 · Testing the metastate relation by resampling a window from its shell

**Partial result.** I give a quantitative reduction of the zero-overlap ensemble to two independent Gibbs fills of a window, coupled only through their boundary data and the shared disorder. The shell comparison of Section 2 gives a sufficient moment test for the exponent identity. The separate zero-discrepancy result of Section 3 implies only the nondecaying case when $q_{\rm EA}>0$. In particular positive discrepancy is already forced by decay of $C_\rho$ whether the exponents agree or disagree. No general equality in the spin glass phase follows here.

[Read](https://arxiv.org/pdf/1407.4136) studies correlations in the metastate-averaged state. The proposed comparison to the replicon appears explicitly in [Ruiz-Lorenzo, §3](https://arxiv.org/pdf/2006.12930). In the [numerical metastate construction](https://arxiv.org/pdf/1704.01390), averaging over the outer couplings precedes the large-window limit. This differs from taking two replicas of one sample and conditioning on the **global** overlap. I retain the distinction. The window argument is related to [Read's information bounds](https://arxiv.org/pdf/2108.11849) and uses the finite-change covariance of metastates as in [Read's structural analysis](https://arxiv.org/pdf/2406.13071). The quantity controlled below is the cost of discarding an exact overlap constraint locally.

## 1. Releasing the constraint inside a window

Use periodic nearest-neighbor Ising cubes, iid bonds of finite second moment, zero field, fixed $0<\beta<\infty$, $D\ge2$ and $L$ even. Let $P_L$ be the law of bonds $J$ and a pair $(\sigma,\tau)$ of independent thermal replicas. Set $q=L^{-D}\sum_x\sigma_x\tau_x$. Use either of these joint laws $B_L$:

* condition on $q=0$ in each sample, then average over $J$,
* condition the whole joint law on $q=0$ (pooled convention).

The same bounds hold for weights $w(q)$ with $0\le w\le1$ and $w(0)=1$, renormalized in the corresponding order. Define $d_L=D_{\rm KL}(B_L\Vert P_L)$. For exact constraints this is respectively the mean of $-\log P_{L,J}(q=0)$ or $-\log P_L(q=0)$. Then
$$
 d_L\le C L^{D-1}. \tag{1}
$$
To see this, flip spins in the second replica along a lexicographic sweep until the pair reaches zero overlap. The unnormalized overlap takes steps of two and ends at its negative. The hitting time and output determine the input. Every prefix cuts at most three bond layers in each direction, since the partial lines in that direction have at most two consecutive lengths, with the wrap as an additional cut. The expected maximum layer sum of absolute couplings over the $DL$ layers is bounded by
$L^{D-1}\mathbb E|J|+\sqrt{DL^D\operatorname{Var}|J|}$.
This follows by the Euclidean norm bound on the maximum centered fluctuation. The log cost is at most $2\beta$ times the sum on the cut plus $\log(1+L^D)$ from the sweep index. This proves (1), also by Jensen for pooling. For soft weights the log numerator is nonpositive and the normalizer at least the exact-bin probability.

Let $V$ be a cube of side $W$ with $W+1\le L/2$. Data $H$ comprise all bonds incident to $V$ including internal bonds, and both replicas' spins on the exterior nearest-neighbor shell. Write $K_H$ for the product of the two separate Gibbs prescriptions inside $V$ with these data. Then
$$
 \mathbb E_{B_L}\,D_{\rm KL}
 \big(B_L((\sigma,\tau)_V\mid H)\Vert K_H\big)
 \le C_D ((W+1)/L)^D d_L. \tag{2}
$$
Indeed pack $\lfloor L/(W+1)\rfloor^D$ translates separated by one unused layer. Given all bonds and all unused spins, the reference law factors over the cubes and replicas. The conditional relative entropy to that product dominates the sum for the single-cube marginals by the chain rule. Conditioning down to the shell and incident bonds decreases each term by convexity. Translation invariance gives (2). One may add to $H$ any finite exterior observations within a cube of side $R$ containing the shell by using packing scale $R+1$ instead. One cannot directly condition on **all** other spins in (2).

For $X=(W^{-D}\sum_{x\in V}\sigma_x\tau_x)^2$, define a scalar shell prediction $Y(H)=K_H X$. It is computable with zero global constraint, since
$$
 Y(H)=W^{-2D}\sum_{x,y\in V}
 \langle\sigma_x\sigma_y\rangle_{H_1}
 \langle\tau_x\tau_y\rangle_{H_2}.
$$
The square root of the mean obeys
$$
 \left|\sqrt{\mathbb E_{B_L} X}-\sqrt{\mathbb E_{B_L}Y}\right|
 \le \sqrt{C_D ((W+1)/L)^D d_L}. \tag{3}
$$
Apply the triangle inequality to $\sqrt X$ times the square roots of the two joint densities sharing the law of $H$. Their squared Hellinger distance without the factor $1/2$ is at most the relative entropy. In particular if the target mean is of order $W^{-\theta}$, releasing the constraint preserves its leading term along $L/W^{D+\theta}\to\infty$. This is a bound on the error of **refilling the window**. It does not estimate the size dependence of the shell law. For pooled bins of at least inverse-polynomial probability, $d_L=O(\log L)$ gives a much weaker required separation.

## 2. Two infinite-volume shell laws

Take any subsequential local weak limit $B$ of $B_L$. Under either convention its bond marginal is iid with the original law. For pooling this follows by applying the same entropy packing argument to fixed disjoint bond sets relative to the iid bond marginal. Tightness follows as well. For all fixed windows (2), including its finite exterior extension, forces the conditional product Gibbs rule in the limit. Indeed test the kernel with bounded continuous finite exterior functions and pass to the limit by continuity of the local specifications. A monotone class argument gives the full exterior rule. Thus the hard zero constraint and the soft weights specified above leave a joint Gibbs state in the local limit. This reasoning makes no claim about whether a sample drawn from this limit has global overlap zero.

Let $A$ be the joint law with the same disorder and conditionally independent replicas drawn from $\rho_J=\int\Gamma\,\kappa_J(d\Gamma)$, for a stationary metastate. This also has the conditional product rule. If $u_A(W),u_B(W)$ are the means of $X$, they are respectively the means of the *same* prediction $Y$ with two different shell laws. Write
$$
 \alpha=D-\zeta,\qquad \theta=\theta(0).
$$
Assume the spatial correlations in the question have eventually positive power tails $|x|^{-\alpha+o(1)}$ and $|x|^{-\theta+o(1)}$ uniformly in direction, with $0\le\alpha,\theta<D$. It suffices instead to assume comparable annular scaling without leading cancellations. Then
$$
 u_A(W)=W^{-\alpha+o(1)},\qquad u_B(W)=W^{-\theta+o(1)}. \tag{4}
$$
Indeed the four-point function of $A$ is exactly $\mathbb E_J[\rho_J(\sigma_0\sigma_x)^2]$. Sum the translation-invariant correlations with weights $W^{-D}\prod_i(1-|x_i|/W)_+$ and use an annulus inside radius $W/2$ for the lower bound. Fixed separations, even with negative signs, contribute only $O(W^{-D})$. The thermodynamic limit at fixed window comes first.

**First criterion.** Denote by $\mu_A,\mu_B$ the two probability distributions of the single number $Y$ at scale $W$. They are mutually absolutely continuous, since at each fixed disorder every finite shell configuration has positive probability under either finite-temperature Gibbs rule. For any $p>1$,
$$
 \int (d\mu_B/d\mu_A)^p\,d\mu_A
 \ge u_B^p/u_A^{p-1}
 =W^{(p-1)\alpha-p\theta+o(1)}. \tag{5}
$$
This follows from Hölder and $0\le Y\le1$. The reversed inequality with $A,B$ interchanged holds in the other direction. Thus if the two ratios have subpower moments in both directions for arbitrarily large fixed orders, Read's relation follows. More quantitatively, in the direction $B$ relative to $A$, if the logarithmic growth exponent of the moment is at most $\eta_p$, then
$\theta\ge(1-1/p)\alpha-\eta_p/p$. This concerns the distribution of the **scalar** refill prediction. The full shell laws may be highly distinguishable. It requires neither independent pure-state labels in the zero sector nor any identity for their full distributions.

There is also a necessary tail event if $\theta<\alpha$. For each $0<\delta<\alpha-\theta$ let $F_W$ be where $d\mu_B/d\mu_A>W^{\alpha-\theta-\delta}$. Its $\mu_A$ probability is at most $W^{-\alpha+\theta+\delta}$, but it must carry $1-o(1)$ of the $Y$-weighted $\mu_B$ mean, by bounding the complementary integral by $W^{\alpha-\theta-\delta}u_A$. The reverse case exchanges the labels. These tests need no ratio of pointwise signed four-point functions.

## 3. A one-bond diagnostic for nondecay

Here is a separate diagnostic that makes no moment assumption on likelihood ratios. Use the symmetric bimodal or Gaussian couplings and a metastate covariant under finite bond changes, such as a periodic Aizenman–Wehr limit. For each of $A,B$ sample the two replicas and condition on all disorder and the joint spin tail. The resulting state is a product of two random single-copy Gibbs states. Indeed the conditional rule outside growing boxes factors, and the reverse martingale theorem gives the assertion on each finite cylinder. Let $\Gamma_A,\Gamma_B$ be the first factors sampled independently conditional on $J$ from the respective laws. The two marginal factor laws within each experiment agree by exchange symmetry. With $S_b=\sigma_i\sigma_j$ on bond $b=ij$, put
$$
 V_*=\max_{1\le i\le D}
 \mathbb E|\Gamma_A(S_{0,e_i})-\Gamma_B(S_{0,e_i})|^2.
$$
This is a limit of mean square differences of single-bond predictions from distant boundaries. Then
$$
 V_*=0\quad\Longrightarrow\quad C_4(x\mid0)=C_\rho(x)
 \quad\text{for every fixed }x. \tag{6}
$$
The condition is very restrictive. Distinct states at positive density of bonds are discussed in [Arguin et al., Definition 1.1](https://arxiv.org/pdf/1403.1208). Here the states come from *different* sampling procedures, one conditioned on an exact overlap. Mere equality of unconditional bond means is insufficient.

**Finite-change argument.** For a finite set of bonds $F$ reverse their signs to give $J^F$, and set
$$
 g_F(\sigma)=e^{-2\beta\sum_{b\in F}J_b S_b},\qquad
 T_F\Gamma=\Gamma(g_F\,\cdot)/\Gamma(g_F).
$$
The law of $(J^F,T_F\Gamma_B)$ is absolutely continuous with respect to the law of $(J,\Gamma_B)$. To prove this, first push the finite law $B_L$ to the reversed disorder while weighting it by $g_F(\sigma)g_F(\tau)$, without normalizing. The resulting density relative to $B_L$ is bounded above by $e^{4\beta\sum_{b\in F}|J_b|}$. The Gibbs weights cancel, leaving a ratio of partition functions bounded by this factor, since the conditioning or smoothing depends only on the spins. The bond law is invariant. This passes to the limit on bounded coupling sets by continuous tests with cutoffs. Passing to conditional tail states of the weighted law sends each factor to its tilt and weights the product by the two normalizers. This last statement follows by conditioning the local weight on disorder and the tail. The density after reversal depends only on disorder in finite volume. In the weak limit some information may pass to spin tails. We must still justify comparing the two conditional kernels.

The weighted and reversed law and $B$ both have the same local Gibbs prescriptions at the new disorder. The weight tilts the two factors exactly by the changed interactions. For any two such laws with one dominated by the other, their density ratio is measurable with respect to disorder and the exterior of every finite box: the within-box conditional factors cancel. Reverse martingale convergence gives measurability with respect to disorder and the joint tail (the intersection of these exterior sigma fields with disorder included). Thus the conditional kernels there agree. Removing the strictly positive normalizers gives the asserted absolute continuity for the factor law. For unit signs the density bound after removing them is at most $e^{8\beta |F|}$. The same conclusion holds for $A$ by finite-change covariance of the metastate: each of the two Gibbs states drawn before sampling spins is tilted separately, with its normalizer between $e^{-2\beta\sum |J_b|}$ and $e^{2\beta\sum |J_b|}$. The preceding comparison of weighted and reversed laws therefore applies as well. For Gaussian bonds the localization to bounded sets is removed by exhaustion.

Consequently the joining of the two independent conditional factor laws after simultaneous tilt is absolutely continuous relative to the original joining, since both transformed bond marginals are again iid. If $V_*=0$, stationarity gives equality of all one-bond expectations simultaneously after every finite sign tilt. Add the bonds of $F$ one at a time. At each step the normalizer ratio for adding bond $b$ after set $E$ is
$$
 \cosh(2\beta J_b)-\sinh(2\beta J_b)\,(T_E\Gamma)(S_b).
$$
It agrees for the two factors. Hence $\Gamma_A(g_F)=\Gamma_B(g_F)$ for every $F$. For any path $P$ from $0$ to $x$ with distinct edges, expand
$$
 \sigma_0\sigma_x=\prod_{b\in P}
 \frac{\cosh(2\beta J_b)-g_{\{b\}}}{\sinh(2\beta J_b)} .
$$
No bond is zero almost surely. The resulting path correlations thus agree for independent conditional draws. They are then deterministic given $J$ in both experiments, by independence and equality. Multiplying the two conditional tail factors in each law proves (6).

**Scope under positive Edwards–Anderson order.** As pointed out in the [review of #8801](https://github.com/OpenRSI-Foundation/physics-commons/issues/8801), the determinism obtained above forces nondecay. In experiment $A$, write $\Gamma$ for a tail-conditioned single-replica factor, $m_i=\Gamma(\sigma_i)$ and $q_{\rm EA}=\mathbb E m_0^2$. These factors are pure almost surely by tail decomposition of the single-copy Gibbs laws (the product conditional factors above coincide with single-copy tail conditioning). In particular
$$
 C_\rho(x)=\mathbb E[\Gamma(\sigma_0\sigma_x)^2]
          =\mathbb E[m_0^2m_x^2]+o(1)
 \quad (|x|\to\infty)
$$
when $V_*=0$. For the last step, conditioning $\sigma_0$ in each pure state on the spins exterior to a growing cube converges in mean to $m_0$ by reverse martingale convergence and tail triviality. The resulting error bounds the covariance with every unit-bounded exterior spin, and bounded convergence removes the conditioning on the state. For cubes $\Lambda$ exhausting space, stationarity and the mean ergodic theorem now give
$$
 \lim_{\Lambda}\frac1{|\Lambda|}\sum_{x\in\Lambda} C_\rho(x)
 =\mathbb E[(\mathbb E[m_0^2\mid\mathcal I])^2]\ge q_{\rm EA}^2,
$$
where $\mathcal I$ is the invariant sigma field for the joint disorder and state law. No ergodicity is required. For $q_{\rm EA}>0$, within the assumed power laws this leaves only $\zeta=D,\ \theta(0)=0$ by (6). Thus $V_*>0$ follows whenever $C_\rho$ decays, regardless of the proposed exponent relation. In the decaying regime the separate moment test (5) is the relevant comparison.

For unit signs, this gives an explicit, though rapidly deteriorating, stability estimate for paths of length $r\ge1$:
$$
 |C_4(x\mid0)-C_\rho(x)|
 \le 2r\sinh(2\beta)
 \left[e^{10\beta}\frac{1+\cosh(2\beta)}{\sinh(2\beta)}\right]^r
 \sqrt{V_*}.
$$
Indeed, after $k$ flips, the conditional joining density is at most $e^{16\beta k}$, so an expected absolute bond discrepancy is at most $e^{8\beta k}\sqrt{V_*}$. Telescope the product of at most $r$ normalizer ratios bounded by $e^{2\beta}$ each and sum the absolute coefficients of the path expansion. The factor two bounds the change of a product of the two replica expectations from two independently sampled pairs conditional on disorder.

Neither a positive $V_*$ nor a large moment in (5) by itself disproves exponent equality. The open step is to control what part of the two shell distributions actually carries their small second moments in the ordered phase.

## Verification

[Code](check.py) and [output](check_output.txt) test entropy packing, the refill estimate, tilt factorization and path inversion by finite enumeration. No thermodynamic exponent is extracted.

## Reproducing the local checks

Run the following command in this directory with python 3.14.0, numpy 2.4.3. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
