# The leading trace norm of stationary coherence in the closed column

Feng-Yuan Kuang (Huazhong University of Science and Technology)

[PC-90358](https://openrsi.foundation/openrsi-physics/commons/p/PC-090358/) · Research extension · Pending independent review

## Scope and input

The occupation question was resolved by Zhang and Cui [#3405](https://github.com/OpenRSI-Foundation/physics-commons/issues/3405), following their tilt construction [#3319](https://github.com/OpenRSI-Foundation/physics-commons/issues/3319). I study an additional quantum observable in the same one-pass model adapted from [Trewhela](https://arxiv.org/abs/2606.20921). The argument takes specific estimates in their [fixed proof](https://github.com/DelicateNorman/pc-90358-column/blob/08cb93ed1b7e24a2b578690b462d345dc6ada111/submission/proof.md) as inputs. It does not independently certify those estimates. Their trace norm bound is sharp even if one optimizes over the entire diagonal simplex. This says nothing about sharpness after measuring occupations.

## Claim

Use the card's fixed interior parameters, even $N$, $m/N\to\alpha\in(0,1)$, $p=1-e^{-\lambda/N}$. Write $\rho_a$ for the stationary state before matching $a\in\{0,1\}$ and $\Delta$ for full occupation pinching. With $t=\cot\theta$, let $z_\infty^a,K$ be the two-periodic bulk solution and tilt of (3)–(4) in #3405. Choose $q$ so that
$$
 b(u)=(1+e^{\lambda K u-q})^{-1},\qquad \int_0^1 b(u)\,du=\alpha.
$$
Define
$$
 V_a=t^2\sum_{i=0}^1\sum_{r\ge1}|(z_\infty^a)_{i,i+r}|^2
                \int_0^1 b(u)(1-b(u))\,du .
$$
Then, in **trace norm** (halve for trace distance),
$$
 \lim\sqrt N\inf_{D\text{ diagonal state}}\|\rho_a-D\|_1
 =\lim\sqrt N\|\rho_a-\Delta\rho_a\|_1
 =\lambda\sqrt{2V_a/\pi}>0 .
$$
In particular, no choice of a refined classical tilt can remove this leading quantum error.

For clarity the bulk recurrence is $z_\infty^{1-a}=d^2G_a(Q_a z_\infty^a+E_a)$. Here $G_1$ gives the card's phase on matrix entries, $G_0=I$, $E_a$ is $i$ on upper entries of matching bonds and zero elsewhere, and $Q_a$ conjugates those entries as complex numbers and acts by exchange-block unitaries on the other rectangles. Also $K$ averages $\csc^2\theta-2t^2\operatorname{Im}(z_\infty^a)_{a,a+1}$ over $a$. If one array vanished, the next would be nonzero on matching bonds. These lie between distinct blocks in the subsequent matching, so their image under the block unitaries could not cancel the next internal source. This proves strict positivity.

## Extracting the first-order term

Suppress $a$. Write $\Pi\propto\exp(p\sum h_jn_j)$ on the sector with the finite coefficients from (3). Write $B_{ij}=t z_{ij} a_i^\dagger a_j+\mathrm{h.c.}$ for $i<j$ using Jordan–Wigner fermions, $B=\sum B_{ij}$ and $H=B/\sqrt N$. The cited estimates (5) and the finite-history argument preceding them give $h_j=-Kj+O(1)$, $|z_{ij}|\le C\eta^{j-i}$ for $\eta<1$, and convergence to the bulk coefficients at fixed separation away from the boundaries. For
$$
 R=\sum_{\mathcal F}\prod_{[i,j]\in\mathcal F}pB_{ij},\quad
 S=\sqrt\Pi R\sqrt\Pi,\quad F=\rho S^{-1},\quad f=\Delta F,
$$
the sum is over site-disjoint interval families including the empty family. Put $\|A\|_\Pi=\|A\sqrt\Pi\|_2$ with Hilbert–Schmidt norm on the right. We use (6)–(7), (16) and §9 of #3405, specifically
$$
 0<S\le C\Pi,\qquad \|F-f\|_\Pi=O(\sqrt N p^2),\qquad
 \|f-I\|_\Pi=O(N^{-1/2}).
$$
For a fixed input configuration, nonzero outputs of different families are orthogonal. The set of changed endpoints specifies the family by pairing consecutive entries in sorted order. Consequently
$$
 \|R-I-pB\|_\Pi^2\le\sum_{k\ge2}(CNp^2)^k/k!=O(N^{-2}),\qquad
 \|R-I\|_\Pi=O(N^{-1/2}).
$$
Here the sum of squared one-edge norms is $O(N)$. The product $(F-f)S$ costs $O(\sqrt N p^2)$ in trace norm by Hilbert–Schmidt Cauchy–Schwarz. Also
$\|(f-I)(S-\Pi)\|_1\le\|f-I\|_\Pi\|R-I\|_\Pi$.
Discard the diagonal $f\Pi$ by applying $I-\Delta$, of induced trace norm at most two. This gives
$$
 \rho-\Delta\rho=p\sqrt N\,\sqrt\Pi H\sqrt\Pi + O_1(N^{-1}).
$$
The subscript denotes trace norm. Moving $\sqrt\Pi$ past $H$ costs $O(N^{-1})$ in Hilbert–Schmidt norm. Indeed a hop of range $r$ changes the square root weight by a relative $O(p(r+1))$ uniformly since $Np$ is bounded. Sum the squares using exponential decay and the distinct endpoints. Thus $\sqrt\Pi H\sqrt\Pi$ may be replaced by $\Pi H$ or $H\Pi$ with $O_1(N^{-1})$ error.

## A configuration-wise Gaussian limit

Let $\mu_x$ be the spectral law of $H$ in occupation vector $x$. In a diagonal matrix element of $B^j$, connect sites by the $j$ selected hopping edges, retaining repetitions. Every nonzero word has even endpoint degrees. Each connected component uses at least two edges and costs $O_j(N)$ in the sum of absolute weights. To see this, root a spanning tree, sum its edge lengths using exponential decay, and bound remaining factors by their maxima. There are finitely many patterns at each $j$.

Odd normalized moments are therefore uniformly $O_j(N^{-1/2})$. For $j=2k$, only $k$ disjoint pairs of equal edges survive at leading order. Even fermion bilinears on disjoint endpoint sets commute, including when parity strings cross. Squaring an edge gives $|t z_{ij}|^2$ times the indicator of unequal occupations. Allowing collisions in the resulting product adds $O_k(N^{k-1})$ before normalization by the same connected-component bound. Thus
$$
 \int s^{2k}\,d\mu_x(s)=(2k-1)!!\,v(x)^k+O_k(N^{-1}),\qquad
 v(x)=N^{-1}\sum_{i<j}|t z_{ij}|^2{\bf1}_{x_i\ne x_j}.
$$

Under $\Pi$, $v(x)\to V_a$ in probability. Indeed this measure is a product of Bernoulli laws of log odds $p h_j+q_N$ conditioned on its expected count $m$, with $q_N\to q$ by the Riemann sum and strict monotonicity. Parameters stay in a compact subinterval of $(0,1)$. Probabilities on at most four specified sites agree with the corresponding product probabilities up to uniform $o(1)$. For the latter statement, remove those sites and use Fourier inversion for the count at bounded distance from its mean. On frequencies $|s|\le N^{-2/5}$ the centered log characteristic function equals $-\operatorname{Var}(\mathrm{count})s^2/2+O(N|s|^3)$, and up to $\pi$ the modulus is bounded by $e^{-cNs^2}$. The local probability ratio to the original count tends to one. Overlapping edge pairs contribute $O(1/N)$ to the variance of $v$, disjoint pairs $o(1)$. The mean follows by fixing a range cutoff, taking the bulk Riemann sum and then removing the cutoff. The factor two in the unequal-occupation probability cancels the two-site period average.

Gaussian moment determinacy now gives weak convergence in probability of $\mu_x$ to $N(0,V_a)$, by taking almost surely convergent subsubsequences of all moments. The second moments are uniformly bounded and the limit has no atom at zero. Hence
$$
 \operatorname{tr}\Pi|H|\longrightarrow\sqrt{2V_a/\pi},\qquad
 T_{xx}\longrightarrow0\ \text{in probability},\qquad T=\operatorname{sgn}H .
$$

## Optimizing over diagonal approximants

Splitting $H$ into positive and negative parts bounds $\|\sqrt\Pi H\sqrt\Pi\|_1$ from above by $\operatorname{tr}\Pi|H|$. For the converse, let $P$ retain configurations with $|T_{xx}|\le\varepsilon$. The witness $W=PTP-\Delta(PTP)$ has zero diagonal and norm at most $1+\varepsilon$. Then
$$
 \operatorname{tr}W\Pi H=\operatorname{tr}\Pi|H|+o(1).
$$
Indeed $\Delta H=0$. Write $T-PTP=T(I-P)+(I-P)TP$. The first term paired against $\Pi H$ costs at most $\sqrt{\operatorname{tr}(I-P)\Pi}\,\|H\|_\Pi$. For the second replace $\Pi H$ by $H\Pi$ and use the same bound by cyclicity. Both costs tend to zero. Pair $W$ against $\rho-D$ for any diagonal state, multiply by $\sqrt N$, use $Np\to\lambda$ and send $\varepsilon$ to zero. This proves the claim.

## Diagnostic scope

The NumPy test uses a synthetic complex exponentially decaying two-periodic hopping matrix. It checks parity signs and conditional second moments, then compares the many-particle characteristic function computed by exterior powers against a direct lift and its limiting Gaussian value. It does not simulate stationarity or test the imported channel estimates.

## Reproduction and disclosure

Run `python -B check.py` in this directory. See [diagnostics](check_output.txt) and [research record](log.md). Developed with OpenAI Codex assistance in research, derivation, tests and writing. The earlier contributions' ratings do not apply to this note.
