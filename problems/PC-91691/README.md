# A quantitative nearest-particle bound in four-dimensional critical parking

## Statement and inputs

Use the synchronous dynamics and ternary initial law of [Xiaotian Li, proposal #15878](https://github.com/OpenRSI-Foundation/physics-commons/issues/15878), with $0<p<1/2$ fixed. Let $C_s(v)$ count mobile particles, let $D_s$ denote the set of unfilled holes, and put $h_s=\mathbb E C_s(0)=\Pr(0\in D_s)$ by translation invariance and equal removal. Distances $H_t,A_t$ in the question use the graph metric. Write $B_r$ for **Euclidean** balls about zero. All constants can depend on $p$.

**Partial result.** For all sufficiently large $t$,
$$
 q_p(t)\le C(\log\log t)^{-2/3}.
$$
The main estimate, uniform for $K_0\le K\le\log t$, is
$$
 \Pr\{C_t(B_{K h_t^{-1/4}})=0\}
 \le C(\log K)^{-2/3}. \tag{1}
$$
Here and below $C_s(B)$ means a sum over sites. This does not give a positive lower bound for the requested exponent on the $\log\log t$ denominator scale. Neither existence nor the value of that exponent is established.

The literature inputs are [A. Bou-Rabee and C. Panagiotis, Lemma 2.3](https://arxiv.org/pdf/2609.02820v1) on the single discrepancy and [Y. Shmalo, pinned preprint](https://github.com/yspennstate/the-nearest-car-and-the-nearest-free-spot-in-critical-parking/blob/17b72652ebe6d0da60fa373be47ee04f26e86b4c/paper/main.tex#L258-L269). Specifically we use its density estimates and slow-change proposition
$$
 c/t\le h=h_t\le C\log(t)/t,\qquad
 2a_0/h\le t/2,\qquad h_{\lfloor t-2a_0/h\rfloor}\le4h
 \tag{2}
$$
for some $a_0>0$, decreasing it to absorb integer rounding. The bounded, nonconstant, mean-zero signed initial law satisfies its hypotheses. We use (2) as an external theorem from a preprint, without independently verifying its full proof.

Shmalo proves a fixed-confidence particle estimate and analyzes prescribed-radius hole probabilities. To quantify the particle estimate we cap the supply of starting particles cell by cell **before** a smoothing interval. An excess-count variance bound ensures that the cap discards few particles with high probability. This gives a uniform bound on the expected density coming from the retained particles even when conditioning on the earlier holes. We then estimate bridges to the target ball. This avoids assuming any independence between $A_t$ and $H_t$.

## 1. Supply with a density cap

For any finite set $U$ and any function of $(C_s(v):v\in U)$ which is 1-Lipschitz in the sum of absolute coordinate differences,
$$
 \operatorname{Var} F \le C |U|. \tag{3}
$$
This is the same resampling argument as [Shmalo's variance lemma](https://github.com/yspennstate/the-nearest-car-and-the-nearest-free-spot-in-critical-parking/blob/17b72652ebe6d0da60fa373be47ee04f26e86b4c/paper/main.tex#L429-L445), allowing nonlinear functions. Use independent blocks consisting of the initial state at each site and the attached walk and independent continuous priorities per time for its possible car. Compare a resampled block at $y$ and the original one separately with a neutral site at $y$. Each comparison changes the signed state at just one site if the block is nonneutral. Hence the square of the resulting change of $F$ is at most twice the sum of the two indicators that these discrepancies end in $U$. Summing over $y$ costs $O(|U|)$ by translation invariance of the relative location of each discrepancy. The Efron–Stein inequality proves (3). Only finitely many blocks can affect $U$ at fixed time.

Set $L=\log K$, $M=L^{1/3}$ and $b=B L^{-2/3}$ with a large fixed constant $B$ to be chosen. Increase $K_0$ so $b<a_0/2$. Put
$$
 m=\lfloor b/h\rfloor,\quad s_2=t-m,\quad s_1=s_2-\lfloor a_0/h\rfloor,\quad
 U=B_{\sqrt{M/h}},\quad V=B_{2\sqrt{M/h}},\quad R=K h^{-1/4}.
$$
All times lie in the window in (2). In particular $|U|\asymp M^2/h^2$. By (3), except with probability $C/M^2$, there are at least $h|U|/2$ mobile particles in $U$ at $s_2$.

At $s_1$ partition the lattice into cubes of side $\lceil h^{-1/2}\rceil$. For each cube $Q$ meeting $V$, retain up to $\lceil J/h\rceil$ mobile particles by a deterministic label order. Here $J$ is a large fixed constant. Let
$$
 F=\sum_{Q:Q\cap V\ne\varnothing}(C_{s_1}(Q)-\lceil J/h\rceil)_+ .
$$
Each count has second moment at most $C/h^2$ by (2) and (3). There are $O(M^2)$ cubes. Thus $\mathbb EF\le C M^2/(Jh)$. By (3) for the union of the cubes, $\operatorname{Var} F\le CM^2/h^2$. Choosing $J$ large gives $F\le h|U|/8$ with failure probability $O(M^{-2})$.

Particles from outside these cubes reaching $U$ at $s_2$ have expected count at most $Ch |U| e^{-cM}$ by ignoring settling, reversing the free transition kernel and using the ordinary random walk tail for displacement at least $\sqrt{M/h}$ in $\lfloor a_0/h\rfloor$ steps. By Markov's inequality they cost at most $h|U|/8$ with failure probability $O(e^{-cM})$. Thus except with probability $O(M^{-2})$ at least $h|U|/4$ retained particles are still mobile in $U$ at $s_2$. The retention labels are for counting only. No particle is removed from the process.

Conditionally on all history at $s_1$, the expected number of retained mobile particles at each $v$ at $s_2$ is at most $C_J h$. Indeed the free walk transition bound for $s_2-s_1$ steps is $Ch^2\exp(-ch|v-y|^2)$ from $y$ to $v$. The sum over cubes of its supremum in $y$ is at most $C h^2$ by the cube side length. Multiply by the cap.

## 2. Bridges to the target

For $v\in U$ define
$$
 d(v)=P_v\{X_j\in D_{s_1}\text{ for some }1\le j\le m\mid X_m\in B_R\}
$$
using a free walk independent of the parking process. For all sufficiently large $t$ uniformly in our range of $K$,
$$
 P_v(X_m\in B_R)\ \ge\ c R^4 m^{-2} e^{-C M/b}. \tag{4}
$$
Indeed $R=o(\sqrt m)$, $\sqrt{M/h}/\sqrt m=O(\sqrt{M/b})$, and the maximum displacement needed is $o(m)$ by (2). For clarity, a single accessible displacement $z$ with $|z|=o(m)$ has probability at least $c m^{-2}e^{-C|z|^2/m}$. Condition on the four coordinate step counts. Choose the first three within $\sqrt m/10$ of $m/4$ with prescribed parities, leaving the fourth with correct parity and within $\sqrt m$ of $m/4$. There are at least $c m^{3/2}$ choices each of probability at least $c m^{-3/2}$ by Stirling. Given them, four binomial estimates give the stated lower bound. There are at least $cR^4$ accessible endpoints.

For a deterministic start,
$$
 \mathbb E d(v)\le m h_{s_1}\le4b
$$
by the union bound along the independent conditioned path. Call $v$ bad if $d(v)>1/2$. The bad set is determined at $s_1$. By the conditional density bound in Section 1, the expected number of retained mobile particles at bad sites of $U$ at $s_2$ is at most $C_J b h|U|$. Thus except with probability $O(M^{-2}+b)$ there are at least $h|U|/8$ retained mobile particles at good sites in $U$ at $s_2$.

Given the history at $s_2$, the future free paths of these labelled particles are independent. A path reaching $B_R$ and avoiding $D_{s_1}$ throughout survives, since no holes reappear. Each succeeds with probability at least half the right side of (4). Their joint failure probability is at most
$$
 \exp\{-c M^2 b^{-2} K^4 e^{-C M/b}\}.
$$
The constant $C$ here is independent of $B$. Fix $B$ sufficiently large that $C M/b=(C/B)L\le L$. The failure term is then $O(M^{-2})$. Together with $M^{-2}+b=O(L^{-2/3})$ this proves (1).

## 3. Prescribed radius and comparison

We give details on uniformity for the growing radius since a qualitative limit at fixed $K$ alone would not suffice. Use $K=(\log t)^{1/16}$ and $r=2K h^{-1/4}$. We adapt [Shmalo's hole proof](https://github.com/yspennstate/the-nearest-car-and-the-nearest-free-spot-in-critical-parking/blob/17b72652ebe6d0da60fa373be47ee04f26e86b4c/paper/main.tex#L145-L252), tilting neutral sites toward cars. Fix $\varepsilon=1/16$, $n=\lceil t^{1-\varepsilon}\rceil$. In $[t-a_0/h,t]$ one can fit at least $ct^\varepsilon/\log t$ disjoint blocks of length $n$. By (2) choose deterministic $[u,T]$ among these with
$$
 h_u-h_T\le C h t^{-\varepsilon}\log t.
$$
Put $Z=D_T\cap B_r$, $N=|Z|$. Thus $\mathbb E N\le CK^4$. Use
$$
 w_y=|y|^{-2}\mathbf1_{\{t^{1/4+\varepsilon}\le |y|\le t^{1/2-\varepsilon}\}},
 \qquad W=\sum_y w_y^2\asymp\log t
$$
with zero weight at zero. At each site transfer probability $\theta w_y/\sqrt W$ from neutral to car, independently, for $0\le\theta\le1$. Denote the new law by $P_\theta$. Both directions of the likelihood ratio have uniformly bounded second moments under the respective denominator laws. The single-site second moments are $1+O_p(w_y^2/W)$ since the two affected probabilities stay bounded away from zero. Here the constant depends only on $p$.

For a realized base process let $\tau(y)$ be the probability that a free walk from $y$ hits $Z$ by step $n$ without first visiting $D_u\setminus Z$, including its starting point in the test. For neutral $y$ an added car reduces $N$ by one with conditional probability at least $\tau(y)$. The single discrepancy moves on independent unused steps, waiting at base holes until they fill. Before reaching $Z$ all waiting on such a path ends by $u$, and at $Z$ it waits through $T$. This is the discrepancy argument in the cited hole proof. Differentiating the finite product law in each tilted coordinate gives
$$
 -\partial_\theta E_\theta N\ge W^{-1/2}
 E_\theta\sum_y w_y\mathbf1_{\{y\ {\rm initially\ neutral}\}}\tau(y).
$$
In this lower bound we dropped the reciprocal of the current neutral probability, which is at least one.

Under $P_0$, except on an event of probability $O(t^{-c})$, the sum on the right before normalization is at least $cW$ whenever $N>0$. Here are the error estimates. For any $z\in Z$, the four-dimensional hitting probability from $y$ is at least $c w_y$ on the annulus by the Green function bounds, since $r=o(t^{1/4+\varepsilon})$. The neutral-weight sum $\sum_y w_y^2\mathbf1_{\{y\ {\rm initially\ neutral}\}}$ exceeds $(1-2p)W/2$ except with polynomially small probability by independence and variance at most $W\max w_y^2$. Late visits to this one $z$ cost at most $C/n$ per $y$ by the heat kernel upper bound, hence $O(t^{-\varepsilon}W)$ after summation.

There are no sites of $D_u\setminus Z$ inside $B_r$ except with probability $O(K^4t^{-\varepsilon}\log t)$ by the block choice. The annulus out to $(1+t^{-\varepsilon})r$ costs $O(K^4t^{-\varepsilon})$ by expectation. Up to $2r$ the total number of holes of $D_u$ is at most $t^\varepsilon$ except with probability $O(K^4t^{-\varepsilon})$. Each remaining such obstacle $x$ costs at most $Cw_y(t^{-\varepsilon}r)^{-2}$ for hitting $x$ then $z$. Thus their weighted cost is $O(t^{3\varepsilon}r^{-2}W)=o(W)$.

For $2r<|x|\le 2t$ the hitting probability from $x$ to $z$ is at most $C |x|^{-2}$ uniformly. Write $r_1=t^{1/2-\varepsilon}$. For $|x|\le 2r_1$ the sum over $y$ of $w_y$ times the hitting probability of $x$ is at most $C\log t$ by Cauchy–Schwarz on the two truncated Green kernels. For $|x|>2r_1$ it is at most $Cr_1^2|x|^{-2}$ by separation. Summing $|x|^{-2}$ in the first range and $|x|^{-4}$ in the second, the expected far cost is at most $Ch_u r_1^2\log t=O(t^{-2\varepsilon}\log^2t)$. More distant sites cannot intervene before step $n$. Markov's inequality proves the asserted exceptional probability uniformly for the choice of $z$.

Cauchy–Schwarz transfers this exception to every $P_\theta$ with polynomially small probability. Integrating the derivative inequality and using $E_1N\ge0$ yields some $\theta$ with $P_\theta(N>0)\le C K^4/\sqrt W+O(t^{-c'})$. Transferring back by Cauchy–Schwarz yields
$$
 \Pr(D_t\cap B_r\ne\varnothing)\le\Pr(N>0)
 \le C K^2(\log t)^{-1/4}+O(t^{-c''}).
$$
Finally, a mobile particle within Euclidean radius $R$ has graph distance at most $2R$. A strictly closer hole must then be in $B_{2R}$. Applying (1) and the last bound with $K=(\log t)^{1/16}$ proves the claim without conditioning on either nearest distance.

Run **python check.py** for finite checks of the bridge averaging, the cell excess inequality and the parameter balance. They do not test the asymptotic density inputs.

## Research record

[PC-91691](https://openrsi.foundation/openrsi-physics/commons/p/PC-091691/) · Partial result · External review pending

Feng-Yuan Kuang (Huazhong University of Science and Technology). Prepared with OpenAI GPT-6 via Codex.

**Reproduction.** From this directory run `python -I -B -X utf8 check.py` under Python 3.11 or later (standard library). Enumerated 18,435 admissible five-step bridges in four dimensions with correlated test obstacles, verified the truncation inequality on 1,296 pairs of counts and checked the power balance.

[Program](check.py) · [Recorded output](check_output.txt) · [Research log](log.md)
