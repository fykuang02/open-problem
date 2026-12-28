# Exclusion of the full ground-state peak and a diffuse diffraction bound

Partial results for [PC-90249](https://github.com/OpenRSI-Foundation/physics-commons/issues/2461). Feng-Yuan Kuang (Huazhong University of Science and Technology), with AI assistance.

## Statements at fixed temperature

Set $\rho=(\sqrt2-1)/2$. A binary chain pays one per overlapping run of five zeros and $r^{-3/2}$ per occupied pair at distance $r$ if $\|r\rho\|\ge\rho$, where the norm is distance to an integer. Use any shift-invariant Gibbs law for these interactions at inverse temperature $b$. Write
$$
 A_N=N^{-1}\sum_{j=0}^{N-1}X_j e^{-2\pi i j\rho},\qquad
 I_N=\mathbb E|A_N|^2,\qquad a_*=\sin(\pi\rho)/\pi.
$$
The positive diffraction measure $S$ on the unit circle in frequency coordinates has Fourier coefficients $\mathbb E X_0X_j$. In particular $B=\lim I_N=S(\{\rho\})$ by dominated convergence.

There are positive constants independent of the law such that for all sufficiently large finite $b$ and all $N\ge2$,
$$
 I_N\le a_*^2-c b^{-4/3}+C\frac{\log(2N)}{N},\qquad
 S(d\theta)\ \ge\ c b^{-2/3}|1-e^{2\pi i\theta}|^2\,d\theta .
 \tag{1}
$$
The second inequality holds also for the centered measure. Its coefficient has the scale of a local conditional exchange variance, for which we prove matching bounds below. The total diffuse mass elsewhere could be larger. In particular $B$ is strictly below the ground-state value by at least $c b^{-4/3}$. These estimates allow both a positive reduced atom and no atom at all. The existence question stays open.

**Inputs and relation to earlier work.** I use Zhang and Cui's [accepted contribution #2583](https://github.com/OpenRSI-Foundation/physics-commons/issues/2583), specifically [their proof, Sections 1, 2 and 4, equations (1) and (5)](https://github.com/DelicateNorman/pc-90249/blob/390aefa37ed97067f70b4606536f51cc8d474388/submission/proof.md). For $a_N=N^{-1}\sum_{0\le j<N}X_j$ on the same window, entropy rate $h$ in nats and energy per site $E$ counting each term once, these give
$$
 h\asymp b^{-2/3},\qquad E\asymp b^{-5/3},\qquad
 \mathbb E|a_N-\rho|\le C(E+\log(2N)/N).
 \tag{2}
$$
Their convergence of $I_N$ to $a_*^2$ takes $b$ to infinity and bounds $N$ in terms of $b$. Here we use (2) to control an intensity loss and an absolutely continuous component even after sending $N$ to infinity first. [#2863](https://github.com/OpenRSI-Foundation/physics-commons/issues/2863) concerns a different, higher-dimensional problem.

For context, [van Enter, Koivusalo and Miekisz](https://arxiv.org/abs/1906.12103) construct Sturmian ground states via forbidden patterns. [Baake and Sing](https://arxiv.org/abs/math-ph/0405064) analyze lattice-gas diffraction under conditions on temperature and interactions. In (1) we do not use summability of the Gibbs correlations or infer the absence of a singular continuous part.

We also use the elementary rotation facts from the same proof. For a nonzero integer $k$, $\|k\rho\|\ge c_0/|k|$. Any $k$ consecutive phases have largest gap $\le D/k$ for $k>0$, and interval counts differ from length times $k$ by $O(\log(2k))$. All constants below may depend on this fixed rotation. A word without any internal violation, trimmed by four sites at both ends, agrees there with a coding $X_j=\mathbf1_{[0,\rho)}(z_j)$, $z_j=\{u+j\rho\}$. Indeed the occupied phases fit in a short arc by pair compatibility and $3\rho<1$. An extra coding hit between successive actual hits would require at least eight steps between them, whereas there are at most five. Trimming ensures flanking hits for every vacancy.

## 1. An entropy cost for attaining the peak

Choose $Y$ from $N$ equally spaced angles so that $\operatorname{Re}(e^{-iY}A_N)$ approximates $|A_N|$ to within $C/N^2$. Break ties deterministically. Set
$$
 d=\cos(\pi\rho),\quad f_j=\cos(2\pi j\rho+Y)-d,\qquad
 L=N^{-1}\sum_{j=0}^{N-1}((f_j)_+-X_j f_j)\ge0 .
$$
The rotation estimate applied by integration over level sets gives, pointwise and uniformly in $Y$,
$$
 |A_N|=a_*+d(a_N-\rho)-L+O(\log(2N)/N).
 \tag{3}
$$
Here the integral of the positive part is $a_*-d\rho$. For $t\ge1$, the average of $\exp(-t|f_j|)$ is at most $C_0/t+C\log(2N)/N$. Its integral has this bound without the last term because the cosine crosses the level $d$ at two simple zeros of the difference. All superlevel sets are unions of a bounded number of intervals.

Let $p_j=\Pr(X_j=1\mid Y)$. By entropy subadditivity and the binary variational formula with binary entropy $H_2$,
$$
 Nh\le H(X_0,\ldots,X_{N-1})\le\log N+\sum_j\mathbb E H_2(p_j),\quad
 H_2(p_j)+t p_j f_j\le\log(1+e^{t f_j})\le t(f_j)_++e^{-t|f_j|}.
$$
Consequently $\mathbb E L\ge h/t-C_0/t^2-C\log(2N)/N$. Increasing $C_0$ if needed and taking $t=2C_0/h$ proves a lower bound of order $h^2$ up to window error. Multiply the deficit in (3) by $a_*+|A_N|\in[a_*,2]$ before averaging. Since $L\ge0$, (2) gives
$$
 a_*^2-I_N\ \ge\ c h^2-C E-C\log(2N)/N.
$$
This yields the first part of (1) since $E=o(h^2)$. Quantizing the angle costs only $\log N$ in entropy and avoids a choice of infinite-volume phase.

## 2. Bonds where exchanging the particle is thermally accessible

Take $m=\lfloor\eta b^{2/3}\rfloor$ with a fixed small $\eta>0$, and $b$ large enough that $m\ge10$. Let $\mathcal G_i$ contain all sites outside the bond $\{i,i+1\}$ and the sum of the two occupations. Write $p_i=\mathbb E(X_i\mid\mathcal G_i)$, now unrelated to the finite-window probabilities. The event $F_i$ requires sum one and **both** orientations to have zero internal cost on $J_i=[i-m,i+1+m]$. It is $\mathcal G_i$-measurable. We claim
$$
 c/m\ \le\ v:=\mathbb E[\mathbf1_{F_i}p_i(1-p_i)]\ \le\ \Pr(F_i)\le C/m.
 \tag{4}
$$
To see the spacing, two such bonds of the same actual orientation cannot be within $m$ sites. Adjacent bonds cannot have the same orientation. For distance $r$ from 2 to $m$, if both are $10$, the second particle must be compatible with either placement of the first. Thus $r\rho$ modulo one lies in $(0,\rho)$, the intersection of the two open compatibility arcs. Reversing the bonds imposes the same condition on $-r\rho$. For $01$ the corresponding arc is $(-\rho,0)$ in both directions. Both contradictions give the upper bound by stationarity, and at most two active bonds in any interval of $m$ sites.

For the lower bound fix $0<\delta<\min(c_0/8,0.01)$ and take an integer $K$ sufficiently large in terms of $D/\delta$. Consider a segment $U$ of $Km$ sites. The probability of any internal violation is at most $(Km)^{5/2} E$, since any such term costs at least $(Km)^{-3/2}$ and the expected total internal cost is at most $KmE$. Choose $\eta$ small after fixing $K$ so this probability is below $1/4$. Let $R$ be the cost of all actual penalized pairs touching $U$, including pairs to the exterior. Since $\mathbb E R\le2KmE=O(b^{-1})$, with probability at least $1/2$ the segment has no internal violation and $R\le C/b$.

On this event use the coding on the trimmed segment. In its middle half there is an index $i$ with $0\le z_i<\delta/m$, by the maximum gap bound. Its bond is $10$. Every other hit in $J_i$ has phase strictly larger than $z_i$, by the spacing bound. Thus moving the particle to phase $z_i+\rho$ preserves compatibility with every remaining hit there. The two flanking hits are at $i-4,i+5$ (their phases are $z_i+1-4\rho,z_i+5\rho-1$). The move interchanges gaps 4 and 5. This proves $F_i$ and preserves all five-zero costs.

We next bound the energy change even with the actual exterior. Extend the phase coordinate $z_j$ to all integers without assuming exterior coding. For each occupied $j$ outside $J_i$ creating a penalty with $i+1$ after the move, use one of the following estimates.

* If $j$ was incompatible with some occupied $k$ in $J_i$, charge the new penalty to that pair. Since $|j-k|\le 3|j-(i+1)|$, the sum of these charges is at most $3^{3/2}R$. Distinct $j$ use distinct pairs.
* Otherwise $j$ was compatible with $i$ and also with a hit in $J_i$ of phase at least $\rho-C/m$, which exists by the maximum gap bound on the coding there. Lift about $z_i$. Intersecting the two compatibility arcs puts the lift in $[-C/m,\rho+z_i)$, using $3\rho<1$. A new conflict with $z_i+\rho$ therefore requires the lift to be at most $z_i$. This restricts $j$ to an arc of length $O(1/m)$. Each successive block of $m$ exterior indices on either side contains only $O(1)$ such phases by spacing. The cost is bounded by $C\sum_{k\ge1}(km)^{-3/2}\le C_\eta/b$.

The old penalties touching the bond cost at most $R$. Thus $b$ times the absolute exchange energy difference is bounded by a constant. The two-site Gibbs specification conditioned further on the sum gives a logistic probability, so $p_i(1-p_i)\ge c_\eta>0$ here. The sum over bonds inside $U$ of $\mathbf1_{F_i}p_i(1-p_i)$ is at least this constant on an event of probability $1/2$. Taking expectations and using stationarity proves (4). In fact the ungated expected variance $\mathbb E p_i(1-p_i)$ has the same order, as the conditional entropy given $\mathcal G_i$ is at most the entropy of the two sites given the whole past, namely $2h$, and $p(1-p)\le H_2(p)$.

## 3. From local exchange to a measure inequality

Use the centered exchange residual $D_i=\mathbf1_{F_i}(X_i-p_i)$. Conditional centering gives
$$
 \mathbb E D_i X_j=v(\mathbf1_{j=i}-\mathbf1_{j=i+1}),\qquad
 \sum_j |\mathbb E D_iD_j|\le C/m.
 \tag{5}
$$
For the second assertion, within distance $2m$ use $|D_j|\le\mathbf1_{F_j}$ and the deterministic count from Section 2, then average $\mathbf1_{F_i}$. For $|i-j|>2m$, $F_j$ and $X_j$ are fixed given $\mathcal G_i$. On $F_j$, exchanging the particle on bond $i$ changes the conditional log odds on bond $j$ by at most $C b |i-j|^{-3/2}$, from at most four pair terms and no five-site terms. The logistic function is Lipschitz. By conditioning on $\mathcal G_i$ and subtracting one possible value of $D_j$ we get
$$
 |\mathbb E D_iD_j|\le C b |i-j|^{-3/2}\mathbb E[\mathbf1_{F_i}\mathbf1_{F_j}].
$$
Summing the weight over active $j$ costs at most $Cb m^{-3/2}=O_\eta(1)$ for every configuration, again by spacing. This proves (5) without a decay assumption on the Gibbs law.

For finitely supported complex sequences, (5) bounds $\mathbb E|\sum_i a_iD_i|^2$ by $(C/m)\sum_i|a_i|^2$. Pairing with $\sum_j c_j(X_j-\mathbb E X_j)$ and taking $a_i=c_i-c_{i+1}$, Cauchy-Schwarz gives
$$
 \operatorname{Var}\left(\sum_j c_j X_j\right)\ge
 \frac{mv^2}{C}\sum_i |c_i-c_{i+1}|^2 .
$$
Parseval and (4) give the second part of (1) against squared moduli of trigonometric polynomials. These approximate all continuous nonnegative functions uniformly by approximating their square roots. Adding back the mean only restores a nonnegative atom at zero.

## Reproduction

Run **python check.py** using Python 3.14 and the standard library. Compare with [check_output.txt](check_output.txt). The test uses integer comparisons for the irrational rotation, checks accessible exchanges and their spacing, and tests the entropy inequality numerically. It does not simulate an infinite Gibbs law. See [log.md](log.md) for the research record.
