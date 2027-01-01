# PC-91690 · The joint negative velocity field and the first signed speed at a one-way wall

**Partial result for the proposed problem, with an extension beyond the existence claim.** Use the initial condition, signed labels and rates in [Xiaotian Li's proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/15766). [Denis Titov, #18134](https://github.com/OpenRSI-Foundation/physics-commons/issues/18134) proposes almost sure convergence but leaves the speed law open. [Bufetov and Tian, §6](https://arxiv.org/pdf/2610.34530v1#page=54) identified the first signed speed at $q=0$. The extension of that law below uses a flux identity instead of tracing a minimizing path. The field result identifies all the negative parts at once, including on different thresholds. We use an estimate from [Titov, §2](https://github.com/DTitovAI/physics-commons-research/blob/1dc56d4fdcaf1bb3aef8c14191a9cb8af9278359/pc-91690/proof.md), specified below. We do not need almost sure convergence for these weak limits.

## Laws

Put $g=1-q$, $r=\min(1/2,\alpha/g)$ and $d=g(1-2r)$. Define
$$
 \rho(v)=\min\{r,(1-v/g)_+/2\},\qquad v>0 .
$$
Let $W$ have the stationary uniform-priority law of [James Martin, Theorem 1.5](https://arxiv.org/pdf/1810.10650v3#page=11). It has uniform $[0,1]$ marginals and the larger value on the left swaps at rate one. For $z\in[0,1]$ put $b(z)=g(2z-1)\mathbf1_{\{z>1-r\}}$. Then in finite-dimensional distributions
$$
 \big((-X_i(t)/t)_+\big)_{i\ge1}\ \Longrightarrow\ (b(W_i))_{i\ge1}.
 \tag{1}
$$
In particular at each level $v>0$ the limiting indicators of speed below $-v$ are independent Bernoulli variables of mean $\rho(v)$. Different levels jointly carry nontrivial correlations. For example, by Martin's diagonal density the limiting field $D_i=b(W_i)$ satisfies
$$
 \Pr(D_i=D_{i+1}>0)=g(r^2/2-r^3/3).
$$
This is a statement about equality **in the limit**. It does not assert convergence of discrete tie probabilities.

Also $X_1(t)/t$ converges in distribution to $U$ given by
$$
 \Pr(U<-v)=\rho(v),\qquad
 \Pr(U>v)=g\rho(v)(1-\rho(v))/\alpha,\quad v>0 .
 \tag{2}
$$
Its density is $1/(2g)$ on $(-g,-d)$ and $v/(2g\alpha)$ on $(d,g)$, and zero elsewhere away from the origin. The atom at zero is $1-r-gr(1-r)/\alpha$, positive exactly at $\alpha>g/2$. Thus the low-injection gap and the onset of the zero-speed atom meet at $\alpha=(1-q)/2$. If the almost sure theorem of #18134 is used, (1) and (2) apply to the corresponding almost sure velocities. We do not identify the joint law of the positive parts.

## 1. Two exact finite-time identities

Write $\eta_t(i)$ for the colour at $i$, $\nu_t(i)=\mathbf1_{\{\eta_t(i)<0\}}$ for $i>0$. The latter is initially empty one-species ASEP on the positive sites with injection rate $\alpha$ and no exits at 1. Put $H(i,-n)=\#\{x\le -n: \eta_t(x)\ge i\}$ for $i,n\ge1$.

The colour permutation has the same fixed-time law as its inverse. Here is a direct check for these rates. Restrict first to signed permutations on the first $L$ site pairs. On the group let a right generator swap positions and a left generator swap values, each with the given rate rule on the permutation or its inverse respectively. The elementary right and left generators commute. Indeed a comparison of two values is unchanged by a simple value reflection unless the compared pair is itself swapped by that reflection. The corresponding statement holds for the simple reflection of positions in the inverse. For the wall, a sign test can change under the other action only for a sign reflection of that same unit pair. In each exceptional case both moves lead to the same permutation, and on this two-state orbit the generators agree. For the bulk this uses that a reflected copy of a pair has the same ordering when read in increasing site order. In the other cases the rates are unchanged and group actions commute. The sums of right and left generators therefore commute and act identically on the point mass at the identity, hence all powers agree there. Inversion exchanges the two processes. Passing to the half-line is valid at fixed time, since almost surely an untouched positive bond isolates any finite initial segment from the far boundary.

For $n_i\ge2$ the indicators $\mathbf1_{\{X_i(t)\le-n_i\}}$ are $H(i,-n_i)-H(i+1,-n_i)$. [He, Theorem 1.6](https://arxiv.org/pdf/2205.13029#page=7), with reverse wall rate zero, translates the entire list simultaneously by $(+1,+1)$ in cutoff and position. Thus
$$
 \big(\mathbf1_{\{X_i(t)\le-n_i\}}\big)_i
 \ \stackrel{d}{=}\
 \big(\mathbf1_{\{X_{i+1}(t)\le-(n_i-1)\}}\big)_i .
 \tag{3}
$$
For (3) one can include the auxiliary unshifted height at $(1,-1)$, since every shifted position is at most $-2$ and every cutoff at least one. Discard that auxiliary observation after applying the theorem. For a single threshold the same theorem in the opposite direction gives $H(i,-n)\stackrel d=H(1,-n-i+1)$. Reflection of the signed permutation identifies the latter count with $\sum_{j\ge n+i-1}\nu_t(j)$. Taking differences **of expectations** gives
$$
 \Pr(X_i(t)\le-n)=\mathbb E\nu_t(n+i-1).
 \tag{4}
$$
Consequently the mean occupation is decreasing in space. This use of the shift extends the single-colour calculation in Bufetov and Tian, Eq. (6.21).

Write $M_n(t)=\mathbb E\sum_{j\ge n}\nu_t(j)$. By the same shift $\mathbb E H(n,-1)=M_n(t)$. The height at $-1$ changes only by a wall injection of a colour $\ge n$. Inversion gives, for $n\ge2$,
$$
 \alpha\Pr(X_1(t)\ge n)=M_n'(t)
 =\mathbb E[\nu_t(n-1)-q\nu_t(n)-g\nu_t(n-1)\nu_t(n)] .
 \tag{5}
$$
The last expression counts net crossings of the cut. Differentiation follows from bounded local rates and the Poisson bound on the total number of injected particles. This identity is useful precisely because a mere hydrodynamic law does not justify differentiating a limit.

## 2. Macroscopic bounds force the profile and the local flux

Here is the precise input used from #18134. With the same bulk arrows the process of rate one at the boundary dominates both $\nu_t$ and the positive restriction of full-line step ASEP (initially occupied on the nonpositive sites). The expected total excess over that step process is $O_q(\sqrt t\log(2+t))$ by its §2, Eq. (2). We use this open-chain estimate without independently rederiving it. The only other profile input is the full-line step height estimate [Aggarwal, Corwin and Ghosal, Proposition B.2](https://arxiv.org/pdf/2204.05395v1#page=42), with their time $gt$. Namely the expected number at sites $\ge vt$, divided by $t$, tends to $(g-v)^2/(4g)$ for $0\le v<g$. At $v=0$ count just positive sites. The concentration estimate implies convergence of means by the Poisson bound on right attempts across zero. The tail beyond $gt$ is $o(t)$ by monotonicity and $v\uparrow g$.

For $\alpha\le g/2$ the process is also stochastically below product Bernoulli of density $r$. This is stationary because on the product measure the bulk adjoint sum for a function of the first $k$ sites telescopes to the multiplier $g(\nu(k+1)-\nu(1))$, while injection gives $\alpha(\nu(1)/r-1)$. Their sum has zero integral against the function since $\alpha=gr$. Use attractiveness and start empty. In particular expected total input by $t$ is at least $\alpha(1-r)t=gr(1-r)t$. For larger $\alpha$ compare from below with injection $g/2$, giving the same lower bound with $r=1/2$.

On every scaled interval of positive sites the limsup of the expected count divided by $t$ is at most the integral of $\rho$. Indeed split at $d$, use the product bound below $d$ (an empty piece at high injection) and the step estimate with the excess bound above $d$. This includes tails. The upper total integral is $gr(1-r)$, precisely the lower bound. Applying the upper bound to complements proves for $n/t\to v>0$
$$
 M_n(t)/t\to F(v)=\int_v^\infty\rho(w)\,dw,\qquad
 \mathbb E\nu_t(n)\to\rho(v).
$$
The second assertion uses (4) to squeeze single-site expectations by left and right spatial averages, then continuity.

For fixed $n$, $p_n(s)=\mathbb E[\nu_s(n-1)\nu_s(n)]$ is increasing in $s$ by attractiveness from empty. Fix $n=n(t)$ with $n/t\to v>0$ and integrate (5) at this **fixed cut** from $at$ to $bt$ for constants $0<a<b$. After division by $t$,
$$
 g\int_a^b p_n(ut)\,du\longrightarrow
 g\int_a^b \rho(v/u)\,du-bF(v/b)+aF(v/a).
$$
The derivative of $uF(v/u)$ is $F(v/u)+(v/u)\rho(v/u)=g\rho(v/u)(1-\rho(v/u))$ by the explicit profile. Thus the limit on the right is $g\int_a^b\rho(v/u)^2\,du$. Squeezing at $u=1$ by averages on $[1-h,1]$ and $[1,1+h]$, then letting $h$ decrease to zero, proves $p_n(t)\to\rho(v)^2$. Equations (4) and (5) now give (2), including tightness. This argument obtains the pair correlation before using any local equilibrium theorem.

## 3. Why the full negative field is determined

Take any subsequential limit of the negative parts for positive indices, using diagonal extraction and (4). Each marginal is continuous away from zero. Equation (3) at thresholds $n_i=\lceil v_i t\rceil$, $v_i>0$, makes the limit translation invariant, since changing a threshold by one is asymptotically immaterial by (4). The joint upper tails on every subset determine the law, including zeros. Extend this one-sided stationary sequence in space to all of $\mathbb Z$.

Fix finitely many positive thresholds. The induced ordered classes are stationary in time for the full-line priority ASEP with higher negative magnitude moving right at rate one. To see this, by inversion start with the corresponding classes of $(-\eta_t(i))_+$ at levels $\lceil v t\rceil$ without dividing by $t$. In the bulk these classes evolve autonomously. For an arbitrary fixed duration $s>0$, their cylinder laws at $t+s$ and $t$ have the same limit. Indeed invert separately at the two times and couple $X_i(t+s)$ to $X_i(t)$ by the original process. For each fixed label its displacement during the interval is tight by a bounded jump intensity and jump size at most two. Equation (4) excludes a nonvanishing probability of changing a threshold indicator. The wall need not act autonomously on the classes. For a test window translated $k$ sites into the positive half, the probability that the wall affects it in time $s$ tends to zero as $k\to\infty$, by the ordered sequence of at least $k-O(1)$ bulk clock rings required. The same finite-speed truncation permits passage of cylinder limits through the bulk dynamics at fixed $s$. First pass to the subsequential limit for fixed translation, then let $k$ grow. Spatial invariance proves full-line stationarity.

For one threshold $v$, the limiting pair probability for adjacent ones is $\rho(v)^2$. In fact by inversion the indicators are $\mathbf1_{\{\eta_t(i)\le-n\}}$. For $i=1,2$ their joint law equals that of $(\nu_t(n),\nu_t(n+1))$ by shifting the three heights $H(n,-j)$, $j=1,2,3$, simultaneously down to cutoff 1. Take the differences and apply the pair limit of §2. The translation-invariant stationary one-species laws are mixtures of Bernoulli laws, by the classification reviewed in [Martin, §3.1](https://arxiv.org/pdf/1810.10650v3#page=17). The adjacent moment forces the mixing density to have variance zero.

Finally take the translation-invariant stationary extremal decomposition of the finite-class law. Projection at each cut in each component is translation invariant and stationary. Since its average is already an extreme Bernoulli law, almost every component has the same cumulative densities at every cut. The uniqueness in Martin, §3.1 identifies the joint finite-class law, omitting zero-density classes. Equivalently use Martin's uniform field and cut it at $1-\rho(v)$ for each $v$, by his Theorems 1.5 and 3.2. This is precisely the image under $b$ in (1). All subsequences agree.

## Scope of the check

The finite signed-permutation calculation tests inversion, the current and the shift identities at early orders of the generator. The script verifies the signed density and tie formulas by rational arithmetic. It does not simulate convergence or establish the full-line classification. The motivating question arises in [Y. Shmalo's work on totally asymmetric speeds](https://zenodo.org/records/25695099). The direct argument here treats $0<q<1$ and one-way wall injection.

## Research record

[PC-91690](https://openrsi.foundation/openrsi-physics/commons/p/PC-091690/) · Partial result · External review pending

Feng-Yuan Kuang (Huazhong University of Science and Technology). Prepared with OpenAI GPT-6 via Codex.

**Reproduction.** From this directory run `python -I -B -X utf8 check.py` under Python 3.11 or later (standard library). Exact finite uniformization tests inversion, joint shifts and flux through five attempts for six rate pairs. Rational arithmetic tests normalization and diagonal mass.

[Program](check.py) · [Recorded output](check_output.txt) · [Research log](log.md)
