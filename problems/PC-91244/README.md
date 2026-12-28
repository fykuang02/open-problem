# Strict concavity of diffusion persistence at all sufficiently large real dimensions

**PC-91244 · Partial result.** Write $\theta(d)$ for the continuous-time persistence exponent with covariance $\operatorname{sech}^{d/2}(t/2)$. I obtain $\theta''(d)\sim-c_\infty/(4d^{3/2})$ as $d\to\infty$. There are $c>0$ and $d_0<\infty$ such that for all real $d\ge d_0$ and **every $h>0$**,

$$
 2\theta(d+h)-\theta(d)-\theta(d+2h)
 \ \ge\ c\,\frac{h^2}{(d+h)^{3/2}}. \tag{1}
$$

In fact the rate divided by $\sqrt d$ has a smooth extension in $1/d$ at zero, hence an expansion to each fixed order. For a finite, possibly zero, coefficient $\beta\le0$,

$$
 \theta(d)=c_\infty\sqrt d+\frac{\beta}{\sqrt d}
             +O(d^{-3/2}). \tag{2}
$$

The proof for arbitrarily small spacings is in Sections 5–8, using Section 1 and the spectral formulas of Section 2. Sections 2–4 also give a shorter independent argument at stretched-exponentially small spacing. It uses probabilities of cones in Fourier coefficient space with positivity at every time. The full result uses quantitative decay of dependence under survival.

## Setting and provenance

[Zhang and Cui, issue 11131](https://github.com/OpenRSI-Foundation/physics-commons/issues/11131) and their [pinned analysis](https://github.com/DelicateNorman/diffusion-persistence-concavity/blob/e602c02f577bfed67da510098709b4f6724c6d4f/proof.md) give strict chords for fixed triples scaled to large dimension, using the leading equivalent of [Dembo and Mukherjee, Lemma 1.1](https://arxiv.org/pdf/1208.2382#page=3). The small-dimension expansion in that proposal concerns the other endpoint. [Matuzas, version 1.0.0](https://doi.org/10.5281/zenodo.25109913) proves smoothness on compact parameter rectangles at finite positive dimension and reports strict concavity near two. Sections 5–8 adapt his exchange of conditioned paths and filtered score estimates from §§2–4 of that preprint. His fixed complex strip and fixed-parameter kernel estimates require changes at infinite dimension. The key changes here are centering and reflecting the rescaled kernel, shrinking the frequency strip as the truncation range grows, and controlling the resulting longer filters. General continuity results include [Feldheim, Feldheim and Mukherjee](https://arxiv.org/abs/2112.04820). No priority claim is made.

Put $u=1/d$, and rescale time by $1/\sqrt d$. The new covariance and exponent are

$$
 K_u(t)=\cosh(\sqrt u\,t/2)^{-1/(2u)},\qquad
 F(u)=\sqrt u\,\theta(1/u).
$$

Take $K_0(t)=e^{-t^2/16}$, and let $F(0)=c_\infty>0$ be its persistence exponent. The existence, continuity and these limiting conventions follow from Dembo and Mukherjee after time rescaling. In particular $F$ is bounded on $[0,1/2]$. For these processes the minimum on a finite interval has no atom at zero. Condition on the residual after projecting onto the initial value, whose coefficient has strictly positive minimum. The same observation applies with the constant mode for the periodic approximants below.

## 1. A comparison that controls the logarithm

For $0\le u\le1/2$ set $R(t)=(1+t^2/32)^{-1}$, a covariance by the Fourier transform of a two-sided exponential density. Bernoulli's inequality gives

$$
 e^{-t^2/16}\le K_u(t)\le (1+t^2/16)^{-1},
 \qquad R(t)-K_u(t)\ge c_0 w(t),\quad
 w(t)=\frac{t^2}{(1+t^2)^2}. \tag{3}
$$

The lower bound uses $\log\cosh y\le y^2/2$. Suppose another unit-variance continuous Gaussian process on $[0,T]$ has stationary covariance $H$ with $|H(t)-K_u(t)|\le\epsilon w(t)$ for $|t|\le T$. Denote by $L_A$ the negative logarithm of its nonnegative persistence probability when the covariance is $A$. For sufficiently small $\epsilon$,

$$
 |L_H-L_{K_u}|\le C\epsilon L_{K_u}. \tag{4}
$$

All constants here are independent of $u,T$ and the observation mesh.

To prove this, first sample finitely many distinct times. For $A=H$ or $K_u$ write the sampled vector as $X=DZ$ for standard Gaussian $Z$. Partition the sample into unit time bins. For every nonnegative vector $b$, writing $b_j^*$ for the total weight in bin $j$,

$$
 b^\top R b\le C\sum_j(b_j^*)^2,\qquad
 b^\top A b\ge c\sum_j(b_j^*)^2 .
$$

Indeed, the upper bound follows by summing the bin kernel $C/(1+|j-k|^2)$. The lower bound uses positivity of $K_u$, its within-bin lower bound, and the same summable estimate on the perturbation.

Let $p(y)=\Pr(X+y\ge0)$. It is log-concave by Prékopa's theorem. It is strictly positive everywhere. In fact the convex hull of the rows of $D$ excludes zero by the lower bound for $b$, and strict separation supplies the vector. A supergradient $b$ of $\log p$ at zero is nonnegative by monotonicity. On shifts $y=Dv$ the derivative of $\log p(Dv)$ at zero is the Gaussian conditional mean $\mathbb E[Z\mid X\ge0]$. Thus

$$
 b^\top A b=\|D^\top b\|^2\le 2L_A
$$

by Jensen's inequality applied to the Gaussian exponential moment in the direction of that mean. For an independent Gaussian $Y$ of covariance $R$,

$$
 \Pr(X+\sqrt\eta Y\ge0)
 \le p(0)\,\mathbb E e^{\sqrt\eta b^\top Y}
 \le p(0)\exp(C\eta L_A).
$$

Choose $\eta=C_1\epsilon$ with fixed sufficiently large $C_1$. By (3), $(A+\eta R)/(1+\eta)$ dominates the other covariance entrywise in either direction. Slepian comparison therefore gives $L_{\rm other}\ge (1-C\eta)L_A$ both ways. Passing through nested dense grids proves (4). This argument accommodates singular sample covariance matrices. For the log-concavity and variance inequalities used here and below see [Saumard and Wellner, §§3 and 10](https://pmc.ncbi.nlm.nih.gov/articles/PMC4847755/).

## 2. Smooth spectral truncation

We record a precise approximation statement. For all sufficiently large $B$ there are $C^{1,1}$ functions $G_B$ on $[0,1/2]$ satisfying, with fixed positive constants,

$$
\begin{aligned}
 \|G_B-F\|_\infty&\le C e^{-cB},\\
 |G_B(u)-F(u)|&\le C e^{-cB^2} &&(0\le u\le B^{-2}),\\
 \operatorname{Lip}(G_B')&\le C B^9,\qquad
 \|G_B'\|_\infty\le C B^5 .
\end{aligned} \tag{5}
$$

Use the frequency convention $e^{i\omega t}$. Dividing the spectral density by its value at zero gives, by the beta integral with $e^{\sqrt u t}$ as variable and Euler's gamma product,

$$
 q_u(\omega)=\frac{|\Gamma((4u)^{-1}+i\omega/\sqrt u)|^2}
 {\Gamma((4u)^{-1})^2}
 =\prod_{n\ge0}\left(1+\frac{16u\omega^2}{(1+4nu)^2}\right)^{-1}.
$$

At zero parameter $q_0=e^{-4\omega^2}$. The following integral avoids differentiating singular factors separately,

$$
 \log q_u(\omega)
 =-\omega^2\int_0^\infty e^{-v/4}A(uv)D(uv^2\omega^2)\,dv,\qquad
 A(s)=\frac{s}{1-e^{-s}},\quad D(s)=\frac{2(1-\cos\sqrt s)}s .
$$

Both removable values are one. Expand $(1-e^{-uv})^{-1}$ geometrically and use
$2\int_0^\infty e^{-av}(1-\cos bv)\,dv/v=\log(1+b^2/a^2)$ to check the identity. $A$ grows at most linearly with bounded first and second derivatives, and $D$ and its first two derivatives are bounded on $[0,\infty)$. Thus for $j=1,2$,

$$
 |\partial_u^j\log q_u(\omega)|\le C_j(1+|\omega|)^{2+2j}. \tag{6}
$$

The first two frequency derivatives of $\log q_u$ likewise have uniform polynomial bounds. For $|\omega|\le 1/\sqrt u$ use the first $\lfloor1/u\rfloor$ factors in the product to get $q_u\le e^{-c\omega^2}$. Above that threshold use the first $\lfloor|\omega|/\sqrt u\rfloor$ factors to get $q_u\le e^{-c|\omega|/\sqrt u}$. These follow by bounding each logarithm below respectively by $c u\omega^2$ and $c$. Also $\int q_u$ is bounded above and below uniformly by the decay and the integral formula on bounded frequencies.

Fix a nonnegative smooth even cutoff $\chi$ equal to one on $[-1,1]$ and zero outside $[-2,2]$, with $0\le\chi\le1$. Replace $q_u$ by $\chi(\omega/B)q_u$ in the Fourier integral for $K_u$, keeping the original denominator $\int q_u$. The omitted kernel and its first two time derivatives have absolute values at most

$$
 C E_B(u)/(1+t^2),\qquad
 E_B(u)=\begin{cases}e^{-cB^2}&u\le B^{-2},\\ e^{-cB}&u>B^{-2}.\end{cases}
$$

Indeed integrate by parts twice in frequency for $|t|\ge1$. The preceding bounds absorb all polynomial factors by reducing $c$. In the first case, beyond the crossover $1/\sqrt u$ the exponent $|\omega|/\sqrt u$ is at least $B^2$ and at least $|\omega|$.

Periodize the truncated kernel with period $4T$, then divide by its new value at zero. Call this covariance $H_{B,T,u}$. For $|t|\le T$ the copies of the omitted kernel sum to at most $CE_B(u)/(1+t^2)$, also for the two derivatives. The noncentral copies of $K_u$ and their first two derivatives contribute at most $Ce^{-cT}/(1+t^2)$ by exponential decay uniform in $u$. For example, $\log\cosh y\ge c\min(y^2,|y|)$ and the first two derivatives in $t$ of $\log K_u$ are bounded by $C(1+|t|)$ and $C$. Normalization changes the kernel by the same order. Near zero use evenness and equality at zero to obtain

$$
 |H_{B,T,u}(t)-K_u(t)|\le C(E_B(u)+e^{-cT})w(t).
$$

By (4) the finite rates $L_{H_{B,T,u}}/T$ approximate $L_{K_u}/T$ within $C(E_B(u)+e^{-cT})$ for $T\ge1$ sufficiently large. Here $L_{K_u}/T$ is bounded uniformly by Slepian comparison with $K_0$ and its finite limiting rate.

## 3. Differentiation inside a fixed cone

By computing Fourier series coefficients of the periodization, the process with covariance $H_{B,T,u}$ is, up to a common amplitude, a random trigonometric polynomial. Use the constant and real cosine and sine coefficients at frequencies $2\pi k/(4T)$ where the cutoff is positive. The independent coefficient variances $v_j(u)$ are $q_u(\omega_j)$ times fixed positive factors. The number $N$ of real coefficients is at most $C T B$.

The coefficient vectors giving a nonnegative polynomial on $[0,T]$ form a fixed closed convex cone with interior. In the standardized variables $z_j=x_j/\sqrt{v_j}$ its image is still a convex cone, so conditioning on survival leaves the radial distribution unchanged and $\mathbb E[\sum z_j^2\mid\text{survival}]=N$. At fixed $x$ the first two log-density derivatives are

$$
 S=\frac12\sum_j a_j(z_j^2-1),\qquad
 S'=\frac12\sum_j\big[a_j'(z_j^2-1)-a_j^2 z_j^2\big],
 \quad a_j=(\log v_j)' .
$$

The two derivatives of log survival are the conditional expectation of $S$ and the sum of the conditional expectation of $S'$ and conditional variance of $S$. Differentiation is justified for each fixed $B,T$ by Gaussian domination on the compact parameter interval. By the Gaussian Poincaré inequality on a convex domain,

$$
 \operatorname{Var}(S\mid\text{survival})
 \le \mathbb E\left[\sum_j a_j^2 z_j^2\mid\text{survival}\right].
$$

This version follows from Brascamp–Lieb by adding a convex penalty increasing to infinity off the standardized cone, for example a multiple of squared distance, with smooth convex approximation first. Applying (6) and dividing by $T$ bounds the first derivative by $CB^5$ and the second by $CB^9$. For each fixed $B$, extract a subsequence $T\to\infty$ converging in $C^1$ by compactness. The pointwise rate limit for $K_u$ and the preceding errors prove (5). No existence theorem for a periodic persistence exponent is needed.

## 4. Endpoint regularity and midpoint gap

In fact on integer bandwidths the first derivatives $G_B'$ are uniformly bounded and converge uniformly. Apply the elementary one-sided Taylor difference estimate to $G_{B+1}-G_B$ on $[0,1/2]$. With step $e^{-cB/2}$ toward the longer side, (5) gives a derivative bound $C(1+B^9)e^{-cB/2}$, which is summable. Hence $F$ is $C^1$ including a right derivative $\beta$ at zero. It is nonincreasing by Dembo and Mukherjee, giving $\beta\le0$.

For small $u>0$ choose $B=\lceil A\sqrt{\log(1/u)}\rceil$ for a large fixed $A$. On $[0,u]$ the stronger estimate in (5) applies. The endpoint derivatives of $G_{n+1}-G_n$ for $n\ge B$ are bounded by $C(1+n^9)e^{-c n^2/2}$ by using step $e^{-c n^2/2}\le(n+1)^{-2}$ at zero. Thus $|G_B'(0)-\beta|=O(u^2)$ for $A$ large, and Taylor's estimate for $G_B(u)$ gives (2) with an additional $\log^{9/2}d$ in the error.

Finally let $B=\lfloor b d^{2/9}\rfloor$ with $b>0$ small and fixed. For $x\ge d$ put $J(x)=\sqrt x\,G_B(1/x)$. Almost everywhere,

$$
 x^{3/2}J''(x)=-G_B(1/x)/4+x^{-1}G_B'(1/x)+x^{-2}G_B''(1/x).
$$

The first term tends uniformly to $-c_\infty/4$, the second vanishes uniformly, and the last is at most $C b^9$ in absolute value. Choose $b$ so the sum is bounded above by a strictly negative constant. Integrating twice over the square $[0,h]^2$ gives (1) for $J$ with a fixed positive constant, since $d+2h\le2(d+h)$. The three replacement errors together are at most $C\sqrt{d+h}\exp(-c' d^{4/9})$ by (5), as $d\ge B^2$. Their ratio to $h^2/(d+h)^{3/2}$ vanishes uniformly for $h\ge d\exp(-a d^{4/9})$ provided $2a<c'$. This proves (1) on that range without using the exchange method.

## 5. A regular moving average at the endpoint

We now remove the spacing restriction. Write $v=1/\sqrt d$, allow either sign of $v$ with $|v|\le1/2$, and set $P(v)=F(v^2)$. A white-noise moving average with covariance $K_{v^2}$ has kernel

$$
 k_v(t)=c_v\exp[-B_v(t)],\qquad
 B_v(t)=\frac{e^{vt}-1-vt}{4v^2}
       =\frac{t^2}4\int_0^1(1-s)e^{svt}\,ds,
 \qquad \|k_v\|_2=1,\quad c_v>0.
$$

For $v\ne0$ the covariance integral follows by substituting $y=e^{vt}$ in the overlap of two kernels and dividing by its zero-lag value. At zero the kernel is proportional to $e^{-t^2/8}$. This centers the original moving average at its maximum **after** the change of clock. Changing sign of $v$ only reflects the kernel.

For a fixed $\lambda>0$ sufficiently small, every fixed mixed derivative in $v,t$ is bounded in modulus by $C e^{-4\lambda|t|}$, uniformly through $v=0$. Indeed $B_v(t)\ge c\min(t^2,|t|)$, and for $vt\ge0$ also $B_v(t)\ge t^2/8$. Differentiating the integral yields polynomial factors times powers of $e^{(vt)_+}$, absorbed by these bounds. Normalization preserves them. Also $\inf_{v,|t|\le1} k_v(t)>0$.

Take integer length $A$ large, mesh $\ell=e^{-\lambda A/1000}$, and a smooth cutoff equal to one on $[-A+1,A-1]$ and zero outside $[-A,A]$, taking values in $[0,1]$ with uniformly bounded derivatives. Denote the cut kernel by $k^A_v$. Use independent site noises $\xi_i$ of unit Gaussian law, independent of the white noise $W$, and observe

$$
 Y_i=W(k^A_v(i\ell-\cdot))+e^{-\lambda A/10}\xi_i.
$$

Let $P_A(v)$ be the negative log survival rate per unit time for these samples at level zero. Gaussian association gives existence by subadditivity, since all covariances are nonnegative.

**Value estimate.** Uniformly in $v$, $|P_A(v)-P(v)|\le C e^{-c A}$. First compare the normalized covariance of $Y$ with the uncut samples. At distinct mesh points with lag $z$ the error is at most $Ce^{-\lambda A/5}e^{-c|z|}$ by the kernel tails and normalization. Since $|z|\ge\ell$, (4) applies with $\epsilon=Ce^{-\lambda A/5}\ell^{-2}$.

To compare uncut samples with the continuum, normalize the linear interpolation of the Gaussian variables between adjacent samples to unit variance. Positivity at all mesh points equals positivity of this interpolation on the spanned interval. Its covariance at any two times $s,t$ differs from $K_{v^2}(t-s)$ by at most $C\ell w(t-s)$. For $|t-s|\ge1$, interpolation and normalization give $O(\ell^2 e^{-c|t-s|})$ by derivative decay. For smaller lags, view the variables as a smooth unit curve in $L^2$. Its normalized chord interpolation has derivative within $C\ell$ of the curve derivative off the mesh by the uniform second derivative bound. Thus squared chord lengths for any two times differ by at most $C\ell|t-s|^2$, by integrating the derivative difference and using bounded speeds. The comparison (4) uses only entrywise errors and unit variances, so it applies to this nonstationary interpolation. Passing to rates proves the value estimate.

## 6. Uniform dependence bound under survival

For clarity we give the dependence argument used below, following [Matuzas, §3](https://doi.org/10.5281/zenodo.25109913). Put $n$ observed sites on a circle of $m=n+\lceil20 A/\ell\rceil$ sites with periodized kernel. Their joint law is unchanged if the observed sites are consecutive. Write $G$ for any subset of positivity constraints on the circle, and use conditional norms given $G$. If random variables $U,V$ depend on underlying noises in two arcs separated on each side by at least $s$, then

$$
 |\operatorname{Cov}_G(U,V)|\le C e^{-cs/A}\|U\|_{4,G}\|V\|_{4,G}. \tag{7}
$$

Here are the details ensuring uniformity when $v$ crosses zero.

### Conditional Gaussian estimates

For the log probability of $G$ allowing individual bounded thresholds, let $b_j$ be the negative threshold derivatives, zero on unconstrained sites. They are nonnegative with sum at most $C$ per unit interval. Raising the thresholds there by one costs at least this sum by convexity of negative log probability. Association bounds the cost above by the negative log probability of the raised tests there alone. This is bounded because the uncut process exceeds any fixed level on a unit interval with uniformly positive probability by (3) and Slepian, and the cut and jitter errors there tend to zero in probability by Gaussian tails and a union bound over $O(\ell^{-1})$ sites. For any linear Gaussian observable $Z$, including underlying noises, exponential tilting and log-concavity give

$$
 \mathbb E_G Z=\sum_j b_j\operatorname{Cov}(Y_j,Z),\qquad
 \mathbb E_G e^{t(Z-\mathbb E_G Z)}\le e^{t^2\operatorname{Var}(Z)/2}.
$$

The same facts hold for two independent surviving copies.
### Two copies at a cut

At each candidate cut between sites, join the left noise of each copy to the right noise of the other. Site jitters stay on their own side. Call a cut successful if both joins satisfy all nearby constraints within $A$. Take $M$ candidates spaced at least $6A$ apart. On a unit interval at integer distance $j$ from a cut, the change in the joined field comes only from the opposite white noise. This smooth difference and its derivative have unconditional standard deviations bounded by $\sigma_j=C e^{-\lambda j}$ and conditional means zero by copy symmetry. On $l$ such intervals from distinct cuts, the probability all change suprema exceed prescribed positive $a_i$ is at most $C^l\exp(-c\sum_i a_i^2/\sigma_{j_i}^2)$. Indeed choose a value or derivative at one point per interval, normalize by $\sigma_{j_i}$ and apply the tilt bound to linear combinations. Disjoint noise supports give the identity as an upper covariance bound. Integrating the resulting exponential bound against independent $N(0,1/2)$ coefficients bounds the exponential moment of one quarter of the sum of squares by $2^{l/2}$. Average over points and the two choices by Jensen, then use the unit interval Sobolev inequality. Intervals at the outer edge can be extended to length one with the difference zero beyond range.
### Small margins

For those intervals the probability that every original constrained minimum in a specified copy per interval is at most $a_i$ is bounded by $C^l\prod_i a_i$, taking empty minima infinite. Translate the chosen noises by $s_i$ times the corresponding unit interval indicators for $0\le s_i\le1$. Each selected minimum rises at speed bounded below by $\inf k_v$ on $[-1,1]$, other selected minima are unaffected and all tests are nondecreasing. For a fixed image, parameter volume of possible preimages is at most $\prod_i(C a_i)$. In the Gaussian change of variables the inverse density factor is bounded by $\exp(\sum_i |W_i(\mathbf1_{I_i})|)$ at the image. Its conditional expectation is at most $C^l$ by summing the tilt bound over choices of signs, using disjoint supports and the bounded conditional means from kernel decay. Integrating in the parameters proves the assertion.
### Many usable cuts

Fix a large integer $K$, then large $B$. Call a candidate good if changes within $K$ are bounded by $B$, and beyond $K$ on both sides every change is at most $e^{-\lambda j/2}$ while both copies have margins exceeding that value. For any $l$ prescribed cuts the probability all violate a change bound is at most

$$
 \left(CK e^{-cB^2}+C\sum_{j\ge K}e^{-c e^{\lambda j}}\right)^l.
$$

The corresponding margin bound is $(C\sum_{j\ge K} e^{-\lambda j/2})^l$. Choose both bases below $2^{-12}$. A union bound over subsets of at least $M/4$ cuts shows that fewer than half are good with probability $O(e^{-cM})$.
### Turning usable cuts into successful cuts

On the event $E$ of no successes and at least half good, any $l$ specified good cuts can be turned into successes by adding a sufficiently large fixed positive constant to both white noises within $K+1$ of those cuts. This increases the joins near each cut by more than $B$ and leaves other candidate tests unchanged. Let $E_S$ be the part of $E$ where all $l$ cuts in $S$ are good. The translated images are disjoint for different $S$, since their successful sets are exactly $S$. The shift has squared norm $O(l)$ and conditional mean pairing $O(l)$ by the unit-interval bound. By Cauchy–Schwarz and the tilt estimate the conditional probability of $E_S$ is at most $e^{Cl}$ times the square root of its image probability. Summation gives

$$
 \binom{\lfloor M/2\rfloor}{l}\Pr_G(E)\le e^{Cl}\binom Ml^{1/2}
$$

under the two-copy law. Taking $l=\lfloor\delta M\rfloor$ for sufficiently small fixed $\delta>0$ gives exponential decay by the elementary binomial bounds.
### Exchange of the two copies

In each gap between supports place at least $cs/A$ candidates at distance $3A$ or more from the endpoints for $s$ sufficiently large compared to $A$. If both gaps have a successful cut, choose the first in each fixed list. Swap all noises on the arc between them containing the support of $U$. The successful sets are preserved since the chosen joins now restore the original copies and other tests are unchanged or interchanged. This is a measure-preserving involution negating $(U_1-U_2)(V_1-V_2)$. Its mean is twice the conditional covariance, hence only the exponentially unlikely exceptional set contributes. Hölder proves (7), with bounded $s/A$ handled directly.

## 7. The shrinking frequency strip

Write $S_v$ for the Fourier transform of $K_{v^2}$, hence $S_v(z)=S_v(0)q_{v^2}(z)$. The integral at frequency zero is bounded above and below and has bounded parameter derivatives of every fixed order by the kernel bounds. On a fixed narrow strip $z=x+iy$,

$$
 |S_v(z)|\le C S_v(x),\quad
 |\partial_z\log S_v(z)|\le C(1+|x|),\quad
 |\partial_v^j S_v(z)|\le C_j(1+|x|)^{N_j} S_v(x).
 \tag{8}
$$

For the first two estimates use the product of Section 2 with frequencies $a_n=(1+4nv^2)/(4|v|)$, where $\sum a_n^{-2}\le C$ uniformly. Each complex denominator before scaling has modulus at least $a_n^2+x^2-y^2$, and the logarithmic derivative is bounded by the sum of $2|z|/(a_n^2+x^2-y^2)$. At $v=0$ the Gaussian formula works. For the last estimate use the log integral in Section 2. Its factor $D(v^2 t^2 z^2)=2\int_0^1(1-s)\cos(svtz)\,ds$ and each fixed $v$ derivative cost at most a polynomial in $t,|z|$ times $e^{|vty|}$. Derivatives of $A(v^2 t)$ there have polynomial bounds as well. Integration proves the claim.

Let $\Sigma$ be the circle covariance, with eigenvalues obtained by sampling

$$
 s(z)=e^{-\lambda A/5}+\sum_{k\in\mathbb Z}
       \langle k^A_v,k^A_v(\cdot+k\ell)\rangle e^{ik\ell z}.
$$

Use $|x|\le\pi/\ell$ and shrink the strip to $|y|\le a/A$. Put $W(z)=(1+4\sin^2(\ell z/2)/(A\ell)^2)^{-1}$, of modulus comparable to $(1+x^2/A^2)^{-1}$. For sufficiently small $a>0$ and each fixed $j\ge1$,

$$
 \Re s(z)\ge c\left(e^{-\lambda A/5}+\ell^{-1}\sum_k S_v(x+2\pi k/\ell)\right),
 \qquad
 |s\,\partial_v^j(1/s)|+|\partial_v^j\log s|
 \le C_j A^{N_j}|W(z)|^2. \tag{9}
$$

Indeed before cutting, the covariance sum equals $\ell^{-1}\sum_k S_v(z+2\pi k/\ell)$ by Poisson summation and analytic continuation. The cut error with any fixed number of derivatives is $O_j(\ell^{-1}e^{-\lambda A})$ by convolving the kernel tail bounds with exponential weights. Split the aliases at real frequency magnitude $C_0 A$. Beyond this, (8) and spectral exponential decay bound the summed tail and derivatives by $C_j\ell^{-1}e^{-c C_0 A}$. With large fixed $C_0$, even after multiplication by $|W|^{-2}\le C(1+\ell^{-4})$ these errors are negligible compared with the added variance. Below the split the logarithmic frequency derivative bound in (8) permits a relative change at most $1/4$ from the real axis by choosing $a$ small. This proves the real-part bound. Derivative ratios have polynomial size by (8), with $|W|$ bounded below when a low alias exists. Applying the reciprocal and logarithm rules proves (9).

## 8. Derivative bounds, convergence and sign

For completeness, differentiate at fixed data on the full circle, integrating the Gaussian density over the first $n$ positivity constraints. Each log-density derivative of order $j\ge1$ is the sum of a constant $-\partial_v^j\log\det\Sigma/2$ and a quadratic form $-Y^\top(\partial_v^j\Sigma^{-1})Y/2$. Write $A^N$ for a polynomial bound whose power may depend on derivative and moment orders. For $n\ell\ge1$ the discrete frequency mean of $|W|^2$ is $O(A\ell+1/m)=O(A\ell)$ by integral comparison. Thus the determinant term costs at most $Cm\ell A^N$. Factor the quadratic form using two real even multipliers on the data,

$$
 W/\sqrt{s},\qquad s\,\partial_v^j(1/s)/(W\sqrt s).
$$

The quadratic form is a sum of sitewise products of these filtered vectors. Each filtered entry has unconditional variance at most $C\ell A^N$ by (9). The multipliers are analytic and bounded by $e^{CA}$ on the smaller strip by (9) and the variance floor. Contour shifting and summing period copies bound circular coefficients at physical distance $r$ by $C e^{CA-cr/A}$, since the circumference exceeds $20A$.

The tilt estimate gives uniformly bounded conditional $L^p$ norms of $Y_i$ for every fixed finite $p$ by covariance decay. Therefore truncating either filter at physical distance $D\ge C_* A^2$ costs at most $C(A/\ell)e^{CA-cD/A}\le C\sqrt\ell\,e^{-c'D/A}$ in conditional or unconditional $L^p$, choosing $C_*$ large. The retained part at $C_*A^2$ has conditional norm $O_p(\sqrt\ell A^N)$ by the tilt estimate, since only $O(A^2)$ unit intervals contribute to the mean and its unconditional standard deviation has this bound. In detail, for $D=C_*A^2$ the retained filter has covariance zero with $Y_j$ at circular distances greater than $D+2A$. Within that range, apply Cauchy–Schwarz to each covariance and sum the tilt identity using the bound on $\sum b_j$ per unit interval. Thus each site product has norm $O_p(\ell A^N)$ and can be localized within noise radius $D+A$ at a further cost $O_p(\ell A^N e^{-c'D/A})$. Here the norm estimates are deterministic.

For fixed $k\ge2$ the conditional joint cumulant of $k$ site products with largest circular separation $r$ is bounded by

$$
 C_k\ell^k A^N e^{-c_k r/A^2}.
$$

For $r=O_k(A^2)$ this follows by Hölder. Otherwise choose a pair at distance $r$. Each arc between them contains a gap of length at least $r/k$ between successive sites. Truncate all filters at $r/(10k)$ and split into the two groups separated by those gaps. In the partition formula for the cumulant replace every mixed moment by the product of its two group moments. The resulting cumulant is zero by independence in that replacement. Equation (7), Hölder and the localization bound control the errors by the displayed estimate. Summing with one site fixed costs a factor $O_k((A^2/\ell)^{k-1})$, since $r$ dominates the mean distance from that site to the others. Hence the cumulants of full log-density derivatives cost $O(m\ell A^N)$, also true at order one.

By differentiating the log integral, each derivative of the log probability is a finite linear combination of precisely these cumulants. This follows by expanding the conditional log moment generating function of the log-density difference at the current parameter. All finite-dimensional differentiations are justified by Gaussian domination. Dividing by $n\ell$ and using $m/n\le C(1+A)$ gives a polynomial bound in $A$ at every fixed order. Passing $n\to\infty$ by compactness using one more derivative shows that $P_A$ has the same bounds.

Finally $P_{A+1}-P_A$ is exponentially small in supremum norm by Section 5 and polynomially bounded in every fixed derivative norm. For derivative order $k$, a one-sided Taylor stencil with $k+1$ nodes of step $s=e^{-cA/(k+1)}$ bounds its derivative by $C_k(s^{-k}e^{-cA}+s A^N)$, summable in $A$. Thus $P$ is smooth at zero. Evenness gives a smooth one-sided $F(u)=P(\sqrt u)$ there. For example $P'(v)/v=\int_0^1 P''(tv)\,dt$ is smooth and even, and the argument can be iterated for successive $u$ derivatives.

Taylor expansion gives (2). With $u=1/d$ the exact identity

$$
 d^{3/2}\theta''(d)=-F(u)/4+uF'(u)+u^2 F''(u)
$$

now tends to $-c_\infty/4<0$, proving (1) for all $h>0$ by the same double integration as in Section 4.

The proof supplies no numerical threshold $d_0$ and leaves the global conjecture open. The accompanying [checks](check.py) test the spectral representation, the score differentiation, the rescaled moving average and the scaling algebra. They do not estimate the persistence exponent.

## Reproduction

Run `python -B -I -X utf8 check.py` from this directory with Python 3.14 and assertions enabled. Only the standard library is required. Compare with the [saved output](check_output.txt). See the [work log](log.md) for the checks and their scope.
