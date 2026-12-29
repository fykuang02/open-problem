# A strict dissipation gap from a nonlinear remaining-time test

Partial result for [PC-11484](https://openrsi.foundation/openrsi-physics/#commons/p/PC-11484)

Feng-Yuan Kuang, Huazhong University of Science and Technology

For the alternating renewal benchmark at $q=1/20$ the unrestricted exact-law cost satisfies

$$
\boxed{V(P_{1/20})>2.4736379.}
$$

The improvement over the general lower certificate of [#7388](https://github.com/OpenRSI-Foundation/physics-commons/issues/7388) and [#7582](https://github.com/OpenRSI-Foundation/physics-commons/issues/7582) is at least $133/40000$ in entropy per time. More generally I prove a strictly positive additional term at **every** $0<q<1$. This applies even if only the four specified visit statistics are matched. There is no bound on dimension or rates. The optimum and its finite attainment remain open.

## Data and comparison

Use natural log and $k_B=1$. The observed law in [Aznagulov](https://arxiv.org/abs/2609.14623) has independent alternating visits. Put $s=1+q$, $w=1+q+q^2$. The $A$ duration is exponential with rate $s$ and the $B$ duration has Laplace transform

$$
\widehat f(p)=\frac{(2q/s)p+w}{p^2+2sp+w}.
$$

This law is invariant under time reversal by the uniformly positioned origin in a length-biased visit and the independent visits to either side. A uniform three-site ring with clockwise rate one and reverse rate $q$ realizes it by merging two sites into $B$. The killed two-site generator has diagonal $-s$ and off-diagonals $1,q$, with entrance weights $(1,q)/s$ in that order. See [Dieball and Godec](https://arxiv.org/abs/2412.02675) for the underlying coarse observation question.

The [earlier joint certificate](https://github.com/QingyunQian/OpenProblemHunter/blob/7a206e29fb4b5cf8125451ea784373bd268a73c6/problems/PC-011484-result/proof.md) uses the internal Dirichlet energy of the conditional remaining time and a boundary inequality. [Chen's results](https://github.com/Schuture/physics-commons-solutions/tree/41b92f83148b813b2fd86d1d8f755cc83b38980a/swarm/PC-011484) include an upper example below 2.732016 and a stronger lower bound on a restricted spectral branch. I impose no such branch condition. The new point is that near equality would concentrate boundary lifetimes near two distinct values while forcing currents through the intervening interval. Testing the generator against a tent function makes these requirements quantitatively incompatible.

## 1. A sum of residuals

Let $d=(1-q)/s$, $\alpha=d^2$, $x_0=\sqrt{1-\alpha}$, $c=1/(3+\alpha)$, $k=1/(2c)$. The stationary entry rate is $r=s/3$. Work internally in units of the mean $B$ duration $2/s$, keeping entropy **per visit** unchanged. Differentiating the transform twice and taking its large-$p$ limit gives normalized data

$$
\mathbb E\tau=1,\quad \mathbb E\tau^2/2=M=3c,\quad f(0+)=x_0^2.
$$

In any finite irreducible bidirectional realization let $a_i,b_i$ be the fractions of entrances and exits at $i\in B$, and $\beta_i$ the stationary time there per visit, in these units. Write $S$ for the killed generator, $u=(-S)^{-1}\mathbf1$. Let $L_{ij}=\beta_i S_{ij}$ for distinct internal states. The killed law is transient. Stationarity and integration of $a e^{St}\mathbf1$ give

$$
a=-\beta S,\quad b_i=\beta_i(-S\mathbf1)_i,\quad
\sum\beta_i=1,\quad au=1,\quad\beta u=M,\quad
\sum a_i b_i/\beta_i=x_0^2 .
$$

For a single orientation of each internal edge define $K=(L_{ij}+L_{ji})/2$, $v=(L_{ij}-L_{ji})/(2K)$, $J=2Kv$, $\Delta u=u_i-u_j$. Write $T=(a+b)/2$, $\delta_i=(a_i-b_i)/(2T_i)$ where defined and zero elsewhere, $x_i=\sqrt{1-\delta_i^2}$. All sums over edges below count each once. Boundary log-sum and the exact internal entropy give

$$
\sigma/r\ \ge\ \mathbb E_T[4\delta\operatorname{atanh}\delta]+4\sum K v\operatorname{atanh}v .
$$

For $y=\mathbb E_Tu$, the current divergence at $i$ is $a_i-b_i$, so $\sum K v\Delta u=1-y$. Multiplying $-Su=\mathbf1$ by $\beta_i u_i$ and summing gives $D=\sum K(\Delta u)^2=M-\mathbb E_Tu^2$ after combining the divergence term with killing. Use the following nonnegative quantities

$$
R^2=\mathbb E_T[((u-M)/c-\delta)^2],\quad
X^2=\mathbb E_T[(x-x_0)^2],\quad B_0^2=\sum (T_i x_i-x_0\beta_i)^2/\beta_i ,
$$
$$
P^2=\sum K(v-k\Delta u)^2,\qquad Q^2=\sum K v^4.
$$

Put $\epsilon=\sigma/r-4d\operatorname{atanh}d-2\alpha$. Then

$$
\boxed{\epsilon\ge R^2+\tfrac73 X^2+3B_0^2+4P^2+\tfrac43 Q^2.} \tag{1}
$$

Indeed $4\sum K v^2=4P^2+8k(1-y)-4k^2D=4P^2+R^2+3\alpha-\mathbb E_T\delta^2$ by expansion, using $\mathbb E_T\delta u=1-y$. The internal remainder is at least $4Q^2/3$. For the boundary after subtracting $\delta^2$ use $\phi(x)=4z\operatorname{atanh}z-z^2$ with $z=\sqrt{1-x^2}$. Its derivative is at most $-6x$ since the derivative of $4\sqrt t\operatorname{atanh}\sqrt t$ is at least four. Also

$$
\phi''(x)=2+4(z/(1-z^2)-\operatorname{atanh}z)/z^3\ge14/3
$$

by the positive series and continuity at $z=0$. The onset density gives $B_0^2=2x_0(x_0-\mathbb E_T x)$. The tangent bound with the quadratic remainder proves (1). In particular the boundary cost alone is at least $4d\operatorname{atanh}d$ by the same convexity argument on $\phi(x)+1-x^2$. Consequently

$$
\sqrt D\le c(\sqrt{2\alpha+\epsilon}+\sqrt\epsilon)=D_*(\epsilon)
$$

by the triangle inequality $k\sqrt D\le(\sum K v^2)^{1/2}+P$.

## 2. A test separating the putative equality points

Set $H=cd$, $\ell=1/H$, $g(t)=(1-\ell|t-M|)_+$, $F(t)=\int_M^t g(z)\,dz$. Write $g_i=g(u_i)$. The equation $-Su=\mathbf1$ tested with $\beta_i g_i$ reads

$$
\sum_i(\beta_i-b_i u_i)g_i
=\sum K\Delta u\Delta g+\sum J\Delta u\,(g_i+g_j)/2.
$$

Replacing the first term on the right by $\sum J\Delta g/(2k)=\mathbb E_T\delta g/k$ costs at most $\ell P\sqrt D/k$. In the second, replacing the trapezoid by $\Delta F$ costs at most

$$
\tfrac{\ell}{4}\sum |J|(\Delta u)^2
\le \tfrac{\ell\sqrt D}{2k}(P+Q).
$$

The factor $1/4$ comes from integrating $|t-1/2|$ on the unit interval against the derivative bound. For the inequality use $k|\Delta u|\le |v|+|v-k\Delta u|$, $|v|\le1$ and Cauchy. The new second term is $2\mathbb E_T\delta F(u)$. Thus

$$
2\mathbb E_T\delta F(u)
\le \sum(\beta_i-T_i)g_i+\mathbb E_T[(1-(1-\delta)u-\delta/k)g(u)]
+\tfrac{\ell\sqrt D}{k}(3P/2+Q/2). \tag{2}
$$

Choose $\eta_i=\operatorname{sign}\delta_i$ (either sign at zero) and $u_i^*=M+H\eta_i$. Define $A=(1+x_0)/d$ and $h=\|u-u^*\|_{L^2(T)}$. Then

$$
\||\delta|-d\|_{L^2(T)}\le A X,\quad h\le c(R+AX),\quad \|g(u)\|_{L^2(T)}\le\ell h .
$$

The first follows by factoring $\delta^2-d^2=x_0^2-x^2$. At $u^*$, $F=\eta H/2$ and $F'=0$. The left hand side of (2) is therefore at least $Hd-HAX-\ell h^2$. Split $x_0(\beta-T)=(x_0\beta-Tx)+T(x-x_0)$. The first term on the right is bounded above by $(B_0+X\ell h)/x_0$ using $0\le g\le1$. In its second term the coefficient at $u=M+c\delta$ is exactly $c(\alpha+\delta^2)$ and its deviation in $L^2(T)$ is at most $2cR$. We obtain

$$
Hd\le B_0/x_0+HAX+c(1+\alpha)\ell h+
\tfrac{\ell\sqrt D}{k}(3P/2+Q/2)
+\ell h(X/x_0+2cR+h). \tag{3}
$$

All terms on the right vanish with $\epsilon$ at fixed $q$. This rules out saturation even along sequences with unbounded dimension.

## 3. Numerical certificate and scope

For a test threshold $e>0$ set $h_0=c\sqrt{1+3A^2/7}$, $t=c^2(1+\alpha)\ell$,

$$
C^2=\frac{1}{3x_0^2}+t^2+\frac37(tA+HA)^2+\frac34(\ell D_*(e)/k)^2,\qquad
G=\ell h_0(\sqrt{3/7}/x_0+2c+h_0).
$$

If $\epsilon\le e$, (1) gives $h\le h_0\sqrt\epsilon$. Applying weighted Cauchy to the linear terms of (3) with $h\le c(R+AX)$ gives $Hd\le C\sqrt e+Ge$. For $q=1/20$, $e=19/2000$, the right side is below $0.212$ while $Hd>0.214$. This excludes every such realization, giving $V\ge r(4d\operatorname{atanh}d+2\alpha+e)$ on taking the infimum. The strict decimal in the introduction is rounded down. The improvement is per unit physical time, $re=133/40000$.

Run [check.py](check.py) with Python 3. It uses integer square roots for outward rational rounding and a positive partial series for $\log 20$. See [output](check_output.txt) and [research record](log.md). The calculation bounds the unrestricted infimum from below and does not settle the number of hidden states required to attain it.

## Reproduce the checks

From this folder run `python -B -X utf8 check.py` using Python 3 (standard library only). Compare with [check_output.txt](check_output.txt).
