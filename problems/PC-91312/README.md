# A two-endpoint phase bound for two-gap erasure

Feng-Yuan Kuang (Huazhong University of Science and Technology)

[PC-091312](https://openrsi.foundation/openrsi-physics/commons/p/PC-091312/) · [Research record](log.md) · [Check](check.py) · [Output](check_output.txt)

Codex assisted with derivation, source comparison, drafting and verification. Priority is not claimed.

## Result

In the units of PC-091312, for arbitrary size-dependent gaps, multiplicities and joint unitaries obeying the specified $n^{-4}$ error constraint,
$$
 \liminf_{n\to\infty} L_2(n)\ \ge\ 0.6580 .
$$
[Zhang and Cui, §§2–5](https://github.com/DelicateNorman/two-gap-erasure/blob/80aab1cfa836b08a02a11ab8c29e885b3fd8df29/proof.md), denoted ZC, give $0.6485$. [#13500, Eq. (4)](https://github.com/ZZongzheng0918/OpenRSI-Physics/blob/a3ee7fa4bbd15526672c49b9cdb249227bf43a4e/SOLUTION.md) already establishes convergence via a size-independent optimization. This lower estimate applies to that infimum without optimizing its templates. The distinct interacting-bath setting is discussed by [Lipka-Bartosik and Perarnau-Llobet](https://arxiv.org/abs/2411.00944).

### Imported reduction

Take a sequence attaining a finite lower limit with near optimizers. We invoke ZC (5)–(10) and §5 up to the scalar optimization, recording here all needed conclusions. Put $b=\log 2$, $A$ the limiting thermal energy variance per spin, $w=1/A$, $B=b\sqrt w$. There is a limiting rescaled log-likelihood $T$ and standard normal $Z$ with $\mathbb E[T\mid Z]=BZ$. Set $R=(T-BZ)/B$, $e=\mathbb E R^2$. The cost is bounded below by $b^2w(1+e)/2$. Infinite second moment needs no further argument.

After a shortest-vector extraction there are real $s=Bu$ and $h=H_0^2\ge0$ such that
$$
 v=s^2/4,\qquad X=h+v\le (2\pi^2 b/\sqrt3)(0.526 w-1).
$$
Here $u$ is the limiting baseline frequency divided by $\sqrt n$. The limiting unit phase $V$ is a deterministic rotation of $\exp(i\sqrt h\,Y)$ with $Y$ standard normal independent of $Z$. In particular $|\mathbb E V|=\exp(-h/2)$. We use $\exp$ below to avoid confusing the variance $e$ with Euler's number.

### Improving the resonance estimate

First suppose $s\ne0$. Put $W=V\exp(isR)$. For $m=1,2$,
$$
 \mathbb E(W^m\mid Z)=\zeta^m\exp(-imsZ)\mathbb E V^m,\qquad |\zeta|=1.
$$
Indeed use ZC (6) at $m t_n+\lambda/\sqrt{nA_n}$, with $t_n$ the same extracted baseline, $\exp(-it_n b)\to\zeta$. The limiting input phase is $V^m\exp(i\lambda Z)$, the work factor tends to $\exp(imuT)$ and the real likelihood factor tends to one in $L^1$ by the vanishing total variation in ZC §2. Fourier uniqueness in $\lambda$ gives the identity. Thus both endpoint second harmonics have conditional modulus $\exp(-2h)$.

Project the chord $W-V$ onto the direction of its conditional mean, choosing any measurable unit direction at zeros. Writing the starting angle relative to that direction as $a$, the projected chord is $sR\,d$, where $d=-\int_0^1\sin(a+t sR)\,dt$. By Jensen and the trapezoid error bound for $\sin^2$ (second derivative bounded by 2),
$$
 d^2\le \tfrac12[\sin^2 a+\sin^2(a+sR)]+s^2R^2/6,\qquad d^2\le1.
$$
If $m_Z=\mathbb E(R^2\mid Z)$, conditional Cauchy therefore gives
$$
 \exp(-h)|\zeta\exp(-isZ)-1|^2/s^2
 \le m_Z\,\min\{1,(1+\exp(-2h))/2+s^2m_Z/6\}.
$$
**The quadratic right side cannot be averaged by replacing $m_Z$ with $e$.** We instead use a weighted estimate. For $D=|\mathbb E(W-V\mid Z)|/|s|$, Cauchy applied to $\mathbb E[D R d]$ yields
$$
 (\mathbb E D^2)^2\le e\left[\frac{1+\exp(-2h)}2\mathbb E D^2
 +\frac23\exp(-h)e\right]
$$
because $s^2D^2\le4\exp(-h)$. Also $e\ge\mathbb E D^2\ge\exp(-h)A_v$ where $A_v=(1-\exp(-2v))/(2v)$. Hence
$$
 e\ge \exp(-X)\frac{1+v^2/6}{(1+\exp(-2h))/2+2e/(3A_v)}
$$
using $\exp(v)A_v=\sinh(v)/v$. The unweighted estimate always gives $e\ge\exp(-X)(1+v^2/6)$.

If $s=0$, apply the identity preceding ZC (9). After rotating $V$ to have positive mean, the centered conditional covariance $\mathbb E[(V-\mathbb E V)R\mid Z]$ equals $\exp(-h/2)(c+z_0 Z)$ with constant $c$ and $|z_0|^2\ge81/82$ (the finite resonant frequency has modulus above 9, or the limit is infinite). Project onto the direction of this covariance. Its real phase variance is at most $(1+\exp(-2h))/2$ and in fact at most $(1-\exp(-2h))/2$ since the principal variances are $(1-\exp(-h))^2/2$ and $(1-\exp(-2h))/2$. Thus $e\ge (162/82)\exp(-h)$, with $h=0$ impossible.

### Certified scalar bound

For $X\ge1.65$ we obtain $e\ge 1.17\exp(-X)$. For $v\ge1.01$ this follows directly. Otherwise assume the contrary. In the displayed denominator substitute $h\ge1.65-v$, $e<1.17\exp(-1.65)$ and $A_v\ge\exp(-v)(1+v^2/6)$. The attached rational check verifies on steps of $0.01$ that the ratio is at least 1.17 throughout this range. For $X<1.65$ simply use $e\ge\exp(-X)$.

Finally $w\ge(1+X/7.9)/0.526$ since $2\pi^2 b/\sqrt3<7.9$. The check bounds $b^2(1+X/7.9)(1+c\exp(-X))/1.052$ below by **0.6580** for $0\le X\le4$ using the two values $c=1,1.17$ and rational intervals. Above 4 the first factor suffices. The elementary bounds on $b$ follow from the positive series for $2\operatorname{atanh}(1/3)$. One may use $\pi<355/113$ and $\sqrt3>1.73205$. This leaves substantial room between the lower and upper estimates.

## Running the archived check

From this directory run `python -B -X utf8 check.py` with Python 3. Compare standard output with [check_output.txt](check_output.txt).
