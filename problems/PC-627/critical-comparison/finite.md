# A bounded zero-field statistic at the two critical points

Use [Profiles](profiles.md) and put $t=2^{-n}$, $n\ge1$. With the notation there define
$$
 S_J(t)=\sum_x G_J(x)^2\min\{1,(G_J(x)/t^2)^3\},\qquad
 H_J(t)=\int_0^1 \frac{v^3}{h_J(v)}\min\{1,(v/t)^6\}\frac{dv}{v}.
$$
Each shape is at its own critical point. Both expressions are finite by $N(s)\le C_Js^{-3}$ and [Profiles (1)](profiles.md). In the proof of [Profiles (2)](profiles.md) we can take the lower slope $l=0$ for this specific weight at the cost of a logarithm. For $u=v/\sqrt g\le1$ the weight ratio is at most $\min(1,(u/t)^6)$ since $g\le1$, with integral $1/6+\log(1/t)$ against $du/u$. The lower bound is unchanged. Thus for two arbitrary fixed shapes
$$
 \left|\log\frac{H_B(t)}{H_A(t)}-\log\frac{S_B(t)}{S_A(t)}\right|
 \le C+\log(1+\log(1/t)).                                        \tag{1}
$$
The constant is absolute. The next result replaces the right-hand ratio by a product of bounded rational factors. It also identifies what must be proved about their average.

## 1. A finite test with a relative error

Write $F_t(z)=z^2\min\{1,(z/t^2)^3\}$ for $z\ge0$. For each shape independently use the rational near-critical free row $g_m$ of [Transfer §§2–3](../layer-comparison/transfer.md), extended by zero outside its cube. At the initial exception in that recipe take the unit mass at the origin. In brief, take $m=3n+\lceil\log_2 n\rceil$, $R=m^4 4^m$, $Q=m^2 4^m$. Round $J_i/J_3$ to $a_i/Q$ within $1/Q$ using the rational inputs there. Use weights $e^{2K_i}=(1+2/Q^2)^{ka_i}$, locate the first integer $k$ with the free exit sum $\Phi_R\ge1$, and evaluate the row at $k-m$ if $k>m$. This uses no estimated transition point. Set
$$
 Z_{J,n}(u)=\sum_x F_u(g_m(x)),\qquad
 r_{J,n}=\frac{Z_{J,n}(t/2)}{Z_{J,n}(t)}\in[1,64].               \tag{2}
$$
Both sums use **the same row**. They are positive rational numbers. The interval in (2) follows term by term. Equivalently under weights proportional to $F_t(g)$, average the factor $F_{t/2}(g)/F_t(g)$ over positive entries. It is $64$ for $g\le t^2/4$, one for $g\ge t^2$, and $(t^2/g)^3$ between them.

For $u=t$ and $u=t/2$,
$$
 Z_{J,n}(u)/S_J(u)=1+O_J(n^{-3/2}).                              \tag{3}
$$
Indeed the uniform estimate in [Transfer §3](../layer-comparison/transfer.md), including the exponentially small missing row sum there, gives $0\le G-g_m\le \varepsilon=C_J t^3 n^{-3/2}$ for all large $n$. Here is a comparison for any two nonnegative rows $G,G'$ differing by at most $\varepsilon$, with superlevel counts both bounded by $C s^{-3}$. Set $z=\max(G(x),G'(x))$ and $y=\min(G(x),G'(x))$. If $z\ge u^3$ then
$$
 F_u(y)/F_u(z)\ge(y/z)^5,\qquad
 F_u(z)-F_u(y)\le 5\varepsilon u^{-3} F_u(z).
$$
This follows because $F_u(z)/z^5$ is nonincreasing. For $z<u^3$ both values are below $u^2$ and the absolute error is at most $5\varepsilon u^{-6} z^4$. The sum of $z^4$ in this second class is at most $4\int_0^{u^3} s^3(2Cs^{-3})\,ds=8Cu^3$. Hence
$$
 \left|\sum_x F_u(G(x))-\sum_x F_u(G'(x))\right|
 \le 5\varepsilon u^{-3}\left(8C+\sum_x F_u(G(x))+\sum_x F_u(G'(x))\right).
$$
For $G'=g_m\le G$ use the weak cubic count bound and the contribution of one at the origin. This proves (3) and makes the errors summable over $n$.

Apply the same estimate with the [uniform correlation estimate](../layer-comparison/regularity.md) on a compact normalized shape square to get
$$
 \frac{|S_J(t)-S_{J'}(t)|}{S_J(t)+S_{J'}(t)}
 \le C t^{-3}\|J-J'\|_\infty^{1/2}.                               \tag{4}
$$
The infrared constant is uniform on the square. In particular there is no loss of threshold for perturbations $o(t^6)$. The scale in (4) shrinks with $t$.

## 2. What the bounded factors recover

With $D_n=16^{-n}N(4^{-n})$ and $S_n=S_J(2^{-n})$,
$$
 1\le S_n,\quad D_n\le S_n\le
 16\sum_{i\ge1} 2^{-6(i-1-n)_+}D_i .                             \tag{5}
$$
For the upper bound partition into the same bins as [Profiles (5)](profiles.md). In particular $S_n\le C_J 2^{2n}$ since $D_i\le C_J2^{2i}$.

Let $\delta$ denote the limit of $\log(1/h_J(v))/\log(1/v)$ as $v\downarrow0$ if it exists. Then
$$
 \boxed{\quad
 \delta\text{ exists}\ \Longleftrightarrow\
 b=\lim_{N\to\infty}\frac{1}{N}\sum_{n=1}^N\log_2 r_{J,n}
 \text{ exists},\qquad \delta=3+b .
 \quad}                                                         \tag{6}
$$

By (3) the sum in (6) is $\log_2 S_{N+1}-\log_2 S_1+O_J(1)$. To see the equivalence, use the count criterion in [Field counts, Theorem 1](../layer-comparison/field-counts.md). It identifies existence with convergence of $\max(0,n^{-1}\log_2 D_n)$ to $\delta-3$ since monotonicity of $N$ brackets the intermediate thresholds. If this limit is $b\in[0,2]$, sum (5) with $D_i\le C_\eta 2^{(b+\eta)i}$ for any small $\eta>0$. The matching lower bound uses $S_n\ge\max(1,D_n)$. Thus $n^{-1}\log_2 S_n\to b$.

Conversely suppose this last limit exists. For $b=0$ use $D_n\le S_n$. For $b>0$, fix $0<\theta<1/3$ and set $m=\lfloor(1-\theta)n\rfloor$. In (5) for $S_m$ the indices $i<(1-2\theta)n$ and $i>n$ give $o(S_m)$. Indeed use $D_i\le C_\eta2^{(b+\eta)i}$, $S_m\ge c_\eta 2^{(b-\eta)m}$ with $\eta$ sufficiently small relative to $\theta\min(b,6-b)$. The upper tail decays because $6>b$. Some remaining $D_i$ must exceed $c S_m/n$. Now $D_n\ge16^{-(n-i)}D_i$ by monotonicity of the count. This gives $\liminf n^{-1}\log_2 D_n\ge(1-\theta)b-8\theta$. Let $\theta\downarrow0$ and use $D_n\le S_n$. This proves (6).

## 3. Comparing fixed ratios

Equations (1)–(3) imply for any two fixed shapes, with no exponent hypothesis,
$$
 \left|\log_2\frac{H_B(2^{-N-1})}{H_A(2^{-N-1})}
 -\sum_{n=1}^N\log_2\frac{r_{B,n}}{r_{A,n}}\right|
 \le C_{A,B}(1+\log(N+1)).                                        \tag{7}
$$
If $\delta_A$ exists, existence and equality at $B$ are equivalent to the sum in (7) being $o(N)$. In particular agreement up to $o(1)$ in log factors outside a set of scales of density zero suffices. If both exponents exist with $\Delta=\delta_B-\delta_A>0$, then for every $0<\eta<\Delta$ the scales with $r_{B,n}\ge2^\eta r_{A,n}$ have lower density at least $(\Delta-\eta)/(6-\eta)$. Indeed the log ratio is bounded above by $6$ on those scales and by $\eta$ elsewhere. The same lower fraction holds within each moving band $\lfloor aN\rfloor<n\le N$ for fixed $0<a<1$, in the limit inferior, by subtracting partial sums.

The reduction isolates a bounded comparison whose systematic bias would have to persist at positive density. It does not prove that the bias vanishes. The finite sizes are meant to specify a mathematical test and can be much too large for enumeration.
