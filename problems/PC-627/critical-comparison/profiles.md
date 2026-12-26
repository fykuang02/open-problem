# Comparing two critical isotherms through their zero-field correlations

Use the nearest-neighbour ferromagnet on $\mathbb Z^3$ with one term $\beta J_i\sigma_x\sigma_{x+e_i}$ per undirected bond, $J_i>0$, $\sigma_x=\pm1$, and uniform field term $h\sum_x\sigma_x$. For each $J$ work at its **own** $\beta_c(J)$. Let $G(x)$ be the zero-field critical correlation with the origin, $N(s)=\#\{x:G(x)\ge s\}$, and $M(h)$ the critical mean. Denote the inverse of the positive-field curve by $h_J(v)$, $0<v<1$. Existence and uniqueness follow as in [the fixed-mean argument](precision.md#3-comparison-at-prescribed-magnetization-after-retuning). Suppress $J$ in formulas for one shape. Set
$$
 R(v)=\frac{v^3}{h_J(v)},\qquad D(v)=v^4 N(v^2).
$$
Neither of these functions is assumed monotone.

Our comparison has two versions. Section 2 applies to **every pair** of shapes and compares weighted ratios with absolute constants. Section 3 compares the unsmoothed curves, under a growth assumption only on the reference curve. Neither result by itself controls how much the zero-field correlations change on moving a fixed distance in shape space.

## 1. A pointwise upper bound without a logarithmic factor

For $0<v<1$ we have
$$
 \boxed{
 v^2\sum_x (G(x)-v^2)_+
 \ \le R(v)\ \le
 2^{17}\sum_x G(x)^2\,\Psi(v/\sqrt{G(x)}) ,
 \qquad
 \Psi(u)=\exp\!\left(-\frac{[(u^2/256)^{1/6}-1]_+}{4}\right).
 }                                                               \tag{1}
$$
Zero terms may be omitted. In particular $R(v)\ge v^4 N(2v^2)$.

**Lower bound.** In any finite free box the mean at the origin in uniform field $h$ is concave by GHS and vanishes at zero. Its derivative is the sum of the connected correlations and is at most the mean divided by $h$. Set $h=h_J(v)$. All site means in this box are at most $v$ by GKS and exhaustion. Raw correlations increase in field by GKS. Connected correlations are nonnegative by FKG. Hence the row sum is at least the sum of the positive parts of the zero-field free row minus $v^2$ term by term. Pass to the limit by monotone convergence and multiply by $v^2$.

**Upper bound.** We use the following finite-graph input, proved in [Field counts §§3–4, (14)](../layer-comparison/field-counts.md) by the marked-current method of [Li, Mei and Xia, §5](https://arxiv.org/pdf/2612.27027v2#page=22) and the four-current estimate of [Huang](https://hexagonmath.org/pdf/2612.01421v1#page=5). In a finite free cube with field $z>0$ on all vertices, let $Y(z)$ be its average mean, $X=Y'$, and $B(s)=\sum_{G(x)\ge s}G(x)^2$ with the infinite zero-field row. For any $s>0$,
$$
 (zX)^4\le16 zY\big[B(s)+sX\big].
$$
For $0<z\le b=h_J(v)$ we have $Y(z)\le v$. At least one of the terms on the right accounts for half the left side. In either case
$$
 Y'(z)\le (32vB(s))^{1/4} z^{-3/4}+(32vs)^{1/3}z^{-1}.
$$
Set $t=\log(b/z)$ and choose a **varying** cutoff $s_t=v^2/[256(1+t)^6]$. The second term now integrates from $0$ to $b$ to exactly $v/2$. The integral of the first term is
$$
 (32vb)^{1/4}\int_0^\infty e^{-t/4}B(s_t)^{1/4}\,dt .
$$
At fixed $b>0$ the average $Y(b)$ tends to $v$ by uniqueness in positive field and the vanishing boundary fraction, as in [Field counts §5](../layer-comparison/field-counts.md). Thus the displayed quantity is at least $v/2$. Hölder's inequality with total weight $4$ gives
$$
 (v/2)^4\le 32 vb\cdot4^3\int_0^\infty e^{-t/4}B(s_t)\,dt.
$$
By Tonelli the last integral is $4\sum_x G(x)^2\Psi(v/\sqrt{G(x)})$. This proves (1). The weak cubic bound $N(s)\le C_J s^{-3}$ from [Field counts (6)](../layer-comparison/field-counts.md) ensures finiteness. No infinite-volume field derivative is needed.

## 2. A two-sided comparison at all scales

Let $w:(0,1]\to(0,\infty)$ be measurable. For some $0<l\le L<\infty$ assume
$$
 (y/x)^l\le w(y)/w(x)\le (y/x)^L\quad(0<x\le y\le1).
$$
Define
$$
 \mathcal H_J(w)=\int_0^1 R(v)w(v)\frac{dv}{v},\qquad
 \mathcal S_J(w)=\sum_x G(x)^2 w(\sqrt{G(x)}).
$$
With constants independent of $J$ and of the normalization of $w$,
$$
 c_L\,\mathcal S_J(w)\le\mathcal H_J(w)\le C_{l,L}\,\mathcal S_J(w),\qquad
 c_L=\frac{3\log 2}{64\cdot4^L},\quad
 C_{l,L}=2^{17}\left[\frac1l+\int_1^\infty u^{L-1}\Psi(u)\,du\right].       \tag{2}
$$
Indeed, in the lower bound in (1), for an entry $g=G(x)$ integrate over $\sqrt g/4\le v\le\sqrt g/2$. There $v^2(g-v^2)\ge3g^2/64$. In the upper bound put $u=v/\sqrt g$ and use $w(v)\le w(\sqrt g)u^l$ for $u\le1$ and $w(v)\le w(\sqrt g)u^L$ otherwise. Sum by Tonelli. Both sides may be infinite.

In particular, whenever these quantities are finite, **two independently retuned shapes** obey
$$
 \boxed{\qquad
 \frac{c_L}{C_{l,L}}\,\frac{\mathcal S_{J'}(w)}{\mathcal S_J(w)}
 \le\frac{\mathcal H_{J'}(w)}{\mathcal H_J(w)}
 \le\frac{C_{l,L}}{c_L}\,\frac{\mathcal S_{J'}(w)}{\mathcal S_J(w)} .
 \qquad}                                                         \tag{3}
$$
For instance $w(v)=\min\{(v/t)^6,(v/t)^\lambda\}$, $0<\lambda\le6$, gives finite quantities for every $0<t\le1$. The small-entry summand is then $g^5/t^6$. No scale shift appears in (3). A separate [finite-box version](finite.md) includes the endpoint $\lambda=0$ with a logarithmic loss.

With $w(v)=v^{2p-4}$ for $p>2$, change variables by layer cake, using $M(h)^q=\int_0^{M(h)}q v^{q-1}dv$ with $q=2p-1$. This gives
$$
 \int_0^\infty M(h)^{2p-1}\frac{dh}{h^2}
 =(2p-1)\mathcal H_J(w)\asymp_p \sum_x G(x)^p.                     \tag{4}
$$
In particular integrability at the threshold itself transfers whenever $p>2$. Taking $w(v)=v^{2p-4}(A+\log(1/v))^\alpha$ with $A>1+|\alpha|/(p-2)$ compares the corresponding logarithmically weighted inverse-field integral and correlation sum by (2), since the logarithmic derivative of $w$ lies between $p-2$ and $3(p-2)$. The restriction $l>0$ in (2) matters for a uniform upper constant.

## 3. Pointwise comparison with one regular reference

Write $v_n=2^{-n}$, $R_n=R(v_n)$ for $n\ge1$ and $D_n=D(v_n)$ for $n\ge0$. Equation (1) gives
$$
 D_n\le16 R_{n+1},\qquad
 R_n\le 2^{17}\sum_{j\ge0} D_{j+1}\,16\,\Psi(2^{j-n}).           \tag{5}
$$
For the second bound partition the entries into $v_{j+1}^2<g\le v_j^2$. Each contributes at most $v_j^4\Psi(2^{j-n})$. For the first bound use $2v_{n+1}^2\le v_n^2$.

Suppose at a reference shape $A$ the numbers $w_n=R_n^A$ satisfy
$$
 c\,2^{\epsilon k}\le w_{n+k}/w_n\le C\,2^{Lk}
 \qquad(n\ge1,\ k\ge0)                                           \tag{6}
$$
with $\epsilon>0$. Finitely many initial terms only affect the constants. This includes $h_A(v)\asymp v^\delta(1+\log(1/v))^\alpha$ with $\delta>3$ and any real $\alpha$. Mere existence of the logarithmic exponent need not supply (6). Then $D_n^A\asymp w_n$, and for **any** other fixed shape $B$,
$$
 \begin{aligned}
 h_B(v)\gtrsim h_A(v)\ \text{for small }v
 &\quad\Longleftrightarrow\quad N_B(s)\lesssim N_A(s)\ \text{for small }s,\\
 h_B(v)\asymp h_A(v)\ \text{for small }v
 &\quad\Longleftrightarrow\quad N_B(s)\asymp N_A(s)\ \text{for small }s .
 \end{aligned}                                                     \tag{7}
$$
The constants may depend on the pair. There is no regularity hypothesis at $B$.

**Proof.** For any shape, $D_n\lesssim w_n$ if and only if $R_n\lesssim w_n$. One direction uses the shift in (5) and the bounded one-step growth of $w$. For the other use the sum in (5). Once divided by $w_n$, the part with $j+1\le n$ is bounded by a summable geometric sequence by the lower growth in (6). For $j+1>n$ the upper growth in (6) is beaten by $\Psi(2^{j-n})$, which decays faster than any exponential in $j-n$. The single $D_0$ is harmless.

If $R_n\asymp w_n$, these two tails outside $|j+1-n|\le K$ can be made smaller than half the lower bound for $R_n/w_n$ by one fixed $K$. Hence for each large $n$ some $i$ with $|i-n|\le K$ has $D_i\gtrsim w_i$. Apply this with center $n-K$ so that $n-2K\le i\le n$. Monotonicity of $N$ gives $D_n\ge16^{-(n-i)}D_i\gtrsim w_n$. Conversely $D_n\asymp w_n$ implies the lower bound on $R_n$ from $D_{n-1}\le16R_n$. This proves comparability first at $A$ and then the two tests at $B$. Between consecutive levels use monotonicity of $N,h_J$ and the bounded step ratios at $A$. This proves (7).

For example, for $\delta>3$ this identifies $h_J(v)\asymp v^\delta(1+\log(1/v))^\alpha$ with $N_J(s)\asymp s^{-(\delta+1)/2}(1+\log(1/s))^{-\alpha}$. The same argument works with the corresponding explicit sequence $w_n$ in place of a reference model. These results do not establish a common power or a common logarithmic correction for the actual three-dimensional shapes.
