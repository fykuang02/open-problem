# A zero-field rational test for the critical isotherm at two ratios

For a fixed positive shape $J$ in three dimensions let $G$ be the zero-field critical free two-point function, $G_\beta$ its subcritical version, and $M(h)$ the critical magnetization in a uniform positive field. All field and temperature parameters are coefficients in the log weight as in [Field counts](field-counts.md). Define
$$
 B(s)=\sum_{x:G(x)\ge s}G(x)^2 .
$$
We give a finite free-box test with a prescribed size at each threshold. It uses the previous [transition locator](../fixed-ratios/thermal.md) together with the magnetic estimates in this directory. No value of $\beta_c$, of a critical exponent or of a nonzero-field observable enters the test.

## 1. A uniform estimate on the approach to criticality

For any small $t>0$,
$$
 0\le G(x)-G_{\beta_c-t}(x)\le C_J t^{1/3}
 \qquad\text{simultaneously for all }x.                         \tag{1}
$$
Here is the short proof of the $1/3$ power. A refinement below uses $1/2$.

First work in a translation-invariant periodic box at field $h>0$. Let $G_{\beta,h}$ denote the **raw** pair and $m_\beta(h)$ the mean, suppressing the volume. GKS and the GHS inequality for the truncated triple give
$$
 0\le \partial_h G_{\beta,h}(x)
     \le 2m_\beta(h)\partial_h m_\beta(h).
$$
Integration bounds the field correction by $m_\beta(h)^2$. For displacements with repeated endpoints the correction is zero. More information on this step is given in [the covariance argument](response.md).

For the temperature correction put $X=\sigma_0\sigma_x$, $U=\sigma_0+\sigma_x$, $Y=\sigma_a\sigma_b$, $V=\sigma_a+\sigma_b$. Both $U\pm X$ and $V\pm Y$ are increasing. See also the positive association argument in [Goel, proof of Lemma 3.3](https://hexagonmath.org/pdf/2612.04100v2#page=42). Add the FKG inequalities for $(U+X,V-Y)$ and $(U-X,V+Y)$ to obtain $\operatorname{Cov}(X,Y)\le\operatorname{Cov}(U,V)$. Sum over bonds and use concavity of the mean in $h$ to find
$$
 0\le \partial_\beta G_{\beta,h}(x)
 \le 4\Big(\sum_i J_i\Big)\partial_h m_\beta(h)
 \le 4\Big(\sum_i J_i\Big)m_{\beta_c}(h)/h
 \qquad(\beta\le\beta_c).
$$
Compare the two zero-field pairs by first adding $h$ at criticality, decreasing $\beta$ at this field and then removing $h$. The first change helps the upper bound by monotonicity. All estimates are uniform in $x$. Pass to infinite volume at each fixed $h,t,x$ by uniqueness, including at zero field at criticality by [Aizenman, Duminil-Copin and Sidoravicius, Corollary 1.4](https://arxiv.org/pdf/1311.1937#page=8). The bound is $M(h)^2+4(\sum_i J_i)tM(h)/h$. By [Field counts (2)](field-counts.md), $M(h)\le C_J h^{1/5}$. Taking $h=t^{5/6}$ proves (1). More generally a bound $M(h)\le C h^{1/D}$ with $D>1$ gives an error $O(t^{2/(D+1)})$ by choosing $h=t^{D/(D+1)}$.

For the smaller volumes below we use the stronger uniform error $O_J(t^{1/2})$ proved in [Regularity §§1–2](regularity.md). It comes from keeping one connected factor in the bond derivative. With only (1), use $t=8^{-n}/n$, $Q=n^2 8^n$ and $R=n^4 8^n$ and replace the final $n^{-1/2}$ error factor by $n^{-1/3}$.

## 2. Exact recipe in a free cube

Normalize $J_3=1$ by absorbing the common scale in $\beta$. For $n\ge1$ choose
$$
 s=2^{-n},\qquad t=4^{-n}/n,\qquad Q=n^2 4^n,\qquad R=n^4 4^n .
$$
For each $i$ take a rational input $r_i$ with $|r_i-J_i|\le 1/(2Q)$, with $r_3=1$, and set $a_i=\max(1,\lfloor Qr_i+1/2\rfloor)$ and $v_i=a_i/Q$. This gives error at most $1/Q$ and requires no exact rounding of an irrational strength. At integer step $k\ge0$ put
$$
 e^{2K_i(k)}=(1+2/Q^2)^{k a_i}.
$$
The common inverse temperature at shape $v$ is $k\ell$, where $\ell=(Q/2)\log(1+2/Q^2)=Q^{-1}+O(Q^{-3})$. It need never be evaluated.

Use the free cube $\Lambda_R=[-R,R]^3\cap\mathbb Z^3$. Find the first $k$ for which
$$
 \Phi_R(k)=\sum_{x\in\Lambda_R,\ y\notin\Lambda_R,\ x\sim y}
    \tanh K_{xy}(k)\ G_{\Lambda_R,k}(0,x)\ge1 .
$$
This terminates since the limit is the number of exiting edges, greater than one. For any initial scale with $k\le n$ return $T_n=1$. Otherwise set
$$
 g_n(x)=G_{\Lambda_R,k-n}(0,x),\qquad
 T_n(J)=\sum_{x\in\Lambda_R:\ g_n(x)\ge s}g_n(x)^2 .             \tag{2}
$$
All operations are rational. For example, after a constant normalization each spin configuration has weight the product of $e^{2K_i}$ over its aligned bonds. The origin contributes one to (2). This is a finite criterion with very large volumes.

## 3. Why this approximates a critical quantity

The [root estimate (4)](../fixed-ratios/thermal.md) gives $k\ell=\beta_c(v)+O_J((\log R)^2/R+1/Q)=\beta_c(v)+O_J(t/n)$. Constants are uniform on a compact positive neighbourhood. Homogeneity and coordinate monotonicity of $\beta_c$ give $\beta_c(v)=\beta_c(J)+O_J(1/Q)$. Since $n\ell=t+O(n/Q^3)$, the evaluated vector $(k-n)\ell v$ lies componentwise between $(\beta_c(J)-2t)J$ and $(\beta_c(J)-t/2)J$ for all large $n$. In particular the initial exception disappears.

Extend $g_n$ by zero outside the cube. By GKS it is at most $G$. It dominates the corresponding free-cube row at $(\beta_c(J)-2t)J$ inside the cube. For this latter parameter the entire missing sum is bounded by $\Phi_R\chi$ by [the first-exit estimate](../fixed-ratios/current.md), which includes interior targets. With $Z=\max_i\xi_i$ the [thermal bounds](../fixed-ratios/thermal.md) give
$$
 \Phi_R\chi\le C_J R^2 t^{-2}e^{-R/Z}
      \le C_J R^2t^{-2}\exp(-c_J n^2)=o(s),
$$
because $Z\le C_J t^{-1}\log(1/t)$ and $Rt=n^3$. All individual losses are nonnegative, including outside the cube. Together with [Regularity (1)](regularity.md) this proves
$$
 0\le G(x)-g_n(x)\le C_J s n^{-1/2}+o(s)=o(s)
 \quad\text{uniformly in }x.
$$
Thus for all sufficiently large $n$
$$
 \boxed{\quad \tfrac14 B(2s)\le T_n(J)\le B(s).\quad}           \tag{3}
$$
If $G(x)\ge 2s$, then $g_n(x)\ge G(x)/2\ge s$. No estimate on the number of sites in a thin threshold interval has been used.

## 4. Existence and transfer

Write $b_\pm$ for the lower and upper logarithmic powers of $B(s)$ in $1/s$. Let $p_\pm$ be the analogous powers of $N(s)=\#\{G\ge s\}$, and $P=\max(2,p_+)$. By $B(s)\ge\max(1,s^2 N(s))$ and [Field counts (7)](field-counts.md) we have
$$
 b_+=P-2,\qquad b_-\le p_-(1-2/P).
$$
For the upper bounds use any $p>P$ in the rearrangement estimate and then let $p\downarrow P$. Monotonicity of $B$ and (3) show that $\log T_n/(n\log2)$ has exactly the same two envelopes $b_-,b_+$. Constant factors and a shift by one scale do not change their values.

In the convention $\delta_\pm=\liminf,\limsup\ \log(1/h)/\log(1/M(h))$, [Field counts (1)](field-counts.md) now gives
$$
 \boxed{\quad\delta_+=3+2b_+,\qquad
 \delta\ \text{exists}\quad\Longleftrightarrow\quad
 \lim_n\frac{\log T_n}{n\log 2}=b\ \text{exists}.
 \qquad\delta=3+2b\ \text{in this case}.\quad}                  \tag{4}
$$
Indeed if $\delta$ exists then $\delta_-\le3+2b_-$ forces $b_-=b_+$. Conversely, if the two bubble powers coincide and $P>2$, then $P-2\le p_-(1-2/P)$ forces $p_-=P$. If $P=2$ both isotherm powers already equal three.

In particular, if the isotherm exponent exists at one fixed shape, its existence with the same value at another is **equivalent** to
$$
 \log\!\left(T_n(J^{(1)})/T_n(J^{(0)})\right)=o(n).              \tag{5}
$$
Without an existence input, (5) still transfers the upper isotherm power and the property of having an exponent. If both exponents exist and differ, the absolute log ratio divided by $n\log 2$ converges to half their absolute gap. This replaces a comparison of critical nonlinear magnetic responses by a comparison of zero-field sums on finite graphs. We have not proved (5) for arbitrary distinct shapes. Equation (4) concerns the critical isotherm. The ordered thermal magnetization exponent is a different quantity.
