# Localization and a uniform bound on the singular values

Write $\|Z\|_p^p={\rm Tr}(|Z|^p)$ with $|Z|=(Z^T Z)^{1/2}$. We use (1)–(3) of [frames.md](frames.md) and (4)–(6) of [dissipation.md](dissipation.md). All constants below may depend on $J/\gamma$ and the window regularity bound, and on the fixed exponents when used. They are independent of size, time and position.

## W1. A deterministic localization lemma

Suppose the real symmetric matrix $X$ has all its nonzero entries in $D\times D$ with $|D|=d$. At any orthogonal frame, for every $s>0$,
$$
 \sum_{j\in D}(A_j+B_j)\ge {\cal N}_s,\qquad
 {\cal D}\ge {\cal N}_s^2/(2d). \tag{7}
$$
The occupied and empty projectors need not preserve the support of the window. The second inequality follows from the first by Cauchy–Schwarz.

Let $U_D,V_D$ be the restrictions to these rows and change coordinates within $D$ to diagonalize $p=U_D U_D^T$. Then $V_D V_D^T=I-p$. Write $Y$ for the matrix of the restriction of $X$ in this basis. Set $g(Z)=Z(sI+Z)^{-1}$ and
$$
 M'=p^{1/2}Y(I-p)^{1/2}.
$$
The nonzero singular values of $M$ and $M'$ agree. Indeed polar decomposition gives $U_D=\sqrt p\,W_1$, $V_D=\sqrt{I-p}\,W_2$, where $W_i W_i^T$ are the two respective support projections. Then $M=W_1^T M'W_2$. Since $g(0)=0$ the sum of the two partial traces defining the left side of (7) is
$$
 {\rm Tr}\{p\,g(M'M'^T)+(I-p)\,g(M'^TM')\}.
$$
This also proves its invariance under the change of coordinates in $D$. It suffices to show
$$
 {\rm Tr}\,p\big(g(M'M'^T)-g(M'^TM')\big)\ge0 .
$$

First assume $0<p<I$, with boundary cases following by continuity in the displayed inequality. Put
$$
 T=\tfrac14\log(p(I-p)^{-1}),\qquad
 S=[p(I-p)]^{1/4}Y[p(I-p)]^{1/4}.
$$
Then $S=S^T$ and $M'=e^T S e^{-T}$. Take $\Pi(a)$ to be the projection onto the columns of
$$
 e^{a{\cal T}}\binom{S}{\sqrt{s}I},\qquad
 {\cal T}={\rm diag}(T,T),\qquad 0\le a\le1 .
$$
Right multiplication by $e^{-aT}$ gives the graph of $M_a=e^{aT}S e^{-aT}$ over $\sqrt{s}I$. The two diagonal blocks of the projection are $g(M_a M_a^T)$ and $I-g(M_a^T M_a)$. With ${\cal P}={\rm diag}(p,p)$, at zero ${\rm Tr}({\cal P}\Pi(0))={\rm Tr}\,p$ by symmetry. Differentiating the projection formula $W(W^TW)^{-1}W^T$ gives
$$
 \Pi'={\cal T}\Pi+\Pi{\cal T}-2\Pi{\cal T}\Pi .
$$
Using idempotence and symmetry,
$$
 \frac{d}{da}{\rm Tr}({\cal P}\Pi(a))
  =\sum_{i,l}({\cal P}_{ii}-{\cal P}_{ll})({\cal T}_{ii}-{\cal T}_{ll})
     |\Pi(a)_{il}|^2\ge0,
$$
since the entries of ${\cal T}$ are an increasing function of those of ${\cal P}$. Evaluation at one proves (7).

## W2. A comparison in the regularization parameter

Use a window of scale $n$. By (6), (7) and Jensen under the tilted law, for every fixed $0\le\theta\le\theta_0$ with $\theta_0>0$ sufficiently small,
$$
 \partial_\tau y\le \frac{C}{ns}-\frac{c}{n}(-s\partial_s y)^2,\qquad 0<s\le1 . \tag{8}
$$
With $T_*=1+\tau=1+\gamma t$ we claim
$$
 y(s,\tau)\le C\min\{s^{-1/2},T_* /(ns)\}. \tag{9}
$$
At time zero the diagonal $f$ has zero occupied-to-empty block in any occupation state. Hence $\|M_0\|_{\rm HS}^2\le C/n$ and its rank is at most $C'n$. Concavity gives
$$
 y(s,0)\le C'n\log(1+C''/(n^2s))
          \le C'''\min\{s^{-1/2},1/(ns)\}.
$$
Dropping the negative term in (8) gives the time-dependent estimate.

For the other estimate, $\Phi_1\le C{\cal N}_1$ by bounded operator norm, and $y\le\mathbb E_\theta\Phi_s$ by convexity of the log moment generating function in $\theta$. At $s=1$ inequality (8) thus gives a uniform scalar barrier by $\partial_\tau y\le(C-c'y^2)/n$. Now maximize $\sqrt{s}\,y(s,\tau)$ over $0<s\le1$. As $s\downarrow0$ this expression tends to zero uniformly in time for each fixed size, by the deterministic rank and operator-norm bounds. If it first reaches a sufficiently large constant $K$, it does so at positive time at an interior point of the $s$ interval. There $-s\partial_s y=y/2$ and $\partial_\tau y\ge0$. But (8) gives an upper bound of $(C-cK^2/4)/(ns)<0$. This proves (9).

## W3. Schatten estimates

For $1<p<2$ and $X_n=\|[P_t,f]\|_p^p$ we obtain
$$
 \log \mathbb E\exp(\eta_p X_n)
 \le C_p \min\{1,(T_*/n)^{p-1}\},\qquad \eta_p>0. \tag{10}
$$
Indeed the scalar beta integral gives
$$
 \|M\|_p^p=\frac{\sin(\pi p/2)}{\pi}\int_0^\infty s^{p/2-1}{\cal N}_s\,ds.
$$
Use ${\cal N}_s\le\Phi_s$ up to one, and ${\cal N}_s\le C\Phi_1/s$ above one by bounded operator norm. For the logarithm of the exponential moment of this sum of terms, use Hölder with normalized weights (an atom at one and density proportional to $s^{p/2-1}$ on $(0,1)$). More explicitly, for a probability measure $\mu$ of weights,
$$
 \log\mathbb E\exp\big(\theta\int \Phi_s\,d\mu(s)\big)
 \le \int \log\mathbb E\exp(\theta\Phi_s)\,d\mu(s).
$$
This follows by finite Hölder and approximation first on compact subintervals, then monotone convergence with any unused weight assigned to zero. Choose a sufficiently small exponent after including the total weight. Apply (9). When $a=T_*/n<1$, splitting the integral at $s=a^2$ bounds it by
$$
 \int_0^{a^2}s^{(p-3)/2}\,ds+
 a\int_{a^2}^1 s^{p/2-2}\,ds\le C_p a^{p-1}.
$$
The atom contributes $O(a)$. For $a\ge1$ the first integrand alone is integrable up to one. Finally $[P,X]$ has blocks $M,-M^T$ off the diagonal and zeros on the diagonal. The correction has $\|X_{\rm off}\|_p^p\le C_p n^{1-p}$ by rank and (3). The triangle inequality gives (10).

At $p=1$ the same integral in expectation with $\mathbb E{\cal N}_s\le C\min(n,s^{-1/2},T_* /(ns))$ for $s\le1$ gives
$$
 \mathbb E\|[P_t,f]\|_1\le C(1+\log\min(n,T_*)).
 \tag{11}
$$
Split at $n^{-2}$ and $\min(1,(T_*/n)^2)$. The two end intervals contribute bounded amounts, the middle one gives the logarithm, and the part above one and the correction cost bounded amounts.
