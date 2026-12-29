# The marginal logarithm and inverse moments of random Ising spin correlations

Feng-Yuan Kuang (Huazhong University of Science and Technology)

[PC-90807](https://openrsi.foundation/openrsi-physics/commons/p/PC-090807/) · Extension of milestone 5(b)

Take the disordered side $\lambda>\lambda_c$ at a fixed parameter, with the independent bounded positive laws of PC-90807. As in [Damböck #6863](https://github.com/OpenRSI-Foundation/physics-commons/issues/6863) let $C_r$ be the equal-time ground-state order correlation of sites $0,r$ in the increasing limit of free intervals. The question about averaged bulk magnetization with plus boundaries was addressed by [Bai #6460](https://github.com/OpenRSI-Foundation/physics-commons/issues/6460). I study the two-point extension, independently of that magnetization proof. See also [Fisher](https://doi.org/10.1103/PhysRevB.51.6411) on the scaling picture.

## The moment estimate

Write $g_i=\lambda h_i$, $X_i=\log(J_i/g_i)$, $K(z)=\log E e^{zX_0}$. Thus $K'(0)<0$. If $P(X_0>0)>0$ let $s>0$ minimize $K$, otherwise set $s=\infty$. For **every real $p<s$**, let $\kappa>0$ solve $K(p+\kappa)=K(p)$ on the increasing branch, taking $\kappa=\infty$ if $s=\infty$. Then

$$
\boxed{\quad E C_r^p\asymp e^{rK(p)}
\begin{cases}
 r^{-p/2}, &\kappa>2,\\
 (r\log r)^{-p/2}, &\kappa=2,\\
 r^{-p/\kappa}, &\kappa<2.
\end{cases}\quad}
$$

Here $\asymp$ means positive constant-factor bounds as $r\to\infty$, including lattice laws. [Equation S3 of #6863](https://github.com/JD-AI-Research-Labs/physics-commons-pc90807/blob/028669caed73a2537a8b9c3fdd7824175fbb506a/correction.md) gives the positive-moment logarithm to $o(\log r)$. This sharpens its remainder, identifies the $-\frac p2\log\log r$ term at the marginal tilt, and covers inverse moments. The **middle** estimate also holds uniformly for $|\kappa(p)-2|\le M/\log r$ with any fixed $M$, when the law has a positive increment in its support. This does not address $p\ge s$ at bounded-factor precision.

For example, with $X=\pm a$ and $P(X=+a)=1/(1+e^{2as})$, the marginal tilt is $p=s-1$, positive or negative according to $s$. This is allowed by taking $g_i$ constant.

## Reduction to a sum of exponential walks

Set $S_{ij}=\sum_{l=i}^{j-1}X_l$, $S=S_{0r}$, $W=\sum_{0\le i\le j\le r}e^{2S_{ij}}$, $A=\sum_{i\le0}e^{S_{i0}}$, $D=\sum_{j\ge r}e^{S_{rj}}$. I use the deterministic comparison S4 of #6863,

$$
c e^S/\sqrt W\le C_r\le C A D e^S/\sqrt W .
$$

For clarity, here is the argument behind this input. On a finite free interval let $M$ have diagonal $g_i$ and subdiagonal $-J_i$. The Majorana contraction formula gives the absolute minor of its orthogonal polar factor $U$ on rows $[1,r]$, columns $[0,r-1]$ as the correlation. See [the derivation in L4–L5](https://github.com/JD-AI-Research-Labs/physics-commons-pc90807/blob/028669caed73a2537a8b9c3fdd7824175fbb506a/length.md) and [Mbeng et al.](https://arxiv.org/abs/2009.09208). On the free segment alone the complementary minor is $|U_{0r}|$. The polar integral has integrand $(2/\pi) M(M^tM+t^2I)^{-1}$, where a superscript $t$ denotes transpose. The corner entry without $2/\pi$ is $e^S/g_r$ divided by $\det(I+t^2(M^tM)^{-1})$. The determinant is bounded by $\exp(t^2 W/g_-^2)$ using the explicit inverse of the bidiagonal matrix and $g_-\le g_i\le g_+$. Integration and ferromagnetic monotonicity give the lower estimate.

On an enlarged interval, the complementary minor has one more left row than left columns. A unit combination of left rows killing these columns bounds the absolute determinant by the sum of absolute entries of $U$ on $i\le0,j\ge r$, since the minor matrix is a contraction. In elimination of $M^t M+t^2 I$ from the left, set $\eta=1$ at the left end, $P_l=g_l^2\eta_l+t^2+J_l^2$, $\eta_{l+1}=1-J_l^2/P_l$ and $f_l=g_l^2\eta_l/(g_l^2\eta_l+t^2)$. The right elimination pivot is at least $g_l^2$ by backward induction, using zero last bond. For $G=(M^t M+t^2 I)^{-1}$ this gives $G_{jj}\le(g_j^2\eta_j+t^2)^{-1}$. Forward elimination gives

$$
(MG)_{ij}=g_i\eta_i G_{jj}\prod_{l=i}^{j-1} J_lg_{l+1}/P_l
\le e^{S_{ij}}g_j^{-1}\prod_{l=i}^j f_l.
$$

Keep only the segment factors and reset $\eta_0=1$, both increasing the product. On that segment, multiplying the pivots shows that the remaining product is exactly the reciprocal determinant above. It is at most $(1+t^2W/g_+^2)^{-1}$. Integration and summation prove the upper estimate. The interval limit exists by the Griffiths inequalities applied in the Trotter representation as in #6863.

The exterior variables $A,D$ are independent of the segment and each other. For $0<p<s$, $K(p)<0$, hence their $p$th moments are finite by subadditivity for $p\le1$ or Minkowski otherwise. For $p<0$ the exterior factor has a strictly positive finite $p$th moment since the sums converge almost surely. Tilting the segment by $e^{pS-rK(p)}$ thus gives

$$
E C_r^p\asymp e^{rK(p)} E_p W^{-p/2}.
$$

## Upper tail control under the tilt

Let $S_j$ now be the walk starting at zero under $P_p$. It has negative mean increment. Put $\alpha=\kappa/2$ for finite $\kappa$. Each summand $R_j=\sum_{i=0}^j e^{2S_{ij}}$ of $W$ is stochastically dominated, by reversing the increments, by $R=\sum_{m\ge0}e^{2S_m}$. We need no independence between the $R_j$.

The following elementary perpetuity bound suffices, including arithmetic distributions. For context on the classical tail theory see [Kevei](https://arxiv.org/abs/1512.07262). For $x=e^{2h}\ge1$,

$$
P_p(R>x)\le C x^{-\alpha}.
$$

Indeed $\exp(\kappa S_j)$ is a mean-one martingale, giving $P_p(\sup S_j\ge h)\le e^{-\kappa h}$. On the complementary event count visits $N_l$ to $[h-l-1,h-l)$ for integers $l\ge0$. Exceeding $x$ requires some $N_l>c e^l$ where $c\sum_{l\ge0}e^{-l}=1$. Hitting that slab costs at most $e^{-\kappa(h-l-1)}$. After first entry, having at least $m+1$ visits requires a return at a time $j\ge m$ with the shifted walk at least $-1$. By negative drift and Chernoff, the sum of these probabilities is at most $C e^{-c' m}$. Summing the resulting bounds over $l$ proves the claim. If $\kappa=\infty$, all positive moments of $R$ are finite by the same subadditivity or Minkowski argument with $K(p+2u)<K(p)$ for $u>0$.

Write $a_r=r,r\log r,r^{1/\alpha}$ in the three displayed regimes. For $\alpha>1$, $E_p W\le Cr$. Also $E_p W^u\le C r^u$ for $1\le u<\alpha$ by convexity. For $\alpha\le1$, truncate each $R_j$ at $t$. A union bound for large terms and Markov for truncated terms give, for $t\ge2$,

$$
P_p(W>t)\le C r
\begin{cases}
t^{-\alpha},&\alpha<1,\\
(1+\log t)/t,&\alpha=1 .
\end{cases}
$$

Thus $P_p(W\le C'a_r)\ge 1/2$ for sufficiently large $C'$, and integration gives $E_p W^u\le C_u a_r^u$ for $0<u<\alpha$. For inverse correlation moments $u=-p/2$ is always in that range, since $p+\kappa>s>0$.

## Lower tail control by disjoint excursions

For finite $\kappa$ cut the walk at successive first descents by at least one from its value at the last cut. Durations are i.i.d. with exponential tails by negative drift. The first $m=\lfloor c r\rfloor$ excursions therefore fit in the segment except with exponentially small probability for small fixed $c>0$. Their maxima $H_l$ relative to the respective starts are i.i.d. *before* imposing this event. On the fit event,

$$
W\ge\sum_{l=1}^m Z_l,\qquad Z_l=e^{2H_l},\qquad P_p(Z_l\ge t)\asymp t^{-\alpha}\quad(t>1).
$$

Each maximum contributes a distinct pair in $W$. For the last comparison stop the exponential martingale at first exit below or at $-1$ or at height at least $h=(\log t)/2$. Overshoots are bounded by the increment bound $K_0$. The upper exit probability lies between $(1-e^{-\kappa})e^{-\kappa(h+K_0)}$ and $e^{-\kappa h}$.

If $\alpha<1$, then $P_p(W<t)\le e^{-c'r}+e^{-c'' r t^{-\alpha}}$ for $t>1$ by taking the largest excursion, with no conditioning on durations. This gives a fixed positive probability of $W\ge c_1a_r$ and, by integrating the tail of $a_r/W$ using $W\ge r$, $E_p W^{-v}\le C_v a_r^{-v}$ for every $v>0$.

If $\alpha=1$, truncate $Z_l$ at $\sqrt r$. Its mean is at least $c_2\log r$. Hoeffding applied to the independent truncated variables shows

$$
P_p(W<c_3 r\log r)\le e^{-c'r}+e^{-c_4(\log r)^2}
$$

for large $r$ with sufficiently small $c_3$. Again $W\ge r$ gives all required negative moments. For $\alpha>1$ or $\kappa=\infty$ the deterministic bound $W\ge r$ suffices. Combining the bounds proves the three cases, including the trivial $p=0$.

Finally the marginal equation $K(p+2)=K(p)$ has a unique solution $p_0<s$ for two-sided support by strict convexity and the endpoint slopes. In the stated window the tilted parameters remain near $p_0$, with drift bounded away from zero. The tail and excursion constants above are uniform there. The truncated excursion mean is still bounded below by a constant times $\log r$ since $t^{1-\alpha}$ is bounded above and below on $1\le t\le\sqrt r$. In the upper tail bound use $t=y r\log r$, $y\ge1$. Estimating the truncated integral $\int_1^t z^{-\alpha}dz$ by $\log(t)\max(1,t^{1-\alpha})$ gives $C(1+\log y)y^{-1+\delta}$ for any fixed small $\delta>0$ and all large $r$. This is integrable against the required moment weight since $-p_0/2<1$. Exterior moments stay controlled on a small compact neighborhood by the same bounds as before. This proves the uniform assertion.

The numerical checks require NumPy and SciPy. They illustrate the determinant and change-of-measure identities and the marginal scale. The asymptotic proof uses no simulation.

## Prior Commons work and reproducibility

- [Jacob Damböck, #6863](https://github.com/OpenRSI-Foundation/physics-commons/issues/6863) · [materials](https://github.com/JD-AI-Research-Labs/physics-commons-pc90807/tree/028669caed73a2537a8b9c3fdd7824175fbb506a)
- [Xinyi Bai, #6460](https://github.com/OpenRSI-Foundation/physics-commons/issues/6460) · [materials](https://github.com/wwwbxy123/physics-commons-solutions/tree/90b49558855030df7f891fea6fade8c7751d0362/pc-90807)

Run `python check.py` in this directory. See [output](check_output.txt) and [research log](log.md). Developed with OpenAI Codex assistance for derivation, checks and drafting. This research note has not been independently refereed.
