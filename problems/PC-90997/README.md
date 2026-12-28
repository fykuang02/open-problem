# Lifting finite cycles to a certified readout-time mesh

**Partial result for [PC-90997](https://openrsi.foundation/openrsi-physics/commons/p/PC-090997/).** A finite cycle gives both sides of a bound for the infinite integer-law problem. On cells competitive for optimal readout, the error in purity at the **right** endpoint is $O((1+\log N)/N^2)$, where $N$ is the auxiliary cycle period. This permits convergent exclusion of readout times without assuming a unique optimizer. No convergence rate in the physical chain length is claimed.

## Inputs and finite bounds

Use [Zhang and Cui, #8964](https://github.com/OpenRSI-Foundation/physics-commons/issues/8964) and [their reduction and folding construction, pp. 2–10](https://github.com/DelicateNorman/protected-chain-loss/blob/762e2c7df18c0e118078870764ec91f0bd941712/proof.tex). Let $A(x)$ be the supremum of purity $\sum p_j^2$ for laws on the integers with Fourier support in $[-x,x]$ in cycles. The limiting cost $c$ and possible limiting time ratios are

$$
 F(x)=\frac{1-2A(x)}{\cos(\pi x)},\qquad c=\min_{0\le x<1/2} F(x),
 \qquad \tau=\sec(\pi x)\quad (F(x)=c).
$$

[Soga, #9788](https://github.com/OpenRSI-Foundation/physics-commons/issues/9788) gives $0.882594<c<0.883836$ and confines minimizing $x$ to $(0.16425,0.20325)$. I use those bounds, hence in particular

$$
 A(y)\le B(y)=(1-c\cos(\pi y))/2.
$$

For $N\ge100$ take the grid $x=k/N$ in $[.15,.23]$, $y=x+1/N$. Let $P=P_N(k)$ be the maximum purity of a probability vector $q$ on the $N$-cycle with modes $-k,\ldots,k$. Use any maximizing vector. This is a finite algebraic optimization, by enumerating vertices of a polytope as in the proposal. Define

$$
 E(q)=\frac{P-\left|\sum_{j=0}^{N-1}q_j^2 e^{2\pi i j/N}\right|}{3}.
$$

Then

$$
 P-E(q)\le A(y)\le P . \tag{1}
$$

The upper bound is folding: the transform at $\pm y$ vanishes by continuity, and folding cannot reduce purity.

For the new reverse inequality, extend $q$ periodically. For real $a$ take
$p_j=q_j\operatorname{sinc}^2((j-a)/N)$, where $\operatorname{sinc}(t)=\sin(\pi t)/(\pi t)$. The shifted squares sum to one on each residue class. Their sampled transform has support in $[-1/N,1/N]$ by the triangular transform and periodization. Thus $p$ is an admissible law at $y$. The identity

$$
 \sum_{l\in\mathbb Z}\operatorname{sinc}^4(t+l)=\frac{2+\cos(2\pi t)}{3}
$$

follows by periodization as well. The continuous fourth-power transform is the convolution of two unit triangles, with values $2/3,1/6,0$ at $0,1,2$ respectively. The resulting purity maximized over the phase $a$ is exactly $P-E(q)$. These identities also give (1) with any feasible $q$ on the lower side when its own purity is used.

## Uniform control on competitive cells

For each fixed $K\ge0$, uniformly for grid points in the stated range with $P_N(k)\ge B(x)-K/N$, I obtain

$$
 E(q)=O_K((1+\log N)/N^2). \tag{2}
$$

The proof uses all the nearby finite maxima, since tail control of a single limiting profile does not give uniform finite-cycle estimates.

**A first estimate on an enlarged interval.** Uniformly for $x\in[.15,.30]$,

$$
 P_N(k)\le B(x)+O(N^{-2/3}).
$$

Indeed use $v(t)=\operatorname{sinc}^2(dt/N)$ with integer $d=\lceil N^{1/3}\rceil$ and an arbitrary shift $a$. The weights $q_jv(j-a)$ on the line have mass $M(a)$ and bandwidth at most $x+d/N<1/2$ for large $N$. Their squared sum is bounded by $A(x+d/N)M(a)^2$, including when the mass vanishes. Integrate over $0\le a\le N$. The left side integrates to $P_N(k)\,2N/(3d)$. By convexity the integral of $M^2$ is at most that for a single residue of unit mass. The latter periodization has Fourier coefficients $d^{-1}(1-|l|/d)_+$, so its squared integral is $2N/(3d)+N/(3d^3)$. Hence $P_N(k)\le(1+1/(2d^2))B(x+d/N)$, as required.

**A sharpening step.** Suppose an upper estimate $P_N(k')\le B(k'/N)+O(\eta)$ holds on $[.15,b]$. Take $x\in[.15,b-.03]$ with $P\ge B(x)-K/N$. Put $e=\eta+1/N$. For $1\le l\le N/40$ multiply $q_j$ by $1+\cos(2\pi lj/N+\theta)$, remaining admissible at degree $k+l$ after normalization. Average the unnormalized squared sum and the squared mass over $\theta$ to get

$$
 3P\le P_N(k+l)(2+|\widehat q_l|^2),\qquad
 1-|\widehat q_l|^2\le C_K(l/N+e).
$$

Indeed the right upper estimate and the lower estimate for $P$ control the purity increment, and $P$ is bounded away from zero. Let $a_0$ be a largest atom of $q$, with $q_{a_0}\ge P$. For $D_j$ the circular distance in sites from $a_0$, nonnegativity in the characteristic function of the difference of two independent draws gives

$$
 \sum_{D_j\ge R}q_j\le C_K(1/R+e),\qquad 1\le R\le N/2 .
$$

For $R\ge100$ average the preceding inequality in $l$ through $M=\lceil N/R\rceil$. The average cosine at distance $D_j\ge R$ is at most $1/(M|\sin(\pi D_j/N)|)\le1/2$, by the geometric sum. Keep pairs with first atom $a_0$. Small $R$ only changes the constant.

Evaluating the phase in (1) at $a_0$, and bounding a sum of squares in each dyadic shell by the squared shell mass, gives

$$
 E(q)\le \frac{C}{N^2}\sum_j D_j^2 q_j^2
 \le C_K\left(\frac{1+\log N}{N^2}+e^2\right).
$$

Start with $b=.30$, $\eta=N^{-2/3}$, $K=0$. Then $P\le A(y)+O(N^{-4/3})\le B(x)+O(N^{-1})$ on $[.15,.27]$. Cells with $P<B(x)$ already obey that estimate. Repeat with $b=.27$, $\eta=1/N$ and the desired fixed $K$. This proves (2).

## Readout certificates

For each cell compute
$L_k=(1-2P)/\cos(\pi x)$ and $U_k=(1-2P+2E(q))/\cos(\pi y)$.
All comparisons are algebraic. Then

$$
 \min_k L_k\le c\le \min_k U_k,\qquad
 0\le\min_k U_k-\min_k L_k=O(1/N).
$$

Every minimizer is covered by a cell since the known interval lies strictly inside the grid coverage. On the cell, folding and monotonicity of the secant give the lower bound, while the upper candidate uses (1) at $y$. The cell attaining the smallest $L_k$ has $P\ge B(x)$, so (2) proves the rate. Keep precisely those cells with $L_k\le\min_j U_j$. Every retained cell has $P\ge B(x)-O(1/N)$ and hence enjoys (2). In particular **any** retained cyclic maximizer lifted with its best phase has cost at most $c+O(1/N)$.

The retained closed cells converge in Hausdorff distance to the minimizing set. Indeed if their right endpoints tend along a subsequence to $z$, the cyclic inputs have an atom of mass bounded below and we can choose tight lifts up to translations. To see the latter explicitly, choose a lift at $a_0$ instead of the best phase. The proof of (2) bounds its purity loss equally well. The cyclic tail bound controls the mass outside a fixed radius $R$ up to $O_K(1/R+1/N)$. Inside that radius the nearest copies retain all but $O(R^2/N^2)$ of the mass by the sinc expansion. Translating $a_0$ to zero and extracting a diagonal subsequence therefore gives convergence in $\ell^1$. The limiting transform vanishes outside $[-z,z]$, and the limiting purity is $B(z)$, proving $F(z)=c$. The reverse inclusion holds for every mesh. Applying $\sec(\pi x)$ transfers the conclusion to possible time ratios. The cell width gives no uniform rate for the distance to a potentially flat optimum.

One can thus certify confinement to any open interval containing the full minimizing set, eventually by finite calculations. No bound on the enumeration cost beyond the finite vertex search, or proof of uniqueness of the limiting speed, follows. The [check](check.py) exhausts small cyclic vertices and verifies the lift and phase formula. For the underlying speed question see also [Yung](https://arxiv.org/abs/quant-ph/0603179) and [Kay](https://arxiv.org/abs/1609.01854).
