# PC-90219 · Uniform Schmidt tails at low rank and improved mean bounds

Write $d=2,3$, $L=2m$, $n=d^2$, $b=1+\lfloor m/2\rfloor$, $r=\lfloor(m-1)/2\rfloor$. Each gate is $WA$ with independent Haar isometry $W:\mathbb C^d\to\mathbb C^n$ and coisometry $A:\mathbb C^n\to\mathbb C^d$. The circuit is normalized realization by realization, with **no success weighting**. Write $\lambda_1\ge\lambda_2\ge\cdots$ for the normalized squared Schmidt coefficients, $E_k=1-\sum_{j=1}^k\lambda_j$, and $H_2=-\log\sum\lambda_j^2$.

## Results

For $1\le k<d$, $a=d-k$, $0<\epsilon<1/2$, uniformly in length,
$$
 \Pr(E_k\le\epsilon)\le C_d
 \begin{cases}
 \epsilon^{a^2},&m\text{ even or }L=2,\\
 \epsilon^{a(a+1)/2}(1+|\log\epsilon|)^{2a},&m\text{ odd},\ L>2 .
 \end{cases}                                                     \tag{1}
$$
Thus $\sup_L\mathbb E[H_2^{-p}]<\infty$ for $0<p<1$ in qubits and $0<p<3$ in qutrits, since $H_2\ge-\log\lambda_1\ge E_1$. These powers in the probability estimate are sharp when the incoming state to the final local calculation is arbitrary. The actual long-chain circuit may have much smaller tails.

I also improve the upper bounds for the mean in [#2356](https://github.com/OpenRSI-Foundation/physics-commons/issues/2356) to
$$
 S_d(L)\le b\log d-c_d r,\qquad c_2=0.0355,\quad c_3=0.0236 .
 \tag{2}
$$
The earlier constants were $11/320$ and $1331/81000$. The question of bounded qubit mean versus positive qutrit density remains open. Neither a low-rank small-ball estimate nor a strict extensive deficit proves that separation. For the model see [Matsuo and Ohzeki](https://arxiv.org/abs/2612.12874) and the [proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/2221).

## 1. From an arbitrary environment to a matrix product

As in #2356, postpone the output isometry of the last gate crossing the cut and do all remaining disjoint operations first on the unnormalized state. If $m$ is even or $L=2$ there is no operation after that isometry. Otherwise two gates still have to act, one on each bank coupling the corresponding crossing output to a neighboring wire. Their final isometries preserve Schmidt values. Keep just their two coisometries $A,B$. The three retained draws are mutually independent and independent of the incoming vector, which we normalize. The post-filter vector $Y$ before renormalization has norm at most one. The event in (1) implies squared distance from $Y$ to rank at most $k$ at most $\epsilon$, by Schmidt truncation. This step is valid at arbitrarily small success probability.

Contract all untouched left and right environment registers with independent standard complex Gaussian bras, one per bank with identity covariance. Let $T$ be the contracted incoming vector on the remaining slot and, when present, two neighbors. Then
$$
 \mathbb E\|T\|^2=1,\qquad \mathbb E\|T\|^4\le4.
$$
For a single contraction squared norm is a Gaussian quadratic form whose second moment is at most twice the squared mean. Apply this twice conditionally. Hence $\Pr(\|T\|^2\ge1/2)\ge1/16$. For any fixed realization satisfying the low-rank event, the contracted residual from its chosen Schmidt truncation has squared norm at most $32\epsilon$ except on a set of Gaussian probability at most $1/32$, by Markov. The contracted approximant still has rank at most $k$. Thus the probability sought is at most 32 times the joint probability that $\|T\|^2\ge1/2$ and the contracted output's $(k+1)$-st singular value squared is at most $32\epsilon$. We can now fix $T$ first. All constants are independent of the environment dimensions.

Without the two filters the output is a uniform spherical vector in $\mathbb C^{d^2}$ scaled by $\|T\|$. With the two filters, write $T_{iuv}$ for the incoming slot and neighbors. Before the filters the matrix across the cut is
$$
 S_{(x,u),(y,v)}=\sum_i W_{(x,y),i} T_{iuv}.
$$
Choose $u,v$ for which the squared slot norm is at least $1/(2d^2)$. The resulting $d$-by-$d$ submatrix $D$ is a uniform spherical matrix times this slot norm. Every one of the top $d$ singular values of $S$ dominates the corresponding one of $D$.

Applying $A$ on the left gives singular values dominating those of $A_0\operatorname{diag}(\sigma_j(D))$, where $A_0$ is a Haar unitary's top $d$-by-$d$ block. Indeed compress $SS^\dagger$ first to the top $d$ singular directions and reduce those squared singular values to those of $D$. This only lowers $ASS^\dagger A^\dagger$ in positive order. The compressed $A$ has the stated law conditional on $S$. Next perform the same argument for right multiplication by $B^T$, conditional on all earlier draws. By bi-unitary invariance, this yields stochastic domination of the ordered singular values of
$$
 A_0 D B_0
$$
with independent truncations on both sides independent of $D$. This argument concerns singular values, without entrywise comparisons of noncommuting factors.

## 2. Integration and sharpness of the local powers

The Haar truncation density is bounded by a constant depending on $d$ relative to standard square complex Ginibre density. Here is a derivation. In the first $d$ columns of a Haar unitary retain their first $d$ coordinates. If $l$ columns with retained matrix $X$ have been exposed, the next retained vector is $R^{1/2}$ times the first $d$ coordinates of a uniform complex unit vector of dimension $n-l$, with $R=I-XX^\dagger$. This follows by orthogonal projection of the remaining subspace onto those coordinates. The conditional density at $x$ is proportional to $(1-x^\dagger R^{-1}x)^{n-l-d-1}/\det R$ on the ellipsoid by the Gaussian sphere law. The determinant update telescopes these densities to $\det(I-XX^\dagger)^{n-2d}$ on the final matrix ball. The exponent is nonnegative. For the spherical matrix factor, adjoin an independent Gaussian radius restricted to $[1,2]$, an event of fixed positive probability. A small singular value stays small up to a fixed factor. Consequently we only need the probability for one or three independent square complex Ginibre matrices.

For one matrix, descending squared singular values $x_1,\ldots,x_d$ have density proportional to $\prod_{i<j}(x_i-x_j)^2\prod e^{-x_i}$. Integrating the last $a$ variables below $u$ costs $O(u^{a^2})$ by the Vandermonde among them. For three matrices the density is proportional to
$$
 \prod_{i<j}(x_i-x_j)\det[w_{j-1}(x_i)]_{i,j=1}^d
$$
up to sign, where $w_j$ is obtained from $x^j e^{-x}$ by applying
$Kf(x)=\int_0^\infty e^{-t}f(x/t)\,dt/t$
twice. This follows from [Kuijlaars and Stivigny, Theorem 2.1](https://arxiv.org/pdf/1404.5802#page=4). These weights have every nonnegative integer moment finite by Fubini. They are $O_d(1+|\log x|^2)$ for $0<x<1$: for each application of $K$ split at $t=x,1$. Below $x$ change to $x/t$ and use integrability above one. Between $x$ and one integration adds at most one logarithm. Above one use exponential decay of the kernel. Expand the determinant by permutations. The small variables give $O(u^{a}(1+|\log u|)^{2a})$, the Vandermonde among them gives $u^{a(a-1)/2}$, and the remaining factors are absorbed by finite moments. This proves (1).

For the local sharpness assertion take a product input with fixed neighboring basis states and trivial exterior environment. In the unfiltered case the one-matrix power is attained by keeping the largest $k$ squared singular values in disjoint fixed positive intervals and the rest in disjoint intervals proportional to $u$, then normalizing. With the filters and $a=1$ use this same construction with both truncations in small balls around fixed scalar contractions. For $a=2$ here $d=3,k=1$. Draw the spherical matrix with its first two singular values of order one and its last $O(\sqrt u)$, of probability at least $c u$ by the same Vandermonde calculation. Keep the right truncation well conditioned. In the resulting singular basis require the first column of the left truncation to have norm in a fixed interval inside $(0,1/4)$, its second column's projection orthogonal to the first to have norm at most $\sqrt u$, and all column norms below $1/3$. The probability is at least $c'u^2$ by the truncation density on a compact interior set. The product then has norm bounded below and rank-one error $O(\sqrt u)$. This attains power three up to logarithms. It does not require that an actual long circuit produce the selected incoming state.

## 3. Improved mean coefficients

Fix one full output slot in the left bank in the last layer. Delay the two preceding output isometries feeding that slot and all last-layer gates touching their four wires. These are the target and at most two neighbors. The normalized state at this point is independent of the delayed draws.

For clarity we recall the input estimate of #2356. Let $\sigma_0$ be the target's two-wire marginal after the two preceding isometries. Twirling the swap on one outgoing wire gives $d(I+\mathrm{Swap})/(n+1)$ on two copies of the input slot, by taking the traces against identity and swap. Applied independently to both isometries, this gives
$$
 \mathbb E\operatorname{tr}\sigma_0^2
 =\frac{d^2}{(n+1)^2}(1+\operatorname{tr}\omega_1^2+
 \operatorname{tr}\omega_2^2+\operatorname{tr}\omega^2)
 \ge\frac{(d+1)^2}{(n+1)^2}
$$
where $\omega$ is their joint incoming density. After the $l\le2$ neighbors write $\sigma$ for the new target marginal and $Z'$ for joint squared norm. Conditional on the earlier state,
$\mathbb E[Z'(\sigma-I/n)]=d^{-l}(\sigma_0-I/n)$ by the mean effect $I/d$. A single filter on a pure pair has squared norm $\mathrm{Beta}(d,n-d)$, so convexity and successive conditioning give $\mathbb E (Z')^2\le[d(d+1)/(n(n+1))]^l$. Cauchy–Schwarz now gives, with $x=\|\sigma-I/n\|_F^2$,
$$
 \mathbb E x\ge
 R_d=\left(\frac{n+1}{d(d+1)}\right)^2
 \left[\left(\frac{d+1}{n+1}\right)^2-\frac1n\right].
$$

The improved step is the last random compression. Given $\sigma$, write $T=\sigma-I/n$, $R=A\sigma A^\dagger$, $Z=\operatorname{tr}R$, $X=\|R-Z I/d\|_F^2$. We bound the expected output bias $\mathbb E X/Z^2$ below by a constant times $x$. All expectations until the entropy step are over this last draw only.

**Moderate bias.** Put $l_0=1-1/n$ and $t=0.915$ for $d=2$, $0.870$ for $d=3$. Suppose $0<x\le t l_0$. The two-copy twirl yields $\mathbb E X=x/(n+1)$: each traceless orthonormal output direction padded to size $n$ has variance $x/(n^2-1)$ and there are $n-1$ such directions. By conjugation invariance $\mathbb E[X(Z-d/n)]$ is a multiple of $\operatorname{tr}T^3$, the only symmetric homogeneous cubic on the traceless hyperplane. At a pure input $X=(1-1/d)Z^2$, so the $X$-weighted mean of $Z$ is $(d+2)/(n+2)$ by the beta moments. On a fixed-norm traceless sphere the cubic is maximized by the spectrum proportional to a centered pure state. Indeed Lagrange multipliers allow at most two distinct entries, and with $j$ larger entries the ratio of the cubic to $x^{3/2}$ is $(n-2j)/\sqrt{nj(n-j)}$, decreasing in $j$. Thus Jensen under $X$-weight gives
$$
 \mathbb E\frac{X}{Z^2}\ge A_d x,\qquad
 A_d=\frac{1}{n+1}\left[\frac dn+
 \left(\frac{d+2}{n+2}-\frac dn\right)\sqrt t\right]^{-2}.
$$

**Large bias.** If $x\ge t l_0$, let $y=x+1/n$, so the largest eigenvalue $\lambda$ of $\sigma$ is at least $y$ by purity. Its normalized contribution to the output has weight $\lambda U/(\lambda U+(1-\lambda)V)$, where $U$ is its eigenvector's success and $V$ that of the remaining normalized state. For $\lambda=1$ the weight is one. Otherwise
$$
 \mathbb E(V/U)=K=1+\frac d{n-1}
$$
since $\mathbb E(A^\dagger A/U)$ is identity on this eigenvector and scalar on its complement, with trace $d\,\mathbb E(1/U)=d(d+1)$. Jensen gives mean weight at least $w(y)=y/[y+K(1-y)]$. The largest output eigenvalue dominates the weight. For fixed largest eigenvalue, equal remaining eigenvalues minimize purity, so
$$
 \mathbb E\frac{X}{Z^2}\ge\frac d{d-1}(w(y)-1/d)^2\ge B_d x,
 \quad B_d=\frac{d(w(t l_0+1/n)-1/d)^2}{(d-1)t l_0}.
$$
Indeed $w(x+1/n)-1/d$ is positive on the range used and convex with negative intercept at $x=0$, so its ratio to $x$ increases there. Zero bias needs no estimate.

Finally for an output slot state $\tau$ set $z=\|\tau-I/d\|_F^2$. In qubits $\log2-H_1(\tau)\ge z+z^2/3$ by the binary entropy power series. In qutrits
$$
 \log3-H_1(\tau)\ge (2\log 2)z.
$$
To check this, minimize the difference over the probability simplex. A zero eigenvalue cannot minimize it because inward mixing costs $\epsilon\log\epsilon$ to leading order. Interior stationarity gives at most two different values by strict concavity of $\log x$ minus a linear function. For spectrum $(u,(1-u)/2,(1-u)/2)$ the required scalar inequality is $D_{\rm KL}(u\|1/3)\ge3\log2\,(u-1/3)^2$ for binary laws. The difference and its derivative vanish at $1/3,2/3$, its derivative also vanishes at $1/2$, and its second derivative $1/[u(1-u)]-6\log2$ has only two zeros, with positive sign near the endpoints. This proves the inequality. Jensen with $\mathbb E z\ge R_d\min(A_d,B_d)$ now gives the constants in (2). The $r$ full left slots and the other $b-r$ wires account for the entire left support up to local isometries. Sum the expected deficits by subadditivity of $H_1$ and use $H_2\le H_1$.

## Checks

Run `python -I -B check.py` with NumPy. It certifies the rational bounds in (2) using upward square-root and downward logarithm estimates, and checks the two singular-value compressions on 200 draws. The random draws are consistency tests only.
