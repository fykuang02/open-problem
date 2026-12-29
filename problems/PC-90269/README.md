# Blue-density balance through (2d−1)β² = 0.702 in all dimensions and 0.739 in two

Feng-Yuan Kuang (Huazhong University of Science and Technology)

Partial result for [PC-90269](https://openrsi.foundation/openrsi-physics/commons/p/PC-090269/).

## Result

For the two replicas and blue bonds in PC-90269 use $D=2d-1$, $x=D\beta^2$. Under every periodic joint limit the two infinite-sector densities agree almost surely if $x$ is at most the entry below. Use the first column whose upper dimension includes d.

| d up to | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 | 11 | 14 | 19 | 30 | 60 | 127 | all |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| $1000x$ |739|723|717|714|712|711|710|709|708|707|706|705|704|703|702|

Dimension one is automatic at any finite temperature by the independent closing coins. The proof for $d\ge2$ uses the following explicit input from #2686.

## Reduction to two inequalities

Write $s=\sinh^2\beta$, $b=1+s$. For $T\ge2.8$ let
$$
 K(v)=\operatorname{sech}^2\sqrt v,\quad
 m_D(x)=\mathbb E\frac1{T-K(x S_{D-2}^2/D)},\qquad q=T-1/m_D(x),
$$
where $S_n$ sums n independent fair signs. Suppose for some $\alpha>0$
$$
 q D s b^{D-1}<\alpha,\qquad
 T (D s)^3 b^{D-3}<2\alpha^3,\qquad D s<\alpha b. \tag{1}
$$
Then the disorder averaged squared spin correlation is bounded by a constant times the sum of $(\alpha/D)^m$ over length-m edge-simple trails between the endpoints, summed over m.

Here is how the hypotheses match the earlier proof. Star deletion of a source expands over odd subsets. At a noninitial star padded with private leaves to degree D, the squared coefficient bounds for a singleton and odd sizes $k\ge3$ are respectively $q s b^{D-1}$ and $T s^k b^{D-k}$. In §3 of the earlier proof keep the exact inverse squared cosh after Jensen. With $\epsilon$ the star signs the resulting weighted Cauchy inequality uses the matrix
$\mathbb E\epsilon\epsilon^\top/(T-K(\beta^2(\sum\epsilon_i)^2))$.
Its off-diagonal is nonpositive by the negative covariance of the decreasing reciprocal with $(\sum\epsilon_i)^2$. Its top eigenvector can be taken proportional to $(1,-1,0,\ldots)$, giving $m_D$ by conditioning on opposite first signs. Hence (1) bounds every noninitial coefficient by $2^{(k-1)/2}(\alpha/D)^k$. At the initial star, bounded degree permits a finite prefactor depending on d. The completed-support Euler traversal lemma of #2686 §2 pays these powers of two, independently of the size of $\alpha$.

It suffices to verify (1) at the upper endpoint for fixed T. The last two bounds are monotone. For the first note $q\ge\mathbb E K\ge e^{-x}$ by positive covariance and $\cosh u\le e^{u^2/2}$. Also $-vK'(v)=u\tanh u/\cosh^2 u\le 2/(3\sqrt3)$ for $u=\sqrt v$, by $u\le\sinh u$. Putting $Y=1/(T-K)$ gives
$$
 -xq'\le \frac{2}{3\sqrt3}\frac{\mathbb E Y^2}{(\mathbb E Y)^2}
 \le\frac{2}{3\sqrt3}\frac{(2T-1)^2}{4T(T-1)}<0.41< e^{-0.739}.
$$
The second inequality follows by averaging $(Y-1/T)(Y-1/(T-1))\le0$ and maximizing the ratio. Thus $xq$ increases, as does $s b^{D-1}/x$.

## Trail memory and finite degrees

In dimensions 2 through 12 retain the last four signed directions. Forbid immediate reversal and a five-letter pattern $(a,b,-a,-b,a)$ since it repeats an edge. A torus trail lifts to a walk obeying both rules. Identify states up to signed axis permutation by renaming axes in first-use order with positive first signs. Count **all** allowed letters with multiplicity to obtain the nonnegative matrix A. With $w=A^{20}\mathbf1>0$, set $r=\max_i(Aw)_i/(D w_i)$. Then the number of trails from a vertex is at most $C_d(Dr)^m$ by iteration. For higher dimensions take $r=1$ by nonbacktracking alone. Use $\alpha=0.99999/r$ throughout.

For $2\le d\le127$ the script upper bounds s by h using the positive series of $(\cosh(2\beta)-1)/2$ and twice its first omitted term, rounding up. It takes T equal to
$0.99999\cdot 2\alpha^3/[(Dh)^3(1+h)^{D-3}]$
rounded down to eight decimal places. This ensures the cubic inequality. The check verifies $T\ge2.8$, the last inequality and the singleton bound, using the exact binomial weights. Truncating $\cosh^2\sqrt v$ after degree nine gives an upper bound on K by reciprocation, and hence on m and q.

## A uniform high-degree certificate

Let $D\ge255$, $x=0.702$, $T=2.8649$. Write
$$
 F(z)=1/(T-\operatorname{sech}^2 z).
$$
Its representing Fourier measure $\nu$ under $F(z)=\int e^{itz}\nu(dt)$ is nonnegative. Indeed expand in powers $T^{-k-1}\operatorname{sech}^{2k} z$. The constant gives an atom. For $k\ge1$ substitution $u=e^{2z}$ in the Fourier integral gives $2^{2k-1}|\Gamma(k+it/2)|^2/\Gamma(2k)$ by the beta integral. Moreover $\int\cosh(3t/4)\nu(dt)=F(3i/4)$. For each term shift the integration contour by $\pm0.8i$ (no pole and exponential decay at both ends), giving integrability at $3/4$ and analytic Fourier inversion there. Sum by positivity and $\sec^2(3/4)<T$.

Now
$$
 m_D=\int\cos(t\sqrt{x/D})^{D-2}\nu(dt)
 \le\mathbb E F(\sqrt y Z)+2\cdot10^{-9},\qquad y=253x/255,
$$
with Z standard normal. Up to $|t|=(\pi/2)\sqrt{D/x}$ use $\cos u\le e^{-u^2/2}$ on the nonnegative lobe, so the integrand is bounded by $e^{-yt^2/2}$. The remaining mass is at most $2F(3i/4)e^{-22}<2\cdot10^{-9}$ by the preceding moment and $\cos(3/4)\ge1-(3/4)^2/2$.

For reproducibility the script integrates $e^{-t^2/2}F(\sqrt y t)$ on $[0,8]$ by trapezoids of width $1/512$. The second derivative is bounded by 20 since the first two derivatives of $\operatorname{sech}^2$ are bounded by 2 and 6, $T-1>1.8$, and the Gaussian factor and its first two derivatives are bounded by one. The omitted integral is below $10^{-13}$ by the Gaussian tail bound. The reciprocal of a positive exponential series truncation bounds the Gaussian from above. The script then verifies $q x e^x<\alpha$ and $T x^3 e^x<2\alpha^3$, sufficient by $s/b\le x/D$ and $b^D\le e^x$.

## Conclusion

Since $\alpha r<1$, the trail series gives bounded row sums uniformly in torus side length. These are sums of nonnegative two-site overlap correlations by conditional independence. Local convergence and increasing boxes give the same summability in the limit. The expected squared spatial mean overlap tends to zero by summing the bound over the box, hence its ergodic limit vanishes almost surely. Pei's density implication cited below gives equality for the infinite blue sectors, allowing multiple clusters.

## Relation to earlier work

For the problem of [#2628](https://github.com/OpenRSI-Foundation/physics-commons/issues/2628) I use the trail counting and cavity projection of Zhang and Cui [#2686](https://github.com/OpenRSI-Foundation/physics-commons/issues/2686), who obtain 0.70. I change the star multipliers and count admissible continuations with a four-step memory. [#13249](https://github.com/OpenRSI-Foundation/physics-commons/issues/13249) addresses separation of pure states by a blue kernel.

The density implication is [Pei, Corollary 6.4](https://arxiv.org/abs/2609.22301). The earlier counting and projection proof is [Zhang and Cui, §§2–4](https://github.com/DelicateNorman/pc-90269/blob/fb3b661251d605a0c60e26e88e33164ccfdd53e2/submission/proof.md).

## Scope and verification

These are exclusion regions for density imbalance. They do not establish whether imbalance is possible at lower temperatures. The finite certificate uses rational arithmetic, positive transfer weights and an explicit quadrature error. It does not estimate critical temperatures by simulation. Run `python -B -X utf8 check.py` with Python 3.10+ (standard library) and compare with [check_output.txt](check_output.txt).
