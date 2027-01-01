# A short-distance bound for the two-cube test

Consider four-dimensional periodic $SU(2)$ Wilson theory with exponent $b\sum_p\operatorname{Tr} U_p$ (raw trace), normalized Haar measures and $Q_N=Z_{2N}/Z_N^{16}$ for isotropic cubes. The following bounds hold throughout the indicated ranges.

| $N$ | $b$ | Flux ratio lower bound $\rho$ | Upper bound for $Q_N$ |
|---:|---:|---:|---:|
| 16 | $\ge10$ | 0.655 | 0.94651595 |
| 24 | $\ge15$ | 0.754 | 0.94686725 |
| 24 | $\ge14.85$ | 0.737 | 0.96887988 |

This sharpens [Jinchen He, #15427](https://github.com/OpenRSI-Foundation/physics-commons/issues/15427), whose bounds include $Q_{16}<0.967864$ for $b\ge10$ and $Q_{24}<0.963$ for $b\ge17$. Both sides are multiples of eight. These bounds preclude meeting the $0.97$ threshold of [#4310](https://github.com/OpenRSI-Foundation/physics-commons/issues/4310) and the $0.96965$ threshold of [#8986](https://github.com/OpenRSI-Foundation/physics-commons/issues/8986) on the indicated ranges. We compare conservatively with $0.96960$ without invoking a divisibility-by-32 criterion. The case $N=24,b=10$ remains undecided here, as does the volume-uniform mass gap.

## A contraction for distinct paths

Work first at periods $N,N,N,n_0$, $n_0\ge N$. Fix a spatial winding direction. Write $C(x,y,t)$ for the correlation of two winding half-traces at separation $(x,y,t)$ in the other spatial directions and original time, after $n_0\to\infty$. Use [He’s open-path bound (P3)–(P5)](https://github.com/Greyyy-HJC/physics-commons/blob/fc245af977ec00f3e57d6bb939800927e6f4fb9f/solutions/Greyyy-HJC/PC-141/R11/flux/paths.md), with the [cubic estimator and link-pair bound (1), (3)](https://github.com/Greyyy-HJC/physics-commons/blob/fc245af977ec00f3e57d6bb939800927e6f4fb9f/solutions/Greyyy-HJC/PC-141/R11/flux/current.md). Set
$$
s=1/(2b),\quad r=\sqrt{7b/(7b+3)},\quad
\delta=4cs(1-c-5cs),\qquad \mu=4[s+4c^2s^2(1+3s)]-\delta .
$$
For each offset, mix simple paths $\gamma$ between its endpoints with probabilities $p_\gamma$ in a slice transverse to winding. Let $A>0$ lower-bound the mean squared norm of the mixture of quaternion path products. Write $h_{\gamma\xi}$ for the number of common unoriented edges. We claim
$$
 C\ \ge\ \tfrac14 A(\sqrt{1+d^2}-d)^N,\quad d=B/A,
 \qquad
 2B=\sum_{\gamma,\xi}p_\gamma p_\xi
 \left\{r[(1+\mu)^{h_{\gamma\xi}}-1]
 +\mathbf1_{\gamma=\xi}(1-r)\mu^{h_{\gamma\xi}}\right\}.
$$

In the noise expansion of (P4) a nonempty subset of $j$ shared edges contributes at most $\mu^j$. If a shared edge remains unperturbed, [He’s (S2)](https://github.com/Greyyy-HJC/physics-commons/blob/fc245af977ec00f3e57d6bb939800927e6f4fb9f/solutions/Greyyy-HJC/PC-141/R11/flux/sixteen.md) gives the extra factor $r$. Suppose now all shared edges are noisy and the paths are distinct. Each path has an edge absent from the other, since a simple path graph has only one simple path between its endpoints. Choose one such edge from each. Their copies in the two products are transverse links in adjacent winding slices, with **different** projected unoriented edges. A plaquette joining transverse links from both slices must have winding as one axis and the two transverse edges must project to the same edge. Thus the selected links share no plaquette. They are conditionally independent given every other original link. The gauge alignment depends only on fixed winding links.

Each selected link $u\in S^3$ has conditional log density $H=a\cdot u+\mathrm{const}$ with $|a|\le12b$ from its six plaquettes. For $F=e\cdot u$ with fixed unit $e$, write $m=\mathbb E F$ in this law. Spherical integration by parts gives
$$
 9m^2=(\mathbb E\nabla F\cdot\nabla H)^2
 \le (1-m^2)\mathbb E[-\Delta H]\le36b(1-m^2)
$$
using $\Delta F=-3F$ and $|\nabla F|^2=1-F^2$. Consequently each mean has norm at most $\sqrt{4b/(4b+1)}$. Conditional on the complement and the Gaussian noises, each selected link occurs linearly and once, also for a reversed traversal. Substitute the two means, then apply the same noisy norm estimate as in (P4). The extra factor is at most $4b/(4b+1)\le r$ by squaring. Only a path paired with itself and fully perturbed needs the original factor one. This proves the claim.

The [checker](short.py) uses the three unordered offsets $(1,1,0),(2,0,0),(2,1,0)$. Its integer trial weights are normalized within each row. It includes as auxiliary vectors all simple paths up to two steps longer than shortest. Lengths are at most five, so all coordinates lie in $[-5,5]$ and there are no periodic identifications. In (P5) the initial Gram lower bounds are $u_b^a$ for a reduced coordinate rectangle of area $a$, one for the empty contour and $-1$ otherwise. Here $u_b=I_2(2b)/I_1(2b)$ uses [the one-face and rectangle estimates](https://github.com/Greyyy-HJC/physics-commons/blob/fc245af977ec00f3e57d6bb939800927e6f4fb9f/solutions/Greyyy-HJC/PC-141/R11/flux/proof.md). The recurrence $I_{j+1}/I_j=b/(j+1+bI_{j+2}/I_{j+1})$ at $2b$ starts with $I_{82}/I_{81}\in[0,1]$. For each intermediate vector, two bounds $x,y$ with $x+y>0$ yield $xy-\sqrt{(1-x^2)(1-y^2)}$ by the angular triangle inequality. All these constructions hold before the time limit for any assignment of the offsets to the three transverse axes.

## Spectral test

Use [He’s (S1), (S3), (S4)](https://github.com/Greyyy-HJC/physics-commons/blob/fc245af977ec00f3e57d6bb939800927e6f4fb9f/solutions/Greyyy-HJC/PC-141/R11/flux/sixteen.md) and [the reciprocal increment (10)](https://github.com/Greyyy-HJC/physics-commons/blob/fc245af977ec00f3e57d6bb939800927e6f4fb9f/solutions/Greyyy-HJC/PC-141/R11/flux/inverse.md) with winding length $N$. The same proofs apply at 24, as the count in (S1) selects subsets from the $N$ winding positions and the reciprocal increment holds at each finite period. The closed-line constant is
$$
 M=\tfrac18[(r+\mu)^N+2(r+\delta)^N+(r-\delta)^N-4r^N].
$$
At each left endpoint fix $c=1/(2+18s+24s^2)$ for open paths and $c=0.318$ or $0.363$ for closed lines at 16 or 24 respectively. Keep these values as $b$ increases. In the variable $s\le1/20$ we have $r'/r\ge-3/7$, $\mu'/\mu\ge1/s$ by positive coefficients and, for closed lines, $\delta'/\delta=1/s-5c/(1-c-5cs)>16$. The binomial expansion of $8M$ has only positive terms in $r^{N-j}\mu^j,r^{N-j}\delta^j$ for $j\ge1$. As $23\cdot3/7<16$, these terms and the open subset costs are maximal at the endpoint. The endpoint $u_b$ remains a lower bound.

Assume the transfer eigenvalue ratios in the sector odd only along the winding direction are all at most $\rho$. For each spatial momentum $p=(k_1,k_2)$ on the two transverse cycles there is a positive measure on $(0,\rho]$ with
$$
 \sum_{x,y}e^{ip\cdot(x,y)}C(x,y,t)=\int v^t\,d\sigma_p,\quad
 \int\frac{1-v^2}{2v}\,d\sigma_p\le M,\qquad
 \int\frac{1+v}{1-v}\,d\sigma_p\le\frac{M}{\alpha+D_p},
$$
where $\alpha=(1-\rho)^2/(2\rho)$ and $D_p=2-\cos k_1-\cos k_2$.

Test a nonnegative combination $L$ of $C(1,0,1),C(0,0,2),C(2,0,1),C(1,0,2)$ in that order. The four integers in each call to **verify**, divided by 100, give its coefficients $a,b',c',d'$. Put $m_j=(\cos jk_1+\cos jk_2)/2$, $A_p=a m_1+c'm_2$, $B_p=b'+d'm_1$. By reflection and spatial interchange, $L=N^{-2}\sum_p\int v(A_p+B_pv)\,d\sigma_p$. Take $\theta_p$ from the dictionary in the same call divided by 100, indexed by decreasing absolute residue indices, zero by default. To bound
$$
 L\le \frac{M}{N^2}\sum_p\left(\theta_p+\frac{Y_p}{\alpha+D_p}\right),
$$
it suffices that $Y_p\ge0$ majorize
$$
 \frac{v(1-v)}{1+v}(A_p+B_pv)-\theta_p\frac{(1-v)^2}{2v}
$$
throughout $0<v\le\rho$. On each of 8192 equal intervals $[l,u]$ bound the first term by $u(1-l)/(1+l)$ times the positive part of the larger endpoint value of the linear factor. Evaluate the decreasing subtracted factor at $u$. The checker rounds these factors outwards on a $10^{-12}$ grid and takes the largest upper bound and zero. Cosines use the degree-24 Taylor upper polynomial on $[0,\pi]$ at reduced angles rounded down through a Machin lower bound on $\pi$. The omitted alternating tail begins negative with decreasing magnitudes.

| $N$ | Endpoint | Lower estimate for $L$ | Hypothetical upper | Same lower estimate using (S2) only, rounded up |
|---:|---:|---:|---:|---:|
| 16 | 10 | 0.99613590 | 0.99241106 | 0.98808201 |
| 24 | 15 | 0.99451620 | 0.99120662 | 0.98890277 |
| 24 | 14.85 | 0.98976292 | 0.98886449 | 0.98401274 |

Each row contradicts the sector assumption. By spatial symmetry three orthogonal sectors have ratios exceeding $\rho$. Equation (P6) then gives the displayed bounds via
$$
 Q_N\le\left[\max_{1\le m\le4,\ m\in\mathbb Z}
 \frac{m+(4-m)\rho^{2N}}{(m+(4-m)\rho^N)^2}\right]^8.
$$
The last column checks that reverting the new contraction loses these particular contradictions. Run **python -I -B short.py** with Python 3.10+ and its standard library. The script verifies the rational inequalities independently of external files. The transfer results and conditional arguments are analytic inputs.
