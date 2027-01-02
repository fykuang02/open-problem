# A quantitative separation of spin and cluster errors at the six-dimensional FK threshold

**Partial result for PC-91729.** Write $g(x)=\phi(0\leftrightarrow x)$ at criticality and $G(x)=1/(4\pi^3|x|_2^4)$. I obtain, for every fixed $P>0$,
$$
 g(x)=A G(x)\big[1+O_P((\log |x|)^{-P})\big]. \tag{1}
$$
I also get a rate $O_\epsilon((\log n)^{-1/2+\epsilon})$ in the selected-vertex Green-row concentration estimate (R10) of Cao and Xiao. Below I use (1) to isolate a finite constant and a single accumulated three-point defect in the normalizer $B_n^2$. This does **not** determine the cube one-arm exponent. The remaining three-point and support corrections could cancel.

**Inputs.** I use [Cao and Xiao, *Conformal geometry of critical FK–Ising clusters in six dimensions*](https://astrmira.org/papers/25665478/paper.pdf), denoted CX, including its preprint inputs. The definitions of $A,B_n$, the IIC, and $a_n$ are theirs. My starting points are their order and gradient bounds, random-current switching, Lemma 11, (A.1), (B.2), (R6), (R7), (R9), and the exact thermal derivative in Appendix B. These inputs are used as stated, without independently validating all the preprints. The visit method is theirs. The changes are to use arbitrarily high fixed moments for a **joint** inner and outer comparison, propagate a uniform Fourier error down to shrinking spatial tests, and sum the shell errors quantitatively. [Li's proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/15873) already separates the normalization and support factors. Lattice radii below use max norm unless indicated.

## 1. High-accuracy current comparison

For one critical random current with sources $0,x$, on inner edges in $\Lambda_l$ and exterior edges outside $\Lambda_N$, $|x|\ge N$, the two total variation errors in CX Lemma 12 are
$$
 O_P((\log(N/l))^{-P}) \quad\text{for every fixed }P. \tag{2}
$$
They are the distance of the inner law to the infinite-source law, and of the joint law to the product of marginals. The estimate transfers to the corresponding ordinary conditioned FK edge law by independent Bernoulli supplementation as in CX §7.2.

Here are details of the amplification. Put $T=\log(N/l)$, $d=T^{1/4}$, and use $s\asymp T^{3/4}$ bands $D_i=\{R_i/2<|z|\le R_i\}$ with radii between $le^{T/4}$ and $le^{T/2}$ separated by at least $10d$ in logarithm. Round radii to integers. Write $\alpha_i=\sum_{D_i}g\asymp R_i^2$. For the current from 0 to $X$ (either $x$ or a point in any later band), add a separate independent vacuum for band $i$. Let $V_i$ count visits of their joint source component to $D_i$, divided by $\alpha_i$.

For every fixed integer $k$, $E_X V_i^k\le C_k$ by (B.2) divided by $g(X)$, the bound $\sup_y\sum_{z\in D_i}g(z-y)\lesssim R_i^2$, and $g(X-z)/g(X)=1+O(e^{-c d})$ by (B.1). Put $h=d^2$. Form $U_i$ by counting sites connected to the inner boundary within the annulus $R_i e^{-2d}\le|z|\le R_i e^{2d}$, with the same normalization and a cap $h$. For any prescribed $M$,
$$
 E_X|V_i-U_i|\le C_M T^{-M}. \tag{3}
$$
Indeed the cap loss is at most $C_k h^{1-k}$, so take $k>2M+1$. Switching at a true visit, failure of a path from zero confined to the outer radius costs $O(e^{-8d})$ relative to the visit weight. This is CX Lemma 11 applied to a bounded cover of the outer sphere by boxes of a sufficiently small fixed fraction of its radius, with a vacuum added to the source current as needed. A path reaching the inner radius outside the actual joint source component requires a two-vacuum crossing on its complement. Conditioning on the component gives the same $O(e^{-8d})$ bound by Lemma 11 and this costs at most the cap. This repeats the localization in CX Appendix B with the moment order left free.

Write $P_i=\prod_{j<i}(1-U_j/h)$, and let $Z$ be any test of modulus at most one on the inner edges. With weights $w_i(z)=g(z)/\alpha_i$, the one-sided switch gives
$$
 E_X[ZP_iU_i]=\sum_{z\in D_i} w_i(z)E_z[ZP_i]+O_M(T^{-M}). \tag{4}
$$
For $X=x$ and any bounded joint test $F$ of the two edge restrictions one has, uniformly for $\|F\|_\infty\le1$,
$$
 E_x[P_iU_i F]=
 \sum_{z\in D_i} w_i(z)(E_z\otimes E_{zx})[P_i F]+O_M(T^{-M}), \tag{5}
$$
where the inner and earlier bands use the first current, the exterior uses the second. Earlier vacuum copies are independent.

For (4) replace $U_i$ by true visits and switch the original current with its $i$th vacuum at a visited $z$. The sources become $0z,zX$. A switching path missing all earlier registers suffices. The switched second source component reaching radius $L=\max(2l,R_{i-1}e^{2d}+2)$, omitting the second entry for $i=1$, costs $O((L/R_i)^4)$ by Lemma 11 divided by $g(X-z)$, with the distant leg canceling by the order bounds. For (5) we also need every exterior copy to change color. In the switched configuration take all first-color components meeting the observed exterior, and all second-color components meeting the exterior of radius $R_i e^{-2d}$. This has boundary $z,x$ and changes every observed exterior copy and no earlier copy provided the former components avoid the box of radius $R_i e^{2d}$ and the latter avoid radius $L$. The first source component stays short of the observation exterior except at cost $O((R_i/N)^4)$ by the same covering bound. The second source component has the preceding inner-penetration estimate. The vacuum components after revealing each source component have the required crossing bounds by adding another vacuum on its complement. These are exponentially small errors in $d$. As in CX Lemma 12, feasibility of any such subgraph depends only on total labeled counts. Fixing one feasible choice given the total gives a color involution, hence the lost weights on both sides agree. The switched mass factor $g(z)g(X-z)/g(X)$ differs relatively from $g(z)$ by $O(e^{-cd})$. This proves both formulas, first on finite cylinders and then by exhaustion and approximation of events.

The telescoping identity $1=P_{s+1}+h^{-1}\sum_{i\le s}P_iU_i$ holds also for every shorter prefix. By (4) with $Z=1$ applied before $i$, $E_z P_i$ differs from $E_x P_i$ by at most $O_M(sT^{-M})$ for $z\in D_i$. Thus $E_xP_{s+1}\le e^{-s/h}+O_M(s^2T^{-M})$. Inserting an inner test in the identity and applying (4) gives the same mixture for every remote endpoint, proving the first part of (2) by taking $M>P+4$ and sending one endpoint to infinity.

For the joint conclusion $P_i$ may bias the inner law. Instead of dropping it, replace the **exterior** factors $E_{zx}$ in (5) by a common law. Here is a reverse scan proving that replacement. Use fresh bands between $le^{5T/8}$ and $le^{3T/4}$ with the same spacing and cap, and endpoints $y,x$ for any $|y|\le le^{T/2}$, including zero. Normalization and localized tests on the bands are unchanged. Visits now have weight $g(u-y)g(x-u)/g(x-y)=g(u)(1+O(e^{-cd}))$ at a band point $u$. The bounds (3) and (4) for **forward** prefixes still hold, with starting source $y$ throughout, since it is far inside every inner band boundary and the gradient estimate controls the additional ratio $g(u-y)/g(u)$. In particular the full product has expectation $O_P(T^{-P})$ uniformly, using (4) with constant test.

Now telescope the very same product in **reverse** order with an exterior test inserted. Each prefix involves only larger bands. Switching at $u$ to sources $yu,ux$, transfer every copy in the exterior and in the preceding larger bands to the second color. It suffices that all first-color components meeting the exterior of the smallest previously observed radius avoid the box of radius $R_i e^{2d}$, and all second-color components meeting the exterior of $R_i e^{-2d}$ avoid the box containing $y$ of radius $le^{T/2}$ (or twice that). These are the same separated crossings and source estimates as in (5). The smallest previously observed radius is at least $\min(N,R_{i+1}e^{-2d})$, omitting the second entry for the outermost band. Thus each term after switching is the weighted expectation under $E_{ux}$ of the reverse prefix and exterior test, independent of $y$ up to $O_M(T^{-M})$. This proves exterior marginal comparison to $E_{0x}$ for all these $y$. Substitution into (5) costs at most the comparison error times the sum of the nonnegative mixture masses (bounded by applying (5) to one and telescoping). The resulting inner mixture agrees with the inner marginal to the same accuracy by testing only that restriction. This proves (2).

## 2. A near-square-root rate for CX (R10)

Use the finite measure of CX §7.3,
$$
 \rho_n(F)=n^{-8}\sum_{z\in\Lambda_n} E\sum_{p\in C_z\cap\Lambda_{Hn}} F(z,p,C_z),
$$
with fixed $H>2$. Then
$$
 \rho_n\left(\left|B_n^{-1}\sum_{q\in C_z\cap\Lambda_{Hn}}g(p-q)-1\right|\right)
 \lesssim_{\epsilon,H}(\log n)^{-1/2+\epsilon}. \tag{6}
$$
Take $J=\lfloor\log_2 n\rfloor$, $D=\lceil J^\eta\rceil$ with $0<\eta<\min(1/2,\epsilon)$. The mass stays between fixed positive constants. After shifting by the selected vertex the normalized measure is a mixture of conditioned FK laws with terminal $x=z-p$, with the portion $|x|\le n2^{-D/2}$ costing $O_H(2^{-D})$ by pair summation. Shell $s=2^j$ contributes $b_jY_s$, where
$$
 Y_s=L(s)\sum_{s\le|v|<2s}g(v)1_{\{v\in C_0\}},\quad L(s)=\sqrt{1+\log(1+s)},\quad
 b_j=1/(B_nL(s))\lesssim[J(1+j)]^{-1/2}.
$$
By CX (R9) shell second moments are uniformly bounded in the mixture and in the IIC. Omit the top $2D+O_H(1)$ shells at $L^1$ cost $O_H(D/J)$, the center at $O(J^{-1/2})$, and truncate $Y_s$ at $J$ for cost $O(J^{-1})$. Boundary cuts in retained shells cost $O_H(\sum b_j\sqrt{2^j/n})$ by Cauchy–Schwarz and the $O_H(2^j/n)$ layer mass.

For retained indices separated by at least $D$, place the inner and exterior observation cutoffs at one and two thirds of their logarithmic gap. CX (R6–7) make the membership errors $O(\mathrm{poly}(J)2^{-cD})$ in products of truncated tests. The outer tests here connect to the given terminal in the exterior. Formula (2) bounds edge-dependence by $O_P(J^2D^{-P})$. Single shell means compare to their IIC values with the same bound, using the inner marginal and a cutoff between the shell and the terminal. All estimates are uniform off the omitted terminal set, whose contribution costs $O_H(J^2 2^{-D})$. Taking $P>6/\eta$ gives covariance about the truncated IIC means $O(J^{-3})$. Nearby pairs instead cost at most a constant by (R9) in the **mixture**, with total weight at most
$$
 (2D+1)\sum b_j^2\lesssim D\log(2J)/J .
$$
Taking the square root and restoring omitted terms gives (6), since the IIC means sum to one when the original cutoff is restored. This improves a qualitative concentration input, without identifying a rate for the later hard-deletion step.

## 3. From the thermal comparison to a superlogarithmic spin error

For clarity, here $T=\log(1/t)$ with $t=\beta_c-\beta$, $\chi=\sum g_\beta\asymp1/t$. First the error in CX (B.4) is $O_P(T^{-P})$ for every fixed $P$. The changes to CX Appendix B are as follows.

* Keep their admissible range $e^{T/4}\le|X|\le e^{T/2}T^2$ but use $g_\beta(X)\ge T^{-K}(1+|X|)^{-4}$ with $K>P+10$. Summing the failed threshold costs $O(T^{4-K})$ under $g_\beta/\chi$, with exponentially small near and far tails by the subcritical bounds.
* Use only the forward proof (3–4), with the CX Appendix B bands between $e^{T/16}$ and $e^{T/8}$ and inner observation radius $O(e^{T/100})$. The terminal gradient error becomes $O(T^K e^{-cd})$, including a later-band terminal for which the mass-scale lower bound suffices. The ball sum in the moment bound is unchanged. The cost of the switched distant source entering an earlier register gains at most $T^K$ by the threshold. Localization of a visit uses a short leg with the near-critical lower bound. Thus all exponential errors still beat any prescribed power. Take $M>P+5$ in (3–4) to compare any two admissible inner laws.
* For two independent endpoints (one shifted by a unit bond), a separation below $e^{T/6}$ costs $O(e^{T/3}/\chi)$. Elsewhere use CX (A.1) with observation radius $h\asymp e^{T/100}$ and $r\asymp h^{1/4}$. The bound for replacing disconnection by local disconnection is exponentially small even multiplied by $T^{2K}$. The two inner-law comparisons make this local probability constant across good endpoints up to $O_P(T^{-P})$. Averaging identifies the constant to that precision. This proves the claimed strengthening of (B.4).

Write $V=\sum_v v_1^2g_\beta(v)$ and $b(k)=\sum_{i=1}^6\cos(k_i)/6$. By CX's exact derivative, its Fourier and second moment consequences now have errors
$$
 \partial_\chi\widehat g_\beta(k)=b(k)(\widehat g_\beta(k)/\chi)^2+O_P(T^{-P}),\qquad
 V'=2V/\chi+1/6+O_P(\chi T^{-P}).
$$
For the second use twice the required exponent and Cauchy–Schwarz against the absolute difference measure, with the scaled fourth moment bounded by CX. Integrating gives $V/\chi^2=2c_*+O_P(T^{-P})$ with $c_*=1/A$ by CX, using one extra power.

Fix $\chi_0$ large, $L=\log\chi_0$, and any $K_0>0$. Uniformly for $|p|_2\le L^{K_0}$,
$$
 \widehat g_{\chi_0}(p/\sqrt{\chi_0})/\chi_0=(1+c_*|p|_2^2)^{-1}+O_{P,K_0}(L^{-P}). \tag{7}
$$
Here the subscript indexes by susceptibility. Put $F(u)=\widehat g_{u\chi_0}(p/\sqrt{\chi_0})/\chi_0$ and compare to $F_*(u)=u/(1+c_*u|p|_2^2)$. On $[\delta,1]$, $\delta=L^{-D}$, the derivative differs from $(F/u)^2$ by $O_M(L^{-M})$ for arbitrary fixed $M$, since $|F|\le u$ and the cosine correction is exponentially small. At $\delta$, symmetry, the moment estimate and Taylor's theorem give
$$
 |F-F_*|\lesssim \delta^2 |p|_2^2 L^{-M}+\delta^3 |p|_2^4 .
$$
The difference satisfies an inhomogeneous linear equation with coefficient at most $2/u$, so amplification from $u$ to one is at most $u^{-2}$. Choose $D>P+4K_0+2$ and $M>D+2K_0+P+2$. This proves (7).

Finally for $R=|x|_2$ take $\chi_0=R^2(\log R)^{P+2}$ and smooth the scaled probability of $X/\sqrt{\chi_0}$ with a nonnegative smooth compactly supported unit-integral mollifier of radius $h=(\log R)^{-3P-10}$ about $y=x/\sqrt{\chi_0}$. Formula (7) compares this smoothed density to the smoothed massive continuum density $Y$ with Fourier transform $(1+c_*|p|^2)^{-1}$ up to any inverse power of $\log R$. Indeed integrate over $|p|\le L^{3P+12}$ using a sufficiently large exponent, and use rapid Fourier decay outside, paying $h^{-6}$. By (B.1) telescoped over the support, the lattice smoothing error after multiplying by $|y|_2^4$ is $O(h/|y|_2)$ plus a mesh error $O(1/(h\sqrt{\chi_0}))$ from summing the mollifier. The lattice density at the center is $\chi_0^2g_\beta(x)$. The same smoothing bound holds for $Y$ by differentiating its heat integral. Dropping the exponential time killing gives $A G(y)$. The **absolute** error is $O(|y|^{-2})$ in six dimensions, while the **relative** error is $O(|y|^2)$, which tends to zero. Indeed write $a=|y|_2^2/(4c_*)$ and divide the error integral by the massless integral. Substituting $t=a/s$ yields
$$
\frac{\int_0^\infty s^{-3}e^{-a/s}(1-e^{-s})\,ds}
{\int_0^\infty s^{-3}e^{-a/s}\,ds}
=\int_0^\infty t e^{-t}(1-e^{-a/t})\,dt\le a .
$$
Dividing by $a$ and using dominated convergence even gives relative error $a+o(a)$. The absolute error estimate follows because the denominator is $a^{-2}$. CX's Lebowitz estimate for restoring criticality costs $O(R^2/\chi_0)$ relatively. This proves (1).

## 4. What remains in the logarithmic exponent

Let $H(v)=P_*(v\in I)$ and
$$
 D_n=2\sum_{0<|v|\le n}g(v)\,[B_{|v|}H(v)-(g*g)(v)],\qquad c=A^3/(32\pi^3).
$$
Then for one finite constant $C_{\rm lat}$ and every fixed $P$,
$$
 B_n^2=c\log n+C_{\rm lat}+D_n+O_P((\log n)^{-P}). \tag{8}
$$
In particular the spin part alone does not generate a $\log\log n$ term here. This is an **absolute** error in the squared normalizer.

For a proof put $b_j=B_j-B_{j-1}$ at every integer radius (distinct from the weights in §2). The order estimates in CX give $b_j=O(1/(j\sqrt{1+\log j}))$ by shell counting. Summing $B_j^2-B_{j-1}^2=2B_jb_j-b_j^2$ leaves a constant $B_0^2-\sum_{j\ge1}b_j^2$ with tail $O(1/n)$ and the sum of $D_n$ and $2\sum g(v)(g*g)(v)$ over the stated range. This integer-radius step avoids a spurious nonsummable squared increment at dyadic radii.

By (1) the convolution at $|v|=R$ is $A^2/(16\pi^3 |v|_2^2)$ up to relative error smaller than each fixed inverse log power. Indeed the regions within $R^{1/2}$ of either pole cost $O(R^{-3})$ by the ball sum, including in the continuum. Elsewhere apply (1) to both legs and replace the homogeneous product by its integral on unit cubes with relative error $O(R^{-1/2})$ away from the excluded balls, extending the balls by a constant if necessary. The continuum convolution is the bilaplacian kernel as in CX §9. Thus the spin sum differs from
$$
 \frac{A^3}{32\pi^6}\sum_{0<|v|\le n}|v|_2^{-6}
$$
by a finite constant plus $O_P((\log n)^{-P})$, taking two extra powers before summation. Replacing by unit cube integrals costs another constant with $O(1/n)$ tail by the gradient bound on the homogeneous kernel. The radial ratio of two homothetic cubes is direction-independent and $|S^5|=\pi^3$, proving (8).

In Li's notation set $U_n=a_n\theta(n)/q-1$. Then
$$
 (R_n/A_{\rm cube})^2-1
 =2U_n+U_n^2+(1+U_n)^2\frac{D_n+C_{\rm lat}}{c\log n}
 +O_P((\log n)^{-P}).
$$
The left side has the same supremal exponent as the original error. For example if $D_n\sim d\log\log n$ and $U_n\sim u\log\log n/\log n$ with $2u+d/c\ne0$, the exponent would be one. I have no such asymptotics. CX §9 gives only a relative equivalent for the IIC comparison inside $D_n$, and (6) alone does not quantify hard deletion, the joint support limit, or cancellation in this display. These are substantive remaining gaps.

## Research record

[PC-91729](https://openrsi.foundation/openrsi-physics/commons/p/PC-091729/) · Partial result · External review pending

Feng-Yuan Kuang (Huazhong University of Science and Technology). Prepared with OpenAI GPT-6 via Codex.

**Reproduction.** From this directory run `python -I -B -X utf8 check.py` under Python 3.11 or later (standard library). Tests the forward and reverse telescoping weights, integer-shell subtraction, choice of Fourier cutoffs and the near-diagonal weight bound. These are auxiliary checks, with no simulated exponent or independent current-theorem verification.

[Program](check.py) · [Recorded output](check_output.txt) · [Research log](log.md)
