# PC-91412 · A 34-layer mass stack with at most 132.56 interfaces per natural log length

Feng-Yuan Kuang · Huazhong University of Science and Technology · AI-assisted research note · 2026-12-31

**Partial result.** For [PC-91412](https://openrsi.foundation/openrsi-physics/commons/p/PC-091412/) with unit springs, device masses 1 and 2, and leads of mass 16, one computable infinite word has
$$
 J_n=132.56\log n+O(1),\qquad
 \sup_{n\ge1} n\int_0^{1/2}|t_n(\omega)|^2\,d\omega<\infty .
$$
Thus $A_*\le132.56$. The construction uses the two-phase stack of [Zequn Xie, #15600](https://github.com/OpenRSI-Foundation/physics-commons/issues/15600), with its [fixed proof](https://github.com/zqxie77/physics-commons/blob/b158adf946cac70d1206707225f68ef7dfa21b24/solutions/zqxie77/PC-91412/submission/proof.md) as input. Xie proved 132.8, superseding the [nine-layer bound #14711](https://github.com/OpenRSI-Foundation/physics-commons/issues/14711) and our earlier eleven-layer estimate. The independent-layer formulation is in [proposal #14022](https://github.com/OpenRSI-Foundation/physics-commons/issues/14022). Here I extend the 25 shared gaps in Xie's word to 33 and give an independently implemented certificate. Bounding the derivatives in the two angles directly shortens the necessary quadrature. The result places no lower bound on the optimum.

## 1. Word and normalization

Use the coordinates, lead comparison, uniform-direction identity and integer averaging of #15600. Start in mass 1 with length $U$, then alternate the other 33 layers with lengths $w_j X$ at odd $j$ and $w_j Y$ at even $j$, where
$$
\begin{aligned}
 w={}&(7,2,4,5,6,8,5,7,4,1,5,3,5,2,1,4,3,1,2,3,3,5,1,2,6,\\
 &4,4,8,3,7,9,6,9).
\end{aligned}
$$
The first 25 multipliers reverse the previously published list. The phase degrees are $d_x=77,d_y=68$. There are 34 changes including the return to mass 1 for the next block.

For clarity, in the bond coordinates of #15600 the change from mass $i$ to $j$ is a diagonal stretch with exponents $\pm\frac12\log(Z_j/Z_i)$, where $Z_i=\sqrt{i/(1-i\omega^2/4)}$. The positive internal exponent lies in
$$
 h_0=(\log 2)/4\le h=\tfrac14\log[2(1-\omega^2/4)/(1-\omega^2/2)]\le \tfrac14\log(15/7)<.191.
$$
In the circular basis write $H_s$ for the symmetric matrix with diagonal $\cosh s$ and off-diagonal $\sinh s$, and $R(z)=\operatorname{diag}(e^{iz},e^{-iz})$. With $z_j=x$ for odd $j$, $y$ for even $j$, take the column
$$
 v_0=(\cosh h,\sinh h)^t,\qquad v_j=H_{(-1)^j h}R(w_j z_j)v_{j-1},\qquad \beta=(v_{33})_2 .
$$
A uniform angle for $U$ first makes the input direction uniform modulo sign. The remaining uniform mean inverse stretch, by #15600 equation (4), is
$$
 F(h)=\pi^{-2}\int_{[0,\pi]^2} f(\beta)\,dx\,dy,\qquad
 f(b)=\frac{1}{\operatorname{AGM}(1,\sqrt{1+|b|^2})}
 =\frac2\pi\int_0^{\pi/2}\frac{dt}{\sqrt{1+|b|^2\sin^2 t}} .
$$
The finite certificate below gives $F(h)<0.773763$ uniformly. Decimal bounds in this note denote rationals.

## 2. Interpolation in the contrast

Run `python -I -B verify.py` with NumPy. See the [program](verify.py) and [output](output.txt). The integer and fraction operations in the curvature calculation require no floating-point assumptions.

Write $\beta=\sum_{k\ {\rm odd}} P_k(x,y)(\cosh h)^{34-k}(\sinh h)^k$. The integer arrays in the program represent the two row polynomials by $k$ and the cumulative positive rotation indices. A negative rotation contributes no index and a positive one contributes its multiplier. The corresponding frequencies at the end are $(2a-d_x,2b-d_y)$, so the ordinary dot product is the normalized torus inner product. The rotation therefore shifts only row one. Switching rows at a boost increments $k$ and contributes the sign of the boost. The shift never wraps a nonzero coefficient. For any $k$, the absolute sum of coefficients is bounded by $\binom{34}k$ by counting switches. Even the absolute dot-product sums fit in signed 64 bits since $\binom{34}{17}^2<2^{63}$. This gives the exact Gram matrix $G$ of the $P_k$.

At $h_c=\log(6/5)$ we have $\cosh h_c=61/60$, $\sinh h_c=11/60$ and $|h-h_c|\le .01$. Write $a_k=(\cosh h)^{34-k}(\sinh h)^k$. The recursion $a'_k=(34-k)a_{k+1}+ka_{k-1}$ computes every derivative at the center with common denominator $60^{34}$, omitting zero-coefficient endpoints. Use $M_j$ equal to an upper bound for $\sqrt{(a^{(j)})^tG a^{(j)}}$ at $h_c$ for $1\le j\le9$, restricting to odd entries after differentiation. For $j=10$ use $M_{10}=700\cdot34^{10}$ on the whole interval by the product rule and $\|H_s^{(i)}\|\le e^{|s|}$, $e^{34\cdot .191}<700$. Thus for $i=1,2$ the normalized torus norm is at most
$$
 D_i=\sum_{j=i}^{10} M_j\frac{.01^{j-i}}{(j-i)!}.
$$
The last term bounds the integral remainder. As in #15600, the Hessian of $f$ on the real plane is bounded below by $-I/2$ and the gradient norm is at most $1/2$ by differentiating its integral. We get
$$
 F''\ge-\tfrac12(D_1^2+D_2)>-661,
 \qquad D_1<29.149,\quad D_2<471.757.
$$

## 3. Quadrature using measured derivative bounds

The following data are sufficient. The sampled derivative column includes a safety margin of $10^{-4}$. Each derivative is measured on a $1024\times1024$ grid. $M$ bounds both continuous first angular derivatives of $\beta$ in modulus. The quadrature for $F$ uses $N$ nodes per variable and includes all errors in the last column.

| $h$ | sampled derivative below | $M$ | $N$ | grid mean below | quadrature error below | upper bound on $F$ |
|---|---:|---:|---:|---:|---:|---:|
| $h_0$ | 356.006 | 380 | 3400 | .773760853 | .000000598 | .773763 |
| .177 | 381.772 | 420 | 2400 | .765205044 | .000265 | .7675 |
| .184 | 435.758 | 470 | 2200 | .748859725 | .001850 | .757 |
| .191 | 497.971 | 530 | 2200 | .732262826 | .005010 | .748 |

For either derivative, project its two real components onto the real unit direction of a maximum. The derivative of that projection vanishes at the maximum. The trigonometric Bernstein inequality applied twice, as in the quadrature argument of #15600, bounds the loss in moving to the nearest grid node by at most the supremum times
$$
 \tfrac12((d_x+d_y)\pi/2048)^2 .
$$
This proves the stated $M$. The continuation over a period of length $2\pi$ uses only sign changes at shifts by $\pi$.

Complexify one variable at a time in the two real components $B=(\Re\beta,\Im\beta)$. In the odd Taylor terms the first derivative is bounded by $M$. The subsequent derivatives are bounded by $M\,77^{k-1}$ at order $k$, by iterated Bernstein on real projections. Thus $\|\Im B\|\le M\sinh(77|v|)/77$ at imaginary displacement $v$. Let $s=.95\cdot77/M$ and $r=(s-s^3/6)/77\le\operatorname{arsinh}(s)/77$ by integration of $(1+s^2)^{-1/2}\ge 1-s^2/2$. On the strip of half-width $r$, the bilinear continuation of $1+\sin^2(t)\,B\cdot B$ has real part at least $1-.95^2$. Therefore the Fourier coefficients of the $\pi$-periodic integrand $f$ are bounded by $(1-.95^2)^{-1/2}\exp(-2|k|r)$ by contour shift. Only multiples of $N$ survive the equally spaced grid. Applying the error estimate in each variable with the other always real yields
$$
 \mathrm{error}\le\frac{4}{\sqrt{1-.95^2}(e^{2Nr}-1)}
 < \frac{13}{\sum_{j=1}^{49}(2Nr)^j/j!}.
$$

On each contrast interval $[a,b]$ the upper chord needs an added $(661/2)(h-a)(b-h)$ by §2. The first interval uses $(661/2)(.177-.17328)^2<.773763-.7675$, so the negative chord slope absorbs this addition. The other intervals use $.7675+(661/8)(.007)^2<.773763$.

## 4. Arithmetic safeguards

All transcendental inputs in [verify.py](verify.py) use rational enclosures before conversion. The Machin formula and alternating arctangent sums bracket $\pi$ to $10^{-25}$. The first phasor uses sine and cosine series through degrees 11 and 10, rounded down on a $2^{-78}$ grid. The twelfth-order remainder is below $10^{-30}$. Iteration rounds each coordinate down on the same grid. The initial phasor error is below $4\cdot2^{-78}$ and at most $9N\le45000$ iterations amplify previous error by at most $1+4\cdot2^{-78}$ each, adding at most $6\cdot2^{-78}$ per step. The final converted components thus have absolute error below $10^{-15}$. For $e^{h_0}$ the code takes a scaled fourth root by integer square roots. Other exponentials use the first 24 Taylor terms with the omitted tail bounded by twice the first omitted absolute term. This suffices also for the hyperbolic coefficients via $(e^h\pm e^{-h})/2$.

As with #15600, assume elementary NumPy binary64 additions, subtractions, products, divisions and square roots individually rounded to nearest, without reassociation. Rotation and boost are implemented as separate real operations. The grid tracks a four-real-component column and, on the derivative grid only, the two angular derivatives. Before a rotation the affected derivative column $D$ becomes $D+w_j Jv$, where $J$ acts by $i$ and $-i$ on the respective complex coordinates. The exact column after $k$ boosts has norm at most $K_k=e^{kh}$ and each derivative has norm at most $77K_k$ by the product rule.

Here is a roundoff budget in Euclidean norm. Each real output of a rotation or boost is a sum of two products with coefficients at most 2 in modulus and coefficient errors at most $10^{-15}$. For input of norm $R$ the local four-vector error is at most $10^{-14}(R+1)$ using unit roundoff $2^{-53}$ and subnormal error below $10^{-300}$. The derivative update uses an exact integer at most 9, so its local error is at most $10^{-14}(1+\|D\|+\|v\|)$. As long as the incoming computed norms are at most $2K_k$ and $78K_k$ respectively, one rotation followed by one boost adds local error less than $10^{-12} K_{k+1}$ to the ordinary column and $10^{-10}K_{k+1}$ to either derivative. Indeed the updated derivative has norm below $97 K_k$, rotation is isometric, and a boost has norm below 1.22. Dividing cumulative errors by $K_k$, these satisfy
$$
 E_{k+1}\le E_k+10^{-12},\quad
 D_{k+1}\le D_k+9E_k+10^{-10},
 \qquad E_1\le10^{-12},\quad D_1=0 .
$$
The bounds close by induction. Since all $K_k<700$, the final absolute ordinary error is below $3\cdot10^{-8}$ and derivative error below $2\cdot10^{-5}$. Taking a two-coordinate norm costs less than the remaining $10^{-4}$ margin.

At the mean grid the reciprocal of the geometric mean after five AGM steps is always an upper estimate in exact arithmetic, since that mean increases to the limit. The estimate $z=\sqrt{1+|\beta|^2}$ has relative error below $4\cdot10^{-8}$ by the unit Lipschitz bound and $z\ge1$. Both mean updates are positive, monotone and homogeneous, so relative input error propagates with at most a further $10^{-14}$ per step from rounding. Taking the reciprocal contributes less than the remaining safety allowance of $10^{-6}$ in the code. The reciprocal is rounded upward to multiples of $2^{-36}$ and accumulated as integers, doubling interior rows by simultaneous conjugation and using each end row once. The sum fits in 64 bits by the asserted bound. No floating-point sum over the grid is used.

## 5. One mass sequence and all prefixes

For completeness, apply the integer selection argument of #15600 with $b=\exp(34/132.56)$ and $L=\lfloor b^j\rfloor$ at level $j$. Let $U,X,Y$ independently be $L$ plus the sum of two independent uniforms on $\{0,\dots,L-1\}$. Each block has length in $[146L,438L]$. Write $S$ for the scaled product before that block and
$$
 V(S)=\int_0^{1/2}(1-4\omega^2)^{-1/2}\|S\|^{-1}d\omega .
$$
Using the image of a top real singular vector of $S$, the inverse norm after appending the block is at most $\|S\|^{-1}$ times the inverse stretch of this direction in the block. Convolve the latter function with a finite product Fejér kernel in the three angles to uniform error below $10^{-6}$, preserving its mean. Uniformity follows by compactness in angles, contrast and entering direction. Every nonconstant character gains a factor bounded by $\min(1,(L|\sin(k\theta_m)|)^{-2})$ from one nonzero index $k$, with $\theta_m=2\arcsin(\sqrt m\,\omega/2)$ and $m=1$ or $2$. Each sine has finitely many simple zeros. At $\omega=1/2$, $2\cos\theta_m=2-m/4$ is rational but nonintegral and thus cannot be a root of unity plus its inverse. Integration against the weight therefore costs $O(1/L)$ per remaining mode using $\|S\|^{-1}\le1$. This yields
$$
 \mathbb E V(S_{\rm next})\le .773764 V(S)+O(1/L).
$$
Choose a triple within $1/L$ of the finite minimum, computably by approximating the weighted integrals with $2\omega=\sin t$ as in #15600. The contraction satisfies $.773764\,b<1$ by the exponential series bound in the verifier. The resulting $V(S_j)=O(b^{-j})$ extends to any partial block at a fixed multiplicative cost because there are at most 34 bounded changes. The mass-16 lead comparison of #15600 equation (2) bounds the transmission integral by a constant times this weighted inverse-norm integral. A prefix in level $j$ has length comparable to $b^j$ and $34j+O(1)$ internal changes. This proves the claimed upper bound uniformly over all prefixes.
