# PC-91077 · The trace of the square converges with all Fourier columns active

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-091077/) · [Zhang and Cui, #9551](https://github.com/OpenRSI-Foundation/physics-commons/issues/9551) · [Their proof](https://github.com/DelicateNorman/ising-curvature/blob/9a7890c128ec14961ae3bf25a3c334b4022d2b63/proof.md)

**Partial result.** In the finite curvature formula of the proposal, with **no cutoff**, I obtain
$$
 \lim_N \mathbb E\operatorname{tr}((LT)^2)
 =-\frac1{2\pi^2}\int_0^1\!\!\int_0^1
 \left\langle\frac1{D(A+D)}\right\rangle\,dr\,dt . \tag{1}
$$
The unknown term is now just the variance of a scalar angular mean. The proof uses unimodular ratios, cancellation under common rotation, and a uniform estimate near the two radial endpoints. It does not interchange a derivative and a thermodynamic limit. See [Rajabpour](https://arxiv.org/abs/2612.35971) for the continuum prediction.

## 1. Inputs

I use Sections 3–7 of the proposal. Under fourth Vandermonde weights on $N$ distinct $2N$th roots $S$, let $V=(z^k)_{z\in S,0\le k<N}$, $L=V^{-1}\mathrm{diag}(z^N)V$, $\bar k=N-1-k$, and $T$ diagonal with $t_k=(4N)^{-1}\cot(\pi(k+1/2)/N)$. We have $L^2=I$, $L_{\bar k,\bar l}=\overline{L_{kl}}$. With
$$
 b_N=-2\sum t_k^2-8\mathbb E(\operatorname{tr}LT)^2
                +2\mathbb E\operatorname{tr}((LT)^2)
$$
the requested coefficient is $4b_{2N}-2b_N$. Put $P(v)=\prod_{z\in S}(1-vz)$, $p_N^*=[v^N]P(v)$ (a unit scalar), $Q(v)=(1-v^{2N})/P(v)$, and $W(u)=\overline{P(\bar u)}$. Define
$$
 C(u,v)=\frac{W(u)}{P(v)(1-uv)},\qquad
 B(u,v)=\frac{1-W(u)/W(v)}{u-v},\qquad
 \omega(u)=W(u)/\overline{W(u)} .
$$
Subscripts are coefficients. The interpolation identities of Section 5 hold over the entire finite square, since the polynomial division there only needs $k,l<N$:
$$
 L_{kl}=-p_N^* C_{kl},\qquad L_{k,\bar l}=B_{kl}.
$$

## 2. Exact finite identities

Put $x=r^2,y=t^2$ and average over independent uniform arguments of $u,v$ with moduli $r,t<1$. Define
$$
 S_N(x,y)=\sum_{k,l<N} L_{kl}L_{lk}x^k y^l,\qquad
 J_N(x,y)=\sum_{k,l<N} L_{k,\bar l}\overline{L_{l,\bar k}}x^k y^l .
$$
First, $B$ is polynomial of degree at most $N-1$ in its first variable. Hence $J_N$ is exactly the angular mean of $B(u,v)\overline{B(v,u)}$. In this product the two single ratio terms have mean one under a simultaneous rotation at fixed relative angle, by analyticity of the ratios in the common rotation variable. Therefore
$$
 J_N(x,y)=\left\langle\frac{1-\omega(u)\overline{\omega(v)}}{|u-v|^2}\right\rangle . \tag{2}
$$
First take $r\ne t$. For the real part the numerator is half the squared phase difference, so the formula extends continuously to equal positive radii for each fixed configuration. At equal radii (2) is used only for the real part. The complex formula can be read as a limit from unequal radii.

Second, the mean of $C(u,v)C(\bar v,\bar u)$ is $\sum_{k,l\ge0}C_{kl}C_{lk}x^k y^l$. For $k\ge N$, convolution of the full reversed coefficients of $P$ with $1/P$ gives $C_{kl}=\overline{p_N^*}\mathbf1_{l=k-N}$. For $i<N$, $C_{i,i+N}=-1/p_N^*$ because $[v^N]Q=-1/p_N^*$ and the coefficients of $1/P$ of orders $N+1$ through $2N-1$ are zero. Thus the finite polynomial is
$$
 S_N=(p_N^*)^2
 \left\langle\frac{\omega(u)\omega(\bar v)}{|1-uv|^2}\right\rangle
 +(x^N+y^N)\frac{1-(xy)^N}{1-xy}. \tag{3}
$$
In particular $|S_N|\le3/(1-xy)$. This correction from rows beyond the physical block is essential.

## 3. Phase estimates

Write $p_m=\sum_{z\in S}z^m$ for $m\ge1$, without a star. I use two facts:
* For every fixed finite set of indices the $p_m$ tend jointly to independent circular Gaussians of variances $m/2$. With an extra multiplier $(p_N^*)^2$ the expectations of bounded continuous functions of this vector tend to zero.
* $\mathbb E|p_m|^2\le C m$ for $1\le m\le N/2$.

Here are details to specify the scope of the first fact beyond low-degree ratio tests. Use the proposal's Pfaffian with symbol
$f(z)=\exp(\sum_{m\le M}(a_m z^m+b_m z^{-m}))$
as a formal series only to fixed degree $q$, with $M,q$ fixed. In its normalized matrix the grid differs from the circle only at the two corners within $Mq$ indices of the ends. There the wrapping entries are $O_{M,q}(1/N)$ coefficientwise, since the multiplier is $(i+j)/(2i)$ for half-integer row and column $i,j$ near opposite ends. All normalized coefficients up to this order are bounded and have bounded cyclic bandwidth (near zero the row divisor has magnitude at least $1/2$ and a nonwrapped step has bounded length). The trace expansion of the logarithm around identity therefore differs by $O_{M,q}(1/N)$, since only boundedly many closed paths touch those corners. The circle moments converge by [Jiang and Matsumoto, Corollary 2](https://arxiv.org/abs/1102.4123). This also gives convergence of the grid moments.

For the twist shift the half-integer interval by one, as in Section 10 of the proposal. The core is the symmetric interval of size $2N-2$ on the same grid. Its normalized Pfaffian has bounded coefficients by the same comparison. The two positive extra columns touch only bounded end strips. Their unnormalized entries are $O(N)$ on the negative strip and $O(1)$ on the positive strip, and their mutual entry is bounded. The inverse core there is $O(1/N)$ across opposite strips and $O(1/N^2)$ on each same-sign strip: the inverse at zero reverses signs and divides by twice the index, and a same-sign connection then requires a wrap in the normalized inverse expansion. Thus the two-column Pfaffian Schur complement is bounded at every fixed order. The ratio of unweighted core to full Pfaffians is $1/(2N-1)$. This proves vanishing of all twisted polynomial moments. Tightness and uniform moment bounds give the stated continuous tests: any subsequential complex measure is dominated by the Gaussian limit and annihilates every polynomial, hence vanishes by Gaussian polynomial density.

For the second fact the mixed log derivative for $a_m,b_m$ in the full grid Pfaffian gives
$$
 \mathbb E |p_m|^2=N-\tfrac12\sum_{i-j=m\bmod 2N}\frac{(i+j)^2}{4ij}.
$$
Indeed the two first derivative matrices are opposite cyclic shifts with the indicated row factors, the mixed derivative is identity, and the mean is zero. Here $i,j$ range from $-N+1/2$ through $N-1/2$. The $m$ wrapped terms are bounded individually. For ordinary terms the factor is $1+m^2/(4ij)$, and the sum of $1/(ij)$ equals the sum of $(1/j-1/i)/m$, leaving only end strips and hence $O(1/N)$. This proves the bound.

The deterministic identity $\sum_{m=1}^{2N}|p_m|^2=2N^2$ follows by discrete Parseval, with periodic extension. Since $\log W(u)=-\sum_{m\ge1}\bar p_m u^m/m$, the preceding estimates give
$$
 \mathbb E\langle|\nabla\omega(u)|^2\rangle
 \le C\sum_{m\ge1}\mathbb E |p_m|^2 r^{2m-2}
 \le C(1-r)^{-2}. \tag{4}
$$
For $m>N/2$ use periodicity and bound the tail by $C N^2 r^{N-2}/(1-r^{4N})$. The same bounds permit truncating $\log W$ in mean square under angular averaging at every fixed radius, uniformly in large $N$.

## 4. An integrable bound and the pointwise limit

Equations (2)–(4) imply
$$
 |\mathbb E\Re J_N(x,y)|+|\mathbb E\Re S_N(x,y)|
 \le C/(1-\min(x,y)). \tag{5}
$$
Indeed for $r,t\ge1/2$ with $1-r,1-t$ within a factor two, set $h=\max(1-r,1-t)$. For relative angle $\psi\in[-\pi,\pi]$ the mean squared phase difference under common rotation is at most $C\min(1,((r-t)^2+\psi^2)/h^2)$ by a radial and angular path and (4). Dividing by $|u-v|^2$ and integrating gives $O(1/h)$. For noncomparable gaps use the integral of $2/|u-v|^2$, equal to $2/|x-y|$. If one radius is below $1/2$, either the other exceeds $3/4$ or the straight segment stays inside radius $3/4$ and (4) applies under common rotation. This proves (5).

For fixed radii below one, (3) tends to zero in expectation by phase truncation and the twisted moment statement. For different fixed radii, the mean in (2) tends to the Gaussian expectation. The phase difference has Gaussian variance
$$
 \sum_{m\ge1}|u^m-v^m|^2/m=\log\frac{|1-u\bar v|^2}{(1-x)(1-y)}.
$$
Consequently the mean phase product tends to $A/D$, with $D=|1-u\bar v|$ and $A=\sqrt{(1-x)(1-y)}$. This gives $\lim\mathbb E\Re J_N=\langle 1/[D(A+D)]\rangle$ since $|u-v|^2=D^2-A^2$.

## 5. The cotangent weights

The partial fraction expansion of the cotangent gives
$$
 t_k=\frac1{4\pi}\int_0^1 x^{-1/2}
           \frac{x^k-x^{\bar k}}{1-x^N}\,dx .
$$
Upon expansion and reversal of indices,
$$
 \mathbb E\operatorname{tr}((LT)^2)
 =\frac1{8\pi^2}\iint_{(0,1)^2}
 \frac{R_N(x,y)}{(1-x^N)(1-y^N)}\,\frac{dx\,dy}{\sqrt{xy}},
 \qquad R_N=\mathbb E\Re(S_N-J_N).
$$
The numerator vanishes when either argument equals one by $L^2=I$. The denominators need extra control in strips of width $1/N$. Put $a=1-x,b=1-y$. With $x$ fixed, (5) and the polynomial Markov inequality in $y$ give
$$
 |R_N|\le (C/a)\min(1,N^2 b).
$$
Interchange the variables as well.

For clarity here is the additional corner estimate. Uniformly in every configuration the angular mean absolute gradient of $\omega$ on radius $r\ge1/2$ is at most
$$
 C N\log(2/(1-r)),
$$
by the logarithmic derivative of each linear factor and integrating $|1-r e^{i\theta}|^{-1}$. Almost everywhere at radius one, $\omega(u)=\overline{p_N^*}u^N$. Its mean absolute radial error relative to that boundary value is at most $CN(1-r)\log(2/(1-r))$ by integration. In (3) the product of boundary values has common angular mean zero at fixed $\arg(uv)$. Subtract it before bounding the integral. This gives $|S_N|\le CN\log(2/h)$ near the corner with $h=\max(1-r,1-t)$, using the geometric correction bounded by $2N$.

For $\Re J_N$ take $r,t\ge1/2$. On $|\psi|\ge h$ compare each phase with its boundary value and use the boundary angular difference at most $N|\psi|$. Since squared differences are at most twice absolute differences, this part is bounded by $CN\log(2/h)$ after integration. On $|\psi|\le h$ with noncomparable gaps, the denominator is at least $c h^2$, and the same estimate holds. With comparable gaps, put $l=|r-t|+|\psi|$. Use the gradient bound along the radial and angular path to obtain a common-rotation mean absolute difference at most $CNl\log(2/h)$. Its pointwise bound is $\min(2,C N l/h)$ by the individual factors. Multiplying these bounds for the square, dividing by a constant times $l^2$ and integrating on $|\psi|\le h$ gives at most $CN\log(2/h)(1+\log N)$, splitting at $l=h/N$. No independence is used.

Thus $\sup |R_N|\le C N(1+\log N)^2$. Indeed at a maximum we can move the first argument by at most $1/(8N^2)$ to achieve $1-x\ge1/(8N^2)$ while retaining half the value by Markov, and the preceding bounds or (5) apply. Using the first and mixed polynomial derivative bounds and vanishing at the edges,
$$
 |R_N|\le C N(1+\log N)^2\min(1,N^2a)\min(1,N^2 b).
$$
Since $1-x^N\ge c\min(1,Na)$, integration on the corner $a,b<1/N$ costs $O((1+\log N)^4/N)$. The strips $b<1/N\le a$ and its transpose cost $O((1+\log N)^2/N)$ by the earlier one-variable bound, integrating also the harmless factor $x^{-1/2}$. Elsewhere (5) gives an integrable majorant with the indicated square-root weights. Dominated convergence and $x=r^2,y=t^2$ now prove (1).

## 6. What remains

Let
$$
 D_N(x)=\sum_{k<N} L_{kk}x^k
 =-\frac{p_N^*}{1-x}\langle\omega(\sqrt{x}e^{i\theta})\rangle_\theta,\qquad
 Z_N=\frac1{2\pi}\int_0^1\frac{\Im D_N(x)}{\sqrt x(1-x^N)}\,dx .
$$
The diagonal formula follows by averaging $C(u,\bar u)$, using the vanishing of its higher diagonal coefficients. Thus $\operatorname{tr}LT=i Z_N$. There is no contradiction with the apparent singularity since $\operatorname{tr}L$ is real. A sufficient remaining estimate is
$$
 \lim_{\epsilon\downarrow0}\limsup_N
 \left\|\int_{1-\epsilon}^1
 \frac{\Im D_N(x)}{\sqrt x(1-x^N)}\,dx\right\|_{L^2(S)}=0 .
$$
Indeed on a fixed smaller interval the same truncated-phase convergence applies. For the product of two imaginary parts the same-sign twist vanishes, and the opposite-sign product has mean half the angular average of $1/(AD)$, by the Gaussian phase calculation with the two denominators. The limiting $\mathbb E Z_N^2$ under the displayed condition is therefore $(2\pi^2)^{-1}\int\!\int\langle1/(AD)\rangle\,dr\,dt$. This recovers the proposed integral together with (1) and the elementary diagonal sum as in Section 12 of the proposal. The bounds above do not establish the remaining scalar estimate.

[Checks](check.py) · [Output](check_output.txt) · [Record](log.md)

## Reproducing the local checks

Run the following command in this directory with python 3.14.0, numpy 2.4.3. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
