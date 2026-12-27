# PC-91095 · Logarithmic correction for every Erlang order and rigidity of the rates

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-091095/) · [Zhang and Cui, #9621](https://github.com/OpenRSI-Foundation/physics-commons/issues/9621) · [Proposal proof](https://github.com/DelicateNorman/brownian-two-stage-reset/blob/50e37807567bc97ad1cb99c69d40c13227726976/proof.tex)

**Overlap and additional results.** [Soga, #10165](https://github.com/OpenRSI-Foundation/physics-commons/issues/10165) gives the same answer for two stages, with a [strip test and related upper quadrature](https://github.com/gawakkyu0603-bit/physics/blob/main/OpenRSI-Physics/physics-commons-pc91095/solution.md). I make no priority claim for that case. My argument in the rate half-plane extends to every fixed integer order $m\ge2$ with logarithmic coefficient $m$ and proves a uniform $O(\sqrt M)$ counting discrepancy for the locations of all near-optimal rates, including the original two-stage case. See Sections 6–7.

**Proposed complete solution.** Put $L=\pi\sqrt{6M}$. I obtain two constants independent of $M$ such that, for all large $M$,
$$
 0<c\le \frac{J_M-1}{L^4 e^{-2L}}\le C<\infty .
$$
Thus the limit is **2**. Constants denoted by $C,c$ may change. The proposal obtains the leading exponential and an $O(\log M)$ remainder in its logarithm. I use its loss identity and adapt its quadratic contour phase, related to [Darrow](https://arxiv.org/abs/2612.31705). The lower bound uses an annihilating Laplace test with an area norm. The upper bound uses the parameter $s=1+e^t$, compression of the low nodes and an $L^2$ Mellin estimate. For the target law see [Evans and Ray](https://arxiv.org/abs/2410.01941).

## 1. Normalization

Write $g_s(x)=(1+sx/2)e^{-sx}$ for success at physical rate $s^2$, $G$ for a positive linear combination of at most $M$ such functions and $q=e^xG$. As in Section 2 of the proposal,
$$
 J(G)-1=\iint \min(x,y)e^{-x-y}
 \frac{(q(x)-q(y))^2}{q(x)q(y)}\,dx\,dy . \tag{1}
$$
Indeed the hitting transform $e^{-sx}$ and clock survival $(1+s^2t)e^{-s^2t}$ give $g_s$. The expected duration used is $(2-(2+sx/2)e^{-sx})/s^2$, with second derivative $-g_s$ and zero value at zero and zero derivative at infinity. Thus the mixture duration is $\int\min(x,y)G(y)dy$. Divide by success, average against $2e^{-2x}$ and symmetrize to get (1). Scaling all weights has no effect. Also
$$
 \int_1^\infty 2s^{-3}g_s(x)\,ds=e^{-x}
$$
by differentiation of $s^{-2}e^{-sx}$. No finite mixture gives equality in (1) since $G''(0)=0$.

Write $J(G)-1=\delta^2=e^{-2D}$. For the lower bound it suffices to consider $D$ large. Choosing a slice $1\le y\le2$ in (1) and setting $U=G/q(y)$, $f=U-e^{-x}$ gives
$$
 \int_0^\infty\min(x,1)|f(x)|^2/U(x)\,dx\le C\delta^2 .
$$
As $U$ decreases, integration over $[x/2,x]$ for $x\le1$ and the pointwise inequality $f^2/U\ge U-2$ give
$$
 U(x)\le C(1+\delta^2/x^2)
$$
also for $x\ge1$ by monotonicity. For any real test $h$,
$$
 \left|\int f h\right| \le
 C\delta\left(\int_0^\infty |h(x)|^2(1+x^{-1}+\delta^2 x^{-3})\,dx\right)^{1/2}. \tag{2}
$$

## 2. Tests vanishing on all chosen rates

With the actual positive parameters $s_j$ define in the open right half-plane
$$
 B(z)=\prod_j\frac{z-s_j}{z+s_j},\qquad
 \rho_a=\sum_j\min(s_j/a,a/s_j),\qquad N_a=1+\rho_a,\qquad
 F_a(z)=\frac1a\left(\frac{z/a}{(1+z/a)^2}\right)^{24} B(z)^2
$$
for $a\ge1$. Put
$$
 H_a(z)=2z^2\int_0^\infty \frac{F_a(z+t)}{(z+t)^3}\,dt .
$$
Then $H_a-zH_a'/2=F_a$ by integrating a derivative along this ray. Here are estimates with constants independent of the number and locations of parameters.

Let $r=|z|/a$, $w=\Re z/a$, $v=t/a$, $u=|z/a+v|$. We have $u\asymp r+v$. Each factor in $|B(z+t)|^2$ is $1-4s_j\Re(z+t)/|z+t+s_j|^2$. Since $(u+s_j/a)^2\le(1+u)^2\max(1,s_j/a)^2$,
$$
 |B(z+t)|^2\le \exp\left(-4\rho_a(w+v)/(1+u)^2\right)
 \le C(1+u)^{12}(1+N_a(w+v))^{-4}.
$$
For the second bound use $(1+\rho_a(w+v))\le(1+u)^2(1+\rho_a(w+v)/(1+u)^2)$ and $1+w+v\le1+u$. The remaining factor in the integrand, after taking out $2r^2/a$, is bounded by $C u^{-3}\min(u,u^{-1})^{24}$. Thus the integrand apart from $2r^2/a$ is bounded by $C(1+r)^{-10}(1+N_a(w+v))^{-4}$. Integrating in $v$ gives
$$
 |H_a(z)|\le \frac{C}{aN_a}\,r^2(1+r)^{-10}(1+N_a w)^{-3}. \tag{3}
$$

These holomorphic functions are Laplace transforms of real tests $h_a$. For clarity, take the inverse Fourier transform on a line $\Re z=\sigma>0$ with kernel $e^{i x\Im z}$ and multiply by $e^{\sigma x}$. Rectangular contour shifts by (3) make the result independent of $\sigma$ and zero for $x<0$ by sending $\sigma$ to infinity. Fourier inversion on each line and conjugation symmetry give the assertion. In particular
$$
 \int_0^\infty g_s h_a\,dx=F_a(s).
$$
For any finite linear combination $H$ and its test $h$, the squared norm in (2) is, up to fixed factors,
$$
 \lim_{\sigma\downarrow0}\int_{\mathbb R}|H(\sigma+it)|^2dt
 +\int_{\Re z>0} (1+\delta^2(\Re z)^2)|H(z)|^2\,d\mathrm{area}(z).
$$
This follows by Plancherel and integration of $e^{-2\sigma x}$ with weights $1,\sigma^2$.

For any subset of $a=e^i$, $0\le i\le D/3$ integer, the test for $H=\sum d_i H_{e^i}$ consequently satisfies
$$
 \|h\|_{(2)}^2\le C\sum_i |d_i|^2(N_{e^i}^{-3}+e^{-i}N_{e^i}^{-2}). \tag{4}
$$
Here $\|h\|_{(2)}$ denotes the norm inside (2). To check the estimate, use weighted Cauchy–Schwarz pointwise with summable weights $\min(r,r^{-1})$ over the geometric scales. Dividing the square of (3) by this weight still leaves an integrable radial majorant bounded by $C(1+r)^{-12}$. The area integral in units of $a$ gives $C/N_a^3$, since integration in $w$ supplies an additional $1/N_a$. The extra squared real-part weight costs at most a constant as $\delta a\le1$. The boundary integral costs $C/(aN_a^2)$.

## 3. Charging the logarithmic correction

Put $t_j=\log s_j$ and
$$
 K(t)=-\log B(e^t)^2=\sum_j 2\log\coth(|t-t_j|/2).
$$
All singularities are integrable. The kernel has integral $\pi^2$ on the line by expanding it as $4\sum_{m\ge1,\ m\ {\rm odd}}e^{-m|t|}/m$. Thus $\int K\le M\pi^2$. On $[i,i+1]$, the integral of each translated kernel is bounded by $C e^{-|i-t_j|}$ using integrability at distances below two and exponential decay elsewhere. Hence
$$
 \int_i^{i+1} K(t)\,dt\le C\rho_{e^i}.
$$

The tests annihilate $U$. Against $e^{-x}$ their pairing is $\int_1^\infty 2s^{-3}F_a(s)\,ds$ by the continuous mixture, with Fubini justified by pairing $|h_a|$ with $e^{-x}$. For $a=e^i$ the pairing is nonnegative and bounded below by
$$
 c e^{-3i}\int_i^{i+1}e^{-K(t)}\,dt .
$$
First use a single test in (2), (4). Jensen's inequality gives $\int_i^{i+1} K\ge D-3i-C$, so $N_{e^i}\ge c(1+D-3i)$ for $0\le i\le D/3$. Now take **all** $0\le i< n=\lfloor D/3\rfloor$ with $d_i=(1+D-3i)^{3/2}$. Equation (4) bounds the squared norm by $C\sum_i[1+e^{-i}(1+D-3i)]\le CD$. Thus
$$
 C\sqrt D e^{-D}\ge
 c\sum_{i=0}^{n-1}(1+D-3i)^{3/2}e^{-3i}\int_i^{i+1}e^{-K(t)}\,dt .
$$
Apply Jensen on the entire interval of length $n$. The mean of $\log(1+D-3i)$ is $\log D+O(1)$ by comparison with $\log(n!)/n$. Consequently
$$
 M\pi^2\ge\int_0^n K
 \ge n[D-3(n-1)/2+2\log D-O(1)]
 =D^2/6+(2D/3)\log D-O(D).
$$
It follows that $L\ge D+2\log D-O(1)$, giving the claimed lower bound (if $D<L/2$ it is immediate).

## 4. A positive quadrature with a compressible low end

For the upper bound $D$ is now a free large parameter. Use the norm
$$
 \|W\|^2=\int_0^\infty \min(x,1)e^x |W(x)|^2 dx .
$$
Change the continuous mixture variable to $s=1+u$, $u=e^t$. Its integrand on the full real line is
$$
 V(t,x)=\frac{2u}{(1+u)^3}e^{-x}\left[(1+ux/2)e^{-ux}+(x/2)e^{-ux}\right].
$$
This shift keeps the integrand holomorphic in the strip $|\Im t|<\pi/2$ and suppresses the low end. For $t$ real and $|v|\le d=\pi/2-1/D$,
$$
 \|V(t+iv)\|\le
 \begin{cases} C e^t & t\le0,\\ C e^{-3t}(\cos v)^{-2}&t\ge0 .\end{cases} \tag{5}
$$
Use $|1+e^{t+iv}|\ge\max(1,e^t)$, retaining $e^{-x}$ in the squared norm at the low end and rescaling $x$ by $e^t\cos v$ at the high end.

Use the proposal's phase $\theta(z)=(Dz-3z^2/2)/\pi^2$ on a rectangle of height $2d$ with vertical sides $a\in[-2D-1,-2D]$ and $b\in[(D-20)/3,(D-10)/3]$ where $\theta$ is half integral. The phase increments permit both choices. Use positive samples $V(t)/\theta'(t)$ at the real points $a<t<b$ with integer $\theta(t)$. These are all the integer preimages in the rectangle since $\Im\theta(t+iv)=(D-3t)v/\pi^2$. I claim
$$
 \left\|\sum \frac{V(t)}{\theta'(t)}-e^{-x}\right\|\le C D^2 e^{-D}. \tag{6}
$$

Indeed the sum is the contour integral of $\pi\cot(\pi\theta(z))V(z)/(2\pi i)$. On the vertical sides the real phase moves by at most $3d^2/(2\pi^2)<3/8$ from a half integer, so the multiplier is bounded. Their cost is $O(D^2 e^{-D})$ by (5), as is the cost of shifting the constant parts of the horizontal integrals back to the real line. The real tails have norm $O(e^{-D})$. On the upper and lower sides the constants $\mp i$ in the cotangent produce the average of the two horizontal integrals. The remaining multipliers satisfy
$$
 |\cot(\pi\theta(t\pm id))\pm i|\le C\exp(-2d(D-3t)/\pi)
 \le C e^{-D+3t}
$$
since $D-3b\ge10$ and $|a|=O(D)$. On the negative half the error is $O(e^{-D})$ by (5).

On $0\le t\le b$ use the following $L^2$ estimate instead of integrating the individual norms. For $K(z)=e^{-z}$ or $K(z)=(1+z/2)e^{-z}$ one has
$$
 \left\|\int R(t)K(e^{t+iv}x)\,dt\right\|_{L^2(x\,dx)}
 \le C D^{3/2}\|e^{-t}R(t)\|_{L^2(dt)},\qquad v=\pm d .
$$
Under $x=e^w$ this is ordinary convolution with the kernel $e^w K(e^{w+iv})$ after reflecting the input. Its Fourier multiplier with convention $e^{-i\xi w}$ equals
$$
 e^{-iv(1-i\xi)}\Gamma(1-i\xi)
 \quad\text{times either }1\ \text{or }1+(1-i\xi)/2 .
$$
This follows from the gamma integral for complex rate of positive real part. The bound follows by Plancherel and $|\Gamma(1-i\xi)|^2=\pi |\xi|/\sinh(\pi|\xi|)$, with the value at zero by continuity. The extra factors $e^{-x}$ or $xe^{-x}/2$ map this norm boundedly to our norm. Here $R$ is the remaining multiplier times $2u/(1+u)^3$ on the shifted line, so $|e^{-t}R(t)|\le C e^{-D}$ on an interval of length $O(D)$. This proves (6).

## 5. Finite compression and the nonlinear cost

There are at most $D^2/(6\pi^2)+1$ nodes with $t\ge0$. The remaining nodes correspond to a positive discrete measure on $1\le s\le2$. Its total mass is bounded independently of $D$. In fact the phase derivative lies between constant multiples of $D$ throughout the negative segment, giving $O(D)$ nodes per unit interval of weights at most $Ce^t/D$. The high nodes also have bounded total mass, since for $t\in[j,j+1]$ cut off at $b$ the derivative varies by a bounded factor and is bounded below, so the sum of reciprocal derivatives there is bounded and the density is $O(e^{-2j})$.

Replace the low measure by a positive measure on its nodes preserving polynomial moments through degree $m=\lceil100D\rceil$ with at most $m+1$ atoms. This is possible by eliminating a linear dependence among the moment vectors while maintaining nonnegativity. It preserves the total mass. For $0\le x\le8D$ the change in $q$ is $O(e^{-10D})$: use the polynomial $(1+sx/2)$ times the Taylor sum of $e^{-(s-1)x}$ through degree $m-1$, with error bounded by $(1+8D)(8D)^m/m!$. For $x>8D$ both old and new $q$ are bounded by $C(1+x)$ from bounded total mass, $s\ge1$ and boundedness of $z e^{-z}$ for $z\ge0$. Thus (6) holds after compression.

For $0\le x\le8D$ the uncompressed $q$ is bounded below by a positive constant. Indeed the unit interval immediately to the left of $t=-\log(2+x)$ contains at least $cD$ nodes, each giving at least $c e^t (1+x)/D$ to $q$. Compression therefore preserves a uniform lower bound on this range. Also the uncompressed measure has mass at least $c$ on $s\in[1,1+1/8]$ by using a fixed negative unit interval there. The compressed measure has mass bounded below on $[1,1+1/4]$: apply moment preservation to $(2-s)^j$ for a sufficiently large fixed integer $j$, since $c(7/8)^j$ exceeds twice the total mass bound times $(3/4)^j$. Thus the final $q(x)\ge c e^{-x/4}$ everywhere.

In (1) the portion with either variable larger than $8D$ is now $O((1+D)^2e^{-6D})$ by the last bounds. On the remaining square use the uniform lower bound and $(q(x)-q(y))^2\le2(q(x)-1)^2+2(q(y)-1)^2$. Its integral is bounded by $C\|G-e^{-x}\|^2$, since $\int\min(x,y)e^{-y}dy\le\min(x,1)$. Thus $J(G)-1\le C D^4 e^{-2D}$, using at most $D^2/(6\pi^2)+O(D)$ rates. Normalize the weights and choose $D=L-C_0$ with a sufficiently large absolute constant $C_0$. This completes the upper bound.

## 6. Arbitrary fixed Erlang order

Suppose instead that the clock at rate $s^2$ sums $m$ independent exponential stages, for any fixed integer $m\ge2$. Everything else, including the target held fixed across attempts, stays the same. Let $J_{M,m}$ denote the resulting infimum. Then
$$
 J_{M,m}-1\asymp_m L^{2m}e^{-2L}.
$$
For background on gamma-distributed clocks see [Radice](https://arxiv.org/abs/2201.01829). The following details establish the changes to Sections 1–5, including the constants in the exponential.

### The rate operator

For $r=s^2$ apply
$$
 \mathcal D_m=\sum_{j=0}^{m-1}(-r)^j\partial_r^j/j!
   =\prod_{j=1}^{m-1}(1-s\partial_s/(2j))
$$
to the exponential-clock success and duration. This follows from the survival polynomial and the binomial identity on powers of $r$. Hence $g_{m,s}=\mathcal D_m e^{-sx}=P_m(sx)e^{-sx}$ with a polynomial of degree $m-1$ having nonnegative coefficients and $P_m(z)\ge1+z/2$ for $z\ge0$. Indeed each added operator $1-s\partial_s/(2j)$ sends a monomial $z^l$ in the polynomial part to $(1-l/(2j))z^l+z^{l+1}/(2j)$, $l\le j-1$. The duration still has second derivative $-g_{m,s}$ and the two boundary conditions, so (1) and (2) hold. The continuous mixing density is
$$
 w_m(s)=2(m-1)s^{-3}(1-s^{-2})^{m-2},\qquad s\ge1 .
$$
The reciprocal physical rate is beta distributed with parameters $1,m-1$. Multiplying an independent unit-rate gamma time of shape $m$ by this variable gives a unit-rate exponential. This follows by changing variables in the joint density to the two parts of the gamma time split in the beta proportion. The second derivative of each success function at zero still vanishes by the first operator, so a finite mixture cannot be exact.

### The changed lower test

Keep $F_a$ with exponent $24$ replaced by $b_m=10m+24$, and use
$$
 H_a(z)=2(m-1) z^2 \int_0^\infty
 \left(1-\frac{z^2}{(z+t)^2}\right)^{m-2}
 \frac{F_a(z+t)}{(z+t)^3}\,dt .
$$
Then $\mathcal D_m H_a=F_a$. On positive real arguments this follows by iterating the inverses $F\mapsto 2j\int_1^\infty F(qz)q^{-2j-1}\,dq$. Their joint dilation has density $w_m(q)$ because the product of the independent $q^{-2}$ has moments $\prod_{j=1}^{m-1} j/(j+l)$ at integers $l\ge0$, the beta moments on $[0,1]$. Continue by analyticity. Thus the test pairs with $g_{m,s}$ to give $F_a(s)$.

In the notation of (3) the new power costs at most $(2v/u)^{m-2}$ since $|z|\le|z+t|$. Use the Blaschke bound with exponent $m+2$ instead of four and loss $(1+u)^{3(m+2)}$. The remaining factor
$$
 u^{-3-(m-2)}\min(u,1/u)^{b_m}(1+u)^{3(m+2)}
$$
is bounded by $C_m(1+r)^{-10}$ at both ends. Integration of $v^{m-2}(1+N_a(w+v))^{-m-2}$ now replaces $N_a^{-1}$ in (3) by $N_a^{-(m-1)}$, retaining $(1+N_aw)^{-3}$. In (4) the two squared norm costs therefore become $N_a^{-(2m-1)}$ and $a^{-1}N_a^{-2(m-1)}$.

Use intervals $i=1,\ldots,n-1$ so that $w_m(s)\ge c_m s^{-3}$ throughout their exponentials. Losing the first interval costs only $O(D)$ in the integrated bound. The same single-test inequality gives $N_{e^i}\ge c_m(1+D-3i)$. The combined test with $d_i=(1+D-3i)^{m-1/2}$ again costs $O_m(D)$ in squared norm, including the boundary term. Jensen now gives
$$
 M\pi^2\ge D^2/6+(mD/3)\log D-O_m(D)
$$
since the average log weight is $(m-1/2)\log D+O_m(1)$ and the length-to-norm ratio supplies $\tfrac12\log D$ more. This proves the lower bound.

### The changed upper mesh

In Section 4 the analytic integrand becomes
$$
 u w_m(1+u)e^{-x} P_m(x+ux)e^{-ux},\qquad u=e^{t+iv}.
$$
The scalar factor before $e^{-x}$ is $O_m(e^{(m-1)t})$ for negative $t$ and $O_m(e^{-2t})$ for positive $t$, using $\Re u\ge0$. The low norm in (5) still holds and the high norm has cosine power $-m$ by rescaling each polynomial term. Thus the vertical segments cost $O_m(D^m e^{-D})$. On the positive horizontal half, each polynomial term uses the kernel $z^j e^{-z}$ with $j\le m-1$ and a bounded transfer factor from $x^l e^{-x}$ as in Section 4. The multiplier has gamma factor $\Gamma(1+j-i\xi)$, and norm $O_m(D^{m-1/2})$. The input norm remains $O_m(\sqrt D e^{-D})$. The squared approximation cost is therefore $O_m(D^{2m}e^{-2D})$.

Compression preserves moments through $\lceil100D\rceil+m$; use the same Taylor degree as before, with at most $C_m(1+8D)^{m-1}$ polynomial loss. To check positivity of the denominator on $[0,8D]$ before compression, the previous unit interval near $-\log(2+x)$ gives mass at least $c_m(2+x)^{-(m-1)}$, while $P_m(sx)\ge c_m(1+x)^{m-1}$ there by the positive leading coefficient. The fixed negative interval also gives constant positive mass below $1+1/8$. The tails use the polynomial bound $C_m(1+x)^{m-1}$ in place of the linear one. This proves the claimed upper bound with the same leading node count.

## 7. Where nearly optimal rates must lie

The same argument imposes a quantitative constraint even for the original two-stage question. Suppose $J(G)-1\le C_0 L^{2m}e^{-2L}$ for fixed $C_0$ and $m$, and list the distinct active $s_j$, once each regardless of weight. Then uniformly in intervals $I$ of the real line,
$$
 \left|\#\{j:\log s_j\in I\}
 -\frac1{\pi^2}\int_{I\cap[0,L/3]} (L-3t)\,dt\right|
 \le C_{m,C_0} L . \tag{7}
$$
In particular on scaling $\log s_j$ by $L$ and normalizing counts by $M$, the limiting probability density is $6(1-3t)$ on $[0,1/3]$. The statement concerns placement, not the probabilities of the clocks.

To prove this, $D=L-m\log L+O(1)$ by both bounds. Denote the triangular function on the right before division by $\pi^2$ by $H(t)$. On $I_D=[1,\lfloor D/3\rfloor)$ put
$$
 h(t)=D-3i+(m-\tfrac12)\log(1+D-3i)+\tfrac12\log D,
 \quad i=\lfloor t\rfloor .
$$
The combined test proves $\int_{I_D}e^{h-K}\le C D$, so $\int_{I_D}(h-K)_+\le CD$. Also $\int_{I_D}|h-H|=O(D)$ by summing $|\log((1+D-3i)/D)|$ and using the factorial bound. Outside $I_D$ the integral of $H$ is $O(D+(\log D)^2)$. Therefore $\int (H-K)_+=O(D)$. Since $\int K\le M\pi^2=\int H$, we have $\|K-H\|_1=O(D)$.

The log kernel is positive and bounded below on distances at most one. Integrating $K$ over a unit interval now bounds the number of nodes in that interval by $O(L)$ uniformly. Replacing the convolution by $\pi^2$ times the counting measure on any interval costs $O(L)$ at each endpoint: nodes within distance one cost at most the full kernel mass each, and successive unit shells cost $O(L)$ times exponentially decreasing tails. This proves (7).

[Independent checks](check.py) · [Output](check_output.txt) · [Record](log.md)

## Reproducing the local checks

Run the following command in this directory with python 3.14.0, mpmath 1.3.0, sympy 1.14.0. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
