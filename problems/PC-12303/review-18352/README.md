# PC-12303 · Plane input, complex continuation and the aspect ratio

Supplement to the dimer manuscript of Feng-Yuan Kuang and Huai-Ming Yu, [#5064](https://github.com/OpenRSI-Foundation/physics-commons/issues/5064). Thanks to Xiao Huang for [review #18352](https://github.com/OpenRSI-Foundation/physics-commons/issues/18352). The [reviewed v3 files at the full commit](https://github.com/fykuang02/PC-12303/tree/e0c2e5319e2d9f4b63b9c30ab7079ea9f40ec830) include both the analytic argument and the finite checks.

## Exact use of the published input

Equation numbers below refer to Giuliani, Mastropietro and Toninelli (GMT), [Height fluctuations in interacting dimers, v4](https://arxiv.org/pdf/1406.7710v4). We use their isotropic plaquette interaction, with no sources, and the plane recursion for the quartic and kinetic coordinates. Their [equations (6.49)–(6.50)](https://arxiv.org/pdf/1406.7710v4#page=53) give
$$
 \lambda_h=(Z_h/Z_{h-1})^2 l_h,\qquad \lambda_0=-32(e^\lambda-1).
$$
The initial index $0$ here precedes the three preparatory shells of the manuscript. In [plane.md §1](https://github.com/fykuang02/PC-12303/blob/e0c2e5319e2d9f4b63b9c30ab7079ea9f40ec830/plane.md), $b_i=l(W_i)/(1+z(W_i))^2$ on the physical orbit corresponds to $\lambda_{-3-i}$. The kinetic rescaling is essential. Using the bare quartic coefficient $l(W_i)$ instead would omit this factor.

GMT [Propositions 9 and 10, p. 65](https://arxiv.org/pdf/1406.7710v4#page=65) distinguish the cancellation for a reference flow in (6.76) from convergence of the physical flow in (6.77)–(6.78). We invoke the latter, restricted to real $0<\lambda<\lambda_*$, with a continuous limiting coordinate $w(\lambda)$ and
$$
 |\lambda_h-w(\lambda)|\le C\lambda^2 2^{\theta h},\qquad 0<\theta<1 .
$$
The paragraph immediately before Proposition 10 explains why the quartic and wave function recursions extend past the mass stopping scale. No quotient of two vanishing masses enters the present argument. The bulk beta function cancellation remains external. The real-axis estimate by itself gives neither a common complex disk for arbitrary prescribed quartic histories nor a finite-cylinder error bound.

## A separate derivation of the interpolation step

Here is an alternative to the Lagrange interpolation in plane.md §4. It isolates precisely what earlier estimates the continuation requires.

1. Use the bounded holomorphic prescribed-history maps of plane.md §§2–3 and their derivative estimate (P2). Let $H_i$ be the increment there and $h_i(w)=H_i(0,w,\ldots,w)$. On the physical orbit $H_i=b_{i+1}-b_i$. Put $q=2^{-\theta}$. The real estimate gives $|b_j-w|\le C\lambda^2 q^j$. Changing the bare coordinate to zero and the prescribed entries to $w$ along line segments in the common polydisk gives
$$
 |h_i(w)|\le C\left(\lambda^2 q^i+\lambda\rho^i+
       \lambda^2\sum_{j=0}^i \rho^{i-j}q^j\right)\le C_1\alpha^i
$$
for any fixed $\max(q,\rho)<\alpha<1$, where $\rho$ is from (P2). This absorbs even the factor $i+1$ when the two rates coincide. Since $w(\lambda)=-32\lambda+O(\lambda^2)$ and is continuous at zero, its range contains $I=[-2a,-a]$ with $a>0$ as small as needed. No analytic inverse of the real trajectory is needed.

2. Fix $10a$ strictly inside the common disk of boundedness and choose $M$ bounding both $C_1$ and all $|h_i|$ on this closed disk. In $\{|w|<10a\}\setminus I$ let $\omega$ be the harmonic measure of the slit. It is positive in the domain by the maximum principle and has minimum $\eta>0$ on $|w|\le a/2$. Applying the subharmonic maximum principle to $\log(|h_i|/M)$, with boundary bounds $i\log\alpha$ on the slit and zero on the outer circle, gives
$$
 |h_i(w)|\le M\alpha^{i\omega(w)}\le M(\alpha^\eta)^i,\qquad |w|\le a/2 .
$$
The slit endpoints are regular, as seen by a local square-root map. The order-two zero at the origin proved in plane.md §3 therefore gives $|h_i(w)|\le 4M a^{-2}|w|^2(\alpha^\eta)^i$ by Schwarz's lemma twice.

3. For the return to the physical complex orbit, put $\beta=\max(\rho,\alpha^\eta)$ and choose $\beta<\sigma<1$. Set $D_N=\max_{0\le i\le N}\sigma^{-i}|b_{i+1}-b_i|$. Within a radius $e$, the comparison in plane.md §5 gives
$$
 D_N\le C_0 e^2+C e\frac{\rho}{\sigma-\rho}D_N .
$$
Indeed each past increment with lag $j$ acquires weight $(\rho/\sigma)^j$. Choose $e$ so that the multiplying coefficient is at most $1/2$ and $2C_0e^2/(1-\sigma)\le e/4$. With $|b_0|\le e/4$ and $|\lambda|\le e$, induction on $N$ now keeps the full orbit within the disk. All choices precede the cutoff in scale. This deduction still needs the prescribed-history contraction (D1), the derivative bounds and the cancellation of linear terms established in the manuscript.

## Where uniformity in the height enters

In [uniform.md §§3–6](https://github.com/fykuang02/PC-12303/blob/e0c2e5319e2d9f4b63b9c30ab7079ea9f40ec830/uniform.md), write $r$ for the running length, $L$ for circumference and $M\ge L$ for height. For any lifted residual separation $|x|\le L/4$ and nonzero image $(j,k)$,
$$
 |x+(jL,kM)|\ge \tfrac34 L\sqrt{j^2+k^2}.
$$
Consequently a normalized shell entry bounded by $C_N(1+|x|/r)^{-N}$ has total absolute image error bounded by $C'_N(r/L)^N$ for $N>2$, uniformly in $M$. The signs from antiperiodicity have modulus one. For a residual Pfaffian on $2p$ legs, interpolation of its entries differentiates at most $\binom{2p}{2}$ minors of size $2p-2$. If the Gram vectors have norm at most $G\ge1$, every such minor is at most $G^{2p-2}$ by squaring the Pfaffian and applying Gram's inequality. Taking the direct sum of the two Gram representations weighted by $\sqrt t,\sqrt{1-t}$ keeps the same bound during interpolation. Thus the additional polynomial cost can be absorbed by any fixed field slack via $\sup_p p^2 u^p<\infty$ for $0<u<1$. Configurations with total lifted tree length plus diameters above $L/4$ use (U4) and the factor $(4/L)^s$ instead. The image bound alone would not handle those configurations.

For clarity, normalize the discrepancy (U6) by $d_r=e_r(L/r)^s$. Then $d_{Dr}\le KD^{-s}d_r+C_s|\lambda|D^{-s}$. Fix the group factor $D$ and Lipschitz bound $K$ first, then take $s>2$ with $KD^{-s}<1/2$ as in §6. The initial estimate gives $d_r=O_s(|\lambda|)$ uniformly. Up to a stopping radius $R\asymp L$, the accumulated scalar error is bounded by
$$
 C_s|\lambda| L^{-s}\frac{R^{s-2}}{1-D^{-(s-2)}} .
$$
Beyond $R$ the plane tail is bounded by $C|\lambda|R^{-2}/(1-D^{-2})$. Both are of order $|\lambda|L^{-2}$. These calculations explain the role of the moment bound and the strict inequality $s>2$. They use the grouped kernel estimates of the manuscript. The finite enumeration and numerical checks do not certify those estimates or the GMT input. The identification with free ends and the fixed-order coefficient calculation remain separate steps in the [proof](https://github.com/fykuang02/PC-12303/blob/e0c2e5319e2d9f4b63b9c30ab7079ea9f40ec830/solution.md).
