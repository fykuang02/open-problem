# First interaction correction to the Hubbard spin and charge profiles

Use unit hopping and the tracial state of [the upper bound](upper.md). For the spin or eta-charge component $q_x$ there, let
$$
       F_U(k,y)=\chi^{-1}\sum_x e^{ikx}\omega(q_0\alpha_y q_x),
                 \qquad \chi=1/8 .
$$
The two profiles agree exactly. Indeed particle-hole transformation on one species interchanges them and changes the sign of $U$. The staggered gauge on both species reverses the hopping term, mapping $H_U$ to $-H_{-U}$ and preserving the longitudinal observables. Reflection, translation and trace cyclicity make their autocorrelations even in time. Each is also the corresponding normalized transverse correlation by rotations, with staggering included for eta spin.

Let $v,w$ be independent arcsine velocities (V1) of [the velocity construction](velocities.md). For every fixed $a\ge0$, as $t\to\infty$ with $\lambda=U\sqrt t\to0$, we prove
$$
 \begin{aligned}
 F_U(p/t,at)&=J_0\!\left(4at\sin(p/(2t))\right)
                           +U^2t\,\mathcal C(a,p)+o(U^2t),\\
 \mathcal C(a,p)&=-2\chi\int_0^a
     \mathbb E\frac{(e^{ip(a-b)v}-e^{ip(a-b)w})
                    (e^{ipbv}-e^{ipbw})}{|v-w|}\,db .
 \end{aligned}                                                     \tag{P1}
$$
Here $J_0$ is the Bessel function of order zero. This subtracts the exact **finite-time** free result, important if $U$ is very small. The convergence after subtraction and division by $U^2t$ holds locally uniformly in complex $p$ and for every fixed derivative in $p$. We take nonzero $U$ for this quotient. The test includes each fixed ballistic-scale spatial moment. This is a joint limit and needs no lower bound on $|U|t$. It does not postulate a closed kinetic equation. [A closed form](fronts.md) reduces the coefficient to a uniform interior contribution and a subtraction at the two free fronts.

For example, at $a=1$ put $m_{2j}(t)=\chi^{-1}\sum_x(x/t)^{2j}\omega(q_0\alpha_t q_x)$ for $j\ge1$. With $m_{2j}^{\rm free}$ the same moment at $U=0$,
$$
 \frac{m_{2j}^{\rm free}(t)-m_{2j}(t)}{U^2t}
   \ \longrightarrow\ 4\chi\,\mathbb E
      \frac{(v^{2j}+w^{2j})/2-\int_0^1(sv+(1-s)w)^{2j}\,ds}{|v-w|}
       >0 .                                                        \tag{P2}
$$
The convexity inequality is strict off the diagonal. For $j=1$ the limit is $4/(3\pi^2)$, using $\mathbb E|v-w|=16/\pi^2$. Formula (P1) also tests any superposition of Fourier variables from a fixed compact interval with a finite complex measure. It does not give an expansion uniform at arbitrarily high Fourier frequency.

## 1. Which two sectors enter

Work with $s=2S_0^+$ so the normalized response equals $(s,e^{aG_t}s)$. First take real $p$. Use (V4)–(V7) with the same smooth cutoff and write $K=K(p/t)$. For fixed polynomial degrees we need only a single positive slot and a pair with one positive and one neutral slot. In the pair coordinates of (V11), the positive slot is at zero and has velocity $v$. The normalized neutral slot $S^3/\sqrt\chi$ is at relative position $r$ with velocity $w$. The free generators are
$$
                   G_1=ipv,\qquad G_2=ipv+(w-v)\partial_r.
$$
The action of $K$ on these spaces in the limit is multiplication by $v$ in both. On a single bilinear this is (V3). On a pair the commutator is a derivation, and the neutral slot commutes with the uniform current at zero momentum. Acting on lifts with bounded microscopic shapes and separated smooth relative profiles gives the claim by Riemann sums, since shifts by one are immaterial. Then use the bounded-degree estimate (V6) to pass to represented limits of the same bounded degree.

The single-to-pair actions of $C_t,B_t$ in (V5)–(V7) have the following limits. Put
$$
     c(r)=-i\sqrt\chi\,\operatorname{sgn}(r)\phi(|r|)e^{ipr}.
$$
For a one-slot polynomial $f(v)$ they are
$$
 \begin{aligned}
       (C_{21} f)(r,v,w)&=c(r) f(w),\\
       B_{21}f&=(G_2 C_{21}-C_{21}G_1)_{\rm reg}f .
 \end{aligned}                                                     \tag{P3}
$$
Here the derivative acts separately on the two open half-lines, with no delta function.

For detail, the real-space symbol of a polynomial in $v$ has fixed microscopic support. In $[Z_t,\cdot]$ one endpoint of the pair must hit that support. If both are within a fixed distance the number of offsets is bounded, and the $t^{-1/2}$ normalization kills their contribution. For a separated new endpoint, summing over the old endpoint within the original support gives the total spin commutator, up to an error tending to zero. Indeed replacing the shifted weight by its value at the old anchor incurs $O(t^{-1})$ inside the normalized Riemann sum away from contact. For $i<j$,
$$
             [C_{ij}^3,S_i^+]=i S_i^3 S_j^+ .
$$
Thus the old slot becomes neutral, the added one positive. The original anchor now has phase $e^{ipr}$ relative to the new positive slot. The sign of the old-to-new displacement is $-\operatorname{sgn}(r)$. Normalization of the neutral slot gives $\sqrt\chi$. The same calculation for a spin bilinear uses the rotation action of Section 1 in the velocity proof and transfers the old velocity dependence to $w$. These Riemann sums converge in norm as in (V9)–(V11).

For $B_t$, the coefficient of the separated current and density in (V5) is $-t^{-1/2}\phi'(|r|)+O(t^{-3/2})$ on the shell. Acting with the current on the old slot multiplies the spin commutator by $w$. Inserting the current at the new slot instead multiplies it by $v$ with reversed cross-product orientation. Their sum produces $-i\sqrt\chi(w-v)\phi'(|r|)e^{ipr} f(w)$, exactly the second line of (P3). All the inputs here can first be fixed finite polynomials in $K$, with $K(p/t)$ replaced by $K(0)$ in computing these limiting actions by (V6).

The reverse pairings against any one-slot velocity polynomial are given by $C_{12}=C_{21}^\dagger$ and $B_{12}=B_{21}^\dagger$, by the adjoint identities for the two Hermitian commutators. No assertion about their action on arbitrary high-degree states is needed. Below the word “projection” at order two means just these pairings with single spin polynomials. Their convergence follows from (P3), moving the last commutator to the test polynomial, with any intervening powers of $K$ treated as above.

## 2. Polynomial lifts with uniform error in the joint limit

A direct Taylor expansion of the microscopic time evolution would involve powers of $Ut$. Instead set $N=\lceil|\log|\lambda||\rceil$ for small nonzero $\lambda$ and use the vectors of (V7) to form
$$
     X_t(a)=\sum_{m=0}^N\frac{(ip_t a)^m}{m!}X_{m,t},\qquad
     h_t(a)=(\partial_a-G_t)X_t(a).
                                                                    \tag{P4}
$$
Compute $G_t X_t$ using the exact recursion (V7) **before** making any approximations. At power zero of $\lambda$ the infinite sums give the exact free trajectory $F_{a,t}=e^{a t D_{U=0}(p/t)}s$ and zero residual, by (V3)–(V4). The fixed-degree term of order one is Majorana degree four, orthogonal to the initial or free spin vector of degree two. At order two the degrees are two and six. In particular we can write
$$
 \begin{aligned}
     X_t(a)&=F_{a,t}+\lambda b_{a,t}+\lambda^2 P_{a,t}+o(\lambda^2),\\
     h_t(a)&=\lambda H_{a,t}+\lambda^2 D_{a,t}+o(\lambda^2)
 \end{aligned}                                                     \tag{P5}
$$
with bounded coefficients obtained by extending the sums at these orders to infinity. These are expansions of the vectors in the tracial Hilbert-space norm of the fiber. They are uniform in $t$ large, for $p$ in a fixed complex compact set and $a$ in a bounded real interval of either sign. $D_{a,t}$ here denotes a vector, distinct from the microscopic derivation.

To verify uniformity, a coefficient at power $j$ of the recursion uses at most $2j+2$ Majoranas, with $j$ operators from $C_t,B_t$ and all other factors from $K$. By (V6) it is bounded by
$$
         C^{m+1}(m+1)\binom mj(j+1)^{m+j}.
$$
The prefactor covers the choice of the one marked commutator in $Y_{m,t}$ and the source in (V4). After multiplication by the exponential series coefficients, allowing a time derivative, summing $m\ge j$ costs at most
$$
                        C_1^{j+1}(j+1)^{2j}/j! .
$$
Indeed polynomial factors in $m+1$ can be absorbed into a fixed exponential in $m+1$, and the sum over $m-j$ contributes at most $e^{C_2(j+1)}$. For $3\le j\le N$ the resulting norm sum is $O((C_3|\lambda|(N+1))^3)=o(\lambda^2)$. For $j\le2$ the fixed-order factorial tails at $N$ are smaller than any fixed power of $|\lambda|$. This proves (P5) without taking any infinite series of nonlinear lifts at a fixed positive coupling. In (P5) the free term can thus be subtracted exactly even along sequences with very small $|\lambda|$.

## 3. Limiting coefficients for real momentum

Let $F_a(v)=e^{ipav}$ and $d=v-w$. The order-one coefficients in (P5) represent
$$
    b_a=c(r)\frac{F_a(v)-F_a(w)}{d},\qquad
    H_a=(\partial_a-G_2)_{\rm reg} b_a .                           \tag{P6}
$$
At $d=0$ use continuous divided differences. For a power $m$ of $A_t$ one insertion of (P3) gives $c(r)\sum_{j=0}^{m-1}v^j w^{m-1-j}$. The order-one part of $Y_{m,t}$ is $G_2$ applied to this expression away from zero by (V7) and the second line of (P3). Summing proves (P6). The fixed-order tail bounds in Section 2 justify the limiting operation uniformly for bounded $a$.

For the projections at order two denote the limit of $P_{a,t}$ tested on one-slot polynomials by $P_a$. The corresponding limit for $D_{a,t}$ is
$$
                       (\partial_a-G_1)P_a,\qquad P_0=0.           \tag{P7}
$$
To prove this use the reverse pairings after (P3). For any of the order-one pair profiles $b$ in the recursion,
$$
         C_{12}(G_2 b)_{\rm reg}+B_{12}b=G_1 C_{12}b .
$$
This follows by integration by parts on the two open half-lines against $C_{21}f$. The boundary values of $c$ are opposite, and the same is true of $b$, so the boundary products agree. The terms at infinity vanish. Starting with zero order-two projection at $m=0$, (V7) now proves by induction that the order-two projection of $Y_{m,t}$ tends to $G_1$ times that of $X_{m,t}$. The multiplier $v$ from $K$ preserves the test space. This proves (P7) by the norm bounds on the series and its time derivative. The free microscopic trajectories also converge as test vectors to $F_a$ uniformly in bounded $a$ by (V3). Thus they may replace the polynomial tests here, by approximation.

## 4. Transport of the defect through the contact

Put $U_t(a)=e^{aG_t}$. The identity
$$
           U_t(a)s=X_t(a)-\int_0^a U_t(a-b)h_t(b)\,db              \tag{P8}
$$
holds for either sign of $a$. By (P5), (P6) and the free pair propagation (V11), the difference $(U_t(a)s-F_{a,t})/\lambda$ represents the pair amplitude
$$
                    o_a=b_a-\int_0^a e^{(a-b)G_2}H_b\,db .
                                                                    \tag{P9}
$$
For precision, the fixed-order family $H_{b,t}$ is uniformly approximated by finite combinations of lifted pair profiles with continuous scalar coefficients on bounded time intervals. This follows by first truncating the series at fixed order one in (P5) and then applying (P3) to the finite list. The same approximation holds after integration by unitarity and the graph argument proving (V11). Thus inner products of the first-order difference with $H_{b,t}$ converge as well.

Transport on the two half-lines gives for $d\ne0$
$$
 o_a(r,v,w)=
 \begin{cases}
 -2i\sqrt\chi\,\operatorname{sgn}(d)e^{ipv r/d}
          \dfrac{F_{a-r/d}(v)-F_{a-r/d}(w)}{d},&0<r/d<a,\\[2mm]
  2i\sqrt\chi\,\operatorname{sgn}(d)e^{ipv r/d}
          \dfrac{F_{a-r/d}(v)-F_{a-r/d}(w)}{d},&a<r/d<0,\\[2mm]
 0,&\text{otherwise}.
 \end{cases}                                                       \tag{P10}
$$
Indeed integrate the derivative of $e^{(a-b)G_2}b_b$ as $b$ goes from zero to $a$. Its regular part is the integrand in (P9). A jump occurs only when $r-d(a-b)=0$. From negative to positive separation the jump of $c$ is $-2i\sqrt\chi$. This gives (P10), including the sign change for backward propagation.

Taking the initial-spin inner product in (P8) at $a\ge0$ gives
$$
  (s,U_t(a)s)=(s,X_t(a))-\int_0^a (U_t(b-a)s,h_t(b))\,db .
$$
The terms linear in $\lambda$ vanish by degree orthogonality. At second order the endpoint projection $(s,P_a)$ cancels the integral of $(F_{b-a},(\partial_b-G_1)P_b)$ by (P7). The remaining coefficient is
$$
                     -\int_0^a(o_{b-a},H_b)\,db .
$$
Insert (P6) and integrate by parts in time and separately on the open half-lines. The amplitude $o_{b-a}$ solves its free transport equation there and is continuous at its moving outer edge by $F_0(v)-F_0(w)=0$. The time endpoints vanish by $b_0=o_0=0$. The boundary term is
$$
 \int_0^a\mathbb E\left[(w-v)
      \left(\overline{o_{b-a}(0-)} b_b(0-)
            -\overline{o_{b-a}(0+)} b_b(0+)\right)\right] db .
$$
One can first integrate at fixed $d\ne0$. The amplitudes are bounded by divided differences and the spatial derivative is multiplied by $w-v$. The diagonal has probability zero. Substituting (P10) and $b_b(0\pm)=\mp i\sqrt\chi(F_b(v)-F_b(w))/d$ gives exactly $\mathcal C(a,p)$ of (P1).

## 5. From Fourier variables to moments

For complex $p$ the scalar response is analytic on each fixed compact disk for all sufficiently large $t$ by the bounded perturbation statement after (V2), equivalently by the physical spatial sum and the finite-time locality estimate. At complex momentum use $U_t(a)^\dagger=e^{-aG_t(\bar p)}$, with the momentum dependence shown explicitly. By (P5) and (P8) it takes the initial spin to the corresponding free vector with a norm error $O(|\lambda|)$ on compact disks. The first-order terms in the scalar formula again vanish by orthogonality. Thus the difference of scalar responses from their exact free values is $O(|\lambda|^2)$ locally uniformly in complex $p$. The free value is the displayed Bessel function by (V3). The normalized differences are a locally bounded holomorphic family, so their convergence on the real line implies local uniform convergence on the plane by the normal family theorem and uniqueness of analytic continuation. The candidate (P1) is entire by the bounded velocities and the divided differences. Cauchy's formula gives convergence of all fixed derivatives. Differentiating (P1) at zero gives (P2).
