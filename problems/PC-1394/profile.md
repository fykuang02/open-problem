# How the ballistic profile changes with density

Use the parameters $r,\alpha$ of [the coherent collision limit](kinetic.md). All times are dimensionless. In the $t$–$J$ model $r$ is the electron probability. For EKS in this limit $1-r$ is the probability of one specified singly occupied color and the split of the remaining population is held fixed. We use $\lambda=rt$. Denote the finite-time functional in (K1), evaluated at $r=\lambda/t$, by $\mathcal F^{(t)}_{\lambda,\alpha}$. For $r=0$ the conditional expression (K3) defines it using one free particle.

The profile limit (K1) and the current limit (K5) hold also for derivatives in the scaled density, including at the zero-density endpoint, as made precise below. If $v=-2\sin k$ and $w=-2\sin l$ for independent uniform momenta, set
$$
 \begin{aligned}
  u(k)&=\tfrac12\cot(k/2),\qquad
  W(k,l)=\frac{1}{1+(u(k)-u(l))^2},\\
  \mathcal B(\varphi)
   &=\mathbb E\left[ |v-w|W(k,l)
        \int_0^1\!\left(\varphi(sv+(1-s)w)
           -\tfrac12(\varphi(v)+\varphi(w))\right)ds\right].
 \end{aligned}                                                     \tag{R1}
$$
Then for fixed continuous tests of polynomial growth
$$
 \begin{aligned}
  \mathcal F_{\lambda,\alpha}(\varphi)
   &=\mathbb E\,\varphi(v)+\lambda\mathcal B(\varphi)
                   +O(\lambda^2\|\varphi\|_{\infty,[-2,2]}),\\
  \mathcal F^{(t)}_{\lambda,\alpha}(\varphi)
       -\mathcal F^{(t)}_{0,\alpha}(\varphi)
   &=\lambda\big[\mathcal B(\varphi)+o_t(1)\big]+O_\varphi(\lambda^2)
                   \quad (t\ge1,\ 0\le\lambda\le1).
 \end{aligned}                                                     \tag{R2}
$$
Use the second line for $t\to\infty$. It subtracts the exact free lattice result at the **same** time. The small-density coefficient is independent of the color split. It is strictly negative for any convex test not affine on $[-2,2]$, by the chord inequality and the positive probability of straddling any interior interval. This includes the cut-transfer test $|y|/2$. Thus adding rare particles decreases the ballistic-scale width and cut transfer at large times with $rt$ sufficiently small. In the $t$–$J$ model, increasing the hole probability has the opposite effect. These conclusions concern departure from ballistic spreading. They do not assume or establish eventual convergence to KPZ.

## 1. The collision contribution

For two measured particles the graded exchange in (K2) is minus the ordinary swap $P$. The internal map expressed on the two **straight rays** is obtained by interchanging the outgoing tensor factors. Up to a scalar phase it is
$$
           -P R(k,l)=\frac{(u(k)-u(l))I+iP}{u(k)-u(l)+i}.
                                                                    \tag{R3}
$$
To see this, write $c=\cos((k+l)/2)$ and $\theta=(l-k)/2$. The ratio in (K2) is $(c-e^{i\theta})/(c-e^{-i\theta})$, with $\sin\theta/(c-\cos\theta)=-(u(k)-u(l))$. On the symmetric spin space (R3) has eigenvalue one. On the antisymmetric space its eigenvalue is minus the ratio in (K2). The isolated poles of $u$ have no effect on the integration.

A single collision leaves weight $1-W$ on the marked ray and sends $W$ to the other. Indeed the identity and swap coefficients in (R3) have a purely imaginary cross product and on diagonal initial data their cross term against a diagonal measurement is zero. Equivalently, when tracing over the independent unbiased neighbor the Pauli overlap picks out those two squared moduli. If the second particle is the additional EKS color, its parity is even. The graded exchange on the span of the two orders of a measured and an extra particle is then plus the ordinary swap. The two eigenprojections in the ordered formula are interchanged. Its diagonal coefficient is still minus one half of one plus the ratio in (K2). Thus the probability for the marked color to **remain in the same order slot**, hence change rays, is again
$$
             W=\frac{(c-\cos\theta)^2}{1+c^2-2c\cos\theta}.
$$
The initial neighbor carries zero measured spin in this case. This proves the same transfer rule for the signed difference for any color split. No probability prescription for successive collisions is inferred from a single gate.

With one other ray, crossing at time $0<s<1$ requires its initial position to be $s(v-w)$. The position integral has Jacobian $|v-w|$ and the other final coordinate is $sv+(1-s)w$. Subtract the zero-neighbor experiment in the Poisson expansion and average symmetrically over the two momenta. Two or more other initial points in $[-4,4]$ cost $O(\lambda^2)$ including the count factor. This proves the first line of (R2).

For $\varphi(y)=y^2$, integrating over $s$ gives
$$
        \mathcal B(y^2)=-\tfrac16\mathbb E[|v-w|^3 W]
                       =-\mathsf a/3.                             \tag{R4}
$$
Indeed condition on $K=k+l$ modulo $2\pi$ in $[-\pi,\pi]$. Then $k=K/2-\theta,l=K/2+\theta$ with $\theta$ uniform on one period. Write $a=2\cos(K/2)$, so $|v-w|=2a|\sin\theta|$. Substitution of $x=\cos\theta$ makes $\mathbb E[|v-w|^3 W]/2$ precisely the integral (C11) of [the independent force calculation](collision.md). This recovers $\mathsf a=(35G_{\rm Cat}-121/18)/\pi^2$ in both backgrounds.

## 2. Derivatives and uniformity

Fix a compact interval of $\lambda\ge0$ and let $t$ grow. For a compactly supported test, use (K3) and first retain only the particles initially inside a box of radius $At$ as in (K1). The expectation is a Bernstein polynomial in $r=\lambda/t$ of degree at most $2At+2$. The coefficient at count $m$ of other particles has absolute value at most $(m+1)\|\varphi\|_\infty$. The $j$th derivative in $\lambda$ uses the $j$th forward differences of these coefficients bounded by $2^j(m+j+1)\|\varphi\|_\infty$, with prefactor at most $(2A+2)^j$. Averaging with the reduced binomial degree gives uniform bounds on every fixed derivative, since the mean count is bounded on the interval.

For the exterior error including tests of polynomial growth, take nested boxes with radii $L,2L,4L,\ldots$ starting with $L=\lceil At\rceil$. At each radius keep the other particles only inside that box, and evaluate the spin sum only on $|x|$ at most half the radius. Between successive choices the change is exponentially small in the smaller radius for **all** $0\le r\le1$ by (K3), locality and the polynomial test bound. Each difference is a polynomial of degree at most four times that radius plus two. Hence every fixed derivative is exponentially small up to polynomial factors by the Chebyshev estimate used in (C5)–(C6). In the first box the test can be treated as bounded on its actual interval. This proves the derivative bounds for the full functional. For the current, (C4) and (C5) with the normalization of Section 5 of the collision limit give exactly the same conclusion at fixed $t$ and $r=\lambda/t$.

Uniform bounds on each next derivative, compactness and the fundamental theorem of calculus imply that convergence of the functions gives convergence of all fixed derivatives on each compact interval, also at zero. For the profile use (K1). For the current at fixed observation time write
$$
    k_t(\lambda)=K_{\lambda/t,\alpha}(t),\qquad
    k(\lambda)=\tfrac12(\lambda^2 m_\alpha(\lambda))''.
$$
For each $\lambda>0$ convergence follows from (K5), and at zero the value is two. The same compactness argument applies if the color split converges along any sequence. Thus convergence is uniform also in $\alpha$, by continuity of the limiting derivatives in $\alpha$ from the Poisson expansion. Taylor's formula gives the second line of (R2), and the same conclusions for the current.

## 3. Thresholds and an exact comparison

We have proved that $m_\alpha'(0)=-\mathsf a/3$ and $k'(0)=-\mathsf a$. Thus at sufficiently large times and sufficiently small $rt$ the respective **finite-time** derivatives in $r$ of the normalized squared speed $M_2(t)/t^2$ and the normalized current correlation are strictly negative. Likewise the cut transfer divided by time has strictly negative derivative by (R1). The small interval can be chosen uniformly in the split for each fixed test. The current and second-moment statements (C2) therefore apply with $n$ replaced by $r$ for these EKS backgrounds as well.

There is a sharper version of (C3). For all sufficiently small fixed $\delta>0$, at each fixed split, the limits of $r\tau_M$ and $r\tau_K$ exist. They are the first positive roots of
$$
             2-m_\alpha(\lambda)=\delta,\qquad
             2-k(\lambda)=\delta,
$$
respectively. Indeed the limiting losses have strictly positive derivative near zero. On compact scaled-time intervals the convergence of the current is uniform by (K5), and so is that of the squared speed by integrating the current with weight $2(1-s)$ at scaled time $s\lambda$. Define the squared speed at time zero by continuity. The first crossings are therefore squeezed between any two sufficiently close times on opposite sides of the first root.

For a control experiment one can set the ray spin gate to the identity in straight-ray labels. The particle positions, speed distribution and number of encounters remain unchanged, while the marked response stays exactly the free arcsine law. Formula (R1) quantifies the first effect of the actual gate. Its sign follows from the transfer of spin between ballistic particles with distinct velocities. The control changes the dynamics and is not a proof that a particular conserved charge causes the observed KPZ fit errors at generic filling.
