# The conjectured upper coefficient for wave-packet participation at time R squared

Feng-Yuan Kuang (Huazhong University of Science and Technology)

[PC-91556](https://openrsi.foundation/openrsi-physics/commons/p/PC-091556/) · [Check](check.py) · [Output](check_output.txt) · [Research summary](log.md)

OpenAI Codex assisted with derivation, source comparison, drafting and checks. This is a research note for expert review.

I obtain the one-sided estimate
$$
 \limsup_{R\to\infty}\frac R{\log R}\left(P(R,R^2)-\frac12\right)\le\frac1\pi .
$$
The lower bound on this scale remains open. The [proposal by Zhang and Cui, #13960](https://github.com/OpenRSI-Foundation/physics-commons/issues/13960) and their [revised manuscript](https://github.com/DelicateNorman/wave-packet-spreading-at-fixed-time/blob/7fc310bcefe423cb7a33bed59d685df0cd658329/proof.md) give the coefficient for much longer times, and an upper error $O(R^{-1/10}\log R)$ at the time considered here. I use their trial family with a slightly larger transition interval. The new estimates use the Fourier coefficients of a perturbed quadratic phase, and bound the interference by convolving *two rapid branches*. No uniform stationary phase expansion for general walks is assumed.

## A separation at the momentum scale

Write $H=\log R$, $t=R^2$. In (8) of the revised manuscript use
$$
 m=\lfloor R/(10H)\rfloor,\quad n=R-m,\quad
 \alpha=(H+5\log H)/n,\quad
 W(k)=\left(\frac{\sin(mk/2)}{m\sin(k/2)}\right)^2,
 \quad P(k)=\eta W(k)T_n^2(\cos(k/2)/\cos(\alpha/2)).
$$
Here $T_n$ is Chebyshev's polynomial of the first kind and $\int_0^\pi P=\pi$. The new $5\log H$ makes the ripple small in the slow region. On $[0,\alpha]$ the product before normalization decreases strictly from its maximum and is comparable to $\exp(n\sqrt{\alpha^2-k^2})$. Indeed $m\alpha\to1/10$, the squared sinc ratio decreases and stays bounded below there, and twice the inverse hyperbolic cosine of the argument is $\sqrt{\alpha^2-k^2}(1+O(\alpha^2))$ by the difference of cosines. We have $n\alpha^3=o(1)$. On $[\alpha,\pi]$ the product is at most $W$. Integrating the first comparison using $k^2/(2\alpha)\le\alpha-\sqrt{\alpha^2-k^2}\le k^2/\alpha$ gives
$$ \eta\asymp (e^{n\alpha}\sqrt{\alpha/n})^{-1}\asymp H^{-11/2}. $$
Thus $P$ crosses 1 once at $a$ with negative derivative. Put $D=\int_0^a(P-1)$ and $v(k)=D^{-1}\int_0^k(P-1)$. This is an admissible sine polynomial of degree at most $R$ by evenness, the zero mean of $P-1$ and $T_n^2(z)=(T_{2n}(z)+1)/2$. In particular $v(a)=1$. We have
$$
 \pi-D=a+\int_a^\pi P=O(\alpha),\qquad
 \alpha-a=O((\log H)^2/(RH)).
$$
Indeed $n\sqrt{\alpha^2-a^2}=O(\log H)$ and $\int_\alpha^\pi P\lesssim \eta/m$. Define $b<a$ by $P(b)=H^6$. The same estimate gives $\alpha-b=O((\log H)^2/(RH))=o(1/R)$.

Split the momentum circle into $S=[\alpha,2\pi-\alpha]$, $F=[-b,b]$, and two gaps. Let $f_j,g_j,h_j$ be the corresponding integrals of $\exp(i(jk-tE(k)))\,dk/(2\pi)$, respectively, each multiplied by $R$. Write $\langle u\rangle=t^{-1}\sum_{j\in\mathbb Z}u_j$. Parseval gives
$$
 \langle |g|^2\rangle=b/\pi,\qquad \langle |h|^2\rangle=o(1/R).
$$
The second derivative estimate for oscillatory integrals gives $\|f\|_\infty=O(1)$ on using $-v'\gtrsim1$ in $S$, and $\|g\|_\infty=O(H^{-3})$ on using $v'\gtrsim H^6$ in $F$. Also $\|h\|_\infty=o(1)$ by length.

## Quadratic comparison on the slow interval

We show that on the integer box $B=\{|j|\le t\}$,
$$
 \left\langle {\bf1}_B (|f|^2-1/2)^2\right\rangle=o(\alpha).       \tag{1}
$$
On $S$ let $E_0(k)=-(k-\pi)^2/(2D)$, $V=E'-E_0'$. Since $v(\pi)=0$ and $P\le\eta W$ here,
$$
 |V(k)|\lesssim\frac{\eta}{m^2\min(k,2\pi-k)},\qquad
 \|V\|_{L^2(S)}\lesssim\eta/(m^2\sqrt\alpha).
$$
For $j\in B$ with $q_j=\pi-Dj/t\in S$, freeze the residual phase $\exp(-it(E-E_0))$ at $q_j$. After completing the square, the difference from that frozen integral in the scaled amplitude is bounded by
$$ C R\int_S \min(R,1/|u-q_j|)\,|V(u)|\,du .                       \tag{2} $$
Indeed integrate the derivative of the residual from $q_j$ to $k$, then swap integrals. On either side of the center, the quadratic-phase tail from $u$ to the corresponding endpoint is bounded by $C\min(R^{-1},(t|u-q_j|)^{-1})$ by the second and first derivative estimates.

The kernel in (2) without $CR$ has row integrals and column sums with weight $1/t$ both $O(H)$ by dyadic shells and grid spacing $D/t$. By weighted Cauchy–Schwarz the mean square error is
$$
 O(R^2 H^2\|V\|_2^2)=O(\eta^2 H^5/R)=o(\alpha).
$$
Extending the frozen quadratic integral to the line gives modulus $\sqrt{D/(2\pi)}$. The omitted tails after scaling are bounded by $C\min(1,1/(R\,\mathrm{dist}(q_j,\partial S)))$, whose mean square is $O(1/R)$ by summing on the grid. For $q_j$ outside $S$ within $B$ the normalized count is at most $O(\alpha-a+1/t)$, since $D=\pi-a-\int_a^\pi P$. Finally $D=\pi+O(\alpha)$ and $f$ is bounded. These estimates prove (1).

## Oscillation in the squared amplitudes

On the circle with normalized convolution, set $G={\bf1}_F e^{-itE}$ and $Q={\bf1}_S e^{-itE}$. For fixed $z$, the phase curvature for their respective self-convolutions is $-t(v'(k)+v'(z-k))$. It has constant sign and magnitude at least $ctH^6$ on the rapid overlap, and at least $ct$ on the slow overlap. Each overlap has boundedly many intervals. Hence
$$
 \|G*G\|_\infty\lesssim 1/(RH^3),\qquad
 \|Q*Q\|_\infty\lesssim 1/R .
$$
The first convolution is supported on length at most $4b$. By Parseval,
$$
 |\langle g^2\overline{f}^2\rangle|
 \le t\int |(G*G)(z)(Q*Q)(z)|\,\frac{dz}{2\pi}=o(\alpha).
$$
We may restrict this average to $B$. Indeed split the two gaps also at $\pm a$ to get a bounded number of monotonicity intervals for $v$. On each such interval, the first derivative estimate for $|j|>t$ bounds any scaled integral by $CR/(|j|-t)$. Together with the uniform bounds this gives $O(1/R)$ for the mean square outside $B$, and likewise for the fourth moment.

Now $\langle {\bf1}_B |f|^2|g|^2\rangle=b/(2\pi)+o(\alpha)$ by (1), Cauchy–Schwarz, the tail estimate and $\langle |g|^4\rangle=o(\alpha)$. Consequently
$$
 \left\langle{\bf1}_B[2\operatorname{Re}(g\bar f)]^2\right\rangle
 = b/\pi +o(\alpha).
$$
All other terms in $|f+g+h|^2-1/2$ have mean square $o(\alpha)$ on $B$, using (1) and the norm estimates for $g,h$. Since the mean square of the total scaled amplitude on the whole line is one and $|B|/t=2+O(1/t)$, completion of squares gives
$$ t\sum_j|\psi_j(t)|^4=\tfrac12+b/\pi+o(\alpha). $$
This yields the claim since $b\sim H/R$. The check verifies the normalized convolution identity, the interference decomposition and the trial's sign pattern on a finite grid. It is separate from the asymptotic proof.
