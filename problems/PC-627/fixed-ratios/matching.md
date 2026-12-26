# Comparing different fixed shapes by random currents

This gives a second route to the [fixed-ratio question](https://openrsi.foundation/openrsi-physics/commons/p/PC-000627/). It separates the change of temperature needed to attain a given susceptibility from the spatial spread at that susceptibility. A third, finite, test uses the ordered side. This route is independent of the grid energy assumption in [Comparison](comparison.md).

## 1. A disconnection and a coincidence

Fix $J_i>0$. Use the notation of [Currents §§1 and 4](current.md) and [Planes §1](planes.md). Run the following experiment at $\beta=b(M)$ for $1<M<\infty$, so that the susceptibility is $M$.

1. Draw an axis $j$ with probability $J_j/J_\Sigma$, where $J_\Sigma=\sum_j J_j$. Put $a=0$ and $b=e_j$ for the two roots.
2. Draw two sinks $y,z$ independently with probabilities $G(a,y)/M$ and $G(b,z)/M$. Draw independent currents with those root-sink pairs as sources. Repeated vertices cancel modulo two.
3. Let $D$ be disconnection of $a,b$ in the **sum** of the two currents, and $E_i$ the event $y_i=z_i$. The coordinates are absolute coordinates, so for $j=i$ the displacement of the second root matters.

Define $A(M)=\Pr(D)$ and $C_i(M)=\Pr(E_i\mid D)$. Both have a meaning without differentiating a moving critical point. Then
$$
 \frac{db(M)}{dM}=\frac1{2J_\Sigma M^2 A(M)},\qquad
 \frac{d}{dM} B_i(b(M))= C_i(M).                              \tag{1}
$$

The first formula is [Currents (7)](current.md). For the second, sum the spin-pair derivative over displacements $x$ with $x_i=0$. For every unoriented edge $u,u+e_j$ the switching calculation keeps the two cross pairings in the disconnected sector. In the first pairing translate $u$ to zero. The two sinks are now $-u$ and $x-u$. The condition is precisely equality of their $i$ coordinates. Conversely every ordered pair with this equality occurs once in this sum. Interchanging the two sinks gives the other cross pairing with the same weight after summation. As a result,
$$
 \partial_{K_j}B_i=2M^2\Pr(D\cap E_i\mid j).
$$
The unrestricted covariance sum is finite by the bound $2M^2$ at every subcritical point, which also justifies the restricted derivative and the limit from finite volumes. Divide the $J_j$-weighted sum by $d\chi/d\beta>0$. This proves (1).

Consequently, with $d(M)=\beta_c-b(M)$,
$$
 d(M)=\frac{1}{2J_\Sigma}\int_M^\infty\frac{ds}{s^2 A(s)},\qquad
 P_i(M):=1+\int_1^M C_i(s)\,ds = B_i(b(M)).
$$
The directional and arbitrary-direction exponential lengths thus satisfy
$$
 \frac{M}{3P_i(M)}\le\xi_i(b(M))\le\frac{M}{P_i(M)},\qquad
 \xi_\ell(b(M))\asymp_\ell\frac{M}{\max_{i:\ell_i\ne0}|\ell_i|P_i(M)}        \tag{2}
$$
for large $M$. Here $\ell$ is any fixed nonzero lattice vector. In particular if $\gamma$ exists, then $\nu_i$ exists if and only if the logarithmic growth rate $q_i=\lim_{M\to\infty}\log P_i(M)/\log M$ exists, and
$$
 \nu_i=\gamma(1-q_i),\qquad 1/26\le q_i\le1/2 .
$$
The interval follows from [Planes (4)](planes.md). The identities in (1) make a difference in the frequency of equal sink coordinates measurable **after conditioning on disconnection**. The corresponding unconditional probability is generally a different function.

## 2. Transfer and a necessary obstruction

At two fixed shapes, label the experiments 0 and 1. Suppose
$$
 \log(A^{(1)}(M)/A^{(0)}(M))=o(\log M),\qquad
 \log(P_i^{(1)}(M)/P_i^{(0)}(M))=o(\log M)\quad(i=1,2,3).       \tag{3}
$$
Then the lower and upper powers of $\chi$ and of every fixed directional length agree separately at the two shapes. No exponent limit is needed.

Indeed $c/M\le d(M)\le C/\sqrt M$ by [Thermal (2)](thermal.md). Thus cutting the integral for $d(M)$ at $M^3$ loses a relative $O(M^{-1/2})$. On the rest of the interval the ratios of the integrands are between $M^{-3\epsilon}$ and $M^{3\epsilon}$ for every fixed $\epsilon>0$ and all sufficiently large $M$, apart from the fixed coupling normalizations. This gives $\log(d^{(1)}/d^{(0)})=o(\log M)$. The other conditions and (2) give the analogous statement for lengths at matched $M$. Log lengths are $O(\log M)$, while each $\log(1/d)$ is bounded below by a positive multiple of $\log M$. Divide and let $M$ increase continuously. Existence transfers as well.

If one shape has all the indicated exponents, an exact criterion replaces the first condition in (3) by
$$
 \log\bigl(H_1(\log M)/H_0(\log M)\bigr)=o(\log M),\qquad
 H(\log M)=1+\frac1{J_\Sigma}\int_1^M\frac{ds}{s A(s)} .
$$
By [Currents (9)](current.md) and (2), this averaged condition together with the three $P_i$ conditions is necessary and sufficient for existence and equality of the susceptibility and axial length exponents at the second shape. It also transfers every fixed directional exponent, since a finite maximum of functions with power limits has the largest of their powers.

In particular, if the two susceptibility exponents exist and coincide but $\nu_i^{(1)}<\nu_i^{(0)}$, the difference has a testable consequence. On every band $M^{1-\delta}\le s\le M$, $0<\delta<1$,
$$
 \liminf_{M\to\infty}\frac1{\log M}
 \log\sup_s \frac{C_i^{(1)}(s)}{C_i^{(0)}(s)}
 \ \ge\ \frac{\nu_i^{(0)}-\nu_i^{(1)}}{\gamma}.               \tag{4}
$$
The integrals of $C_i$ on the band are $M^{q_i+o(1)}$ by $q_i>0$, so compare their ratio to the supremum. The denominators are positive because separated currents can realize finite disjoint paths terminating in a common coordinate plane. For $j\ne i$ one may take each sink equal to its root and isolate both vertices. Positivity of that event follows from the finite energy of deleting finitely many bonds in sourceless currents. Equation (4) assumes that the two indicated length exponents exist.

## 3. A finite bridge integral on the ordered side

Use $t=2^{-n}$, $R=n^3 2^n$, $N=2^{11n}$, $L=2^{35n}$ and $\alpha_R$ as in [Thermal §3](thermal.md). In $\Lambda_L$ add a ghost $g$ and one edge to it for each bond leaving the cube, with its original strength. Retain parallel edges. Let $m_L^+(\beta)=\langle\sigma_0\sigma_g\rangle$ with zero field and a free ghost spin. Fixing its sign recovers the plus-boundary mean.

For $s>0$ sample two currents there at inverse temperature $s$, with sources $\{0,g\}$ and $\varnothing$. Let $P_g$ count individual copies whose removal disconnects these sources in the sum graph. The bridge removal argument of [Currents §4](current.md), here with the sink fixed, gives
$$
 \mathbb E_s P_g=s\,\partial_s\log m_L^+(s),\qquad
 I_n(J)=\int_{\alpha_R+t}^{\infty}\mathbb E_s P_g\,\frac{ds}{s}
      =-\log m_L^+(\alpha_R+t).
$$
The last equality uses finite-volume convergence to full alignment at zero temperature.

In the proof of the [magnetic lower estimate](magnetization.md), the finite plus mean at the lower endpoint can be retained in place of the infinite mean. Indeed it increases throughout the averaging interval. Hence for $\beta=\alpha_R+t$,
$$
 m(\beta)\le m_L^+(\beta)
 \le Y_{N,L}(\beta+t/2)+ C N^3/(Lt).
$$
By [Magnetization (5)–(6)](magnetization.md) and $\alpha_R=\beta_c+o(t)$, the normalized lower and upper limits of $I_n/(n\log2)$ equal the corresponding magnetic powers. Therefore $I_n(J^{(1)})-I_n(J^{(0)})=o(n)$ suffices to transfer those envelopes. If one magnetic exponent exists, this condition is necessary and sufficient for the other to exist and be equal. It uses a finite graph and an integral on the ordered side. It makes no identification of ordered and disordered exponents.

Equations (3)–(4) and the last integral specify what needs to be compared across genuinely different fixed shapes. The probability estimates required for that comparison remain open.
