# Growth of the actual three-reading denominator

Here we prove a bound independent of the KPZ prediction. Use the definitions of [the measurement calculation](ratio.md) and take $J=1$, i.e. time in units of $J^{-1}$. Put $B(T)=\sup_{0\le u\le T}\sqrt{V(u)}$. For each fixed $0<r<1$,
$$
 \begin{aligned}
  \frac1T\int_0^T W(ru,(1-r)u)\,du
       &\asymp B(T)^2\ \ge\
          c\,T^{2/5}/\log^{6/5}(2+T) \qquad (T\ge2),\\
  \limsup_{T\to\infty}\frac{\log B(T)^2}{\log T}
       &\ge (5-\sqrt{17})/2 .
 \end{aligned}                                                      \tag{G1}
$$
The comparison constants and lower bound are uniform in the ratio. The first lower estimate also holds pointwise outside sets of asymptotically zero relative measure if one divides its right side by a further factor $\log^2(2+T)$. These estimates allow ordinary diffusion and do not decide the ratio.

The proof specializes the interval argument in our companion work on [the Hubbard chain](https://openrsi.foundation/openrsi-physics/commons/p/PC-003087/). The ordered pair charge in the present chain contains the measured current itself on adjacent pairs. Its boundary identity is particularly short. We give the argument in full since a lower bound on a spatially summed current is different from a bound on the variance at a single physical cut.

## 1. Spectral and localization facts

Equation (4) implies $V(u)/2\le W(ru,(1-r)u)\le5B(T)^2/2$ for $u\le T$. Writing $\mathbf j_x=\mathbf S_x\times\mathbf S_{x+1}$ and $\mathbf I_x(u)=\int_0^u\alpha_s\mathbf j_x\,ds$ we have $D_u=-I_0^3(u)$ by spin continuity. With $\mu$ the spectral measure of $j_0^3$ for the tracial evolution, the multiplier for $V(u)$ is $4\sin^2(\omega u/2)/\omega^2$, continued at zero. Its average for $0\le u\le T$ is $2(1-\operatorname{sinc}(\omega T))/\omega^2$, comparable to $\min(T^2,\omega^{-2})$, which dominates every individual multiplier up to a constant. Thus $B(T)^2\asymp T^{-1}\int_0^T V(u)\,du$. The tracial evolution here is the strongly continuous unitary action of the infinite-chain dynamics on the Hilbert completion under $\|X\|_2^2=\omega(X^\dagger X)$.

On any interval of time of length $T$, the integral of the multiplier on a subset of length $pT$ is bounded below by $c p^3 T\min(T^2,\omega^{-2})$. Indeed the square root of the multiplier is at least $2/\pi$ times the distance to its nearest zero. There are at most $C(1+|\omega|T)$ relevant zeros. Delete neighborhoods of radius $c_0 p\min(T,1/|\omega|)$ of them for small absolute $c_0$. At least half the subset remains. The case $\omega=0$ uses only the zero of $u^2$. Integrating against $\mu$ shows that the fraction of times with $V(u)\le\delta^2 B(T)^2$ is at most $C\delta$. This proves the exceptional-set statement by applying the bound to successive dyadic intervals with $\delta=1/\log(2+T)$ and using the lower bound below.

We recall the elementary localization estimate used here. For an observable of unit norm supported in an interval, the error in open evolution on a box enlarged by $m$ sites at each end is at most $C e^{v|u|-m}$ in operator norm. In the Duhamel expansion against dynamics internal to the current interval, only the two boundary bonds enlarge it. Integrate between enlargements by the internal unitary evolution, then repeat on the larger interval. The remainder at $m$ enlargements is at most $(C_0|u|)^m/m!$. Histories prior to reaching the boundary coincide, giving the estimate and the infinite-volume limit. This also justifies the integrated cut formula and the tracial group used above. Replacing the integral by the change in half-box magnetization in a box of length $O(1+u)$ gives $V(u)\le C(1+u)$ by the product trace, and $V(u)\le C u^2$ follows from bounded current.

## 2. Ordered pair charge

For an interval $[l,h]$ let
$$
 Q_{lh}=\sum_{l\le i<j\le h}(\mathbf S_i\times\mathbf S_j)^3,
 \qquad \mathcal D=i[H,\cdot].
$$
Then
$$
 \mathcal DQ_{lh}=
   (S_l^3-S_h^3)/2
   +\left[
       \mathbf j_{l-1}\times\sum_{k=l+1}^h\mathbf S_k
       -\left(\sum_{k=l}^{h-1}\mathbf S_k\right)\times\mathbf j_h
     \right]^3 .                                                   \tag{G2}
$$
An internal bond commutes with the sum of its two spins, so only the pair on that bond contributes to the derivative from the bond. The identity on the pair follows by writing the swap as $2\mathbf S_i\cdot\mathbf S_{i+1}+1/2$ and commuting twice with $\mathbf S_i$. Spin continuity gives the two boundary products.

Average $Q_{lh}$ over independent uniformly chosen integers $-3R\le l\le-2R$ and $2R\le h\le3R$, with $R$ a large integer. Call the result $Q$, choose $T_0=c_0 R$ with small absolute $c_0$ and put $P_*=T_0^{-1}\int_0^{T_0}\alpha_s Q\,ds$. We have
$$
    \|P_*\|_2\le CR,\qquad
    |\omega(j_0^3 P_*)|\ge1/16.                                   \tag{G3}
$$
Distinct pairs are orthogonal. Initially the pairing is $\omega((j_0^3)^2)=1/8$. Its derivative up to $T_0$ is exponentially small by (G2). Truncate each factor at radius $R/8$. Each boundary factor misses the initial current, and the third factor in a triple cannot meet both. One centered factor is isolated, giving zero, and all truncation errors remain exponentially small.

## 3. Time subdivision and the lower bound

We prove
$$
       \|\mathcal D P_*\|_2\le C R^{-1/2} B(R)\log^{3/2}(2+R).
                                                                    \tag{G4}
$$
The average of the endpoint difference has norm $O(R^{-1/2})$ by the product trace, absorbed since $B(1)>0$. For $u\ge1$ the tracial Schatten norms satisfy
$$
 \|I_x^a(u)\|_p\le C\sqrt{pu}\quad(p\ge2),\qquad
 \|I_x^a(u)\|_4^2\le C B(u)\sqrt{u\log(2+u)}.
$$
The first follows by the half-box replacement above. A sum of $n$ independent centered spins of one component has exponential moment at most $e^{nz^2/8}$ at real argument $z$, so its $p$-norm is bounded by $C\sqrt{np}$. Apply this also at the final time by traciality. For the second inequality interpolate between the second and $p$th norms at $p=8+4\log(2+u)$. This yields the product of $B(u)^{1-2/(p-2)}$ and $(C\sqrt{pu})^{1+2/(p-2)}$, using spin and translation symmetry. The extra factor is bounded as $B(u)\ge B(1)>0$.

Integrate each boundary product by left-endpoint sums on successive dyadic subdivisions of $[0,T_0]$, integrating the current exactly on each subinterval and freezing the spin sum. These sums converge in norm. The one-interval sum for either endpoint has norm at most $CB(R)\sqrt{R\log(2+R)}$ by Hölder, taking exponent $p=8+4\log(2+R)$ on the static spin sum. Indeed the $2p/(p-2)$ norm of the integrated current is bounded by interpolating between its second norm and its operator norm $O(R)$.

On bisecting an interval of length $2u$ the left product changes by the evolution to its start of
$$
       [\alpha_u\mathbf I_{l-1}(u)
             \times(\mathbf I_l(u)-\mathbf I_h(u))]^3
$$
by spin continuity. The right product has early increment $\mathbf I_{l-1}(u)-\mathbf I_{h-1}(u)$ and late current at $h$. For $u\ge1$ each has norm at most $C B(u)\sqrt{u\log(2+u)}$ by Hölder. Averaging in $l,h$ gains an additional factor $C\sqrt{u/R}$. Indeed truncate each early and late integral at radius $m=\lceil C_1(1+u)\rceil$ for large $C_1$, evolving the original current over the relevant times up to $2u$ in its open box. Each product component is centered by spin symmetry. For two independent choices of endpoints, the probability of any intersection of support unions is at most $C(1+m)/R$ by a union bound. Disjoint terms have zero pairing, so averaging gains the square root of this bound. The norm estimates hold after truncation up to exponentially small errors. To restore the full product, telescope the truncations from $m$ to infinity and use the same intersection argument at each radius $k+1$ with the individual difference norm bounded by $C u^2 e^{-ck}$. At $u<1$ the same argument yields $Cu^2/\sqrt R$ for the average by the operator norm bound.

Each level costs its averaged increment norm divided by $2u$ after normalization by $T_0$. Summing $O(\log(2+R))$ levels with $u\ge1$ and the geometric tail proves (G4). Integrating $\omega((\alpha_s j_0^3)(\alpha_s P_*))$ on $[0,T]$ by parts in the first factor gives
$$
        1\le C\big[B(T)R/T+
             B(T)B(R)R^{-1/2}\log^{3/2}(2+R)\big].                \tag{G5}
$$
Choose $R$ comparable to $T^{4/5}\log^{3/5}(2+T)$ and use $B(R)\le B(T)$ at large times. Solving the quadratic inequality gives the first line of (G1). If $B(T)^2\le CT^\beta$ for large $T$ with $0<\beta<1$, taking $R$ comparable to $T^{2/(3-\beta)}$ forces $\beta/2\ge(1-\beta)/(3-\beta)$, proving the limsup inequality. This bound is unconditional. The stronger restrictions in [the kernel argument](kernel.md) test whether **all** ratios can have the proposed limit.
