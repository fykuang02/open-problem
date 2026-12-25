# Coherence at the first three-line crossing

Consider the [$t$–$J$ profile limit (K1)](kinetic.md) with $\alpha=1$. We compare it to a precise random collision rule. Keep the same trajectories and the same instantaneous spatial order. At each gate independently, conditional on the momenta, use the ordinary swap of the two colors with probability equal to the squared modulus of its amplitude in (K2), and otherwise use the identity. Denote the second moments of the coherent and random profiles by $m(\lambda)$ and $m_{\rm rnd}(\lambda)$. Then
$$
             m(\lambda)-m_{\rm rnd}(\lambda)
                =\mathcal D\lambda^2+O(\lambda^3),
                     \qquad \mathcal D>8\cdot10^{-5}.               \tag{T1}
$$
The strict inequality follows from a finite rational lower sum below. This comparison concerns the ballistic dilute limit. It distinguishes the two profiles even though the first collision in isolation has the same spin response in both.

## 1. Three gates on an unpolarized spin background

At a crossing with momenta $k_i,k_j$ in that order define
$$
       \eta_i=\tfrac12\cot(k_i/2),\qquad h_{ij}=\eta_j-\eta_i,\qquad
       a_{ij}=(1+h_{ij}^2)^{-1/2},\qquad b_{ij}=h_{ij}a_{ij}.
$$
The two excitation colors are odd. Write $S$ for the ordinary swap so that $P^{\rm exc}=-S$. Up to overall phase the gate is $a_{ij}I+i b_{ij}S$. Indeed the ratio of swap and identity amplitudes in (K2) is
$$
    \frac{w-z}{(1-z)(1-w)}
       =\frac1{1-w}-\frac1{1-z}=i h_{ij}.
$$
Null exceptional sets may be omitted. The random gate has swap probability $b_{ij}^2$.

Let $Z_i$ be the Pauli matrix of the measured spin on spatial slot $i$. The spin response between an initial mark $i$ and final slot $j$ for a given gate product $U$ on $m$ slots is $2^{-m}\operatorname{Tr}(Z_j U Z_i U^\dagger)$. This uses $s=Z/2$ and the difference of the two marked density matrices equal to $Z$ on the marked slot, with all other slots maximally mixed. For one gate the action on an operator $X$ before the final trace is
$$
        a^2 X+b^2 SXS+iab[S,X].
$$
The first two terms constitute the random gate. For a single $Z$ the commutator is either zero or a sum of products of traceless matrices on both slots. This follows directly from $S=(I+\sum_{\mu=1}^3 \sigma^\mu\otimes\sigma^\mu)/2$. Thus a single crossing has no coherence correction to the response. With just two crossings of three lines the spatial gates are on different pairs of slots. The commutator from the first cannot contribute to a single $Z$ after the second, since the untouched slot is traceless and the other two slots together still have zero trace. This also covers the earlier Poisson orders, including zero other particles.

Suppose all three lines cross. Number them in initial spatial order. The sequence of crossings in spatial slots is either $12,23,12$ or $23,12,23$. In the first case the momentum pairs are $12,13,23$ respectively. After the first gate the extra term for $Z_1$ is $i a_{12}b_{12}[S_{12},Z_1]$, with the opposite sign for $Z_2$. In the second gate the only part of this term that can contribute to a final single $Z$ is the identity action with coefficient $a_{13}^2$. The swap and commutator actions leave a traceless factor on slot three and a traceless operator on slots one and two taken together. A pair term newly made by the second gate from a single $Z$ is likewise invisible after gate three. At the last gate use
$$
      i[S_{12},i[S_{12},Z_1]]=-2(Z_1-Z_2).
$$
Hence the coherent response matrix minus the random one is
$$
            D\,u u^{\mathsf T},\qquad
      D=-\frac{2 h_{12}h_{23}}
                {(1+h_{12}^2)(1+h_{13}^2)(1+h_{23}^2)},           \tag{T2}
$$
where $u=e_1-e_2$. For the other order the same calculation gives $u=e_2-e_3$ and exactly the same coefficient, since the first and last momentum pairs have exchanged places.

## 2. Average over trajectories

The Poisson series on the finite interval in (K1) is entire for either rule. Because the lower-order differences are zero, the coefficient of $\lambda^2$ in their difference comes only from two other points with the mark. Sorting those two points removes the Poisson factor $1/2!$, and one sums over the three possible initial slots of the mark. Let the positions before translation to the mark be $X=(0,x,x+y)$ with $x,y>0$. The Jacobian for each placement of the mark is one. Write $v_i=-2\sin k_i$. Full crossing requires
$$
      v_1>v_2>v_3,\qquad
      0<x<A=v_1-v_2,\qquad 0<y<B=v_2-v_3 .
$$
These conditions also suffice, and $x+y<A+B\le4$ so no interval boundary matters. The final ordered positions before translation are $Y=(x+y+v_3,x+v_2,v_1)$. The order starting with slots $12$ occurs if $x/A<y/B$, since the crossing time of initial lines one and three lies between the other two times.

For any fixed $x,y$ sum over placements of the mark. Translation to mark $i$ gives the test $(Y_j-X_i)^2$. The resulting difference is
$$
   \sum_{i,j} D u_i u_j(Y_j-X_i)^2
    =-2D(u\cdot X)(u\cdot Y)
    =-2D\begin{cases}
            x(B-y),&x/A<y/B,\\
            y(A-x),&x/A>y/B .
          \end{cases}
$$
Each of the two products integrates over its indicated triangle to $A^2 B^2/24$, since $\int_{0<s<t<1}s(1-t)\,ds\,dt=1/24$. Thus
$$
  \boxed{\displaystyle
   \mathcal D=\frac13\int_{v_1>v_2>v_3}
       \frac{(v_1-v_2)^2(v_2-v_3)^2 h_{12}h_{23}}
           {(1+h_{12}^2)(1+h_{13}^2)(1+h_{23}^2)}
             \prod_{i=1}^3\frac{dk_i}{2\pi}.}                    \tag{T3}
$$
The integrand has both signs, because velocity is not monotone in $\eta$.

## 3. An exact sign certificate

Use two branches $u\in[-1,1]$ with $\eta=u/2$ or $\eta=1/(2u)$. Both have velocity $v=-4u/(1+u^2)$ and measure $w(u)\,du/\pi$ with $w(u)=1/(1+u^2)$. In particular $v$ is decreasing on each branch and every function needed below is rational. For two branch points $i,j$ define
$$
 F_{ij}^{\pm}= w_i (v_i-v_j)_+^2
                    \frac{(\pm h_{ij})_+}{1+h_{ij}^2},
       \qquad K_{ij}=\frac{w_j}{1+h_{ij}^2}.
$$
Then the integrand including the three weights, with the ordering absorbed by positive parts, is
$$
   (F^+_{12}F^+_{23}+F^-_{12}F^-_{23}
               -F^+_{12}F^-_{23}-F^-_{12}F^+_{23})K_{13}.
$$
The factors $\pi^{-3}/3$ remain outside. Split each branch into $2N$ intervals of length $1/N$, $N=100$. Zero is an endpoint in this partition, so every interval has monotone $w$ and $\eta$. Infinite endpoints for $\eta$ are allowed. On each pair of intervals bound the factors by ordinary interval arithmetic. In particular the maximum of $x_+/(1+x^2)$ occurs at $1$ if present, and otherwise at an endpoint. Round lower bounds down and upper bounds up to multiples of $1/Q$, $Q=2^{20}$. In the positive terms use the lower bounds for every factor. In the subtracted terms use the upper bounds. This gives
$$
      \mathcal D\ \ge\
     \frac{8977656187648089750102}
          {3458764513820540928000000\,\pi^3}
                > 8\cdot10^{-5},
$$
where the integer denominator is $3(NQ)^3$. The final comparison uses $\pi<22/7$. [The certificate](check_triangle.py) with its [recorded output](check_triangle_output.txt) uses only the Python standard library. A missing interval endpoint represents the corresponding infinity, and all arithmetic is integral or rational.

The extension to a mixture in EKS at this order follows from [the two-cut reduction](square.md). For each permutation of at most three lines the entire response matrix agrees with the two-color one. The random exchange rule also has mixture-independent mean spin transfer, since its choices are independent of the colors and a mark is conditioned to have measured spin. Thus the same second-order gap holds for all the splits of (K1).
