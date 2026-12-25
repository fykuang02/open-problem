# Dependence on the internal mixture at four lines

Use [the dilute kinetic limit (K1)](kinetic.md) and write $m_\alpha(\lambda)=\mathcal F_{\lambda,\alpha}(y\mapsto y^2)$. The measured fraction among non-background particles is $\alpha$ in the polarized EKS limit, and $\alpha=1$ gives the dilute $t$–$J$ limit. Set $p_0=\alpha/2$, $q=1-\alpha$. Then
$$
 m_\alpha(\lambda)-m_1(\lambda)
       =q(p_0+q)^2 \mathcal I\,\lambda^3+O(\lambda^4),
                 \qquad \mathcal I>0.                              \tag{F1}
$$
Thus the first two nonconstant Taylor coefficients are common to all mixtures. For every $0\le\alpha<1$ the measured spin spreads further in this second-moment comparison at sufficiently small fixed positive $\lambda$. The effect comes from four lines, each of the two lines on one side crossing both lines on the other side. This concerns the ballistic dilute limit, with total density of non-background particles held as the scaling variable. It makes no assertion about an ordering of the profiles at fixed nonzero lattice density or at large $\lambda$.

## 1. Spin response across two cuts

Let $\rho$ be diagonal with entries $p_0,p_0,q$ on the two odd and one even colors in (K2), and $s=\operatorname{diag}(1/2,-1/2,0)$ with $\chi_0=\operatorname{Tr}(\rho s^2)=\alpha/4$. Start with $0<\alpha\le1$. For a finite sample of $m$ lines use $\omega=\operatorname{Tr}(\rho^{\otimes m}\,\cdot)$. Define
$$
  G=-P^{\rm exc},\quad \eta_i=\tfrac12\cot(k_i/2),\quad
  h_{ij}=\eta_j-\eta_i,\quad
  a_{ij}=(1+h_{ij}^2)^{-1/2},\quad b_{ij}=h_{ij}a_{ij},\quad
  c_{ij}=a_{ij}b_{ij}.
$$
Up to overall phase the gate in **spatial order** is $a_{ij}I+i b_{ij}G$ when the incoming momentum labels are $i,j$. This follows from the ratio $(w-z)/[(1-z)(1-w)]=i h_{ij}$ of the amplitudes of $G$ and $I$ in (K2). Each gate commutes with the product density and the sum of the spins on the pair.

The unitary product is determined, up to global phase, by the permutation of momentum labels. Indeed apply the same formula for any adjacent interchange, with the current left and right momentum labels, without a velocity restriction. Reverse interchanges cancel, disjoint interchanges commute, and the braid relation follows by expanding
$$
 (I+i h_{23}G_{12})(I+i h_{13}G_{23})(I+i h_{12}G_{12})
  =(I+i h_{12}G_{23})(I+i h_{13}G_{12})(I+i h_{23}G_{23}).
$$
Here subscripts on $G$ denote slots. Use $h_{13}=h_{12}+h_{23}$, $G^2=I$ and the permutation braid for the graded swaps, which also holds for their negatives. Scalar normalizers match. These are the defining relations of adjacent interchanges in the symmetric group.

Let $X_1<\dots<X_m$ be initial positions and $Y_1<\dots<Y_m$ the **sorted** final positions after unit time. For gate product $U$ write
$$
   M_{ij}=\chi_0^{-1}\omega(s_j U s_i U^\dagger),\qquad
   C_{lr}=\sum_{i\le l,\ j\le r} M_{ij}
          =\chi_0^{-1}\omega(S_r U S_l U^\dagger),\quad
   S_l=\sum_{i\le l}s_i .                                         \tag{F2}
$$
The first index is the initial slot. Conditioning the mark on $+$ and subtracting the response for $-$ gives exactly $M_{ij}$ since $\rho s/\chi_0=\operatorname{diag}(1,-1,0)$. The row and column sums of $M$ are one by spin conservation. Write $\delta$ for the difference of any such quantity from its value at $\alpha=1$.

Fix the initial cut after $l$ and the final cut after $r$. Let $L$ be the number going from the initial left block to the final right block and $R$ the number going from right to left. Reorder within each initial block so that the $L$ and $R$ lines which change sides sit next to the cut. Interchange these two groups by crossing every one of the $L$ with every one of the $R$. Finally permute within the two final blocks to obtain the desired order. This word gives the same gate product up to phase. The initial and final internal permutations drop out of (F2) since they preserve the corresponding block spin and the state. Lines that stay on the left contribute one each to $C_{lr}$ and decouple. Consequently only the $L$ by $R$ crossing rectangle can contribute to $\delta C_{lr}$.

If either number is zero there is no correction. If one number is one, its single line sweeps through fresh partners in succession. The transfer of a single spin in such a sweep is independent of the mixture. Indeed for a two-slot crossing let
$$
             D_0=\operatorname{diag}(p_0,p_0,-q).
$$
The partial expectation of $G$ over either slot equals $D_0$ on the other slot. The partial expectation of the commutator $[G,s_i]$ on either remaining slot is zero, since $D_0$ commutes with $s$ and the one-slot density commutes with $s$. Thus single-spin coefficients transfer by the probabilities $a_{ij}^2,b_{ij}^2$ at that step. Tracing out each departing partner gives the assertion by induction, since it never returns. When the initial left block is the larger group, subtract the initial singleton from the total spin on the rectangle. We conclude that $\delta C_{lr}=0$ if $\min(L,R)\le1$. This proves, in particular, mixture independence of the **whole** response matrix for any sample of at most three lines, by differencing the cumulative entries.

## 2. The two-by-two crossing

With four lines the only possible nonzero $\delta C_{lr}$ is for $l=r=2$, with both left lines going to the right and both right lines going to the left. Number the initial momenta in order. One may use the four crossings of momentum pairs
$$
                    23,\quad 13,\quad 24,\quad 14
$$
on slot pairs $23,12,34,23$, followed by internal permutations inside the final blocks. Put $Q=i[G_{23},s_2]$, so $Q$ has zero partial expectation over either of the slots $2,3$ and $\omega(Q^2)=2\chi_0$. The first gate sends $S_2$ to
$$
                   s_1+a_{23}^2s_2+b_{23}^2s_3+c_{23}Q .
$$
Propagating the final measurement $S_2$ backwards through the last gate gives $s_1+a_{14}^2s_2+b_{14}^2s_3-c_{14}Q$. The middle unitary $W$ consists of independent gates on $12$ and $34$. In the pairing of these expressions all single-to-single terms are mixture independent by the preceding paragraph. The cross terms between $Q$ and singles vanish because $Q$ has zero partial expectation on each side of the partition $12\,|\,34$, preserved by $W$. Only $-c_{23}c_{14}\omega(QWQW^\dagger)/\chi_0$ needs comparison.

Take partial expectation over slots $1,4$ in $WQW^\dagger$. Since $Q$ is a sum of products of off-diagonal matrix units on the two sites, the double-sided swap term of either gate has zero partial expectation. Indeed conjugating by a graded swap moves an off-diagonal element to the traced-out slot, possibly with a diagonal sign on the remaining slot. The two effective actions on $Q$ are thus
$$
    (a_{13}^2 I+c_{13} i[D_2,\cdot])\,
    (a_{24}^2 I+c_{24} i[D_3,\cdot]),\qquad D_j=(D_0)_j .
$$
The commutator linear terms have zero pairing with $Q$ by cyclicity and commutation with the product density. Since $[D_2+D_3,Q]=0$, the mixed term contributes $c_{13}c_{24}\|[D_2,Q]\|_{2,\omega}^2$. In the color basis $Q$ interchanges two labels with amplitude of modulus $|s_a-s_b|$. Only pairs with one even and one odd label contribute to $[D_2,Q]$, giving
$$
      \|[D_2,Q]\|_{2,\omega}^2
         =\sum_{a,b}\rho_a\rho_b(s_a-s_b)^2((D_0)_a-(D_0)_b)^2
         =2\chi_0 q(p_0+q)^2.
$$
The remaining term $2a_{13}^2a_{24}^2$ after normalization is common to both mixtures. This proves
$$
       \delta C_{22}=-2q(p_0+q)^2
                          \prod_{i=1,2;\ j=3,4} c_{ij}.            \tag{F3}
$$

## 3. The square and its sign

Since $\delta M$ has zero row and column sums, summation by parts twice gives
$$
 \sum_{i,j}\delta M_{ij}(Y_j-X_i)^2
      =-2\sum_{l,r=1}^{m-1}
           (X_{l+1}-X_l)(Y_{r+1}-Y_r)\delta C_{lr}.                \tag{F4}
$$
The sum over $i$ on the left is precisely the sum over all possible initial slots for the mark with coordinates translated to that mark. To see how it enters the Poisson series at order $\lambda^3$, sort the other three points. This removes $1/3!$. For each choice of the marked slot the remaining Lebesgue measure becomes the product of the three initial gap differentials, with unit Jacobian. All full block crossings have $X_4-X_1<4$, since the outermost initial lines must cross and the speed is bounded by two. Thus a common initial interval extending more than four from the mark includes the whole contribution for every placement of that mark. All lower-order differences vanish, so the exponential prefactor in the Poisson series contributes only its constant term.

Use $X_1=0$ as the translation convention in the gap integral. For full block crossing, (F3)–(F4) give a factor $4q(p_0+q)^2\prod c_{ij}$ times the two central gap lengths. Write these lengths as integrals over cuts $z\in(X_2,X_3)$ and $z'\in(Y_2,Y_3)$. Set $\xi=z'-z$, $u_i=X_i-z$. The three gap differentials times $dz\,dz'$ become $du_1\cdots du_4\,d\xi$ with unit absolute Jacobian. At fixed $\xi$ the initial and final cut conditions, including the exchange of both blocks, say exactly
$$
  \xi-v_i<u_i<0\quad(i=1,2),\qquad
  0<u_j<\xi-v_j\quad(j=3,4),\qquad u_1<u_2,\quad u_3<u_4.
$$
After integration in the independent momenta we can drop the last two ordering conditions for the factor $1/(2!2!)$ by symmetry of the integrand within each block. This cancels the factor four. Integrating the positions gives a positive part of a velocity difference on each line. Write $d\mu_i=dk_i/(2\pi)$ on the momentum circle. The remaining integral factors as
$$
   \boxed{\displaystyle
    \mathcal I=\int_{-2}^{2}d\xi\int d\mu_1\,d\mu_2\,
     (v_1-\xi)_+(v_2-\xi)_+
      \left[\int d\mu_3\,(\xi-v_3)_+c_{13}c_{23}\right]^2 .}       \tag{F5}
$$
It is finite since $|c_{ij}|\le1/2$. For $\xi$ in the interior choose $k_1=k_2$ away from the pole with $v_1>\xi$. The inner integral is strictly positive there since it integrates $(\xi-v_3)_+c_{13}^2$. By continuity in a neighborhood of these momenta, justified by dominated convergence, (F5) is strictly positive. This proves (F1), including its sign. The same argument applies at $\alpha=0$ by continuity of the finite-sample conditioned experiment and the count tail bound in (K1).

## 4. A rectangle formula at arbitrary intensity

For any $\xi\in[-2,2]$ sample two independent finite Poisson sets of momenta with intensities
$$
       \lambda(v(k)-\xi)_+\,d\mu(k),\qquad
       \lambda(\xi-v(k))_+\,d\mu(k),
        \qquad d\mu(k)=dk/(2\pi).
$$
Let $L,R$ be their sizes respectively, and let the first group cross the second, keeping the internal order of each group. Write $U_{\rm rec}$ for this rectangle of $LR$ gates and put
$$
 \begin{aligned}
   C_{L,R}^{\rm rec}
     &=\chi_0^{-1}\omega(S_R U_{\rm rec} S_L U_{\rm rec}^\dagger),\\
   T_{L,R}&=L-C_{L,R}^{\rm rec},\\
   N_{L,R}&=\chi_0^{-1}\omega\big[
              (S_L-U_{\rm rec}^\dagger S_R U_{\rm rec})^2\big]
            =2T_{L,R}+R-L .
 \end{aligned}                                                     \tag{F6}
$$
The order within each input group is immaterial by Section 1. Empty groups are allowed, with $S_0=0$. For $\lambda>0$ the entire integrated profile is given by
$$
   \lambda\,\mathcal F_{\lambda,\alpha}((y-\xi)_+)
           =\mathbb E_\xi T_{L,R},\qquad
   \lambda\,\mathcal F_{\lambda,\alpha}(|y-\xi|)
           =\mathbb E_\xi N_{L,R}.                                \tag{F7}
$$
In particular
$$
     m_\alpha(\lambda)=\frac4\lambda\int_0^2\mathbb E_\xi T_{L,R}\,d\xi
        =\frac2\lambda\int_0^2\big(\mathbb E_\xi N_{L,R}
                                                -\lambda\xi\big)\,d\xi.
                                                                    \tag{F8}
$$
These formulas use no positivity assumption on the signed response.

Indeed take a Poisson gas of initial positions on a large interval around zero and restrict attention to the spin overlap from all initial points left of zero to all final positions to the right of $\xi$. The response matrix elements vanish when the initial and final points are at distance greater than two, by the speed bound. Thus a fixed sufficiently large interval contains all relevant causal cones. By the two-cut reduction, only the changing groups remain in the overlap. Under the Poisson law, projection of the two disjoint changing groups onto momentum gives exactly the two independent laws above, since for each momentum the initial position ranges over an interval of the indicated length. On the rectangle, subtracting the left-to-left overlap from the initial left count gives $T_{L,R}$ by conservation. On the other hand the expected sum over initial points is the intensity times the integral over inserted points $x<0$ with independent momentum. This insertion identity follows by shifting the Poisson count by one and choosing a point among the independent uniform positions. By translation, an endpoint at displacement $y$ contributes precisely for $\xi-y<x<0$, an interval of length $(y-\xi)_+$. This proves the first identity of (F7). All integrals can be interchanged by finite speed and finite count moments. Reflection of positions with momenta negated reverses the slot order, leaves the gate unchanged since $h_{ij}$ is preserved on the reversed pair, and preserves spin and the state. Thus the profile is even. Using its mass one and $\mathbb E_\xi(R-L)=\lambda\xi$ gives the second identity. Integrating the first over $\xi\in[0,2]$ gives (F8). The formulas have the same continuous interpretation at $\alpha=0$ as (F1).

The square in (F6) gives a positive expression for the absolute-value test. For example the insertion sum restricted to rectangles with at most $m$ changing lines is a lower bound for that test for every $m$. At fixed $m$ its contribution for large $\lambda$ is exponentially small, uniformly in $\xi$, since $L+R$ has mean $\lambda\int|v-\xi|\,d\mu\ge\lambda\int|v|\,d\mu>0$ and $N_{L,R}\le 2(L+R)$. Also (F8) contains the deterministic subtraction $\lambda\xi$. These observations explain why retaining only a bounded number of changing lines in a Poisson expansion cannot by itself establish a power lower bound for $m_\alpha(\lambda)$ at high intensity.
