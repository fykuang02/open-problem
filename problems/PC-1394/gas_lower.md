# Superdiffusive lower bound in the two-color collision gas

We use the unit-intensity stationary gas, the marked response $\nu_t$, the cell Hilbert spaces and the unitary groups in [the gas argument](gas.md). This appendix is for the ungraded two-color spin gas, $\alpha=1$. Write $\|\cdot\|$ for the norm in its zero cell-momentum fiber. Let
$$
   J=J_0^3,\quad I(t)=\int_0^t U_v(0)J\,dv,\qquad
   w(t)=\|I(t)\|,\quad W(t)=\sup_{0\le y\le t}w(y).
$$
By (G16), $w(t)^2=\chi\int x^2\,d\nu_t(x)$ with $\chi=1/4$. Our result is
$$
      W(t)\ge c t^{3/5}\quad(t\ge1),\qquad
      \limsup_{t\to\infty}\frac{\log W(t)}{\log t}
                            \ge\frac{3-\sqrt3}{2}.                 \tag{H1}
$$
It applies equally to $(t^{-1}\int_0^t w(y)^2\,dy)^{1/2}$. In the notation of [(K5)](kinetic.md), $w(t)^2=\chi H_1(t)$. These estimates concern the limiting gas after the dilute limit. They do not require any rate of convergence from the lattice.

## 1. A finite-variance trial vector

For stationary sums over lines or pairs, take the term with the specified anchor in cell zero and then its fiber at zero momentum. Equivalently sum anchors in $[0,M)$ and take the limit of the squared state norm divided by $M$ along integers. This rule follows from (G6) for all centered local densities of finite second moment. It also applies to two such densities in a pairing. Products of spins of different components below are written using $\mathbf C_{ij}=\mathbf S_i\times\mathbf S_j$.

Take a smooth real $\phi$ on $[0,\infty)$ equal to one up to one and zero from two onwards. Define $G(y)=-\phi'(|y|)$ on the whole line. For $R\ge2$, put
$$
 Q_R=\sum_{x_i<x_j}\phi((x_j-x_i)/R)\,C_{ij}^3
                 +\sum_{|u_i|\le R}u_i S_i^3 .                     \tag{H2}
$$
Here $u_i=\tfrac12\cot(k_i/2)$ and the anchor is at $x_i$. At a common time, different unordered spin pairs are orthogonal in the conditional trace, and also orthogonal to all one-line spins. Poisson averaging therefore gives
$$
       \|Q_R\|\le C\sqrt R,\qquad
       \langle J,Q_R\rangle
          =\chi\,\mathbb E[v(k)u(k)\mathbf1_{|u(k)|\le R}]
                     \longrightarrow-\chi.                       \tag{H3}
$$
Indeed there are $O(R)$ pairs per unit length in expectation, the truncated second moment of the rapidity is $O(R)$ and $vu=-(1+\cos k)$.

Introduce the streaming term and a large-rapidity remainder,
$$
 \begin{aligned}
   B_R&=\frac1R\sum_{i\ne j}G((x_j-x_i)/R)\,v_i C_{ij}^3,\\
   H_R(y)&=\sum_{|u_i|>R} u_i\big(S_i^3(y)-S_i^3\big),
 \end{aligned}                                                     \tag{H4}
$$
where the second sum is anchored at the *initial* positions. The two terms of the difference in $H_R$ must stay together. We prove
$$
 \begin{aligned}
  (U_y(0)-1)Q_R&=\int_0^y U_v(0)B_R\,dv-H_R(y),\\
  \|H_R(y)\|&\le C\sqrt{(1+y)/R},\qquad 0\le y\le R .              \tag{H5}
 \end{aligned}
$$
In a finite sample the identity follows directly between crossings by differentiating $\phi$ along straight lines and combining the two orientations in $B_R$. At a crossing the two lines have the same weight to any third line. The sum of these two contributions is invariant under the gate, and the crossing pair itself has weight one. Thus by (G4) the jump of the pair sum cancels the jump of the full rapidity sum. Omitting the large rapidities gives the displayed remainder with a minus sign.

## 2. A second-moment estimate for the large rapidities

First take $L=\lceil1+y\rceil$ and all labels whose initial positions are in an interval of length $L$. For their changes of spin up to time $y$, it suffices to include all initial labels within distance $4y$ of this interval. This follows by tracing the final spins back through their cones. The same restriction works in an open finite sample, possibly with one or both enlarged ends clipped. Condition on the positions of the $m$ labels in this enlargement, and put $K(d)=(1+d^2)^{-1}$. The deterministic two-sweep estimate in the proof of (G5) implies
$$
       \|S_i^3(y)-S_i^3\|_{2,\tau}^2
                   \le C\sum_{j\ne i} K(u_i-u_j).
$$
Let $N_>$ count all $m$ labels in the enlargement with $|u_i|>R$. The squared conditional trace norm of the large-rapidity difference summed over the original interval is at most
$$
       C N_>\sum_{i=1}^m \mathbf1_{|u_i|>R}u_i^2
                            \sum_{j\ne i}K(u_i-u_j).                \tag{H6}
$$
This uses Cauchy-Schwarz over the high labels, enlarging only a nonnegative bound. For each fixed pair $i,j$, conditioning on its two rapidities leaves conditional expectation of $N_>$ at most $2+Cm/R$. Also
$$
     \mathbb E[\mathbf1_{|u_i|>R}u_i^2 K(u_i-u_j)]\le C/R
$$
by the convolution estimate of (G5). Since $m$ is Poisson of mean at most $9L$, averaging (H6) gives $C L^2 R^{-1}(1+L/R)$, at most $C L^2/R$ for $y\le R$. In particular the individual one-cell density in (H4) has finite second moment, by the same argument for a subset of the anchors. Intervals of length $L$ with disjoint enlargements have uncorrelated sums, since each is conditionally centered and depends only on its enlargement. Each interval has at most a fixed number of overlapping neighbors in a partition into such blocks. By summing the variance bound over the blocks, dividing by total length, and using (G6), we obtain the second line of (H5).

To verify the first line in the fiber, apply the finite-sample identity to all initial labels in $[0,M)$. Keep $R,y$ fixed and divide vector errors by $\sqrt M$. In the bulk the final-position sums in (H2) and the integrated streaming term coincide with their full dynamics with the respective observation-time anchors in $[0,M)$. Discrepancies are confined to layers within $C(1+R+y)$ of the ends by bounded speed and the cutoff. For these terms their state norms are bounded independently of $M$ by finite Poisson count moments, bounded velocity, and the rapidity cutoff on the one-line term. For the high-rapidity differences the same boundary estimate follows from (H6) for the full and clipped samples separately. Hence the normalized errors tend to zero. All terms of the asserted identity are represented by finite-radius cell densities, with time integrals taken over bounded intervals. The equivalent norm formula preceding (H2) now proves the identity in the zero fiber.

## 3. The streaming term as a separated product

To avoid currents concentrated at cell boundaries choose a nonnegative smooth compactly supported function $\rho$ of integral one. Put $\eta(x)=\int_0^1\rho(x-a)\,da$. Then $\sum_{b\in\mathbb Z}\eta(x-b)=1$ and $\eta'(x)=\rho(x)-\rho(x-1)$. For $h=\eta,\rho$ define vector-valued local observables
$$
      \mathbf S_b^h=\sum_i h(x_i-b)\mathbf S_i,\qquad
      \mathbf J_b^h=\sum_i h(x_i-b)v_i\mathbf S_i .
$$
Use a time argument for the corresponding Heisenberg field and set $\mathbf I_b^\eta(y)=\int_0^y \mathbf J_b^\eta(v)\,dv$. Along each realization
$$
       \partial_y\mathbf S_b^\eta(y)
                    =\mathbf J_b^\rho(y)-\mathbf J_{b+1}^\rho(y)   \tag{H7}
$$
in integrated form. At crossings the two weights are identical and total spin is preserved. All these fields on bounded time intervals have finite trace moments of every order by finite speed and Poisson moments. Thus integration by parts also holds for their products. In the zero fiber $J_0^{\eta,3}$ represents exactly $J$ by the partition of unity.

Put $a_r=G(r/R)/R$, and define
$$
       B_R'=\sum_{b,n\in\mathbb Z} a_{n-b}
                         (\mathbf J_b^\eta\times\mathbf S_n^\eta)^3 .
$$
We have $\|B_R-B_R'\|\le C R^{-3/2}$. In fact the replacement of the coefficient for each pair is a weighted average over lattice anchors $b,n$ within a bounded distance of the positions of the two lines. By smoothness its difference from the original coefficient is $O(R^{-2})$, and only pairs in a shell of length $O(R)$ can occur. The pair is always of distinct lines for large $R$. Combine opposite orientations before using trace orthogonality of distinct pairs and the pair intensity per unit length. Replacing a line anchor by such boundedly shifted cell anchors is legitimate by the boundary argument of Section 2.

Choose $T=\delta R$ with $\delta>0$ small and $T\ge1$. We claim
$$
                      \left\|\int_0^T U_y(0)B_R'\,dy\right\|
                           \le C_\delta W(T)R^{-1/2}.              \tag{H8}
$$
First, for the fiber $I^\eta(q,y)$ of any component of $\mathbf I_0^\eta(y)$,
$$
      \sup_{0\le y\le T}\|I^\eta(q,y)\|
                     \le C W(T)(1+T|q|),\qquad |q|\le\pi.          \tag{H9}
$$
For integer times the recursion is
$$
      I^\eta(q,m+1)=U_1(q) I^\eta(q,m)+I^\eta(q,1).
$$
The difference $U_1(q)-U_1(0)$ has norm $O(|q|)$ by the finite Laurent representation of (G6). The difference of the two source vectors is also $O(|q|)$ by finite propagation on the first time step. Subtract the recursion at zero and sum the errors, using unitarity and $\|I^\eta(0,y)\|=w(y)$ by rotation invariance. A final fractional step has the same estimates uniformly. This proves (H9), using $W(1)>0$ by strong continuity and $\|J\|^2=\chi\mathbb E v^2>0$.

For any two centered component fields $X,Y$ used here at times up to $T$, and real weights $b_r$ on one sign of the shell $R-2\le |r|\le 2R+2$, one has
$$
 \left\|\sum_{j,r}b_r(\theta_j X)(\theta_{j+r}Y)\right\|^2
    =\int_{-\pi}^\pi\left|\sum_r b_r e^{iqr}\right|^2
        \|\widehat X(q)\|^2\|\widehat Y(-q)\|^2\,\frac{dq}{2\pi}.   \tag{H10}
$$
Indeed the propagation radii $2T+O(1)$ are less than $R/10$ for $\delta$ sufficiently small and $R$ large. When pairing two products, an isolated support has zero mean. The only remaining terms match the two first factors to each other and likewise the second factors, since both offsets have the same sign. Independence gives the product of the two covariances, and (G6) sums them to (H10). The unbounded Poisson counts pose no integrability problem by the finite fourth moments.

For weights $b=a$ and $b_r=a_r-a_{r-1}$, split into the two signs, the integrals of $|\sum b_r e^{iqr}|^2(1+T|q|)^2$ are $O(1/R)$ and $O(1/R^3)$ respectively by Parseval and first differences. Integrate the first factor of $B_R'$ in time and differentiate the spectator using (H7). The endpoint product has factors $\mathbf I^\eta(T),\mathbf S^\eta(T)$ and weights $a$. The integral product has factors $\mathbf I^\eta(y),\mathbf J^\rho(y)$ and weights $a_r-a_{r-1}$. The single-time spectator fiber norms are uniformly bounded by unitarity. Thus (H9) and (H10) give a total norm bound $C W(T)(R^{-1/2}+T R^{-3/2})$. This proves (H8).

## 4. The averaged trial and optimization

Set $A_R=T^{-1}\int_0^T U_y(0)Q_R\,dy$. It belongs to the domain of the skew-adjoint generator $\mathscr D$ of the zero-fiber group, with $\mathscr D A_R=(U_T(0)-1)Q_R/T$. We have, for $\delta$ fixed sufficiently small and $R$ sufficiently large,
$$
  \|A_R\|\le C\sqrt R,\qquad
  |\langle J,A_R\rangle|\ge\chi/2,\qquad
  \|\mathscr D A_R\|\le C\left(\frac{W(R)}{R^{3/2}}+\frac1R\right).
                                                                    \tag{H11}
$$
For the overlap, $\langle J,U_v(0) B_R\rangle=0$ throughout $0\le v\le T$. In fact the two spins in each pair have disjoint backward cones and the initial current can touch at most one. Conditional on the configuration, the other spin is centered in its disjoint trace factors. Equivalently split the pair anchors into unit cells and use their separated cones. The high-rapidity contribution to the overlap is at most $C\sqrt{\delta+1/R}$ by (H5). Now use (H3) and choose $\delta$ before $R$. The norm bound follows from (H3). The generator bound is (H5) and (H8), with the replacement error $O(R^{-3/2})$ and $T=\delta R$.

By integrating $\langle U_y(0)J,U_y(0)A_R\rangle$ over $[0,t]$ by parts on the first factor, (H11) gives
$$
        t\le C W(t)\left(\sqrt R+
                   \frac{tW(R)}{R^{3/2}}+\frac tR\right).          \tag{H12}
$$
With $R=t^{4/5}$, monotonicity yields $1\le C(z+z^2)$ for $z=t^{-3/5}W(t)$ and large $t$. For bounded $t\ge1$ use $W(1)>0$. This proves the first bound of (H1), allowing the final term of (H12) to be absorbed by its predecessor for large $R$. Whenever $W(t)=O(t^\beta)$ with $\beta<1$, taking $R=t^{1/(2-\beta)}$ gives $W(t)\ge c_\beta t^{1-1/(4-2\beta)}$. Letting $\beta$ decrease to the limsup exponent if it is below one gives the second bound of (H1). Finally the time average of $w(y)^2$ is comparable to $W(t)^2$ by the spectral theorem, since its multiplier $2(1-\sin(\lambda t)/(\lambda t))/\lambda^2$ is comparable to $t^2/(1+\lambda^2t^2)$ and dominates up to constants all the sharp-time squared multipliers for $0\le y\le t$.
