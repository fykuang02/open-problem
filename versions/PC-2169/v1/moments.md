# Polynomial dependence of every frequency moment on ring size

This proof concerns the periodic inverse-square chain. It uses a rational deformation to control poles before taking sums over the sites. Write $\mathrm i^2=-1$ and use the spins, $W_{ij},g_{ij},p_i,G,\partial$ of [the trace identity](law.md). For an integer $d$ put
$$
 S_d^a=\sum_j z_j^d S_j^a,\qquad
 Q^a=\sum_i p_i S_i^a+\mathrm i\sum_{i<j}W_{ij} C_{ij}^a,\qquad
 \mathcal D=\partial+\tfrac12\operatorname{ad}_G ,
 \quad \operatorname{ad}_G X=[G,X].
$$
The subscripts on the left of the first definition indicate modes. Site operators on the right carry their site indices. The components include $S^\pm=S^1\pm\mathrm i S^2$. At $z_j=e^{-2\pi\mathrm i j/N}$ the physical Hamiltonian is $H_N=-J(\pi/N)^2G$ and the wave number of $S_m^+$ is $2\pi m/N$ with the negative Fourier sign. For $n\ge0$ and $1\le m<N$, define
$$
 M_n(N,m)=\frac2N\tau_N\!\left(S_{-m}^-
                 (-\operatorname{ad}_G)^n S_m^+\right)
       \quad\text{at these roots of unity}.
 \tag{M1}
$$
Here $\tau_N$ is the full normalized trace, so $M_0=1$. These are the moments of the probability measure for the normalized spin correlation $4C_N(2\pi m/N,t)$ of [the finite-ring calculation](longest.md), in frequency units $J(\pi/N)^2$. This follows by spin isotropy and the normalization of $S_m^+$. For each fixed positive integer $m$, **$M_n(N,m)$ agrees on every integer $N>m$ with a polynomial in $N$ of degree at most $n$**.

## 1. A derivation on the modes

In this section the $z_j$ are arbitrary distinct nonzero parameters. By rotation of (L3) one has $\mathcal D Q^a=0$, and $\mathcal D S_0^a=0$ as well. For $m\ge1$,
$$
 \mathcal D S_m^+
  =m[Q^3,S_m^+]+m S_m^3 S_0^+
    +2\sum_{a=1}^{m-1}(m-a)S_{m-a}^3 S_a^+
    -\frac{m^2}{2}S_m^+ .
 \tag{M2}
$$
Indeed the derivative $\partial S_m^+=m\sum_j p_j z_j^m S_j^+$ equals the contribution to $m[Q^3,S_m^+]$ of the one-site terms of $Q^3$. For $i\ne j$ the coefficient of $S_i^3S_j^+$ in the difference on the left after subtracting the commutator is, with $x=z_i,y=z_j$,
$$
 \tfrac12g_{ij}(y^m-x^m)+mW_{ij}x^m
 =m x^m+2\sum_{a=1}^{m-1}(m-a)x^{m-a}y^a .
$$
This follows by multiplying by $(x-y)^2$ and collecting powers. Extending the two mode products to all pairs adds the diagonal $m^2 S_m^+/2$ since $S_i^3 S_i^+=S_i^+/2$. This proves (M2). Its spin rotations suffice for all other components since the rotated raising operators span the complexified three-dimensional spin space.

It follows by the product rule that $(-2\mathcal D)^n S_m^+$ is a linear combination of words in $Q^a$ and nonnegative modes $S_d^a$, with total mode index exactly $m$. At the roots of unity all $p_j$ vanish. The derivative $\partial$ therefore evaluates to zero on any rational expression regular there. Applying this at every step gives the identity
$$
 \big[(-2\mathcal D)^n S_m^+\big]_{\rm roots}
       =\big[(-\operatorname{ad}_G)^n S_m^+\big]_{\rm roots}.
 \tag{M3}
$$
The derivative in (M2) must be retained before specialization.

## 2. Removing poles in the trace

For a nonempty finite set $R$ of labels let every sum and normalized trace be restricted to those labels, with independent variables $(z_j)_{j\in R}$. Define
$$
 F_{n,m,R}(z_R)=
     \tau_R\big(S_{-m}^-(-2\mathcal D)^n S_m^+\big),
     \qquad F_{n,m,\varnothing}=0 .
 \tag{M4}
$$
This function is a symmetric Laurent polynomial. Each monomial $z^\alpha$ in it satisfies
$$
               \sum_j\alpha_j=0,\qquad
               \sum_{\alpha_j>0}\alpha_j\le m .
 \tag{M5}
$$

To prove this, by (M2) it is enough to consider traces of words with one $S_{-m}^-$, nonnegative modes of total index $m$ and any number of $Q^a$. Symmetry follows by relabelling spins and parameters simultaneously, and homogeneity gives the first part of (M5). Besides the coordinate hyperplanes, the only possible poles are collisions $z_i=z_j$. Fix one such pair and work near a generic point of this hyperplane. Write $P=P_{ij}$ for its swap and $\Pi_\pm=(1\pm P)/2$. The pair contribution to $Q^a$ is
$$
 W_{ij}\left(\tfrac12(S_i^a-S_j^a)+\mathrm i C_{ij}^a\right)
         =W_{ij}(S_i^a-S_j^a)\Pi_- .
$$
Indeed $[P,S_i^a]=2\mathrm i C_{ij}^a=-(S_i^a-S_j^a)P$. This contribution has only the block from the antisymmetric to the symmetric subspace because $S_i^a-S_j^a$ reverses swap parity. It has at most a simple pole. Once it is removed, the remaining part of each $Q^a$ is regular and commutes with $P$ at coincidence. The same regularity and commutation hold for every mode. In particular all their regular off-diagonal blocks vanish to first order or higher in $\delta=z_i-z_j$.

Conjugate every matrix in the word by $B=\delta\Pi_++\Pi_-$, replacing $A$ by $BAB^{-1}$. The singular block gains a factor $\delta$, and the reverse block is divisible by $\delta$ before conjugation. Thus the new matrices are regular, and the trace is unchanged away from the hyperplane. This removes the possible pole along each irreducible diagonal factor, proving Laurent polynomiality.

Finally scale the parameters in an arbitrary subset by a common real factor $t\to\infty$, keeping the rest fixed and starting at generic values. Every $W_{ij}$ remains bounded, the negative mode stays bounded and each nonnegative mode grows at most as $t^d$. Thus the trace grows at most as $t^m$. For a Laurent polynomial this bounds the sum of exponents on each subset by $m$, proving the other part of (M5).

## 3. Number of site labels

Define the exact-support contribution for each $r\ge1$ by
$$
 f_{n,m,r}(z_1,\ldots,z_r)=
       \sum_{R\subseteq [r]}(-1)^{r-|R|} F_{n,m,R}(z_R),
         \qquad [r]=\{1,\ldots,r\}.
 \tag{M6}
$$
It inherits symmetry and (M5). Moreover $f_{n,m,r}=0$ for $r>n+1$.

For this last assertion expand (M4) using the **original** derivation $\mathcal D$. Count all labels ever introduced in a summand, even those absent from the final Pauli word. Starting at one site, applying $\partial$ to the scalar coefficient can introduce at most one more site via a summand of $p_i$. Indeed the differentiated variable must already occur. A nonzero bond commutator in $\operatorname{ad}_G$ must meet the occupied sites and therefore introduces at most one new label as well. After $n$ steps at most $n+1$ labels have appeared. The final $S_{-m}^-$ cannot add a label to any nonzero trace, since a new label would have one traceless spin and no other factor there. The normalized trace removes all dependence on unused sites. Every resulting summand on a given set of labels therefore occurs identically in every larger set. Inclusion-exclusion in (M6) retains only those using all $r$ labels. This proves the assertion.

## 4. Summation at the roots

Let $\Pi_r$ be the partitions of $[r]$. For $\pi\in\Pi_r$ let $\operatorname{CT}_\pi f$ be the constant term in the independent variables $Z_B$ after setting $z_i=Z_B$ for $i\in B\in\pi$ in the Laurent polynomial $f$. Then
$$
 \boxed{\displaystyle
 M_n(N,m)=\frac2N
  \sum_{r=1}^{n+1}\frac1{r!}
  \sum_{\pi\in\Pi_r}
       N^{|\pi|}
       \left[\prod_{B\in\pi}(-1)^{|B|-1}(|B|-1)!\right]
       \operatorname{CT}_\pi f_{n,m,r} .}
 \tag{M7}
$$
Indeed (M6) inverts by summing over all nonempty subsets. By symmetry, summing over $r$-element subsets is the same as summing over ordered injections from $[r]$ and dividing by $r!$. Expand the requirement of distinct labels by inclusion-exclusion on partitions. The coefficient in brackets counts permutations with the given cycle partition, weighted by their signs. For any assignment the sum of such signs over permutations preserving it is zero if any two labels coincide and one otherwise. This proves the expansion, also for $r>N$ when the injection sum vanishes.

For each block $B$ and each monomial of $f_{n,m,r}$, the exponent of $Z_B$ lies between $-m$ and $m$ by (M5). Summing over all $N$th roots therefore gives $N$ precisely at exponent zero and zero otherwise, since $N>m$. This gives (M7) via (M3). Finally $1\le|\pi|\le r\le n+1$ proves the claimed degree bound after division by $N$.
