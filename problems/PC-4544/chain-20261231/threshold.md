# The endpoint of the three-site law and its extreme-value window

This extends the [three-site calculation](README.md) in the same interacting spin-half chain. Time, disorder, losses, the five-site event and the endpoint margin are unchanged. Write $N_h(T)$ for the number of such starts and $H(x,y)=\min_j R_j(x,y)$.

## Results

1. The marked Poisson limit for $L/W^2\to\ell\in(0,\infty)$ holds for **every fixed $h>0$**, now allowing zero intensity. Its intensity per unit scaled length is $\lambda_h=|\{H>h\}|/4$. It is positive precisely for $0<h<h_*$, where
   $$
       0.508064929521<h_*<0.508064929522 .
   $$
   In particular the optimum occurs off zero detuning. There are two maximizing detuning pairs, $(d_*/2,d_*/2)$ and its negative, with $0.14715447537913<d_*<0.14715447537914$.
2. At the upper endpoint the intensity vanishes quadratically,
   $$
       \lambda_{h_*-\epsilon}=K\epsilon^2+o(\epsilon^2),\qquad
       39688.95997<K<39688.95998.
   $$
3. This is also a **joint** limit. Fix $0<\alpha<1/20$ and $z>0$. For $L/W^{2+2\alpha}\to\ell\in(0,\infty)$,
   $$
     N_{h_*-zW^{-\alpha}}(T)\ \Longrightarrow\
     {\rm Poisson}(\ell K z^2).
   $$
   With probability tending to one the counted set is the same throughout $W^{1/8}\le T\le\exp[(\log W)^2/10000]$. The probability of at least one such triple tends to $1-e^{-\ell Kz^2}$.

The numerical constants here refer to a particular spin-memory observable. The threshold $h_*$ is a loss threshold in a strong-disorder limit. It has no interpretation here as a critical disorder strength.

## 1. Small positive thresholds

The original proof discarded a single four-spin flip by the fraction of initial strings on which it acts. This argument fails at small $h$. We replace it by a bound on the volume of its resonant detunings. Use $m,r,B$ and the word norm of §§2–4 of the main calculation. For this section $L=O(W^2)$. Gaps are absolute field differences for nonzero charge-preserving vectors with entries $0,\pm1$ in $B$, counting opposite vectors only once. Distinct such vectors are linearly independent in pairs. Write $u=W^{0.08}$. We may exclude blocks with three independent gaps below $W^{1/5}$ by the original union bound.

### Zero or one gap below $u$

If there is no such gap, eliminate all interior flips to order $2m$ with denominator bound $u$. In the one-gap case call its vector $v$ and retain only flips of type $\pm v$. Let $G$ be the second gap capped at $W$. Use dyadic lower endpoints $g=2^k u$ with $g\le G<2g$. The same estimate works in the original block. Degree $2m$ words have span at most $2m+1$ and boundary terms cannot reach the center. For $R=g/(C_0(2m)^2)$ the tail times the largest admissible time is smaller than every inverse power since $2(0.08)/1200>1/10000$. End rotations have norm error $O(m^2/g)$. At most one interval of length $2m+1$ is needed for the retained interior flip support. It leaves at least one of the three original radial bands empty. The width of such a band also prevents a term from bridging it. Freeze its bits as before. Without an interior flip, or if the flip misses any one of the three required sites, that site has vanishing loss.

Thus the only concern is a vector $v$ covering all three. Charge conservation forces support size at least four. Consequently no degree-one or degree-two term can implement it. In each accessible two-state sector the off-diagonal entry has modulus at most $P/g^2$, where $P$ denotes factors polynomial in $1+\log W$. This follows by starting the weighted tail at degree three. The diagonal difference is
$$
 v\cdot b+\kappa+\Delta(b)
$$
up to orientation, with $\kappa$ a fixed Ising difference and $|\Delta|\le P/g$. For fixed $h>0$, an order-one transition requires this splitting to be within $C_h P/g^2$ of zero, by commutation with the propagator.

Here is a uniform way to condition on one field even when the allowed domain is disconnected. Fix $j$ with $|v_j|=1$ and fix every other field. At two admissible values $s,s'$ of $b_j$ use the coefficient norm
$$
 \max(|f(s)|,|f(s')|)+g\,|f(s)-f(s')|/|s-s'|.
$$
It is submultiplicative. Every used inverse gap has norm at most $2/g$ by the difference of reciprocals. Use the same formal elimination at both endpoints, retaining exactly $\pm v$ throughout. The field commutator cancels the selected terms algebraically before taking norms. Thus §2 applies with a larger absolute constant and gives $|\Delta(s)-\Delta(s')|\le (P/g^2)|s-s'|$. The possible $s$ for a collision have diameter $O_h(P/g^2)$, including across disconnected components.

If $g<W/2$, a second vector $v'$ has gap at most $2g$. Eliminating column $j$ between $v$ and $v'$ gives a nonzero integral combination of the other fields within $3g$ of zero. This costs $O(g/W)$ independently of $b_j$. For $g\ge W/2$ the same bound is trivial. Counting both vectors, all frozen input bits and the band, the union over starts and dyadic bins costs at most
$$
 C_h\,\frac{L}{W^2}18^{|B|}P\sum_{g\ge u}^{\rm dyadic}g^{-1}=o(1),
 \qquad 24\log(18)/1200<0.08 .
$$
This removes the single-vector obstruction at arbitrarily small fixed positive threshold.

### At least two gaps below $u$

Revert to order $m$ with denominator threshold $W^{1/5}$. In §4 choose the two gap vectors below $u$ and tolerance $\eta=W^{-0.16}$. The same collision count for a target site lacking a bare exchange bond now costs
$$
 C(L/W^2)\,18^{|B|}P\,u\eta=o(1).
$$
Indeed their span is the entire small span, the first field constraint costs $O(u/W)$, and the perturbation $O(m^3W^{-1/5})$ is $o(\eta)$. With every target site covered we have exactly two bare bonds. Their detunings are each at most $2u$, since the two small vectors in the bond basis have entries $0,\pm1$ and the inverse of their nonsingular integer matrix has entries of modulus at most one.

For an actual trimer, the detunings of a counted event are in a compact square depending only on $h$. All allowed nonzero bit changes in the trimer move just one particle, hence any single direction leaves one site fixed. The constant-cutoff argument of §5 works for every $h>0$. It gives the same compactness for $\{H>h\}$.

### Two disjoint pairs at large detuning

This geometry needs an extra estimate because a simultaneous double flip can change four spins. Write $X=\max(|x|,|y|)$ for the two absolute detunings' maximum. If $X$ is large, a change in the more detuned pair cannot have appreciable amplitude by itself. In a fixed pair-charge sector the field energy changes by $X$, while the perturbation is bounded. A counted triple therefore requires, in some sector with both pairs active, a simultaneous change with amplitude bounded below by a positive constant depending on $h$. In particular $||x|-|y||\le C_h$ by the same commutator bound.

Represent the two active pairs by qubits. Up to a scalar the Hamiltonian is
$$
 (x' Z_1+X_1+y' Z_2+X_2)/2+J_*Z_1Z_2+E ,
$$
where $X_i$ here denote Pauli matrices, $|J_*|=1/4$, the shifts $x'-x,y'-y$ belong to finite sets from the two outside Ising bonds, and $\|E\|\le C m^3 W^{-1/5}=o(X^{-2})$ uniformly for $X\le2u$. Rotate each qubit by an angle $O(1/X)$ to diagonalize its one-body term, keeping the sign of its field. The large simultaneous transition remains large in the new basis. The diagonal now consists of two signed splittings $\operatorname{sgn}(x')\sqrt{1+x'^2}$ and $\operatorname{sgn}(y')\sqrt{1+y'^2}$ and a multiple of $Z_1Z_2$. Leave all of $E$ in the remainder. Single-flip couplings are $O(1/X)$ and double-flip couplings $O(1/X^2)$.

In this basis a single-flip element of the propagator is $O(1/X^2)$ at **every** time, since its diagonal energy difference is of order $X$ and the remaining norm is $O(1/X)$. In the double-flip entry of the commutator of the remainder with the propagator, intermediate single flips therefore cost $O(1/X^3)$ and all other terms cost $O(1/X^2)$. The diagonal $Z_1Z_2$ takes equal values on complements. A large transition implies
$$
 |\sqrt{1+x'^2}-\sqrt{1+y'^2}|\le C_h/X^2 .
$$
For each large $|x|$ this permits $y$ in a set of length $O_h(|x|^{-2})$, including all signs and spectator shifts. The probability of any such start with $X>M$ is $O_h(L/(MW^2))$. First take $W\to\infty$ at fixed large $M$, using the compact dominated-convergence argument of §5 for all remaining two-pair events, then take $M\to\infty$. This proves the fixed-threshold extension, including equality with the detuning rule uniformly in time. The factorial moments in §6 apply unchanged.

## 2. The exact maximizing geometry

Use the coordinates $p=x-y,d=x+y$ and reflection symmetries of [the intensity certificate](intensity.md). Below $R_i$ denotes the same loss expressed in these coordinates. The intensity is one half of the area in $p,d\ge0$. At $p=0$, $R_1=R_3$ and $R_2$ is even in $p$.

The proof uses rational interval arithmetic. Run `python -I -B onset.py` with [onset.py](onset.py) and [certify_intensity.py](certify_intensity.py) in the same directory. The [separate height check](threshold.py) brackets the maximum directly. The following are the finite tests in the first program.

* Outside $p+d<20$ the minimum is at most $1/4$ by the large-gap bound. In the remaining positive quadrant take the rectangle $0\le p\le10^{-7}$, $|d-0.14715447538|\le10^{-7}$. Subdivide as in the intensity proof. A box wholly inside the rectangle needs no further testing. Every other retained box is subdivided until its upper bound is below $0.508064929521$. There are 5,686 evaluations and the maximum depth is 30. This excludes the exterior of the rectangle.
* Inside it the derivative bounds are
  $$
   \partial_p R_1<-0.001,\quad -0.13<\partial_d R_1<0,\quad
   \partial_p R_2<0.0001,\quad \partial_d R_2>0.03.
  $$
  These follow by enclosing each polynomial and both derivatives on the full rectangle, applying the quotient rule with positive denominator and summing the shifts. On the axis the signs of $R_1-R_2$ at the two stated rational bounds for $d_*$ are positive and negative respectively. Substitution of the bracket encloses the common height as stated.

There is a unique axis crossing in the rectangle. For $d\ge d_*$ the first loss is strictly below the crossing height except at the crossing. For $d<d_*$, writing $v=d_*-d$, having both losses at least the crossing height would require $0.001p\le0.13v$ and $0.03v\le0.0001p$, impossible. This proves uniqueness in the quadrant. Symmetry gives the two detuning pairs. Continuity then implies the positivity criterion.

### Endpoint area

Set $a=-\partial_p R_1$, $b=-\partial_d R_1$, $c=\partial_d R_2$ at $(0,d_*)$. All are positive. The gradients of $R_1,R_3,R_2$ are respectively $(-a,-b),(a,-b),(0,c)$. The minimum of these linear forms is strictly negative in every unit direction. By compactness and Taylor expansion, a point within $\epsilon$ of the maximum lies at distance $O(\epsilon)$ from a maximizer. In the quadrant put $p=\epsilon u$, $d=d_*+\epsilon v$. The superlevel set in these variables converges off its boundary to
$$
 u\ge0,\qquad v>-1/c,\qquad au+bv<1.
$$
It stays in a fixed bounded set. Its limiting area is $(1+b/c)^2/(2ab)$, giving $K=(1+b/c)^2/(4ab)$ after the quadrant factor. The reported enclosure follows from the same interval evaluation of the derivatives on the root bracket.

## 3. Joint length and threshold limit

Here we use the **original** rank-one exclusion with $h>1/4$ since the moving thresholds are eventually bounded above $1/2$. It confines the two relevant gaps to size $O(r)$ before §4 of the main calculation. With $\eta=W^{-0.16}$ the two global exception bounds are at most
$$
 P W^{2\alpha-0.4+24\log(27)/1200},\qquad
 P W^{2\alpha-0.16+24\log(18)/1200},
$$
which vanish for the claimed range. The constant-cutoff argument confines both geometries to one common compact set.

To exclude two-pair events uniformly, the bare two-active-qubit matrix above has simple spectrum at every finite pair of fields. Group the basis by the product of the two signs. The two diagonal blocks have entries $J_*\pm u$ and $-J_*\pm v$ for real $u,v$, and the crossing block has every entry $1/2$. In each pair switch to its normalized sum and difference. Order these as first difference, first sum, second sum, second difference. This gives a tridiagonal matrix with diagonal $J_*,J_*,-J_*,-J_*$ and subdiagonal $u,1,v$. If $uv\ne0$ it is irreducible. When $u=0\ne v$, the isolated eigenvalue $J_*$ is absent from the remaining irreducible block since the determinant of that block minus $J_*I$ is $2J_*\ne0$. Exchange the blocks when $v=0\ne u$. When both vanish the spectrum is $\pm J_*,\pm\sqrt{1+J_*^2}$. Sectors with a single active pair are simple by their nonzero swap. Compactness gives a uniform gap **within** each sector.

The infinite-time tracial loss at either site of a pair is at most $1/2$. Indeed projection onto the invariant pair sum $Z_i+Z_{i+1}$ alone leaves at least half the squared norm of $Z_i$. Uniform gaps and the endpoint rotation estimates then exclude the pairs at these thresholds. For a trimer the simple tridiagonal blocks likewise have a uniform gap on the compact square. The site loss errors are uniformly
$$
 O(PW^{-1/5}+W^{-1/8})=o(W^{-\alpha}),
$$
using the previous projection and finite-time bounds. The expected number of starts in a detuning ambiguity strip of this width tends to zero, since the difference between the two bounding intensities is $o(W^{-2\alpha})$ by the endpoint area law.

Finally each marked start requires both bond detunings in fixed bounded intervals of total length $O(W^{-\alpha})$ about the two optima. A connected group of $k\ge2$ starts requires at least $k+1$ such bond restrictions. Its total contribution is $O_k(LW^{-(1+\alpha)(k+1)})=o(1)$. The one-start probability is $(Kz^2+o(1))W^{-2-2\alpha}$ by the explicit joint density. As in §6, disjoint groups factor. The factorial moments prove the joint Poisson assertion.
