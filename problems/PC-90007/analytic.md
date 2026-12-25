# A complex-parameter estimate with a scalar record phase

Use $n,j,u,t,V$ and the auxiliary memory process of [the correction lemma](corrector.md) in dimensionless time. Use $d\mu(b)$ for the probability law of all Poisson schedules, including the auxiliary resets, times counting measure on the outcome strings. Born weights are provided by squared vector norms. For any operator family $X_b$ let $\|X\|_{\rm rec}=\|\int X_b^\dagger X_b\,d\mu\|_{\rm op}^{1/2}$. For complex $z=x+iy$ let $K_z(b;t)$ be the product of the unitary factors continued as $\exp[-i(H_0+zV)\Delta t]$ and the original projections. Set
$$
 W_z(b;t)=\exp\left(iz\int_0^t\phi(m_s)\,ds\right)K_z(b;t).
$$
These are entire matrix functions for every finite schedule. On the real line all physical conditional states and likelihoods are unchanged. The memory path is prescribed by the record and auxiliary coins, so the scalar in the exponential is independent of $z$ and real before multiplication by $iz$. Its absolute integral is bounded by $Cnt$ by the construction in (P6).

**Proposition.** For some $r_0>0$, every $|z|\le r_0$ satisfies
$$
 \int W_z^\dagger W_z\,d\mu
 \ \le\ \exp\{C n(|y|+|z|^2 t)\}I. \tag{H1}
$$
In particular this is a bound on all inputs, including those entangled with a reference. The linear term in the exponent is a boundary cost, independent of time.

## 1. Local exponentials

In the construction of $A$ every summand can be kept as a single even monomial times a bounded function of at most two memory variables, with total number of involved sites bounded by a numerical constant $b_0$. In fact the degree-four part uses at most four sites, the single-memory part at most three and the memory pairs at most two. The proof of (P2) bounds the sum of the individual norms at any fixed site, even before grouping by interval. Use such a decomposition $A=\sum_\nu A_\nu$, with support sets $I_\nu$ counted by involved sites, not by the distance between them. Let
$$
 M=\sup_k\sum_{\nu:k\in I_\nu}\sup_m\|A_\nu(m)\|<\infty.
$$
A scalar summand independent of memory may be dropped throughout.

Consider a local even operator $X$ on at most two sites. For one permitted update at $k$ put $A'=A(m')$, $A=A(m)$ and ${\cal B}(X)=A'X-XA$. We can also take $A'=A$. Since
$$
 {\cal B}(X)=[A,X]+(A'-A)X ,
$$
only summands intersecting the current support or containing $k$ can act. After $l$ iterations each term has support size at most $2+b_0 l$. The next application increases the sum of norms by a factor at most $2M(3+b_0 l)$. Consequently
$$
 \|{\cal B}^l(X)\|\le C_0^l l!\,\|X\|
$$
with constants independent of volume, memory and the chosen update. This uses commutation for disjoint even fermionic operators and is valid across the seam. Hence
$$
 e^{-yA'}X e^{yA}=X-y(A'X-XA)+O(y^2\|X\|)
 \tag{H2}
$$
uniformly for sufficiently small $|y|$. This local estimate avoids paying an extensive cost at each event.

## 2. The weighted squared norm

Take $B(m)=e^{-2y A(m)}$, evaluated at the current memory. Infinitesimal evolution of the integrated quantity $W_z^\dagger B W_z$ inserts the operator
$$
 {\cal R}={\cal G}_0 B+ix[V,B]+y\{V-\phi I,B\}.
$$
Indeed the continuous ket drift is $-i(H_0+xV-x\phi I)+y(V-\phi I)$ and jumps are precisely the projectors and resets in the definition of ${\cal G}_0$. We claim
$$
 e^{yA}{\cal R}e^{yA}
     =-2y\,{\cal G}_0 A+2y(V-\phi I)+O\big(n(y^2+|xy|)\big)
 \tag{H3}
$$
in operator norm at each memory.

For each Hamiltonian bond $h$ use (H2) for the difference $i(e^{yA}h e^{-yA}-e^{-yA}h e^{yA})$. Its linear term is $-2y i[h,A]$. Applied to the interaction commutator this gives the $O(n|xy|)$ bound. In the anticommutator the two conjugations add, giving twice the bond up to $O(y^2)$. The scalar contribution is exact.

For a jump write $P$ for the projection or reset identity. Its positive term after conjugation is $D^\dagger D$, $D=e^{-yA'}P e^{yA}$. By (H2) the linear part of this square is
$$
 -y(2P A' P - A P^2-P^2 A).
$$
Summing over the outcomes at a site gives $-2y$ times the corresponding jump generator on $A$. The constant cancels the exit term. The reset calculation is identical, with its fixed rate multiplier. Thus all remainders sum to the claimed bound. No comparison between the spectra of two noncommuting exponentials is being assumed.

By (P1) the first two terms in (H3) cancel. Congruence gives ${\cal R}\le Cn|z|^2 B$ in positive order. The differential inequality on the averaged quadratic form for any input vector, followed by Gronwall, gives
$$
 \int W_z^\dagger B(m_t)W_z\,d\mu\le
 e^{Cn|z|^2t}B(m_0).
$$
For fixed finite volume and bounded time, all norms before taking expectations admit crude bounds exponential in $n t$ times a constant to the number of jumps. The Poisson count has all exponential moments. Thus the differential calculation, including outcome sums, is legitimate. Applying $e^{-Cn|y|}I\le B\le e^{Cn|y|}I$ only at the two endpoints proves (H1).

## 3. Coefficient bound

For the Taylor expansion $W_z=\sum_{m\ge0}z^m W^{[m]}$ at zero and $0<R\le r_0$, Hilbert-space Cauchy integration on the radius-$R$ circle and (H1) imply
$$
 \|W^{[m]}\|_{\rm rec}\le R^{-m}
       \exp(Cn(R+R^2t)). \tag{H4}
$$
Apply the formula to each fixed input vector and take the supremum. At $R=2|u|$ the tail after degree $p$ is therefore at most $2^{-p}\exp(C'n(|u|+u^2t))$ in record norm. The estimate permits truncation at order proportional to $|u|n$ for times of order $1/|u|$, even though the raw norm of the time-integrated perturbation can be extensive.

## 4. Removing the boundary cost exactly

Use the further entire family
$$
 \widehat W_z=e^{iz A(m_t)}W_z\,e^{-iz A(m_0)} .
$$
On the real axis these extra unitaries do not change the singular values at any record. For an arbitrary input the initial unitary is deterministic and may be applied to the input before using the instrument. The final unitary can depend on the record without affecting conditional output entropies.

For complex $z$ the squared left multiplier is precisely $B(m_t)$. Conjugating the weighted bound before the endpoint estimate in Section 2 by the right multiplier cancels $B(m_0)$ exactly, so
$$
 \int\widehat W_z^\dagger\widehat W_z\,d\mu
       \le \exp(Cn|z|^2t)I,\qquad |z|\le r_0 . \tag{H5}
$$
The two extra factors have combined operator norm cost at most $\exp(Cn|\operatorname{Im}z|)$ in a direct estimate. The same Cauchy argument as in (H4) gives
$$
 \|\widehat W_u-K_0\|_{\rm rec}
 \le \frac{|u|}{R-|u|}\exp(Cn R^2 t)
 \quad\text{for}\quad |u|<R\le r_0 . \tag{H6}
$$
This comparison uses the full complex disk. Real-axis stationarity of the unobserved state alone does not give (H5).
