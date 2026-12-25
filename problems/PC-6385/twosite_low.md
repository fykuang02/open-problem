# Low-frequency extension of the two-site bound

Retain the notation and class of [the two-site estimate](twosite.md). For every fixed detuning one has the additional ceiling
$$
 \sup_{\rm two\ sites}\mathcal R_s(Q)
 \le \frac{Cs^2}{1+Cs^2},\qquad
 C=q\left(\frac{1+(1+1/q)^2}{2q^3}+
              \frac{2+\delta^2}{2q^4}\right).
$$
Thus the restricted variational value is $O(s^2)$ uniformly in the separation of the two sites. In particular, any larger asymptotic order for the full response would require trial operators beyond this class. This result by itself does not establish such a larger order. One may always take the smaller of this ceiling and the one in the main two-site estimate.

## Proof

Write $z_2=z$ and let $z_3$ be the difference of the two conditional means of $Y$ at $\eta_3=1$ and $\eta_3=0$, both at $\eta_2=0$. Put $X=\eta_3-q^2(1-\eta_2)$. Then $\mathbb E[X\mid\eta_2]=0$ and $\mathbb E X^2=q^4$. The additional component of $\mathbb E[Y\mid\eta_2,\eta_3]$ beyond its conditional mean given $\eta_2$ is $z_3 X$.

The analogous increments of $D_2$ and $D_3$ are $-X$ and $-X/q$. Indeed, $D_2=1-2\eta_2-\eta_3$, and the conditional mean of $D_3$ given the two occupations is $q(1-\eta_2-\eta_3)-\eta_3=-X/q$. More distant $D_d$ have zero conditional mean by the same flip pairing. Consequently the single-removal terms in $\|[H,Q]\|^2/(2\rho)$ contribute at least
$$
 2q^3 A^2+2q^4 B'^2,\qquad
 A=w_1+w_2/q-\delta z_2,\quad
 B'=w_2+w_3/q-\delta z_3 .
$$

Beyond the previous $2q^3w_2^2$ contribution consider replacing $\{0,2\}$ or $\{0,4\}$ by $\{3\}$ with legal final configuration. For the first case site 4 must be empty, so the probability given the origin is $q^3$. For the second case it is $q^4$. In each case the only uncanceled path is removing the other particle before moving $0\to3$. Summing and including reflections and reversals adds $2(q^3+q^4)w_3^2=2q^2w_3^2$.

Finally consider the matrix element of $[V,L]$ moving the particle from 0 to 1. The sole intermediate configuration removes 0. The contribution is $\ell_0$ before plus $\ell_1$ after the hop. Given that the hop is allowed (probability $q$ conditional on the origin), the environments to the left of 0 and to the right of 1 are independent with the same one-sided law as before. Hence the matrix element is the difference of independent copies of $\sum_{d\ge2}(v_d+v_{d+1})\eta_d$. The conditional slope at site 2 for the shifted weights $v_{d+1}$ equals $z_3$, since conditional on $\eta_2=0$ the process starting at 3 is a fresh copy of the process starting at 2. Thus the contribution of both orientations to the normalized squared force is at least $2q^4(z_2+z_3)^2$. These transitions preserve number and have no contribution from $[V,K]$ or $\delta[N,L]$.

Weighted Cauchy–Schwarz on the five disjoint costs and the identity
$$
 w_1=A+B'+\delta(z_2+z_3)-(1+1/q)w_2-w_3/q
$$
gives $\|[H,Q]\|^2/(2\rho)\ge q w_1^2/C$. Using also $\|Q\|^2/(2\rho)\ge q w_1^2$ proves the claim.
