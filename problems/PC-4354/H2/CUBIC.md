# A joint cubic bound for 42 active spin orbitals

We sharpen [COMPRESSION.md](COMPRESSION.md) by using local positivity
for both particles and holes together with the compressed fluctuation
norms. All definitions of $G,P,F,r,\Theta,R,T,\delta$ carry over.
We will prove
$$
 8\delta-h(R+T)\le 0.354\,r,\qquad h=1.91741331.                   \tag{1}
$$
By [WICK.md](WICK.md) this implies $E/V>-0.760025$ at $n=7/8$ for
$r\le42$. The hypotheses cover arbitrary active-space states, with
no condition on the shapes or spin content of the active orbitals.

## Local inequalities

Use (2) through (5) of [COMPRESSION.md](COMPRESSION.md), including
$a_i$ for the compressed expected anticommutators and $S_x$ for their
site bounds. Put $y=\operatorname{Tr}P_x$ and $u=\operatorname{Tr}F_x$.
Then $0\le u\le y\le2$ and
$$
 \sum_i a_i\le\sum_x S_x,\qquad S_x\le yu(y-u)/4.
$$
Write $\delta_x=\det G_x-\langle D(c_x)\rangle$. Expanding
$\det G_x$ into its active, inactive and cross terms and using the
compressed formula for $D(c_x)$ gives
$$
 \delta_x=\det F_x-\langle D(l_x)\rangle
 \le \min\{\det F_x,\det(P_x-F_x)\}
 \le \min\{u,y-u\}^2/4.                                           \tag{2}
$$
Indeed for nonsingular $P_x$, the normalized local modes $b$ from (4)
of that proof have occupations $\mu,\nu$. Dividing $\delta_x$ by
$\det P_x$ gives
$$
 \mu\nu-\langle n^b_1n^b_2\rangle
 =(1-\mu)(1-\nu)-\langle(1-n^b_1)(1-n^b_2)\rangle .
$$
Both subtracted expectations are nonnegative. For singular $P_x$,
$\det F_x$ and $D(l_x)$ vanish. No lower bound on $\delta_x$ is used.

Set $B=0.867$, $\lambda=0.405$, $\gamma=1+\lambda/8$. The polynomial
$$
 \phi(y,u)=a(y-u)+b(y-u)^2+cy^3+dy^2u+eyu^2+fu^3,\qquad
 (a,b,c,d,e,f)=10^{-5}(2640,1270,2344,6181,3385,582)
$$
has two properties checked below. Its Hessian is positive semidefinite
at the three vertices $(0,0),(2,0),(2,2)$, and throughout the triangle
$$
 B S_x+\lambda\delta_x\le
 [Byu(y-u)+\lambda\min\{u,y-u\}^2]/4\le\phi(y,u).                  \tag{3}
$$

## Trace inequality for two noncommuting variables

Put $Y=P+\widetilde P$ and $U_0=F+\widetilde F$. They satisfy
$0\le U_0\le Y\le2I$, and their on-site blocks are $yI_2,uI_2$.
For evaluation on operators, replace each monomial of $\phi$ by the
average of all words with those multiplicities. We claim
$$
 \sum_x\phi(\operatorname{Tr}P_x,\operatorname{Tr}F_x)
      \le \tfrac12\operatorname{Tr}\phi(Y,U_0).                    \tag{4}
$$
Here is an operator proof. Write $\mathcal H$ for the ordinary
two-by-two Hessian of $\phi$. It is affine, hence the block matrix
$\mathcal H(Y,U_0)$ is the sum of the vertex Hessians tensored,
respectively, with
$$
 I-Y/2,\qquad (Y-U_0)/2,\qquad U_0/2 .
$$
Each summand is positive semidefinite. For a site-spin unit vector
$\xi$, put $z=(y,u)=(\langle Y\rangle_\xi,\langle U_0\rangle_\xi)$
and let $Z$ be the two-entry column of deviations
$(Y-yI,U_0-uI)^{\mathsf T}$. The exact identity is
$$
 \phi(Y,U_0)=\phi(z)I+\nabla\phi(z)\cdot Z+
 Z^\dagger\left[\tfrac13\mathcal H(z)\otimes I
                    +\tfrac16\mathcal H(Y,U_0)\right] Z.          \tag{5}
$$
To see this, expand the symmetrized polynomial about the two scalar
coordinates of $z$. The quadratic part has coefficient
$\mathcal H(z)/2$. The cubic part is
$\sum_{i,j,k}(\partial_i\partial_j\partial_k\phi)Z_i Z_k Z_j/6$.
All six permutations have the same third derivative. Thus the cubic
part is exactly $Z^\dagger[\mathcal H(Y,U_0)-\mathcal H(z)\otimes I]Z/6$.
This gives (5) without any reordering of noncommuting factors.
The bracket in (5) is positive semidefinite. Taking the expectation
in $\xi$ kills the linear term, and summing over site-spin vectors
proves (4).

In the active natural basis put $H_{ij}=|\langle i,\Theta j\rangle|^2$
and $\rho_i=\sum_j H_{ij}\le1$. As in [COMPRESSION.md](COMPRESSION.md),
$H$ is symmetric and $T\ge\sum_{ij}H_{ij}p_i p_j$. For this cubic,
$$
 \tfrac12\operatorname{Tr}\phi(Y,U_0)=
 \sum_i(1-\rho_i)\phi(1,p_i)+
 \tfrac12\sum_{ij}H_{ij}\phi(2,p_i+p_j).                          \tag{6}
$$
For a direct verification, expand each factor as its untilded and
tilded parts. A word of length at most three with both kinds can
always be cyclically rotated under the trace into one block of each
kind. Within the untilded block $P,F$ commute and have eigenvalues
$1,p_i$ on the active basis, vanishing elsewhere. Within the tilded
block the analogous eigenvalues are $1,p_j$ in the $\Theta$-image
basis. The trace of the product weights these eigenvalues by $H_{ij}$.
All mixed words therefore contribute the sum with weights $H_{ij}$
of $\phi(2,p_i+p_j)-\phi(1,p_i)-\phi(1,p_j)$. Each pure choice
contributes $\sum_i\phi(1,p_i)$. There is no constant monomial.
Combining gives (6).

## Scalar reduction

Let $v=p(1-p)$ and
$$
 \psi(v)=\max_{0\le a'\le1/4}(4\sqrt{va'}-Ba')
 =\begin{cases}4v/B&16v\le B^2,\\
                 2\sqrt v-B/4&16v>B^2.\end{cases}
$$
The compressed Gram bound gives
$8\delta\le\sum_i[\psi(p_i(1-p_i))+B a_i]$.
Add $\lambda\delta$ to both sides, use (3) through (6) and divide by
$\gamma$. With
$$
 E_1(p)=\psi(v)/\gamma-hv,\qquad
 f_1(p)=E_1(p)+\phi(1,p)/\gamma,
$$
$$
 f_2(p,p')=\tfrac12[E_1(p)+E_1(p')+\phi(2,p+p')/\gamma]-hpp',
$$
this gives
$$
 8\delta-h(R+T)\le
 \sum_i(1-\rho_i) f_1(p_i)+\sum_{ij} H_{ij} f_2(p_i,p_j).
$$
The coefficients sum to $r$. Both functions are bounded above by
$0.354$ as certified next.

## Exact checks

Run [check_cubic.py](check_cubic.py) with Python 3. The script checks
the three Hessians by principal minors. For the second inequality
of (3) the case $y=0$ is immediate. Set $t=u/y$ otherwise, divide
the gap by $y$ and obtain a quadratic in $y$ with coefficients
$$
 a(1-t),\qquad b(1-t)^2-\lambda\min(t,1-t)^2/4,\qquad
 c+dt+et^2+ft^3-Bt(1-t)/4.
$$
For $t\ge9/10$ the quadratic coefficient is nonnegative, and the
first two terms together are at least
$(1-t)[a-\lambda(1-t)/2]\ge0$. On $[0,9/10]$ each interval of
width $1/20000$ gives lower bounds for all three coefficients by
endpoint arithmetic. The lower quadratic is checked on $[0,2]$ at
both endpoints and at its vertex whenever it has an interior minimum.

For the scalar bounds, use the 4096 closed cells of equal width on
$[0,1]$. Write
$$
 E_1(p)=(\psi(v)-2v)/\gamma-(h-2/\gamma)v .
$$
The first term increases in $v$ since both branch derivatives of
$\psi$ are at least two. The second decreases. The extrema of $v$
on each cell occur at the endpoints because $1/2$ is a grid point.
For $y=1,2$ the derivative $\partial_u\phi(y,u)$ is positive at
$u=0$ and increasing for $u\ge0$. Use right endpoints for $\phi$
and left endpoints for the subtracted product. The script rounds
upper bounds up to integers in units of
$1/(\operatorname{denominator}(h)\,4096^2)$ and checks every
unordered pair of cells, including equal cells. Square roots are
bounded by exact integer squaring. Finally it uses the witness
$h=1.91741331$, $y=10.04958694$ of
[check_energy.py](check_energy.py) in (1).
