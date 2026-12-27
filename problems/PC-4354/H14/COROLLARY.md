# What saturation forces at nonzero momenta

Use the exact counts, pair normalization and torus geometry of [the main note](README.md). The results below apply to any sequence with $\langle H/V\rangle\to e$, including every choice of exact zero-field ground states. The converse construction in Section 4 concerns the larger class of energy-density minimizers.

## 1. Setting and conclusions

Write $r=5/6$, $m=m(r)$ and fix any supporting slope $\mu$ of $e(u)$ at $r$. Let $C_\mu$ be the contact interval from [INFINITE](INFINITE.md). The function $m(u)$ is concave and upper semicontinuous on $C_\mu$. Indeed choose two energy minimizers whose pair means are real nonnegative and maximal at their respective densities. Mixing them preserves the supporting-line equality, proving concavity. Compactness of the set of translation-invariant even states minimizing the mean of $h_0-\mu n_0$ gives upper semicontinuity by taking limits of maximizers.

For $r$ interior to $C_\mu$ choose any supergradient $s$ of $m(u)$ there. Thus
$$
 m(u)\le a(u):=m+s(u-r)\quad(u\in C_\mu),\qquad
 J_s=\{u\in C_\mu:m(u)=a(u)\}=[\alpha_s,\beta_s].
$$
A finite such $s$ exists by concavity, and the contact interval $J_s$ is closed by upper semicontinuity. These slopes concern the amplitude on a contact interval of the **energy**. In particular $s$ and $\mu$ have distinct meanings.

For the set $D_L$ of distant displacements from [DISTANCE](DISTANCE.md), define the centered charge average
$$
 \xi_L=\frac{1}{V|D_L|}\sum_x\sum_{d\in D_L}
 \left\langle(n_x-r)(n_{x+d}-r)\right\rangle,\qquad
 Z_L(j)=\frac{1}{V}\sum_x e^{2\pi i j\cdot x/L}n_x .
$$
When $r$ is interior to $C_\mu$, fix any such $s$. If $P=P_L(0)\to m^2$, then for **each fixed** $j\in\mathbb Z^2\setminus\{0\}$,
$$
 \begin{aligned}
 P_L(j)-s^2\langle Z_L(j)^\dagger Z_L(j)\rangle &\longrightarrow0,\\
 Q-P-s^2\xi_L &\longrightarrow0 .
 \end{aligned} \tag{1}
$$
There is no assumption on charge modes. For $s\ne0$ the second identity makes $Q\to m^2$ equivalent, under the stated saturation, to $\xi_L\to0$. The latter allows cancellations between modes.

In particular, **saturation implies $Q\to m^2$ without an extra charge condition** in each of the following cases.

- $r$ is an endpoint of $C_\mu$, including $C_\mu=\{r\}$.
- $s=0$ is a supergradient, as when $m(u)$ is constant near $r$.
- $m(u)$ has more than one supergradient at $r$, or more generally it has no affine interval containing $r$ in its interior.

If $m=0$ then $P,Q\to0$ without assuming saturation, as in [ZERO_FIELD](ZERO_FIELD.md). We do not establish which case holds for the H14 Hubbard energy.

## 2. Equality in the profile bound

Pass to a subsequence along which $P,Q,\xi_L$ and all fixed-index pair and charge weights converge. Denote the limits by $p,q,\xi,p_j,z_j$, with $p=p_0$. By [the profile theorem](PROFILES.md) there is a probability law on pairs of profiles $u,b$ on $\mathbb T^2$, with normalized area measure $dx$, such that
$$
 \int u\,dx=r,\qquad u(x)\in C_\mu,\qquad |b(x)|\le m(u(x))\quad\text{a.e.},
$$
$$
 \widehat f_j=\int e^{2\pi i j\cdot x} f(x)\,dx,\qquad
 p_j=\mathbb E|\widehat b_j|^2,\qquad z_j=\mathbb E|\widehat u_j|^2.
$$
Only the necessary direction of that theorem is needed through Section 3. If $r$ is an endpoint of $C_\mu$, the mean constraint forces $u=r$ almost everywhere for almost every profile. Then $|b|\le m$ and $|\widehat b_0|\le m$. Equality of $\mathbb E|\widehat b_0|^2$ with $m^2$ forces $b$ to be constant in space of modulus $m$ almost surely, so all nonzero fixed-index pair weights vanish.

In the interior case every profile satisfies
$$
 |\widehat b_0|\le\int |b|\,dx\le\int m(u)\,dx\le\int a(u)\,dx=m .
$$
When $p=m^2$, equality holds throughout for almost every profile. Let $\lambda=\widehat b_0/|\widehat b_0|$ if the denominator is positive, and $\lambda=1$ otherwise. The integrands $a(u)-m(u)$ and $a(u)-\operatorname{Re}(\overline\lambda b)$ are nonnegative with zero integral. Hence
$$
 u(x)\in J_s,\qquad b(x)=\lambda\big(m+s(u(x)-r)\big)\quad\text{a.e.} \tag{2}
$$
The phase $\lambda$ may depend on the profile, but is constant in space. Taking Fourier coefficients at $j\ne0$ gives $\widehat b_j=\lambda s\widehat u_j$. In particular $p_j=s^2z_j$ and $p_j=p_{-j}$. If there are two distinct supergradients, applying (2) to both forces $u=r$ almost everywhere. More generally if $r$ is an endpoint of $J_s$, the same follows by the mean constraint. For $s=0$, (2) already gives constant $b$ even when $u$ varies.

Write $w(j)$ for the limiting annular coefficients and $c_-,c_+$ for their nonzero-index extrema in [TWIST](TWIST.md). Fourier inversion and the uniform tail estimate in [DISTANCE, Section 1](DISTANCE.md) give
$$
 q-p=\sum_{j\ne0} w(j)p_j,\qquad
 \xi=\sum_{j\ne0} w(j)z_j .
$$
For charge, the centered zero mode vanishes by exact total number and the sum of the uncentered charge weights at each size is at most four by Parseval. The pair formula uses the uniform decay of the normal subtraction. Thus (1) follows on every convergent subsequence, proving it for the full sequence. Moreover under saturation in the interior case,
$$
 W:=\sum_{j\ne0}z_j=\mathbb E\int (u-r)^2\,dx
 \le(r-\alpha_s)(\beta_s-r),\qquad
 c_-s^2 W\le q-p\le c_+s^2 W . \tag{3}
$$
The variance bound follows by integrating $(u-\alpha_s)(\beta_s-u)\ge0$ and using the prescribed mean.

## 3. Bounds before exact saturation

If $0$ is a supergradient, $|b|\le m$ on every admissible profile. This also holds if $r$ is an endpoint of $C_\mu$. Parseval then gives $\sum_j p_j\le m^2$ even before saturation. In these cases every limiting pair satisfies
$$
 c_-(m^2-p)\le q-p\le c_+(m^2-p).
$$
Since $c_+<1$, this implies $q=m^2$ if and only if $p=m^2$. The argument for a general corner of $m(u)$ in Section 2 uses saturation in the forward direction.

For an arbitrary interior supergradient and $m>0$, put
$$
 a_*=\max_{u\in C_\mu}a(u),\qquad
 \epsilon=\frac{2a_*}{m}(m^2-p).
$$
Then, with $W=\sum_{j\ne0}z_j$ and $c_*=\max(-c_-,c_+)$,
$$
 \sum_{j\ne0}\big(\sqrt{p_j}-|s|\sqrt{z_j}\big)^2\le\epsilon,\qquad
 |q-p-s^2\xi|\le c_*\left(2|s|\sqrt{W\epsilon}+\epsilon\right). \tag{4}
$$
Indeed set $d=b-\lambda a(u)$ with the same phase convention as above. Since $|b|\le a(u)$,
$$
 \int|d|^2\,dx\le2a_*\big(m-|\widehat b_0|\big)
 \le (2a_*/m)\big(m^2-|\widehat b_0|^2\big).
$$
Thus $\sum_j\mathbb E|\widehat d_j|^2\le\epsilon$ by Parseval. For each $j\ne0$ use $\widehat b_j=\lambda s\widehat u_j+\widehat d_j$ and the reverse triangle inequality in the probability-space $L^2$ norm. For the second estimate expand the squared modulus in this same identity, weight by $w(j)$, and use Cauchy–Schwarz on the cross term over both profiles and indices.

## 4. Why a nonhorizontal affine interval matters

Suppose $m(u)$ is affine with nonzero slope $s$ on $[r-h,r+h]\subset C_\mu$ for some $h>0$. For a nonzero integer pair $j$ take
$$
 u(x)=r+h\cos(2\pi j\cdot x),\qquad b(x)=m+s(u(x)-r).
$$
Here $b=m(u)\ge0$. The only nonconstant Fourier coefficients occur at $\pm j$. The resulting limiting data are
$$
 p=m^2,\qquad q-p=\tfrac12 w(j)s^2 h^2 .
$$
The converse direction of [PROFILES](PROFILES.md) realizes these data in the energy-density minimizing class. It suffices to approximate $u$ by its averages over a fine square partition and define $b$ by the same affine expression. The bounds and the mean are preserved, and $L^2$ convergence gives convergence of the weighted quadratic sums by Parseval and Cauchy–Schwarz. Taking $j=(1,0)$ and $j=(2,1)$ gives strictly negative and strictly positive differences, respectively.

Thus in this larger class a nonhorizontal affine interval containing $r$ in its interior is exactly the obstruction to a universal implication from $P\to m^2$ to $Q\to m^2$. This construction does not place the profiles in the exact finite-volume ground space.
