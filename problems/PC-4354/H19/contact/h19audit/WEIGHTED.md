# One weighted six-field estimate and a wider disk for H19

In the setup of the [main note](../h19/README.md), for **nonzero** torus momenta with $Q=\limsup_L |q_L|\le 0.046$ the amplitude satisfies
$$
 a_{\rm ch}=2\limsup_L\sqrt{W_L(q_L)}
 <0.22428+0.22Q\le 0.2344 .
$$

The hypotheses on the energy and particle number, including the computation model of the H13 input, are unchanged. This is an extension of [the strip proof](../h19/DISK.md). We retain its angular shift, the grand supporting line, the weighted comparison for the H13 test, and the pseudospin rotation. We replace the weighted comparison for the low-density test. A local use of the [six-field certificate](../h19/SIX.md) leaves only the complementary part to be cut into strips.

## 1. A weighted version of the six-field line

Take a packet as in (3) of the main note. Average the packet with its spin exchange and complex conjugates. This preserves the site means $n_i^*$ and real spin-summed hopping means $C_{ij}$. Use any real site weights $F_i\in[0,1]$ and write $r_i=\sqrt{F_i}$. Write $\langle\cdot\rangle$ for quantum expectation and $\operatorname{av}$ for the indicated discrete average. Define
$$
 \bar F=\operatorname{av}_i F_i,\qquad
 p=\operatorname{av}_i F_i\langle d_i\rangle,\qquad
 p'=\operatorname{av}_{i,j\sim i}F_i\langle d_j\rangle,
$$
where $d_i=n_{i\downarrow}$, $u_i=n_{i\uparrow}$, $D_i=u_i d_i$, and the second average is over all $4V$ directed nearest-neighbor pairs. In particular $2p=\operatorname{av}_i F_i n_i^*$. Put
$$
 E_F=8\operatorname{av}_i F_i\langle D_i\rangle
 -\frac1V\sum_{\langle i,j\rangle}r_i r_j C_{ij}.
$$
We claim that
$$
 E_F\ \ge\ \alpha\bar F+2\beta p-
 \frac14 |p'-p|-\frac w4\operatorname{av}_{i,j\sim i}|F_i-F_j|-o(1),
 \qquad w=0.24349. \tag{7}
$$
The error tends to zero uniformly over weights in the specified range.

Use the six fields of the six-field note, each multiplied by $r_i$ **before** the Fourier transform. Thus
$$
 0\preceq M(k)\preceq D,\qquad
 D_{ab}=\operatorname{av}_i F_i\langle P_{i,a}P_{i,b}\rangle.
$$
For a displacement $z$, the inverse transform of $M_{ab}$ is the average of
$r_i r_{i+z}\langle c_i^\dagger P_{i,a}P_{i+z,b}c_{i+z}\rangle$ with $c_i=c_{i\uparrow}$. The Laurent identity checked in [words.py](../h19/words.py) cancels terms separately at each displacement and each product of down-spin masks relative to the left endpoint. Hence all cancellations survive these weights, without a smoothness assumption. On-site terms carry $F_i$. With the original symbol $K$ the identity becomes
$$
 \operatorname{av}_k\mathrm{tr}(KM)
 = E_F-\ell p+w(D_o+X+A-2B_1),
$$
where $D_o=\operatorname{av}_i F_i\langle D_i\rangle$,
$$
 X=\operatorname{av}_{i,j\sim i} r_i r_j
 \langle c_i^\dagger(1-d_i)(1-d_j)c_j\rangle,\quad
 A=\operatorname{av}_{i,j\sim i}F_i\langle u_i(1-d_i)d_j\rangle,\quad
 B_1=\operatorname{av}_{i,j\sim i}F_i\langle D_i d_j\rangle.
$$
In particular the factor of two for the bare hopping still comes from spin exchange.

### The two endpoint weights

On a directed bond the partial isometry in $X$ has final projection $I_{ij}=u_i(1-d_i)(1-u_j)(1-d_j)$ and initial projection $I_{ji}$. Cauchy–Schwarz bounds its weighted real expectation by
$(F_i\langle I_{ij}\rangle+F_j\langle I_{ji}\rangle)/2$.
After averaging this gives $X\le \operatorname{av}_{i,j\sim i} F_i\langle I_{ij}\rangle$. Let
$$
 R_1=\operatorname{av}_{i,j\sim i}F_i\langle d_i d_j\rangle,\qquad
 B_2=\operatorname{av}_{i,j\sim i} F_i\langle D_j d_i\rangle .
$$
Expanding $I_{ij}$ and using spin exchange yields
$$
 D_o+X+A-2B_1\le p-R_1+B_2-B_1 .
$$
The omitted contribution is $-\operatorname{av}_{i,j\sim i}F_i\langle D_i D_j\rangle$. Symmetrizing the difference over bond reversal and then using spin exchange gives
$$
 B_2-B_1=\tfrac14\operatorname{av}_{i,j\sim i}
 (F_i-F_j)\langle D_j n_i-D_i n_j\rangle .
$$
The diagonal observable in brackets takes values in $\{-1,0,1\}$. This accounts for the error with coefficient $w/4$ in (7).

### The change in the mask Gram matrix

For using the continuous matrix certificate, replace $M(k)$ by its average over simultaneous point-group transformations of $k$ and the directional masks. The integrated pairing with $K$ is unchanged by covariance. Equivalently rotate both the state and the weight profile by the same symmetry and average the resulting matrices. The corresponding bound on $M$ is the symmetrized $D$. In the real coordinates of Section 3 of the six-field note, its first diagonal pair is now $(\bar F-p,p)$. The entries $D'_{0,C_i}$ and $D'_{1,C_i}$ are $p'-R_1$ and $R_1$. The diagonal entries for the two directional pairs are $(p'\pm R_2)/2$, where $R_2$ is the weighted mean of $\langle d_{i+\delta}d_{i-\delta}\rangle$ averaged over directions. The cross term $R_d$ is the corresponding weighted mean for two perpendicular neighbors.

The same nonnegative trace pairing applies. The torus mean of each entry of the continuous $Y(k)$ converges to its integral, so the trace error is $o(1)$ uniformly because all entries of $D'$ are bounded. The coefficient of $p'-p$ in the integral of $\mathrm{tr}(YD')$ is
$$
 2\overline{(Y_{02}+Y_{04})}
   +\frac12\sum_{j=2}^5\overline{Y_{jj}}
 =-\frac{403137373093}{1843200000000}.
$$
Here indices start at zero and bars denote the normalized integral. The combination is invariant under reflections and axis exchange. [angular.py](angular.py) computes it by assigning every grid point to its symmetry representative in the original certificate. Its absolute value is below $1/4$. After extracting this term, the coefficient of $R_1$ in the lower bound is negative, and those of $R_2,R_d$ are positive as in Section 4 of the six-field note. We need only $0\le R_1\le p$ and $R_2,R_d\ge0$, all immediate for these weighted means. The other terms give exactly $\alpha\bar F+2\beta p$. This proves (7).

## 2. Paying for the complement only

Use the angles $\theta_i=q\cdot i-\alpha_0+z$ of [the strip proof](../h19/DISK.md), including the uniform shift $z$ over one grid step centered at zero. Use a fixed angular fraction $a$ between $0.18$ and $0.254$. Write
$$
 A_0=\pi a,\qquad s=\sin A_0,\qquad \tau=\cos A_0,
 \qquad F(\theta)=(-\cos\theta-\tau)_+,\qquad \Omega=1-\tau .
$$
Here $F_i=F(\theta_i)$ and $h=|F'|$. Both $F'$ and $h$ have total variation $4s$. The symbol $\langle\!\langle\cdot\rangle\!\rangle$ denotes the spatial and angular-shift mean. Use of this mean for a function of $\theta_i$ alone gives the uniform circle integral exactly.

Apply the strip cutting construction at each $0<\lambda<\Omega$ **only** on components of $\{F<\lambda\}$ and use the grand supporting line there. Integrate these bounds over $\lambda$. The onsite and grand terms receive weight $\Omega-F_i$. Each forward bond has hopping weight $\Omega-\max_{[\theta_i,\theta_i+q_j]} F$ up to the tangential seam, which costs $O(1/L)$ per site. This weight follows from the entire straight segment remaining in one sublevel component. A bond jumping two crossings is excluded. Endpoint coincidences can be discarded under the integral. Add (7), subtract $\Omega$ times the full supporting energy, and use the packet energy and density. The result is
$$
 \left\langle\!\left\langle
 F_i(\alpha+\beta n_i^*-e(\rho)-\mu(n_i^*-\rho))\right\rangle\!\right\rangle
 \le \mathcal B +\frac14\operatorname{av}_z |p'-p|
  +\frac w4\operatorname{av}_{z,i,j\sim i}|F_i-F_j|+o(1),
$$
where $\operatorname{av}_z$ denotes the same uniform shift integral and
$$
 \mathcal B=\operatorname{av}_z\frac1V\sum_{i}\sum_{j=1}^2
 C_{i,i+\hat e_j}
 \left(\max_{[\theta_i,\theta_i+q_j]}F-r_i r_{i+\hat e_j}\right).
$$
In this last sum $i$ runs over all sites and $j$ over the two positive directions.

The difference $p'-p$ pairs $\langle d_i\rangle$ with one quarter of the sum of the two centered second differences of $F_i$. Each difference has mean zero over sites, allowing subtraction of $1/2$ from $\langle d_i\rangle$. The mean absolute second difference at step $\delta$ is at most $4s\delta^2/(2\pi)$ by integrating an increment of $F'$ and using its variation. The mean absolute first difference is bounded by $\Omega |\delta|/\pi$. Thus
$$
 \tfrac14\operatorname{av}_z |p'-p|\le s|q|^2/(16\pi),\qquad
 \tfrac w4\operatorname{av}_{z,i,j\sim i}|F_i-F_j|
 \le w\sqrt2\,\Omega |q|/(8\pi). \tag{8}
$$

### Boundary hopping

On a segment of length $t=|\delta|=|q_j|$, put $P=\sqrt{h(\theta)h(\theta+\delta)}$, $H=\int_0^1 h(\theta+x\delta)\,dx$ and $J=2\max F-F(\theta)-F(\theta+\delta)$ with the maximum over that segment. For a segment avoiding zeros of the sine, $J=tH$ and $H\ge P$. On an exceptional segment $0\le J\le tH$ and $h\le t$. As in the strip proof this gives
$$
 \int_{\mathbb T}|J-tP|
 \le \frac{4s\,t^2}{4\pi}+\frac{2t^3}{\pi}.
$$
Indeed away from the zeros, $H-P\le H-\min(h(\theta),h(\theta+\delta))$. On the exceptional segments add $2t$ to this last upper bound after dividing by $t$. Their normalized measure is at most $t/\pi$. A zero step costs zero. The actual missing coefficient in $\mathcal B$ is
$$
 \max F-r_i r_{i+\hat e_j}
 =\tfrac12 J+\tfrac12(r_i-r_{i+\hat e_j})^2 .
$$
For the first term use the same free hopping trace inequality from Section 1 of the strip proof on $tP$, and $|C_{ij}|\le2$ on the discrepancy. This costs at most $\mathcal C(\Omega,4s;Q)/2+o(1)$ in both directions together. On the second term we use $C_{ij}\le2$.

### Translating the square root

For $0<t<A_0$ the circle mean of $(\sqrt{F(\theta+t)}-\sqrt{F(\theta)})^2$ is at most
$$
 \frac{s t^2}{4\pi}\left(2+\log\frac{4 A_0}{t}\right). \tag{9}
$$
To see this, center the supported arc at zero. On the arc $\sqrt F=\sqrt{B(y)}$ with $y=A_0-|x|$ the distance from its nearer end and $B(y)=\cos(A_0-y)-\cos A_0$. This increasing concave function satisfies $0\le B'(y)\le s$ and $B(y)\ge yB'(y)$. Thus $(\sqrt B)'\le\sqrt{s}/(2\sqrt y)$. The two one-end crossings cost together at most $2\int_0^t s y\,dy=s t^2$ before normalization. On the intersection, let $y$ be the smaller of the two distances. It runs twice over $[0,A_0-t/2]$ with unit speed, and the larger distance is at most $y+t$. Integration of the derivative bound then gives a cost at most
$$
 2s\int_0^{A_0-t/2}(\sqrt{y+t}-\sqrt y)^2\,dy
 \ \le\ \frac{s t^2}{2}\log(4 A_0/t).
$$
Indeed $(\sqrt{y+t}+\sqrt y)^2\ge4y+t$, so the integral without its prefactor is at most $t^2\int_0^{A_0-t/2}(4y+t)^{-1}dy\le(t^2/4)\log(4A_0/t)$. Division by $2\pi$ proves (9).

For each direction use $t^2\log(c/t)\le4t^2+ct/148$, since $t\log(c e^{-4}/t)\le c e^{-5}<c/148$. The same estimate extends by continuity at zero. Summing (9) and using $|q_1|+|q_2|\le\sqrt2|q|$ completes the boundary estimate. Combining it with (8) gives the improved replacement for $C_f$ in Section 3 of the strip proof,
$$
 \widehat C_f=
 \tfrac12\mathcal C(1-\tau,4s;Q)
 +\frac{0.244\sqrt2(1-\tau)Q}{8\pi}
 +\frac{sQ^2}{16\pi}
 +\frac{s}{4\pi}\left(6Q^2+\frac{4\sqrt2 A_0 Q}{148}\right).
 \tag{10}
$$
Here $w<0.244$ and $Q\le0.046<A_0$. All terms are nondecreasing in $Q$ and control the limsup including at zero.

## 3. Scalar comparison

Use (6) of the strip proof with (10) and two further sharpenings.

* For the capped $g$ use $C_g=\mathcal C(\tau-\eta,4\sin(\pi b);Q)$. Each active interval on a half circle lies where $|\sin|$ is monotone with maximum $\sin(\pi b)$ because $a\le b\le1/2$. Including its two possible jumps gives variation at most twice this maximum per half circle.
* In (5), use the same logarithm estimate as for (9), with $c=4$. This replaces the error by
$$
 \widehat{\mathcal E}(Q,\Delta_0)=
 \frac{Q^2}{12\pi}+\frac{6Q^2+4Q/148}{8\pi\Delta_0}.
$$

Set $M=\mu_0-D/d$ and $m(Q)=M-5.47Q$. Use the following angular fractions. The word “free” designates $L_f=\int_{\mathbb T} f$, using only nonnegative density. In the other two rows use the six-field formula with $\widehat C_f$.

| Field range | $a$ | $b$ | Left test |
|---|---:|---:|---|
| $\mu\le0.6$ | 0.18 | 0.5 | free |
| $0.6\le\mu\le m(Q)$ | $a_Q$ | 0.392 | six-field |
| $m(Q)\le\mu\le3.31$ | $a_Q$ | $a_Q$ | six-field |

| Radius interval | $a_Q$ |
|---|---:|
| $[0,0.010]$ | 0.254 |
| $[0.010,0.024]$ | 0.240 |
| $[0.024,0.034]$ | 0.230 |
| $[0.034,0.040]$ | 0.221 |
| $[0.040,0.046]$ | 0.213 |

First retain $\Delta_0=4-\mu$ when taking the maximum in $\mu$. For the first field range the bound increases in $\mu$. On each bounded range it is convex as a sum of nonnegative multiples of reciprocals of positive affine functions and constants. **After selecting the endpoints**, one may weaken $\Delta_0$ to $2.84$ for $\mu=0.6,m(Q)$, and to $0.69$ for $\mu=3.31$. This applies to both occurrences of $m(Q)$.

[angular.py](angular.py) checks the resulting endpoint bounds with rational arithmetic. Its upper polynomials use $\sqrt2<1.415$, the angle identity $\pi=8\arctan(\sqrt2-1)$, alternating Taylor endpoints, and the derivative bound one for perturbing an angle. The inequalities for $a,b$ and the transition band hold over each interval by checking the upper radius. For fixed angles the resulting expressions are convex in $Q$. This follows immediately for polynomials with nonnegative nonconstant coefficients and for the six-field fraction with nonnegative numerator coefficients and a decreasing positive denominator. For $H_g$ at the moving endpoint the denominator has the form $D_0+S Q$ with $S=5.47$. For its numerator through degree two, the remainder on division by that denominator is the value at $-D_0/S$, checked nonnegative. The separate cubic $Q^3/(D_0+S Q)$ has nonnegative second derivative. The target $(0.22428+0.22Q)(1-Q^2/24)$ is concave. Thus all 50 strict endpoint comparisons suffice.

The check also verifies the original 40 endpoints separately and the coefficient in (7). The analytic use of the weighted Gram fields, the limiting argument and the strip geometry remain written proofs.
