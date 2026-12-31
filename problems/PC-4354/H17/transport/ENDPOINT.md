# From kinetic exclusion to the coexistence endpoint

Fix hopping one, $U\ge16$, $z=U/2$ and $w=U-9$. Use the centered Hamiltonian
$$
 H^c=z\sum_x(n_x-1)^2-
 \sum_{\langle xy\rangle,\sigma}
 (u_{xy}c^\dagger_{x\sigma}c_{y\sigma}+\overline{u_{xy}}c^\dagger_{y\sigma}c_{x\sigma}).
$$
Here $|u_{xy}|=1$ and $u_{yx}=\bar u_{xy}$. We first take the thermodynamic limit at fixed couplings and fixed deficit density $d=(V-N_e)/V$, minimizing over spins. Let $e(d)$ denote the centered energy per site. Centering adds $zd$ to the ordinary energy, so both conventions have the same endpoint
$$
 d_*=\max\{r\in[0,1]: e \text{ is affine on }[0,r]\}.
$$
This definition allows zero.

For unit links the [canonical thermodynamic proof](../submission/CRITERION.md) applies. For periodic magnetic links take even tori compatible with a fixed finite period in both coordinates. The same tiling proof works by using open tiles of side divisible by both periods. Each tile with its origin aligned to the periods is an identical problem, boundary hops have norm at most two, fixed-count products have zero crossing expectation, and a leftover strip costs $O_U(\ell L)$ for tile side $\ell$. For the lower bound cut the tiles, apply their lower convex energy envelope and use Jensen at the prescribed total count. For the upper bound round the proportions of the two minimizing counts with one tile for the correction. The envelope has a uniform Lipschitz bound by the endpoint values and the lower bound $z|d|-4(1-|d|)$, from the spectrum of hopping in the band $[-4,4]$ with trace zero. This gives errors $O_U(1/\ell+\ell/L)$ as in that proof. The limit thus exists, is convex and continuous, and the maximum above is attained. Neither convexity nor existence uses spin reflection for the complex links.

## 1. The lower bound

We use the conversion estimate of [the earlier H17 proof, section 2](../submission/ENDPOINT.md), retaining the signed empty-site motion. With $F$ as in [the transport argument](TRANSPORT.md) we have, in the sector of deficit $h\ge0$,
$$
 H^c\ \ge\ (z-4)h+F-(5V+7h)/w. \tag{8}
$$
Here is the argument including the dependence on phases. The potential is $zh+UD$ with $D$ the double count. Hopping preserving $D$ exchanges an empty site or a double with a single site. The empty-site contribution is $F-4(h+D)$. Double motion is bounded below by $-4D$ by counting the at most four signed unit moves per double.

For the other hops let $P_{xy}$ project onto a singlet on two single sites and vanish otherwise. At a single center $x$ put $r_x$ equal to the number of empty neighbors. Hop from two singles to a double at $x$ and a vacancy at $y$. The square of the amplitude as an operator on the input is $2P_{xy}$ since the two opposite-spin inputs have opposite signs and the same phase factor. Split the state into occupancy patterns, retaining the spin vectors. The number of candidate inverse moves for this double in the target is $1+r_x$. With weight $1/(1+r_x)$ its squared target norms sum to at most $\langle D\rangle$ over all ordered choices. Cauchy with reciprocal input weights, counting both directions, therefore costs at most
$$
 w\langle D\rangle+\frac{2}{w}\sum_x\sum_{y\sim x}
 \langle(1+r_x)P_{xy}\rangle.
$$
If $s$ neighbors are single, $\sum_y P_{xy}\le(s+1)/2$ at a single center, by coupling spin $1/2$ to neighbor spin $j\le s/2$ in $s/4-\mathbf S_x\cdot\mathbf J$. Since $s\le4-r_x$, $(1+r_x)(s+1)\le5+3r_x$. There are $V-h-2D$ single centers and $\sum_{\rm single} r_x\le4(h+D)$. Thus the second term costs at most $(5V+7h+2\langle D\rangle)/w$. The remaining double coefficient is $1-2/w\ge0$. This proves (8) without taking absolute values of the empty-site hopping.

Apply [the kinetic bound (5)](KINETIC.md) to obtain
$$
 e(d)\ge (z-4)d-\frac{5+7d}{w}+c\,d^2,\qquad e(0)\ge-5/w. \tag{9}
$$
The constants are $c_0=9\pi/[8(29+82/\pi)]$ at unit links and $c_B=9/1372$ for all scalar phases.

## 2. A trial at a different density

If a trial at $0<x\le1$ gives $e(x)\le(z-4+A)x$, define $\Lambda=A+5/(wx)+7/w$. For $x\le d\le d_*$, affinity gives
$$
 e(d)=(1-d/x)e(0)+(d/x)e(x)
 \le (z-4+A)d+(d/x-1)5/w .
$$
The sign of $1-d/x$ is crucial. Combining with (9) gives $cd\le\Lambda$. If $d_*<x$ one may still conclude $c d_*\le\Lambda$ whenever $cx\le\Lambda$. Thus **no assertion of affinity up to the trial density is an input**.

In fact for any $x<r\le1$ with $cr>\Lambda$, the chord deficit $J_r(\delta)=(1-\delta/r)e(0)+(\delta/r)e(r)-e(\delta)$ satisfies
$$
 J_r(\delta)\ge (cr-\Lambda)
 \min\{\delta,x(r-\delta)/(r-x)\}\quad(0\le\delta\le r). \tag{10}
$$
Use (9) at 0 and $r$, the trial at $x$, and concavity of $J_r$ on each side of $x$. This quantifies exclusion of that density even without knowing the tangent at zero.

## 3. Unit links

Use the completely polarized determinant with an empty disk of radius $\sqrt{4\pi x}$ around $(\pi,\pi)$ in the up-spin band. The full band has zero kinetic energy, and each removed orbital at displacement $k$ costs at most $-4+|k|^2$. The disk has area fraction $x$ and integrated quadratic cost $2\pi x^2$ in normalized Brillouin measure. Thus $A=2\pi x$ for $x\le\pi/4$, using Riemann sums with counts tending to $xV$. Set $x=\sqrt{5/(2\pi w)}$, which is allowed at $w\ge7$. Since $c_0x<2\pi x$ we get
$$
 \boxed{d_*(U)\le c_0^{-1}\left(2\sqrt{10\pi/(U-9)}+\frac7{U-9}\right).} \tag{11}
$$
In particular $\limsup_{U\to\infty}\sqrt U\,d_*(U)\le\sqrt{40\pi}/c_0<174.77$. The finite checks of 174.88, 174.79 and 174.77 at $10^6,10^8,10^{12}$ extend upwards because $\sqrt{U/(U-9)}$ and $\sqrt U/(U-9)$ decrease. These constants give a log-free bound. They do not generally give the tightest numerical threshold at a specified coupling.

For example, take $U\ge10^{12}$ and $r=175/\sqrt U$. Then $r>x$ and $c_0r-\Lambda>0.0147/\sqrt U$, by $(175-174.77)c_0>0.0147$. Formula (10) gives a strictly positive energy density separation across the full interior of this chord. This is an exclusion at the stated scale, even if a shorter affine segment exists.

## 4. Periodic scalar phases

Let $\phi\in[0,\pi]$ bound the absolute principal angle of the product around each unit plaquette. Additional twists around the two torus cycles can be put on seams. Changing those bonds costs $O(L)$ in norm and preserves the limiting energy density. The trial below also allows those twists. For integer $\ell\ge1$ let $x=\ell^{-2}$. Take a subsequence divisible by the periods and by $\ell$. From a full up-spin band remove one normalized orbital per disjoint $\ell\times\ell$ square. They are orthogonal by support. In this determinant the hopping energy is minus the sum of the expectations on the removed orbitals. Bonds between squares contribute zero to that sum.

Use an independent gauge in each open square. First set horizontal links to one. In each strip between successive rows the vertical angles can be lifted so that successive differences are the signed principal plaquette angles. A remaining constant gauge on each row sets the central angle to zero, linearly interpolating at a half-integer center for even $\ell$. Hence the vertical angle in column $j$ has magnitude at most $\phi|j-(\ell+1)/2|$.

In this gauge remove the orbital $(-1)^{i+j}f_i f_j$ with
$f_i=\sqrt{2/(\ell+1)}\sin(\pi i/(\ell+1))$, $1\le i,j\le\ell$. At unit links its one-body energy is $4\cos(\pi/(\ell+1))$. Vertical phases reduce this by at most
$$
 \phi^2\sum_j f_j^2(j-(\ell+1)/2)^2\sum_{i<\ell} f_i f_{i+1}
 \le\phi^2(\ell^2-1)/12 .
$$
Use $2(1-\cos v)\le v^2$ and $\sum_{i<\ell} f_i f_{i+1}\le1$. The sine weights decrease with distance from the center, so their weighted second moment is at most the uniform one by the reversed Chebyshev sum inequality. This also covers $\ell=1$.

We can therefore take
$$
 A=\frac{2\pi^2}{(\ell+1)^2}+\frac{\phi^2\ell^2}{12},\qquad
 B=\frac5w+\frac{\phi^2}{12},\qquad
 \ell=\left\lfloor(2\pi^2/B)^{1/4}\right\rfloor\ge1.
$$
Here $c_B x\le A$ since $\ell+1\le2\ell$. In the slope test the two terms $2\pi^2/(\ell+1)^2$ and $B\ell^2$ are each at most $\sqrt{2\pi^2 B}$. We conclude
$$
 \boxed{d_*(U,u)\le\frac{1372}9
 \left[2\sqrt{2\pi^2\left(\frac5{U-9}+\frac{\phi^2}{12}\right)}
 +\frac7{U-9}\right].} \tag{12}
$$
For example $U\ge10^8$ and $\phi\sqrt U\le1$ imply $\sqrt U\,d_*<3055$. After multiplication by $\sqrt U$ and substitution of the flux bound the right side is largest at the lower endpoint. The rational check is included in [check_bound.py](check_bound.py).

In particular for a family of periodic fields with $\phi=O(U^{-1/2})$ this still gives $d_*=O(U^{-1/2})$. Each thermodynamic limit is taken at its own fixed field and finite $U$. At fixed non-small flux the estimate can be vacuous. Only the kinetic assertion (5) is stated for completely arbitrary nonperiodic sequences of links.
